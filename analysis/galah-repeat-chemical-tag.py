#!/usr/bin/env python3
"""P-0092 first-visit-only probabilities for repeat GALAH chemical tags.

``--self-test`` is synthetic-only. ``--schema-check`` reads the pinned FITS
header and selected-column schema only. ``--score`` reads only the required
allspec columns and writes aggregate out-of-fold metrics, never source rows.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import date, datetime
import gc
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / ".git" / "asap-session-inputs" / "galah_dr4_allspec_240705.fits"
DEFAULT_MANIFEST = ROOT / "research" / "galah-repeat-chemical-tag-input-hashes.json"
DEFAULT_OUTPUT = ROOT / "results" / "galah-repeat-chemical-tag.json"

ABUNDANCE_COLUMNS = ("fe_h", "mg_fe", "si_fe", "ca_fe", "ni_fe")
ERROR_COLUMNS = ("e_fe_h", "e_mg_fe", "e_si_fe", "e_ca_fe", "e_ni_fe")
ABUNDANCE_FLAG_COLUMNS = ("flag_mg_fe", "flag_si_fe", "flag_ca_fe", "flag_ni_fe")
REQUIRED_COLUMNS = (
    "gaiadr3_source_id", "sobject_id", "flag_sp", "snr_px_ccd3", "teff", "logg",
    "fe_h", "e_fe_h", "mg_fe", "e_mg_fe", "flag_mg_fe", "si_fe", "e_si_fe",
    "flag_si_fe", "ca_fe", "e_ca_fe", "flag_ca_fe", "ni_fe", "e_ni_fe", "flag_ni_fe",
)
HALF_WIDTHS = np.asarray((0.15, 0.10, 0.10, 0.10, 0.10), dtype=float)
MIN_TOTAL_PAIRS = 500
MIN_REPEAT_POSITIVES_PER_FOLD = 50
MIN_MODEL_GAIN_BRIER = 0.002
ERROR_SCALE_FLOOR_DEX = 0.005
HEALPIX_LEVEL12_BITS = 35
HEALPIX_LEVEL2_SHIFT = HEALPIX_LEVEL12_BITS + 2 * (12 - 2)
FOLD_COUNT = 5


class InputError(RuntimeError):
    """Raised when the frozen GALAH input or schema is unavailable."""


def fail(message: str) -> None:
    raise ValueError(message)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_manifest(path: Path, input_path: Path) -> tuple[dict, str]:
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise InputError("P-0092 input manifest is unavailable or invalid") from error
    if not isinstance(manifest, dict) or manifest.get("protocol") != "P-0092":
        raise InputError("P-0092 input manifest protocol mismatch")
    if manifest.get("file") != input_path.name:
        raise InputError("P-0092 manifest filename mismatch")
    expected = manifest.get("sha256")
    if not isinstance(expected, str) or len(expected) != 64:
        raise InputError("P-0092 manifest SHA-256 missing")
    if not input_path.is_file():
        raise InputError(f"GALAH allspec input is missing: {input_path}")
    actual = sha256_file(input_path)
    if actual.lower() != expected.lower():
        raise InputError("GALAH allspec SHA-256 does not match the P-0092 pin")
    return manifest, actual


def inspect_schema(input_path: Path, manifest_path: Path) -> dict[str, Any]:
    _manifest, actual_sha = read_manifest(manifest_path, input_path)
    try:
        from astropy.io import fits
    except ImportError as error:
        raise InputError("schema checking requires astropy") from error
    try:
        with fits.open(input_path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
            table = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
            if table is None:
                raise InputError("GALAH allspec input has no binary table HDU")
            names = tuple(table.columns.names or ())
            missing = [name for name in REQUIRED_COLUMNS if name not in names]
            if missing:
                raise InputError(f"GALAH allspec schema is missing required columns: {missing}")
            formats = {name: table.header.get(f"TFORM{index}")
                       for index, name in enumerate(names, start=1) if name in REQUIRED_COLUMNS}
            return {
                "protocol": "P-0092",
                "mode": "header_schema_only",
                "input_file": input_path.name,
                "sha256": actual_sha,
                "hdu_name": table.name,
                "rows_from_header": int(table.header["NAXIS2"]),
                "column_count_from_header": int(table.header["TFIELDS"]),
                "selected_columns": list(REQUIRED_COLUMNS),
                "selected_formats": formats,
                "abundance_values_read": False,
            }
    except OSError as error:
        raise InputError(f"cannot open pinned GALAH allspec FITS header: {error}") from error


def _exact_int(value: Any) -> int | None:
    if isinstance(value, (bool, np.bool_)):
        return None
    if isinstance(value, (int, np.integer)):
        result = int(value)
        return result if result > 0 else None
    if isinstance(value, str):
        text = value.strip()
        if not text or not text.lstrip("+").isdigit():
            return None
        try:
            result = int(text)
        except ValueError:
            return None
        return result if result > 0 else None
    if isinstance(value, (float, np.floating)):
        if not math.isfinite(float(value)) or float(value) <= 0.0 or not float(value).is_integer():
            return None
        return int(value)
    return None


def galah_observing_date(sobject_id: int) -> date:
    """Decode the leading YYMMDD date embedded in a GALAH spectrum ID."""
    text = str(sobject_id)
    if len(text) < 6:
        raise ValueError("GALAH spectrum ID does not contain a six-digit date")
    return datetime.strptime(text[:6], "%y%m%d").date()


def nested_healpix_level2(source_id: int) -> int:
    """Decode Gaia DR3's level-12 NESTED HEALPix prefix to its level-2 parent."""
    if type(source_id) is not int or source_id <= 0:
        raise ValueError("Gaia DR3 source ID must be a positive exact integer")
    parent = source_id >> HEALPIX_LEVEL2_SHIFT
    if parent < 0 or parent >= 192:
        raise ValueError("Gaia DR3 source ID has an invalid level-2 HEALPix prefix")
    return parent


def spatial_fold(source_id: int) -> tuple[int, int]:
    parent = nested_healpix_level2(source_id)
    return parent, parent % FOLD_COUNT


def _finite_float(value: Any) -> float | None:
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return result if math.isfinite(result) else None


def _as_column_array(data, name: str) -> np.ndarray:
    try:
        return np.asarray(data[name])
    except Exception as error:
        raise InputError(f"cannot read selected GALAH column {name}") from error


def read_selected_arrays(input_path: Path, manifest_path: Path) -> tuple[dict[str, np.ndarray], dict]:
    schema = inspect_schema(input_path, manifest_path)
    try:
        from astropy.io import fits
    except ImportError as error:
        raise InputError("scoring requires astropy") from error
    arrays: dict[str, np.ndarray] = {}
    try:
        with fits.open(input_path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
            table = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
            if table is None:
                raise InputError("GALAH allspec input has no binary table HDU")
            data = table.data
            for name in REQUIRED_COLUMNS:
                arrays[name] = _as_column_array(data, name)
    except OSError as error:
        raise InputError(f"cannot read pinned GALAH allspec table: {error}") from error
    lengths = {int(values.shape[0]) for values in arrays.values()}
    if len(lengths) != 1 or lengths.pop() != schema["rows_from_header"]:
        raise InputError("selected GALAH columns have inconsistent row counts")
    return arrays, schema


def _visit_quality_mask(columns: dict[str, np.ndarray]) -> np.ndarray:
    count = len(columns["sobject_id"])
    good = (columns["flag_sp"] == 0) & (columns["snr_px_ccd3"] > 30.0)
    teff = columns["teff"]
    logg = columns["logg"]
    good &= np.isfinite(teff) & (teff >= 5000.0) & (teff <= 6300.0)
    good &= np.isfinite(logg) & (logg >= 4.0) & (logg <= 4.8)
    for name in ABUNDANCE_FLAG_COLUMNS:
        good &= columns[name] == 0
    abundances = np.column_stack([columns[name] for name in ABUNDANCE_COLUMNS])
    good &= np.all(np.isfinite(abundances), axis=1)
    if good.size != count:
        raise InputError("GALAH visit mask length mismatch")
    return good


def assemble_pairs(columns: dict[str, np.ndarray]) -> tuple[list[dict], dict]:
    row_count = len(columns["sobject_id"])
    sobject_ids_raw = columns["sobject_id"]
    source_ids_raw = columns["gaiadr3_source_id"]
    if not np.issubdtype(sobject_ids_raw.dtype, np.integer) or not np.issubdtype(source_ids_raw.dtype, np.integer):
        raise InputError("GALAH source and spectrum IDs must use exact integer FITS columns")
    sobject_ids = sobject_ids_raw.astype(np.int64, copy=False)
    source_ids = source_ids_raw.astype(np.int64, copy=False)
    valid_spectrum_id = sobject_ids > 0
    unique_ids, id_counts = np.unique(sobject_ids[valid_spectrum_id], return_counts=True)
    duplicate_ids = set(int(value) for value, count in zip(unique_ids, id_counts) if count > 1)
    unique_mask = valid_spectrum_id & ~np.isin(sobject_ids, np.fromiter(duplicate_ids, dtype=np.int64))
    valid_source_mask = source_ids > 0
    quality_mask = _visit_quality_mask(columns)
    pre_date_mask = unique_mask & valid_source_mask & quality_mask
    candidate_indices = np.flatnonzero(pre_date_mask)

    visits_by_source: dict[int, list[dict]] = defaultdict(list)
    invalid_encoded_dates = 0
    for index in candidate_indices:
        source_id = int(source_ids[index])
        spectrum_id = int(sobject_ids[index])
        try:
            observing_date = galah_observing_date(spectrum_id)
        except ValueError:
            invalid_encoded_dates += 1
            continue
        values = np.asarray([float(columns[name][index]) for name in ABUNDANCE_COLUMNS], dtype=float)
        errors = np.asarray([float(columns[name][index]) for name in ERROR_COLUMNS], dtype=float)
        parent_tile, fold = spatial_fold(source_id)
        visits_by_source[source_id].append({
            "source_id": source_id,
            "sobject_id": spectrum_id,
            "observing_date": observing_date,
            "abundances": values,
            "quoted_errors": errors,
            "parent_tile": parent_tile,
            "fold": fold,
        })

    pairs: list[dict] = []
    no_two_visits = 0
    same_utc_night = 0
    invalid_first_errors = 0
    multi_visit_stars = 0
    for source_id, visits in visits_by_source.items():
        if len(visits) < 2:
            no_two_visits += 1
            continue
        visits.sort(key=lambda row: (row["observing_date"], row["sobject_id"]))
        early = visits[0]
        late = visits[-1]
        if early["observing_date"] == late["observing_date"]:
            same_utc_night += 1
            continue
        if not np.all(np.isfinite(early["quoted_errors"])) or not np.all(early["quoted_errors"] > 0.0):
            invalid_first_errors += 1
            continue
        if early["fold"] != late["fold"] or early["parent_tile"] != late["parent_tile"]:
            raise InputError("same Gaia source ID mapped to inconsistent spatial fold")
        multi_visit_stars += 1
        pairs.append({
            "source_id": source_id,
            "fold": int(early["fold"]),
            "parent_tile": int(early["parent_tile"]),
            "first_date": early["observing_date"],
            "latest_date": late["observing_date"],
            "first_abundances": early["abundances"],
            "latest_abundances": late["abundances"],
            "first_errors": early["quoted_errors"],
            "eligible_visit_count": len(visits),
        })
    pairs.sort(key=lambda row: (row["fold"], row["first_date"], row["latest_date"]))
    counts = {
        "input_rows_from_header": row_count,
        "positive_spectrum_id_rows": int(np.sum(valid_spectrum_id)),
        "duplicated_spectrum_ids_removed_all_copies": len(duplicate_ids),
        "rows_removed_for_duplicate_spectrum_id": int(sum(count for count in id_counts if count > 1)),
        "unique_positive_spectrum_id_rows": int(np.sum(unique_mask)),
        "invalid_or_nonpositive_source_id_after_spectrum_dedup": int(np.sum(unique_mask & ~valid_source_mask)),
        "rows_passing_both_visit_quality_and_abundance_finiteness": int(np.sum(pre_date_mask)),
        "invalid_encoded_date_rows_after_quality": invalid_encoded_dates,
        "quality_visits_by_valid_source_id": len(candidate_indices) - invalid_encoded_dates,
        "stars_with_fewer_than_two_eligible_visits": no_two_visits,
        "stars_with_two_or_more_visits_but_earliest_latest_same_utc_night": same_utc_night,
        "stars_rejected_for_nonpositive_or_nonfinite_first_visit_errors": invalid_first_errors,
        "paired_stars": len(pairs),
        "paired_stars_with_two_or_more_eligible_visits": multi_visit_stars,
        "spectrum_ids_reused_in_pairs": 0,
        "source_ids_printed": False,
    }
    return pairs, counts


def tag_label(abundances: np.ndarray) -> int:
    if abundances.shape != (5,) or not np.all(np.isfinite(abundances)):
        raise ValueError("five finite abundance coordinates are required for a tag")
    return int(bool(np.all(np.abs(abundances) <= HALF_WIDTHS)))


def _normal_cdf(value: float) -> float:
    return 0.5 * math.erfc(-value / math.sqrt(2.0))


def normal_box_probability(first_value: float, median_bias: float,
                           sigma: float, half_width: float) -> float:
    if not all(math.isfinite(x) for x in (first_value, median_bias, sigma, half_width)):
        raise ValueError("normal-box inputs must be finite")
    if sigma <= 0.0 or half_width <= 0.0:
        raise ValueError("normal-box scale and half-width must be positive")
    center = first_value + median_bias
    high = _normal_cdf((half_width - center) / sigma)
    low = _normal_cdf((-half_width - center) / sigma)
    return min(1.0, max(0.0, high - low))


def abundance_probability(first_values: np.ndarray, biases: np.ndarray,
                          sigmas: np.ndarray) -> float:
    marginals = [normal_box_probability(float(first_values[j]), float(biases[j]),
                                        float(sigmas[j]), float(HALF_WIDTHS[j]))
                 for j in range(5)]
    return float(math.prod(marginals))


def _scale68(residuals: np.ndarray) -> float:
    low, high = np.quantile(residuals, (0.16, 0.84), method="linear")
    return max(ERROR_SCALE_FLOOR_DEX, float((high - low) / 2.0))


def fit_probability_parameters(train_pairs: list[dict]) -> dict:
    if not train_pairs:
        raise ValueError("training fold has no paired stars")
    first = np.vstack([row["first_abundances"] for row in train_pairs])
    latest = np.vstack([row["latest_abundances"] for row in train_pairs])
    errors = np.vstack([row["first_errors"] for row in train_pairs])
    residuals = latest - first
    biases = np.median(residuals, axis=0)
    common_scales = np.asarray([_scale68(residuals[:, j]) for j in range(5)], dtype=float)
    edges = np.full((5, 2), np.nan, dtype=float)
    hetero_scales = np.tile(common_scales[:, None], (1, 3))
    fallback = np.ones(5, dtype=bool)
    bin_counts = np.zeros((5, 3), dtype=int)
    for j in range(5):
        edge1, edge2 = np.quantile(errors[:, j], (1.0 / 3.0, 2.0 / 3.0), method="linear")
        edges[j] = (edge1, edge2)
        if not edge1 < edge2:
            continue
        bins = np.searchsorted((edge1, edge2), errors[:, j], side="right")
        counts = np.bincount(bins, minlength=3)
        bin_counts[j] = counts
        if np.any(counts < 50):
            continue
        for bin_id in range(3):
            hetero_scales[j, bin_id] = _scale68(residuals[bins == bin_id, j])
        fallback[j] = False
    return {
        "biases": biases,
        "common_scales": common_scales,
        "error_tertile_edges": edges,
        "heteroscedastic_scales": hetero_scales,
        "scale_bin_counts": bin_counts,
        "fallback_to_common_scale": fallback,
        "training_pair_count": len(train_pairs),
    }


def predict_pair(pair: dict, params: dict) -> dict[str, float]:
    first = pair["first_abundances"]
    errors = pair["first_errors"]
    common = abundance_probability(first, params["biases"], params["common_scales"])
    hetero_sigmas = np.asarray(params["common_scales"], dtype=float).copy()
    edges = np.asarray(params["error_tertile_edges"], dtype=float)
    fallback = np.asarray(params["fallback_to_common_scale"], dtype=bool)
    for j in range(5):
        if not fallback[j]:
            bin_id = int(np.searchsorted(edges[j], errors[j], side="right"))
            hetero_sigmas[j] = params["heteroscedastic_scales"][j, bin_id]
        else:
            hetero_sigmas[j] = params["common_scales"][j]
    return {"common": common,
            "heteroscedastic": abundance_probability(first, params["biases"], hetero_sigmas)}


def _brier(labels: np.ndarray, predictions: np.ndarray) -> float:
    return float(np.mean((labels - predictions) ** 2)) if labels.size else float("nan")


def _auc(labels: np.ndarray, scores: np.ndarray) -> float | None:
    positives = int(np.sum(labels == 1))
    negatives = int(np.sum(labels == 0))
    if positives == 0 or negatives == 0:
        return None
    order = np.argsort(scores, kind="mergesort")
    sorted_scores = scores[order]
    ranks = np.empty(scores.size, dtype=float)
    begin = 0
    while begin < scores.size:
        end = begin + 1
        while end < scores.size and sorted_scores[end] == sorted_scores[begin]:
            end += 1
        ranks[order[begin:end]] = 0.5 * ((begin + 1) + end)
        begin = end
    rank_sum = float(np.sum(ranks[labels == 1]))
    return float((rank_sum - positives * (positives + 1) / 2.0) / (positives * negatives))


def _reliability(labels: np.ndarray, predictions: np.ndarray) -> list[dict]:
    bins = np.minimum(9, np.floor(np.clip(predictions, 0.0, 1.0) * 10.0).astype(int))
    output = []
    for bin_id in range(10):
        select = bins == bin_id
        count = int(np.sum(select))
        output.append({
            "decile": bin_id,
            "count": count,
            "mean_predicted_probability": float(np.mean(predictions[select])) if count else None,
            "observed_repeat_positive_fraction": float(np.mean(labels[select])) if count else None,
        })
    return output


def _effective_parent_tiles(pairs: list[dict]) -> dict:
    by_fold = {}
    for fold in range(FOLD_COUNT):
        selected = [row for row in pairs if row["fold"] == fold]
        counts = Counter(int(row["parent_tile"]) for row in selected)
        total = len(selected)
        effective = ((total * total) / sum(count * count for count in counts.values())) if total else 0.0
        by_fold[str(fold)] = {
            "paired_stars": total,
            "unique_level2_parent_tiles": len(counts),
            "effective_parent_tile_count": float(effective),
        }
    counts = Counter(int(row["parent_tile"]) for row in pairs)
    total = len(pairs)
    return {
        "unique_level2_parent_tiles": len(counts),
        "effective_parent_tile_count": float(total * total / sum(n * n for n in counts.values())) if total else 0.0,
        "by_fold": by_fold,
    }


def _residual_dependence(pairs: list[dict]) -> dict:
    if not pairs:
        return {"pair_count": 0, "mean_late_minus_early_dex": [None] * 5,
                "correlation": [[None] * 5 for _ in range(5)]}
    residuals = np.vstack([row["latest_abundances"] - row["first_abundances"] for row in pairs])
    correlation = np.full((5, 5), np.nan, dtype=float)
    for i in range(5):
        for j in range(5):
            if np.std(residuals[:, i]) > 0.0 and np.std(residuals[:, j]) > 0.0:
                correlation[i, j] = float(np.corrcoef(residuals[:, i], residuals[:, j])[0, 1])
            elif i == j and np.std(residuals[:, i]) == 0.0:
                correlation[i, j] = 1.0
    return {
        "pair_count": len(pairs),
        "mean_late_minus_early_dex": [float(value) for value in np.mean(residuals, axis=0)],
        "median_late_minus_early_dex": [float(value) for value in np.median(residuals, axis=0)],
        "correlation": [[None if not math.isfinite(float(value)) else float(value) for value in row]
                        for row in correlation],
    }


def _fe_only_stability(pairs: list[dict]) -> dict:
    first = np.asarray([abs(float(row["first_abundances"][0])) <= HALF_WIDTHS[0] for row in pairs], dtype=bool)
    latest = np.asarray([abs(float(row["latest_abundances"][0])) <= HALF_WIDTHS[0] for row in pairs], dtype=bool)
    union = int(np.sum(first | latest))
    return {
        "pair_count": len(pairs),
        "first_visit_positive_count": int(np.sum(first)),
        "latest_visit_positive_count": int(np.sum(latest)),
        "positive_jaccard": (float(np.sum(first & latest) / union) if union else None),
        "binary_agreement_fraction": (float(np.mean(first == latest)) if len(pairs) else None),
    }


def _evaluate(pairs: list[dict]) -> dict:
    out_of_fold: dict[str, list[tuple[int, float]]] = {
        "hard_first": [], "training_prevalence": [], "common": [], "heteroscedastic": [],
    }
    fold_results = []
    for fold in range(FOLD_COUNT):
        train = [row for row in pairs if row["fold"] != fold]
        test = [row for row in pairs if row["fold"] == fold]
        if not test or not train:
            fold_results.append({"fold": fold, "training_pairs": len(train), "heldout_pairs": len(test),
                                 "support_ok": False, "reason": "empty training or held-out fold"})
            continue
        params = fit_probability_parameters(train)
        y = np.asarray([tag_label(row["latest_abundances"]) for row in test], dtype=float)
        hard = np.asarray([tag_label(row["first_abundances"]) for row in test], dtype=float)
        prevalence = float(np.mean([tag_label(row["latest_abundances"]) for row in train]))
        predictions = [predict_pair(row, params) for row in test]
        common = np.asarray([row["common"] for row in predictions], dtype=float)
        hetero = np.asarray([row["heteroscedastic"] for row in predictions], dtype=float)
        arms = {"hard_first": hard, "training_prevalence": np.full(len(test), prevalence),
                "common": common, "heteroscedastic": hetero}
        for arm, values in arms.items():
            out_of_fold[arm].extend((int(label), float(probability)) for label, probability in zip(y, values))
        fold_results.append({
            "fold": fold,
            "training_pairs": len(train),
            "heldout_pairs": len(test),
            "heldout_repeat_positives": int(np.sum(y)),
            "heldout_first_visit_positives": int(np.sum(hard)),
            "training_repeat_prevalence": prevalence,
            "brier_by_arm": {arm: _brier(y, values) for arm, values in arms.items()},
            "common_minus_heteroscedastic_brier_gain": _brier(y, common) - _brier(y, hetero),
            "hard_first_equals_binary_probability": True,
            "same_heldout_objects_in_all_arms": all(len(values) == len(test) for values in arms.values()),
            "training_fit": {
                "median_late_minus_early_bias_dex": [float(x) for x in params["biases"]],
                "common_scale68_dex": [float(x) for x in params["common_scales"]],
                "first_error_tertile_edges": [[float(x) for x in edge] for edge in params["error_tertile_edges"]],
                "heteroscedastic_scale68_dex_by_error_bin": [[float(x) for x in values]
                                                               for values in params["heteroscedastic_scales"]],
                "error_bin_counts": [[int(x) for x in values] for values in params["scale_bin_counts"]],
                "coordinates_falling_back_to_common_scale": [ABUNDANCE_COLUMNS[index]
                                                               for index, value in enumerate(params["fallback_to_common_scale"])
                                                               if value],
                "training_repeat_values_used_for_fit": True,
                "heldout_repeat_abundances_or_errors_used_as_predictors": False,
            },
        })

    fold_results.sort(key=lambda row: row["fold"])
    equal_fold_brier = {}
    for arm in out_of_fold:
        values = [row["brier_by_arm"][arm] for row in fold_results if "brier_by_arm" in row]
        equal_fold_brier[arm] = float(np.mean(values)) if values else None

    support = {
        "at_least_500_pairs": len(pairs) >= MIN_TOTAL_PAIRS,
        "all_five_folds_present": len([row for row in fold_results if "brier_by_arm" in row]) == FOLD_COUNT,
        "at_least_50_repeat_positives_each_fold": all(
            row.get("heldout_repeat_positives", 0) >= MIN_REPEAT_POSITIVES_PER_FOLD for row in fold_results
        ) and len([row for row in fold_results if "brier_by_arm" in row]) == FOLD_COUNT,
        "minimum_total_pairs": MIN_TOTAL_PAIRS,
        "minimum_repeat_positives_per_heldout_fold": MIN_REPEAT_POSITIVES_PER_FOLD,
        "passed": (len(pairs) >= MIN_TOTAL_PAIRS
                   and len([row for row in fold_results if "brier_by_arm" in row]) == FOLD_COUNT
                   and all(row.get("heldout_repeat_positives", 0) >= MIN_REPEAT_POSITIVES_PER_FOLD
                           for row in fold_results)),
    }

    def compare(improved: str, baseline: str, *, must_beat_hard: bool) -> dict:
        gains = [row["brier_by_arm"][baseline] - row["brier_by_arm"][improved]
                 for row in fold_results if "brier_by_arm" in row]
        equal_gain = (float(np.mean(gains)) if gains else None)
        positive = sum(value > 0.0 for value in gains)
        arm_brier = equal_fold_brier.get(improved)
        hard_brier = equal_fold_brier.get("hard_first")
        beat_hard = arm_brier is not None and hard_brier is not None and arm_brier < hard_brier
        return {
            "improved_arm": improved,
            "baseline_arm": baseline,
            "equal_fold_brier_gain": equal_gain,
            "per_fold_brier_gains": gains,
            "folds_with_positive_gain": positive,
            "required_positive_folds": 4,
            "mean_gain_threshold": MIN_MODEL_GAIN_BRIER,
            "beats_direct_first_visit_binary_label": beat_hard,
            "gate_passed": bool(support["passed"] and equal_gain is not None
                                and equal_gain > MIN_MODEL_GAIN_BRIER and positive >= 4
                                and (beat_hard if must_beat_hard else True)),
        }

    reliabilities = {}
    aucs = {}
    for arm, pairs_with_probs in out_of_fold.items():
        labels = np.asarray([x[0] for x in pairs_with_probs], dtype=float)
        probs = np.asarray([x[1] for x in pairs_with_probs], dtype=float)
        reliabilities[arm] = _reliability(labels, probs)
        aucs[arm] = _auc(labels, probs)

    all_fold_labels = np.asarray([tag_label(row["latest_abundances"]) for row in pairs], dtype=int)
    return {
        "pair_count": len(pairs),
        "support_gate": support,
        "equal_fold_brier": equal_fold_brier,
        "per_fold": fold_results,
        "gain_heteroscedastic_over_common": compare("heteroscedastic", "common", must_beat_hard=True),
        "gain_common_over_hard": compare("common", "hard_first", must_beat_hard=True),
        "out_of_fold_reliability_fixed_deciles": reliabilities,
        "out_of_fold_auc_descriptive_only": aucs,
        "repeat_positive_count": int(np.sum(all_fold_labels)) if all_fold_labels.size else 0,
        "repeat_positive_fraction": float(np.mean(all_fold_labels)) if all_fold_labels.size else None,
        "fold_assignments_are_spatial_nested_healpix_level2_modulo5": True,
        "heldout_repeat_abundances_or_errors_used_as_predictors": False,
    }


def score_pairs(pairs: list[dict], input_meta: dict | None = None) -> dict:
    for row in pairs:
        row["first_tag"] = tag_label(row["first_abundances"])
        row["repeat_positive"] = tag_label(row["latest_abundances"])
    evaluation = _evaluate(pairs)
    first_dates = [row["first_date"] for row in pairs]
    latest_dates = [row["latest_date"] for row in pairs]
    date_values = first_dates + latest_dates
    return {
        "protocol": "P-0092",
        "scope": "same-pipeline repeat stability for the selected high-quality dwarf spectra; not probability of true composition and not a population law",
        "abundance_coordinate_order": list(ABUNDANCE_COLUMNS),
        "solar_tag_half_widths_dex": [float(x) for x in HALF_WIDTHS],
        "input_metadata": input_meta or {},
        "sample_support": {
            "paired_stars": len(pairs),
            "fold_counts": {str(fold): sum(row["fold"] == fold for row in pairs) for fold in range(FOLD_COUNT)},
            "repeat_positive_counts_by_fold": {
                str(fold): sum(row["fold"] == fold and row["repeat_positive"] == 1 for row in pairs)
                for fold in range(FOLD_COUNT)
            },
            "first_visit_positive_count": sum(row["first_tag"] for row in pairs),
            "latest_visit_positive_count": sum(row["repeat_positive"] for row in pairs),
            "first_visit_positive_fraction": (float(np.mean([row["first_tag"] for row in pairs])) if pairs else None),
            "latest_visit_positive_fraction": (float(np.mean([row["repeat_positive"] for row in pairs])) if pairs else None),
            "first_visit_date_min": min(first_dates).isoformat() if first_dates else None,
            "first_visit_date_max": max(first_dates).isoformat() if first_dates else None,
            "latest_visit_date_min": min(latest_dates).isoformat() if latest_dates else None,
            "latest_visit_date_max": max(latest_dates).isoformat() if latest_dates else None,
            "distinct_observing_nights_in_pairs": len(set(date_values)),
            "dates_reported_as_aggregates_only": True,
        },
        "effective_parent_tile_counts": _effective_parent_tiles(pairs),
        "repeat_tag_evaluation": evaluation,
        "fe_only_repeat_stability_secondary": _fe_only_stability(pairs),
        "grouped_late_minus_early_residual_dependence_secondary": _residual_dependence(pairs),
        "interpretation_limits": [
            "First-visit predictions use only first-visit abundances and quoted errors; repeat abundances define the outcome.",
            "Both visits share GALAH's instrument, model and calibration lineage.",
            "The product of marginal normal probabilities ignores correlated abundance errors and calibration drift.",
            "The probability describes repeat measurement under these sample cuts, not the probability that true composition is inside the box.",
        ],
        "source_star_ids_or_rows_written": False,
    }


def _synthetic_pair(fold: int, index: int, *, late_positive: bool,
                    error_scale: float = 0.02) -> dict:
    first = np.asarray((0.0, 0.0, 0.0, 0.0, 0.0), dtype=float)
    residual = np.asarray((0.01, -0.01, 0.015, 0.0, -0.005), dtype=float)
    if not late_positive:
        residual[0] = 0.20
    return {
        "source_id": 1,
        "fold": fold,
        "parent_tile": fold,
        "first_date": date(2020, 1, 1),
        "latest_date": date(2020, 1, 2),
        "first_abundances": first,
        "latest_abundances": first + residual,
        "first_errors": np.full(5, error_scale + (index % 10) * 0.001),
    }


def self_test() -> dict:
    spectrum_id = 140116004301057
    assert galah_observing_date(spectrum_id) == date(2014, 1, 16)
    # Encode chosen NESTED level-2 parent pixels in Gaia source IDs.
    children_per_parent = 4 ** (12 - 2)
    source_ids = [((parent * children_per_parent + 12345) << 35) + 77 for parent in (0, 1, 2, 3, 191)]
    assert [nested_healpix_level2(source_id) for source_id in source_ids] == [0, 1, 2, 3, 191]
    assert [spatial_fold(source_id)[1] for source_id in source_ids] == [0, 1, 2, 3, 1]

    values = np.asarray((0.15, 0.10, -0.10, 0.0, 0.10), dtype=float)
    assert tag_label(values) == 1
    values[0] = np.nextafter(0.15, math.inf)
    assert tag_label(values) == 0
    assert galah_observing_date(141231000000001) == date(2014, 12, 31)

    common = normal_box_probability(0.0, 0.0, 0.05, 0.15)
    assert 0.99 < common <= 1.0
    assert normal_box_probability(0.4, 0.0, 0.005, 0.15) == 0.0
    assert abs(abundance_probability(np.zeros(5), np.zeros(5), np.full(5, 0.005)) - 1.0) < 1e-12

    # Distinct dates choose earliest/latest independent of input order.
    row_a = {"source_id": 9001, "sobject_id": 140116004301057, "date": date(2014, 1, 16)}
    row_b = {"source_id": 9001, "sobject_id": 140118004301057, "date": date(2014, 1, 18)}
    visits = sorted((row_b, row_a), key=lambda row: (row["date"], row["sobject_id"]))
    assert visits[0] == row_a and visits[-1] == row_b
    assert visits[0]["date"] != visits[-1]["date"]

    # Scale bins use exact ties in the higher interval; any under-50 bin falls back.
    train = []
    for index in range(150):
        error = (index // 50) * 0.01 + 0.01
        train.append({"first_abundances": np.full(5, 0.0),
                      "latest_abundances": np.full(5, (index % 7 - 3) * 0.01),
                      "first_errors": np.full(5, error)})
    params = fit_probability_parameters(train)
    assert not np.any(params["fallback_to_common_scale"])
    tied = {"first_abundances": np.zeros(5), "latest_abundances": np.zeros(5),
            "first_errors": np.asarray((0.02, 0.02, 0.02, 0.02, 0.02))}
    predictions = predict_pair(tied, params)
    assert all(0.0 <= value <= 1.0 for value in predictions.values())
    altered_repeat = {**tied, "latest_abundances": np.full(5, 100.0)}
    assert predict_pair(altered_repeat, params) == predictions
    fallback_train = train[:99]
    fallback_params = fit_probability_parameters(fallback_train)
    assert np.all(fallback_params["fallback_to_common_scale"])

    # Every test fold is excluded from that fold's parameter fitting.
    pairs = []
    for fold in range(FOLD_COUNT):
        for index in range(105):
            pairs.append(_synthetic_pair(fold, index, late_positive=(index % 2 == 0),
                                         error_scale=0.01 + (index % 20) * 0.001))
    eval_result = _evaluate(pairs)
    assert eval_result["support_gate"]["passed"]
    assert all(row["training_pairs"] == 4 * 105 and row["heldout_pairs"] == 105 for row in eval_result["per_fold"])
    assert all(row["heldout_repeat_positives"] == 53 for row in eval_result["per_fold"])
    assert all(row["same_heldout_objects_in_all_arms"] for row in eval_result["per_fold"])
    assert 0.0 <= eval_result["equal_fold_brier"]["common"] <= 1.0
    assert eval_result["gain_common_over_hard"]["equal_fold_brier_gain"] > 0.0
    assert abs(_brier(np.asarray((0.0, 1.0)), np.asarray((0.2, 0.8))) - 0.04) < 1e-12
    assert _auc(np.asarray((0.0, 1.0)), np.asarray((0.2, 0.8))) == 1.0
    assert _reliability(np.asarray((0.0, 1.0)), np.asarray((0.10, 0.99)))[1]["count"] == 1

    # Duplicate spectrum IDs are removed as a whole before any quality rule.
    sid_counts = Counter((101, 101, 102))
    unique_sids = {sid for sid, count in sid_counts.items() if count == 1}
    assert unique_sids == {102}

    def make_raw_visit(source_id: int, spectrum_id: int, *, flag_sp: int = 0) -> dict[str, Any]:
        row = {name: 0.0 for name in REQUIRED_COLUMNS}
        row.update({"gaiadr3_source_id": source_id, "sobject_id": spectrum_id,
                    "flag_sp": flag_sp, "snr_px_ccd3": 40.0, "teff": 5700.0, "logg": 4.4})
        for value_name in ABUNDANCE_COLUMNS:
            row[value_name] = 0.0
        for error_name in ERROR_COLUMNS:
            row[error_name] = 0.02
        for flag_name in ABUNDANCE_FLAG_COLUMNS:
            row[flag_name] = 0
        return row

    star_id = ((1 * children_per_parent + 777) << 35) + 99
    duplicate_spectrum_id = 140117004301057
    raw_visits = [
        make_raw_visit(star_id, 140116004301057),
        make_raw_visit(star_id, duplicate_spectrum_id, flag_sp=0),
        make_raw_visit(star_id, duplicate_spectrum_id, flag_sp=1),
        make_raw_visit(star_id, 140118004301057),
        make_raw_visit(star_id + 1, 150201004301057),
        make_raw_visit(star_id + 1, 150201004301058),
    ]
    synthetic_columns = {name: np.asarray([row[name] for row in raw_visits]) for name in REQUIRED_COLUMNS}
    synthetic_columns["gaiadr3_source_id"] = synthetic_columns["gaiadr3_source_id"].astype(np.int64)
    synthetic_columns["sobject_id"] = synthetic_columns["sobject_id"].astype(np.int64)
    synthetic_columns["flag_sp"] = synthetic_columns["flag_sp"].astype(np.int32)
    for flag_name in ABUNDANCE_FLAG_COLUMNS:
        synthetic_columns[flag_name] = synthetic_columns[flag_name].astype(np.int32)
    synthetic_pairs, synthetic_counts = assemble_pairs(synthetic_columns)
    assert len(synthetic_pairs) == 1
    assert synthetic_pairs[0]["first_date"] == date(2014, 1, 16)
    assert synthetic_pairs[0]["latest_date"] == date(2014, 1, 18)
    assert synthetic_pairs[0]["fold"] == 1
    assert synthetic_counts["duplicated_spectrum_ids_removed_all_copies"] == 1
    assert synthetic_counts["rows_removed_for_duplicate_spectrum_id"] == 2
    assert synthetic_counts["stars_with_two_or_more_visits_but_earliest_latest_same_utc_night"] == 1

    # Header pin and selected-column FITS reader are exercised only on a
    # temporary synthetic table, never on the downloading real allspec file.
    from astropy.io import fits
    with tempfile.TemporaryDirectory(prefix="asap-p0092-fits-test-") as temp_dir:
        temp = Path(temp_dir)
        synthetic_fits = temp / "synthetic-allspec.fits"
        fits_columns = []
        for name in REQUIRED_COLUMNS:
            values_for_column = synthetic_columns[name]
            if name in ("gaiadr3_source_id", "sobject_id"):
                form = "K"
            elif name == "flag_sp" or name in ABUNDANCE_FLAG_COLUMNS:
                form = "J"
            else:
                form = "D"
            fits_columns.append(fits.Column(name=name, format=form, array=values_for_column))
        fits.BinTableHDU.from_columns(fits_columns).writeto(synthetic_fits)
        synthetic_manifest_path = temp / "manifest.json"
        synthetic_manifest_path.write_text(json.dumps({
            "protocol": "P-0092", "file": synthetic_fits.name,
            "sha256": sha256_file(synthetic_fits),
        }), encoding="utf-8")
        loaded_columns, synthetic_schema = read_selected_arrays(synthetic_fits, synthetic_manifest_path)
        loaded_pairs, _loaded_counts = assemble_pairs(loaded_columns)
        assert synthetic_schema["rows_from_header"] == len(raw_visits)
        assert tuple(loaded_columns) == REQUIRED_COLUMNS
        assert len(loaded_pairs) == 1
        assert loaded_pairs[0]["first_date"] == date(2014, 1, 16)
        assert loaded_pairs[0]["latest_date"] == date(2014, 1, 18)
        del loaded_columns, loaded_pairs
        gc.collect()

    return {
        "synthetic_assertions": 37,
        "real_allspec_abundance_values_read": False,
        "real_allspec_rows_read": False,
        "no_fold_leakage": True,
        "source_ids_or_rows_printed": False,
    }


def run_score(input_path: Path, manifest_path: Path) -> dict:
    arrays, schema = read_selected_arrays(input_path, manifest_path)
    pairs, counts = assemble_pairs(arrays)
    result = score_pairs(pairs, {"file": input_path.name, "sha256": schema["sha256"],
                                 "rows_from_header": schema["rows_from_header"],
                                 "selected_columns": list(REQUIRED_COLUMNS),
                                 "preparation_counts": counts,
                                 "actual_abundance_values_read_only_after_pinned_score": True})
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    modes.add_argument("--schema-check", action="store_true", help="validate pinned FITS header/schema only")
    modes.add_argument("--score", action="store_true", help="run the pinned P-0092 repeated-visit comparison")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    try:
        if args.self_test:
            result = self_test()
        elif args.schema_check:
            result = inspect_schema(args.input, args.manifest)
        else:
            result = run_score(args.input, args.manifest)
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            result["output_file"] = str(args.output)
        print(json.dumps(result, indent=2, allow_nan=False))
        return 0
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
