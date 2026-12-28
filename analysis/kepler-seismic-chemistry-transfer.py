"""P-0042 cross-survey chemistry transfer for a Kepler seismic statistic.

Default mode validates only the two TSV headers. ``--score`` is an explicit
opt-in for the later scored run; the age, mass and PAST planet-count columns
are never selected or decoded by this implementation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_APOKASC = ROOT / ".git/asap-session-inputs/apokasc3-table4.tsv"
DEFAULT_PAST = ROOT / ".git/asap-session-inputs/past2-kepler-table3.tsv"
DEFAULT_HASHES = ROOT / "research/kepler-seismic-input-hashes.json"

APOKASC_COLUMNS = (
    "KIC", "EvolSt", "NDNu", "Numax", "DNu", "Teff", "[Fe/H]", "[a/Fe]", "_RA", "_DE",
)
PAST_COLUMNS = ("KIC", "kmag", "Fe/H", "a/Fe")
BASE_FEATURE_NAMES = ("log10_Numax", "log10_Numax_squared", "APOKASC_Teff_K", "PAST_Kp_mag")
MODEL_FEATURES = {
    "base": BASE_FEATURE_NAMES,
    "iron": BASE_FEATURE_NAMES + ("FeH_dex",),
    "joint": BASE_FEATURE_NAMES + ("FeH_dex", "alpha_dex"),
}
FOLD_NAMES = {
    0: "RA_low_Dec_low",
    1: "RA_low_Dec_high",
    2: "RA_high_Dec_low",
    3: "RA_high_Dec_high",
}


def fail(message: str) -> None:
    raise ValueError(message)


def _decode(raw: bytes, where: str) -> str:
    try:
        return raw.decode("ascii").strip()
    except UnicodeDecodeError as exc:
        fail(f"non-ASCII field in {where}")
        raise exc


def _header(path: Path, label: str, required: tuple[str, ...]) -> tuple[list[str], dict[str, int]]:
    with path.open("rb") as stream:
        for raw in stream:
            if not raw.strip() or raw.lstrip().startswith(b"#"):
                continue
            names = [_decode(field, f"{label} header") for field in raw.rstrip(b"\r\n").split(b"\t")]
            if len(names) != len(set(names)):
                fail(f"{label} TSV header has duplicate names")
            missing = [name for name in required if name not in names]
            if missing:
                fail(f"{label} TSV is missing required columns: {', '.join(missing)}")
            return names, {name: names.index(name) for name in required}
    fail(f"{label} TSV has no non-comment header")


def _selected_tsv_fields(raw: bytes, wanted: dict[str, int], label: str) -> dict[str, str]:
    """Decode only requested column slices; excluded columns stay opaque bytes."""
    index_to_name = {index: name for name, index in wanted.items()}
    values: dict[str, str] = {}
    start = 0
    index = 0
    line = raw.rstrip(b"\r\n")
    for pos, byte in enumerate(line):
        if byte == 9:
            name = index_to_name.get(index)
            if name is not None:
                values[name] = _decode(line[start:pos], f"{label}.{name}")
            index += 1
            start = pos + 1
    name = index_to_name.get(index)
    if name is not None:
        values[name] = _decode(line[start:], f"{label}.{name}")
    return values if len(values) == len(wanted) else {}


def read_selected_tsv(path: Path, label: str, required: tuple[str, ...]) -> tuple[list[dict[str, str]], dict]:
    header, wanted = _header(path, label, required)
    records: list[dict[str, str]] = []
    row_count = 0
    with path.open("rb") as stream:
        passed_header = False
        for raw in stream:
            if not passed_header:
                if raw.strip() and not raw.lstrip().startswith(b"#"):
                    passed_header = True
                continue
            if not raw.strip() or raw.lstrip().startswith(b"#"):
                continue
            if raw.rstrip(b"\r\n").count(b"\t") + 1 != len(header):
                fail(f"{label} TSV row has a different field count from its header")
            selected = _selected_tsv_fields(raw, wanted, label)
            if selected:
                records.append(selected)
                row_count += 1
    return records, {
        "header_columns": len(header),
        "selected_fields": list(required),
        "selected_rows": row_count,
        "excluded_columns_decoded": False,
    }


def check_headers(apokasc_path: Path, past_path: Path) -> dict:
    apokasc_header, _ = _header(apokasc_path, "APOKASC-3", APOKASC_COLUMNS)
    past_header, _ = _header(past_path, "PAST-II", PAST_COLUMNS)
    forbidden = {"AgeCat", "AgeRGB", "AgeRC", "Mass", "e_Mass", "Np"}
    selected = set(APOKASC_COLUMNS) | set(PAST_COLUMNS)
    if selected & forbidden:
        fail("forbidden age, mass, or planet-count field entered the selected schema")
    return {
        "protocol": "P-0042",
        "mode": "header_only",
        "apokasc_header_columns": len(apokasc_header),
        "apokasc_selected_fields": list(APOKASC_COLUMNS),
        "past_header_columns": len(past_header),
        "past_selected_fields": list(PAST_COLUMNS),
        "age_mass_and_planet_count_values_read": False,
        "seismic_row_values_read": False,
    }


def _float_or_none(value: str | float | int | None) -> float | None:
    try:
        number = float(str(value).strip())
        return number if math.isfinite(number) else None
    except (TypeError, ValueError, OverflowError):
        return None


def _int_or_none(value: str | float | int | None) -> int | None:
    number = _float_or_none(value)
    if number is None or not number.is_integer():
        return None
    return int(number)


def _kic(record: dict[str, str]) -> int | None:
    return _int_or_none(record.get("KIC"))


def _unique_by_kic(records: Iterable[dict[str, str]], label: str) -> tuple[dict[int, dict[str, str]], dict]:
    counts: dict[int, int] = {}
    keyed: list[tuple[int, dict[str, str]]] = []
    invalid = 0
    for record in records:
        key = _kic(record)
        if key is None:
            invalid += 1
            continue
        counts[key] = counts.get(key, 0) + 1
        keyed.append((key, record))
    duplicate = {key for key, count in counts.items() if count > 1}
    unique = {key: record for key, record in keyed if key not in duplicate}
    return unique, {
        "input_rows": len(keyed) + invalid,
        "invalid_kic_rows": invalid,
        "duplicate_kic_keys": len(duplicate),
        "rows_removed_for_duplicate_kic": sum(counts[key] for key in duplicate),
        "unique_kic_rows": len(unique),
        "side": label,
    }


def _in_range(value: float | None, low: float, high: float) -> bool:
    return value is not None and low <= value <= high


def _eligible_pair(apokasc: dict[str, str], past: dict[str, str]) -> dict | None:
    state = apokasc.get("EvolSt", "").strip().upper()
    accepted_dnu = _float_or_none(apokasc.get("NDNu"))
    numax = _float_or_none(apokasc.get("Numax"))
    dnu = _float_or_none(apokasc.get("DNu"))
    teff = _float_or_none(apokasc.get("Teff"))
    ra = _float_or_none(apokasc.get("_RA"))
    dec = _float_or_none(apokasc.get("_DE"))
    apogee_feh = _float_or_none(apokasc.get("[Fe/H]"))
    apogee_alpha = _float_or_none(apokasc.get("[a/Fe]"))
    lamost_feh = _float_or_none(past.get("Fe/H"))
    lamost_alpha = _float_or_none(past.get("a/Fe"))
    kp = _float_or_none(past.get("kmag"))
    if not (
        state == "RGB"
        and accepted_dnu is not None and accepted_dnu >= 5
        and _in_range(numax, 10.0, 200.0)
        and dnu is not None and dnu > 0
        and _in_range(teff, 3800.0, 5500.0)
        and kp is not None
        and ra is not None and dec is not None
        and _in_range(apogee_feh, -1.0, 0.5)
        and _in_range(lamost_feh, -1.0, 0.5)
        and _in_range(apogee_alpha, -0.2, 0.4)
        and _in_range(lamost_alpha, -0.2, 0.4)
    ):
        return None
    log_numax = math.log10(numax)
    return {
        "y": math.log10(dnu),
        "log_numax": log_numax,
        "log_numax_squared": log_numax * log_numax,
        "teff": teff,
        "kp": kp,
        "apogee_feh": apogee_feh,
        "apogee_alpha": apogee_alpha,
        "lamost_feh": lamost_feh,
        "lamost_alpha": lamost_alpha,
        "ra": ra,
        "dec": dec,
    }


def prepare_population(apokasc_records: list[dict[str, str]], past_records: list[dict[str, str]]) -> tuple[list[dict], dict]:
    apokasc, apokasc_counts = _unique_by_kic(apokasc_records, "APOKASC-3")
    past, past_counts = _unique_by_kic(past_records, "PAST-II")
    overlap_keys = sorted(set(apokasc) & set(past))
    eligible = []
    for key in overlap_keys:
        pair = _eligible_pair(apokasc[key], past[key])
        if pair is not None:
            eligible.append(pair)
    return eligible, {
        "apokasc": apokasc_counts,
        "past": past_counts,
        "unique_kic_overlap": len(overlap_keys),
        "eligible_matched_stars": len(eligible),
        "age_mass_and_planet_count_values_read": False,
    }


def assign_spatial_folds(rows: list[dict]) -> tuple[list[int], dict]:
    if not rows:
        fail("cannot define median-coordinate folds without eligible matched stars")
    median_ra = float(np.median([row["ra"] for row in rows]))
    median_dec = float(np.median([row["dec"] for row in rows]))
    folds = [2 * int(row["ra"] >= median_ra) + int(row["dec"] >= median_dec) for row in rows]
    counts = {str(fold): folds.count(fold) for fold in range(4)}
    return folds, {
        "median_ra_deg": median_ra,
        "median_dec_deg": median_dec,
        "median_equality_goes_to_upper_split": True,
        "fold_names": {str(key): value for key, value in FOLD_NAMES.items()},
        "fold_counts": counts,
    }


def feature_vector(row: dict, chemistry: str, model: str) -> np.ndarray:
    values = [row["log_numax"], row["log_numax_squared"], row["teff"], row["kp"]]
    if model in ("iron", "joint"):
        values.append(row[f"{chemistry}_feh"])
    if model == "joint":
        values.append(row[f"{chemistry}_alpha"])
    return np.asarray(values, dtype=float)


def feature_matrix(rows: list[dict], chemistry: str, model: str) -> np.ndarray:
    width = len(MODEL_FEATURES[model])
    if not rows:
        return np.empty((0, width), dtype=float)
    return np.vstack([feature_vector(row, chemistry, model) for row in rows])


def fit_ols(train_x: np.ndarray, train_y: np.ndarray) -> dict:
    if not len(train_y) or train_x.ndim != 2 or len(train_x) != len(train_y):
        return {"status": "blocked", "reason": "empty or misaligned training arrays"}
    center = train_x.mean(axis=0)
    raw_scale = train_x.std(axis=0)
    zero_scale = [int(index) for index in np.flatnonzero(raw_scale == 0)]
    scale = np.where(raw_scale > 0, raw_scale, 1.0)
    design = np.column_stack((np.ones(len(train_x)), (train_x - center) / scale))
    coefficient, _residuals, rank, _singular = np.linalg.lstsq(design, train_y, rcond=None)
    if rank != design.shape[1]:
        return {
            "status": "blocked",
            "reason": "rank-deficient standardized design; no replacement fit",
            "rank": int(rank),
            "design_columns": int(design.shape[1]),
            "center": center,
            "scale": scale,
            "zero_scale_feature_indices": zero_scale,
        }
    return {
        "status": "fit",
        "coefficient": coefficient,
        "center": center,
        "scale": scale,
        "rank": int(rank),
        "design_columns": int(design.shape[1]),
        "zero_scale_feature_indices": zero_scale,
    }


def predict_ols(fit: dict, x: np.ndarray) -> np.ndarray:
    if fit.get("status") != "fit":
        raise ValueError("cannot predict from a blocked OLS fit")
    design = np.column_stack((np.ones(len(x)), (x - fit["center"]) / fit["scale"]))
    return design @ fit["coefficient"]


def score_prediction(actual: np.ndarray, predicted: np.ndarray) -> dict:
    residual = predicted - actual
    return {
        "n": int(len(actual)),
        "mae_dex": float(np.mean(np.abs(residual))),
        "bias_predicted_minus_observed_dex": float(np.mean(residual)),
        "remaining_scatter_std_dex": float(np.std(residual)),
        "residual_rms_dex": float(np.sqrt(np.mean(residual * residual))),
    }


def chemistry_offset(rows: list[dict]) -> dict | None:
    if not rows:
        return None
    offsets = {
        "iron_apogee_minus_lamost_dex": np.asarray([row["apogee_feh"] - row["lamost_feh"] for row in rows]),
        "alpha_apogee_minus_lamost_dex": np.asarray([row["apogee_alpha"] - row["lamost_alpha"] for row in rows]),
    }
    return {
        name: {"mean": float(np.mean(values)), "median": float(np.median(values)),
               "standard_deviation": float(np.std(values))}
        for name, values in offsets.items()
    }


def _fold_gain(scores: dict, baseline: str, candidate: str) -> dict:
    gains = {}
    for fold in range(4):
        base = scores[str(fold)].get(baseline)
        model = scores[str(fold)].get(candidate)
        gains[str(fold)] = (None if base is None or model is None
                            else float(base["mae_dex"] - model["mae_dex"]))
    valid = [value for value in gains.values() if value is not None]
    return {
        "mae_gain_dex_by_fold": gains,
        "equal_fold_mean_mae_gain_dex": float(np.mean(valid)) if len(valid) == 4 else None,
        "positive_fold_wins": sum(value > 0 for value in valid) if len(valid) == 4 else None,
    }


def cross_validate(rows: list[dict]) -> dict:
    folds, fold_meta = assign_spatial_folds(rows)
    y = np.asarray([row["y"] for row in rows], dtype=float)
    fold_scores: dict[str, dict] = {str(fold): {} for fold in range(4)}
    ranks: dict[str, dict] = {str(fold): {} for fold in range(4)}
    chemistry_offsets = {"all": chemistry_offset(rows)}
    for fold in range(4):
        train = [row for row, assignment in zip(rows, folds) if assignment != fold]
        test = [row for row, assignment in zip(rows, folds) if assignment == fold]
        fold_meta["fold_counts"][str(fold)] = len(test)
        chemistry_offsets[FOLD_NAMES[fold]] = chemistry_offset(test)
        test_y = np.asarray([row["y"] for row in test], dtype=float)
        fits: dict[str, dict] = {}

        for chemistry, model_name in (("apogee", "base"), ("apogee", "iron"), ("apogee", "joint"),
                                      ("lamost", "iron"), ("lamost", "joint")):
            name = f"{chemistry}_{model_name}"
            train_x = feature_matrix(train, chemistry, model_name)
            test_x = feature_matrix(test, chemistry, model_name)
            fit = fit_ols(train_x, np.asarray([row["y"] for row in train], dtype=float))
            fits[name] = fit
            ranks[str(fold)][name] = {
                "status": fit["status"],
                "rank": fit.get("rank"),
                "design_columns": fit.get("design_columns"),
                "reason": fit.get("reason"),
                "training_center": fit["center"].tolist() if "center" in fit else None,
                "training_population_scale": fit["scale"].tolist() if "scale" in fit else None,
                "zero_scale_feature_indices": fit.get("zero_scale_feature_indices", []),
                "coefficients_intercept_then_features": (
                    fit["coefficient"].tolist() if fit.get("status") == "fit" else None
                ),
            }
            if fit["status"] == "fit" and len(test):
                fold_scores[str(fold)][name] = score_prediction(test_y, predict_ols(fit, test_x))
            else:
                fold_scores[str(fold)][name] = None

        # Preserve APOGEE coefficients, center and scale while replacing only
        # the chemistry measurements by their LAMOST values.
        for model_name in ("iron", "joint"):
            name = f"transfer_lamost_{model_name}"
            apogee_fit = fits[f"apogee_{model_name}"]
            test_x = feature_matrix(test, "lamost", model_name)
            ranks[str(fold)][name] = {
                "status": apogee_fit["status"],
                "rank": apogee_fit.get("rank"),
                "design_columns": apogee_fit.get("design_columns"),
                "reason": apogee_fit.get("reason"),
                "uses_apogee_coefficients_and_scaling": True,
                "cross_survey_correction_fit": False,
                "training_center": apogee_fit["center"].tolist() if "center" in apogee_fit else None,
                "training_population_scale": apogee_fit["scale"].tolist() if "scale" in apogee_fit else None,
                "zero_scale_feature_indices": apogee_fit.get("zero_scale_feature_indices", []),
                "coefficients_intercept_then_features": (
                    apogee_fit["coefficient"].tolist() if apogee_fit.get("status") == "fit" else None
                ),
            }
            if apogee_fit["status"] == "fit" and len(test):
                fold_scores[str(fold)][name] = score_prediction(test_y, predict_ols(apogee_fit, test_x))
            else:
                fold_scores[str(fold)][name] = None

    gain_primary = _fold_gain(fold_scores, "apogee_iron", "apogee_joint")
    gain_transport = _fold_gain(fold_scores, "transfer_lamost_iron", "transfer_lamost_joint")
    gain_lamost_diagnostic = _fold_gain(fold_scores, "lamost_iron", "lamost_joint")
    # Counts and eligibility are computed directly from the fixed assignments.
    support = {str(fold): sum(assignment == fold for assignment in folds) for fold in range(4)}
    support_gate = all(count >= 40 for count in support.values())
    primary_gate = bool(
        support_gate
        and gain_primary["equal_fold_mean_mae_gain_dex"] is not None
        and gain_primary["equal_fold_mean_mae_gain_dex"] >= 0.002
        and gain_primary["positive_fold_wins"] >= 3
    )
    transport_gate = bool(
        support_gate
        and gain_transport["equal_fold_mean_mae_gain_dex"] is not None
        and gain_transport["equal_fold_mean_mae_gain_dex"] >= 0.002
        and gain_transport["positive_fold_wins"] >= 3
    )
    return {
        "eligible_rows": len(rows),
        "fold_definition": fold_meta,
        "fold_support_at_least_40": {"counts": support, "passed": support_gate},
        "chemistry_offsets_dex": chemistry_offsets,
        "scores_by_heldout_fold": fold_scores,
        "rank_checks_by_heldout_fold": ranks,
        "apogee_joint_vs_apogee_iron": gain_primary,
        "transport_joint_vs_transport_iron": gain_transport,
        "separately_fit_lamost_joint_vs_iron_diagnostic": gain_lamost_diagnostic,
        "primary_gate_passed": primary_gate,
        "transport_gate_passed": transport_gate,
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run_score(apokasc_path: Path, past_path: Path, hashes_path: Path) -> dict:
    expected = json.loads(hashes_path.read_text(encoding="utf-8"))
    hashes = {}
    for path in (apokasc_path, past_path):
        if path.name not in expected:
            fail(f"hash manifest missing {path.name}")
        actual = _sha256(path)
        if actual != expected[path.name]:
            fail(f"SHA-256 mismatch for {path.name}")
        hashes[path.name] = actual
    apokasc_records, apokasc_schema = read_selected_tsv(apokasc_path, "APOKASC-3", APOKASC_COLUMNS)
    past_records, past_schema = read_selected_tsv(past_path, "PAST-II", PAST_COLUMNS)
    rows, overlap = prepare_population(apokasc_records, past_records)
    result = cross_validate(rows)
    return {
        "protocol": "P-0042",
        "scope": "predictive information about observed oscillation scale; not age inference",
        "selection_rules": {
            "join": "exact KIC; remove every key duplicated within either source",
            "apokasc_evolutionary_state": "RGB",
            "minimum_accepted_DNu_determinations": 5,
            "Numax_microhertz_inclusive": [10, 200],
            "DNu_microhertz": "positive finite",
            "APOKASC_Teff_K_inclusive": [3800, 5500],
            "finite_required": ["PAST Kp", "APOKASC RA", "APOKASC Dec"],
            "APOGEE_and_LAMOST_FeH_dex_inclusive": [-1.0, 0.5],
            "APOGEE_and_LAMOST_alpha_dex_inclusive": [-0.2, 0.4],
            "folds": "median RA and Dec intersections; equality is assigned to upper side",
        },
        "feature_definitions": {
            "base": ["log10(Numax / microhertz)", "log10(Numax / microhertz)^2",
                     "APOKASC Teff in K", "PAST kmag (Kepler magnitude)"],
            "iron": ["base", "survey-specific Fe/H"],
            "joint": ["base", "survey-specific Fe/H", "survey-specific alpha/Fe"],
            "target": "log10(DNu / microhertz)",
        },
        "sha256": hashes,
        "selected_schema": {"APOKASC-3": apokasc_schema, "PAST-II": past_schema},
        "overlap_and_restrictions": overlap,
        "cross_validation": result,
        "excluded_fields": {
            "APOKASC_age_and_mass_columns_decoded": False,
            "PAST_Np_column_decoded": False,
        },
        "interpretation_limit": "Shared light curves can correlate Numax and DNu errors; the sample is quality-selected and confined to Kepler's field.",
    }


def _synthetic_row(kic: int, ra: float, dec: float, index: int, chemistry_offset: float = 0.0) -> dict:
    numax = 20.0 + 0.8 * (index % 45) + 0.13 * (ra + 1.0) + 0.07 * (dec + 1.0)
    log_numax = math.log10(numax)
    apogee_feh = -0.7 + 0.025 * (index % 50) + 0.04 * ra
    apogee_alpha = -0.1 + 0.008 * (index % 50) - 0.02 * dec
    lamost_feh = apogee_feh + chemistry_offset
    lamost_alpha = apogee_alpha - chemistry_offset / 2
    return {
        "y": 0.45 + 0.18 * log_numax + 0.03 * log_numax * log_numax
             + 0.00006 * (4500 + 3 * index) + 0.012 * (9 + index % 8)
             + 0.16 * apogee_feh + 0.08 * apogee_alpha + 0.0002 * math.sin(index),
        "log_numax": log_numax,
        "log_numax_squared": log_numax * log_numax,
        "teff": 4500.0 + 3 * index,
        "kp": 9.0 + index % 8,
        "apogee_feh": apogee_feh,
        "apogee_alpha": apogee_alpha,
        "lamost_feh": lamost_feh,
        "lamost_alpha": lamost_alpha,
        "ra": ra,
        "dec": dec,
    }


def self_test() -> dict:
    # Synthetic TSV rows carry conspicuous forbidden values; the parser must
    # return only selected fields and never decode those columns.
    import tempfile

    with tempfile.TemporaryDirectory() as temporary:
        folder = Path(temporary)
        apokasc_path = folder / "apokasc.tsv"
        past_path = folder / "past.tsv"
        apokasc_header = ["KIC", "EvolSt", "NDNu", "Numax", "DNu", "Teff", "[Fe/H]", "[a/Fe]", "_RA", "_DE", "Mass", "AgeRGB"]
        past_header = ["KIC", "kmag", "Fe/H", "a/Fe", "Np"]
        apokasc_path.write_text(
            "# synthetic schema\n" + "\t".join(apokasc_header) + "\n"
            + "7\tRGB\t5\t40\t4\t4700\t-0.1\t0.05\t10\t20\tMASS_SECRET\tAGE_SECRET\n",
            encoding="ascii",
        )
        past_path.write_text(
            "# synthetic schema\n" + "\t".join(past_header) + "\n"
            + "7\t11\t-0.1\t0.05\tNP_SECRET\n",
            encoding="ascii",
        )
        apokasc, apokasc_meta = read_selected_tsv(apokasc_path, "APOKASC-3", APOKASC_COLUMNS)
        past, past_meta = read_selected_tsv(past_path, "PAST-II", PAST_COLUMNS)
        assert set(apokasc[0]) == set(APOKASC_COLUMNS) and set(past[0]) == set(PAST_COLUMNS)
        assert not any("SECRET" in value for record in (*apokasc, *past) for value in record.values())
        assert apokasc_meta["header_columns"] == len(apokasc_header) and past_meta["header_columns"] == len(past_header)

    # Duplicate KIC keys on either side are wholly excluded from the join.
    ap_rows = [
        {"KIC": "1", "EvolSt": "RGB", "NDNu": "5", "Numax": "40", "DNu": "4", "Teff": "4700", "[Fe/H]": "-0.1", "[a/Fe]": "0.05", "_RA": "0", "_DE": "0"},
        {"KIC": "2", "EvolSt": "RGB", "NDNu": "5", "Numax": "40", "DNu": "4", "Teff": "4700", "[Fe/H]": "-0.1", "[a/Fe]": "0.05", "_RA": "0", "_DE": "0"},
        {"KIC": "2", "EvolSt": "RGB", "NDNu": "5", "Numax": "40", "DNu": "4", "Teff": "4700", "[Fe/H]": "-0.1", "[a/Fe]": "0.05", "_RA": "0", "_DE": "0"},
    ]
    past_rows = [
        {"KIC": "1", "kmag": "11", "Fe/H": "-0.1", "a/Fe": "0.05"},
        {"KIC": "2", "kmag": "11", "Fe/H": "-0.1", "a/Fe": "0.05"},
    ]
    joined, overlap = prepare_population(ap_rows, past_rows)
    assert len(joined) == 1 and overlap["apokasc"]["rows_removed_for_duplicate_kic"] == 2

    # Every median-equal coordinate goes to the upper side and each point has
    # a single deterministic fold.
    fold_rows = [_synthetic_row(i, 0.0, 0.0, i) for i in range(4)]
    folds, metadata = assign_spatial_folds(fold_rows)
    assert folds == [3, 3, 3, 3]
    assert metadata["median_equality_goes_to_upper_split"]

    # The four-fold synthetic design has full-rank controls, a valid direct
    # APOGEE fit, and a distinct LAMOST-chemistry transport prediction.
    synthetic = []
    for ra in (-1.0, 0.0, 1.0):
        for dec in (-1.0, 0.0, 1.0):
            for index in range(40):
                synthetic.append(_synthetic_row(0, ra, dec, index, 0.12))
    fit_x = np.vstack([feature_vector(row, "apogee", "joint") for row in synthetic[:-40]])
    fit_y = np.asarray([row["y"] for row in synthetic[:-40]])
    fit = fit_ols(fit_x, fit_y)
    assert fit["status"] == "fit" and fit["rank"] == fit["design_columns"]
    apogee_test = feature_vector(synthetic[-1], "apogee", "joint").reshape(1, -1)
    lamost_test = feature_vector(synthetic[-1], "lamost", "joint").reshape(1, -1)
    assert np.isfinite(predict_ols(fit, apogee_test)[0]) and np.isfinite(predict_ols(fit, lamost_test)[0])
    assert abs(predict_ols(fit, apogee_test)[0] - predict_ols(fit, lamost_test)[0]) > 1e-8

    # Constant standardized columns stay centered and explicitly rank-block.
    blocked = fit_ols(np.ones((8, 2)), np.arange(8, dtype=float))
    assert blocked["status"] == "blocked" and blocked["rank"] < blocked["design_columns"]

    # Full synthetic replay checks fold isolation, all model families, and the
    # transport comparator without reading either real input file.
    replay = cross_validate(synthetic)
    assert replay["eligible_rows"] == 360
    assert set(replay["scores_by_heldout_fold"]) == {"0", "1", "2", "3"}
    assert replay["fold_support_at_least_40"]["passed"]
    assert all(replay["rank_checks_by_heldout_fold"][str(fold)]["apogee_joint"]["status"] == "fit"
               for fold in range(4))
    assert replay["scores_by_heldout_fold"]["0"]["transfer_lamost_joint"] is not None
    return {
        "synthetic_assertions": 12,
        "real_input_rows_read": False,
        "forbidden_age_mass_planet_fields_decoded": False,
        "scores_are_synthetic_only": True,
    }


def run_headers(apokasc_path: Path, past_path: Path) -> dict:
    return check_headers(apokasc_path, past_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apokasc", type=Path, default=DEFAULT_APOKASC)
    parser.add_argument("--past", type=Path, default=DEFAULT_PAST)
    parser.add_argument("--hashes", type=Path, default=DEFAULT_HASHES)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    parser.add_argument("--score", action="store_true", help="explicitly read selected real rows and score P-0042")
    args = parser.parse_args()
    if args.self_test:
        result = self_test()
    elif args.score:
        result = run_score(args.apokasc, args.past, args.hashes)
    else:
        result = run_headers(args.apokasc, args.past)
    print(json.dumps(result, indent=2, allow_nan=False))
