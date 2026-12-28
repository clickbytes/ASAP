#!/usr/bin/env python3
"""Frozen P-0093 cross-host oxygen calibration comparison.

The score path reads only the pinned, allowlisted TSV projection of the
Brazzini et al. PHANGS-MUSE catalog. ``--self-test`` uses an in-memory fixture.
No individual measured row, position, prediction, or residual is written.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
import time
from collections import Counter
from pathlib import Path
from typing import Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_PATH = ROOT / ".git/asap-session-inputs/phangs-brazzini-auroral-catalog.tsv"
MANIFEST_PATH = ROOT / "research/phangs-auroral-host-transfer-input-hashes.json"
PROTOCOL = "P-0093"
INPUT_FIELDS = (
    "Galaxy",
    "ID",
    "FHb",
    "e_FHb",
    "FHa",
    "e_FHa",
    "FOIII5007",
    "e_FOIII5007",
    "FNII6584",
    "e_FNII6584",
    "FSII6717",
    "e_FSII6717",
    "FSII6731",
    "e_FSII6731",
    "A(O)",
    "e_A(O)",
    "FNII5756",
    "e_FNII5756",
)
NUMERIC_FIELDS = INPUT_FIELDS[2:]
SN_LINES = (
    ("FHb", "e_FHb"),
    ("FHa", "e_FHa"),
    ("FOIII5007", "e_FOIII5007"),
    ("FNII6584", "e_FNII6584"),
    ("FSII6717", "e_FSII6717"),
    ("FSII6731", "e_FSII6731"),
)
FLUX_ERROR_FIELDS = tuple(field for pair in SN_LINES for field in pair)
SN_MIN = 5.0
RIDGE_STRENGTH = 1.0
MIN_EVAL_HOSTS = 6
MIN_SCORED_REGIONS = 45
MIN_TRAINING_ROWS = 30
MIN_REGIONS_PER_EVAL_HOST = 4
MIN_GAIN_DEX = 0.025
BOOTSTRAP_DRAWS = 20_000
BOOTSTRAP_SEED = 93001


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_input_pin(input_path: Path, manifest_path: Path) -> dict:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("P-0093 manifest must be a JSON object")
    if manifest.get("protocol") != PROTOCOL:
        raise ValueError("input manifest protocol is not P-0093")
    if manifest.get("file") != input_path.name:
        raise ValueError("input manifest names a different TSV basename")
    expected = manifest.get("sha256")
    if not isinstance(expected, str) or re.fullmatch(r"[0-9a-fA-F]{64}", expected) is None:
        raise ValueError("input manifest must pin a 64-digit SHA-256")
    if sha256_file(input_path) != expected.lower():
        raise ValueError("P-0093 catalog TSV SHA-256 differs from its manifest")
    rows_metadata = manifest.get("rows_metadata")
    if rows_metadata is not None and (not isinstance(rows_metadata, int) or rows_metadata < 0):
        raise ValueError("manifest rows_metadata must be a nonnegative integer when present")
    return manifest


def _header_tokens(line: str) -> list[str]:
    tokens = next(csv.reader([line], delimiter="\t"))
    normalized = [token.strip() for token in tokens]
    if normalized:
        normalized[0] = normalized[0].lstrip("#").strip()
    return normalized


def _is_divider(line: str) -> bool:
    return bool(re.fullmatch(r"[\s\-+=|_]+", line))


def _float_or_nan(value: str) -> float:
    token = value.strip()
    if token.lower() in {"", "-", "--", "---", "...", "null", "none", "nan", "n/a"}:
        return math.nan
    try:
        return float(token.replace("D", "E").replace("d", "e"))
    except ValueError:
        return math.nan


def parse_tsv(text: str) -> tuple[list[dict], dict]:
    """Find the exact projected header and parse data rows after VizieR preamble."""
    lines = text.splitlines()
    header_index = None
    for index, line in enumerate(lines):
        if _header_tokens(line) == list(INPUT_FIELDS):
            header_index = index
            break
    if header_index is None:
        raise ValueError("TSV does not contain the exact P-0093 allowlist header")

    records: list[dict] = []
    skipped_after_header = 0
    units_row_skipped = False
    for row_index in range(header_index + 1, len(lines)):
        line_number = row_index + 1
        line = lines[row_index]
        if not line.strip() or line.lstrip().startswith("#") or _is_divider(line):
            skipped_after_header += 1
            continue
        tokens = next(csv.reader([line], delimiter="\t"))
        if (
            row_index == header_index + 1
            and len(tokens) == len(INPUT_FIELDS)
            and not tokens[0].strip()
            and not tokens[1].strip()
            and row_index + 1 < len(lines)
            and _is_divider(lines[row_index + 1])
        ):
            # VizieR emits one unlabeled units row directly after this header.
            # Its blank identity fields are accepted only in this exact slot,
            # followed immediately by the export divider.
            units_row_skipped = True
            skipped_after_header += 1
            continue
        if len(tokens) != len(INPUT_FIELDS):
            if "\t" not in line:
                skipped_after_header += 1
                continue
            raise ValueError(f"line {line_number} has {len(tokens)} fields; expected {len(INPUT_FIELDS)}")
        tokens = [token.strip() for token in tokens]
        if tokens[0] in {"Galaxy", "A7", "---"} or tokens[1] in {"ID", "I4", "---"}:
            skipped_after_header += 1
            continue
        galaxy = tokens[0]
        if not galaxy:
            raise ValueError(f"line {line_number} has an empty Galaxy identity")
        try:
            region_id = int(tokens[1])
        except ValueError as error:
            raise ValueError(f"line {line_number} has a non-integer region ID") from error
        record = {"Galaxy": galaxy, "ID": region_id}
        record.update(
            (field, _float_or_nan(token))
            for field, token in zip(NUMERIC_FIELDS, tokens[2:], strict=True)
        )
        records.append(record)
    return records, {
        "header_line_1based": header_index + 1,
        "units_row_skipped": units_row_skipped,
        "metadata_or_divider_lines_after_header": skipped_after_header,
    }


def remove_all_duplicate_keys(records: list[dict]) -> tuple[list[dict], int, int]:
    counts = Counter((row["Galaxy"], row["ID"]) for row in records)
    duplicate_keys = {key for key, count in counts.items() if count > 1}
    unique = [row for row in records if (row["Galaxy"], row["ID"]) not in duplicate_keys]
    return unique, len(duplicate_keys), len(records) - len(unique)


def selection_filter(records: list[dict]) -> tuple[list[dict], dict]:
    unique, duplicate_key_count, duplicate_row_count = remove_all_duplicate_keys(records)
    selected = []
    bad_label = 0
    bad_flux_or_error = 0
    low_signal_to_noise = 0
    for row in unique:
        if not math.isfinite(row["A(O)"]):
            bad_label += 1
            continue
        if not math.isfinite(row["e_A(O)"]) or row["e_A(O)"] <= 0.0:
            bad_flux_or_error += 1
            continue
        if any(
            not math.isfinite(row[field]) or row[field] <= 0.0
            for field in FLUX_ERROR_FIELDS
        ):
            bad_flux_or_error += 1
            continue
        if any(row[flux] / row[error] < SN_MIN for flux, error in SN_LINES):
            low_signal_to_noise += 1
            continue
        selected.append(row)
    audit = {
        "parsed_rows": len(records),
        "duplicate_key_count_removed_entirely": duplicate_key_count,
        "duplicate_rows_removed": duplicate_row_count,
        "rows_after_duplicate_removal": len(unique),
        "nonfinite_oxygen_label_rows_removed": bad_label,
        "nonpositive_or_nonfinite_required_flux_error_rows_removed": bad_flux_or_error,
        "rows_removed_for_snr_below_5": low_signal_to_noise,
        "eligible_rows": len(selected),
    }
    return selected, audit


def feature_vector(row: dict) -> np.ndarray:
    """Return [A, B, C] using archived fluxes with no second Av correction."""
    log_oiii_hb = math.log10(row["FOIII5007"] / row["FHb"])
    log_nii_ha = math.log10(row["FNII6584"] / row["FHa"])
    log_sii_ha = math.log10((row["FSII6717"] + row["FSII6731"]) / row["FHa"])
    return np.array([log_oiii_hb - log_nii_ha, log_sii_ha, log_nii_ha], dtype=float)


def equal_host_weights(hosts: Iterable[str]) -> np.ndarray:
    host_list = list(hosts)
    if not host_list:
        raise ValueError("cannot weight an empty training sample")
    counts = Counter(host_list)
    host_count = len(counts)
    row_count = len(host_list)
    return np.array([row_count / (host_count * counts[host]) for host in host_list], dtype=float)


def fit_ridge(train_x: np.ndarray, train_y: np.ndarray, train_hosts: list[str], alpha: float = RIDGE_STRENGTH) -> dict:
    train_x = np.asarray(train_x, dtype=float)
    train_y = np.asarray(train_y, dtype=float)
    if train_x.ndim != 2 or train_y.shape != (len(train_x),) or len(train_hosts) != len(train_x):
        raise ValueError("training arrays have incompatible dimensions")
    weights = equal_host_weights(train_hosts)
    mean = np.average(train_x, axis=0, weights=weights)
    variance = np.average((train_x - mean) ** 2, axis=0, weights=weights)
    scale = np.maximum(np.sqrt(np.maximum(variance, 0.0)), 0.01)
    standardized = (train_x - mean) / scale
    design = np.column_stack((np.ones(len(train_x)), standardized))
    weighted_design = design * weights[:, None]
    gram = design.T @ weighted_design
    penalty = np.eye(design.shape[1], dtype=float) * float(alpha)
    penalty[0, 0] = 0.0
    rhs = design.T @ (weights * train_y)
    coefficients = np.linalg.solve(gram + penalty, rhs)
    return {
        "mean": mean,
        "scale": scale,
        "coefficients": coefficients,
        "training_weight_sum": float(weights.sum()),
        "training_row_count": len(train_x),
        "training_host_count": len(set(train_hosts)),
    }


def predict_ridge(model: dict, x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    standardized = (x - model["mean"]) / model["scale"]
    design = np.column_stack((np.ones(len(x)), standardized))
    return design @ model["coefficients"]


def host_fold_indices(hosts: list[str], heldout_host: str) -> tuple[np.ndarray, np.ndarray]:
    host_array = np.asarray(hosts, dtype=object)
    return np.flatnonzero(host_array != heldout_host), np.flatnonzero(host_array == heldout_host)


def percentile_bootstrap_interval(differences: np.ndarray, draws: int = BOOTSTRAP_DRAWS, seed: int = BOOTSTRAP_SEED) -> tuple[float, float]:
    differences = np.asarray(differences, dtype=float)
    if differences.ndim != 1 or len(differences) == 0:
        raise ValueError("paired host bootstrap needs at least one difference")
    rng = np.random.Generator(np.random.PCG64(seed))
    indices = rng.integers(0, len(differences), size=(draws, len(differences)))
    means = np.mean(differences[indices], axis=1)
    low, high = np.quantile(means, [0.025, 0.975])
    return float(low), float(high)


def _mae_and_bias(predicted: np.ndarray, truth: np.ndarray) -> tuple[float, float]:
    error = np.asarray(predicted, dtype=float) - np.asarray(truth, dtype=float)
    return float(np.mean(np.abs(error))), float(np.mean(error))


def evaluate_cross_host(records: list[dict]) -> dict:
    """Run fixed leave-one-host-out folds and emit only host-aggregated metrics."""
    counts = Counter(row["Galaxy"] for row in records)
    eval_hosts = sorted(host for host, count in counts.items() if count >= MIN_REGIONS_PER_EVAL_HOST)
    scored_regions = sum(counts[host] for host in eval_hosts)
    if len(eval_hosts) < MIN_EVAL_HOSTS:
        raise ValueError(f"P-0093 requires at least {MIN_EVAL_HOSTS} scored hosts; found {len(eval_hosts)}")
    if scored_regions < MIN_SCORED_REGIONS:
        raise ValueError(f"P-0093 requires at least {MIN_SCORED_REGIONS} scored regions; found {scored_regions}")

    records_hosts = [row["Galaxy"] for row in records]
    x_all = np.stack([feature_vector(row) for row in records])
    y_all = np.array([row["A(O)"] for row in records], dtype=float)
    host_metrics = []
    heldout_direct_errors = []
    pooled_signed_errors = {"baseline_A": [], "richer_ABC": [], "training_mean": []}
    for host in eval_hosts:
        train_idx, test_idx = host_fold_indices(records_hosts, host)
        if len(train_idx) < MIN_TRAINING_ROWS:
            raise ValueError(
                f"P-0093 host holdout {host!r} has only {len(train_idx)} training rows; need {MIN_TRAINING_ROWS}"
            )
        train_hosts = [records_hosts[int(index)] for index in train_idx]
        train_y = y_all[train_idx]
        test_y = y_all[test_idx]
        baseline = fit_ridge(x_all[train_idx, :1], train_y, train_hosts)
        richer = fit_ridge(x_all[train_idx, :], train_y, train_hosts)
        baseline_prediction = predict_ridge(baseline, x_all[test_idx, :1])
        richer_prediction = predict_ridge(richer, x_all[test_idx, :])
        mean_prediction = float(np.average(train_y, weights=equal_host_weights(train_hosts)))
        train_mean_prediction = np.full(len(test_idx), mean_prediction, dtype=float)
        baseline_mae, baseline_bias = _mae_and_bias(baseline_prediction, test_y)
        richer_mae, richer_bias = _mae_and_bias(richer_prediction, test_y)
        mean_mae, mean_bias = _mae_and_bias(train_mean_prediction, test_y)
        pooled_signed_errors["baseline_A"].extend((baseline_prediction - test_y).tolist())
        pooled_signed_errors["richer_ABC"].extend((richer_prediction - test_y).tolist())
        pooled_signed_errors["training_mean"].extend((train_mean_prediction - test_y).tolist())
        host_metrics.append(
            {
                "host": host,
                "eligible_regions": int(len(test_idx)),
                "training_rows": int(len(train_idx)),
                "training_hosts": int(len(set(train_hosts))),
                "baseline_A_mae_dex": baseline_mae,
                "richer_ABC_mae_dex": richer_mae,
                "training_mean_mae_dex": mean_mae,
                "baseline_A_mean_signed_error_dex": baseline_bias,
                "richer_ABC_mean_signed_error_dex": richer_bias,
                "training_mean_mean_signed_error_dex": mean_bias,
                "gain_A_minus_ABC_dex": baseline_mae - richer_mae,
            }
        )
        heldout_direct_errors.extend(float(records[int(index)]["e_A(O)"]) for index in test_idx)

    baseline_maes = np.array([row["baseline_A_mae_dex"] for row in host_metrics], dtype=float)
    richer_maes = np.array([row["richer_ABC_mae_dex"] for row in host_metrics], dtype=float)
    mean_maes = np.array([row["training_mean_mae_dex"] for row in host_metrics], dtype=float)
    baseline_biases = np.array([row["baseline_A_mean_signed_error_dex"] for row in host_metrics], dtype=float)
    richer_biases = np.array([row["richer_ABC_mean_signed_error_dex"] for row in host_metrics], dtype=float)
    mean_biases = np.array([row["training_mean_mean_signed_error_dex"] for row in host_metrics], dtype=float)
    gains = baseline_maes - richer_maes
    interval = percentile_bootstrap_interval(gains)
    required_improved_hosts = math.ceil((2.0 / 3.0) * len(eval_hosts))
    improved_hosts = int(np.sum(gains > 1e-12))
    direct_error_array = np.asarray(heldout_direct_errors, dtype=float)

    return {
        "protocol": PROTOCOL,
        "scope": "cross-host prediction of the published direct-method oxygen label in the selected PHANGS-MUSE catalog",
        "flux_convention": "archived fluxes used directly; no second Av correction",
        "predictors": {
            "A": "log10(FOIII5007/FHb) - log10(FNII6584/FHa)",
            "B": "log10((FSII6717 + FSII6731)/FHa)",
            "C": "log10(FNII6584/FHa)",
            "richer_model": "A, B, C",
            "ridge_strength": RIDGE_STRENGTH,
            "intercept_unpenalized": True,
            "training_only_weighted_standardization": True,
            "standard_deviation_floor_dex": 0.01,
            "training_weights": "equal total weight per host, rescaled to sum to training row count",
        },
        "selection": {
            "snr_cut": f"S/N >= {SN_MIN:g} in Halpha, Hbeta, OIII5007, NII6584, SII6717, SII6731",
            "duplicate_policy": "remove every row belonging to a duplicated (Galaxy, ID) key",
            "selected_host_count": len(eval_hosts),
            "scored_region_count": scored_regions,
            "eligible_training_only_hosts": len(counts) - len(eval_hosts),
            "minimum_training_rows_each_fold": MIN_TRAINING_ROWS,
        },
        "per_host": host_metrics,
        "host_equal_mean_mae_dex": {
            "baseline_A": float(np.mean(baseline_maes)),
            "richer_ABC": float(np.mean(richer_maes)),
            "training_mean": float(np.mean(mean_maes)),
            "gain_A_minus_ABC": float(np.mean(gains)),
        },
        "median_host_mean_signed_bias_dex": {
            "baseline_A": float(np.median(baseline_biases)),
            "richer_ABC": float(np.median(richer_biases)),
            "training_mean": float(np.median(mean_biases)),
        },
        "median_scored_region_signed_bias_dex": {
            name: float(np.median(np.asarray(values, dtype=float)))
            for name, values in pooled_signed_errors.items()
        },
        "paired_host_bootstrap_gain_A_minus_ABC_dex": {
            "confidence_level": 0.95,
            "interval_method": "percentile bootstrap over paired host MAE differences",
            "interval": list(interval),
            "draws": BOOTSTRAP_DRAWS,
            "rng": "PCG64",
            "seed": BOOTSTRAP_SEED,
        },
        "registered_improvement_gate": {
            "minimum_host_equal_mean_gain_dex": MIN_GAIN_DEX,
            "observed_gain_dex": float(np.mean(gains)),
            "hosts_improved": improved_hosts,
            "hosts_total": len(eval_hosts),
            "minimum_improved_hosts": required_improved_hosts,
            "passes": bool(np.mean(gains) >= MIN_GAIN_DEX and improved_hosts >= required_improved_hosts),
        },
        "published_direct_method_error_dispersion_dex": {
            "n_scored_regions": int(len(direct_error_array)),
            "mean": float(np.mean(direct_error_array)),
            "standard_deviation_population": float(np.std(direct_error_array, ddof=0)),
            "median": float(np.median(direct_error_array)),
            "q25": float(np.quantile(direct_error_array, 0.25)),
            "q75": float(np.quantile(direct_error_array, 0.75)),
        },
        "optional_NII5756_ratio_addon": "not run; optional descriptive check shares an auroral temperature measurement with the response",
        "privacy": "no row values, sky positions, or individual residuals are emitted",
    }


def score(input_path: Path, manifest_path: Path) -> dict:
    manifest = verify_input_pin(input_path, manifest_path)
    text = input_path.read_text(encoding="utf-8-sig")
    records, parse_audit = parse_tsv(text)
    if manifest.get("rows_metadata") is not None and manifest["rows_metadata"] != len(records):
        raise ValueError("parsed TSV row count differs from manifest metadata")
    selected, selection_audit = selection_filter(records)
    result = evaluate_cross_host(selected)
    result["input"] = {
        "sha256": manifest["sha256"].lower(),
        "source_url": manifest.get("source_url"),
        "source_table": manifest.get("source_table"),
        "parsed_row_count": len(records),
        "parse_metadata": parse_audit,
        "selection_audit": selection_audit,
    }
    result["direct_method_label"] = "12 + log(O/H) published A(O); cross-host agreement with this catalog label, not an absolute-abundance validation"
    return result


def synthetic_tsv() -> str:
    unit_fields = ["", ""] + ["10^-17 erg/s/cm2"] * 14 + ["dex", "dex"]
    lines = [
        "# VizieR metadata: synthetic parser fixture",
        "#Table: J/A+A/691/A173/catalog (synthetic only)",
        "\t".join(INPUT_FIELDS),
        "\t".join(unit_fields),
        "-\t-\t" + "\t".join(["-"] * (len(INPUT_FIELDS) - 2)),
    ]
    source_rows = []
    for host_index in range(6):
        host = f"SYN-H{host_index}"
        for region_index in range(8):
            hb = 100.0 + 4.0 * region_index + host_index
            ha = 2.85 * hb
            log_o3hb = -0.45 + 0.055 * region_index + 0.035 * host_index
            log_niha = -1.05 + 0.025 * region_index + 0.045 * host_index
            log_siiha = -0.78 + 0.020 * region_index + 0.09 * host_index
            oiii = hb * 10.0**log_o3hb
            nii = ha * 10.0**log_niha
            sii_total = ha * 10.0**log_siiha
            sii6717 = 0.56 * sii_total
            sii6731 = 0.44 * sii_total
            abundance = 8.25 + 0.24 * (log_o3hb + 0.4) - 0.18 * (log_niha + 1.0) + 0.13 * (log_siiha + 0.75) + 0.012 * host_index
            nii5756 = 0.008 * nii
            row = [
                host,
                str(region_index + 1),
                hb,
                hb / 10.0,
                ha,
                ha / 10.0,
                oiii,
                oiii / 10.0,
                nii,
                nii / 10.0,
                sii6717,
                sii6717 / 10.0,
                sii6731,
                sii6731 / 10.0,
                abundance,
                0.045 + 0.002 * host_index,
                nii5756,
                nii5756 / 8.0,
            ]
            source_rows.append(row)
    for region_index in range(3):
        hb = 90.0 + region_index
        ha = 2.85 * hb
        oiii = hb * 0.55
        nii = ha * 0.09
        sii6717, sii6731 = ha * 0.08, ha * 0.07
        source_rows.append(
            ["SYN-SMALL", str(region_index + 1), hb, hb / 10, ha, ha / 10, oiii, oiii / 10,
             nii, nii / 10, sii6717, sii6717 / 10, sii6731, sii6731 / 10, 8.21 + 0.01 * region_index,
             0.05, nii * 0.008, nii * 0.008 / 8]
        )
    source_rows.append(source_rows[0].copy())  # both copies of this key must be removed
    low_snr = source_rows[-2].copy()
    low_snr[0] = "SYN-SMALL"
    low_snr[1] = "99"
    low_snr[5] = float(low_snr[4]) / 4.9
    source_rows.append(low_snr)
    for row in source_rows:
        fields = [str(value) if isinstance(value, str) else format(float(value), ".12g") for value in row]
        lines.append("\t".join(fields))
    lines.append("# end of synthetic export")
    return "\n".join(lines) + "\n"


def self_test() -> dict:
    start = time.perf_counter()
    fixture = synthetic_tsv()
    records, parse_audit = parse_tsv(fixture)
    selected, selection_audit = selection_filter(records)
    counts = Counter(row["Galaxy"] for row in selected)
    assert parse_audit["header_line_1based"] == 3
    assert parse_audit["units_row_skipped"] is True
    assert selection_audit["duplicate_key_count_removed_entirely"] == 1
    assert selection_audit["duplicate_rows_removed"] == 2
    assert selection_audit["rows_removed_for_snr_below_5"] == 1
    assert len(selected) == 50
    assert sum(counts[h] for h in counts if counts[h] >= MIN_REGIONS_PER_EVAL_HOST) == 47
    malformed_late_identity = fixture + "\t\t" + "\t".join(["1"] * (len(INPUT_FIELDS) - 2)) + "\n"
    empty_identity_rejected = False
    try:
        parse_tsv(malformed_late_identity)
    except ValueError as error:
        empty_identity_rejected = "empty Galaxy identity" in str(error)
    assert empty_identity_rejected

    ratio_row = {
        "FOIII5007": 2.0,
        "FHb": 1.0,
        "FNII6584": 0.1,
        "FHa": 1.0,
        "FSII6717": 0.006,
        "FSII6731": 0.004,
    }
    ratio_features = feature_vector(ratio_row)
    assert np.allclose(ratio_features, [math.log10(20.0), -2.0, -1.0], atol=1e-12)

    train_hosts = ["a", "a", "b", "b", "b", "c", "c", "c", "c"]
    weights = equal_host_weights(train_hosts)
    masses = {host: float(weights[np.array(train_hosts, dtype=object) == host].sum()) for host in set(train_hosts)}
    assert np.allclose(list(masses.values()), [3.0, 3.0, 3.0], atol=1e-12)
    all_hosts = ["a", "a", "b", "b", "b", "c"]
    train_idx, test_idx = host_fold_indices(all_hosts, "b")
    assert set(np.asarray(all_hosts, dtype=object)[train_idx]) == {"a", "c"}
    assert set(np.asarray(all_hosts, dtype=object)[test_idx]) == {"b"}

    # A test-host outlier cannot change the training-only scaling values.
    train_x = np.array([[0.0], [1.0], [1.5], [2.0]], dtype=float)
    train_y = np.array([8.1, 8.2, 8.25, 8.3])
    model = fit_ridge(train_x, train_y, ["a", "a", "b", "b"])
    assert math.isclose(model["mean"][0], 1.125, abs_tol=1e-12)
    assert math.isclose(model["training_weight_sum"], 4.0, abs_tol=1e-12)
    extreme_prediction = predict_ridge(model, np.array([[1e6]]))
    assert np.isfinite(extreme_prediction).all()

    output = evaluate_cross_host(selected)
    output_again = evaluate_cross_host(selected)
    assert output["selection"]["selected_host_count"] == 6
    assert output["selection"]["scored_region_count"] == 47
    assert output["paired_host_bootstrap_gain_A_minus_ABC_dex"] == output_again[
        "paired_host_bootstrap_gain_A_minus_ABC_dex"
    ]
    assert len(output["per_host"]) == 6
    assert "individual_residuals" not in output
    assert "predictions" not in output

    return {
        "protocol": PROTOCOL,
        "mode": "synthetic-only self-test",
        "passed": True,
        "checks": {
            "VizieR_metadata_and_exact_allowlist_header": True,
            "single_adjacent_unlabeled_units_row_only": True,
            "all_copies_of_duplicate_keys_removed": True,
            "positive_flux_errors_and_snr_cut": True,
            "pairwise_flux_ratios": True,
            "host_disjoint_folds": True,
            "equal_host_training_weights": True,
            "training_only_standardization": True,
            "host_equal_metrics_and_training_mean_comparator": True,
            "deterministic_20000_draw_paired_host_bootstrap": True,
            "aggregate_only_output": True,
            "measured_catalog_rows_or_outcomes_read": False,
        },
        "synthetic_selection_counts": selection_audit,
        "runtime_seconds": time.perf_counter() - start,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    modes.add_argument("--score", action="store_true", help="score the pinned P-0093 catalog; run only after code freeze")
    parser.add_argument("--input", type=Path, default=INPUT_PATH)
    parser.add_argument("--manifest", type=Path, default=MANIFEST_PATH)
    args = parser.parse_args()
    result = self_test() if args.self_test else score(args.input, args.manifest)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
