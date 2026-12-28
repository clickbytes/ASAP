#!/usr/bin/env python3
"""P-0065 matched-aperture oxygen relaxation across CAMELS families.

This keeps P-0058's endpoint and positive linear O/H relaxation, and applies
one same-row InRad gas/SFR availability mask to every split and predictor.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
TNG_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
ASTRID_MANIFEST = ROOT / "research" / "camels-astrid-aperture-hashes.json"
TNG_TRAIN_BOXES = (0, 1, 2)
ASTRID_CAL_BOXES = (6, 7, 8)
ASTRID_EVAL_BOXES = (21, 22, 23)
TNG_DEPARTURES = (24, 29)
ASTRID_DEPARTURES = {24: 72, 29: 82}
TNG_TARGET = 33
ASTRID_TARGET = 90
ASTRID_SNAPSHOT_COUNT = 91
DEPARTURE_SCALE_FACTOR = {24: 0.650, 29: 0.827}
MIN_GAIN_NATS = 0.01
MODEL_NAMES = (
    "persistence",
    "endpoint",
    "joint_ols",
    "global_common_tdep_relaxation",
    "global_individual_tdep_relaxation",
    "aperture_common_tdep_relaxation",
    "aperture_individual_tdep_relaxation",
)


def load_neighbor(module_name: str, file_name: str):
    source = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0058 = load_neighbor("asap_p0065_relaxation_helpers", "camels-depletion-relaxation.py")
CAMELS = P0058.CAMELS
AVAILABILITY = P0058.AVAILABILITY
P0043 = P0058.P0043
MIN_SCORED_PER_CAL_OR_EVAL_BOX = P0058.MIN_SCORED_PER_CAL_OR_EVAL_BOX
H = P0058.H


def independently_selected_departure_rows(arrays: tuple[np.ndarray, ...], departure: int) -> tuple[np.ndarray, np.ndarray]:
    """Rebuild only the P-0043 departure feature selection in native row order."""
    ids, _progenitors, snapshots, masses, sfr, elements = arrays
    source_rows = []
    expected_features = []
    for row in np.flatnonzero(snapshots == departure):
        gas_mass, stellar_mass = masses[row, [0, 4]]
        hydrogen, oxygen = elements[row, [0, 4]]
        if stellar_mass < 0.1 or not CAMELS.finite_positive(
            gas_mass, stellar_mass, sfr[row], hydrogen, oxygen
        ):
            continue
        source_rows.append(int(row))
        expected_features.append([
            np.log10(float(stellar_mass)),
            np.log10(float(sfr[row])),
            CAMELS.oxygen_number_proxy(hydrogen, oxygen),
            np.log10(float(gas_mass) / float(stellar_mass)),
        ])
    return (
        np.asarray(source_rows, dtype=np.int64),
        np.asarray(expected_features, dtype=float).reshape(-1, 4),
    )


def align_native_apertures(
    case: tuple,
    arrays: tuple[np.ndarray, ...],
    native_subhalo_ids: np.ndarray,
    aperture_source_rows: np.ndarray,
    aperture_gas_code_by_source: np.ndarray,
    aperture_sfr_by_source: np.ndarray,
    departure: int,
) -> dict[str, Any]:
    """Cross-check IDs/features before selecting InRad values at source rows."""
    ids = np.asarray(arrays[0])
    native_ids = np.asarray(native_subhalo_ids)
    if native_ids.shape != ids.shape or not np.array_equal(native_ids, ids):
        raise ValueError("native SubhaloID order differs from P-0027 loaded feature order")
    if len(np.unique(ids)) != len(ids):
        raise ValueError("native SubhaloID is not unique")
    source_rows, independently_rebuilt_features = independently_selected_departure_rows(arrays, departure)
    supplied_rows = np.asarray(aperture_source_rows, dtype=np.int64)
    aperture_gas = np.asarray(aperture_gas_code_by_source, dtype=float)
    aperture_sfr = np.asarray(aperture_sfr_by_source, dtype=float)
    if not np.array_equal(supplied_rows, source_rows):
        raise ValueError("InRad values were not selected from the independently identified departure rows")
    if aperture_gas.shape != (len(source_rows),) or aperture_sfr.shape != (len(source_rows),):
        raise ValueError("selected InRad values do not have one value per eligible departure row")
    features, labels, _counts, _strata, oxygen = case
    if len(source_rows) != len(features):
        raise ValueError("independently selected departure rows do not match P-0043 feature count")
    if independently_rebuilt_features.shape != features.shape:
        raise ValueError("independent departure feature matrix has an unexpected shape")
    alignment_error = (
        float(np.max(np.abs(independently_rebuilt_features - features)))
        if features.size else 0.0
    )
    if alignment_error > 1e-13:
        raise ValueError(f"P-0043 features do not align with native departure row order: {alignment_error}")

    common_mask = (
        np.isfinite(aperture_gas) & (aperture_gas > 0.0)
        & np.isfinite(aperture_sfr) & (aperture_sfr > 0.0)
    )
    removed = int(np.sum(~common_mask))
    removed_available = int(np.sum(labels.astype(bool) & ~common_mask))
    filtered_case = (
        features[common_mask].copy(),
        labels[common_mask].copy(),
        dict(_counts),
        _strata,
        oxygen[common_mask].copy(),
    )
    return {
        "case": filtered_case,
        "aperture_gas_code": aperture_gas[common_mask].copy(),
        "aperture_sfr_msun_per_year": aperture_sfr[common_mask].copy(),
        "native_source_rows": source_rows[common_mask],
        "alignment": {
            "native_subhalo_ids_equal_loaded_ids": True,
            "feature_row_count_checked": int(len(source_rows)),
            "feature_alignment_max_abs_error": alignment_error,
            "native_order_preserved": True,
        },
        "aperture_mask_counts": {
            "p0043_eligible_before_aperture_mask": int(len(features)),
            "removed_nonpositive_or_nonfinite_inrad": removed,
            "removed_available_labels": removed_available,
            "eligible_after_aperture_mask": int(np.sum(common_mask)),
            "available_before_aperture_mask": int(np.sum(labels)),
            "available_after_aperture_mask": int(np.sum(filtered_case[1])),
        },
    }


def aperture_depletion_times(gas_code: np.ndarray, sfr_msun_per_year: np.ndarray) -> np.ndarray:
    gas = np.asarray(gas_code, dtype=float)
    sfr = np.asarray(sfr_msun_per_year, dtype=float)
    if gas.ndim != 1 or sfr.shape != gas.shape:
        raise ValueError("aperture gas and SFR arrays must be aligned vectors")
    if np.any(~np.isfinite(gas)) or np.any(~np.isfinite(sfr)) or np.any(gas <= 0.0) or np.any(sfr <= 0.0):
        raise ValueError("common-masked aperture gas mass and SFR must be positive finite values")
    result = 10.0 * gas / (H * sfr)
    if np.any(~np.isfinite(result)) or np.any(result <= 0.0):
        raise ValueError("aperture depletion times are not positive finite values")
    return result


def summarize_depletion(values: np.ndarray) -> dict[str, float | int]:
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or values.size == 0 or np.any(~np.isfinite(values)) or np.any(values <= 0.0):
        raise ValueError("depletion summary requires positive finite training values")
    return {
        "count": int(values.size),
        "median_gyr": float(np.median(values)),
        "p16_gyr": float(np.quantile(values, 0.16)),
        "p84_gyr": float(np.quantile(values, 0.84)),
    }


def raw_locations(
    x: np.ndarray,
    aperture_gas_code: np.ndarray,
    aperture_sfr_msun_per_year: np.ndarray,
    fitted: dict[str, Any],
    common_global_t_dep: float,
    common_aperture_t_dep: float,
    elapsed_gyr: float,
) -> dict[str, np.ndarray]:
    features = np.asarray(x, dtype=float)
    aperture_t_dep = aperture_depletion_times(aperture_gas_code, aperture_sfr_msun_per_year)
    if aperture_t_dep.shape != (len(features),):
        raise ValueError("InRad values are not aligned to the filtered departure feature rows")
    p0058 = P0058.raw_locations(features, fitted, common_global_t_dep, elapsed_gyr)
    return {
        "persistence": p0058["persistence"],
        "endpoint": p0058["endpoint"],
        "joint_ols": p0058["joint_ols"],
        "global_common_tdep_relaxation": p0058["common_tdep_relaxation"],
        "global_individual_tdep_relaxation": p0058["individual_tdep_relaxation"],
        "aperture_common_tdep_relaxation": P0058.relaxation_mix(
            features[:, 2], p0058["endpoint"], elapsed_gyr, common_aperture_t_dep
        ),
        "aperture_individual_tdep_relaxation": P0058.relaxation_mix(
            features[:, 2], p0058["endpoint"], elapsed_gyr, aperture_t_dep
        ),
    }


def calibrate_locations(calibration_cases: list[dict[str, Any]]) -> dict[str, tuple[float, float]]:
    residuals: dict[str, list[np.ndarray]] = {name: [] for name in MODEL_NAMES}
    for case in calibration_cases:
        x, labels, _counts, _strata, oxygen = case["case"]
        available = labels.astype(bool)
        locations = raw_locations(
            x,
            case["aperture_gas_code"],
            case["aperture_sfr_msun_per_year"],
            case["fitted"],
            case["common_global_t_dep"],
            case["common_aperture_t_dep"],
            case["elapsed_gyr"],
        )
        target = oxygen[available]
        for name in MODEL_NAMES:
            residuals[name].append(target - locations[name][available])
    return {name: P0058.P0043.fit_t_model(residuals[name]) for name in MODEL_NAMES}


def score_locations(actual: np.ndarray, locations: dict[str, np.ndarray], calibrations: dict[str, tuple[float, float]]) -> dict[str, Any]:
    return {
        name: P0058.conditional_metrics(actual, locations[name], calibrations[name])
        for name in MODEL_NAMES
    }


def make_prepared_case(
    item: dict[str, Any], fitted: dict[str, Any], common_global_t_dep: float,
    common_aperture_t_dep: float, elapsed_gyr: float,
) -> dict[str, Any]:
    case = item["case"]
    x, _labels, _counts, _strata, _oxygen = case
    result = dict(item)
    result.update({
        "fitted": fitted,
        "common_global_t_dep": common_global_t_dep,
        "common_aperture_t_dep": common_aperture_t_dep,
        "elapsed_gyr": elapsed_gyr,
        "raw": raw_locations(
            x,
            item["aperture_gas_code"],
            item["aperture_sfr_msun_per_year"],
            fitted,
            common_global_t_dep,
            common_aperture_t_dep,
            elapsed_gyr,
        ),
    })
    return result


def evaluate_horizon(horizon: int, training_items: list[dict[str, Any]],
                     calibration_items: list[dict[str, Any]], evaluation_items: list[dict[str, Any]]) -> dict[str, Any]:
    if len(training_items) != 3 or len(calibration_items) != 3 or len(evaluation_items) != 3:
        raise ValueError("P-0065 requires three boxes in each split")
    for item in (*training_items, *calibration_items, *evaluation_items):
        case = item["case"]
        P0058.validate_case_alignment(case, f"P-0065 CV{item['box']}")
        if len(item["aperture_gas_code"]) != len(case[0]) or len(item["aperture_sfr_msun_per_year"]) != len(case[0]):
            raise ValueError("aperture mask did not retain the same rows as the P-0043 case")

    calibration_supported = all(P0043.validate_case(item["case"]) for item in calibration_items)
    evaluation_supported = all(P0043.validate_case(item["case"]) for item in evaluation_items)
    def lineage_count_report(item):
        return {"p0043_lineage_counts_before_aperture_mask": item["case"][2],
                "common_aperture_mask_counts": item["aperture_mask_counts"]}

    support_counts = {
        "training": {str(item["box"]): lineage_count_report(item) for item in training_items},
        "calibration": {str(item["box"]): lineage_count_report(item) for item in calibration_items},
        "evaluation": {str(item["box"]): lineage_count_report(item) for item in evaluation_items},
    }
    if not calibration_supported or not evaluation_supported:
        return {
            "status": "blocked",
            "reason": "P-0043 support or forward/reverse lineage agreement failed after the common aperture mask",
            "support": {"calibration_met": bool(calibration_supported), "evaluation_met": bool(evaluation_supported)},
            "aperture_mask_counts": support_counts,
        }

    training_cases = [item["case"] for item in training_items]
    fitted, training_x, training_y, common_global_t_dep = P0058.fit_tng_models(training_cases)
    training_aperture_tdep_parts = []
    for item in training_items:
        x, labels, _counts, _strata, _oxygen = item["case"]
        available = labels.astype(bool)
        training_aperture_tdep_parts.append(aperture_depletion_times(
            item["aperture_gas_code"][available],
            item["aperture_sfr_msun_per_year"][available],
        ))
    all_training_aperture_t_dep = np.concatenate(training_aperture_tdep_parts)
    common_aperture_t_dep = float(np.median(all_training_aperture_t_dep))
    if not math.isfinite(common_aperture_t_dep) or common_aperture_t_dep <= 0.0:
        raise ValueError("median aperture depletion time in TNG training is invalid")
    training_global_t_dep = P0058.depletion_times_from_features(training_x)
    scale_factor = P0058.DEPARTURE_SCALE_FACTOR[horizon]
    elapsed = P0058.lookback_to_today_gyr(scale_factor)

    cal_cases = [make_prepared_case(item, fitted, common_global_t_dep, common_aperture_t_dep, elapsed)
                 for item in calibration_items]
    eval_cases = [make_prepared_case(item, fitted, common_global_t_dep, common_aperture_t_dep, elapsed)
                  for item in evaluation_items]
    calibrations = calibrate_locations(cal_cases)
    per_box = []
    for item in eval_cases:
        x, labels, _counts, _strata, oxygen = item["case"]
        available = labels.astype(bool)
        scores = score_locations(oxygen[available],
                                 {name: item["raw"][name][available] for name in MODEL_NAMES}, calibrations)
        per_box.append({
            "astrid_cv": item["box"],
            "eligible_after_aperture_mask": int(len(labels)),
            "available_labels_after_aperture_mask": int(np.sum(labels)),
            "p0043_lineage_counts_before_aperture_mask": _counts,
            "aperture_mask_counts": item["aperture_mask_counts"],
            "scores": scores,
        })

    metrics_names = (
        "conditional_density_loss_nats_per_available_label", "mae_dex", "width_80_dex", "coverage_80"
    )
    equal_box = {
        metric: {name: float(np.mean([row["scores"][name][metric] for row in per_box])) for name in MODEL_NAMES}
        for metric in metrics_names
    }

    def gate(better: str, reference: str) -> dict[str, Any]:
        gains = [
            row["scores"][reference]["conditional_density_loss_nats_per_available_label"]
            - row["scores"][better]["conditional_density_loss_nats_per_available_label"]
            for row in per_box
        ]
        mean = float(np.mean(gains))
        wins = int(sum(value > 0.0 for value in gains))
        return {
            "better_model": better,
            "reference_model": reference,
            "per_box_gain_nats_per_available_label": [float(value) for value in gains],
            "equal_box_gain_nats_per_available_label": mean,
            "box_wins": wins,
            "passed": bool(mean >= MIN_GAIN_NATS and wins >= 2),
        }

    aperture_individual_gates = {
        baseline: gate("aperture_individual_tdep_relaxation", baseline)
        for baseline in (
            "global_common_tdep_relaxation",
            "aperture_common_tdep_relaxation",
            "global_individual_tdep_relaxation",
        )
    }
    global_common_gates = {
        baseline: gate("global_common_tdep_relaxation", baseline)
        for baseline in ("persistence", "joint_ols")
    }
    return {
        "status": "scored",
        "horizon_tng_departure_snapshot": int(horizon),
        "astrid_departure_snapshot": int(P0058.ASTRID_DEPARTURES[horizon]),
        "target_snapshot": int(P0058.ASTRID_TARGET),
        "departure_scale_factor": float(scale_factor),
        "elapsed_time_to_a1_gyr": float(elapsed),
        "training": {
            "boxes": list(TNG_TRAIN_BOXES),
            "available_main_lineage_count": int(len(training_y)),
            "p0043_aperture_mask_counts": support_counts["training"],
            "global_t_dep_training_summary": summarize_depletion(training_global_t_dep),
            "aperture_t_dep_training_summary": summarize_depletion(all_training_aperture_t_dep),
            "common_global_t_dep_median_gyr": float(common_global_t_dep),
            "common_aperture_t_dep_median_gyr": float(common_aperture_t_dep),
            "endpoint_fit_columns": ["departure_log_stellar_mass", "departure_log_sfr"],
            "joint_ols_fit_columns": ["departure_log_stellar_mass", "departure_log_sfr", "departure_oxygen_number_proxy"],
        },
        "aperture_definition": {
            "gas_field": "SubhaloMassInRadType[:,0]",
            "sfr_field": "SubhaloSFRinRad",
            "aperture": "within twice stellar half-mass radius",
            "gas_mass_unit": "1e10 Msun/h",
            "sfr_unit": "Msun/yr",
            "depletion_time_formula_gyr": "10*Mgas_code/(h*SFR)",
            "h": H,
            "same_departure_row_feature_identity_checked": True,
            "inrad_values_read_only_for_eligible_departure_rows": True,
            "target_snapshot_inrad_feature_rows_read": False,
            "common_mask_applied_to_every_model_and_split": True,
        },
        "conditional_calibrations_equal_box_student_t5": {
            name: {"location_offset_dex": float(values[0]), "scale_dex": float(values[1])}
            for name, values in calibrations.items()
        },
        "minimum_scored_per_calibration_or_evaluation_box": MIN_SCORED_PER_CAL_OR_EVAL_BOX,
        "calibration_aperture_mask_counts": support_counts["calibration"],
        "evaluation_aperture_mask_counts": support_counts["evaluation"],
        "evaluation_per_box": per_box,
        "equal_box_mean_metrics": equal_box,
        "material_individual_aperture_relaxation_gain": {
            "contrasts": aperture_individual_gates,
            "passed_only_if_all_three_contrasts_pass": bool(all(item["passed"] for item in aperture_individual_gates.values())),
        },
        "global_common_relaxation_replication_gate": {
            "contrasts": global_common_gates,
            "passed_only_if_both_contrasts_pass": bool(all(item["passed"] for item in global_common_gates.values())),
        },
        "models_share_identical_aperture_mask_and_case_rows": True,
    }


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def inspect_schema(path: Path, family: str, expected_snapshots: int) -> dict[str, Any]:
    element_order = CAMELS.ELEMENT_ORDERS[family]
    with CAMELS.h5py.File(path, "r") as data:
        required = (*CAMELS.FIELDS, "DescendantID", "SubhaloMassInRadType", "SubhaloSFRinRad")
        missing = [field for field in required if field not in data]
        if missing:
            raise ValueError(f"{path.name} is missing required fields {missing}")
        rows = data["SubhaloID"].shape[0]
        for field in ("FirstProgenitorID", "SnapNum", "SubhaloSFR", "DescendantID", "SubhaloSFRinRad"):
            if data[field].shape != (rows,):
                raise ValueError(f"{path.name} has an unexpected {field} shape {data[field].shape}")
        for field in ("SubhaloMassType", "SubhaloMassInRadType"):
            if data[field].shape != (rows, 6):
                raise ValueError(f"{path.name} has unexpected {field} shape {data[field].shape}")
        if data["SubhaloGasMetalFractionsSfrWeighted"].shape != (rows, len(element_order)):
            raise ValueError(f"{path.name} has an unexpected SFR-weighted element shape")
        snapshots = data["SnapNum"][:]
        if not np.array_equal(np.unique(snapshots), np.arange(expected_snapshots)):
            raise ValueError(f"{path.name} does not contain snapshots 0 through {expected_snapshots - 1}")
    return {
        "file": path.name,
        "rows": int(rows),
        "snapshot_count": int(expected_snapshots),
        "sfr_weighted_element_width": len(element_order),
        "inrad_mass_shape": [int(rows), 6],
        "inrad_sfr_shape": [int(rows)],
    }


def input_specs(data_dir: Path, tng_manifest: Path, astrid_manifest: Path) -> list[dict[str, Any]]:
    tng_names = tuple(f"camels-tng-cv{box}-tree.hdf5" for box in TNG_TRAIN_BOXES)
    astrid_boxes = (*ASTRID_CAL_BOXES, *ASTRID_EVAL_BOXES)
    astrid_names = tuple(f"camels-astrid-cv{box}-tree.hdf5" for box in astrid_boxes)
    tng_hashes = CAMELS.read_required_hashes(tng_manifest, tng_names)
    astrid_hashes = CAMELS.read_required_hashes(astrid_manifest, astrid_names)
    specs = []
    for box, name in zip(TNG_TRAIN_BOXES, tng_names):
        specs.append({"family": "IllustrisTNG", "box": box, "name": name,
                      "path": data_dir / name, "hash": tng_hashes[name], "snapshots": 34})
    for box, name in zip(astrid_boxes, astrid_names):
        specs.append({"family": "Astrid", "box": box, "name": name,
                      "path": data_dir / name, "hash": astrid_hashes[name], "snapshots": P0058.ASTRID_SNAPSHOT_COUNT})
    return specs


def load_cases(data_dir: Path, tng_manifest: Path, astrid_manifest: Path) -> tuple[dict[int, dict[str, list[dict[str, Any]]]], dict[str, Any]]:
    specs = input_specs(data_dir, tng_manifest, astrid_manifest)
    # Hash and shape preflight all archives before loading any abundance labels.
    for item in specs:
        actual = sha256_file(item["path"])
        if actual != item["hash"]:
            raise ValueError(f"{item['name']} input SHA-256 mismatch")
        item["sha256"] = actual
        item["schema"] = inspect_schema(item["path"], item["family"], item["snapshots"])

    grouped = {horizon: {"training": [], "calibration": [], "evaluation": []} for horizon in TNG_DEPARTURES}
    for item in specs:
        arrays, _digest, _schema = CAMELS.load_checked_tree(
            item["path"], item["hash"], item["family"], item["snapshots"]
        )
        with CAMELS.h5py.File(item["path"], "r") as data:
            native_ids = data["SubhaloID"][:]
            descendants = data["DescendantID"][:]
        if item["family"] == "IllustrisTNG":
            group, target = "training", TNG_TARGET
            departure_map = {horizon: horizon for horizon in TNG_DEPARTURES}
        else:
            group = "calibration" if item["box"] in ASTRID_CAL_BOXES else "evaluation"
            target = ASTRID_TARGET
            departure_map = ASTRID_DEPARTURES
        for horizon in TNG_DEPARTURES:
            departure = departure_map[horizon]
            base_case = AVAILABILITY.prepare(
                arrays, descendants, departure, target_snapshot=target, include_oxygen=True
            )
            aperture_rows, _independent_features = independently_selected_departure_rows(arrays, departure)
            with CAMELS.h5py.File(item["path"], "r") as data:
                if aperture_rows.size:
                    selected_mass_inrad = data["SubhaloMassInRadType"][aperture_rows, :]
                    aperture_gas = np.asarray(selected_mass_inrad[:, 0], dtype=float)
                    aperture_sfr = np.asarray(data["SubhaloSFRinRad"][aperture_rows], dtype=float)
                else:
                    aperture_gas = np.empty(0, dtype=float)
                    aperture_sfr = np.empty(0, dtype=float)
            checked = align_native_apertures(
                base_case, arrays, native_ids, aperture_rows, aperture_gas, aperture_sfr, departure
            )
            checked["box"] = int(item["box"])
            checked["family"] = item["family"]
            checked["source_sha256"] = item["sha256"]
            grouped[horizon][group].append(checked)
        del arrays, descendants, native_ids
    metadata = {
        "verified_inputs": [
            {"family": item["family"], "cv": int(item["box"]), "sha256": item["sha256"], "schema": item["schema"]}
            for item in specs
        ],
        "astrid_boxes": {"calibration": list(ASTRID_CAL_BOXES), "evaluation": list(ASTRID_EVAL_BOXES)},
    }
    return grouped, metadata


def run(data_dir: Path, tng_manifest: Path, astrid_manifest: Path) -> dict[str, Any]:
    cases, metadata = load_cases(data_dir, tng_manifest, astrid_manifest)
    horizons = {}
    for horizon in TNG_DEPARTURES:
        groups = cases[horizon]
        horizons[str(horizon)] = evaluate_horizon(
            horizon, groups["training"], groups["calibration"], groups["evaluation"]
        )
    return {
        "protocol": "P-0065",
        "scope": "same-row matched InRad gas/SFR aperture test for conditional oxygen relaxation",
        "input": metadata,
        "training_boxes": list(TNG_TRAIN_BOXES),
        "calibration_boxes": list(ASTRID_CAL_BOXES),
        "evaluation_boxes": list(ASTRID_EVAL_BOXES),
        "student_t_df": P0058.STUDENT_T_DF,
        "conditional_horizons": horizons,
        "causal_limitations": [
            "SFR-weighted oxygen abundance is not a half-mass-aperture abundance.",
            "InRad gas mass and SFR remain proxies and do not isolate star-forming gas mass alone.",
            "The endpoint and depletion relaxation omit object-specific feedback, inflow, outflow, merger, and yield histories.",
            "All conclusions are conditional on the archived simulation labels and matched aperture definitions.",
        ],
    }


def self_test() -> dict[str, Any]:
    assertions = 0

    def check(condition: bool, message: str):
        nonlocal assertions
        assertions += 1
        if not condition:
            raise AssertionError(message)

    ids = np.arange(1000, 1091, dtype=np.int64)
    parents = np.full(91, -1, dtype=np.int64)
    parents[1:] = ids[:-1]
    snapshots = np.arange(91, dtype=np.int16)
    descendants = np.full(91, -1, dtype=np.int64)
    descendants[:-1] = ids[1:]
    masses = np.ones((91, 6), dtype=float)
    masses[:, 0] = 2.0
    masses[:, 4] = 1.0
    sfr = np.ones(91, dtype=float)
    elements = np.zeros((91, 9), dtype=float)
    elements[:, 0] = 0.75
    elements[:, 4] = 0.012
    arrays = (ids, parents, snapshots, masses, sfr, elements)
    base_case = AVAILABILITY.prepare(arrays, descendants, 72, target_snapshot=90, include_oxygen=True)
    inrad_mass = np.ones((91, 6), dtype=float)
    inrad_mass[:, 0] = np.arange(91, dtype=float) + 1.0
    inrad_sfr = np.arange(91, dtype=float) + 2.0

    source_rows, _expected_features = independently_selected_departure_rows(arrays, 72)
    selected_aperture_gas = inrad_mass[source_rows, 0]
    selected_aperture_sfr = inrad_sfr[source_rows]
    aligned = align_native_apertures(base_case, arrays, ids.copy(), source_rows,
                                     selected_aperture_gas, selected_aperture_sfr, 72)
    check(aligned["alignment"]["native_subhalo_ids_equal_loaded_ids"], "native IDs should match loaded feature IDs")
    check(aligned["alignment"]["feature_row_count_checked"] == 1, "synthetic departure row was not identified")
    check(aligned["native_source_rows"].tolist() == [72], "InRad fields did not use the native departure row")
    check(aligned["aperture_gas_code"].tolist() == [73.0] and aligned["aperture_sfr_msun_per_year"].tolist() == [74.0],
          "same-row InRad values were not selected")
    check(aligned["aperture_mask_counts"]["eligible_after_aperture_mask"] == 1,
          "positive finite InRad source should remain")

    try:
        align_native_apertures(base_case, arrays, ids[::-1].copy(), source_rows,
                               selected_aperture_gas, selected_aperture_sfr, 72)
    except ValueError as error:
        check("SubhaloID order" in str(error), "wrong native row order failed for an unexpected reason")
    else:
        raise AssertionError("independently reordered native IDs must be rejected")

    bad_mass = inrad_mass.copy()
    bad_mass[72, 0] = 0.0
    bad_aperture_gas = bad_mass[source_rows, 0]
    masked = align_native_apertures(base_case, arrays, ids.copy(), source_rows,
                                    bad_aperture_gas, selected_aperture_sfr, 72)
    check(masked["aperture_mask_counts"]["removed_nonpositive_or_nonfinite_inrad"] == 1,
          "common InRad mask should remove nonpositive gas")
    check(masked["aperture_mask_counts"]["removed_available_labels"] == 1,
          "common mask should report removed available labels")
    check(len(masked["case"][0]) == len(masked["aperture_gas_code"]) == 0,
          "common mask must filter every feature and aperture array together")

    check(set(TNG_TRAIN_BOXES).isdisjoint(ASTRID_CAL_BOXES)
          and set(TNG_TRAIN_BOXES).isdisjoint(ASTRID_EVAL_BOXES)
          and set(ASTRID_CAL_BOXES).isdisjoint(ASTRID_EVAL_BOXES), "frozen model split overlaps")
    check(ASTRID_CAL_BOXES == P0058.ASTRID_CAL_BOXES and ASTRID_EVAL_BOXES == (21, 22, 23),
          "calibration or fresh evaluation boxes changed")

    rng = np.random.default_rng(65065)

    def mock_item(box: int, shift: float) -> dict[str, Any]:
        n = 72
        x = rng.normal(size=(n, 4))
        x[:, 0] = 0.5 + 0.3 * x[:, 0]
        x[:, 1] = -0.5 + 0.4 * x[:, 1]
        x[:, 2] = 8.4 + 0.1 * x[:, 2]
        x[:, 3] = -0.4 + 0.2 * x[:, 3]
        labels = np.zeros(n, dtype=float)
        labels[:48] = 1.0
        rng.shuffle(labels)
        oxygen = np.full(n, np.nan)
        available = labels.astype(bool)
        oxygen[available] = (8.6 + shift + 0.08 * x[available, 0] - 0.05 * x[available, 1]
                             + rng.normal(0.0, 0.04, np.sum(available)))
        counts = {"eligible": n, "main_available": int(np.sum(available)),
                  "main_unavailable": int(n - np.sum(available)), "main_forward_only": 0,
                  "main_reverse_only": 0, "reverse_duplicate_sources": 0}
        case = (x, labels, counts, [], oxygen)
        return {
            "box": box,
            "family": "synthetic",
            "case": case,
            "aperture_gas_code": np.exp(rng.normal(0.2, 0.2, n)),
            "aperture_sfr_msun_per_year": np.exp(rng.normal(0.0, 0.3, n)),
            "native_source_rows": np.arange(n),
            "alignment": {"native_subhalo_ids_equal_loaded_ids": True, "feature_alignment_max_abs_error": 0.0},
            "aperture_mask_counts": {"p0043_eligible_before_aperture_mask": n,
                                      "removed_nonpositive_or_nonfinite_inrad": 0,
                                      "removed_available_labels": 0,
                                      "eligible_after_aperture_mask": n,
                                      "available_before_aperture_mask": int(np.sum(available)),
                                      "available_after_aperture_mask": int(np.sum(available))},
        }

    train_items = [mock_item(box, shift) for box, shift in zip(TNG_TRAIN_BOXES, (-0.02, 0.0, 0.02))]
    cal_items = [mock_item(box, shift) for box, shift in zip(ASTRID_CAL_BOXES, (-0.01, 0.02, 0.0))]
    eval_items = [mock_item(box, shift) for box, shift in zip(ASTRID_EVAL_BOXES, (0.01, -0.02, 0.0))]
    forecast = evaluate_horizon(24, train_items, cal_items, eval_items)
    check(forecast["status"] == "scored", "synthetic aperture forecast did not pass support")
    check(len(forecast["evaluation_per_box"]) == 3, "synthetic aperture evaluation lost a box")
    check(set(forecast["conditional_calibrations_equal_box_student_t5"]) == set(MODEL_NAMES),
          "all seven predictors should receive separate calibration")
    check(forecast["models_share_identical_aperture_mask_and_case_rows"],
          "models should share the same common-aperture source rows")

    # Verify both global and aperture depletion conversions and the remaining
    # P-0058 linear-to-log mixing behavior through its reused helper.
    aperture_tdep = aperture_depletion_times(np.array([1.0, 2.0]), np.array([10.0, 5.0]))
    check(np.allclose(aperture_tdep, np.array([10.0 / (H * 10.0), 20.0 / (H * 5.0)])),
          "aperture depletion-time units are incorrect")
    check(np.array_equal(P0058.relaxation_mix(np.array([8.2, 8.4]), np.array([9.0, 9.0]), 0.0, 1.0),
                         np.array([8.2, 8.4])), "P-0058 zero-time limit changed")
    return {
        "protocol": "P-0065",
        "synthetic_assertions": assertions,
        "real_inputs_opened": False,
        "real_outcome_arrays_read": False,
        "fresh_cv21_23_scored": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic row-alignment and forecast checks only")
    parser.add_argument("--score", action="store_true", help="run frozen TNG-to-fresh-Astrid evaluation")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--tng-manifest", type=Path, default=TNG_MANIFEST)
    parser.add_argument("--astrid-manifest", type=Path, default=ASTRID_MANIFEST)
    args = parser.parse_args()
    if args.self_test == args.score:
        parser.error("choose exactly one of --self-test or --score")
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else run(args.data_dir, args.tng_manifest, args.astrid_manifest)
    except Exception as error:
        result = {
            "protocol": "P-0065",
            "status": "blocked_before_score",
            "reason": str(error),
            "runtime_seconds": float(time.perf_counter() - started),
        }
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
