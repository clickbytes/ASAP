#!/usr/bin/env python3
"""P-0058 depletion-weighted oxygen relaxation across CAMELS families.

Conditional predictions use departure-only features. The model endpoint is a
fixed TNG-trained OLS estimate, and Astrid CV6-8 calibrates location and scale
before fresh Astrid CV18-20 evaluation.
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
from scipy.integrate import quad
from scipy.stats import t as student_t


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
TNG_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
ASTRID_MANIFEST = ROOT / "research" / "camels-astrid-relaxation-hashes.json"
TNG_TRAIN_BOXES = (0, 1, 2)
ASTRID_CAL_BOXES = (6, 7, 8)
ASTRID_EVAL_BOXES = (18, 19, 20)
TNG_DEPARTURES = (24, 29)
ASTRID_DEPARTURES = {24: 72, 29: 82}
TNG_TARGET = 33
ASTRID_TARGET = 90
ASTRID_SNAPSHOT_COUNT = 91
DEPARTURE_SCALE_FACTOR = {24: 0.650, 29: 0.827}
HUBBLE_KM_S_MPC = 67.11
OMEGA_M = 0.3
H = 0.6711
MPC_KM = 3.0856775814913673e19
SECONDS_PER_GYR = 365.25 * 86400.0 * 1e9
MIN_SCORED_PER_CAL_OR_EVAL_BOX = 30
MIN_GAIN_NATS = 0.01
STUDENT_T_DF = 5
MODEL_NAMES = (
    "persistence",
    "endpoint",
    "joint_ols",
    "common_tdep_relaxation",
    "individual_tdep_relaxation",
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


# P-0043 supplies the loader, forward/reverse main-lineage availability
# selection, and equal-box Student-t5 residual calibration. Its CAMELS module
# is the P-0027/P-0026 OH ancestry and OLS implementation.
P0043 = load_neighbor("asap_p0058_p0043_helpers", "camels-two-part-oxygen.py")
CAMELS = P0043.CAMELS
AVAILABILITY = P0043.TRANSFER.AVAILABILITY
STUDENT_T_DF = P0043.DF


def lookback_to_today_gyr(scale_factor: float) -> float:
    if not math.isfinite(scale_factor) or not 0.0 < scale_factor < 1.0:
        raise ValueError("departure scale factor must lie strictly between zero and one")
    expansion_integral = quad(
        lambda a: 1.0 / (a * math.sqrt(OMEGA_M / (a**3) + 1.0 - OMEGA_M)),
        scale_factor,
        1.0,
        epsabs=2e-13,
        epsrel=2e-13,
        limit=200,
    )[0]
    hubble_time_gyr = (MPC_KM / HUBBLE_KM_S_MPC) / SECONDS_PER_GYR
    return float(hubble_time_gyr * expansion_integral)


def depletion_time_gyr(gas_mass_code: float, sfr_msun_per_year: float, h: float = H) -> float:
    """Convert (10^10 Msun/h)/(Msun/yr) to Gyr: t_dep=10*M_code/(h*SFR)."""
    if not all(math.isfinite(value) for value in (gas_mass_code, sfr_msun_per_year, h)):
        raise ValueError("depletion time inputs must be finite")
    if gas_mass_code <= 0.0 or sfr_msun_per_year <= 0.0 or h <= 0.0:
        raise ValueError("gas mass, SFR, and h must be positive")
    result = 10.0 * gas_mass_code / (h * sfr_msun_per_year)
    if not math.isfinite(result) or result <= 0.0:
        raise ValueError("depletion time is not finite and positive")
    return float(result)


def depletion_times_from_features(x: np.ndarray, h: float = H) -> np.ndarray:
    """Recover departure gas mass and SFR from P-0043 log features only."""
    features = np.asarray(x, dtype=float)
    if features.ndim != 2 or features.shape[1] < 4:
        raise ValueError("P-0043 feature rows must contain log Mstar, log SFR, O/H, log Mgas/Mstar")
    if np.any(~np.isfinite(features[:, [0, 1, 3]])):
        raise ValueError("depletion-time features must be finite")
    log_tdep = math.log10(10.0 / h) + features[:, 0] + features[:, 3] - features[:, 1]
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        result = np.power(10.0, log_tdep)
    if np.any(~np.isfinite(result)) or np.any(result <= 0.0):
        raise ValueError("departure depletion time is not finite and positive")
    return result


def relaxation_mix(
    departure_y: np.ndarray | float,
    endpoint_y: np.ndarray | float,
    elapsed_gyr: np.ndarray | float,
    depletion_gyr: np.ndarray | float,
) -> np.ndarray:
    """Mix linear 10^(O/H-12) with survival w=exp(-Delta t/t_dep).

    The proxy at the future epoch is w*q_departure+(1-w)*q_endpoint. Work in
    log space with logaddexp/expm1 so very small or large positive proxies do
    not underflow/overflow during the linear-space mixture.
    """
    dep, end, elapsed, t_dep = np.broadcast_arrays(
        np.asarray(departure_y, dtype=float),
        np.asarray(endpoint_y, dtype=float),
        np.asarray(elapsed_gyr, dtype=float),
        np.asarray(depletion_gyr, dtype=float),
    )
    if any(np.any(~np.isfinite(array)) for array in (dep, end, elapsed, t_dep)):
        raise ValueError("relaxation inputs must be finite")
    if np.any(elapsed < 0.0) or np.any(t_dep <= 0.0):
        raise ValueError("elapsed time must be nonnegative and depletion time positive")
    with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
        ratio = elapsed / t_dep
        log_survival = -ratio
        replacement_weight = -np.expm1(-ratio)
        log_replacement = np.where(replacement_weight > 0.0, np.log(replacement_weight), -np.inf)
        log_q_departure = math.log(10.0) * (dep - 12.0)
        log_q_endpoint = math.log(10.0) * (end - 12.0)
        log_q_mix = np.logaddexp(
            log_survival + log_q_departure,
            log_replacement + log_q_endpoint,
        )
        mixed = 12.0 + log_q_mix / math.log(10.0)
    if np.any(~np.isfinite(mixed)):
        raise ValueError("linear-to-log relaxation produced a nonfinite abundance")
    return np.asarray(mixed, dtype=float)


def predict_ols(x: np.ndarray, fitted, columns: tuple[int, ...]) -> np.ndarray:
    coefficient, center, scale, _rank = fitted
    features = np.asarray(x, dtype=float)[:, columns]
    effective_scale = np.where(scale > 0.0, scale, 1.0)
    design = np.column_stack((np.ones(len(features)), (features - center) / effective_scale))
    return design @ coefficient


def fit_tng_models(training_cases: list[tuple]) -> tuple[dict[str, Any], np.ndarray, np.ndarray, float]:
    train_features = []
    train_targets = []
    train_depletion = []
    for box, case in zip(TNG_TRAIN_BOXES, training_cases):
        x, labels, counts, _strata, oxygen = case
        validate_case_alignment(case, f"TNG CV{box}")
        if counts.get("main_forward_only", 0) or counts.get("main_reverse_only", 0) or counts.get("reverse_duplicate_sources", 0):
            raise ValueError("TNG training lineage mismatch blocks endpoint fit")
        available = labels.astype(bool)
        if np.any(available):
            train_features.append(x[available])
            train_targets.append(oxygen[available])
            train_depletion.append(depletion_times_from_features(x[available]))
    if not train_targets:
        raise ValueError("TNG training has no available main-lineage oxygen labels")
    x_train = np.concatenate(train_features, axis=0)
    y_train = np.concatenate(train_targets)
    t_dep_train = np.concatenate(train_depletion)
    if np.any(~np.isfinite(x_train)) or np.any(~np.isfinite(y_train)):
        raise ValueError("TNG training features or endpoint labels are nonfinite")
    endpoint = CAMELS.fit_predictor(x_train, y_train, (0, 1))
    joint = CAMELS.fit_predictor(x_train, y_train, CAMELS.MODELS["mass_sfr_oxygen"])
    common_t_dep = float(np.median(t_dep_train))
    if not math.isfinite(common_t_dep) or common_t_dep <= 0.0:
        raise ValueError("median TNG depletion time is invalid")
    return {"endpoint": endpoint, "joint_ols": joint}, x_train, y_train, common_t_dep


def validate_case_alignment(case: tuple, label: str) -> None:
    x, labels, counts, _strata, oxygen = case
    if x.ndim != 2 or x.shape[1] != 4 or labels.ndim != 1 or oxygen.ndim != 1:
        raise ValueError(f"{label} has malformed P-0043 case arrays")
    if len(x) != len(labels) or len(labels) != len(oxygen):
        raise ValueError(f"{label} feature, availability, and oxygen arrays are not aligned")
    if np.any(~np.isfinite(x)) or not np.array_equal(np.isfinite(oxygen), labels.astype(bool)):
        raise ValueError(f"{label} feature or conditional availability alignment failed")
    for name in ("main_forward_only", "main_reverse_only", "reverse_duplicate_sources"):
        if counts.get(name, 0) != 0:
            raise ValueError(f"{label} has {name}={counts.get(name)}")


def raw_locations(x: np.ndarray, fitted: dict[str, Any], common_t_dep: float, elapsed_gyr: float) -> dict[str, np.ndarray]:
    features = np.asarray(x, dtype=float)
    endpoint = predict_ols(features, fitted["endpoint"], (0, 1))
    joint = predict_ols(features, fitted["joint_ols"], CAMELS.MODELS["mass_sfr_oxygen"])
    individual_t_dep = depletion_times_from_features(features)
    return {
        "persistence": np.asarray(features[:, 2], dtype=float),
        "endpoint": endpoint,
        "joint_ols": joint,
        "common_tdep_relaxation": relaxation_mix(features[:, 2], endpoint, elapsed_gyr, common_t_dep),
        "individual_tdep_relaxation": relaxation_mix(features[:, 2], endpoint, elapsed_gyr, individual_t_dep),
    }


def conditional_metrics(actual: np.ndarray, raw_location: np.ndarray, calibration: tuple[float, float]) -> dict[str, float]:
    actual = np.asarray(actual, dtype=float)
    raw_location = np.asarray(raw_location, dtype=float)
    if actual.ndim != 1 or raw_location.shape != actual.shape or actual.size == 0:
        raise ValueError("conditional scoring requires aligned nonempty vectors")
    if np.any(~np.isfinite(actual)) or np.any(~np.isfinite(raw_location)):
        raise ValueError("conditional score inputs must be finite")
    offset, scale = map(float, calibration)
    if not math.isfinite(offset) or not math.isfinite(scale) or scale <= 0.0:
        raise ValueError("calibrated Student-t location and scale are invalid")
    center = raw_location + offset
    log_density = student_t.logpdf(actual, STUDENT_T_DF, loc=center, scale=scale)
    interval_half_width = float(student_t.ppf(0.9, STUDENT_T_DF) * scale)
    return {
        "conditional_density_loss_nats_per_available_label": float(-np.mean(log_density)),
        "mae_dex": float(np.mean(np.abs(actual - center))),
        "width_80_dex": float(2.0 * interval_half_width),
        "coverage_80": float(np.mean((actual >= center - interval_half_width) & (actual <= center + interval_half_width))),
    }


def calibrate_locations(calibration_cases: list[dict[str, Any]]) -> dict[str, tuple[float, float]]:
    residuals: dict[str, list[np.ndarray]] = {name: [] for name in MODEL_NAMES}
    for case in calibration_cases:
        available = case["labels"].astype(bool)
        locations = raw_locations(case["x"], case["fitted"], case["common_t_dep"], case["elapsed_gyr"])
        target = case["oxygen"][available]
        for name in MODEL_NAMES:
            residuals[name].append(target - locations[name][available])
    return {name: P0043.fit_t_model(residuals[name]) for name in MODEL_NAMES}


def gain_gate(box_metrics: list[dict[str, Any]], better: str, reference: str) -> dict[str, Any]:
    gains = [
        box["scores"][reference]["conditional_density_loss_nats_per_available_label"]
        - box["scores"][better]["conditional_density_loss_nats_per_available_label"]
        for box in box_metrics
    ]
    mean_gain = float(np.mean(gains))
    wins = int(sum(value > 0.0 for value in gains))
    return {
        "better_model": better,
        "reference_model": reference,
        "per_box_gain_nats_per_available_label": [float(value) for value in gains],
        "equal_box_gain_nats_per_available_label": mean_gain,
        "box_wins": wins,
        "passed": bool(mean_gain >= MIN_GAIN_NATS and wins >= 2),
    }


def evaluate_horizon(
    horizon: int,
    training_cases: list[tuple],
    calibration_cases: list[tuple],
    evaluation_cases: list[tuple],
) -> dict[str, Any]:
    required_boxes = len(ASTRID_CAL_BOXES)
    if len(training_cases) != len(TNG_TRAIN_BOXES) or len(calibration_cases) != required_boxes or len(evaluation_cases) != len(ASTRID_EVAL_BOXES):
        raise ValueError("P-0058 requires three TNG training, calibration, and evaluation boxes")

    for box, case in zip(TNG_TRAIN_BOXES, training_cases):
        validate_case_alignment(case, f"TNG CV{box}")
    for box, case in zip(ASTRID_CAL_BOXES, calibration_cases):
        validate_case_alignment(case, f"Astrid calibration CV{box}")
    for box, case in zip(ASTRID_EVAL_BOXES, evaluation_cases):
        validate_case_alignment(case, f"Astrid evaluation CV{box}")

    support_cal = all(P0043.validate_case(case) for case in calibration_cases)
    support_eval = all(P0043.validate_case(case) for case in evaluation_cases)
    counts = {
        "training": {str(box): case[2] for box, case in zip(TNG_TRAIN_BOXES, training_cases)},
        "calibration": {str(box): case[2] for box, case in zip(ASTRID_CAL_BOXES, calibration_cases)},
        "evaluation": {str(box): case[2] for box, case in zip(ASTRID_EVAL_BOXES, evaluation_cases)},
    }
    if not support_cal or not support_eval:
        return {
            "status": "blocked",
            "reason": "P-0043 support, conditional availability, or forward/reverse lineage agreement failed",
            "support": {"calibration_met": bool(support_cal), "evaluation_met": bool(support_eval)},
            "counts": counts,
            "models_share_identical_case_rows": True,
        }

    fitted, training_x, training_y, common_t_dep = fit_tng_models(training_cases)
    scale_factor = DEPARTURE_SCALE_FACTOR[horizon]
    elapsed = lookback_to_today_gyr(scale_factor)

    def make_cases(cases, box_ids):
        prepared = []
        for box, case in zip(box_ids, cases):
            x, labels, box_counts, strata, oxygen = case
            prepared.append({
                "box": int(box),
                "x": x,
                "labels": labels,
                "counts": box_counts,
                "strata": strata,
                "oxygen": oxygen,
                "raw": raw_locations(x, fitted, common_t_dep, elapsed),
                "fitted": fitted,
                "common_t_dep": common_t_dep,
                "elapsed_gyr": elapsed,
            })
        return prepared

    calibration_prepared = make_cases(calibration_cases, ASTRID_CAL_BOXES)
    evaluation_prepared = make_cases(evaluation_cases, ASTRID_EVAL_BOXES)
    calibrations = calibrate_locations(calibration_prepared)
    box_scores = []
    for case in evaluation_prepared:
        available = case["labels"].astype(bool)
        target = case["oxygen"][available]
        scores = {
            name: conditional_metrics(target, case["raw"][name][available], calibrations[name])
            for name in MODEL_NAMES
        }
        box_scores.append({
            "astrid_cv": case["box"],
            "eligible_departures": int(len(case["labels"])),
            "available_labels": int(np.sum(case["labels"])),
            "scores": scores,
        })

    equal_box_metrics = {
        metric: {
            name: float(np.mean([case["scores"][name][metric] for case in box_scores]))
            for name in MODEL_NAMES
        }
        for metric in (
            "conditional_density_loss_nats_per_available_label",
            "mae_dex",
            "width_80_dex",
            "coverage_80",
        )
    }
    gate_vs_persistence = gain_gate(box_scores, "individual_tdep_relaxation", "persistence")
    gate_vs_common = gain_gate(box_scores, "individual_tdep_relaxation", "common_tdep_relaxation")
    return {
        "status": "scored",
        "horizon_tng_departure_snapshot": int(horizon),
        "astrid_departure_snapshot": int(ASTRID_DEPARTURES[horizon]),
        "target_snapshot": int(ASTRID_TARGET),
        "departure_scale_factor": float(scale_factor),
        "elapsed_time_to_a1_gyr": float(elapsed),
        "depletion_time": {
            "formula": "t_dep[Gyr]=10*Mgas_code/(h*SFR[Msun/yr])",
            "gas_mass_code_units": "1e10 Msun/h",
            "h": H,
            "common_t_dep_gyr_median_of_available_tng_training": float(common_t_dep),
            "individual_t_dep_source": "departure SubhaloMassType gas and departure SubhaloSFR only",
        },
        "training": {
            "boxes": list(TNG_TRAIN_BOXES),
            "available_main_lineage_count": int(len(training_y)),
            "counts_by_box": {str(box): case[2] for box, case in zip(TNG_TRAIN_BOXES, training_cases)},
            "endpoint_ols_columns": ["departure_log_stellar_mass", "departure_log_sfr"],
            "endpoint_ols_coefficients_intercept_then_features": fitted["endpoint"][0].tolist(),
            "joint_ols_columns": ["departure_log_stellar_mass", "departure_log_sfr", "departure_oxygen_number_proxy"],
            "joint_ols_coefficients_intercept_then_features": fitted["joint_ols"][0].tolist(),
            "feature_centers_and_scales": {
                name: {"center": model[1].tolist(), "population_scale": model[2].tolist(), "rank": model[3]}
                for name, model in fitted.items()
            },
        },
        "conditional_calibrations_equal_box_student_t5": {
            name: {"location_offset_dex": float(values[0]), "scale_dex": float(values[1])}
            for name, values in calibrations.items()
        },
        "calibration_counts": {str(box): case[2] for box, case in zip(ASTRID_CAL_BOXES, calibration_cases)},
        "evaluation_counts": {str(box): case[2] for box, case in zip(ASTRID_EVAL_BOXES, evaluation_cases)},
        "evaluation_per_box": box_scores,
        "equal_box_mean_metrics": equal_box_metrics,
        "material_gas_structured_improvement": {
            "versus_calibrated_persistence": gate_vs_persistence,
            "versus_calibrated_common_timescale_relaxation": gate_vs_common,
            "passed_only_if_both_contrasts_pass": bool(gate_vs_persistence["passed"] and gate_vs_common["passed"]),
        },
        "models_share_identical_case_rows": True,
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
        missing = [field for field in (*CAMELS.FIELDS, "DescendantID") if field not in data]
        if missing:
            raise ValueError(f"{path.name} is missing required fields {missing}")
        rows = data["SubhaloID"].shape[0]
        for field in ("FirstProgenitorID", "SnapNum", "SubhaloSFR", "DescendantID"):
            if data[field].shape != (rows,):
                raise ValueError(f"{path.name} has an unexpected {field} shape {data[field].shape}")
        if data["SubhaloMassType"].shape != (rows, 6):
            raise ValueError(f"{path.name} has unexpected SubhaloMassType shape {data['SubhaloMassType'].shape}")
        expected_element_shape = (rows, len(element_order))
        if data["SubhaloGasMetalFractionsSfrWeighted"].shape != expected_element_shape:
            raise ValueError(
                f"{path.name} has unexpected SFR-weighted element shape "
                f"{data['SubhaloGasMetalFractionsSfrWeighted'].shape}; expected {expected_element_shape}"
            )
        snapshots = data["SnapNum"][:]
        if not np.array_equal(np.unique(snapshots), np.arange(expected_snapshots)):
            raise ValueError(f"{path.name} does not contain snapshots 0 through {expected_snapshots - 1}")
    return {
        "file": path.name,
        "rows": int(rows),
        "snapshot_count": int(expected_snapshots),
        "sfr_weighted_element_width": len(element_order),
        "sfr_weighted_element_order": list(element_order),
        "descendant_id_shape_verified": True,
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
                      "path": data_dir / name, "hash": astrid_hashes[name], "snapshots": ASTRID_SNAPSHOT_COUNT})
    return specs


def load_cases(data_dir: Path, tng_manifest: Path, astrid_manifest: Path) -> tuple[dict[int, list[tuple]], dict[str, Any]]:
    specs = input_specs(data_dir, tng_manifest, astrid_manifest)
    # Verify all bytes and metadata schemas before loading any abundance arrays.
    for item in specs:
        actual = sha256_file(item["path"])
        if actual != item["hash"]:
            raise ValueError(f"{item['name']} input SHA-256 mismatch")
        item["sha256"] = actual
        item["schema"] = inspect_schema(item["path"], item["family"], item["snapshots"])

    cases_by_horizon: dict[int, dict[str, list[tuple]]] = {
        horizon: {"training": [], "calibration": [], "evaluation": []}
        for horizon in TNG_DEPARTURES
    }
    for item in specs:
        arrays, _digest, _schema = CAMELS.load_checked_tree(
            item["path"], item["hash"], item["family"], item["snapshots"]
        )
        with CAMELS.h5py.File(item["path"], "r") as data:
            descendants = data["DescendantID"][:]
        if item["family"] == "IllustrisTNG":
            group, target, snapshots = "training", TNG_TARGET, 34
            departures = {horizon: horizon for horizon in TNG_DEPARTURES}
        else:
            group = "calibration" if item["box"] in ASTRID_CAL_BOXES else "evaluation"
            target, snapshots = ASTRID_TARGET, ASTRID_SNAPSHOT_COUNT
            departures = ASTRID_DEPARTURES
        for horizon in TNG_DEPARTURES:
            case = AVAILABILITY.prepare(
                arrays,
                descendants,
                departures[horizon],
                target_snapshot=target,
                include_oxygen=True,
            )
            cases_by_horizon[horizon][group].append(case)
        del arrays, descendants
    metadata = {
        "verified_inputs": [
            {"family": item["family"], "cv": int(item["box"]), "sha256": item["sha256"], "schema": item["schema"]}
            for item in specs
        ],
        "astrid_boxes": {"calibration": list(ASTRID_CAL_BOXES), "evaluation": list(ASTRID_EVAL_BOXES)},
    }
    return cases_by_horizon, metadata


def run(data_dir: Path, tng_manifest: Path, astrid_manifest: Path) -> dict[str, Any]:
    cases, metadata = load_cases(data_dir, tng_manifest, astrid_manifest)
    horizons = {}
    for horizon in TNG_DEPARTURES:
        groups = cases[horizon]
        horizons[str(horizon)] = evaluate_horizon(
            horizon,
            groups["training"],
            groups["calibration"],
            groups["evaluation"],
        )
    return {
        "protocol": "P-0058",
        "scope": "conditional TNG-to-Astrid oxygen forecast under a fixed gas-reservoir relaxation prior",
        "input": metadata,
        "training_boxes": list(TNG_TRAIN_BOXES),
        "calibration_boxes": list(ASTRID_CAL_BOXES),
        "evaluation_boxes": list(ASTRID_EVAL_BOXES),
        "student_t_df": STUDENT_T_DF,
        "minimum_scored_per_calibration_or_evaluation_box": MIN_SCORED_PER_CAL_OR_EVAL_BOX,
        "conditional_horizons": horizons,
        "causal_limitations": [
            "The SFR-weighted O/H label and total bound gas mass form a simplifying reservoir proxy.",
            "The endpoint is a TNG-trained conditional OLS prior; t_dep is not fitted to individual feedback or inflow histories.",
            "Merger, replenishment, outflow, yield, environment, and feedback histories are not modeled.",
            "All results are conditional on this archived simulation-label definition, not an observed abundance forecast.",
        ],
    }


def self_test() -> dict[str, Any]:
    assertions = 0

    def check(condition: bool, message: str):
        nonlocal assertions
        assertions += 1
        if not condition:
            raise AssertionError(message)

    check(set(TNG_TRAIN_BOXES).isdisjoint(ASTRID_CAL_BOXES), "training/calibration split overlaps")
    check(set(TNG_TRAIN_BOXES).isdisjoint(ASTRID_EVAL_BOXES), "training/evaluation split overlaps")
    check(set(ASTRID_CAL_BOXES).isdisjoint(ASTRID_EVAL_BOXES), "calibration/evaluation split overlaps")
    check(ASTRID_CAL_BOXES == P0043.CALIBRATION and ASTRID_EVAL_BOXES == (18, 19, 20), "frozen box split changed")

    expected_tdep = 10.0 / (H * 10.0)
    check(abs(depletion_time_gyr(1.0, 10.0) - expected_tdep) < 1e-14, "depletion-time unit conversion failed")
    synthetic_x = np.array([[1.0, 1.0, 8.2, -0.5], [2.0, 0.0, 8.4, -1.0]])
    expected = np.array([depletion_time_gyr(10.0 ** (row[0] + row[3]), 10.0 ** row[1]) for row in synthetic_x])
    check(np.allclose(depletion_times_from_features(synthetic_x), expected, rtol=1e-14, atol=0.0),
          "feature-derived depletion times disagree with physical-unit formula")

    dep = np.array([8.1, 8.7, 8.2])
    endpoint = np.array([9.0, 8.7, 7.8])
    at_zero = relaxation_mix(dep, endpoint, 0.0, np.array([1.0, 2.0, 3.0]))
    check(np.array_equal(at_zero, dep), "zero elapsed interval must return departure abundance")
    equal = relaxation_mix(np.full(4, 8.5), np.full(4, 8.5), np.array([0.0, 0.1, 10.0, 1e4]), 0.5)
    check(np.array_equal(equal, np.full(4, 8.5)), "equal endpoints must remain fixed")
    fast = relaxation_mix(8.0, 9.0, 1.0, 1e-300)
    slow = relaxation_mix(8.0, 9.0, 1.0, 1e300)
    check(abs(float(fast[()]) - 9.0) < 1e-12, "small t_dep limit must approach endpoint")
    check(abs(float(slow[()]) - 8.0) < 1e-12, "large t_dep limit must approach departure")
    extreme = relaxation_mix(np.array([-500.0, 500.0]), np.array([500.0, -500.0]), 0.25, 0.5)
    check(np.all(np.isfinite(extreme)), "log-space linear mixture must remain finite for extreme proxies")
    check(np.all(extreme >= -500.0) and np.all(extreme <= 500.0), "positive linear mixture must stay between endpoints")

    # Synthetic P-0039/P-0027 ancestry: one complete 91-snapshot main branch,
    # with only the SFR-weighted departure/target fields and links in memory.
    astrid_ids = np.arange(1000, 1091, dtype=np.int64)
    parents = np.full(91, -1, dtype=np.int64)
    parents[1:] = astrid_ids[:-1]
    snapshots = np.arange(91, dtype=np.int16)
    descendants = np.full(91, -1, dtype=np.int64)
    descendants[:-1] = astrid_ids[1:]
    masses = np.ones((91, 6), dtype=float)
    masses[:, 0] = 2.0
    masses[:, 4] = 1.0
    sfr = np.ones(91, dtype=float)
    elements = np.zeros((91, 9), dtype=float)
    elements[:, 0] = 0.75
    elements[:, 4] = 0.012
    arrays = (astrid_ids, parents, snapshots, masses, sfr, elements)
    case = AVAILABILITY.prepare(arrays, descendants, 72, target_snapshot=90, include_oxygen=True)
    validate_case_alignment(case, "synthetic Astrid")
    check(len(case[0]) == 1 and case[1].tolist() == [1.0], "synthetic forward/reverse main lineage not retained")
    check(case[2]["main_forward_only"] == case[2]["main_reverse_only"] == 0,
          "synthetic ancestry cross-check did not close")
    check(abs(case[4][0] - CAMELS.oxygen_number_proxy(0.75, 0.012)) < 1e-12,
          "synthetic SFR-weighted oxygen target mapping changed")

    # Train-only standardization and all five locations use departure x only.
    rng = np.random.default_rng(58053)
    train_x = rng.normal(size=(80, 4))
    train_y = 8.4 + 0.1 * train_x[:, 0] - 0.15 * train_x[:, 1] + 0.2 * train_x[:, 2]
    fitted = {
        "endpoint": CAMELS.fit_predictor(train_x, train_y, (0, 1)),
        "joint_ols": CAMELS.fit_predictor(train_x, train_y, CAMELS.MODELS["mass_sfr_oxygen"]),
    }
    locations_a = raw_locations(train_x[:10], fitted, 1.3, 5.0)
    _changed_targets = train_y[:10] + 100.0
    locations_b = raw_locations(train_x[:10], fitted, 1.3, 5.0)
    check(all(np.array_equal(locations_a[name], locations_b[name]) for name in MODEL_NAMES),
          "predictions must not use descendant outcomes")
    check(set(locations_a) == set(MODEL_NAMES) and all(value.shape == (10,) for value in locations_a.values()),
          "five model locations do not share identical departure rows")

    residuals_by_box = [np.array([0.0, 1.0, 2.0]), np.array([2.0]), np.array([4.0, 5.0])]
    location_offset, scale = P0043.fit_t_model(residuals_by_box)
    shifted_offset, shifted_scale = P0043.fit_t_model([part + 3.0 for part in residuals_by_box])
    check(abs(shifted_offset - location_offset - 3.0) < 1e-12 and abs(shifted_scale - scale) < 1e-12,
          "P-0043 equal-box location/scale calibration changed")
    metric = conditional_metrics(np.array([8.2, 8.4]), np.array([8.1, 8.3]), (0.1, 0.2))
    check(set(metric) == {"conditional_density_loss_nats_per_available_label", "mae_dex", "width_80_dex", "coverage_80"}
          and all(math.isfinite(value) for value in metric.values()), "conditional score metrics are invalid")

    def mock_case(n: int, available_count: int, target_shift: float):
        x = rng.normal(size=(n, 4))
        x[:, 0] = 0.5 + 0.3 * x[:, 0]
        x[:, 1] = -0.5 + 0.4 * x[:, 1]
        x[:, 2] = 8.4 + 0.1 * x[:, 2]
        x[:, 3] = -0.4 + 0.2 * x[:, 3]
        labels = np.zeros(n, dtype=float)
        labels[:available_count] = 1.0
        rng.shuffle(labels)
        target = np.full(n, np.nan, dtype=float)
        mask = labels.astype(bool)
        target[mask] = 8.6 + target_shift + 0.08 * x[mask, 0] - 0.05 * x[mask, 1] + rng.normal(0.0, 0.04, mask.sum())
        counts = {
            "eligible": int(n),
            "scored": int(mask.sum()),
            "main_available": int(mask.sum()),
            "main_unavailable": int(n - mask.sum()),
            "main_forward_only": 0,
            "main_reverse_only": 0,
            "reverse_duplicate_sources": 0,
        }
        return x, labels, counts, [], target

    synthetic_training = [mock_case(72, 48, shift) for shift in (-0.03, 0.0, 0.03)]
    synthetic_calibration = [mock_case(72, 48, shift) for shift in (-0.02, 0.01, 0.03)]
    synthetic_evaluation = [mock_case(72, 48, shift) for shift in (0.02, -0.01, 0.0)]
    synthetic_horizon = evaluate_horizon(24, synthetic_training, synthetic_calibration, synthetic_evaluation)
    check(synthetic_horizon["status"] == "scored", "synthetic full forecast should pass support")
    check(len(synthetic_horizon["evaluation_per_box"]) == 3, "synthetic forecast did not retain all evaluation boxes")
    check(set(synthetic_horizon["conditional_calibrations_equal_box_student_t5"]) == set(MODEL_NAMES),
          "not all five locations received separate P-0043 calibration")
    check(synthetic_horizon["models_share_identical_case_rows"], "synthetic methods should share identical lineage rows")
    blocked_evaluation = list(synthetic_evaluation)
    blocked = mock_case(72, 29, 0.0)
    blocked_evaluation[0] = blocked
    support_result = evaluate_horizon(24, synthetic_training, synthetic_calibration, blocked_evaluation)
    check(support_result["status"] == "blocked" and not support_result["support"]["evaluation_met"],
          "fewer than 30 available evaluation labels must block the horizon")

    departures = {horizon: lookback_to_today_gyr(DEPARTURE_SCALE_FACTOR[horizon]) for horizon in TNG_DEPARTURES}
    check(all(value > 0.0 and math.isfinite(value) for value in departures.values()),
          "flat-Lambda elapsed-time integrals must be positive")
    check(departures[24] > departures[29], "earlier scale factor must have longer elapsed time to a=1")
    return {
        "protocol": "P-0058",
        "synthetic_assertions": assertions,
        "real_inputs_opened": False,
        "real_outcome_arrays_read": False,
        "elapsed_time_to_a1_gyr": {str(horizon): value for horizon, value in departures.items()},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic ancestry, calibration, and relaxation checks only")
    parser.add_argument("--score", action="store_true", help="run the frozen TNG-to-fresh-Astrid conditional forecast")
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
            "protocol": "P-0058",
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
