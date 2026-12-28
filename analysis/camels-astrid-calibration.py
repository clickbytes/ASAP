"""P-0032 calibration and ranking diagnostics for the Astrid transfer.

This program reuses the P-0027 sample preparation and TNG model fitter.  Its
calibration set is Astrid CV6-8; CV9-11 are the untouched evaluation set.
Run ``--self-test`` for in-memory synthetic fixtures only.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
TNG_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
ASTRID_CAL_MANIFEST = ROOT / "research" / "camels-astrid-input-hashes.json"
ASTRID_TEST_MANIFEST = ROOT / "research" / "camels-astrid-calibration-hashes.json"

TNG_TRAIN_BOXES = (0, 1, 2)
ASTRID_CAL_BOXES = (6, 7, 8)
ASTRID_TEST_BOXES = (9, 10, 11)
TNG_DEPARTURES = (24, 29)
ASTRID_DEPARTURE = {24: 72, 29: 82}
TNG_TARGET = 33
ASTRID_TARGET = 90
MIN_AVAILABLE_PER_BOX = 30

RAW_NAMES = ("training_median", "persistence", "mass_sfr",
             "mass_sfr_oxygen", "mass_sfr_oxygen_gas")
OFFSET_NAMES = ("persistence", "mass_sfr_oxygen", "mass_sfr_oxygen_gas")
AFFINE_NAMES = ("mass_sfr_oxygen", "mass_sfr_oxygen_gas")


def load_shared_module():
    shared_path = ROOT / "analysis" / "camels-descendant-oxygen.py"
    spec = importlib.util.spec_from_file_location("camels_descendant_oxygen_shared", shared_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load shared P-0027 implementation at {shared_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CAMELS = load_shared_module()


def read_manifest(path: Path, required: tuple[str, ...]) -> dict[str, str]:
    manifest = json.loads(path.read_text(encoding="utf-8"))
    missing = [name for name in required if name not in manifest]
    if missing:
        raise ValueError(f"Hash manifest {path.name} is missing: {missing}")
    return {name: str(manifest[name]) for name in required}


def hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def inspect_schema(path: Path, family: str, expected_snapshots: int) -> dict[str, Any]:
    """Check HDF5 names, shapes, and snapshot metadata without reading labels."""
    element_order = CAMELS.ELEMENT_ORDERS[family]
    with CAMELS.h5py.File(path, "r") as data:
        missing = [name for name in CAMELS.FIELDS if name not in data]
        if missing:
            raise ValueError(f"{path.name} is missing required fields {missing}")
        rows = data["SubhaloID"].shape[0]
        for name in ("FirstProgenitorID", "SnapNum", "SubhaloSFR"):
            if data[name].shape != (rows,):
                raise ValueError(f"{path.name} has invalid {name} shape {data[name].shape}")
        if data["SubhaloMassType"].shape != (rows, 6):
            raise ValueError(f"{path.name} has invalid SubhaloMassType shape {data['SubhaloMassType'].shape}")
        element_shape = data["SubhaloGasMetalFractionsSfrWeighted"].shape
        if element_shape != (rows, len(element_order)):
            raise ValueError(
                f"{path.name} has SFR-weighted element shape {element_shape}; "
                f"{family} requires {len(element_order)} documented columns"
            )
        # SnapNum is metadata needed to establish the epoch grid, not a label.
        snapshots = data["SnapNum"][:]
        if not np.array_equal(np.unique(snapshots), np.arange(expected_snapshots)):
            raise ValueError(f"{path.name} does not contain snapshots 0..{expected_snapshots - 1}")
    return {
        "file": path.name,
        "rows": int(rows),
        "snapshot_count": expected_snapshots,
        "snapshot_range": [0, expected_snapshots - 1],
        "sfr_weighted_element_width": len(element_order),
        "sfr_weighted_element_order": list(element_order),
    }


def load_arrays(path: Path) -> tuple[np.ndarray, ...]:
    """Load only the P-0026/P-0027 fields after the full-set preflight."""
    with CAMELS.h5py.File(path, "r") as data:
        return tuple(data[name][:] for name in CAMELS.FIELDS)


def prepare_case(arrays: tuple[np.ndarray, ...], family: str, box: int, horizon: int) -> dict[str, Any]:
    if family == "IllustrisTNG":
        x, y, counts = CAMELS.prepare_horizon(
            arrays, horizon, target_snapshot=TNG_TARGET, snapshot_count=34
        )
    else:
        x, y, counts = CAMELS.prepare_horizon(
            arrays, ASTRID_DEPARTURE[horizon], target_snapshot=ASTRID_TARGET, snapshot_count=91
        )
    return {"family": family, "cv": box, "x": x, "y": y, "counts": counts}


def fit_tng_models(training_cases: list[dict[str, Any]]) -> tuple[np.ndarray, dict[str, Any]]:
    train_x = np.concatenate([case["x"] for case in training_cases], axis=0)
    train_y = np.concatenate([case["y"] for case in training_cases], axis=0)
    if not len(train_y):
        raise ValueError("No eligible TNG training targets")
    models = {}
    for name in CAMELS.MODELS:
        try:
            models[name] = CAMELS.fit_predictor(train_x, train_y, CAMELS.MODELS[name])
        except CAMELS.RankError as error:
            raise ValueError(f"P-0027 TNG model {name} is rank deficient ({error.rank}/{error.columns})") from error
    return train_y, models


def model_predictions(x: np.ndarray, train_y: np.ndarray, models: dict[str, Any]) -> dict[str, np.ndarray]:
    predictions: dict[str, np.ndarray] = {
        "training_median": np.full(len(x), np.median(train_y), dtype=float),
        "persistence": np.asarray(x[:, 2], dtype=float),
    }
    for name, (coefficient, center, scale, _) in models.items():
        design = np.column_stack((np.ones(len(x)), (x[:, CAMELS.MODELS[name]] - center) / scale))
        predictions[name] = design @ coefficient
    return predictions


def box_balanced_mean(values_by_box: list[np.ndarray]) -> float:
    if not values_by_box or any(len(values) == 0 for values in values_by_box):
        raise ValueError("A box-balanced mean requires nonempty boxes")
    return float(np.mean([float(np.mean(values)) for values in values_by_box]))


def fit_offset(calibration_cases: list[dict[str, Any]], prediction_name: str) -> float:
    residuals = [case["y"] - case["raw"][prediction_name] for case in calibration_cases]
    return box_balanced_mean(residuals)


def fit_affine(calibration_cases: list[dict[str, Any]], prediction_name: str) -> dict[str, Any]:
    if len(calibration_cases) != 3 or any(len(case["y"]) == 0 for case in calibration_cases):
        return {"status": "blocked", "reason": "affine calibration requires three nonempty calibration boxes"}
    predictions = np.concatenate([case["raw"][prediction_name] for case in calibration_cases])
    outcomes = np.concatenate([case["y"] for case in calibration_cases])
    weights = np.concatenate([
        np.full(len(case["y"]), 1.0 / len(case["y"]), dtype=float)
        for case in calibration_cases
    ])
    design = np.column_stack((np.ones(len(predictions)), predictions))
    root_weight = np.sqrt(weights)
    coefficient, _, rank, _ = np.linalg.lstsq(
        design * root_weight[:, None], outcomes * root_weight, rcond=None
    )
    if int(rank) != 2:
        return {"status": "blocked", "reason": "rank-deficient affine calibration",
                "rank": int(rank), "design_columns": 2}
    return {"status": "fit", "intercept": float(coefficient[0]),
            "slope": float(coefficient[1]), "rank": int(rank), "design_columns": 2}


def average_ranks(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    if values.ndim != 1:
        raise ValueError("Spearman inputs must be one-dimensional")
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    start = 0
    while start < len(values):
        stop = start + 1
        while stop < len(values) and values[order[stop]] == values[order[start]]:
            stop += 1
        ranks[order[start:stop]] = ((start + 1) + stop) / 2.0
        start = stop
    return ranks


def spearman(left: np.ndarray, right: np.ndarray) -> float | None:
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    if left.ndim != 1 or right.ndim != 1 or len(left) != len(right):
        raise ValueError("Spearman inputs must be equal-length one-dimensional arrays")
    if len(left) < 2 or np.all(left == left[0]) or np.all(right == right[0]):
        return None
    left_ranks = average_ranks(left)
    right_ranks = average_ranks(right)
    if np.std(left_ranks) == 0.0 or np.std(right_ranks) == 0.0:
        return None
    return float(np.corrcoef(left_ranks, right_ranks)[0, 1])


def add_predictions(case: dict[str, Any], train_y: np.ndarray, models: dict[str, Any]) -> dict[str, Any]:
    result = dict(case)
    result["raw"] = model_predictions(case["x"], train_y, models)
    return result


def calibrate_cases(calibration_cases: list[dict[str, Any]], other_cases: list[dict[str, Any]]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    parameters: dict[str, Any] = {"offset": {}, "affine": {}}
    for name in OFFSET_NAMES:
        parameters["offset"][name] = fit_offset(calibration_cases, name)
    for name in AFFINE_NAMES:
        parameters["affine"][name] = fit_affine(calibration_cases, name)

    all_cases = calibration_cases + other_cases
    calibrated = []
    for case in all_cases:
        predictions = dict(case["raw"])
        for name, offset in parameters["offset"].items():
            predictions[f"{name}_offset"] = case["raw"][name] + offset
        for name, fit in parameters["affine"].items():
            if fit["status"] == "fit":
                predictions[f"{name}_affine"] = fit["intercept"] + fit["slope"] * case["raw"][name]
        new_case = dict(case)
        new_case["predictions"] = predictions
        calibrated.append(new_case)
    return parameters, calibrated


def metric_pair(prediction: np.ndarray, actual: np.ndarray) -> dict[str, float | None]:
    return CAMELS.metrics(prediction, actual)


def aggregate_metrics(test_cases: list[dict[str, Any]], prediction_names: list[str]) -> dict[str, Any]:
    per_box = []
    for case in test_cases:
        box_metrics = {
            name: metric_pair(case["predictions"][name], case["y"])
            for name in prediction_names if name in case["predictions"]
        }
        per_box.append({"cv": case["cv"], "counts": case["counts"], "metrics": box_metrics})
    equal_box = {}
    for name in prediction_names:
        available = [box["metrics"][name] for box in per_box if name in box["metrics"]]
        if len(available) != len(per_box) or any(row["mae_dex"] is None for row in available):
            equal_box[name] = {"mae_dex": None, "signed_error_dex": None}
        else:
            equal_box[name] = {
                "mae_dex": float(np.mean([row["mae_dex"] for row in available])),
                "signed_error_dex": float(np.mean([row["signed_error_dex"] for row in available])),
            }
    return {"heldout_boxes": per_box, "equal_box_mean": equal_box}


def gain_gate(test_cases: list[dict[str, Any]], better: str, reference: str, supported: bool) -> dict[str, Any]:
    gains = []
    for case in test_cases:
        if better not in case["predictions"] or reference not in case["predictions"] or not len(case["y"]):
            continue
        gain = float(np.mean(np.abs(case["predictions"][reference] - case["y"]))) - float(
            np.mean(np.abs(case["predictions"][better] - case["y"]))
        )
        gains.append(gain)
    mean_gain = float(np.mean(gains)) if len(gains) == 3 else None
    wins = int(sum(gain > 0.0 for gain in gains))
    return {"better": better, "reference": reference, "gain_dex": mean_gain,
            "positive_boxes": wins,
            "gate_met": bool(supported and mean_gain is not None and mean_gain >= 0.01 and wins >= 2)}


def rank_diagnostics(test_cases: list[dict[str, Any]], prediction_names: list[str]) -> dict[str, Any]:
    target_by_box = []
    change_by_box = []
    for case in test_cases:
        target_ranks = {}
        change_ranks = {}
        departure = case["x"][:, 2]
        observed_change = case["y"] - departure
        for name in prediction_names:
            if name not in case["predictions"]:
                target_ranks[name] = None
                change_ranks[name] = None
                continue
            prediction = case["predictions"][name]
            target_ranks[name] = spearman(prediction, case["y"])
            if name in ("persistence", "persistence_offset"):
                change_ranks[name] = None
            elif name.endswith("_offset"):
                change_ranks[name] = spearman(case["predictions"][name.removesuffix("_offset")] - departure, observed_change)
            else:
                change_ranks[name] = spearman(prediction - departure, observed_change)
        target_by_box.append({"cv": case["cv"], "spearman_rho": target_ranks})
        change_by_box.append({"cv": case["cv"], "spearman_rho": change_ranks})

    def summarize(rows: list[dict[str, Any]]) -> dict[str, Any]:
        result = {}
        for name in prediction_names:
            values = [row["spearman_rho"][name] for row in rows if row["spearman_rho"][name] is not None]
            result[name] = {"equal_box_mean_rho": float(np.mean(values)) if values else None,
                            "defined_boxes": len(values)}
        return result

    below_persistence = {}
    for joint_name in AFFINE_NAMES:
        below = sum(
            row["spearman_rho"].get(joint_name) is not None
            and row["spearman_rho"].get("persistence") is not None
            and row["spearman_rho"][joint_name] < row["spearman_rho"]["persistence"]
            for row in target_by_box
        )
        below_persistence[joint_name] = {
            "boxes": int(below),
            "in_at_least_two_boxes": bool(below >= 2),
        }
    return {
        "target_by_box": target_by_box,
        "target_equal_box_summary": summarize(target_by_box),
        "change_from_departure_by_box": change_by_box,
        "change_from_departure_equal_box_summary": summarize(change_by_box),
        "raw_joint_target_rho_below_raw_persistence": below_persistence,
        "tie_method": "average ranks for exact ties; undefined if either vector is constant",
    }


def observed_change_summaries(test_cases: list[dict[str, Any]]) -> list[dict[str, Any]]:
    summaries = []
    for case in test_cases:
        change = case["y"] - case["x"][:, 2]
        summaries.append({
            "cv": case["cv"],
            "n": int(len(change)),
            "mean_observed_change_dex": float(np.mean(change)) if len(change) else None,
            "median_observed_change_dex": float(np.median(change)) if len(change) else None,
            "std_observed_change_dex": float(np.std(change)) if len(change) else None,
            "fraction_positive_change": float(np.mean(change > 0)) if len(change) else None,
        })
    return summaries


def horizon_report(training_cases: list[dict[str, Any]], calibration_cases: list[dict[str, Any]],
                   test_cases: list[dict[str, Any]], horizon: int) -> dict[str, Any]:
    calibration_supported = all(case["counts"]["scored"] >= MIN_AVAILABLE_PER_BOX for case in calibration_cases)
    evaluation_supported = all(case["counts"]["scored"] >= MIN_AVAILABLE_PER_BOX for case in test_cases)
    if not calibration_supported or not evaluation_supported:
        return {
            "status": "blocked_support",
            "horizon_tng_departure": horizon,
            "horizon_astrid_departure": ASTRID_DEPARTURE[horizon],
            "support": {"minimum_available_per_box": MIN_AVAILABLE_PER_BOX,
                        "calibration_met": calibration_supported, "evaluation_met": evaluation_supported},
            "training_counts": [case["counts"] for case in training_cases],
            "calibration_counts": [case["counts"] for case in calibration_cases],
            "evaluation_counts": [case["counts"] for case in test_cases],
            "reason": "Every calibration and evaluation box must have at least 30 available labels",
        }
    try:
        train_y, models = fit_tng_models(training_cases)
    except ValueError as error:
        return {
            "status": "blocked_training_design",
            "horizon_tng_departure": horizon,
            "horizon_astrid_departure": ASTRID_DEPARTURE[horizon],
            "training_counts": [case["counts"] for case in training_cases],
            "calibration_counts": [case["counts"] for case in calibration_cases],
            "evaluation_counts": [case["counts"] for case in test_cases],
            "reason": str(error),
        }
    calibration_cases = [add_predictions(case, train_y, models) for case in calibration_cases]
    test_cases = [add_predictions(case, train_y, models) for case in test_cases]
    supported = True

    parameters, all_calibrated = calibrate_cases(calibration_cases, test_cases)
    calibrated_tests = all_calibrated[len(calibration_cases):]
    prediction_names = list(RAW_NAMES) + [
        "persistence_offset", "mass_sfr_oxygen_offset", "mass_sfr_oxygen_affine",
        "mass_sfr_oxygen_gas_offset", "mass_sfr_oxygen_gas_affine",
    ]
    scores = aggregate_metrics(calibrated_tests, prediction_names)
    gates = {
        "offset_attribution_joint_vs_raw": gain_gate(
            calibrated_tests, "mass_sfr_oxygen_offset", "mass_sfr_oxygen", supported
        ),
        "offset_joint_vs_raw_persistence": gain_gate(
            calibrated_tests, "mass_sfr_oxygen_offset", "persistence", supported
        ),
        "offset_joint_vs_offset_persistence": gain_gate(
            calibrated_tests, "mass_sfr_oxygen_offset", "persistence_offset", supported
        ),
        "affine_joint_vs_offset_joint": gain_gate(
            calibrated_tests, "mass_sfr_oxygen_affine", "mass_sfr_oxygen_offset", supported
        ),
        "affine_gas_vs_offset_gas": gain_gate(
            calibrated_tests, "mass_sfr_oxygen_gas_affine", "mass_sfr_oxygen_gas_offset", supported
        ),
    }
    for gate_name in ("affine_joint_vs_offset_joint", "affine_gas_vs_offset_gas"):
        model_name = "mass_sfr_oxygen" if gate_name.startswith("affine_joint") else "mass_sfr_oxygen_gas"
        slope = parameters["affine"][model_name].get("slope")
        gates[gate_name]["slope"] = slope
        gates[gate_name]["interpretation"] = (
            "scale calibration; positive slope preserves ranks" if slope is not None and slope > 0
            else "signed affine diagnostic; nonpositive slope changes or removes rank order"
        )

    rank_names = [
        "persistence", "persistence_offset", "mass_sfr_oxygen", "mass_sfr_oxygen_offset",
        "mass_sfr_oxygen_affine", "mass_sfr_oxygen_gas", "mass_sfr_oxygen_gas_offset",
        "mass_sfr_oxygen_gas_affine",
    ]
    return {
        "status": "scored" if evaluation_supported else "evaluation_support_blocked",
        "horizon_tng_departure": horizon,
        "horizon_astrid_departure": ASTRID_DEPARTURE[horizon],
        "training_counts": [case["counts"] for case in training_cases],
        "calibration_counts": [case["counts"] for case in calibration_cases],
        "evaluation_counts": [case["counts"] for case in test_cases],
        "support": {"minimum_available_per_box": MIN_AVAILABLE_PER_BOX,
                    "calibration_met": calibration_supported, "evaluation_met": evaluation_supported},
        "training_model_ranks": {name: int(models[name][3]) for name in models},
        "calibration_parameters": parameters,
        "scores": scores,
        "gates": gates,
        "rank_diagnostics": rank_diagnostics(calibrated_tests, rank_names),
        "observed_object_level_change": observed_change_summaries(calibrated_tests),
        "offset_meaning": "prediction correction from observed-minus-predicted error; not an abundance change",
    }


def file_specs(data_dir: Path, tng_manifest_path: Path, astrid_cal_manifest_path: Path,
               astrid_test_manifest_path: Path) -> list[dict[str, Any]]:
    tng_names = tuple(f"camels-tng-cv{box}-tree.hdf5" for box in TNG_TRAIN_BOXES)
    cal_names = tuple(f"camels-astrid-cv{box}-tree.hdf5" for box in ASTRID_CAL_BOXES)
    test_names = tuple(f"camels-astrid-cv{box}-tree.hdf5" for box in ASTRID_TEST_BOXES)
    hashes = {}
    hashes.update(read_manifest(tng_manifest_path, tng_names))
    hashes.update(read_manifest(astrid_cal_manifest_path, cal_names))
    hashes.update(read_manifest(astrid_test_manifest_path, test_names))
    specs = []
    for family, boxes, expected_snapshots in (
        ("IllustrisTNG", TNG_TRAIN_BOXES, 34),
        ("Astrid", ASTRID_CAL_BOXES, 91),
        ("Astrid", ASTRID_TEST_BOXES, 91),
    ):
        prefix = "camels-tng" if family == "IllustrisTNG" else "camels-astrid"
        for box in boxes:
            name = f"{prefix}-cv{box}-tree.hdf5"
            specs.append({"family": family, "cv": box, "path": data_dir / name,
                          "expected_hash": hashes[name], "expected_snapshots": expected_snapshots})
    return specs


def run(data_dir: Path = INPUT_DIR, tng_manifest_path: Path = TNG_MANIFEST,
        astrid_cal_manifest_path: Path = ASTRID_CAL_MANIFEST,
        astrid_test_manifest_path: Path = ASTRID_TEST_MANIFEST) -> dict[str, Any]:
    specs = file_specs(data_dir, tng_manifest_path, astrid_cal_manifest_path, astrid_test_manifest_path)

    # Preflight the entire input set before loading any abundance labels.
    for item in specs:
        observed = hash_file(item["path"])
        if observed != item["expected_hash"]:
            raise ValueError(f"{item['path'].name} input SHA-256 mismatch")
        item["observed_hash"] = observed
    for item in specs:
        item["schema"] = inspect_schema(item["path"], item["family"], item["expected_snapshots"])

    # All digests and all snapshot/field schemas have passed before any labels
    # are read. Only the listed model fields are loaded.
    cases_by_horizon: dict[int, dict[str, list[dict[str, Any]]]] = {
        h: {"training": [], "calibration": [], "evaluation": []} for h in TNG_DEPARTURES
    }
    schema_output = []
    for item in specs:
        arrays = load_arrays(item["path"])
        schema_output.append({"schema": item["schema"], "sha256": item["observed_hash"]})
        if item["family"] == "IllustrisTNG":
            category = "training"
        elif item["cv"] in ASTRID_CAL_BOXES:
            category = "calibration"
        else:
            category = "evaluation"
        for horizon in TNG_DEPARTURES:
            cases_by_horizon[horizon][category].append(
                prepare_case(arrays, item["family"], item["cv"], horizon)
            )
        del arrays

    reports = {}
    for horizon in TNG_DEPARTURES:
        reports[str(horizon)] = horizon_report(
            cases_by_horizon[horizon]["training"],
            cases_by_horizon[horizon]["calibration"],
            cases_by_horizon[horizon]["evaluation"],
            horizon,
        )
    return {
        "protocol": "P-0032",
        "scope": "calibration and ranking diagnostic for fixed TNG-to-Astrid forecasts",
        "training_boxes": list(TNG_TRAIN_BOXES),
        "calibration_boxes": list(ASTRID_CAL_BOXES),
        "evaluation_boxes": list(ASTRID_TEST_BOXES),
        "verified_inputs": schema_output,
        "departure_horizons": reports,
        "limitations": [
            "Calibration boxes CV6-8 were previously evaluated under P-0027; only CV9-11 are untouched here.",
            "Boxes, not descendant rows, are the independent units for transfer interpretation.",
            "Systematic prediction offsets are not physical oxygen changes; object-level changes are summarized separately.",
        ],
    }


def self_test() -> dict[str, Any]:
    # Equal-box weighting must not collapse to a row-pooled mean when box sizes differ.
    offset_cases = [
        {"y": np.array([3.0, 3.0, 3.0]), "raw": {"mass_sfr_oxygen": np.array([2.0, 2.0, 2.0])}},
        {"y": np.array([0.0]), "raw": {"mass_sfr_oxygen": np.array([1.0])}},
        {"y": np.array([0.0, 0.0]), "raw": {"mass_sfr_oxygen": np.array([0.0, 0.0])}},
    ]
    offset = fit_offset(offset_cases, "mass_sfr_oxygen")
    assert abs(offset - 0.0) < 1e-12  # box residual means are +1, -1, 0

    rank_blocked = fit_affine([
        {"y": np.array([1.0, 2.0]), "raw": {"mass_sfr_oxygen": np.array([5.0, 5.0])}},
        {"y": np.array([2.0, 3.0]), "raw": {"mass_sfr_oxygen": np.array([5.0, 5.0])}},
        {"y": np.array([3.0, 4.0]), "raw": {"mass_sfr_oxygen": np.array([5.0, 5.0])}},
    ], "mass_sfr_oxygen")
    assert rank_blocked["status"] == "blocked" and rank_blocked["rank"] == 1

    negative_slope = fit_affine([
        {"y": np.array([3.0, 1.0]), "raw": {"mass_sfr_oxygen": np.array([1.0, 2.0])}},
        {"y": np.array([1.0, -1.0]), "raw": {"mass_sfr_oxygen": np.array([2.0, 3.0])}},
        {"y": np.array([-1.0, -3.0]), "raw": {"mass_sfr_oxygen": np.array([3.0, 4.0])}},
    ], "mass_sfr_oxygen")
    assert negative_slope["status"] == "fit" and abs(negative_slope["slope"] + 2.0) < 1e-12

    # Average-rank ties give the correct tied monotonic coefficient.
    tied = spearman(np.array([1.0, 1.0, 2.0, 3.0]), np.array([5.0, 5.0, 7.0, 9.0]))
    assert tied is not None and abs(tied - 1.0) < 1e-12
    assert np.allclose(average_ranks(np.array([2.0, 1.0, 1.0, 3.0])), [3.0, 1.5, 1.5, 4.0])

    departure = np.array([8.1, 8.3, 8.7])
    persistence = departure.copy()
    observed = np.array([8.2, 8.4, 8.9])
    assert spearman(persistence - departure, observed - departure) is None
    assert spearman(np.array([1.0, 1.0, 1.0]), observed) is None

    return {"status": "synthetic_self_test_passed", "assertions": 7, "real_inputs_opened": False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only calibration and rank checks")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--tng-manifest", type=Path, default=TNG_MANIFEST)
    parser.add_argument("--astrid-calibration-manifest", type=Path, default=ASTRID_CAL_MANIFEST)
    parser.add_argument("--astrid-evaluation-manifest", type=Path, default=ASTRID_TEST_MANIFEST)
    args = parser.parse_args()
    result = self_test() if args.self_test else run(
        args.data_dir, args.tng_manifest,
        args.astrid_calibration_manifest, args.astrid_evaluation_manifest,
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
