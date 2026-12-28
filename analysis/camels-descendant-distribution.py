#!/usr/bin/env python3
"""Frozen P-0031 distributional forecasts on fresh TNG CV volumes.

Default mode evaluates only CV_9--11 after hash checks. ``--self-test`` uses
synthetic arrays and distribution fixtures only; it does not open real inputs.
The checked P-0026 ancestry, selection, outcome, and OLS helpers are imported
from ``camels-descendant-oxygen.py`` without modifying that shared file.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any, Callable, Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_DIR = ROOT / ".git" / "asap-session-inputs"
DEFAULT_P0026_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
DEFAULT_TEST_MANIFEST = ROOT / "research" / "camels-tng-distribution-hashes.json"
TRAIN_BOXES = (0, 1, 2)
CALIBRATION_BOXES = (3, 4, 5)
TEST_BOXES = (9, 10, 11)
PREDICTORS = ("joint_ols", "training_median", "persistence")
CENTRAL_INTERVALS = (0.50, 0.80, 0.90)
MIN_TEST_CASES_PER_BOX = 30
MIN_CRPS_GAIN_DEX = 0.005
MIN_BOX_WINS = 2


def load_p0026_helpers():
    helper_path = Path(__file__).with_name("camels-descendant-oxygen.py")
    spec = importlib.util.spec_from_file_location("asap_camels_p0026_distribution", helper_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load checked P-0026 helpers from {helper_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


CAMELS = load_p0026_helpers()


class CalibrationError(RuntimeError):
    """Raised when the frozen equal-box residual distribution is unsupported."""


def read_required_hashes(manifest_path: Path, boxes: Iterable[int]) -> dict[int, str]:
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ValueError(f"cannot read CAMELS input hash manifest: {manifest_path}") from error
    required = {box: f"camels-tng-cv{box}-tree.hdf5" for box in boxes}
    missing = [name for name in required.values() if name not in manifest]
    if missing:
        raise ValueError(f"hash manifest is missing required CAMELS inputs: {missing}")
    return {box: manifest[name] for box, name in required.items()}


def predict_joint(x: np.ndarray, fitted: tuple[np.ndarray, np.ndarray, np.ndarray, int]) -> np.ndarray:
    coefficient, center, scale, _rank = fitted
    columns = CAMELS.MODELS["mass_sfr_oxygen"]
    features = x[:, columns]
    effective_scale = np.where(scale > 0.0, scale, 1.0)
    design = np.column_stack((np.ones(len(features)), (features - center) / effective_scale))
    return design @ coefficient


def locations(
    x: np.ndarray,
    fitted: tuple[np.ndarray, np.ndarray, np.ndarray, int],
    training_median: float,
) -> dict[str, np.ndarray]:
    return {
        "joint_ols": predict_joint(x, fitted),
        "training_median": np.full(len(x), training_median, dtype=float),
        "persistence": np.asarray(x[:, 2], dtype=float),
    }


def weighted_residual_distribution(
    calibration_cases: dict[int, tuple[np.ndarray, np.ndarray, dict[str, Any]]],
    location_function: Callable[[np.ndarray], np.ndarray],
) -> tuple[np.ndarray, np.ndarray, dict[int, int]]:
    if tuple(sorted(calibration_cases)) != CALIBRATION_BOXES:
        raise CalibrationError("calibration cases must be exactly CV_3, CV_4, and CV_5")
    residual_parts: list[np.ndarray] = []
    weight_parts: list[np.ndarray] = []
    box_counts: dict[int, int] = {}
    for box in CALIBRATION_BOXES:
        x, y, _counts = calibration_cases[box]
        if len(y) == 0:
            raise CalibrationError(f"CV_{box} has no available calibration target")
        prediction = location_function(x)
        if prediction.shape != y.shape or not np.all(np.isfinite(prediction)):
            raise CalibrationError(f"invalid calibration predictions in CV_{box}")
        residual = np.asarray(y - prediction, dtype=float)
        residual_parts.append(residual)
        weight_parts.append(np.full(len(residual), 1.0 / (len(CALIBRATION_BOXES) * len(residual))))
        box_counts[box] = int(len(residual))
    residuals = np.concatenate(residual_parts)
    weights = np.concatenate(weight_parts)
    if not np.all(np.isfinite(residuals)) or not np.all(weights > 0.0):
        raise CalibrationError("nonfinite residual or nonpositive empirical weight")
    # Normalize only for floating-point roundoff; each box still totals 1/3.
    weights /= np.sum(weights)
    return residuals, weights, box_counts


def weighted_left_inverse_quantile(values: np.ndarray, weights: np.ndarray, probability: float) -> float:
    """Return inf{x : weighted empirical CDF(x) >= probability}."""
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if values.ndim != 1 or weights.shape != values.shape or values.size == 0:
        raise ValueError("quantile values and weights must be nonempty matching vectors")
    if not np.isfinite(probability) or probability < 0.0 or probability > 1.0:
        raise ValueError("quantile probability must lie in [0, 1]")
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(weights)) or np.any(weights <= 0.0):
        raise ValueError("quantile inputs must be finite with positive weights")
    normalized = weights / np.sum(weights)
    order = np.argsort(values, kind="mergesort")
    sorted_values = values[order]
    cumulative = np.cumsum(normalized[order])
    cumulative[-1] = 1.0
    index = min(int(np.searchsorted(cumulative, probability, side="left")), len(sorted_values) - 1)
    return float(sorted_values[index])


def central_interval(location: float, residuals: np.ndarray, weights: np.ndarray, level: float) -> tuple[float, float]:
    if not np.isfinite(level) or not 0.0 < level < 1.0:
        raise ValueError("central interval level must lie strictly between zero and one")
    tail = (1.0 - level) / 2.0
    return (
        float(location + weighted_left_inverse_quantile(residuals, weights, tail)),
        float(location + weighted_left_inverse_quantile(residuals, weights, 1.0 - tail)),
    )


def weighted_pairwise_half_spread(values: np.ndarray, weights: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if values.ndim != 1 or weights.shape != values.shape or values.size == 0:
        raise ValueError("spread values and weights must be nonempty matching vectors")
    normalized = weights / np.sum(weights)
    pairwise = np.abs(values[:, None] - values[None, :])
    return float(0.5 * np.sum(pairwise * normalized[:, None] * normalized[None, :]))


def empirical_crps(
    location: float,
    observed: float,
    residuals: np.ndarray,
    weights: np.ndarray,
    pairwise_half_spread: float | None = None,
) -> float:
    residuals = np.asarray(residuals, dtype=float)
    weights = np.asarray(weights, dtype=float)
    normalized = weights / np.sum(weights)
    first_term = float(np.dot(normalized, np.abs(location + residuals - observed)))
    spread = (
        weighted_pairwise_half_spread(residuals, normalized)
        if pairwise_half_spread is None
        else float(pairwise_half_spread)
    )
    return first_term - spread


def interval_report(
    prediction: np.ndarray,
    actual: np.ndarray,
    residuals: np.ndarray,
    weights: np.ndarray,
) -> dict[str, dict[str, float | None]]:
    if len(actual) == 0:
        return {f"{level:.2f}": {"coverage": None, "mean_width_dex": None} for level in CENTRAL_INTERVALS}
    by_level: dict[str, dict[str, float | None]] = {}
    for level in CENTRAL_INTERVALS:
        lower_shift, upper_shift = central_interval(0, residuals, weights, level)
        lower = prediction + lower_shift
        upper = prediction + upper_shift
        covered = (actual >= lower) & (actual <= upper)
        by_level[f"{level:.2f}"] = {
            "coverage": float(np.mean(covered)),
            "mean_width_dex": float(np.mean(upper - lower)),
        }
    return by_level


def equal_box_mean(box_values: list[float | None]) -> float | None:
    if not box_values or any(value is None for value in box_values):
        return None
    return float(np.mean(np.asarray(box_values, dtype=float)))


def blocked_report(reason: str, cases: dict[int, tuple[np.ndarray, np.ndarray, dict[str, Any]]]) -> dict[str, Any]:
    return {
        "status": "blocked",
        "reason": reason,
        "training_counts": {str(box): cases[box][2] for box in TRAIN_BOXES},
        "calibration_counts": {str(box): cases[box][2] for box in CALIBRATION_BOXES},
        "test_counts": {str(box): cases[box][2] for box in TEST_BOXES},
    }


def evaluate_horizon(cases: dict[int, tuple[np.ndarray, np.ndarray, dict[str, Any]]], departure: int) -> dict[str, Any]:
    train_x = np.concatenate([cases[box][0] for box in TRAIN_BOXES], axis=0)
    train_y = np.concatenate([cases[box][1] for box in TRAIN_BOXES], axis=0)
    if len(train_y) == 0:
        return blocked_report("No eligible training targets", cases)
    try:
        fitted = CAMELS.fit_predictor(train_x, train_y, CAMELS.MODELS["mass_sfr_oxygen"])
    except CAMELS.RankError as error:
        report = blocked_report("Rank-deficient frozen joint OLS design", cases)
        report.update({"rank": error.rank, "design_columns": error.columns})
        return report

    training_median = float(np.median(train_y))
    calibration_cases = {box: cases[box] for box in CALIBRATION_BOXES}
    distributions: dict[str, tuple[np.ndarray, np.ndarray, float, dict[int, int]]] = {}
    try:
        for predictor in PREDICTORS:
            residuals, weights, box_counts = weighted_residual_distribution(
                calibration_cases,
                lambda x, name=predictor: locations(x, fitted, training_median)[name],
            )
            spread = weighted_pairwise_half_spread(residuals, weights)
            distributions[predictor] = (residuals, weights, spread, box_counts)
    except CalibrationError as error:
        report = blocked_report(str(error), cases)
        report["training_rank"] = fitted[3]
        return report

    boxes: list[dict[str, Any]] = []
    for box in TEST_BOXES:
        x, y, counts = cases[box]
        predicted_locations = locations(x, fitted, training_median)
        box_point = {
            name: CAMELS.metrics(predicted_locations[name], y)
            for name in PREDICTORS
        }
        crps_by_predictor: dict[str, float | None] = {}
        intervals_by_predictor: dict[str, dict[str, dict[str, float | None]]] = {}
        if len(y):
            for name in PREDICTORS:
                residuals, weights, spread, _ = distributions[name]
                crps_values = [
                    empirical_crps(float(location), float(actual), residuals, weights, spread)
                    for location, actual in zip(predicted_locations[name], y)
                ]
                crps_by_predictor[name] = float(np.mean(crps_values))
                intervals_by_predictor[name] = interval_report(
                    predicted_locations[name], y, residuals, weights
                )
        else:
            for name in PREDICTORS:
                crps_by_predictor[name] = None
                intervals_by_predictor[name] = interval_report(
                    predicted_locations[name], y, distributions[name][0], distributions[name][1]
                )
        boxes.append({
            "cv": box,
            "counts_and_availability": counts,
            "point_metrics_dex": box_point,
            "mean_crps_dex": crps_by_predictor,
            "intervals": intervals_by_predictor,
            "crps_gain_vs_training_median_dex": (
                None if crps_by_predictor["training_median"] is None or crps_by_predictor["joint_ols"] is None
                else float(crps_by_predictor["training_median"] - crps_by_predictor["joint_ols"])
            ),
            "crps_gain_vs_persistence_dex": (
                None if crps_by_predictor["persistence"] is None or crps_by_predictor["joint_ols"] is None
                else float(crps_by_predictor["persistence"] - crps_by_predictor["joint_ols"])
            ),
        })

    support_met = all(cases[box][2].get("scored", len(cases[box][1])) >= MIN_TEST_CASES_PER_BOX for box in TEST_BOXES)
    mean_crps = {
        predictor: equal_box_mean([box["mean_crps_dex"][predictor] for box in boxes])
        for predictor in PREDICTORS
    }
    gain_vs_median = (
        None if mean_crps["training_median"] is None or mean_crps["joint_ols"] is None
        else float(mean_crps["training_median"] - mean_crps["joint_ols"])
    )
    gain_vs_persistence = (
        None if mean_crps["persistence"] is None or mean_crps["joint_ols"] is None
        else float(mean_crps["persistence"] - mean_crps["joint_ols"])
    )
    wins_vs_median = int(sum(
        box["mean_crps_dex"]["joint_ols"] is not None
        and box["mean_crps_dex"]["training_median"] is not None
        and box["mean_crps_dex"]["joint_ols"] < box["mean_crps_dex"]["training_median"]
        for box in boxes
    ))
    wins_vs_persistence = int(sum(
        box["mean_crps_dex"]["joint_ols"] is not None
        and box["mean_crps_dex"]["persistence"] is not None
        and box["mean_crps_dex"]["joint_ols"] < box["mean_crps_dex"]["persistence"]
        for box in boxes
    ))
    gate_met = bool(
        support_met
        and gain_vs_median is not None and gain_vs_median >= MIN_CRPS_GAIN_DEX
        and gain_vs_persistence is not None and gain_vs_persistence >= MIN_CRPS_GAIN_DEX
        and wins_vs_median >= MIN_BOX_WINS and wins_vs_persistence >= MIN_BOX_WINS
    )
    return {
        "status": "scored" if support_met else "support_gate_failed",
        "departure_snapshot": departure,
        "training_box_ids": list(TRAIN_BOXES),
        "calibration_box_ids": list(CALIBRATION_BOXES),
        "test_box_ids": list(TEST_BOXES),
        "training_counts": {str(box): cases[box][2] for box in TRAIN_BOXES},
        "calibration_counts": {str(box): cases[box][2] for box in CALIBRATION_BOXES},
        "calibration_cases_by_predictor_and_box": {
            predictor: {str(box): count for box, count in distributions[predictor][3].items()}
            for predictor in PREDICTORS
        },
        "training_joint_ols_rank": int(fitted[3]),
        "training_median_dex": training_median,
        "heldout_boxes": boxes,
        "equal_box_mean_crps_dex": mean_crps,
        "joint_crps_gain_vs_training_median_dex": gain_vs_median,
        "joint_crps_gain_vs_persistence_dex": gain_vs_persistence,
        "joint_box_wins_vs_training_median": wins_vs_median,
        "joint_box_wins_vs_persistence": wins_vs_persistence,
        "support_met": support_met,
        "gate_met": gate_met,
        "gate_definition": {
            "minimum_scored_cases_each_test_box": MIN_TEST_CASES_PER_BOX,
            "minimum_equal_box_CRPS_gain_vs_each_baseline_dex": MIN_CRPS_GAIN_DEX,
            "minimum_test_box_wins_vs_each_baseline": MIN_BOX_WINS,
        },
    }


def run(data_dir: Path, p0026_manifest_path: Path, test_manifest_path: Path) -> dict[str, Any]:
    training_hashes = read_required_hashes(p0026_manifest_path, (*TRAIN_BOXES, *CALIBRATION_BOXES))
    test_hashes = read_required_hashes(test_manifest_path, TEST_BOXES)
    expected_hashes = {**training_hashes, **test_hashes}
    cases = {departure: {} for departure in CAMELS.DEPARTURES}
    verified_schema: list[dict[str, Any]] = []
    for box in (*TRAIN_BOXES, *CALIBRATION_BOXES, *TEST_BOXES):
        name = f"camels-tng-cv{box}-tree.hdf5"
        arrays, digest, schema = CAMELS.load_checked_tree(
            data_dir / name,
            expected_hashes[box],
            "IllustrisTNG",
            snapshot_count=34,
        )
        verified_schema.append({**schema, "sha256": digest, "cv": box})
        for departure in CAMELS.DEPARTURES:
            cases[departure][box] = CAMELS.prepare_horizon(arrays, departure)

    return {
        "protocol": "P-0031",
        "scope": "distributional descendant O/H forecasts within the IllustrisTNG CAMELS CV family; conditional on available target labels",
        "target_snapshot": CAMELS.TARGET,
        "split": {
            "training": list(TRAIN_BOXES),
            "calibration": list(CALIBRATION_BOXES),
            "final_test": list(TEST_BOXES),
            "CV_6_8_used": False,
        },
        "input_sha256": {str(box): expected_hashes[box] for box in sorted(expected_hashes)},
        "verified_schema": verified_schema,
        "horizons": {
            str(departure): evaluate_horizon(cases[departure], departure)
            for departure in CAMELS.DEPARTURES
        },
        "methods": {
            "predictors": {
                "joint_ols": "P-0026 mass/SFR/departure-OH OLS fit on CV_0-2 only",
                "training_median": "constant median of CV_0-2 target O/H",
                "persistence": "departure O/H feature",
            },
            "calibration": "per horizon and predictor; residual=observed-predicted on CV_3-5; each box total weight 1/3 and each available case within box equal weight",
            "interval_quantiles": "left-inverse weighted empirical CDF; coverage includes both exact endpoints",
            "crps": "weighted empirical E|X-y| - E|X-X'|/2 for independent forecast draws",
            "aggregation": "score cases within each test box, then weight CV_9, CV_10, and CV_11 equally",
            "uncertainty": "no row-IID significance or confidence interval",
        },
        "interpretation_limits": [
            "The test concerns only observable descendant labels under the P-0026 target availability rule.",
            "CV_9-11 are fresh initial-condition volumes in the same IllustrisTNG model family; independent phases are not independent model physics.",
            "The SFR-weighted gas O/H is a simulation diagnostic, not an observational line-abundance measurement.",
            "Subhalos within a box are dependent; report box-level values and equal-box aggregates.",
        ],
    }


def synthetic_cases(seed: int = 31031) -> dict[int, tuple[np.ndarray, np.ndarray, dict[str, Any]]]:
    rng = np.random.default_rng(seed)
    result: dict[int, tuple[np.ndarray, np.ndarray, dict[str, Any]]] = {}
    all_boxes = (*TRAIN_BOXES, *CALIBRATION_BOXES, *TEST_BOXES)
    for box_index, box in enumerate(all_boxes):
        x = rng.normal(size=(48, 4))
        noise = rng.normal(scale=0.04, size=len(x))
        y = 8.6 + 0.15 * x[:, 0] - 0.08 * x[:, 1] + 0.35 * x[:, 2] + noise
        counts = {
            "target_rows": 48,
            "eligible_departures": 48,
            "unavailable_target": 0,
            "scored": 48,
            "target_availability_fraction": 1.0,
        }
        result[box] = (x, y, counts)
    return result


def self_test() -> dict[str, Any]:
    values = np.array([0.0, 1.0, 2.0, 4.0])
    weights = np.array([0.1, 0.2, 0.3, 0.4])
    assert weighted_left_inverse_quantile(values, weights, 0.30) == 1.0
    assert weighted_left_inverse_quantile(values, weights, 0.31) == 2.0
    assert weighted_left_inverse_quantile(values, weights, 1.0) == 4.0

    lower, upper = central_interval(0.0, values, weights, 0.50)
    assert lower == weighted_left_inverse_quantile(values, weights, 0.25)
    assert upper == weighted_left_inverse_quantile(values, weights, 0.75)
    endpoint_report = interval_report(
        np.array([0.0, 0.0]),
        np.array([lower, upper]),
        values,
        weights,
    )
    assert endpoint_report["0.50"]["coverage"] == 1.0

    residuals = np.array([-2.0, 0.0, 1.0])
    residual_weights = np.array([0.2, 0.5, 0.3])
    location, observed = 0.7, 1.2
    crps = empirical_crps(location, observed, residuals, residual_weights)
    brute_first = sum(
        weight * abs(location + residual - observed)
        for residual, weight in zip(residuals, residual_weights)
    )
    brute_second = 0.5 * sum(
        weight_i * weight_j * abs(residual_i - residual_j)
        for residual_i, weight_i in zip(residuals, residual_weights)
        for residual_j, weight_j in zip(residuals, residual_weights)
    )
    assert abs(crps - (brute_first - brute_second)) < 1e-12
    assert abs(empirical_crps(location + 7.5, observed + 7.5, residuals, residual_weights) - crps) < 1e-12

    calibration_cases = {
        3: (np.zeros((2, 4)), np.array([0.0, 1.0]), {}),
        4: (np.zeros((1, 4)), np.array([2.0]), {}),
        5: (np.zeros((3, 4)), np.array([3.0, 4.0, 5.0]), {}),
    }
    residual_distribution, equal_box_weights, box_counts = weighted_residual_distribution(
        calibration_cases, lambda x: np.zeros(len(x))
    )
    assert box_counts == {3: 2, 4: 1, 5: 3}
    assert abs(float(np.sum(equal_box_weights)) - 1.0) < 1e-12
    for box, count in box_counts.items():
        start = sum(box_counts[prior] for prior in CALIBRATION_BOXES if prior < box)
        assert abs(float(np.sum(equal_box_weights[start:start + count])) - 1.0 / 3.0) < 1e-12

    cases = synthetic_cases()
    report = evaluate_horizon(cases, departure=24)
    assert report["status"] == "scored"
    assert [box["cv"] for box in report["heldout_boxes"]] == list(TEST_BOXES)
    assert all(box["counts_and_availability"]["scored"] == 48 for box in report["heldout_boxes"])
    assert set(report["heldout_boxes"][0]["intervals"]) == set(PREDICTORS)
    assert report["training_box_ids"] == list(TRAIN_BOXES)
    assert report["calibration_box_ids"] == list(CALIBRATION_BOXES)

    ids = np.arange(1000, 1034, dtype=np.int64)
    progenitors = np.full(34, -1, dtype=np.int64)
    progenitors[1:] = ids[:-1]
    snapshots = np.arange(34, dtype=np.int16)
    masses = np.ones((34, 6), dtype=float)
    sfr = np.ones(34, dtype=float)
    elements = np.ones((34, 10), dtype=float)
    elements[:, 0] = 0.75
    elements[:, 4] = 0.012
    prepared = CAMELS.prepare_horizon((ids, progenitors, snapshots, masses, sfr, elements), 24)
    assert prepared[2]["scored"] == 1 and prepared[2]["eligible_departures"] == 1
    assert prepared[0].shape == (1, 4)

    return {
        "self_test": "passed",
        "synthetic_assertions": 17,
        "real_inputs_opened": False,
        "scope": "weighted left-inverse quantiles, inclusive endpoints, equal-box calibration weights, CRPS formula/translation/brute force, predictor split, and reused P-0026 synthetic ancestry helper",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only distribution checks")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--p0026-manifest", type=Path, default=DEFAULT_P0026_MANIFEST)
    parser.add_argument("--test-manifest", type=Path, default=DEFAULT_TEST_MANIFEST)
    args = parser.parse_args()
    if args.self_test:
        output = self_test()
    else:
        output = run(args.data_dir, args.p0026_manifest, args.test_manifest)
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
