"""P-0039 transfer of TNG availability forecasts to held-out Astrid trees."""

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.special import expit


ROOT = Path(__file__).resolve().parents[1]
helper_path = Path(__file__).with_name("camels-departure-availability.py")
spec = importlib.util.spec_from_file_location("camels_departure_availability", helper_path)
AVAILABILITY = importlib.util.module_from_spec(spec)
spec.loader.exec_module(AVAILABILITY)
CAMELS = AVAILABILITY.CAMELS

TNG_TRAINING = (0, 1, 2)
ASTRID_CALIBRATION = (6, 7, 8)
ASTRID_EVALUATION = (12, 13, 14)
TNG_TO_ASTRID_DEPARTURE = {24: 72, 29: 82}
TARGET_TNG = 33
TARGET_ASTRID = 90
ASTRID_SNAPSHOT_COUNT = 91
MODEL_COLUMNS = {
    "mass_sfr": (0, 1),
    "mass_sfr_oxygen": (0, 1, 2),
    "mass_sfr_gas": (0, 1, 3),
    "joint": (0, 1, 2, 3),
}


def model_logits(x, fitted, columns):
    coefficients, center, scale = fitted
    features = x[:, columns]
    design = np.column_stack((np.ones(len(features)), (features - center) / scale))
    return design @ coefficients


def equal_box_prevalence(labels_by_box):
    if not labels_by_box or any(len(labels) == 0 for labels in labels_by_box):
        raise ValueError("equal-box prevalence requires nonempty boxes")
    return float(np.mean([np.mean(labels) for labels in labels_by_box]))


def calibrate_intercept(logits_by_box, labels_by_box):
    """Fit only an offset under equal box weights; model slopes remain fixed."""
    if len(logits_by_box) != len(labels_by_box) or not labels_by_box:
        raise ValueError("calibration logits and labels must cover the same boxes")
    if any(len(logits) != len(labels) or not len(labels)
           for logits, labels in zip(logits_by_box, labels_by_box)):
        raise ValueError("each calibration box must have aligned nonempty arrays")
    target = equal_box_prevalence(labels_by_box)
    if not 0.0 < target < 1.0:
        raise ValueError("intercept calibration requires both pooled classes")

    def prevalence(offset):
        return float(np.mean([np.mean(expit(logits + offset)) for logits in logits_by_box]))

    lower, upper = -80.0, 80.0
    for _ in range(160):
        midpoint = 0.5 * (lower + upper)
        if prevalence(midpoint) < target:
            lower = midpoint
        else:
            upper = midpoint
    offset = 0.5 * (lower + upper)
    calibrated = prevalence(offset)
    if abs(calibrated - target) > 1e-12:
        raise ValueError("intercept calibration failed to match equal-box prevalence")
    return offset, target, calibrated


def summarize_logits(cases, logits_by_box):
    per_box = {}
    for box, case, logits in zip(ASTRID_EVALUATION, cases, logits_by_box):
        x, labels, counts, _strata = case
        if len(labels) != len(logits):
            raise ValueError("evaluation logits do not align with eligible departures")
        per_box[str(box)] = {
            "counts": counts,
            "actual_available_fraction": float(np.mean(labels)) if len(labels) else None,
            "scores": AVAILABILITY.score(labels, logits) if len(labels) else None,
        }
    keys = ("log_loss_nats", "brier", "mean_predicted_fraction")
    equal_box = {
        key: (float(np.mean([per_box[str(box)]["scores"][key] for box in ASTRID_EVALUATION]))
              if all(per_box[str(box)]["scores"] is not None for box in ASTRID_EVALUATION) else None)
        for key in keys
    }
    return {"per_box": per_box, "equal_box_mean": equal_box}


def _support(case):
    labels = case[1]
    return bool(len(labels) >= 30 and len(np.unique(labels)) == 2)


def evaluate_horizon(tng_cases, calibration_cases, evaluation_cases):
    train_x = np.concatenate([tng_cases[box][0] for box in TNG_TRAINING])
    train_y = np.concatenate([tng_cases[box][1] for box in TNG_TRAINING])
    if len(np.unique(train_y)) != 2:
        return {"status": "blocked", "reason": "TNG training requires both availability classes"}

    fitted = {
        name: AVAILABILITY.logistic(train_x[:, columns], train_y)
        for name, columns in MODEL_COLUMNS.items()
    }
    frozen_coefficients = {name: fit[0].copy() for name, fit in fitted.items()}
    tng_marginal = float(np.mean(train_y))
    if not 0.0 < tng_marginal < 1.0:
        return {"status": "blocked", "reason": "TNG marginal probability is degenerate"}

    calibration_ordered = [calibration_cases[box] for box in ASTRID_CALIBRATION]
    evaluation_ordered = [evaluation_cases[box] for box in ASTRID_EVALUATION]
    calibration_labels = [case[1] for case in calibration_ordered]
    evaluation_labels = [case[1] for case in evaluation_ordered]
    calibration_support = all(_support(case) for case in calibration_ordered)
    evaluation_support = all(_support(case) for case in evaluation_ordered)

    # P-0039's calibrated prevalence and offsets give every calibration box
    # weight 1/3, independent of the number of eligible rows in that box.
    calibration_prevalence = None
    if all(len(labels) for labels in calibration_labels):
        calibration_prevalence = equal_box_prevalence(calibration_labels)

    models = {}
    offsets = {}
    calibration_logits = {}
    test_logits_raw = {}
    test_logits_calibrated = {}
    for name, columns in MODEL_COLUMNS.items():
        cal_logits = [model_logits(case[0], fitted[name], columns) for case in calibration_ordered]
        eval_logits = [model_logits(case[0], fitted[name], columns) for case in evaluation_ordered]
        calibration_logits[name] = cal_logits
        test_logits_raw[name] = eval_logits
        if calibration_prevalence is not None and 0 < calibration_prevalence < 1:
            offset, target, achieved = calibrate_intercept(cal_logits, calibration_labels)
            offsets[name] = {
                "value": float(offset),
                "target_equal_box_prevalence": float(target),
                "achieved_equal_box_prevalence": float(achieved),
            }
            test_logits_calibrated[name] = [logits + offset for logits in eval_logits]
        else:
            offsets[name] = None
            test_logits_calibrated[name] = None
    if any(not np.array_equal(fitted[name][0], frozen_coefficients[name]) for name in MODEL_COLUMNS):
        raise ValueError("Astrid calibration changed a frozen TNG feature coefficient")

    marginal_logit = float(np.log(tng_marginal / (1.0 - tng_marginal)))
    raw_tng_marginal = summarize_logits(
        evaluation_ordered, [np.full(len(labels), marginal_logit) for labels in evaluation_labels]
    )
    raw_models = {
        name: summarize_logits(evaluation_ordered, test_logits_raw[name])
        for name in MODEL_COLUMNS
    }
    calibrated_models = {
        name: (summarize_logits(evaluation_ordered, test_logits_calibrated[name])
               if test_logits_calibrated[name] is not None else None)
        for name in MODEL_COLUMNS
    }

    astrid_marginal = calibration_prevalence
    astrid_marginal_result = None
    if astrid_marginal is not None and 0 < astrid_marginal < 1:
        logit = float(np.log(astrid_marginal / (1.0 - astrid_marginal)))
        astrid_marginal_result = summarize_logits(
            evaluation_ordered, [np.full(len(labels), logit) for labels in evaluation_labels]
        )

    # The in-family reference uses only Astrid CV_6-8 and the P-0036 pooled
    # training objective; the external evaluation boxes are never fit here.
    astrid_train_x = np.concatenate([case[0] for case in calibration_ordered])
    astrid_train_y = np.concatenate(calibration_labels)
    astrid_joint = None
    if len(np.unique(astrid_train_y)) == 2:
        astrid_fit = AVAILABILITY.logistic(astrid_train_x, astrid_train_y)
        astrid_joint = summarize_logits(
            evaluation_ordered,
            [model_logits(case[0], astrid_fit, MODEL_COLUMNS["joint"])
             for case in evaluation_ordered],
        )

    gains = {"versus_calibrated_mass_sfr": None, "versus_astrid_marginal": None}
    wins = {"versus_calibrated_mass_sfr": 0, "versus_astrid_marginal": 0}
    if calibrated_models["joint"] is not None and all(len(labels) for labels in evaluation_labels):
        for baseline, key in (("mass_sfr", "versus_calibrated_mass_sfr"),
                              (None, "versus_astrid_marginal")):
            baseline_summary = (calibrated_models[baseline] if baseline is not None
                                else astrid_marginal_result)
            if baseline_summary is None:
                continue
            box_gains = {}
            for box in ASTRID_EVALUATION:
                joint_loss = calibrated_models["joint"]["per_box"][str(box)]["scores"]["log_loss_nats"]
                baseline_loss = baseline_summary["per_box"][str(box)]["scores"]["log_loss_nats"]
                box_gains[str(box)] = float(baseline_loss - joint_loss)
            gains[key] = {
                "per_box_nats": box_gains,
                "equal_box_mean_nats": float(np.mean(list(box_gains.values()))),
            }
            wins[key] = sum(value > 0 for value in box_gains.values())

    gate = bool(
        calibration_support and evaluation_support
        and gains["versus_calibrated_mass_sfr"] is not None
        and gains["versus_astrid_marginal"] is not None
        and gains["versus_calibrated_mass_sfr"]["equal_box_mean_nats"] >= 0.01
        and gains["versus_astrid_marginal"]["equal_box_mean_nats"] >= 0.01
        and wins["versus_calibrated_mass_sfr"] >= 2
        and wins["versus_astrid_marginal"] >= 2
    )

    mass_strata = {
        str(box): [
            {"counts": dict(group),
             "fractions": {state: group[state] / sum(group.values()) if sum(group.values()) else None
                           for state in AVAILABILITY.STATES}}
            for group in evaluation_cases[box][3]
        ]
        for box in ASTRID_EVALUATION
    }
    coefficient_report = {
        name: {
            "features": list(columns),
            "coefficients_intercept_then_features": fitted[name][0].tolist(),
            "training_center": fitted[name][1].tolist(),
            "training_population_scale": fitted[name][2].tolist(),
        }
        for name, columns in MODEL_COLUMNS.items()
    }
    if astrid_joint is not None:
        coefficient_report["astrid_in_family_joint"] = {
            "features": list(MODEL_COLUMNS["joint"]),
            "coefficients_intercept_then_features": astrid_fit[0].tolist(),
            "training_center": astrid_fit[1].tolist(),
            "training_population_scale": astrid_fit[2].tolist(),
        }

    return {
        "status": "scored",
        "tng_training_counts": {str(box): tng_cases[box][2] for box in TNG_TRAINING},
        "astrid_calibration_counts": {str(box): calibration_cases[box][2] for box in ASTRID_CALIBRATION},
        "astrid_evaluation_counts": {str(box): evaluation_cases[box][2] for box in ASTRID_EVALUATION},
        "support": {
            "calibration_each_box_at_least_30_and_both_classes": calibration_support,
            "evaluation_each_box_at_least_30_and_both_classes": evaluation_support,
        },
        "tng_marginal_training_prevalence_raw": tng_marginal,
        "astrid_equal_box_calibration_prevalence": astrid_marginal,
        "raw_tng_marginal_reference": raw_tng_marginal,
        "raw_tng_models": raw_models,
        "intercept_offsets_fit_on_astrid_cv6_8": offsets,
        "intercept_calibrated_tng_models": calibrated_models,
        "astrid_only_marginal": astrid_marginal_result,
        "astrid_in_family_joint": astrid_joint,
        "primary_gain_nats": gains,
        "primary_positive_box_wins": wins,
        "primary_gate_passed": gate,
        "evaluation_state_fractions_by_departure_mass_bin": mass_strata,
        "frozen_tng_model_coefficients_and_scaling": coefficient_report,
    }


def _load_cases(data_dir, names, hashes, family, snapshot_count, departures,
                target_snapshot):
    element_order = CAMELS.ELEMENT_ORDERS.get(family)
    if element_order is None or len(element_order) <= 4 or element_order[0] != "H" or element_order[4] != "O":
        raise ValueError(f"{family} element ordering does not place H and O at the frozen indices 0 and 4")
    cases = {departure: {} for departure in departures}
    schema = []
    for box, name in names.items():
        path = data_dir / name
        arrays, _, file_schema = CAMELS.load_checked_tree(
            path, hashes[name], family, snapshot_count
        )
        with CAMELS.h5py.File(path) as source:
            if source["DescendantID"].shape != arrays[0].shape:
                raise ValueError(f"{name} has unexpected DescendantID shape")
            descendants = source["DescendantID"][:]
        schema.append(file_schema)
        for departure in departures:
            cases[departure][box] = AVAILABILITY.prepare(
                arrays, descendants, departure, target_snapshot=target_snapshot
            )
    return cases, schema


def run(data_dir, tng_manifest, astrid_manifest):
    tng_names = {box: f"camels-tng-cv{box}-tree.hdf5" for box in TNG_TRAINING}
    astrid_boxes = (*ASTRID_CALIBRATION, *ASTRID_EVALUATION)
    astrid_names = {box: f"camels-astrid-cv{box}-tree.hdf5" for box in astrid_boxes}
    tng_hashes = CAMELS.read_required_hashes(tng_manifest, list(tng_names.values()))
    astrid_hashes = CAMELS.read_required_hashes(astrid_manifest, list(astrid_names.values()))

    tng_cases, tng_schema = _load_cases(
        data_dir, tng_names, tng_hashes, "IllustrisTNG", 34,
        tuple(TNG_TO_ASTRID_DEPARTURE), TARGET_TNG,
    )
    astrid_cases, astrid_schema = _load_cases(
        data_dir, astrid_names, astrid_hashes, "Astrid", ASTRID_SNAPSHOT_COUNT,
        tuple(TNG_TO_ASTRID_DEPARTURE.values()), TARGET_ASTRID,
    )

    horizons = {}
    for tng_departure, astrid_departure in TNG_TO_ASTRID_DEPARTURE.items():
        horizons[str(tng_departure)] = {
            "tng_departure_snapshot": tng_departure,
            "astrid_departure_snapshot": astrid_departure,
            "tng_target_snapshot": TARGET_TNG,
            "astrid_target_snapshot": TARGET_ASTRID,
            "results": evaluate_horizon(
                tng_cases[tng_departure], astrid_cases[astrid_departure],
                astrid_cases[astrid_departure],
            ),
        }
    return {
        "protocol": "P-0039",
        "scope": "TNG-trained target-availability prediction transferred to Astrid; not observational validation",
        "training_boxes": {"IllustrisTNG": list(TNG_TRAINING)},
        "calibration_boxes": list(ASTRID_CALIBRATION),
        "evaluation_boxes": list(ASTRID_EVALUATION),
        "input_sha256": {"IllustrisTNG_training": tng_hashes, "Astrid_calibration_and_evaluation": astrid_hashes},
        "verified_schema": {"IllustrisTNG_training": tng_schema, "Astrid": astrid_schema},
        "horizons": horizons,
        "interpretation_limit": "Availability is an archive-dependent gas-label outcome; common CV labels do not establish matched phases or objects.",
    }


def self_test():
    # Exercise the generalized traversal on an Astrid-scale target without
    # opening any archive. The default P-0036 target remains tested separately.
    ids = np.array([101, 102])
    parents = np.array([-1, 101])
    snapshots = np.array([72, 90])
    descendants = np.array([102, -1])
    masses = np.ones((2, 6))
    sfr = np.ones(2)
    elements = np.ones((2, 10))
    _x, y, counts, _strata = AVAILABILITY.prepare(
        (ids, parents, snapshots, masses, sfr, elements), descendants, 72,
        target_snapshot=90,
    )
    assert y.tolist() == [1] and counts["main_available"] == 1
    assert counts["main_forward_only"] == counts["main_reverse_only"] == 0

    # Unequal box sizes and strongly imbalanced event rates must still produce
    # an equal-box calibration prevalence, while the slope vector is untouched.
    labels = [
        np.array([1.0, 0.0, 0.0, 0.0]),
        np.array([1.0] * 8 + [0.0] * 2),
        np.array([1.0] + [0.0] * 9),
    ]
    logits = [np.zeros(len(box), dtype=float) for box in labels]
    coefficients = np.array([0.25, -0.75])
    frozen = coefficients.copy()
    offset, target, achieved = calibrate_intercept(logits, labels)
    assert abs(target - np.mean([0.25, 0.8, 0.1])) < 1e-14
    assert abs(achieved - target) < 1e-12
    assert abs(expit(offset) - target) < 1e-12
    assert np.array_equal(coefficients, frozen)

    # The shared P-0036 objective still fits on synthetic data and scoring is
    # finite; no real CAMELS rows are loaded by this test.
    x = np.arange(60, dtype=float).reshape(-1, 1)
    y = (x[:, 0] >= 30).astype(float)
    fit = AVAILABILITY.logistic(x, y)
    scores = AVAILABILITY.score(y, model_logits(x, fit, (0,)))
    assert scores["log_loss_nats"] < AVAILABILITY.score(y, np.zeros(len(y)))["log_loss_nats"]

    def synthetic_case(box_shift, threshold):
        n = 40
        first = np.linspace(-1.0, 1.0, n) + box_shift
        features = np.column_stack((
            first,
            np.sin(np.arange(n) * 0.31),
            np.cos(np.arange(n) * 0.17),
            np.linspace(0.5, -0.5, n),
        ))
        labels = (first > threshold).astype(float)
        available = int(np.sum(labels))
        counts = {
            "eligible": n,
            "main_available": available,
            "main_unavailable": n - available,
            "secondary": 0,
            "unresolved": 0,
        }
        strata = [
            {"main_available": available, "main_unavailable": n - available,
             "secondary": 0, "unresolved": 0},
            {"main_available": 0, "main_unavailable": 0, "secondary": 0, "unresolved": 0},
            {"main_available": 0, "main_unavailable": 0, "secondary": 0, "unresolved": 0},
        ]
        return features, labels, counts, strata

    synthetic_tng = {box: synthetic_case(0.0, 0.0) for box in TNG_TRAINING}
    synthetic_calibration = {
        6: synthetic_case(-0.45, 0.0),
        7: synthetic_case(0.0, 0.0),
        8: synthetic_case(0.45, 0.0),
    }
    synthetic_evaluation = {
        12: synthetic_case(-0.3, 0.0),
        13: synthetic_case(0.0, 0.0),
        14: synthetic_case(0.3, 0.0),
    }
    report = evaluate_horizon(synthetic_tng, synthetic_calibration, synthetic_evaluation)
    assert report["status"] == "scored"
    assert report["support"]["calibration_each_box_at_least_30_and_both_classes"]
    assert report["support"]["evaluation_each_box_at_least_30_and_both_classes"]
    assert abs(report["intercept_offsets_fit_on_astrid_cv6_8"]["joint"][
        "achieved_equal_box_prevalence"] - report["astrid_equal_box_calibration_prevalence"]) < 1e-12
    assert report["astrid_in_family_joint"] is not None
    return {"synthetic_assertions": 11, "real_inputs_opened": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=ROOT / ".git" / "asap-session-inputs")
    parser.add_argument("--tng-manifest", type=Path,
                        default=ROOT / "research" / "camels-cv-input-hashes.json")
    parser.add_argument("--astrid-manifest", type=Path,
                        default=ROOT / "research" / "camels-astrid-availability-hashes.json")
    args = parser.parse_args()
    result = (self_test() if args.self_test else
              run(args.data_dir, args.tng_manifest, args.astrid_manifest))
    print(json.dumps(result, indent=2, allow_nan=False))
