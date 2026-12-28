#!/usr/bin/env python3
"""P-0091 measurement-noise sensitivity for the P-0085 midpoint O/H update.

This explicitly reuses the already-scored P-0085 cohort. The score path is a
retrospective sensitivity analysis, not an independent replication. Synthetic
checks never open archive outcomes or generate archive-derived noise draws.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
P0085_RESULT = ROOT / "results" / "camels-midpoint-worldline-update.json"
NOISE_GRID_DEX = (0.00, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07,
                  0.08, 0.09, 0.10, 0.15, 0.20, 0.30)
SEEDS = (91032, 91033)
NOISE_DRAWS = 32
MIN_GAIN_NATS = 0.01
MIN_WINS = 2
SIGMA_ZERO_TOLERANCE = 1e-10
ROLE_STREAM_CODE = {"calibration": 1, "evaluation": 2}

# P-0085 aggregate and the source chain used for feature construction, OLS,
# conditional calibration and lineage. Pin source bytes so imported behavior
# cannot drift silently. The archive input SHA pins are checked against the
# native metadata embedded in the prior result before loading any arrays.
SOURCE_PINS = {
    "analysis/camels-midpoint-worldline-update.py":
        "c9b115631d17367319e3e7aedd46eaf9a6ca3ff19fc6a2110a855e7580c61388",
    "analysis/camels-depletion-relaxation.py":
        "91273d059b12aa18879bf9053e8a0956cd42a1a837e98418fa3d27d062e76575",
    "analysis/camels-two-part-oxygen.py":
        "fcb751935e887182603e6ff9f987e2d10519bad0ea4bbaf85c389e470438355d",
    "analysis/camels-astrid-availability.py":
        "5bfd0586d0d3caabd4c01fb130e33435451e8c899727e2d6cd573156d3742df2",
    "analysis/camels-descendant-oxygen.py":
        "f2b3a606303c9cc67af0543f45f7fb1e171ce6a01bb1be9b1886957e096b5bc0",
    "analysis/camels-descendant-distribution.py":
        "60e68d66fca30530f7bdde281be4c8f3551cbed9498a371bcdfafab2642911d3",
}
P0085_RESULT_SHA256 = "2b6d8e600c2301a895872b9969ceb774061c7f175cbc1f1afe09ec1fb41c5e7e"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_source_pins() -> dict[str, str]:
    found = {}
    for relative, expected in SOURCE_PINS.items():
        path = ROOT / relative
        actual = sha256_file(path)
        if actual != expected:
            raise ValueError(f"P-0085 helper dependency pin mismatch: {relative}")
        found[relative] = actual
    return found


def load_neighbor(module_name: str, file_name: str):
    source = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


VERIFIED_SOURCE_PINS = verify_source_pins()
P0085 = load_neighbor("asap_p0091_p0085_helpers", "camels-midpoint-worldline-update.py")
P0058 = P0085.P0058
P0043 = P0085.P0043
TNG_TRAIN_BOXES = P0085.TNG_TRAIN_BOXES
ASTRID_CAL_BOXES = P0085.ASTRID_CAL_BOXES
ASTRID_EVAL_BOXES = P0085.ASTRID_EVAL_BOXES
ARM_CANDIDATE = "midpoint_oxygen_only"
ARM_DIRECT = "direct_early_to_final"


def check_reference_output(path: Path = P0085_RESULT) -> dict[str, Any]:
    digest = sha256_file(path)
    if digest != P0085_RESULT_SHA256:
        raise ValueError("P-0085 saved result hash differs from frozen P-0091 reference")
    result = json.loads(Path(path).read_text(encoding="utf-8"))
    if result.get("protocol") != "P-0085" or result.get("status") != "scored":
        raise ValueError("P-0085 saved result is missing or not a completed prior score")
    if tuple(result.get("training_boxes", ())) != TNG_TRAIN_BOXES:
        raise ValueError("P-0085 reference training boxes changed")
    if tuple(result.get("calibration_boxes", ())) != ASTRID_CAL_BOXES:
        raise ValueError("P-0085 reference calibration boxes changed")
    if tuple(result.get("evaluation_boxes", ())) != ASTRID_EVAL_BOXES:
        raise ValueError("P-0085 reference evaluation boxes changed")
    return result


def load_p0085_cohort(data_dir: Path, reference: dict[str, Any]) -> dict[str, list[dict[str, Any]]]:
    """Use P-0085's pinned paths and loader, after matching its saved hashes."""
    specs = P0085.input_specs(
        data_dir,
        P0085.TNG_MANIFEST,
        P0085.ASTRID_CAL_MANIFEST,
        P0085.ASTRID_EVAL_MANIFEST,
    )
    checked = P0085.preflight_inputs(specs)
    ref_by_name = {
        row["file"]: row["sha256"] for row in reference.get("pinned_inputs_metadata", [])
    }
    current_by_name = {item["name"]: item["sha256"] for item in checked}
    if not ref_by_name or current_by_name != ref_by_name:
        raise ValueError("P-0085 input hashes no longer match the pinned prior result")
    grouped = {"training": [], "calibration": [], "evaluation": []}
    for item in checked:
        grouped[item["role"]].append(P0085.load_archive(item))
    for items in grouped.values():
        items.sort(key=lambda item: int(item["box"]))
    return grouped


def standard_draw_bank(item: dict[str, Any], seed: int) -> np.ndarray:
    role = str(item["role"])
    if role not in ROLE_STREAM_CODE:
        raise ValueError(f"noise draws are only defined for calibration/evaluation, got {role}")
    n = len(item["y_middle"])
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([
        int(seed), ROLE_STREAM_CODE[role], int(item["box"]),
    ])))
    return rng.standard_normal((NOISE_DRAWS, n))


def noisy_midpoint_item(item: dict[str, Any], standard_draw: np.ndarray, sigma_dex: float) -> dict[str, Any]:
    if not np.isfinite(sigma_dex) or sigma_dex < 0.0:
        raise ValueError("midpoint measurement sigma must be finite and nonnegative")
    if standard_draw.shape != np.asarray(item["y_middle"]).shape:
        raise ValueError("one standard-normal midpoint perturbation is required per common lineage")
    result = dict(item)
    if sigma_dex == 0.0:
        # Preserve the exact prior values for the strict zero-noise reference.
        result["y_middle"] = np.asarray(item["y_middle"], dtype=float)
    else:
        result["y_middle"] = np.asarray(item["y_middle"], dtype=float) + sigma_dex * standard_draw
    return result


def calibrate_noisy_candidate(
    calibration_items: list[dict[str, Any]],
    draws_by_box: dict[int, np.ndarray],
    fits: dict[str, Any],
    common_tdep: dict[str, float],
    calendar: dict[str, float],
    sigma_dex: float,
) -> tuple[float, float]:
    residuals_by_box = []
    for item in calibration_items:
        draw_bank = draws_by_box[int(item["box"])]
        draw_residuals = []
        actual = np.asarray(item["y_final"], dtype=float)
        for draw in draw_bank:
            noisy_item = noisy_midpoint_item(item, draw, sigma_dex)
            location = P0085.predictor_locations(noisy_item, fits, common_tdep, calendar)[ARM_CANDIDATE]
            draw_residuals.append(actual - location)
        residuals_by_box.append(np.concatenate(draw_residuals))
    if len(residuals_by_box) != len(ASTRID_CAL_BOXES):
        raise ValueError("noisy calibration requires exactly the frozen three Astrid calibration boxes")
    return P0043.fit_t_model(residuals_by_box)


def mean_metrics(rows: list[dict[str, float]]) -> dict[str, float]:
    if not rows:
        raise ValueError("cannot average an empty score list")
    return {
        key: float(np.mean([row[key] for row in rows]))
        for key in (
            "conditional_density_loss_nats_per_available_label", "mae_dex", "coverage_80", "width_80_dex"
        )
    }


def score_candidate_at_sigma(
    evaluation_items: list[dict[str, Any]],
    draws_by_box: dict[int, np.ndarray],
    fits: dict[str, Any],
    common_tdep: dict[str, float],
    calendar: dict[str, float],
    candidate_calibration: tuple[float, float],
    direct_calibration: tuple[float, float],
    sigma_dex: float,
) -> tuple[list[dict[str, Any]], list[dict[str, float]]]:
    per_box = []
    for item in evaluation_items:
        draw_scores = []
        for draw in draws_by_box[int(item["box"])]:
            noisy_item = noisy_midpoint_item(item, draw, sigma_dex)
            locations = P0085.predictor_locations(noisy_item, fits, common_tdep, calendar)
            actual = np.asarray(item["y_final"], dtype=float)
            draw_scores.append(P0058.conditional_metrics(
                actual, locations[ARM_CANDIDATE], candidate_calibration
            ))
        candidate_scores = mean_metrics(draw_scores)
        clean_locations = P0085.predictor_locations(item, fits, common_tdep, calendar)
        direct_scores = P0058.conditional_metrics(
            np.asarray(item["y_final"], dtype=float), clean_locations[ARM_DIRECT], direct_calibration
        )
        gain = float(
            direct_scores["conditional_density_loss_nats_per_available_label"]
            - candidate_scores["conditional_density_loss_nats_per_available_label"]
        )
        per_box.append({
            "cv": int(item["box"]),
            "lineages_in_denominator": int(len(item["y_final"])),
            "noise_draws_per_lineage": NOISE_DRAWS,
            "candidate_scores_mean_over_noise_draws": candidate_scores,
            "direct_early_baseline_scores": direct_scores,
            "candidate_gain_vs_direct_nats_per_available_label": gain,
            "candidate_wins_vs_direct": bool(gain > 0.0),
        })
    gains = [float(row["candidate_gain_vs_direct_nats_per_available_label"]) for row in per_box]
    mean_gain = float(np.mean(gains))
    wins = int(sum(value > 0.0 for value in gains))
    summary = {
        "sigma_midpoint_oxygen_dex": float(sigma_dex),
        "equal_box_gain_vs_direct_nats_per_available_label": mean_gain,
        "per_box_gain_vs_direct_nats_per_available_label": gains,
        "per_box_signs": ["positive" if v > 0 else "negative" if v < 0 else "tie" for v in gains],
        "wins": wins,
        "gate_threshold_nats_per_available_label": MIN_GAIN_NATS,
        "minimum_winning_boxes": MIN_WINS,
        "gate_passed": bool(mean_gain >= MIN_GAIN_NATS and wins >= MIN_WINS),
        "per_box_metrics": per_box,
    }
    return per_box, summary


def prefix_tolerance(levels: list[dict[str, Any]]) -> float | None:
    tolerance = None
    still_passing_prefix = True
    for level in levels:
        if still_passing_prefix and level["gate_passed"]:
            tolerance = float(level["sigma_midpoint_oxygen_dex"])
        else:
            still_passing_prefix = False
    return tolerance


def cached_metric(reference: dict[str, Any], arm: str, metric: str, cv: int | None = None) -> float:
    result = reference.get("result", reference)
    if cv is None:
        return float(result["equal_box_mean_metrics"][metric][arm])
    row = next(item for item in result["evaluation_per_box"] if int(item["cv"]) == int(cv))
    return float(row["scores"][arm][metric])


def assert_sigma_zero_matches_p0085(
    reference: dict[str, Any],
    candidate_per_box: list[dict[str, Any]],
    candidate_calibration: tuple[float, float],
    direct_calibration: tuple[float, float],
    tolerance: float = SIGMA_ZERO_TOLERANCE,
) -> dict[str, Any]:
    reference_result = reference.get("result", reference)
    metrics = (
        "conditional_density_loss_nats_per_available_label", "coverage_80", "mae_dex", "width_80_dex"
    )
    max_diffs = {arm: {metric: 0.0 for metric in metrics} for arm in (ARM_CANDIDATE, ARM_DIRECT)}
    for arm in (ARM_CANDIDATE, ARM_DIRECT):
        for metric in metrics:
            box_values = []
            for record in candidate_per_box:
                cv = int(record["cv"])
                predicted = (
                    record["candidate_scores_mean_over_noise_draws"][metric]
                    if arm == ARM_CANDIDATE else record["direct_early_baseline_scores"][metric]
                )
                expected = cached_metric(reference, arm, metric, cv)
                max_diffs[arm][metric] = max(max_diffs[arm][metric], abs(float(predicted) - expected))
                box_values.append(float(predicted))
            equal_box = float(np.mean(box_values))
            expected_mean = cached_metric(reference_result, arm, metric)
            max_diffs[arm][metric] = max(max_diffs[arm][metric], abs(equal_box - expected_mean))
    passed = all(value <= tolerance for arm_values in max_diffs.values() for value in arm_values.values())
    saved_calibrations = reference_result["calibration_equal_box_student_t5"]
    max_calibration_diffs = {}
    for arm, observed in ((ARM_CANDIDATE, candidate_calibration), (ARM_DIRECT, direct_calibration)):
        expected = saved_calibrations[arm]
        max_calibration_diffs[arm] = {
            "location_offset_dex": abs(float(observed[0]) - float(expected["location_offset_dex"])),
            "scale_dex": abs(float(observed[1]) - float(expected["scale_dex"])),
        }
    passed = passed and all(
        value <= tolerance for arm_values in max_calibration_diffs.values() for value in arm_values.values()
    )
    if not passed:
        raise ValueError("sigma-zero losses/intervals failed strict P-0085 reproduction")
    return {
        "passed": True,
        "tolerance": float(tolerance),
        "max_abs_metric_difference": max_diffs,
        "max_abs_calibration_difference": max_calibration_diffs,
    }


def evaluate_seed(
    training_items: list[dict[str, Any]],
    calibration_items: list[dict[str, Any]],
    evaluation_items: list[dict[str, Any]],
    seed: int,
    p0085_reference: dict[str, Any] | None = None,
) -> dict[str, Any]:
    fits, common_tdep = P0085.fit_tng_endpoints(training_items)
    calendar = P0085.elapsed_calendar()
    clean_calibrations = P0085.fit_residual_calibrations(
        calibration_items, fits, common_tdep, calendar
    )
    cal_draws = {int(item["box"]): standard_draw_bank(item, seed) for item in calibration_items}
    eval_draws = {int(item["box"]): standard_draw_bank(item, seed) for item in evaluation_items}
    levels = []
    sigma_zero_checks = None
    for sigma_dex in NOISE_GRID_DEX:
        candidate_calibration = calibrate_noisy_candidate(
            calibration_items, cal_draws, fits, common_tdep, calendar, sigma_dex
        )
        per_box, summary = score_candidate_at_sigma(
            evaluation_items, eval_draws, fits, common_tdep, calendar,
            candidate_calibration, clean_calibrations[ARM_DIRECT], sigma_dex,
        )
        summary["candidate_equal_box_calibration"] = {
            "location_offset_dex": float(candidate_calibration[0]),
            "scale_dex": float(candidate_calibration[1]),
        }
        summary["direct_calibration_unchanged_from_p0085"] = {
            "location_offset_dex": float(clean_calibrations[ARM_DIRECT][0]),
            "scale_dex": float(clean_calibrations[ARM_DIRECT][1]),
        }
        levels.append(summary)
        if sigma_dex == 0.0 and p0085_reference is not None:
            sigma_zero_checks = assert_sigma_zero_matches_p0085(
                p0085_reference, per_box, candidate_calibration, clean_calibrations[ARM_DIRECT]
            )
    if sigma_zero_checks is None:
        if p0085_reference is not None:
            raise ValueError("noise grid omitted strict sigma-zero validation")
        sigma_zero_checks = {"synthetic_reference": "not requested"}
    return {
        "seed": int(seed),
        "generator": "NumPy PCG64 with SeedSequence([seed, role_stream_code, CV_box])",
        "role_stream_codes": dict(ROLE_STREAM_CODE),
        "draws_per_lineage": NOISE_DRAWS,
        "same_standard_draws_scaled_across_noise_levels": True,
        "direct_calibration_held_fixed_across_noise_levels": True,
        "sigma_zero_p0085_reproduction": sigma_zero_checks,
        "levels": levels,
        "largest_contiguous_passing_sigma_dex": prefix_tolerance(levels),
        "nonmonotone_gate_levels_are_all_reported": True,
    }


def run(data_dir: Path) -> dict[str, Any]:
    reference = check_reference_output()
    grouped = load_p0085_cohort(data_dir, reference)
    if tuple(int(item["box"]) for item in grouped["training"]) != TNG_TRAIN_BOXES:
        raise ValueError("P-0085 training role boxes changed")
    if tuple(int(item["box"]) for item in grouped["calibration"]) != ASTRID_CAL_BOXES:
        raise ValueError("P-0085 calibration role boxes changed")
    if tuple(int(item["box"]) for item in grouped["evaluation"]) != ASTRID_EVAL_BOXES:
        raise ValueError("P-0085 evaluation role boxes changed")
    seed_results = [
        evaluate_seed(
            grouped["training"], grouped["calibration"], grouped["evaluation"], seed, reference
        )
        for seed in SEEDS
    ]
    sensitivity = []
    first_levels = {row["sigma_midpoint_oxygen_dex"]: row for row in seed_results[0]["levels"]}
    second_levels = {row["sigma_midpoint_oxygen_dex"]: row for row in seed_results[1]["levels"]}
    for sigma in NOISE_GRID_DEX:
        first = first_levels[float(sigma)]
        second = second_levels[float(sigma)]
        sensitivity.append({
            "sigma_midpoint_oxygen_dex": float(sigma),
            "seed_91032_gain": first["equal_box_gain_vs_direct_nats_per_available_label"],
            "seed_91033_gain": second["equal_box_gain_vs_direct_nats_per_available_label"],
            "gain_difference_seed_91033_minus_91032": float(
                second["equal_box_gain_vs_direct_nats_per_available_label"]
                - first["equal_box_gain_vs_direct_nats_per_available_label"]
            ),
            "gate_passed_seed_91032": first["gate_passed"],
            "gate_passed_seed_91033": second["gate_passed"],
        })
    return {
        "protocol": "P-0091",
        "status": "scored_prior_cohort_sensitivity",
        "scope": "explicitly reused P-0085 Astrid CV9-11 cohort; not independent replication",
        "prior_information": {
            "P0085_result_sha256": P0085_RESULT_SHA256,
            "P0085_source_dependency_sha256": VERIFIED_SOURCE_PINS,
            "P0085_input_hashes_matched_saved_result": True,
            "P0085_reference_protocol": "P-0085",
        },
        "noise_model": {
            "distribution": "independent mean-zero Gaussian additive error in midpoint O/H proxy, dex",
            "candidate_only": True,
            "noise_levels_dex": list(NOISE_GRID_DEX),
            "draws_per_lineage": NOISE_DRAWS,
            "seeds_are_separate_not_combined": list(SEEDS),
            "eligibility_and_lineage_rows_unchanged": True,
        },
        "baseline": "P-0085 clean direct early-to-final model and unchanged calibration",
        "calibration": "per sigma, equal-box Student-t5 median/MAD on CV6-8 draw-level candidate residuals",
        "evaluation": "CV9-11, average over draws within each lineage and equally across boxes",
        "evaluation_boxes": list(ASTRID_EVAL_BOXES),
        "lineage_counts": [int(len(item["y_final"])) for item in grouped["evaluation"]],
        "seed_runs": seed_results,
        "monte_carlo_seed_sensitivity_not_pooled": sensitivity,
        "threshold_rule": (
            "largest grid sigma in the contiguous prefix from zero for which each level meets "
            "the 0.01 nats/label and at-least-two-of-three-box gate"
        ),
        "interpretation_limit": (
            "This injected homoscedastic Gaussian error is a sensitivity model, not an observed "
            "measurement process or independent validation."
        ),
    }


def synthetic_items(role: str, boxes: tuple[int, ...], seed_offset: int) -> list[dict[str, Any]]:
    items = []
    family = "IllustrisTNG" if role == "training" else "Astrid"
    for box in boxes:
        arrays, descendants = P0085.synthetic_arrays(
            72, 91000 + seed_offset + int(box), 100000 * (seed_offset + int(box)), family=family
        )
        items.append(P0085.extract_worldlines(
            arrays, descendants, family, box, role, "synthetic-only"
        ))
    return items


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    check(tuple(NOISE_GRID_DEX) == (0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07,
                                    0.08, 0.09, 0.1, 0.15, 0.2, 0.3),
          "frozen P-0091 noise grid changed")
    check(SEEDS == (91032, 91033) and NOISE_DRAWS == 32,
          "frozen P-0091 seed/draw budget changed")
    check(P0085_RESULT_SHA256 == "2b6d8e600c2301a895872b9969ceb774061c7f175cbc1f1afe09ec1fb41c5e7e",
          "P-0085 result pin changed")

    training = synthetic_items("training", TNG_TRAIN_BOXES, 100)
    calibration = synthetic_items("calibration", ASTRID_CAL_BOXES, 200)
    evaluation = synthetic_items("evaluation", ASTRID_EVAL_BOXES, 300)
    p0085_reference = P0085.score_triplet(training, calibration, evaluation)
    check(p0085_reference["status"] == "scored", "synthetic P-0085 control failed")

    cal_item = calibration[0]
    draw_a = standard_draw_bank(cal_item, 91032)
    draw_a_again = standard_draw_bank(cal_item, 91032)
    draw_b = standard_draw_bank(cal_item, 91033)
    check(draw_a.shape == (NOISE_DRAWS, len(cal_item["y_middle"]))
          and np.array_equal(draw_a, draw_a_again) and not np.array_equal(draw_a, draw_b),
          "seeded PCG64 draws do not meet the frozen stream contract")
    check(np.allclose(0.10 * draw_a[0], 2.0 * (0.05 * draw_a[0]), rtol=0.0, atol=1e-15),
          "standard normal draw bank is not reused by scale across levels")

    fits, common_tdep = P0085.fit_tng_endpoints(training)
    calendar = P0085.elapsed_calendar()
    clean_calibrations = P0085.fit_residual_calibrations(calibration, fits, common_tdep, calendar)
    zero_calibration = calibrate_noisy_candidate(
        calibration, {int(item["box"]): standard_draw_bank(item, 91032) for item in calibration},
        fits, common_tdep, calendar, 0.0,
    )
    check(np.allclose(zero_calibration, clean_calibrations[ARM_CANDIDATE], rtol=0.0, atol=1e-10),
          "equal-box repeated-draw calibration differs at sigma zero")
    check(np.allclose(clean_calibrations[ARM_DIRECT],
                      P0085.fit_residual_calibrations(calibration, fits, common_tdep, calendar)[ARM_DIRECT],
                      rtol=0.0, atol=1e-15),
          "clean direct calibration changed across noise setup")

    eval_draws = {int(item["box"]): standard_draw_bank(item, 91032) for item in evaluation}
    zero_rows, zero_summary = score_candidate_at_sigma(
        evaluation, eval_draws, fits, common_tdep, calendar,
        zero_calibration, clean_calibrations[ARM_DIRECT], 0.0,
    )
    zero_reproduction = assert_sigma_zero_matches_p0085(
        p0085_reference, zero_rows, zero_calibration, clean_calibrations[ARM_DIRECT]
    )
    check(zero_summary["gate_passed"], "synthetic zero-noise candidate did not retain P-0085 gain")
    check(zero_reproduction["passed"], "strict synthetic sigma-zero reproduction failed")

    nonzero_calibration = calibrate_noisy_candidate(
        calibration, {int(item["box"]): standard_draw_bank(item, 91032) for item in calibration},
        fits, common_tdep, calendar, 0.10,
    )
    noisy_rows, _ = score_candidate_at_sigma(
        evaluation, eval_draws, fits, common_tdep, calendar,
        nonzero_calibration, clean_calibrations[ARM_DIRECT], 0.10,
    )
    check(any(not np.isclose(
        row["candidate_scores_mean_over_noise_draws"]["conditional_density_loss_nats_per_available_label"],
        zero_rows[index]["candidate_scores_mean_over_noise_draws"]["conditional_density_loss_nats_per_available_label"],
    ) for index, row in enumerate(noisy_rows)),
          "nonzero synthetic measurement error did not perturb candidate scores")
    synthetic_levels = [
        {"sigma_midpoint_oxygen_dex": 0.0, "gate_passed": True},
        {"sigma_midpoint_oxygen_dex": 0.1, "gate_passed": True},
        {"sigma_midpoint_oxygen_dex": 0.2, "gate_passed": False},
        {"sigma_midpoint_oxygen_dex": 0.3, "gate_passed": True},
    ]
    check(prefix_tolerance(synthetic_levels) == 0.1,
          "nonmonotone grid gates did not retain all-level reporting/prefix tolerance")
    check(len(eval_draws) == 3 and all(bank.shape[0] == 32 for bank in eval_draws.values()),
          "draw count was confused with independent lineage count")

    return {
        "protocol": "P-0091",
        "synthetic_assertions": checks,
        "real_inputs_opened": False,
        "real_outcomes_read": False,
        "real_noise_draws_generated": False,
        "real_scores_computed": False,
        "synthetic_p0085_sigma_zero_reproduction": zero_reproduction,
        "synthetic_lineages_per_calibration_box": [len(item["y_final"]) for item in calibration],
        "synthetic_lineages_per_evaluation_box": [len(item["y_final"]) for item in evaluation],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    parser.add_argument("--score", action="store_true", help="run the explicitly reused P-0085 cohort")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    args = parser.parse_args()
    if args.self_test == args.score:
        parser.error("choose exactly one of --self-test or --score")
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else run(args.data_dir)
    except Exception as error:
        result = {"protocol": "P-0091", "status": "blocked_before_score", "reason": str(error),
                  "runtime_seconds": float(time.perf_counter() - started)}
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
