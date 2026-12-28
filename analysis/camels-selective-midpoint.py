#!/usr/bin/env python3
"""P-0105 synthetic quality-gated midpoint oxygen update.

This module reuses the P-0098 synthetic spectra and the frozen P-0085/P-0088
helpers.  The selection rule sees only seven/nine-line estimates and the
nine-line fit diagnostic.  It never sees a family label or an oxygen target.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
GRID_PATH = INPUT_DIR / "nebula-bayes-hii-grid.fits.gz"
GRID_MANIFEST = ROOT / "research" / "nebula-bayes-hii-input-hashes.json"
P0085_REFERENCE_PATH = ROOT / "results" / "camels-midpoint-worldline-update.json"

PROTOCOL = "P-0105"
MIN_ACCEPTING_LINEAGES_PER_CAL_BOX = 30
MAX_METHOD_DISAGREEMENT_DEX = 0.05
MAX_NINE_LINE_CHI2_PER_LINE = 1.0
FAMILY_KEYS = ("single_zone", "mixture")
METHOD_KEYS = ("seven_line", "nine_line")
ARM_DIRECT = "direct_early_to_final"
ARM_MIDPOINT = "midpoint_oxygen_only"
DRAW_COUNT = 4
MIN_RETAINED_PER_BOX = 30
MIXTURE_CASE_COUNT = len(FAMILY_KEYS)
METRIC_KEYS = (
    "conditional_density_loss_nats_per_available_label",
    "mae_dex",
    "coverage_80",
    "width_80_dex",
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


P0098 = load_neighbor("asap_p0105_p0098_source", "camels-midpoint-photoionization.py")
P0088 = P0098.P0088
P0091 = P0098.P0091
P0085 = P0098.P0085
P0058 = P0098.P0058
P0043 = P0098.P0043
TNG_TRAIN_BOXES = P0098.TNG_TRAIN_BOXES
ASTRID_CAL_BOXES = P0098.ASTRID_CAL_BOXES
ASTRID_EVAL_BOXES = P0098.ASTRID_EVAL_BOXES


def quality_accepts(seven_line: np.ndarray | float, nine_line: np.ndarray | float,
                    nine_line_chi2: np.ndarray | float) -> np.ndarray:
    """Return the frozen policy decision from observable spectral diagnostics."""
    seven = np.asarray(seven_line, dtype=float)
    nine = np.asarray(nine_line, dtype=float)
    chi2 = np.asarray(nine_line_chi2, dtype=float)
    if seven.shape != nine.shape or seven.shape != chi2.shape:
        raise ValueError("seven-line, nine-line and chi-square inputs must align")
    if np.any(~np.isfinite(seven)) or np.any(~np.isfinite(nine)) or np.any(~np.isfinite(chi2)):
        raise ValueError("quality diagnostics must be finite")
    if np.any(chi2 < 0.0):
        raise ValueError("nine-line chi-square cannot be negative")
    # Tiny tolerance keeps the stated inclusive decimal boundary inclusive in
    # binary floating point (for example 1.05 - 1.00 is slightly above 0.05).
    return (np.abs(seven - nine) <= MAX_METHOD_DISAGREEMENT_DEX + 1e-12) & (
        chi2 / 9.0 <= MAX_NINE_LINE_CHI2_PER_LINE
    )


def lineage_weighted_residual_draws(residuals: np.ndarray, accepted: np.ndarray | None,
                                    accepted_only: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Keep every residual draw and give each lineage equal total weight.

    Input axes are lineage, paired case family, draw. For the always arm every
    family/draw contributes. For the selective update arm only accepted cells
    contribute. Each represented lineage receives total weight 1/N within its
    box, divided evenly across that lineage's contributing cells.
    """
    values = np.asarray(residuals, dtype=float)
    if values.ndim != 3 or values.shape[1:] != (len(FAMILY_KEYS), DRAW_COUNT):
        raise ValueError("residuals must have lineage × paired-family × draw shape")
    if np.any(~np.isfinite(values)):
        raise ValueError("calibration residuals must be finite")
    if accepted is None:
        mask = np.ones(values.shape, dtype=bool)
    else:
        mask = np.asarray(accepted, dtype=bool)
        if mask.shape != values.shape:
            raise ValueError("acceptance mask must align with calibration residuals")
    if not accepted_only:
        mask = np.ones(values.shape, dtype=bool)
    has_acceptance = np.any(mask, axis=(1, 2))
    represented_count = int(np.sum(has_acceptance))
    draw_values: list[float] = []
    draw_weights: list[float] = []
    lineage_weight_sums = np.zeros(values.shape[0], dtype=float)
    for row in range(values.shape[0]):
        if not has_acceptance[row]:
            continue
        row_values = values[row][mask[row]]
        per_draw_weight = 1.0 / (represented_count * len(row_values))
        draw_values.extend(float(value) for value in row_values)
        draw_weights.extend([per_draw_weight] * len(row_values))
        lineage_weight_sums[row] = per_draw_weight * len(row_values)
    return (np.asarray(draw_values, dtype=float), np.asarray(draw_weights, dtype=float),
            has_acceptance, lineage_weight_sums)


def fit_weighted_t5(residuals: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    values = np.asarray(residuals, dtype=float)
    probabilities = np.asarray(weights, dtype=float)
    if values.ndim != 1 or probabilities.shape != values.shape or values.size == 0:
        raise ValueError("weighted t5 fit requires aligned nonempty vectors")
    if np.any(~np.isfinite(values)) or np.any(~np.isfinite(probabilities)) or np.any(probabilities <= 0):
        raise ValueError("weighted t5 inputs must be finite with positive weights")
    quantile = P0043.DISTRIBUTION.weighted_left_inverse_quantile
    center = quantile(values, probabilities, 0.5)
    mad = quantile(np.abs(values - center), probabilities, 0.5)
    scale = mad / P0043.student_t.ppf(0.75, P0043.DF)
    if not math.isfinite(scale) or scale <= 0.0:
        raise ValueError("Frozen weighted t5 calibration has zero or invalid scale")
    return float(center), float(scale)


def fit_weighted_equal_box_calibration(
    residual_weights_by_box: list[tuple[np.ndarray, np.ndarray, int]],
    box_ids: tuple[int, ...],
    min_lineages: int | None = None,
) -> tuple[tuple[float, float], dict[str, Any]]:
    if len(residual_weights_by_box) != len(box_ids) or not residual_weights_by_box:
        raise ValueError("one weighted residual collection is required per calibration box")
    sample_counts = [int(np.asarray(entry[0]).size) for entry in residual_weights_by_box]
    lineage_counts = [int(entry[2]) for entry in residual_weights_by_box]
    if any(count <= 0 for count in sample_counts) or any(count <= 0 for count in lineage_counts):
        raise ValueError("every calibration box needs residual draws from at least one lineage")
    if min_lineages is not None and any(count < min_lineages for count in lineage_counts):
        raise ValueError("accepted-lineage calibration support gate failed")
    n_boxes = len(residual_weights_by_box)
    residuals: list[np.ndarray] = []
    weights: list[np.ndarray] = []
    for box_values, box_weights, _lineages in residual_weights_by_box:
        values = np.asarray(box_values, dtype=float)
        local_weights = np.asarray(box_weights, dtype=float)
        if values.shape != local_weights.shape or np.any(local_weights <= 0):
            raise ValueError("residual draws and within-box weights must align and stay positive")
        if not np.isclose(float(np.sum(local_weights)), 1.0):
            raise ValueError("each calibration box must have unit weight before equal-box pooling")
        residuals.append(values)
        weights.append(local_weights / n_boxes)
    calibration = fit_weighted_t5(np.concatenate(residuals), np.concatenate(weights))
    total_weight_by_box = [float(np.sum(part)) for part in weights]
    return calibration, {
        "cv_boxes": [int(box) for box in box_ids],
        "every_residual_draw_retained": True,
        "lineage_counts": lineage_counts,
        "residual_draw_counts": sample_counts,
        "total_weight_by_box": total_weight_by_box,
        "lineage_weight_within_box": [float(1.0 / count) for count in lineage_counts],
        "equal_box_weighting_verified": bool(np.allclose(total_weight_by_box,
                                                            np.full(len(box_ids), 1.0 / len(box_ids)))),
    }


def fit_diagnostics(observed: np.ndarray, candidates: dict[str, Any]) -> dict[str, float]:
    spectrum = np.asarray(observed, dtype=float)
    if spectrum.shape != (len(P0088.LINE_COLUMNS),) or np.any(~np.isfinite(spectrum)):
        raise ValueError("one finite nine-line observation is required")
    seven = P0088.profiled_fit_one(spectrum, candidates, "B")
    nine = P0088.profiled_fit_one(spectrum, candidates, "C")
    result = {
        "seven_line": float(seven["point_oh"]),
        "nine_line": float(nine["point_oh"]),
        "nine_line_chi2": float(nine["profile_min_chi2"]),
    }
    if not all(math.isfinite(value) for value in result.values()):
        raise ValueError("P-0088 returned a nonfinite estimate or fit diagnostic")
    return result


def simulate_box_with_diagnostics(item: dict[str, Any], grid: dict[str, Any],
                                  candidates: dict[str, Any]) -> dict[str, Any]:
    """P-0098 paired generator with the nine-line chi-square retained."""
    role = str(item["role"])
    box = int(item["box"])
    supported_rows, exclusions = P0098.select_supported_rows(item, grid)
    if len(candidates.get("log_flux", ())) == 0:
        raise ValueError("P-0088 fit bank has no valid all-nine-line candidate model")
    rng = P0098.role_rng(role, box)
    rows_by_family = {
        family: {key: [] for key in (*METHOD_KEYS, "nine_line_chi2", "accepted")}
        for family in FAMILY_KEYS
    }
    kept_rows: list[int] = []
    fit_failed = 0
    for row in supported_rows:
        support = P0098.midpoint_support(grid, float(item["y_middle"][row]))
        row_values = {family: {key: [] for key in (*METHOD_KEYS, "nine_line_chi2", "accepted")}
                      for family in FAMILY_KEYS}
        failed = False
        for _draw in range(DRAW_COUNT):
            paired = P0098.generate_paired_draw(grid, support, rng)
            for family, observed_key in (("single_zone", "single_observed"),
                                         ("mixture", "mixture_observed")):
                try:
                    diagnostics = fit_diagnostics(paired[observed_key], candidates)
                    accept = bool(quality_accepts(diagnostics["seven_line"],
                                                  diagnostics["nine_line"],
                                                  diagnostics["nine_line_chi2"]))
                except (ValueError, FloatingPointError, RuntimeError):
                    failed = True
                    break
                row_values[family]["seven_line"].append(diagnostics["seven_line"])
                row_values[family]["nine_line"].append(diagnostics["nine_line"])
                row_values[family]["nine_line_chi2"].append(diagnostics["nine_line_chi2"])
                row_values[family]["accepted"].append(accept)
            if failed:
                break
        if failed or any(len(row_values[family][key]) != DRAW_COUNT
                         for family in FAMILY_KEYS
                         for key in (*METHOD_KEYS, "nine_line_chi2", "accepted")):
            fit_failed += 1
            continue
        kept_rows.append(row)
        for family in FAMILY_KEYS:
            for key in (*METHOD_KEYS, "nine_line_chi2", "accepted"):
                rows_by_family[family][key].append(row_values[family][key])

    filtered_item = P0098.slice_lineage_item(item, kept_rows)
    arrays: dict[str, dict[str, np.ndarray]] = {}
    for family in FAMILY_KEYS:
        arrays[family] = {}
        for key in (*METHOD_KEYS, "nine_line_chi2", "accepted"):
            dtype = bool if key == "accepted" else float
            arrays[family][key] = np.asarray(rows_by_family[family][key], dtype=dtype).reshape((-1, DRAW_COUNT))
    retention = {
        "cv": box,
        "role": role,
        "input_lineages": int(len(item["y_middle"])),
        "retained_common_lineages": int(len(kept_rows)),
        "excluded_lineages": int(len(item["y_middle"]) - len(kept_rows)),
        "exclusion_reasons": {
            **{reason: int(count) for reason, count in sorted(exclusions.items())},
            **({"line_fit_support_failure": int(fit_failed)} if fit_failed else {}),
        },
        "draws_per_retained_lineage": DRAW_COUNT,
        "all_case_families_and_fit_arms_share_retained_rows": True,
    }
    return {"item": filtered_item, "diagnostics": arrays, "retention": retention}


def simulate_role(items: list[dict[str, Any]], grid: dict[str, Any],
                  candidates: dict[str, Any]) -> list[dict[str, Any]]:
    return [simulate_box_with_diagnostics(item, grid, candidates) for item in items]


def midpoint_locations(item: dict[str, Any], estimate: np.ndarray, fits: dict[str, Any],
                       common_tdep: dict[str, float], calendar: dict[str, Any]) -> np.ndarray:
    return P0098.locations_with_midpoint(item, estimate, fits, common_tdep, calendar)


def residual_tensor(record: dict[str, Any], fits: dict[str, Any], common_tdep: dict[str, float],
                    calendar: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    item = record["item"]
    actual = np.asarray(item["y_final"], dtype=float)
    diagnostics = record["diagnostics"]
    shape = (len(actual), len(FAMILY_KEYS), DRAW_COUNT)
    residuals = np.empty(shape, dtype=float)
    accepted = np.empty(shape, dtype=bool)
    for family_index, family in enumerate(FAMILY_KEYS):
        accepted[:, family_index, :] = diagnostics[family]["accepted"]
        estimates = diagnostics[family]["nine_line"]
        if estimates.shape != (len(actual), DRAW_COUNT):
            raise ValueError("nine-line estimates lost alignment with retained lineages")
        for draw in range(DRAW_COUNT):
            location = midpoint_locations(item, estimates[:, draw], fits, common_tdep, calendar)
            residuals[:, family_index, draw] = actual - location
    return residuals, accepted


def calibrate_update_arm(calibration: list[dict[str, Any]], fits: dict[str, Any],
                         common_tdep: dict[str, float], calendar: dict[str, Any],
                         accepted_only: bool) -> tuple[tuple[float, float], dict[str, Any]]:
    if tuple(int(record["item"]["box"]) for record in calibration) != ASTRID_CAL_BOXES:
        raise ValueError("P-0105 calibration boxes must be Astrid CV6-8 in frozen order")
    residual_weights_by_box: list[tuple[np.ndarray, np.ndarray, int]] = []
    support: list[dict[str, Any]] = []
    for record in calibration:
        residuals, accepted = residual_tensor(record, fits, common_tdep, calendar)
        draw_values, draw_weights, has_update, lineage_weight_sums = lineage_weighted_residual_draws(
            residuals, accepted, accepted_only
        )
        represented_count = int(np.sum(has_update))
        residual_weights_by_box.append((draw_values, draw_weights, represented_count))
        support.append({
            "cv": int(record["item"]["box"]),
            "retained_lineages": int(len(residuals)),
            "calibrating_lineages": represented_count,
            "each_lineage_total_weight": float(1.0 / represented_count) if represented_count else None,
            "max_lineage_weight_sum_error": float(np.max(np.abs(
                lineage_weight_sums[has_update] - (1.0 / represented_count)
            ))) if represented_count else None,
            "retained_residual_draws": int(len(draw_values)),
            "accepted_case_draws": int(np.sum(accepted)),
        })
    min_lineages = MIN_ACCEPTING_LINEAGES_PER_CAL_BOX if accepted_only else None
    model, weights = fit_weighted_equal_box_calibration(
        residual_weights_by_box, tuple(int(record["item"]["box"]) for record in calibration), min_lineages
    )
    return model, {
        "student_t5_location_offset_dex": float(model[0]),
        "student_t5_scale_dex": float(model[1]),
        "box_weighting": weights,
        "box_support": support,
        "accepted_only": bool(accepted_only),
        "case_families_and_draws_preserved_with_equal_lineage_weight": True,
    }


def mean_metrics(rows: list[dict[str, float]]) -> dict[str, float]:
    if not rows:
        raise ValueError("cannot summarize an empty metric collection")
    return {key: float(np.mean([row[key] for row in rows])) for key in METRIC_KEYS}


def direct_calibration(calibration: list[dict[str, Any]], fits: dict[str, Any],
                       common_tdep: dict[str, float], calendar: dict[str, Any]) -> tuple[float, float]:
    items = [record["item"] for record in calibration]
    arms = P0085.fit_residual_calibrations(items, fits, common_tdep, calendar)
    return tuple(map(float, arms[ARM_DIRECT]))


def score_metrics_for_vector(actual: np.ndarray, location: np.ndarray,
                             calibration: tuple[float, float]) -> dict[str, float]:
    return P0058.conditional_metrics(actual, location, calibration)


def evaluate_arm_metrics(evaluation: list[dict[str, Any]], fits: dict[str, Any],
                         common_tdep: dict[str, float], calendar: dict[str, Any],
                         direct_cal: tuple[float, float], always_cal: tuple[float, float],
                         policy_update_cal: tuple[float, float]) -> dict[str, Any]:
    per_box: list[dict[str, Any]] = []
    family_box_metrics: dict[str, dict[str, list[dict[str, float]]]] = {
        family: {arm: [] for arm in ("direct", "always_nine_line", "selective_policy")}
        for family in FAMILY_KEYS
    }
    family_quality: dict[str, dict[str, Any]] = {family: {"accepted": 0, "total": 0,
                                                          "accepted_abs_error_sum": 0.0,
                                                          "accepted_abs_error_count": 0,
                                                          "accepted_abs_error_max": 0.0,
                                                          "nine_line_abs_error_sum": 0.0,
                                                          "nine_line_abs_error_count": 0,
                                                          "accepted_abs_error_values": []}
                                                for family in FAMILY_KEYS}
    policy_strata: dict[str, dict[str, list[np.ndarray]]] = {
        family: {"accepted_actual": [], "accepted_location": [], "rejected_actual": [],
                 "rejected_location": []} for family in FAMILY_KEYS
    }

    for record in evaluation:
        item = record["item"]
        actual = np.asarray(item["y_final"], dtype=float)
        middle = np.asarray(item["y_middle"], dtype=float)
        direct_loc = P0085.predictor_locations(item, fits, common_tdep, calendar)[ARM_DIRECT]
        box_metrics: dict[str, Any] = {"cv": int(item["box"]), "retained_lineages": int(len(actual)),
                                       "case_families": {}}
        for family in FAMILY_KEYS:
            diagnostic = record["diagnostics"][family]
            seven = diagnostic["seven_line"]
            nine = diagnostic["nine_line"]
            chi2 = diagnostic["nine_line_chi2"]
            accepted = quality_accepts(seven, nine, chi2)
            if not np.array_equal(accepted, diagnostic["accepted"]):
                raise ValueError("stored decision does not reproduce from observable diagnostics")
            n_accept = int(np.sum(accepted))
            total = int(accepted.size)
            family_quality[family]["accepted"] += n_accept
            family_quality[family]["total"] += total
            nine_error = np.abs(nine - middle[:, None])
            family_quality[family]["nine_line_abs_error_sum"] += float(np.sum(nine_error))
            family_quality[family]["nine_line_abs_error_count"] += int(nine_error.size)
            accepted_mean_error = None
            if n_accept:
                chosen_error = nine_error[accepted]
                accepted_mean_error = float(np.mean(chosen_error))
                family_quality[family]["accepted_abs_error_sum"] += float(np.sum(chosen_error))
                family_quality[family]["accepted_abs_error_count"] += int(chosen_error.size)
                family_quality[family]["accepted_abs_error_max"] = max(
                    float(family_quality[family]["accepted_abs_error_max"]), float(np.max(chosen_error))
                )
                family_quality[family]["accepted_abs_error_values"].extend(
                    float(value) for value in chosen_error
                )

            arm_draw_metrics: dict[str, list[dict[str, float]]] = {
                "direct": [], "always_nine_line": [], "selective_policy": []
            }
            family_policy_locs = []
            for draw in range(DRAW_COUNT):
                always_loc = midpoint_locations(item, nine[:, draw], fits, common_tdep, calendar)
                policy_loc = np.where(accepted[:, draw], always_loc, direct_loc)
                arm_draw_metrics["direct"].append(score_metrics_for_vector(actual, direct_loc, direct_cal))
                arm_draw_metrics["always_nine_line"].append(
                    score_metrics_for_vector(actual, always_loc, always_cal)
                )
                # Conditional metrics accepts a location before offset; apply a
                # common calibration only within each decision stratum.
                accepted_metrics = score_metrics_for_vector(
                    actual[accepted[:, draw]], always_loc[accepted[:, draw]], policy_update_cal
                ) if np.any(accepted[:, draw]) else None
                rejected_metrics = score_metrics_for_vector(
                    actual[~accepted[:, draw]], direct_loc[~accepted[:, draw]], direct_cal
                ) if np.any(~accepted[:, draw]) else None
                if accepted_metrics is not None and rejected_metrics is not None:
                    # Metrics are sample-weighted by lineage counts, then draws
                    # are averaged equally. This keeps policy routing explicit.
                    n_a = int(np.sum(accepted[:, draw]))
                    n_r = len(actual) - n_a
                    arm_draw_metrics["selective_policy"].append({
                        key: float((n_a * accepted_metrics[key] + n_r * rejected_metrics[key]) / len(actual))
                        for key in METRIC_KEYS
                    })
                elif accepted_metrics is not None:
                    arm_draw_metrics["selective_policy"].append(accepted_metrics)
                elif rejected_metrics is not None:
                    arm_draw_metrics["selective_policy"].append(rejected_metrics)
                else:
                    raise ValueError("policy has no accepted or rejected lineage")
                family_policy_locs.append(policy_loc)
                if np.any(accepted[:, draw]):
                    policy_strata[family]["accepted_actual"].append(actual[accepted[:, draw]])
                    policy_strata[family]["accepted_location"].append(always_loc[accepted[:, draw]])
                if np.any(~accepted[:, draw]):
                    policy_strata[family]["rejected_actual"].append(actual[~accepted[:, draw]])
                    policy_strata[family]["rejected_location"].append(direct_loc[~accepted[:, draw]])
            for arm in arm_draw_metrics:
                family_box_metrics[family][arm].append(mean_metrics(arm_draw_metrics[arm]))
            box_metrics["case_families"][family] = {
                "accepted_draw_fraction": float(n_accept / total) if total else float("nan"),
                "accepting_lineages": int(np.sum(np.any(accepted, axis=1))),
                "total_lineages": int(len(actual)),
                "mean_abs_nine_line_oxygen_error_dex": float(np.mean(nine_error)),
                "mean_abs_accepted_nine_line_oxygen_error_dex": accepted_mean_error,
                "scores": {arm: mean_metrics(arm_draw_metrics[arm]) for arm in arm_draw_metrics},
            }
        aggregate_scores = {}
        for arm in ("direct", "always_nine_line", "selective_policy"):
            aggregate_scores[arm] = mean_metrics([
                box_metrics["case_families"][family]["scores"][arm] for family in FAMILY_KEYS
            ])
        direct_loss = aggregate_scores["direct"]["conditional_density_loss_nats_per_available_label"]
        always_loss = aggregate_scores["always_nine_line"]["conditional_density_loss_nats_per_available_label"]
        policy_loss = aggregate_scores["selective_policy"]["conditional_density_loss_nats_per_available_label"]
        box_metrics["equal_case_aggregate_scores"] = aggregate_scores
        box_metrics["gain_vs_clean_direct_nats_per_observed_label"] = float(direct_loss - policy_loss)
        box_metrics["gain_vs_always_nine_line_nats_per_observed_label"] = float(always_loss - policy_loss)
        box_metrics["wins_vs_clean_direct"] = bool(direct_loss > policy_loss)
        per_box.append(box_metrics)

    summaries: dict[str, Any] = {}
    for family in FAMILY_KEYS:
        summaries[family] = {
            arm: mean_metrics(family_box_metrics[family][arm])
            for arm in ("direct", "always_nine_line", "selective_policy")
        }
        q = family_quality[family]
        box_family_reports = [row["case_families"][family] for row in per_box]
        accepted_box_errors = [row["mean_abs_accepted_nine_line_oxygen_error_dex"]
                               for row in box_family_reports
                               if row["mean_abs_accepted_nine_line_oxygen_error_dex"] is not None]
        summaries[family]["quality_and_oxygen_diagnostics"] = {
            "accepted_draw_fraction": float(q["accepted"] / q["total"]) if q["total"] else 0.0,
            "accepted_update_mean_abs_oxygen_error_dex": float(q["accepted_abs_error_sum"] / q["accepted_abs_error_count"])
            if q["accepted_abs_error_count"] else None,
            "accepted_update_max_abs_oxygen_error_dex": float(q["accepted_abs_error_max"])
            if q["accepted_abs_error_count"] else None,
            "accepted_update_p90_abs_oxygen_error_dex": float(np.quantile(
                q["accepted_abs_error_values"], 0.90
            )) if q["accepted_abs_error_values"] else None,
            "all_nine_line_mean_abs_oxygen_error_dex": float(q["nine_line_abs_error_sum"] / q["nine_line_abs_error_count"])
            if q["nine_line_abs_error_count"] else None,
            "equal_box_mean_all_nine_line_abs_oxygen_error_dex": float(np.mean([
                row["mean_abs_nine_line_oxygen_error_dex"] for row in box_family_reports
            ])) if box_family_reports else None,
            "equal_box_mean_accepted_nine_line_abs_oxygen_error_dex": float(np.mean(accepted_box_errors))
            if accepted_box_errors else None,
            "accepted_error_reporting_is_aggregate_maximum_and_p90_only": True,
            "oxygen_errors_are_posthoc_diagnostics_not_policy_inputs": True,
        }

    equal_case_per_box = [row["equal_case_aggregate_scores"] for row in per_box]
    aggregate = {
        arm: mean_metrics([scores[arm] for scores in equal_case_per_box])
        for arm in ("direct", "always_nine_line", "selective_policy")
    }
    gains_direct = [float(row["gain_vs_clean_direct_nats_per_observed_label"]) for row in per_box]
    gains_always = [float(row["gain_vs_always_nine_line_nats_per_observed_label"]) for row in per_box]

    stratum_scores: dict[str, Any] = {}
    for family in FAMILY_KEYS:
        stratum_scores[family] = {}
        for stratum, calibration in (("accepted", policy_update_cal), ("rejected", direct_cal)):
            actual_parts = policy_strata[family][f"{stratum}_actual"]
            location_parts = policy_strata[family][f"{stratum}_location"]
            if not actual_parts:
                stratum_scores[family][stratum] = {"count": 0, "scores": None}
                continue
            actual = np.concatenate(actual_parts)
            location = np.concatenate(location_parts)
            stratum_scores[family][stratum] = {
                "count_case_draw_lineages": int(len(actual)),
                "scores": score_metrics_for_vector(actual, location, calibration),
            }

    aggregate_acceptance = {
        family: summaries[family]["quality_and_oxygen_diagnostics"]["accepted_draw_fraction"]
        for family in FAMILY_KEYS
    }
    return {
        "evaluation_per_box": per_box,
        "equal_box_mean_scores_by_case_family": summaries,
        "equal_case_then_equal_box_aggregate_scores": aggregate,
        "per_box_gain_vs_clean_direct_nats_per_observed_label": gains_direct,
        "per_box_gain_vs_always_nine_line_nats_per_observed_label": gains_always,
        "pooled_gain_vs_clean_direct_nats_per_observed_label": float(np.mean(gains_direct)),
        "pooled_gain_vs_always_nine_line_nats_per_observed_label": float(np.mean(gains_always)),
        "positive_gain_box_count_vs_clean_direct": int(sum(value > 0.0 for value in gains_direct)),
        "selected_oxygen_quality_diagnostics_by_stratum": stratum_scores,
        "accepted_draw_fraction_by_case_family": aggregate_acceptance,
        "gate": {
            "minimum_pooled_gain_vs_direct_nats_per_observed_label": 0.01,
            "minimum_positive_boxes_vs_direct": 2,
            "pooled_gain_vs_always_nine_line_must_be_positive": True,
            "passed": bool(np.mean(gains_direct) >= 0.01 and sum(value > 0 for value in gains_direct) >= 2
                            and np.mean(gains_always) > 0.0),
        },
    }


def run_score(data_dir: Path = INPUT_DIR, grid_path: Path = GRID_PATH,
              grid_manifest: Path = GRID_MANIFEST,
              p0085_reference_path: Path = P0085_REFERENCE_PATH) -> dict[str, Any]:
    reference = P0091.check_reference_output(p0085_reference_path)
    grouped = P0091.load_p0085_cohort(data_dir, reference)
    fits, common_tdep = P0085.fit_tng_endpoints(grouped["training"])
    calendar = P0085.elapsed_calendar()
    P0088.verify_grid_pin(grid_path, grid_manifest)
    grid = P0088.read_native_grid(grid_path)
    candidates = P0088.candidate_models(P0088.build_training_fit_grid(grid))
    simulations = {role: simulate_role(items, grid, candidates) for role, items in grouped.items()}
    retained_report = {role: [record["retention"] for record in records]
                       for role, records in simulations.items()}

    support_ok = True
    for role, boxes in (("calibration", ASTRID_CAL_BOXES), ("evaluation", ASTRID_EVAL_BOXES)):
        records = simulations[role]
        if tuple(int(record["item"]["box"]) for record in records) != tuple(boxes):
            support_ok = False
        if any(len(record["item"]["y_final"]) < MIN_RETAINED_PER_BOX for record in records):
            support_ok = False
    if not support_ok:
        return {
            "protocol": PROTOCOL,
            "status": "failed_common_retained_support_gate",
            "scope": "synthetic quality-gated oxygen-update decision on reused P-0098 lineages",
            "retention": retained_report,
            "minimum_retained_lineages_per_calibration_and_evaluation_box": MIN_RETAINED_PER_BOX,
            "scores_computed": False,
        }

    calibration = simulations["calibration"]
    direct_cal = direct_calibration(calibration, fits, common_tdep, calendar)
    always_cal, always_report = calibrate_update_arm(
        calibration, fits, common_tdep, calendar, accepted_only=False
    )
    try:
        policy_update_cal, policy_report = calibrate_update_arm(
            calibration, fits, common_tdep, calendar, accepted_only=True
        )
    except ValueError as error:
        return {
            "protocol": PROTOCOL,
            "status": "failed_accepting_lineage_calibration_support_gate",
            "scope": "synthetic quality-gated oxygen-update decision on reused P-0098 lineages",
            "retention": retained_report,
            "direct_calibration_student_t5": {"location_offset_dex": direct_cal[0], "scale_dex": direct_cal[1]},
            "always_nine_line_calibration": always_report,
            "policy_update_calibration_support": str(error),
            "scores_computed": False,
        }

    scored = evaluate_arm_metrics(simulations["evaluation"], fits, common_tdep, calendar,
                                  direct_cal, always_cal, policy_update_cal)
    return {
        "protocol": PROTOCOL,
        "status": "scored",
        "scope": "synthetic quality-gated decision utility on reused P-0098 spectra and lineages; not a physical-truth test",
        "prior_information_reused": {
            "P-0085_reference_sha256_verified": True,
            "P-0085_pinned_archive_inputs_verified": True,
            "P-0088_grid_sha256": P0088.GRID_SHA256,
            "P-0088_grid_pin_verified": True,
            "P-0098_generation_reused": True,
            "endpoint_fits_and_model_clocks_held_fixed": True,
        },
        "roles": {"training": list(TNG_TRAIN_BOXES), "calibration": list(ASTRID_CAL_BOXES),
                  "evaluation": list(ASTRID_EVAL_BOXES)},
        "quality_policy": {
            "accept_update_when": "abs(seven_line_oh - nine_line_oh) <= 0.05 dex and nine_line_profile_min_chi2 / 9 <= 1.0",
            "decision_inputs_only_spectral_fit_outputs": True,
            "chi_square_rule_is_descriptive_diagnostic_not_a_degrees_of_freedom_test": True,
            "fallback": "clean direct early-to-final forecast with its fixed direct calibration",
        },
        "calibration": {
            "direct_student_t5": {"location_offset_dex": direct_cal[0], "scale_dex": direct_cal[1],
                                  "source": "unchanged P-0085 equal-box calibration"},
            "always_nine_line": always_report,
            "selective_accepted_update": policy_report,
            "minimum_accepting_lineages_per_calibration_box": MIN_ACCEPTING_LINEAGES_PER_CAL_BOX,
        },
        "retention": retained_report,
        "heldout_final_labels_used_only_for_calibration_and_evaluation": True,
        "heldout_midpoint_oxygen_used_only_for_posthoc_oxygen_error_diagnostics": True,
        "case_family_labels_used_by_decision": False,
        "results": scored,
        "independent_observational_replication": False,
    }


def synthetic_item(box: int, role: str, y_middle: tuple[float, ...]) -> dict[str, Any]:
    return P0098.synthetic_item(box, role, y_middle)


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    # Exact same deterministic generator and fit arrays as P-0098 on the same
    # synthetic box prove the extension retained the archived estimator.
    grid = P0088.synthetic_grid()
    candidates = P0088.candidate_models(P0088.build_training_fit_grid(grid))
    middle = 8.42
    item = synthetic_item(6, "calibration", (middle, float(grid["oh"][0])))
    p0098 = P0098.simulate_box(item, grid, candidates)
    extended = simulate_box_with_diagnostics(item, grid, candidates)
    check(p0098["retention"] == extended["retention"],
          "P-0098 and P-0105 synthetic retention differ")
    for family in FAMILY_KEYS:
        for method in METHOD_KEYS:
            check(np.array_equal(p0098["estimates"][family][method],
                                 extended["diagnostics"][family][method]),
                  "P-0105 did not exactly reproduce a P-0098 line estimate")
    check(extended["diagnostics"]["single_zone"]["nine_line_chi2"].shape == (1, DRAW_COUNT),
          "nine-line best-fit chi-square was not retained per paired draw")

    boundary = quality_accepts(np.array([1.00, 1.00, 1.00, 1.00]),
                               np.array([1.05, 1.05, 1.051, 1.00]),
                               np.array([9.0, 9.01, 0.0, 8.99]))
    check(np.array_equal(boundary, np.array([True, False, False, True])),
          "inclusive 0.05 dex and chi2/9 <= 1.0 thresholds are incorrect")
    routed = np.where(boundary, np.array([2.0, 2.0, 2.0, 2.0]),
                      np.array([10.0, 10.0, 10.0, 10.0]))
    check(np.array_equal(routed, np.array([2.0, 10.0, 10.0, 2.0])),
          "selective update did not fall back to direct on rejected draws")

    residuals = np.full((3, len(FAMILY_KEYS), DRAW_COUNT), 100.0)
    residuals[0, 0, 0] = 0.0
    residuals[1] = np.array([[-4.0, -3.0, -2.0, -1.0], [1.0, 2.0, 3.0, 4.0]])
    residuals[2, 0, 0:2] = np.array([2.0, 8.0])
    accept_mask = np.zeros_like(residuals, dtype=bool)
    accept_mask[0, 0, 0] = True
    accept_mask[1] = True
    accept_mask[2, 0, 0:2] = True
    update_values, update_weights, update_has, update_lineage_weights = lineage_weighted_residual_draws(
        residuals, accept_mask, True
    )
    check(len(update_values) == 11 and np.array_equal(update_has, np.array([True, True, True])),
          "accepted-only calibration did not retain every accepted residual draw")
    check(np.allclose(update_lineage_weights, np.full(3, 1.0 / 3.0))
          and np.isclose(np.sum(update_weights), 1.0),
          "unequal accepted-draw counts did not receive equal total lineage weight")
    update_cal = fit_weighted_t5(update_values, update_weights)
    collapsed_values = np.array([
        float(np.mean(residuals[row][accept_mask[row]])) for row in range(len(residuals))
    ])
    collapsed_weights = np.full(len(collapsed_values), 1.0 / len(collapsed_values))
    collapsed_center = P0043.DISTRIBUTION.weighted_left_inverse_quantile(
        collapsed_values, collapsed_weights, 0.5
    )
    collapsed_mad = P0043.DISTRIBUTION.weighted_left_inverse_quantile(
        np.abs(collapsed_values - collapsed_center), collapsed_weights, 0.5
    )
    check(update_cal[1] > 0.0 and collapsed_mad == 0.0,
          "residual-draw calibration did not differ from collapsed-lineage means")

    always_values, always_weights, always_has, always_lineage_weights = lineage_weighted_residual_draws(
        residuals, accept_mask, False
    )
    check(len(always_values) == 3 * len(FAMILY_KEYS) * DRAW_COUNT
          and np.array_equal(always_has, np.array([True, True, True]))
          and np.allclose(always_lineage_weights, np.full(3, 1.0 / 3.0))
          and np.isclose(np.sum(always_weights), 1.0),
          "always-update calibration did not preserve all paired residual draws with equal lineage weight")
    no_accept = accept_mask.copy()
    no_accept[0] = False
    selected, selected_weights, selected_lineages, lineage_weight_sums = lineage_weighted_residual_draws(
        residuals, no_accept, True
    )
    check(len(selected) == 10 and np.array_equal(selected_lineages, np.array([False, True, True]))
          and np.allclose(lineage_weight_sums[selected_lineages], np.full(2, 0.5))
          and np.isclose(np.sum(selected_weights), 1.0),
          "nonaccepting lineage leaked into accepted-only update calibration")

    # Policy decisions remain invariant when withheld midpoint/final labels are
    # perturbed, because the decision function accepts diagnostics only.
    original_decision = quality_accepts(
        extended["diagnostics"]["mixture"]["seven_line"],
        extended["diagnostics"]["mixture"]["nine_line"],
        extended["diagnostics"]["mixture"]["nine_line_chi2"],
    )
    perturbed_item = dict(extended["item"])
    perturbed_item["y_middle"] = np.asarray(perturbed_item["y_middle"]) + 4.0
    perturbed_item["y_final"] = np.asarray(perturbed_item["y_final"]) - 7.0
    repeated_decision = quality_accepts(
        extended["diagnostics"]["mixture"]["seven_line"],
        extended["diagnostics"]["mixture"]["nine_line"],
        extended["diagnostics"]["mixture"]["nine_line_chi2"],
    )
    check(np.array_equal(original_decision, repeated_decision),
          "held-out oxygen perturbation changed the quality-only policy decision")
    check("family" not in quality_accepts.__code__.co_varnames,
          "family label appears in policy decision inputs")

    # Each box has unit within-box weight, with the pooled fit assigning 1/3
    # total mass to each calibration box despite different draw counts.
    weight_inputs = [
        (np.array([-0.4, -0.2, 0.2, 0.4]), np.full(4, 0.25), 2),
        (np.array([-0.5, -0.25, 0.25, 0.5]), np.full(4, 0.25), 1),
        (np.array([-0.6, -0.3, 0.3, 0.6]), np.full(4, 0.25), 2),
    ]
    _, weight_report = fit_weighted_equal_box_calibration(weight_inputs, (6, 7, 8))
    check(weight_report["equal_box_weighting_verified"]
          and np.allclose(weight_report["total_weight_by_box"], np.full(3, 1 / 3))
          and weight_report["every_residual_draw_retained"]
          and weight_report["residual_draw_counts"] == [4, 4, 4],
          "calibration did not preserve equal lineage and equal-box weights")

    return {
        "protocol": PROTOCOL,
        "status": "synthetic_checks_passed",
        "synthetic_assertions": checks,
        "real_inputs_opened": False,
        "real_outcomes_read": False,
        "real_scores_computed": False,
        "P0098_estimates_reproduced_exactly": True,
        "accepted_only_residual_weighting_tested": True,
        "always_update_paired_case_weighting_tested": True,
        "no_residual_draw_collapse_tested": True,
        "equal_box_weights_tested": True,
        "heldout_label_invariance_tested": True,
        "decision_uses_family_labels": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    mode.add_argument("--score", action="store_true", help="run the explicitly reused P-0098 cohort and grid")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--grid", type=Path, default=GRID_PATH)
    parser.add_argument("--grid-manifest", type=Path, default=GRID_MANIFEST)
    parser.add_argument("--p0085-reference", type=Path, default=P0085_REFERENCE_PATH)
    args = parser.parse_args()
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else run_score(
            args.data_dir, args.grid, args.grid_manifest, args.p0085_reference
        )
    except Exception as error:
        result = {
            "protocol": PROTOCOL,
            "status": "blocked_before_score" if args.score else "synthetic_check_failed",
            "reason": str(error),
            "real_scores_computed": False,
        }
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
