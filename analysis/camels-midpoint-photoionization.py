#!/usr/bin/env python3
"""P-0098 synthetic photoionization sensitivity for a CAMELS midpoint update.

The default validation path uses an in-memory analytic H II grid and synthetic
CAMELS worldlines. ``--score`` is the separate, explicit path that reuses the
P-0085 archive cohort and the pinned P-0088 grid.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from collections import Counter
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
GRID_PATH = ROOT / ".git" / "asap-session-inputs" / "nebula-bayes-hii-grid.fits.gz"
GRID_MANIFEST = ROOT / "research" / "nebula-bayes-hii-input-hashes.json"
P0085_DATA_DIR = INPUT_DIR
P0085_REFERENCE_PATH = ROOT / "results" / "camels-midpoint-worldline-update.json"

PROTOCOL = "P-0098"
RNG_SEED = 98089
DRAW_COUNT = 4
MIN_NATIVE_CHOICES = 4
MIN_RETAINED_PER_BOX = 30
MIN_GAIN_NATS = 0.01
MIN_WINS = 2
MIX_FACTORS = (0.65, 1.35)
MIX_WEIGHTS = (0.5, 0.5)
ROLE_STREAM_CODE = {"training": 1, "calibration": 2, "evaluation": 3}
FAMILY_KEYS = ("single_zone", "mixture")
METHOD_KEYS = ("seven_line", "nine_line")
ARM_DIRECT = "direct_early_to_final"
ARM_MIDPOINT = "midpoint_oxygen_only"


def load_neighbor(module_name: str, file_name: str):
    source = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


# Keep the frozen observation operator and P-0085/P-0091 archive/calibration
# implementations authoritative. Importing the helpers verifies only their
# source pins; no archive rows or H II model flux arrays are read here.
P0088 = load_neighbor("asap_p0098_p0088_helpers", "nebular-oxygen-observation-operator.py")
P0091 = load_neighbor("asap_p0098_p0091_helpers", "camels-midpoint-oxygen-noise.py")
P0085 = P0091.P0085
P0058 = P0091.P0058
P0043 = P0091.P0043
TNG_TRAIN_BOXES = P0091.TNG_TRAIN_BOXES
ASTRID_CAL_BOXES = P0091.ASTRID_CAL_BOXES
ASTRID_EVAL_BOXES = P0091.ASTRID_EVAL_BOXES


def interpolation_spec(native_oh: np.ndarray, abundance: float) -> tuple[int, int, float] | None:
    """Return the native bracketing nodes and log-flux interpolation fraction."""
    axis = np.asarray(native_oh, dtype=float)
    value = float(abundance)
    if axis.ndim != 1 or len(axis) < 2 or np.any(~np.isfinite(axis)) or np.any(np.diff(axis) <= 0.0):
        raise ValueError("native O/H axis must be finite and strictly increasing")
    if not math.isfinite(value) or value < axis[0] - 1e-12 or value > axis[-1] + 1e-12:
        return None
    value = min(max(value, float(axis[0])), float(axis[-1]))
    right = int(np.searchsorted(axis, value, side="left"))
    if right < len(axis) and math.isclose(value, float(axis[right]), rel_tol=0.0, abs_tol=1e-12):
        return right, right, 0.0
    if right <= 0 or right >= len(axis):
        return None
    lower = right - 1
    fraction = float((value - axis[lower]) / (axis[right] - axis[lower]))
    if not (0.0 < fraction < 1.0):
        raise ValueError("native O/H interpolation fraction is outside its adjacent interval")
    return lower, right, fraction


def interpolation_choices(grid: dict[str, Any], abundance: float) -> dict[str, Any] | None:
    """Find physical native U,P pairs valid at both required O/H nodes."""
    spec = interpolation_spec(np.asarray(grid["oh"], dtype=float), abundance)
    if spec is None:
        return None
    low, high, fraction = spec
    flux = np.asarray(grid["flux"], dtype=float)
    if flux.ndim != 4 or flux.shape[0] != len(grid["oh"]):
        raise ValueError("native flux tensor does not align with the O/H axis")
    valid_low = np.all(np.isfinite(flux[low]) & (flux[low] > 0.0), axis=-1)
    valid_high = np.all(np.isfinite(flux[high]) & (flux[high] > 0.0), axis=-1)
    choices = np.argwhere(valid_low & valid_high)
    return {
        "lower_index": int(low),
        "upper_index": int(high),
        "fraction": float(fraction),
        "choices": choices,
        "choice_count": int(len(choices)),
    }


def midpoint_support(grid: dict[str, Any], midpoint_oh: float) -> dict[str, Any]:
    """Check every interpolation needed by one paired P-0098 lineage."""
    x = float(midpoint_oh)
    component_oh = (x + math.log10(MIX_FACTORS[0]), x + math.log10(MIX_FACTORS[1]))
    single = interpolation_choices(grid, x)
    components = tuple(interpolation_choices(grid, value) for value in component_oh)
    supports = (single, *components)
    if any(value is None for value in supports):
        return {
            "supported": False,
            "reason": "native_oh_range_no_extrapolation",
            "midpoint_oh": x,
            "component_oh": [float(value) for value in component_oh],
            "choice_counts": [None if value is None else int(value["choice_count"]) for value in supports],
        }
    counts = [int(value["choice_count"]) for value in supports if value is not None]
    if any(count < MIN_NATIVE_CHOICES for count in counts):
        return {
            "supported": False,
            "reason": "fewer_than_four_valid_native_u_p_choices",
            "midpoint_oh": x,
            "component_oh": [float(value) for value in component_oh],
            "choice_counts": counts,
        }
    return {
        "supported": True,
        "reason": None,
        "midpoint_oh": x,
        "component_oh": [float(value) for value in component_oh],
        "single": single,
        "component_low": components[0],
        "component_high": components[1],
        "choice_counts": counts,
    }


def interpolate_native_log_flux(grid: dict[str, Any], support: dict[str, Any], coord: np.ndarray) -> np.ndarray:
    low = int(support["lower_index"])
    high = int(support["upper_index"])
    ui, pi = (int(value) for value in coord)
    flux = np.asarray(grid["flux"], dtype=float)
    lower_flux = np.asarray(flux[low, ui, pi], dtype=float)
    upper_flux = np.asarray(flux[high, ui, pi], dtype=float)
    if (np.any(~np.isfinite(lower_flux)) or np.any(lower_flux <= 0.0)
            or np.any(~np.isfinite(upper_flux)) or np.any(upper_flux <= 0.0)):
        raise ValueError("invalid adjacent native spectrum cannot be imputed")
    fraction = float(support["fraction"])
    return (1.0 - fraction) * np.log10(lower_flux) + fraction * np.log10(upper_flux)


def generate_paired_draw(
    grid: dict[str, Any], support: dict[str, Any], rng: np.random.Generator
) -> dict[str, Any]:
    """Generate paired single/mixture spectra with shared nuisance and noise."""
    if not support.get("supported"):
        raise ValueError("cannot generate a lineage without full native support")
    single_support = support["single"]
    low_support = support["component_low"]
    high_support = support["component_high"]
    single_coord = single_support["choices"][int(rng.integers(single_support["choice_count"]))]
    low_coord = low_support["choices"][int(rng.integers(low_support["choice_count"]))]
    high_coord = high_support["choices"][int(rng.integers(high_support["choice_count"]))]

    single_log = interpolate_native_log_flux(grid, single_support, single_coord)
    single_log -= single_log[0]
    low_log = interpolate_native_log_flux(grid, low_support, low_coord)
    high_log = interpolate_native_log_flux(grid, high_support, high_coord)
    mixture_log = P0088.mix_hbeta_normalized(low_log, high_log, MIX_WEIGHTS)

    ebv = float(P0088.EBV_VALUES[int(rng.integers(len(P0088.EBV_VALUES)))])
    nii_shift = float(P0088.NII_SHIFTS_DEX[int(rng.integers(len(P0088.NII_SHIFTS_DEX)))])
    noise = rng.normal(0.0, P0088.NOISE_SIGMA_DEX, size=len(P0088.LINE_COLUMNS))
    single_noiseless = P0088.forward_attenuation(single_log, ebv, nii_shift)
    mixture_noiseless = P0088.forward_attenuation(mixture_log, ebv, nii_shift)
    single_observed = single_noiseless + noise
    mixture_observed = mixture_noiseless + noise
    return {
        "true_oh": float(support["midpoint_oh"]),
        "component_oh": [float(value) for value in support["component_oh"]],
        "single_observed": single_observed,
        "mixture_observed": mixture_observed,
        "single_noiseless": single_noiseless,
        "mixture_noiseless": mixture_noiseless,
        "ebv": ebv,
        "nii_shift_dex": nii_shift,
        "noise": noise,
        "single_native_choice": [int(value) for value in single_coord],
        "mixture_component_native_choices": [
            [int(value) for value in low_coord], [int(value) for value in high_coord]
        ],
    }


def estimate_observation(observed: np.ndarray, candidates: dict[str, Any]) -> dict[str, float]:
    """Use the P-0088 point-estimator rule on one shared noisy spectrum."""
    spectrum = np.asarray(observed, dtype=float)
    if spectrum.shape != (len(P0088.LINE_COLUMNS),) or np.any(~np.isfinite(spectrum)):
        raise ValueError("one finite nine-line observation is required")
    seven = float(P0088.profiled_fit_one(spectrum, candidates, "B")["point_oh"])
    nine = float(P0088.profiled_fit_one(spectrum, candidates, "C")["point_oh"])
    if not math.isfinite(seven) or not math.isfinite(nine):
        raise ValueError("seven-line or nine-line estimator has no finite point")
    return {"seven_line": seven, "nine_line": nine}


def role_rng(role: str, box: int) -> np.random.Generator:
    if role not in ROLE_STREAM_CODE:
        raise ValueError(f"unknown P-0098 random-stream role {role!r}")
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([
        RNG_SEED, ROLE_STREAM_CODE[role], int(box),
    ])))


def select_supported_rows(item: dict[str, Any], grid: dict[str, Any]) -> tuple[list[int], Counter[str]]:
    y = np.asarray(item["y_middle"], dtype=float)
    if y.ndim != 1 or np.any(~np.isfinite(y)):
        raise ValueError("P-0085 midpoint O/H values must be finite before line generation")
    keep: list[int] = []
    exclusions: Counter[str] = Counter()
    for row, abundance in enumerate(y):
        support = midpoint_support(grid, float(abundance))
        if support["supported"]:
            keep.append(row)
        else:
            exclusions[str(support["reason"])] += 1
    return keep, exclusions


def slice_lineage_item(item: dict[str, Any], rows: list[int]) -> dict[str, Any]:
    output = dict(item)
    indices = np.asarray(rows, dtype=int)
    for key in ("x_early", "x_middle", "y_middle", "y_final", "lineage_rows"):
        value = np.asarray(item[key])
        output[key] = value[indices].copy()
    return output


def simulate_box(
    item: dict[str, Any], grid: dict[str, Any], candidates: dict[str, Any]
) -> dict[str, Any]:
    """Retain one common lineage set for all paired cases, draws and fits."""
    role = str(item["role"])
    box = int(item["box"])
    supported_rows, exclusions = select_supported_rows(item, grid)
    if len(candidates.get("log_flux", ())) == 0:
        raise ValueError("P-0088 fit bank has no valid all-nine-line candidate model")
    rng = role_rng(role, box)
    kept_rows: list[int] = []
    estimates_by_family = {
        family: {method: [] for method in METHOD_KEYS} for family in FAMILY_KEYS
    }
    fit_failed = 0
    for row in supported_rows:
        support = midpoint_support(grid, float(item["y_middle"][row]))
        row_estimates = {
            family: {method: [] for method in METHOD_KEYS} for family in FAMILY_KEYS
        }
        failed = False
        for _draw in range(DRAW_COUNT):
            paired = generate_paired_draw(grid, support, rng)
            for family, observed_key in (
                ("single_zone", "single_observed"), ("mixture", "mixture_observed")
            ):
                try:
                    estimates = estimate_observation(paired[observed_key], candidates)
                except (ValueError, FloatingPointError, RuntimeError):
                    failed = True
                    break
                for method in METHOD_KEYS:
                    row_estimates[family][method].append(estimates[method])
            if failed:
                break
        if failed or any(
            len(row_estimates[family][method]) != DRAW_COUNT
            for family in FAMILY_KEYS for method in METHOD_KEYS
        ):
            fit_failed += 1
            continue
        kept_rows.append(row)
        for family in FAMILY_KEYS:
            for method in METHOD_KEYS:
                estimates_by_family[family][method].append(row_estimates[family][method])

    filtered_item = slice_lineage_item(item, kept_rows)
    estimates = {
        family: {
            method: np.asarray(estimates_by_family[family][method], dtype=float).reshape((-1, DRAW_COUNT))
            for method in METHOD_KEYS
        }
        for family in FAMILY_KEYS
    }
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
    return {"item": filtered_item, "estimates": estimates, "retention": retention}


def simulate_role(
    items: list[dict[str, Any]], grid: dict[str, Any], candidates: dict[str, Any]
) -> list[dict[str, Any]]:
    return [simulate_box(item, grid, candidates) for item in items]


def locations_with_midpoint(
    item: dict[str, Any], midpoint_oh: np.ndarray, fits: dict[str, Any], common_tdep: dict[str, float], calendar: dict[str, Any]
) -> np.ndarray:
    updated = dict(item)
    updated["y_middle"] = np.asarray(midpoint_oh, dtype=float)
    return P0085.predictor_locations(updated, fits, common_tdep, calendar)[ARM_MIDPOINT]


def calibrate_photoionization_candidate(
    calibration: list[dict[str, Any]],
    family: str,
    method: str,
    fits: dict[str, Any],
    common_tdep: dict[str, float],
    calendar: dict[str, Any],
) -> tuple[float, float]:
    residuals_by_box = []
    for record in calibration:
        item = record["item"]
        estimates = record["estimates"][family][method]
        if estimates.shape != (len(item["y_final"]), DRAW_COUNT):
            raise ValueError("draw estimates lost alignment with common calibration lineages")
        residuals = []
        actual = np.asarray(item["y_final"], dtype=float)
        for draw in range(DRAW_COUNT):
            location = locations_with_midpoint(
                item, estimates[:, draw], fits, common_tdep, calendar
            )
            residuals.append(actual - location)
        residuals_by_box.append(np.concatenate(residuals))
    if tuple(int(row["item"]["box"]) for row in calibration) != ASTRID_CAL_BOXES:
        raise ValueError("P-0098 calibration must use Astrid CV6-8 in frozen order")
    return P0043.fit_t_model(residuals_by_box)


def metric_mean(rows: list[dict[str, float]]) -> dict[str, float]:
    if not rows:
        raise ValueError("cannot average an empty draw metric collection")
    keys = (
        "conditional_density_loss_nats_per_available_label", "mae_dex", "coverage_80", "width_80_dex"
    )
    return {key: float(np.mean([row[key] for row in rows])) for key in keys}


def direct_and_oracle_calibrations(
    calibration_items: list[dict[str, Any]],
    fits: dict[str, Any],
    common_tdep: dict[str, float],
    calendar: dict[str, Any],
) -> dict[str, tuple[float, float]]:
    # P-0085 computes the exact-midpoint O/H-only oracle and direct arm with
    # the same frozen equal-box Student-t5 recipe, on this retained cohort.
    values = P0085.fit_residual_calibrations(calibration_items, fits, common_tdep, calendar)
    return {"direct": values[ARM_DIRECT], "oracle": values[ARM_MIDPOINT]}


def score_family_method(
    calibration: list[dict[str, Any]],
    evaluation: list[dict[str, Any]],
    family: str,
    method: str,
    fits: dict[str, Any],
    common_tdep: dict[str, float],
    calendar: dict[str, Any],
    direct_calibration: tuple[float, float],
    oracle_calibration: tuple[float, float],
) -> dict[str, Any]:
    candidate_calibration = calibrate_photoionization_candidate(
        calibration, family, method, fits, common_tdep, calendar
    )
    per_box = []
    all_errors = []
    for record in evaluation:
        item = record["item"]
        actual = np.asarray(item["y_final"], dtype=float)
        estimates = record["estimates"][family][method]
        if estimates.shape != (len(actual), DRAW_COUNT):
            raise ValueError("draw estimates lost alignment with common evaluation lineages")
        candidate_draw_metrics = []
        errors = estimates - np.asarray(item["y_middle"], dtype=float)[:, None]
        all_errors.append(errors)
        for draw in range(DRAW_COUNT):
            candidate_location = locations_with_midpoint(
                item, estimates[:, draw], fits, common_tdep, calendar
            )
            candidate_draw_metrics.append(P0058.conditional_metrics(
                actual, candidate_location, candidate_calibration
            ))
        direct_location = P0085.predictor_locations(item, fits, common_tdep, calendar)[ARM_DIRECT]
        oracle_location = locations_with_midpoint(
            item, np.asarray(item["y_middle"], dtype=float), fits, common_tdep, calendar
        )
        candidate_scores = metric_mean(candidate_draw_metrics)
        direct_scores = P0058.conditional_metrics(actual, direct_location, direct_calibration)
        oracle_scores = P0058.conditional_metrics(actual, oracle_location, oracle_calibration)
        gain = float(
            direct_scores["conditional_density_loss_nats_per_available_label"]
            - candidate_scores["conditional_density_loss_nats_per_available_label"]
        )
        per_box.append({
            "cv": int(item["box"]),
            "retained_lineages": int(len(actual)),
            "candidate_scores_mean_over_four_draws_per_lineage": candidate_scores,
            "direct_early_baseline_scores": direct_scores,
            "exact_midpoint_oxygen_oracle_scores": oracle_scores,
            "gain_vs_direct_nats_per_available_label": gain,
            "wins_vs_direct": bool(gain > 0.0),
        })
    gains = [float(row["gain_vs_direct_nats_per_available_label"]) for row in per_box]
    equal_box_gain = float(np.mean(gains))
    wins = int(sum(value > 0.0 for value in gains))
    pooled_errors = np.concatenate([values.reshape(-1) for values in all_errors])
    per_box_estimation = []
    for record, values in zip(evaluation, all_errors, strict=True):
        flat = values.reshape(-1)
        per_box_estimation.append({
            "cv": int(record["item"]["box"]),
            "median_signed_oxygen_error_dex": float(np.median(flat)),
            "oxygen_mae_dex": float(np.mean(np.abs(flat))),
        })
    return {
        "family": family,
        "fit": method,
        "candidate_calibration_student_t5": {
            "location_offset_dex": float(candidate_calibration[0]),
            "scale_dex": float(candidate_calibration[1]),
        },
        "direct_calibration_student_t5": {
            "location_offset_dex": float(direct_calibration[0]),
            "scale_dex": float(direct_calibration[1]),
        },
        "exact_midpoint_oracle_calibration_student_t5": {
            "location_offset_dex": float(oracle_calibration[0]),
            "scale_dex": float(oracle_calibration[1]),
        },
        "evaluation_per_box": per_box,
        "equal_box_mean_candidate_metrics": metric_mean([
            row["candidate_scores_mean_over_four_draws_per_lineage"] for row in per_box
        ]),
        "equal_box_mean_direct_metrics": metric_mean([
            row["direct_early_baseline_scores"] for row in per_box
        ]),
        "equal_box_mean_oracle_metrics": metric_mean([
            row["exact_midpoint_oxygen_oracle_scores"] for row in per_box
        ]),
        "equal_box_gain_vs_direct_nats_per_available_label": equal_box_gain,
        "per_box_gain_vs_direct_nats_per_available_label": gains,
        "positive_gain_box_count": wins,
        "gate": {
            "minimum_equal_box_gain_nats_per_available_label": MIN_GAIN_NATS,
            "minimum_positive_boxes": MIN_WINS,
            "passed": bool(equal_box_gain >= MIN_GAIN_NATS and wins >= MIN_WINS),
        },
        "oxygen_estimation_per_box": per_box_estimation,
        "pooled_median_signed_oxygen_error_dex": float(np.median(pooled_errors)),
        "equal_box_mean_oxygen_mae_dex": float(np.mean([
            row["oxygen_mae_dex"] for row in per_box_estimation
        ])),
    }


def run_score(
    data_dir: Path = P0085_DATA_DIR,
    grid_path: Path = GRID_PATH,
    grid_manifest: Path = GRID_MANIFEST,
    p0085_reference_path: Path = P0085_REFERENCE_PATH,
) -> dict[str, Any]:
    """Explicit real-input path; not invoked by synthetic validation."""
    reference = P0091.check_reference_output(p0085_reference_path)
    grouped = P0091.load_p0085_cohort(data_dir, reference)
    fits, common_tdep = P0085.fit_tng_endpoints(grouped["training"])
    calendar = P0085.elapsed_calendar()

    P0088.verify_grid_pin(grid_path, grid_manifest)
    grid = P0088.read_native_grid(grid_path)
    prepared = P0088.build_training_fit_grid(grid)
    candidates = P0088.candidate_models(prepared)

    simulations = {
        role: simulate_role(items, grid, candidates)
        for role, items in grouped.items()
    }
    retained_report = {
        role: [record["retention"] for record in records]
        for role, records in simulations.items()
    }
    support_ok = True
    for role, required_boxes in (("calibration", ASTRID_CAL_BOXES), ("evaluation", ASTRID_EVAL_BOXES)):
        records = simulations[role]
        if tuple(int(record["item"]["box"]) for record in records) != required_boxes:
            support_ok = False
        if any(len(record["item"]["y_final"]) < MIN_RETAINED_PER_BOX for record in records):
            support_ok = False
    if not support_ok:
        return {
            "protocol": PROTOCOL,
            "status": "failed_retained_support_gate",
            "scope": "synthetic photoionization sensitivity on the explicitly reused P-0085 cohort",
            "retention": retained_report,
            "minimum_retained_lineages_per_calibration_and_evaluation_box": MIN_RETAINED_PER_BOX,
            "scores_computed": False,
            "real_data_reused_as_prior_information": True,
        }

    calibration_items = [record["item"] for record in simulations["calibration"]]
    direct_oracle_cal = direct_and_oracle_calibrations(
        calibration_items, fits, common_tdep, calendar
    )
    results: dict[str, Any] = {}
    for family in FAMILY_KEYS:
        results[family] = {}
        for method in METHOD_KEYS:
            results[family][method] = score_family_method(
                simulations["calibration"], simulations["evaluation"], family, method,
                fits, common_tdep, calendar,
                direct_oracle_cal["direct"], direct_oracle_cal["oracle"],
            )
    family_gates = {
        method: {
            family: bool(results[family][method]["gate"]["passed"])
            for family in FAMILY_KEYS
        }
        for method in METHOD_KEYS
    }
    both_families_gate = {
        method: bool(all(family_gates[method].values())) for method in METHOD_KEYS
    }
    return {
        "protocol": PROTOCOL,
        "status": "scored",
        "scope": "synthetic photoionization sensitivity on the explicitly reused P-0085 cohort; not an observed-galaxy spectrum",
        "prior_information_reused": {
            "P-0085_reference_sha256_verified": True,
            "P-0085_pinned_archive_inputs_verified": True,
            "P-0088_grid_sha256": P0088.GRID_SHA256,
            "P-0088_grid_pin_verified": True,
            "P-0085_endpoint_fits_and_model_clocks": "recomputed by the frozen P-0085 recipe on its unchanged TNG CV0-2 cohort before photoionization support filtering",
        },
        "roles": {
            "training": list(TNG_TRAIN_BOXES),
            "calibration": list(ASTRID_CAL_BOXES),
            "evaluation": list(ASTRID_EVAL_BOXES),
        },
        "generation": {
            "seed": RNG_SEED,
            "generator": "NumPy PCG64 with SeedSequence([98089, role_stream_code, CV_box])",
            "role_stream_codes": ROLE_STREAM_CODE,
            "draws_per_lineage": DRAW_COUNT,
            "shared_across_single_and_mixture_pair": ["E(B-V)", "[NII]6583 shift", "nine-line noise vector"],
            "shared_across_seven_and_nine_line_fit": "one generated noisy spectrum per case and draw",
            "mixture": "equal-Hbeta linear flux mixture at O/H factors 0.65 and 1.35; components choose independent valid native U,P pairs",
            "native_generation": "linear interpolation of log flux between adjacent native O/H nodes; no extrapolation or invalid-spectrum imputation",
            "minimum_valid_native_u_p_choices_per_interpolation": MIN_NATIVE_CHOICES,
            "native_u_p_choices_uniformly_sampled": True,
            "mass_weighting_caveat": "no forced equality of native gas mass weighting and nebular Hbeta flux weighting",
            "paired_scale_assumption": "synthetic gas midpoint abundance is the Hbeta-weighted abundance of its paired nebular cases",
        },
        "retention": retained_report,
        "minimum_retained_lineages_per_calibration_and_evaluation_box": MIN_RETAINED_PER_BOX,
        "candidate_and_reference_results": results,
        "both_single_zone_and_mixture_families_pass": both_families_gate,
        "both_case_families_pass_for_both_seven_and_nine_line_fits": bool(all(both_families_gate.values())),
        "model_clocks_and_endpoint_fits_held_fixed": True,
        "heldout_final_labels_used_only_for_calibration_and_evaluation": True,
        "independent_observational_replication": False,
    }


def synthetic_item(box: int, role: str, y_middle: tuple[float, ...]) -> dict[str, Any]:
    n = len(y_middle)
    x_early = np.zeros((n, 4), dtype=float)
    x_early[:, 0] = np.linspace(0.2, 1.0, n)
    x_early[:, 1] = np.linspace(-0.4, 0.35, n) ** 3
    x_early[:, 2] = np.asarray(y_middle, dtype=float) - 0.12
    x_early[:, 3] = -0.3
    x_middle = x_early.copy()
    x_middle[:, 0] += 0.04
    x_middle[:, 1] += 0.03
    x_middle[:, 2] = np.asarray(y_middle, dtype=float)
    y_final = np.asarray(y_middle, dtype=float) + 0.06 + np.linspace(-0.02, 0.02, n)
    return {
        "family": "IllustrisTNG" if role == "training" else "Astrid",
        "box": int(box),
        "role": role,
        "x_early": x_early,
        "x_middle": x_middle,
        "y_middle": np.asarray(y_middle, dtype=float),
        "y_final": y_final,
        "lineage_rows": np.column_stack((np.arange(n), np.arange(n) + n, np.arange(n) + 2 * n)),
    }


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    x = 8.42
    conserved = P0088.mix_linear_oxygen(
        x + math.log10(MIX_FACTORS[0]), x + math.log10(MIX_FACTORS[1]), MIX_WEIGHTS
    )
    check(abs(conserved - x) <= 1e-12, "equal-Hbeta components do not conserve linear O/H")
    check(DRAW_COUNT == 4 and MIN_NATIVE_CHOICES == 4,
          "frozen P-0098 draw or native-support count changed")
    check(tuple(TNG_TRAIN_BOXES) == (0, 1, 2)
          and tuple(ASTRID_CAL_BOXES) == (6, 7, 8)
          and tuple(ASTRID_EVAL_BOXES) == (9, 10, 11),
          "P-0085 role split changed in P-0098")

    grid = P0088.synthetic_grid()
    prepared = P0088.build_training_fit_grid(grid)
    candidates = P0088.candidate_models(prepared)
    support = midpoint_support(grid, x)
    check(support["supported"] and all(value >= MIN_NATIVE_CHOICES for value in support["choice_counts"]),
          "synthetic valid native interpolation support was rejected")
    for key in ("single", "component_low", "component_high"):
        interpolated = interpolate_native_log_flux(grid, support[key], support[key]["choices"][0])
        check(interpolated.shape == (len(P0088.LINE_COLUMNS),) and np.isfinite(interpolated).all(),
              "synthetic adjacent-node log-flux interpolation is invalid")

    rng_a = role_rng("calibration", 6)
    rng_b = role_rng("calibration", 6)
    pair = generate_paired_draw(grid, support, rng_a)
    same_pair = generate_paired_draw(grid, support, rng_b)
    check(np.array_equal(pair["noise"], same_pair["noise"])
          and pair["ebv"] == same_pair["ebv"]
          and pair["nii_shift_dex"] == same_pair["nii_shift_dex"],
          "role/box PCG64 stream is not reproducible")
    check(np.allclose(pair["single_observed"] - pair["single_noiseless"], pair["noise"], rtol=0.0, atol=1e-15)
          and np.allclose(pair["mixture_observed"] - pair["mixture_noiseless"], pair["noise"], rtol=0.0, atol=1e-15),
          "single and mixture pair did not share the exact same noise vector")
    check(any(np.array_equal(pair["single_native_choice"], value) for value in support["single"]["choices"])
          and all(any(np.array_equal(choice, value) for value in native["choices"])
                  for choice, native in zip(pair["mixture_component_native_choices"],
                                            (support["component_low"], support["component_high"]), strict=True)),
          "generated U,P coordinates are not independently drawn from each component's valid support")
    check(np.isfinite(pair["single_observed"]).all() and np.isfinite(pair["mixture_observed"]).all(),
          "synthetic pair contains a nonfinite line")
    single_estimate = estimate_observation(pair["single_observed"], candidates)
    mixture_estimate = estimate_observation(pair["mixture_observed"], candidates)
    check(set(single_estimate) == set(METHOD_KEYS) and set(mixture_estimate) == set(METHOD_KEYS)
          and np.isfinite(list(single_estimate.values())).all()
          and np.isfinite(list(mixture_estimate.values())).all(),
          "shared spectra did not produce both finite seven/nine-line estimates")

    invalid_grid = {**grid, "flux": np.asarray(grid["flux"]).copy()}
    invalid_grid["flux"][0, :, :, :] = np.nan
    edge_support = midpoint_support(invalid_grid, 8.20)
    check(not edge_support["supported"] and edge_support["reason"] == "fewer_than_four_valid_native_u_p_choices",
          "invalid adjacent spectra were imputed or passed the four-choice support gate")
    no_extrapolation = midpoint_support(grid, float(grid["oh"][0]) - 0.01)
    check(not no_extrapolation["supported"] and no_extrapolation["reason"] == "native_oh_range_no_extrapolation",
          "out-of-range abundance was extrapolated")

    mixed_item = synthetic_item(6, "calibration", (x, float(grid["oh"][0])))
    simulated = simulate_box(mixed_item, grid, candidates)
    check(simulated["retention"]["input_lineages"] == 2
          and simulated["retention"]["retained_common_lineages"] == 1
          and simulated["retention"]["excluded_lineages"] == 1,
          "support exclusions did not remove the same lineage from every arm")
    check(all(values.shape == (1, DRAW_COUNT)
              for family in FAMILY_KEYS for values in simulated["estimates"][family].values()),
          "common cohort did not retain four paired draws for every fit arm")

    synthetic_training = [synthetic_item(box, "training", tuple(np.linspace(8.15, 8.48, 36)))
                          for box in TNG_TRAIN_BOXES]
    fit_items, common_tdep = P0085.fit_tng_endpoints(synthetic_training)
    calendar = P0085.elapsed_calendar()
    oracle_item = synthetic_item(9, "evaluation", tuple(np.linspace(8.2, 8.5, 36)))
    exact_locations = P0085.predictor_locations(oracle_item, fit_items, common_tdep, calendar)
    zero_error_item = dict(oracle_item)
    zero_error_item["y_middle"] = np.asarray(oracle_item["y_middle"], dtype=float).copy()
    zero_error_locations = P0085.predictor_locations(zero_error_item, fit_items, common_tdep, calendar)
    check(np.array_equal(exact_locations[ARM_MIDPOINT], zero_error_locations[ARM_MIDPOINT]),
          "zero-error observed midpoint does not reproduce the P-0085 O/H-only arm")
    check(np.array_equal(exact_locations[ARM_DIRECT], zero_error_locations[ARM_DIRECT]),
          "midpoint replacement changed the fixed direct early forecast")

    return {
        "protocol": PROTOCOL,
        "status": "synthetic_checks_passed",
        "synthetic_assertions": checks,
        "real_inputs_opened": False,
        "real_outcomes_read": False,
        "real_scores_computed": False,
        "synthetic_grid_only": True,
        "synthetic_camels_worldlines_only": True,
        "tested_retained_synthetic_lineages": int(simulated["retention"]["retained_common_lineages"]),
        "tested_support_exclusions": simulated["retention"]["exclusion_reasons"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    mode.add_argument("--score", action="store_true", help="explicitly run the pinned prior cohort and grid")
    parser.add_argument("--data-dir", type=Path, default=P0085_DATA_DIR)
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
