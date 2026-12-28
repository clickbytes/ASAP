#!/usr/bin/env python3
"""P-0070 synthetic measurement-error sensitivity for matched-aperture forecasts.

Default invocation uses synthetic fixtures only.  ``--score`` is the explicit
post-freeze path for TNG CV0-2 training, Astrid CV6-8 calibration, and fresh
Astrid CV3-5 evaluation.  It reuses the P-0065 matched-aperture source-row
alignment and mask, plus P-0058 endpoint, relaxation, and Student-t5 rules.

Only the five declared departure measurements are perturbed: log stellar mass,
log global SFR, initial O/H, log matched-aperture gas mass, and log
matched-aperture SFR.  P-0043's log global gas-to-stellar-mass-ratio column is
kept as supplied because it is not one of the five declared noisy inputs.
Errors affect predictor inputs only.  Labels and eligibility are never
perturbed or recomputed.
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
from typing import Any, Iterable

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
import scipy


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
TNG_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
ASTRID_MANIFEST = ROOT / "research" / "camels-astrid-observation-noise-hashes.json"
DEFAULT_OUTPUT = ROOT / "results" / "camels-observation-noise.json"
TNG_BOXES = (0, 1, 2)
CALIBRATION_BOXES = (6, 7, 8)
EVALUATION_BOXES = (3, 4, 5)
HORIZONS = (24, 29)
REPETITIONS = 32
BASE_SEED = 706600
PHASE_OFFSETS = {"calibration": 1_000_000, "evaluation": 2_000_000}
BOX_SEED_MULTIPLIER = 10_000
HORIZON_SEED_MULTIPLIER = 100
MEASUREMENT_INPUTS = (
    "log_stellar_mass",
    "log_global_sfr",
    "initial_oxygen_abundance",
    "log_matched_aperture_gas_mass",
    "log_matched_aperture_sfr",
)
MODERATE_SIGMAS_DEX = (0.10, 0.15, 0.08, 0.20, 0.15)
ERROR_REGIMES = {
    "zero_error": (0.0, 0.0, 0.0, 0.0, 0.0),
    "moderate_error": MODERATE_SIGMAS_DEX,
    "half_initial_oxygen_error": (0.10, 0.15, 0.04, 0.20, 0.15),
    "half_aperture_errors": (0.10, 0.15, 0.08, 0.10, 0.075),
}
MODEL_NAMES = (
    "persistence",
    "global_common_tdep_relaxation",
    "aperture_individual_tdep_relaxation",
)
APERTURE_MODEL = "aperture_individual_tdep_relaxation"
GATE_REFERENCES = ("persistence", "global_common_tdep_relaxation")
MIN_GAIN_NATS = 0.01


def load_neighbor(module_name: str, file_name: str):
    source = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0065 = load_neighbor("asap_p0070_p0065_helpers", "camels-aperture-relaxation.py")
P0058 = P0065.P0058
CAMELS = P0065.CAMELS
P0043 = P0058.P0043


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def input_specs(data_dir: Path, tng_manifest: Path,
                astrid_manifest: Path, *, evaluation_boxes=EVALUATION_BOXES) -> list[dict[str, Any]]:
    tng_names = tuple(f"camels-tng-cv{box}-tree.hdf5" for box in TNG_BOXES)
    astrid_boxes = (*evaluation_boxes, *CALIBRATION_BOXES)
    astrid_names = tuple(f"camels-astrid-cv{box}-tree.hdf5" for box in astrid_boxes)
    tng_hashes = CAMELS.read_required_hashes(tng_manifest, tng_names)
    astrid_hashes = CAMELS.read_required_hashes(astrid_manifest, astrid_names)
    result = []
    for box, name in zip(TNG_BOXES, tng_names):
        result.append({"family": "IllustrisTNG", "box": box, "name": name,
                       "path": data_dir / name, "hash": tng_hashes[name], "snapshots": 34})
    for box, name in zip(astrid_boxes, astrid_names):
        result.append({"family": "Astrid", "box": box, "name": name,
                       "path": data_dir / name, "hash": astrid_hashes[name],
                       "snapshots": P0058.ASTRID_SNAPSHOT_COUNT})
    return result


def load_cases(data_dir: Path, tng_manifest: Path,
               astrid_manifest: Path, *, evaluation_boxes=EVALUATION_BOXES
               ) -> tuple[dict[int, dict[str, list[dict[str, Any]]]], dict[str, Any]]:
    """Use P-0065 alignment/mask helpers with the P-0070 fresh box split."""
    specs = input_specs(data_dir, tng_manifest, astrid_manifest, evaluation_boxes=evaluation_boxes)
    for item in specs:
        actual = sha256_file(item["path"])
        if actual != item["hash"]:
            raise ValueError(f"{item['name']} input SHA-256 mismatch")
        item["sha256"] = actual
        item["schema"] = P0065.inspect_schema(item["path"], item["family"], item["snapshots"])

    grouped = {horizon: {"training": [], "calibration": [], "evaluation": []}
               for horizon in HORIZONS}
    for item in specs:
        arrays, _digest, _schema = CAMELS.load_checked_tree(
            item["path"], item["hash"], item["family"], item["snapshots"])
        with CAMELS.h5py.File(item["path"], "r") as data:
            native_ids = data["SubhaloID"][:]
            descendants = data["DescendantID"][:]
        if item["family"] == "IllustrisTNG":
            phase = "training"
            target_snapshot = P0058.TNG_TARGET
            departure_map = {horizon: horizon for horizon in HORIZONS}
        else:
            phase = "calibration" if item["box"] in CALIBRATION_BOXES else "evaluation"
            target_snapshot = P0058.ASTRID_TARGET
            departure_map = P0058.ASTRID_DEPARTURES
        for horizon in HORIZONS:
            departure = departure_map[horizon]
            base_case = P0065.AVAILABILITY.prepare(
                arrays, descendants, departure, target_snapshot=target_snapshot, include_oxygen=True)
            aperture_rows, _independent_features = P0065.independently_selected_departure_rows(
                arrays, departure)
            with CAMELS.h5py.File(item["path"], "r") as data:
                if aperture_rows.size:
                    selected_mass = data["SubhaloMassInRadType"][aperture_rows, :]
                    aperture_gas = np.asarray(selected_mass[:, 0], dtype=float)
                    aperture_sfr = np.asarray(data["SubhaloSFRinRad"][aperture_rows], dtype=float)
                else:
                    aperture_gas = np.empty(0, dtype=float)
                    aperture_sfr = np.empty(0, dtype=float)
            aligned = P0065.align_native_apertures(
                base_case, arrays, native_ids, aperture_rows, aperture_gas, aperture_sfr, departure)
            aligned.update({"box": int(item["box"]), "family": item["family"],
                            "source_sha256": item["sha256"]})
            grouped[horizon][phase].append(aligned)
        del arrays, descendants, native_ids
    metadata = {
        "verified_inputs": [
            {"family": item["family"], "cv": int(item["box"]), "sha256": item["sha256"],
             "schema": item["schema"]}
            for item in specs
        ],
        "training_boxes": list(TNG_BOXES),
        "calibration_boxes": list(CALIBRATION_BOXES),
        "evaluation_boxes": list(evaluation_boxes),
        "tng_manifest_sha256": sha256_file(tng_manifest),
        "astrid_manifest_sha256": sha256_file(astrid_manifest),
        "code_provenance": {
            "implementation": {"path": Path(__file__).name, "sha256": sha256_file(Path(__file__))},
            "protocol": {"path": "protocols/P-0070.md",
                         "sha256": sha256_file(ROOT / "protocols" / "P-0070.md")},
            "helpers": [
                {"path": Path(module.__file__).name, "sha256": sha256_file(Path(module.__file__))}
                for module in (P0065, P0058, P0043)
            ],
        },
        "software": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "h5py": getattr(CAMELS.h5py, "__version__", "unknown"),
        },
    }
    return grouped, metadata


def validate_split_items(horizon_items: dict[str, list[dict[str, Any]]], *,
                         evaluation_boxes=EVALUATION_BOXES) -> dict[str, dict[str, int]]:
    if len(horizon_items["training"]) != 3 or len(horizon_items["calibration"]) != 3 or len(horizon_items["evaluation"]) != 3:
        raise ValueError("P-0070 requires three boxes in each split")
    support = {}
    for phase in ("training", "calibration", "evaluation"):
        expected = {"training": TNG_BOXES, "calibration": CALIBRATION_BOXES,
                    "evaluation": evaluation_boxes}[phase]
        observed = tuple(int(item["box"]) for item in horizon_items[phase])
        if set(observed) != set(expected) or len(observed) != len(set(observed)):
            raise ValueError(f"{phase} boxes do not match the frozen P-0070 split")
        phase_counts = {}
        for item in horizon_items[phase]:
            case = item["case"]
            P0058.validate_case_alignment(case, f"P-0070 {phase} CV{item['box']}")
            x, labels, counts, _strata, oxygen = case
            if len(x) != len(item["aperture_gas_code"]) or len(x) != len(item["aperture_sfr_msun_per_year"]):
                raise ValueError("P-0065 common mask no longer aligns features and aperture inputs")
            if phase != "training":
                if not P0043.validate_case(case) or int(np.sum(labels)) < P0058.MIN_SCORED_PER_CAL_OR_EVAL_BOX:
                    raise ValueError(f"Astrid CV{item['box']} has fewer than 30 common-mask available labels or failed lineage")
            phase_counts[str(item["box"])] = {
                "eligible_common_mask": int(len(labels)),
                "available_common_mask": int(np.sum(labels)),
                "forward_only": int(counts.get("main_forward_only", 0)),
                "reverse_only": int(counts.get("main_reverse_only", 0)),
                "reverse_duplicate_sources": int(counts.get("reverse_duplicate_sources", 0)),
                "aperture_mask": item["aperture_mask_counts"],
            }
        support[phase] = phase_counts
    if set(TNG_BOXES) & set(CALIBRATION_BOXES) or set(TNG_BOXES) & set(EVALUATION_BOXES) or set(CALIBRATION_BOXES) & set(EVALUATION_BOXES):
        raise ValueError("P-0070 training, calibration, and evaluation box sets overlap")
    return support


def fit_training_state(horizon: int, training_items: list[dict[str, Any]]) -> dict[str, Any]:
    cases = [item["case"] for item in training_items]
    fitted, training_x, training_y, common_global_t_dep = P0058.fit_tng_models(cases)
    aperture_parts = []
    for item in training_items:
        _x, labels, _counts, _strata, _oxygen = item["case"]
        available = labels.astype(bool)
        if np.any(available):
            aperture_parts.append(P0065.aperture_depletion_times(
                item["aperture_gas_code"][available],
                item["aperture_sfr_msun_per_year"][available]))
    if not aperture_parts:
        raise ValueError("TNG training has no available matched-aperture measurements")
    aperture_tdeps = np.concatenate(aperture_parts)
    common_aperture_t_dep = float(np.median(aperture_tdeps))
    if not math.isfinite(common_aperture_t_dep) or common_aperture_t_dep <= 0.0:
        raise ValueError("TNG common matched-aperture depletion time is invalid")
    scale_factor = P0058.DEPARTURE_SCALE_FACTOR[horizon]
    return {
        "fitted": fitted,
        "training_x": training_x,
        "training_y": training_y,
        "common_global_t_dep": float(common_global_t_dep),
        "common_aperture_t_dep": common_aperture_t_dep,
        "training_aperture_tdeps": aperture_tdeps,
        "elapsed_gyr": P0058.lookback_to_today_gyr(scale_factor),
        "scale_factor": scale_factor,
    }


def noise_seed(phase: str, box: int, horizon: int) -> int:
    if phase not in PHASE_OFFSETS:
        raise ValueError("noise streams are only defined for calibration and evaluation")
    return int(BASE_SEED + PHASE_OFFSETS[phase]
               + int(box) * BOX_SEED_MULTIPLIER
               + int(horizon) * HORIZON_SEED_MULTIPLIER)


def draw_standardized_noise(n_objects: int, phase: str, box: int,
                            horizon: int) -> tuple[np.ndarray, dict[str, Any]]:
    if n_objects < 0:
        raise ValueError("object count cannot be negative")
    seed = noise_seed(phase, box, horizon)
    rng = np.random.Generator(np.random.PCG64(seed))
    independent = rng.standard_normal((n_objects, REPETITIONS, 5))
    standardized = correlated_standardized_inputs(independent)
    digest = hashlib.sha256(np.ascontiguousarray(independent).tobytes()).hexdigest()
    return standardized, {
        "phase": phase,
        "box": int(box),
        "horizon": int(horizon),
        "seed": seed,
        "bit_generator": "PCG64",
        "draw_shape": list(standardized.shape),
        "independent_standard_normal_sha256": digest,
    }


def correlated_standardized_inputs(independent: np.ndarray) -> np.ndarray:
    values = np.asarray(independent, dtype=float)
    if values.ndim < 2 or values.shape[-1] != 5:
        raise ValueError("five independent standard-normal inputs are required")
    if np.any(~np.isfinite(values)):
        raise ValueError("standard-normal inputs must be finite")
    z_mass = values[..., 0]
    z_global_sfr = values[..., 1]
    z_oxygen = values[..., 2]
    z_aperture_sfr = 0.5 * z_global_sfr + math.sqrt(0.75) * values[..., 3]
    z_aperture_gas = 0.5 * z_aperture_sfr + math.sqrt(0.75) * values[..., 4]
    return np.stack((z_mass, z_global_sfr, z_oxygen,
                     z_aperture_gas, z_aperture_sfr), axis=-1)


def measurement_error_draws(standardized: np.ndarray,
                            sigmas_dex: tuple[float, ...]) -> np.ndarray:
    values = np.asarray(standardized, dtype=float)
    sigmas = np.asarray(sigmas_dex, dtype=float)
    if values.shape[-1] != 5 or sigmas.shape != (5,):
        raise ValueError("measurement errors require five named inputs")
    if np.any(~np.isfinite(sigmas)) or np.any(sigmas < 0.0):
        raise ValueError("measurement standard deviations must be finite and nonnegative")
    return values * sigmas


def perturb_predictor_inputs(item: dict[str, Any], error_draw: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Apply one paired draw to observed inputs only; leave labels untouched."""
    x, _labels, _counts, _strata, _oxygen = item["case"]
    errors = np.asarray(error_draw, dtype=float)
    if errors.shape != (len(x), 5) or np.any(~np.isfinite(errors)):
        raise ValueError("one finite five-input error draw per object is required")
    noisy_x = np.asarray(x, dtype=float).copy()
    noisy_x[:, 0] += errors[:, 0]
    noisy_x[:, 1] += errors[:, 1]
    noisy_x[:, 2] += errors[:, 2]
    with np.errstate(over="raise", under="ignore", invalid="raise"):
        log_aperture_gas = np.log10(np.asarray(item["aperture_gas_code"], dtype=float)) + errors[:, 3]
        log_aperture_sfr = np.log10(np.asarray(item["aperture_sfr_msun_per_year"], dtype=float)) + errors[:, 4]
        noisy_aperture_gas = np.power(10.0, log_aperture_gas)
        noisy_aperture_sfr = np.power(10.0, log_aperture_sfr)
    if np.any(~np.isfinite(noisy_x)) or np.any(~np.isfinite(noisy_aperture_gas)) or np.any(~np.isfinite(noisy_aperture_sfr)):
        raise ValueError("measurement injection produced nonfinite predictor inputs")
    if np.any(noisy_aperture_gas <= 0.0) or np.any(noisy_aperture_sfr <= 0.0):
        raise ValueError("log-space measurement injection produced nonpositive aperture inputs")
    return noisy_x, noisy_aperture_gas, noisy_aperture_sfr


def select_locations(item: dict[str, Any], x: np.ndarray, aperture_gas: np.ndarray,
                     aperture_sfr: np.ndarray, state: dict[str, Any]) -> dict[str, np.ndarray]:
    locations = P0065.raw_locations(
        x, aperture_gas, aperture_sfr, state["fitted"], state["common_global_t_dep"],
        state["common_aperture_t_dep"], state["elapsed_gyr"])
    return {name: locations[name] for name in MODEL_NAMES}


def calibrate_regime(calibration_items: list[dict[str, Any]], state: dict[str, Any],
                     sigmas: tuple[float, ...], streams: dict[int, np.ndarray]) -> dict[str, tuple[float, float]]:
    if all(sigma == 0.0 for sigma in sigmas):
        prepared = [P0065.make_prepared_case(
            item, state["fitted"], state["common_global_t_dep"],
            state["common_aperture_t_dep"], state["elapsed_gyr"])
            for item in calibration_items]
        all_calibrations = P0065.calibrate_locations(prepared)
        return {name: all_calibrations[name] for name in MODEL_NAMES}
    residuals_by_model: dict[str, list[np.ndarray]] = {name: [] for name in MODEL_NAMES}
    for item in calibration_items:
        x, labels, _counts, _strata, oxygen = item["case"]
        available = labels.astype(bool)
        if int(np.sum(available)) < P0058.MIN_SCORED_PER_CAL_OR_EVAL_BOX:
            raise ValueError(f"calibration CV{item['box']} has fewer than 30 common-mask labels")
        target = oxygen[available]
        residual_sums = {name: np.zeros(len(target), dtype=float) for name in MODEL_NAMES}
        errors = measurement_error_draws(streams[int(item["box"])], sigmas)
        for repetition in range(REPETITIONS):
            noisy_x, noisy_gas, noisy_sfr = perturb_predictor_inputs(item, errors[:, repetition, :])
            locations = select_locations(item, noisy_x, noisy_gas, noisy_sfr, state)
            for name in MODEL_NAMES:
                residual_sums[name] += target - locations[name][available]
        for name in MODEL_NAMES:
            residuals_by_model[name].append(residual_sums[name] / REPETITIONS)
    return {name: P0043.fit_t_model(residuals_by_model[name]) for name in MODEL_NAMES}


def object_metric_vectors(actual: np.ndarray, raw_location: np.ndarray,
                          calibration: tuple[float, float]) -> dict[str, np.ndarray]:
    actual = np.asarray(actual, dtype=float)
    raw_location = np.asarray(raw_location, dtype=float)
    if actual.ndim != 1 or raw_location.shape != actual.shape or actual.size == 0:
        raise ValueError("per-object Student-t metrics require aligned nonempty vectors")
    if np.any(~np.isfinite(actual)) or np.any(~np.isfinite(raw_location)):
        raise ValueError("per-object score values must be finite")
    offset, scale = map(float, calibration)
    if not math.isfinite(offset) or not math.isfinite(scale) or scale <= 0.0:
        raise ValueError("Student-t5 calibration is invalid")
    center = raw_location + offset
    student_t = P0058.student_t
    half_width = float(student_t.ppf(0.9, P0058.STUDENT_T_DF) * scale)
    return {
        "conditional_density_loss_nats_per_available_label": -student_t.logpdf(
            actual, P0058.STUDENT_T_DF, loc=center, scale=scale),
        "mae_dex": np.abs(actual - center),
        "width_80_dex": np.full(len(actual), 2.0 * half_width, dtype=float),
        "coverage_80": ((actual >= center - half_width) & (actual <= center + half_width)).astype(float),
    }


def score_evaluation_regime(evaluation_items: list[dict[str, Any]], state: dict[str, Any],
                            sigmas: tuple[float, ...], streams: dict[int, np.ndarray],
                            calibrations: dict[str, tuple[float, float]]) -> list[dict[str, Any]]:
    per_box = []
    zero_error = all(sigma == 0.0 for sigma in sigmas)
    for item in evaluation_items:
        x, labels, counts, _strata, oxygen = item["case"]
        available = labels.astype(bool)
        if int(np.sum(available)) < P0058.MIN_SCORED_PER_CAL_OR_EVAL_BOX:
            raise ValueError(f"evaluation CV{item['box']} has fewer than 30 common-mask labels")
        if zero_error:
            locations = select_locations(
                item, np.asarray(x, dtype=float).copy(),
                item["aperture_gas_code"].copy(), item["aperture_sfr_msun_per_year"].copy(), state)
            # P-0065's scorer requires all seven model names.  This study
            # preregisters three of them, so use its same per-model metric
            # helper directly for this exact zero-error replay.
            scores = {
                name: P0058.conditional_metrics(
                    oxygen[available], locations[name][available], calibrations[name])
                for name in MODEL_NAMES
            }
        else:
            errors = measurement_error_draws(streams[int(item["box"])], sigmas)
            metric_sums = {
                name: {metric: np.zeros(int(np.sum(available)), dtype=float)
                       for metric in ("conditional_density_loss_nats_per_available_label", "mae_dex",
                                      "width_80_dex", "coverage_80")}
                for name in MODEL_NAMES
            }
            for repetition in range(REPETITIONS):
                noisy_x, noisy_gas, noisy_sfr = perturb_predictor_inputs(item, errors[:, repetition, :])
                locations = select_locations(item, noisy_x, noisy_gas, noisy_sfr, state)
                for name in MODEL_NAMES:
                    vectors = object_metric_vectors(oxygen[available], locations[name][available], calibrations[name])
                    for metric, vector in vectors.items():
                        metric_sums[name][metric] += vector
            scores = {
                name: {metric: float(np.mean(values / REPETITIONS))
                       for metric, values in metric_sums[name].items()}
                for name in MODEL_NAMES
            }
        per_box.append({
            "astrid_cv": int(item["box"]),
            "eligible_after_common_mask": int(len(labels)),
            "available_labels": int(np.sum(labels)),
            "aperture_mask_counts": item["aperture_mask_counts"],
            "lineage_counts": counts,
            "scores": scores,
        })
    return per_box


def equal_box_metrics(per_box: list[dict[str, Any]]) -> dict[str, dict[str, float]]:
    if not per_box:
        raise ValueError("equal-box metrics require at least one box")
    metrics = ("conditional_density_loss_nats_per_available_label", "mae_dex",
               "width_80_dex", "coverage_80")
    return {
        metric: {name: float(np.mean([row["scores"][name][metric] for row in per_box]))
                 for name in MODEL_NAMES}
        for metric in metrics
    }


def gain_diagnostics(per_box: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    result = {}
    for reference in ("persistence", "global_common_tdep_relaxation"):
        gains = [
            row["scores"][reference]["conditional_density_loss_nats_per_available_label"]
            - row["scores"][APERTURE_MODEL]["conditional_density_loss_nats_per_available_label"]
            for row in per_box
        ]
        result[reference] = {
            "gain_definition": "reference log loss minus aperture-individual log loss; positive favors aperture",
            "per_box_gain_nats_per_available_label": [float(value) for value in gains],
            "negative_gain_boxes": [int(row["astrid_cv"]) for row, value in zip(per_box, gains) if value < 0.0],
            "equal_box_gain_nats_per_available_label": float(np.mean(gains)),
            "box_wins": int(sum(value > 0.0 for value in gains)),
        }
    return result


def score_one_regime(name: str, horizon: int,
                     training_items: list[dict[str, Any]],
                     calibration_items: list[dict[str, Any]],
                     evaluation_items: list[dict[str, Any]],
                     streams: dict[str, dict[int, np.ndarray]]) -> dict[str, Any]:
    state = fit_training_state(horizon, training_items)
    sigmas = ERROR_REGIMES[name]
    calibration_streams = streams["calibration"]
    evaluation_streams = streams["evaluation"]
    calibrations = calibrate_regime(calibration_items, state, sigmas, calibration_streams)
    per_box = score_evaluation_regime(evaluation_items, state, sigmas,
                                      evaluation_streams, calibrations)
    gains = gain_diagnostics(per_box)
    robust_gate = None
    if name == "moderate_error":
        contrasts = {
            reference: {
                **gain,
                "passes": bool(gain["equal_box_gain_nats_per_available_label"] >= MIN_GAIN_NATS
                               and gain["box_wins"] >= 2),
            }
            for reference, gain in gains.items()
        }
        robust_gate = {
            "definition": "both persistence and common-global comparisons gain >=0.01 nats in equal-box mean and win in >=2/3 boxes",
            "contrasts": contrasts,
            "passed": bool(all(item["passes"] for item in contrasts.values())),
        }
    return {
        "error_regime": name,
        "measurement_standard_deviations_dex": dict(zip(MEASUREMENT_INPUTS, sigmas)),
        "calibration": {
            model: {"location_offset_dex": float(values[0]), "student_t5_scale_dex": float(values[1])}
            for model, values in calibrations.items()
        },
        "evaluation_per_box": per_box,
        "equal_box_mean_metrics": equal_box_metrics(per_box),
        "aperture_gain_diagnostics": gains,
        "moderate_error_robustness_gate": robust_gate,
        "training_fit": {
            "training_boxes": list(TNG_BOXES),
            "training_available_labels": int(len(state["training_y"])),
            "endpoint_fit_columns": ["log_stellar_mass", "log_global_sfr"],
            "endpoint_fit_uses_unperturbed_tng": True,
            "common_global_t_dep_gyr": state["common_global_t_dep"],
            "common_aperture_t_dep_gyr": state["common_aperture_t_dep"],
            "aperture_t_dep_training_count": int(len(state["training_aperture_tdeps"])),
            "departure_scale_factor": float(state["scale_factor"]),
            "elapsed_time_to_a1_gyr": float(state["elapsed_gyr"]),
        },
    }


def paired_single_group_improvements(regime_results: dict[str, dict[str, Any]]) -> dict[str, Any]:
    moderate = regime_results["moderate_error"]
    half_oxygen = regime_results["half_initial_oxygen_error"]
    half_aperture = regime_results["half_aperture_errors"]
    by_name = {name: {result["astrid_cv"]: result for result in regime["evaluation_per_box"]}
               for name, regime in (("moderate", moderate), ("half_oxygen", half_oxygen),
                                    ("half_aperture", half_aperture))}
    records = []
    for box in EVALUATION_BOXES:
        base_loss = by_name["moderate"][box]["scores"][APERTURE_MODEL]["conditional_density_loss_nats_per_available_label"]
        oxygen_loss = by_name["half_oxygen"][box]["scores"][APERTURE_MODEL]["conditional_density_loss_nats_per_available_label"]
        aperture_loss = by_name["half_aperture"][box]["scores"][APERTURE_MODEL]["conditional_density_loss_nats_per_available_label"]
        oxygen_improvement = base_loss - oxygen_loss
        aperture_improvement = base_loss - aperture_loss
        records.append({
            "astrid_cv": box,
            "half_initial_oxygen_error_loss_improvement": float(oxygen_improvement),
            "half_aperture_errors_loss_improvement": float(aperture_improvement),
            "paired_difference_oxygen_minus_aperture": float(oxygen_improvement - aperture_improvement),
        })
    return {
        "per_box": records,
        "equal_box_mean_half_oxygen_improvement": float(np.mean(
            [row["half_initial_oxygen_error_loss_improvement"] for row in records])),
        "equal_box_mean_half_aperture_improvement": float(np.mean(
            [row["half_aperture_errors_loss_improvement"] for row in records])),
        "equal_box_mean_paired_difference_oxygen_minus_aperture": float(np.mean(
            [row["paired_difference_oxygen_minus_aperture"] for row in records])),
        "interpretation": "descriptive paired sensitivity only; it does not select an error regime or measurement priority",
    }


def run(data_dir: Path = INPUT_DIR, tng_manifest: Path = TNG_MANIFEST,
        astrid_manifest: Path = ASTRID_MANIFEST) -> dict[str, Any]:
    cases, input_metadata = load_cases(data_dir, tng_manifest, astrid_manifest)
    horizon_results = {}
    for horizon in HORIZONS:
        horizon_items = cases[horizon]
        support_counts = validate_split_items(horizon_items)
        streams: dict[str, dict[int, np.ndarray]] = {"calibration": {}, "evaluation": {}}
        stream_metadata = []
        for phase in ("calibration", "evaluation"):
            for item in horizon_items[phase]:
                values, metadata = draw_standardized_noise(
                    len(item["case"][0]), phase, int(item["box"]), horizon)
                streams[phase][int(item["box"])] = values
                stream_metadata.append(metadata)
        regime_results = {
            name: score_one_regime(name, horizon, horizon_items["training"],
                                   horizon_items["calibration"], horizon_items["evaluation"], streams)
            for name in ERROR_REGIMES
        }
        horizon_results[str(horizon)] = {
            "support_counts_by_phase": support_counts,
            "noise_streams": stream_metadata,
            "regimes": regime_results,
            "paired_single_group_error_improvements": paired_single_group_improvements(regime_results),
        }
    return {
        "protocol": "P-0070",
        "scope": "paired synthetic measurement-error sensitivity on native CAMELS labels",
        "input_provenance": input_metadata,
        "split": {"tng_training": list(TNG_BOXES), "astrid_calibration": list(CALIBRATION_BOXES),
                  "fresh_astrid_evaluation": list(EVALUATION_BOXES), "tng_departure_horizons": list(HORIZONS)},
        "noise_design": {
            "repetitions_per_object": REPETITIONS,
            "base_seed": BASE_SEED,
            "seed_rule": "706600 + phase_offset + box*10000 + horizon*100; calibration phase_offset=1000000, evaluation phase_offset=2000000",
            "generator": "numpy.random.Generator(PCG64(seed))",
            "same_standardized_draws_across_error_regimes_and_predictors": True,
            "independent_streams_between_calibration_and_evaluation": True,
            "standardized_input_order": list(MEASUREMENT_INPUTS),
            "correlation_construction": {
                "z_aperture_sfr": "0.5*z_global_sfr + sqrt(0.75)*z4",
                "z_aperture_gas": "0.5*z_aperture_sfr + sqrt(0.75)*z5",
                "other_standardized_inputs": "independent",
            },
            "input_mapping": {
                "feature_x0": "log stellar mass",
                "feature_x1": "log global SFR",
                "feature_x2": "initial O/H",
                "feature_x3": "log global gas-to-stellar-mass ratio; unchanged because not among the five frozen error inputs",
                "aperture_gas": "log10(SubhaloMassInRadType[:,0]) in code mass units, perturbed in dex then exponentiated",
                "aperture_sfr": "log10(SubhaloSFRinRad), perturbed in dex then exponentiated",
            },
            "labels_and_eligibility_perturbed": False,
        },
        "calibration_rule": "on Astrid CV6-8, average each object's residual over 32 draws within each box, then P-0058 equal-box weighted Student-t5 median/MAD; fit separately for each error regime and horizon",
        "evaluation_rule": "average each object's per-draw metrics first, objects within box second, and the three boxes equally last",
        "primary_scored_models": list(MODEL_NAMES),
        "endpoint_role": "the TNG-trained endpoint fit is unchanged and used inside relaxation predictors; it is not an extra scored comparator",
        "minimum_available_labels_per_astrid_box": P0058.MIN_SCORED_PER_CAL_OR_EVAL_BOX,
        "horizons": horizon_results,
        "limitations": [
            "Error levels and correlation structure are controlled scenarios, not measured survey uncertainties.",
            "Noise does not model censoring, aperture misregistration, uncertain noise, flux-to-abundance conversion, or target-selection feedback.",
            "Astrid labels remain native simulation values; this sensitivity benchmark is conditional on their source and common mask.",
            "Per-object repetitions do not increase the number of independent worldlines.",
        ],
    }


def _synthetic_item(box: int, family: str, seed: int, shift: float) -> dict[str, Any]:
    rng = np.random.Generator(np.random.PCG64(seed))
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
    oxygen[available] = (8.55 + shift + 0.08 * x[available, 0] - 0.06 * x[available, 1]
                         + 0.03 * x[available, 2] + rng.normal(0.0, 0.04, int(np.sum(available))))
    counts = {"eligible": n, "main_available": int(np.sum(available)),
              "main_unavailable": int(n - np.sum(available)), "main_forward_only": 0,
              "main_reverse_only": 0, "reverse_duplicate_sources": 0}
    case = (x, labels, counts, {}, oxygen)
    aperture_gas = np.exp(rng.normal(0.2, 0.2, n))
    aperture_sfr = np.exp(rng.normal(0.0, 0.3, n))
    return {
        "box": int(box), "family": family, "case": case,
        "aperture_gas_code": aperture_gas,
        "aperture_sfr_msun_per_year": aperture_sfr,
        "native_source_rows": np.arange(n),
        "alignment": {"native_subhalo_ids_equal_loaded_ids": True,
                      "feature_alignment_max_abs_error": 0.0},
        "aperture_mask_counts": {"p0043_eligible_before_aperture_mask": n,
                                  "removed_nonpositive_or_nonfinite_inrad": 0,
                                  "removed_available_labels": 0,
                                  "eligible_after_aperture_mask": n,
                                  "available_before_aperture_mask": int(np.sum(available)),
                                  "available_after_aperture_mask": int(np.sum(available))},
    }


def self_test() -> dict[str, Any]:
    assertions = 0

    def check(condition: bool, message: str) -> None:
        nonlocal assertions
        assertions += 1
        if not condition:
            raise AssertionError(message)

    # Exact stream recipe, phase separation, paired regimes, and covariance.
    cal_draws, cal_meta = draw_standardized_noise(10000, "calibration", 6, 24)
    same_draws, same_meta = draw_standardized_noise(10000, "calibration", 6, 24)
    eval_draws, eval_meta = draw_standardized_noise(10000, "evaluation", 6, 24)
    check(np.array_equal(cal_draws, same_draws) and cal_meta["seed"] == same_meta["seed"],
          "same phase/box/horizon must reproduce exact PCG64 draws")
    check(not np.array_equal(cal_draws, eval_draws) and cal_meta["seed"] != eval_meta["seed"],
          "calibration and evaluation streams must be distinct")
    empirical_cov = np.corrcoef(cal_draws.reshape(-1, 5), rowvar=False)
    check(abs(empirical_cov[1, 4] - 0.5) < 0.025, "global/aperture SFR correlation is incorrect")
    check(abs(empirical_cov[3, 4] - 0.5) < 0.025, "aperture gas/SFR correlation is incorrect")
    check(abs(empirical_cov[1, 3] - 0.25) < 0.025, "induced global-SFR/aperture-gas correlation is incorrect")
    check(abs(empirical_cov[0, 1]) < 0.025 and abs(empirical_cov[2, 4]) < 0.025,
          "other standardized inputs must be independent")

    standard = cal_draws[:4, :7, :]
    moderate = measurement_error_draws(standard, ERROR_REGIMES["moderate_error"])
    half_oxygen = measurement_error_draws(standard, ERROR_REGIMES["half_initial_oxygen_error"])
    half_aperture = measurement_error_draws(standard, ERROR_REGIMES["half_aperture_errors"])
    check(np.array_equal(moderate[..., 0], half_oxygen[..., 0])
          and np.array_equal(moderate[..., 1], half_oxygen[..., 1])
          and np.array_equal(half_oxygen[..., 2], 0.5 * moderate[..., 2]),
          "halved O/H regime must reuse paired errors and halve only O/H")
    check(np.array_equal(moderate[..., :3], half_aperture[..., :3])
          and np.array_equal(half_aperture[..., 3:], 0.5 * moderate[..., 3:]),
          "halved aperture regime must reuse paired errors and halve both aperture inputs")

    item = _synthetic_item(3, "Astrid", 7003, 0.0)
    x0 = item["case"][0].copy()
    labels0 = item["case"][1].copy()
    oxygen0 = item["case"][4].copy()
    aperture0 = item["aperture_gas_code"].copy()
    error_draw = moderate[0, 0, :][None, :].repeat(len(x0), axis=0)
    noisy_x, noisy_gas, noisy_sfr = perturb_predictor_inputs(item, error_draw)
    check(np.array_equal(item["case"][0], x0) and np.array_equal(item["case"][1], labels0)
          and np.array_equal(item["case"][4], oxygen0, equal_nan=True)
          and np.array_equal(item["aperture_gas_code"], aperture0),
          "measurement injection must not mutate true inputs, labels, or eligibility")
    check(np.array_equal(noisy_x[:, 3], x0[:, 3]) and np.all(noisy_gas > 0.0) and np.all(noisy_sfr > 0.0),
          "noise mapping changed an undeclared input or broke positive aperture units")
    zero_x, zero_gas, zero_sfr = perturb_predictor_inputs(
        item, np.zeros((len(x0), 5), dtype=float))
    check(np.array_equal(zero_x, x0) and np.array_equal(zero_gas, aperture0)
          and np.array_equal(zero_sfr, item["aperture_sfr_msun_per_year"]),
          "zero measurement error must be exact identity")

    training = [_synthetic_item(box, "IllustrisTNG", 7100 + box, shift)
                for box, shift in zip(TNG_BOXES, (-0.02, 0.0, 0.02))]
    calibration = [_synthetic_item(box, "Astrid", 7200 + box, shift)
                   for box, shift in zip(CALIBRATION_BOXES, (-0.01, 0.02, 0.0))]
    evaluation = [_synthetic_item(box, "Astrid", 7300 + box, shift)
                  for box, shift in zip(EVALUATION_BOXES, (0.01, -0.02, 0.0))]
    state = fit_training_state(24, training)
    zero_streams = {
        "calibration": {int(item["box"]): np.zeros((len(item["case"][0]), REPETITIONS, 5))
                        for item in calibration},
        "evaluation": {int(item["box"]): np.zeros((len(item["case"][0]), REPETITIONS, 5))
                       for item in evaluation},
    }
    zero_result = score_one_regime("zero_error", 24, training, calibration, evaluation, zero_streams)
    p0065_result = P0065.evaluate_horizon(24, training, calibration, evaluation)
    for model in MODEL_NAMES:
        cal = zero_result["calibration"][model]
        p65cal = p0065_result["conditional_calibrations_equal_box_student_t5"][model]
        check(cal["location_offset_dex"] == p65cal["location_offset_dex"]
              and cal["student_t5_scale_dex"] == p65cal["scale_dex"],
              f"zero-noise calibration differs from P-0065 for {model}")
        for ours, p65 in zip(zero_result["evaluation_per_box"], p0065_result["evaluation_per_box"]):
            check(ours["scores"][model] == p65["scores"][model],
                  f"zero-noise P-0070 score differs from P-0065 for {model}/CV{ours['astrid_cv']}")
    for metric, model_values in zero_result["equal_box_mean_metrics"].items():
        for model in MODEL_NAMES:
            check(model_values[model] == p0065_result["equal_box_mean_metrics"][metric][model],
                  f"equal-box aggregation differs at zero noise for {metric}/{model}")
    check(state["training_y"].shape[0] == 3 * 48,
          "TNG fit did not use only available training labels")

    moderate_streams = {
        phase: {int(item["box"]): draw_standardized_noise(
            len(item["case"][0]), phase, int(item["box"]), 24)[0]
            for item in (calibration if phase == "calibration" else evaluation)}
        for phase in ("calibration", "evaluation")
    }
    moderate_result = score_one_regime(
        "moderate_error", 24, training, calibration, evaluation, moderate_streams)
    check(len(moderate_result["evaluation_per_box"]) == 3
          and moderate_result["moderate_error_robustness_gate"] is not None,
          "moderate synthetic regime did not reach all boxes or its frozen gate")
    check(all(math.isfinite(values["student_t5_scale_dex"])
              and values["student_t5_scale_dex"] > 0.0
              for values in moderate_result["calibration"].values()),
          "moderate noisy calibration produced an invalid scale")
    check(all(math.isfinite(value)
              for box in moderate_result["evaluation_per_box"]
              for model in MODEL_NAMES
              for value in box["scores"][model].values()),
          "moderate noisy scoring produced nonfinite metrics")

    # Unequal object counts must not change the equal-box aggregation.
    fake_boxes = []
    for box, value, count in ((3, 1.0, 1), (4, 3.0, 50), (5, 7.0, 2)):
        fake_boxes.append({
            "astrid_cv": box,
            "available_labels": count,
            "scores": {name: {
                "conditional_density_loss_nats_per_available_label": value,
                "mae_dex": value,
                "width_80_dex": value,
                "coverage_80": value,
            } for name in MODEL_NAMES},
        })
    fake_equal_box = equal_box_metrics(fake_boxes)
    check(all(fake_equal_box[metric][name] == 11.0 / 3.0
              for metric in fake_equal_box for name in MODEL_NAMES),
          "equal-box aggregation must weight boxes equally despite unequal object counts")

    return {
        "synthetic_assertions": assertions,
        "actual_camels_inputs_opened": False,
        "real_labels_scored": False,
        "noise_streams": "synthetic PCG64 fixtures only",
        "models_compared": list(MODEL_NAMES),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--self-test", action="store_true", help="run synthetic-only checks (default)")
    actions.add_argument("--score", action="store_true", help="run frozen P-0070 on local TNG/Astrid trees")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--tng-manifest", type=Path, default=TNG_MANIFEST)
    parser.add_argument("--astrid-manifest", type=Path, default=ASTRID_MANIFEST)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    started = time.perf_counter()
    try:
        if args.score:
            result = run(args.data_dir, args.tng_manifest, args.astrid_manifest)
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            print(json.dumps({"status": "scored", "output": str(args.output),
                              "horizons": list(result["horizons"])}, indent=2))
        else:
            result = self_test()
            print(json.dumps(result, indent=2, allow_nan=False))
    except Exception as error:
        print(json.dumps({"protocol": "P-0070", "status": "blocked_before_score",
                          "reason": f"{type(error).__name__}:{error}"}, indent=2, allow_nan=False))
        return 1
    print(json.dumps({"runtime_seconds": float(time.perf_counter() - started)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
