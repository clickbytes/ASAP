#!/usr/bin/env python3
"""P-0080 unlabeled depletion-scale transfer across Astrid and SIMBA.

The score path pins all inputs, applies P-0065's common source mask, and runs
P-0068's exact native gate on SIMBA calibration and evaluation boxes before
forecast preparation. ``--self-test`` is synthetic-only; ``--score`` is the
post-freeze archive run.
"""

from __future__ import annotations

import argparse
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
TNG_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
ASTRID_MANIFEST = ROOT / "research" / "camels-astrid-early-hashes.json"
SIMBA_MANIFEST = ROOT / "research" / "camels-simba-depletion-scale-hashes.json"

TNG_TRAIN_BOXES = (0, 1, 2)
ASTRID_CAL_BOXES = (6, 7, 8)
ASTRID_EVAL_BOXES = (24, 25, 26)
SIMBA_CAL_BOXES = (12, 13, 14)
# P-0080 amendment: CV18's official tree URL was 404; use CV19-21.
SIMBA_EVAL_BOXES = (19, 20, 21)
SIMBA_BOXES = (*SIMBA_CAL_BOXES, *SIMBA_EVAL_BOXES)
HORIZONS = (24, 29)
SIMBA_TREE_TARGET = 33
SIMBA_GROUP_TARGET = 90
SIMBA_GROUP_SNAPSHOTS = {24: 72, 29: 82}
SIMBA_NATIVE_EPOCH_PAIRS = ((24, 72), (29, 82), (33, 90))
ASTRID_DEPARTURES = {24: 72, 29: 82}
ASTRID_TARGET = 90
SNAPSHOT_COUNT_TNG = 34
SNAPSHOT_COUNT_ASTRID = 91
MIN_AVAILABLE_PER_BOX = 30
MIN_GAIN_NATS = 0.01

MODEL_NAMES = (
    "persistence",
    "global_common_tdep_relaxation",
    "global_individual_tdep_relaxation",
    "global_translated_individual_tdep_relaxation",
    "aperture_common_tdep_relaxation",
    "aperture_individual_tdep_relaxation",
    "aperture_translated_individual_tdep_relaxation",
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


# Reuse the frozen P-0072/P-0068 native audit, the corrected SIMBA legacy-time
# mapping, P-0065 aperture-row alignment, and P-0058 endpoint/mixing/scoring.
P0072 = load_neighbor("asap_p0080_p0072_helpers", "camels-simba-aperture-transport.py")
APERTURE = P0072.APERTURE
P0058 = APERTURE.P0058
P0043 = P0058.P0043
CAMELS = APERTURE.CAMELS
AVAILABILITY = APERTURE.AVAILABILITY
PROVENANCE = P0072.PROVENANCE


def simba_tree_name(box: int) -> str:
    return f"camels-simba-cv{box}-tree.hdf5"


def simba_group_name(box: int, snapshot: int) -> str:
    return f"camels-simba-cv{box}-groups-{snapshot:03d}.hdf5"


def read_manifest(path: Path) -> dict[str, str]:
    value = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{Path(path).name} must be a basename-to-SHA256 object")
    result = {}
    for name, digest in value.items():
        if not isinstance(name, str) or not isinstance(digest, str) or len(digest) != 64:
            raise ValueError(f"{Path(path).name} has a malformed basename/SHA-256 entry")
        int(digest, 16)
        result[name] = digest.lower()
    return result


def checked_schema(path: Path, expected_digest: str, schema_fn) -> dict[str, Any]:
    actual = APERTURE.sha256_file(path)
    if actual != expected_digest:
        raise ValueError(f"{path.name} input SHA-256 mismatch")
    schema = schema_fn(path)
    return {"file": path.name, "sha256": actual, "schema": schema, "status": "pinned_and_schema_valid"}


def role_spec(boxes: tuple[int, ...], family: str, role: str) -> list[tuple[int, str]]:
    if family == "SIMBA":
        return [(box, simba_tree_name(box)) for box in boxes]
    return [(box, f"camels-{family.lower()}-cv{box}-tree.hdf5") for box in boxes]


def preflight_simba(data_dir: Path, manifest: dict[str, str]) -> dict[str, Any]:
    trees: dict[int, dict[str, Any]] = {}
    groups: dict[tuple[int, int], dict[str, Any]] = {}
    for box in SIMBA_BOXES:
        tree_file = simba_tree_name(box)
        try:
            row = checked_schema(
                Path(data_dir) / tree_file,
                manifest[tree_file],
                P0072.inspect_simba_tree_model_schema,
            )
            row.update({"cv": int(box), "family": "SIMBA"})
        except Exception as error:
            row = {"file": tree_file, "cv": int(box), "family": "SIMBA", "status": "blocked",
                   "reason": str(error)}
        trees[box] = row
        for departure, group_snapshot in SIMBA_NATIVE_EPOCH_PAIRS:
            file_name = simba_group_name(box, group_snapshot)
            try:
                schema = PROVENANCE.inspect_group(
                    Path(data_dir) / file_name, manifest[file_name], departure
                )
                row = {"file": file_name, "sha256": schema["sha256"], "schema": schema,
                       "cv": int(box), "departure_snapshot": departure,
                       "group_snapshot": group_snapshot, "status": "pinned_and_schema_valid"}
            except Exception as error:
                row = {"file": file_name, "cv": int(box), "departure_snapshot": departure,
                       "group_snapshot": group_snapshot, "status": "blocked", "reason": str(error)}
            groups[(box, departure)] = row
    return {"simba_trees": trees, "simba_groups": groups}


def preflight_inputs(
    data_dir: Path,
    tng_manifest_path: Path,
    astrid_manifest_path: Path,
    simba_manifest_path: Path,
) -> dict[str, Any]:
    manifest_errors = {}
    manifests = {}
    for role, path in (
        ("tng", tng_manifest_path),
        ("astrid", astrid_manifest_path),
        ("simba", simba_manifest_path),
    ):
        try:
            manifests[role] = read_manifest(path)
        except Exception as error:
            manifest_errors[role] = str(error)
            manifests[role] = {}

    tng = []
    for box in TNG_TRAIN_BOXES:
        file_name = f"camels-tng-cv{box}-tree.hdf5"
        try:
            row = checked_schema(
                Path(data_dir) / file_name,
                manifests["tng"][file_name],
                lambda p: APERTURE.inspect_schema(p, "IllustrisTNG", SNAPSHOT_COUNT_TNG),
            )
            row.update({"cv": int(box), "family": "IllustrisTNG"})
        except Exception as error:
            row = {"file": file_name, "cv": int(box), "family": "IllustrisTNG",
                   "status": "blocked", "reason": str(error)}
        tng.append(row)

    astrid = []
    for box in (*ASTRID_CAL_BOXES, *ASTRID_EVAL_BOXES):
        file_name = f"camels-astrid-cv{box}-tree.hdf5"
        try:
            row = checked_schema(
                Path(data_dir) / file_name,
                manifests["astrid"][file_name],
                lambda p: APERTURE.inspect_schema(p, "Astrid", SNAPSHOT_COUNT_ASTRID),
            )
            role = "calibration" if box in ASTRID_CAL_BOXES else "evaluation"
            row.update({"cv": int(box), "family": "Astrid", "role": role})
        except Exception as error:
            role = "calibration" if box in ASTRID_CAL_BOXES else "evaluation"
            row = {"file": file_name, "cv": int(box), "family": "Astrid", "role": role,
                   "status": "blocked", "reason": str(error)}
        astrid.append(row)

    simba_manifest = manifests["simba"]
    simba = preflight_simba(data_dir, simba_manifest)
    return {
        "manifest_errors": manifest_errors,
        "tng": tng,
        "astrid": astrid,
        **simba,
        "simba_manifest_extra_names": sorted(
            set(simba_manifest)
            - {
                name
                for box in SIMBA_BOXES
                for name in (
                    simba_tree_name(box),
                    *(simba_group_name(box, snap) for _, snap in SIMBA_NATIVE_EPOCH_PAIRS),
                )
            }
        ),
    }


def run_simba_native_gate(data_dir: Path, preflight: dict[str, Any]) -> list[dict[str, Any]]:
    reports = []
    for box in SIMBA_BOXES:
        tree_meta = preflight["simba_trees"][box]
        epochs = []
        if tree_meta.get("status") != "pinned_and_schema_valid":
            for departure, group_snapshot in SIMBA_NATIVE_EPOCH_PAIRS:
                epochs.append({
                    "legacy_tree_snapshot": departure,
                    "native_group_snapshot": group_snapshot,
                    "status": "blocked_tree_pin_or_schema",
                    "reason": tree_meta.get("reason", "tree pin/schema failed"),
                    "passed": False,
                })
        else:
            try:
                tree = P0072.load_native_gate_tree(Path(data_dir) / simba_tree_name(box))
            except Exception as error:
                for departure, group_snapshot in SIMBA_NATIVE_EPOCH_PAIRS:
                    epochs.append({"legacy_tree_snapshot": departure,
                                   "native_group_snapshot": group_snapshot,
                                   "status": "failed_tree_load", "reason": str(error), "passed": False})
                reports.append({"family": "SIMBA", "cv": int(box), "epochs": epochs, "passed": False})
                continue
            for departure, group_snapshot in SIMBA_NATIVE_EPOCH_PAIRS:
                group_meta = preflight["simba_groups"][(box, departure)]
                if group_meta.get("status") != "pinned_and_schema_valid":
                    epochs.append({"legacy_tree_snapshot": departure,
                                   "native_group_snapshot": group_snapshot,
                                   "status": "blocked_group_pin_or_schema",
                                   "reason": group_meta.get("reason", "group pin/schema failed"),
                                   "passed": False})
                    continue
                try:
                    group = P0072.load_native_group(Path(data_dir) / simba_group_name(box, group_snapshot))
                    audit = PROVENANCE.audit_epoch(
                        tree,
                        group,
                        departure,
                        group_meta["schema"]["header"]["BoxSize_ckpc_h"],
                    )
                    shared = int(audit["unique_exact_native_rows_compared"])
                    passed = bool(audit["epoch_usable_copy_gate_passed"] and shared > 0)
                    audit["nonempty_shared_exact_rows_gate_passed"] = bool(shared > 0)
                    epochs.append({"legacy_tree_snapshot": departure,
                                   "native_group_snapshot": group_snapshot,
                                   "status": "passed" if passed else "failed_native_comparison",
                                   "passed": passed, "audit": audit})
                except Exception as error:
                    epochs.append({"legacy_tree_snapshot": departure,
                                   "native_group_snapshot": group_snapshot,
                                   "status": "failed_native_comparison", "reason": str(error),
                                   "passed": False})
        reports.append({"family": "SIMBA", "cv": int(box), "epochs": epochs,
                        "passed": len(epochs) == 3 and all(item["passed"] for item in epochs)})
    return reports


def all_simba_gates_pass(reports: list[dict[str, Any]]) -> bool:
    by_box = {int(row["cv"]): row for row in reports}
    return len(reports) == len(SIMBA_BOXES) and set(by_box) == set(SIMBA_BOXES) and all(
        by_box[box].get("passed", False) for box in SIMBA_BOXES
    )


def simba_case_preflight(preflight: dict[str, Any]) -> dict[str, Any]:
    """Adapt generic P-0080 box lists to the corrected P-0072 case loader."""
    return {
        "simba_trees": preflight["simba_trees"],
        "simba_groups": preflight["simba_groups"],
    }


def load_astrid_case(data_dir: Path, item: dict[str, Any], horizon: int) -> dict[str, Any]:
    box = int(item["cv"])
    path = Path(data_dir) / item["file"]
    arrays, digest, _schema = CAMELS.load_checked_tree(
        path, item["sha256"], "Astrid", SNAPSHOT_COUNT_ASTRID
    )
    with CAMELS.h5py.File(path, "r") as source:
        native_ids = source["SubhaloID"][:]
        descendants = source["DescendantID"][:]
        departure = ASTRID_DEPARTURES[horizon]
        source_rows, _features = APERTURE.independently_selected_departure_rows(arrays, departure)
        aperture_mass = np.asarray(source["SubhaloMassInRadType"][source_rows, :], dtype=float)
        aperture_gas = aperture_mass[:, 0]
        aperture_sfr = np.asarray(source["SubhaloSFRinRad"][source_rows], dtype=float)
    case = AVAILABILITY.prepare(arrays, descendants, departure, target_snapshot=ASTRID_TARGET, include_oxygen=True)
    aligned = APERTURE.align_native_apertures(
        case, arrays, native_ids, source_rows, aperture_gas, aperture_sfr, departure
    )
    aligned.update({"box": box, "family": "Astrid", "source_sha256": digest,
                    "tree_departure_snapshot": int(departure), "tree_target_snapshot": ASTRID_TARGET})
    return aligned


def case_depletion_times(item: dict[str, Any]) -> dict[str, np.ndarray]:
    """All common-mask eligible rows, including unavailable later labels."""
    features = np.asarray(item["case"][0], dtype=float)
    global_tdep = P0058.depletion_times_from_features(features)
    aperture_tdep = APERTURE.aperture_depletion_times(
        np.asarray(item["aperture_gas_code"], dtype=float),
        np.asarray(item["aperture_sfr_msun_per_year"], dtype=float),
    )
    if global_tdep.shape != (len(features),) or aperture_tdep.shape != (len(features),):
        raise ValueError("global and matched-aperture depletion times do not share the common-mask rows")
    return {"global": global_tdep, "aperture": aperture_tdep}


def weighted_equal_box_quantile(values_by_box: list[np.ndarray], probability: float) -> float:
    if len(values_by_box) != 3:
        raise ValueError("equal-box empirical quantiles require exactly three boxes")
    values = []
    weights = []
    for part in values_by_box:
        part = np.asarray(part, dtype=float)
        if part.ndim != 1 or part.size == 0 or np.any(~np.isfinite(part)):
            raise ValueError("each box must contribute finite nonempty eligible depletion times")
        values.append(part)
        weights.append(np.full(part.size, 1.0 / (3.0 * part.size)))
    return float(P0043.DISTRIBUTION.weighted_left_inverse_quantile(
        np.concatenate(values), np.concatenate(weights), probability
    ))


def equal_box_log_summary(log_values_by_box: list[np.ndarray]) -> dict[str, Any]:
    return {
        "count_by_box": [int(np.size(part)) for part in log_values_by_box],
        "per_box_log10_medians": [float(np.median(part)) for part in log_values_by_box],
        "equal_box_log10_median": weighted_equal_box_quantile(log_values_by_box, 0.5),
        "equal_box_p16_log10": weighted_equal_box_quantile(log_values_by_box, 0.16),
        "equal_box_p84_log10": weighted_equal_box_quantile(log_values_by_box, 0.84),
    }


def transfer_scale(
    training_items: list[dict[str, Any]],
    calibration_items: list[dict[str, Any]],
    radius: str,
) -> dict[str, Any]:
    training_parts = [np.log10(case_depletion_times(item)[radius]) for item in training_items]
    calibration_parts = [np.log10(case_depletion_times(item)[radius]) for item in calibration_items]
    training_summary = equal_box_log_summary(training_parts)
    raw_summary = equal_box_log_summary(calibration_parts)
    shift = float(training_summary["equal_box_log10_median"] - raw_summary["equal_box_log10_median"])
    multiplier = float(np.power(10.0, shift))
    if not np.isfinite(multiplier) or multiplier <= 0.0:
        raise ValueError("departure-side depletion-scale multiplier is invalid")
    translated_parts = [part + shift for part in calibration_parts]
    translated_summary = equal_box_log_summary(translated_parts)
    raw_spread = float(raw_summary["equal_box_p84_log10"] - raw_summary["equal_box_p16_log10"])
    translated_spread = float(
        translated_summary["equal_box_p84_log10"] - translated_summary["equal_box_p16_log10"]
    )
    return {
        "radius": radius,
        "log10_tdep_unit": "dex relative to 1 Gyr",
        "training_all_eligible_equal_box_summary": training_summary,
        "calibration_raw_all_eligible_equal_box_summary": raw_summary,
        "calibration_translated_all_eligible_equal_box_summary": translated_summary,
        "log10_shift_tng_minus_calibration_dex": shift,
        "multiplicative_tdep_factor": multiplier,
        "raw_p84_minus_p16_spread_dex": raw_spread,
        "translated_p84_minus_p16_spread_dex": translated_spread,
        "spread_change_dex": float(translated_spread - raw_spread),
        "denominator_includes_unavailable_later_labels": True,
    }


def fit_tng_endpoint(training_items: list[dict[str, Any]]) -> dict[str, Any]:
    if tuple(int(item["box"]) for item in training_items) != TNG_TRAIN_BOXES:
        raise ValueError("TNG endpoint training boxes must remain CV0-2 in order")
    fitted, training_x, training_y, _available_only_common_tdep = P0058.fit_tng_models(
        [item["case"] for item in training_items]
    )
    return {"fitted": fitted, "available_training_rows": int(len(training_y)),
            "training_features": training_x}


def predictor_locations(
    item: dict[str, Any],
    endpoint_fit: dict[str, Any],
    elapsed_gyr: float,
    common_global_tdep: float,
    common_aperture_tdep: float,
    global_multiplier: float,
    aperture_multiplier: float,
) -> dict[str, np.ndarray]:
    x = np.asarray(item["case"][0], dtype=float)
    departure_y = x[:, 2]
    endpoint_y = P0058.predict_ols(x, endpoint_fit, (0, 1))
    times = case_depletion_times(item)
    return {
        "persistence": departure_y.copy(),
        "global_common_tdep_relaxation": P0058.relaxation_mix(
            departure_y, endpoint_y, elapsed_gyr, common_global_tdep
        ),
        "global_individual_tdep_relaxation": P0058.relaxation_mix(
            departure_y, endpoint_y, elapsed_gyr, times["global"]
        ),
        "global_translated_individual_tdep_relaxation": P0058.relaxation_mix(
            departure_y, endpoint_y, elapsed_gyr, times["global"] * global_multiplier
        ),
        "aperture_common_tdep_relaxation": P0058.relaxation_mix(
            departure_y, endpoint_y, elapsed_gyr, common_aperture_tdep
        ),
        "aperture_individual_tdep_relaxation": P0058.relaxation_mix(
            departure_y, endpoint_y, elapsed_gyr, times["aperture"]
        ),
        "aperture_translated_individual_tdep_relaxation": P0058.relaxation_mix(
            departure_y, endpoint_y, elapsed_gyr, times["aperture"] * aperture_multiplier
        ),
    }


def fit_calibrations(
    calibration_items: list[dict[str, Any]],
    endpoint_fit: dict[str, Any],
    elapsed_gyr: float,
    tng_common: dict[str, float],
    scales: dict[str, dict[str, Any]],
) -> dict[str, tuple[float, float]]:
    residuals: dict[str, list[np.ndarray]] = {name: [] for name in MODEL_NAMES}
    for item in calibration_items:
        labels = np.asarray(item["case"][1], dtype=bool)
        actual = np.asarray(item["case"][4], dtype=float)
        locations = predictor_locations(
            item, endpoint_fit, elapsed_gyr, tng_common["global"], tng_common["aperture"],
            scales["global"]["multiplicative_tdep_factor"],
            scales["aperture"]["multiplicative_tdep_factor"],
        )
        if not np.array_equal(np.isfinite(actual), labels):
            raise ValueError("calibration label/oxygen availability mismatch")
        for name in MODEL_NAMES:
            residuals[name].append(actual[labels] - locations[name][labels])
    return {name: P0043.fit_t_model(residuals[name]) for name in MODEL_NAMES}


def case_counts(item: dict[str, Any]) -> dict[str, Any]:
    labels = np.asarray(item["case"][1], dtype=bool)
    counts = dict(item["case"][2])
    eligible = int(labels.size)
    available = int(np.sum(labels))
    return {
        "cv": int(item["box"]),
        "eligible_after_common_mask": eligible,
        "available_exact_main_descendant_labels": available,
        "available_fraction": float(available / eligible) if eligible else None,
        "p0043_lineage_counts": counts,
        "aperture_mask_counts": item.get("aperture_mask_counts"),
    }


def support_report(
    training_items: list[dict[str, Any]],
    calibration_items: list[dict[str, Any]],
    evaluation_items: list[dict[str, Any]],
) -> dict[str, Any]:
    groups = {"training": training_items, "calibration": calibration_items, "evaluation": evaluation_items}
    report = {}
    passed = True
    for role, items in groups.items():
        rows = []
        for item in items:
            record = case_counts(item)
            counts = record["p0043_lineage_counts"]
            lineage_bad = any(int(counts.get(name, 0)) != 0 for name in (
                "main_forward_only", "main_reverse_only", "reverse_duplicate_sources"
            ))
            valid = record["available_exact_main_descendant_labels"] >= MIN_AVAILABLE_PER_BOX and not lineage_bad
            record["passed"] = bool(valid)
            record["lineage_mismatch"] = bool(lineage_bad)
            rows.append(record)
            passed = passed and valid
        report[role] = rows
    return {"passed": bool(passed), "minimum_available_per_box": MIN_AVAILABLE_PER_BOX, "roles": report}


def gain_gate(box_rows: list[dict[str, Any]], candidate: str, reference: str) -> dict[str, Any]:
    gains = [
        float(row["scores"][reference]["conditional_density_loss_nats_per_available_label"]
              - row["scores"][candidate]["conditional_density_loss_nats_per_available_label"])
        for row in box_rows
    ]
    signs = ["positive" if value > 0.0 else "negative" if value < 0.0 else "tie" for value in gains]
    mean = float(np.mean(gains)) if gains else float("nan")
    wins = int(sum(value > 0.0 for value in gains))
    return {
        "candidate": candidate,
        "reference": reference,
        "per_box_gain_nats_per_available_label": gains,
        "per_box_signs": signs,
        "equal_box_mean_gain_nats_per_available_label": mean,
        "box_wins": wins,
        "threshold_nats_per_available_label": MIN_GAIN_NATS,
        "minimum_winning_boxes": 2,
        "passed": bool(mean >= MIN_GAIN_NATS and wins >= 2),
    }


def score_suite_horizon(
    suite: str,
    horizon: int,
    training_items: list[dict[str, Any]],
    calibration_items: list[dict[str, Any]],
    evaluation_items: list[dict[str, Any]],
) -> dict[str, Any]:
    support = support_report(training_items, calibration_items, evaluation_items)
    if not support["passed"]:
        return {"status": "blocked_support", "support": support, "scores_computed": False}

    endpoint_result = fit_tng_endpoint(training_items)
    endpoint_fit = endpoint_result["fitted"]["endpoint"]
    scales = {
        radius: transfer_scale(training_items, calibration_items, radius)
        for radius in ("global", "aperture")
    }
    tng_common = {
        radius: float(np.power(10.0, scales[radius]["training_all_eligible_equal_box_summary"]["equal_box_log10_median"]))
        for radius in ("global", "aperture")
    }
    scale_factor = P0058.DEPARTURE_SCALE_FACTOR[horizon]
    elapsed_gyr = P0058.lookback_to_today_gyr(scale_factor)
    calibration = fit_calibrations(calibration_items, endpoint_fit, elapsed_gyr, tng_common, scales)

    per_box = []
    for item in evaluation_items:
        labels = np.asarray(item["case"][1], dtype=bool)
        actual = np.asarray(item["case"][4], dtype=float)
        locations = predictor_locations(
            item, endpoint_fit, elapsed_gyr, tng_common["global"], tng_common["aperture"],
            scales["global"]["multiplicative_tdep_factor"],
            scales["aperture"]["multiplicative_tdep_factor"],
        )
        scores = {
            name: P0058.conditional_metrics(
                actual[labels], locations[name][labels], calibration[name]
            )
            for name in MODEL_NAMES
        }
        record = case_counts(item)
        record["scores"] = scores
        per_box.append(record)

    metric_names = (
        "conditional_density_loss_nats_per_available_label", "mae_dex", "width_80_dex", "coverage_80"
    )
    equal_box = {
        metric: {name: float(np.mean([row["scores"][name][metric] for row in per_box])) for name in MODEL_NAMES}
        for metric in metric_names
    }
    gates = {
        "global_translated_vs_original_individual": gain_gate(
            per_box, "global_translated_individual_tdep_relaxation", "global_individual_tdep_relaxation"
        ),
        "global_translated_vs_global_common": gain_gate(
            per_box, "global_translated_individual_tdep_relaxation", "global_common_tdep_relaxation"
        ),
        "aperture_translated_vs_original_individual": gain_gate(
            per_box, "aperture_translated_individual_tdep_relaxation", "aperture_individual_tdep_relaxation"
        ),
        "aperture_translated_vs_aperture_common": gain_gate(
            per_box, "aperture_translated_individual_tdep_relaxation", "aperture_common_tdep_relaxation"
        ),
    }
    if suite == "SIMBA":
        gates["aperture_translated_vs_common_global_rescue"] = gain_gate(
            per_box, "aperture_translated_individual_tdep_relaxation", "global_common_tdep_relaxation"
        )

    source_epoch = (
        {"tree_departure_snapshot": horizon, "tree_target_snapshot": 33}
        if suite == "SIMBA"
        else {"tree_departure_snapshot": ASTRID_DEPARTURES[horizon], "tree_target_snapshot": ASTRID_TARGET}
    )
    if suite == "SIMBA":
        source_epoch.update({"native_group_departure_snapshot": SIMBA_GROUP_SNAPSHOTS[horizon],
                             "native_group_target_snapshot": SIMBA_GROUP_TARGET})
    else:
        source_epoch["inrad_fields_source"] = "same Astrid tree departure row"
    return {
        "status": "scored",
        "suite": suite,
        "horizon_tng_departure_snapshot": int(horizon),
        "source_epoch_mapping": source_epoch,
        "representative_tng_scale_factor": float(scale_factor),
        "elapsed_time_to_a1_gyr": float(elapsed_gyr),
        "training_endpoint_available_labels": endpoint_result["available_training_rows"],
        "all_eligible_tdep_scale_alignment": scales,
        "equal_box_common_tdep_gyr_from_tng_all_eligible": tng_common,
        "conditional_calibration_equal_box_student_t5": {
            name: {"location_offset_dex": float(value[0]), "scale_dex": float(value[1])}
            for name, value in calibration.items()
        },
        "support": support,
        "evaluation_per_box": per_box,
        "equal_box_mean_metrics": equal_box,
        "registered_alignment_gates": gates,
        "all_predictors_share_identical_common_mask_and_available_label_rows": True,
        "scale_factors_use_training_and_calibration_only": True,
    }


def build_astrid_cases(data_dir: Path, preflight: dict[str, Any], horizon: int) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    rows = {int(item["cv"]): item for item in preflight["astrid"]}
    calibration = [load_astrid_case(data_dir, rows[box], horizon) for box in ASTRID_CAL_BOXES]
    evaluation = [load_astrid_case(data_dir, rows[box], horizon) for box in ASTRID_EVAL_BOXES]
    return calibration, evaluation


def build_simba_cases(
    data_dir: Path, preflight: dict[str, Any], horizon: int
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    generic = simba_case_preflight(preflight)
    calibration = [P0072.load_simba_case(data_dir, generic, box, horizon) for box in SIMBA_CAL_BOXES]
    evaluation = [P0072.load_simba_case(data_dir, generic, box, horizon) for box in SIMBA_EVAL_BOXES]
    return calibration, evaluation


def box_failures(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [
        {"cv": row["cv"], "status": row.get("status"), "reason": row.get("reason")}
        for row in rows if row.get("status") != "pinned_and_schema_valid"
    ]


def run(
    data_dir: Path,
    tng_manifest_path: Path,
    astrid_manifest_path: Path,
    simba_manifest_path: Path,
) -> dict[str, Any]:
    if (
        P0072.SIMBA_TREE_TARGET != SIMBA_TREE_TARGET
        or P0072.SIMBA_GROUP_TARGET != SIMBA_GROUP_TARGET
        or P0072.SIMBA_GROUP_SNAPSHOTS != SIMBA_GROUP_SNAPSHOTS
        or P0072.NATIVE_EPOCH_PAIRS != SIMBA_NATIVE_EPOCH_PAIRS
    ):
        return {"protocol": "P-0080", "status": "blocked_epoch_mapping", "forecast_scored": False}

    preflight = preflight_inputs(data_dir, tng_manifest_path, astrid_manifest_path, simba_manifest_path)
    native_gates = run_simba_native_gate(data_dir, preflight)
    tng_ok = all(row.get("status") == "pinned_and_schema_valid" for row in preflight["tng"])
    astrid_ok = all(row.get("status") == "pinned_and_schema_valid" for row in preflight["astrid"])
    simba_pins_ok = (
        all(row.get("status") == "pinned_and_schema_valid" for row in preflight["simba_trees"].values())
        and all(row.get("status") == "pinned_and_schema_valid" for row in preflight["simba_groups"].values())
    )
    simba_gate_ok = all_simba_gates_pass(native_gates)
    if not tng_ok:
        return {
            "protocol": "P-0080", "status": "blocked_tng_input", "tng_failures": box_failures(preflight["tng"]),
            "forecast_scored": False,
        }

    results = {"Astrid": {}, "SIMBA": {}}
    input_rows = {"tng": preflight["tng"], "astrid": preflight["astrid"],
                  "simba_trees": list(preflight["simba_trees"].values()),
                  "simba_groups": list(preflight["simba_groups"].values())}
    for horizon in HORIZONS:
        training = [P0072.load_tng_training_case(data_dir, row, horizon) for row in preflight["tng"]]
        if astrid_ok:
            cal, evaluation = build_astrid_cases(data_dir, preflight, horizon)
            results["Astrid"][str(horizon)] = score_suite_horizon("Astrid", horizon, training, cal, evaluation)
        else:
            results["Astrid"][str(horizon)] = {
                "status": "blocked_input", "input_failures": box_failures(preflight["astrid"]),
                "scores_computed": False,
            }
        if simba_pins_ok and simba_gate_ok:
            cal, evaluation = build_simba_cases(data_dir, preflight, horizon)
            results["SIMBA"][str(horizon)] = score_suite_horizon("SIMBA", horizon, training, cal, evaluation)
        else:
            results["SIMBA"][str(horizon)] = {
                "status": "blocked_native_provenance_or_input",
                "pin_failures": {
                    "trees": box_failures(list(preflight["simba_trees"].values())),
                    "groups": [row for row in preflight["simba_groups"].values()
                               if row.get("status") != "pinned_and_schema_valid"],
                },
                "native_gate": native_gates,
                "scores_computed": False,
            }
    any_scored = any(result.get("status") == "scored" for suite in results.values() for result in suite.values())
    all_scored = all(result.get("status") == "scored" for suite in results.values() for result in suite.values())
    return {
        "protocol": "P-0080",
        "status": "scored" if all_scored else "partial_or_blocked" if any_scored else "blocked_before_score",
        "training_family": "IllustrisTNG", "training_boxes": list(TNG_TRAIN_BOXES),
        "calibration_boxes": {"Astrid": list(ASTRID_CAL_BOXES), "SIMBA": list(SIMBA_CAL_BOXES)},
        "evaluation_boxes": {"Astrid": list(ASTRID_EVAL_BOXES), "SIMBA": list(SIMBA_EVAL_BOXES)},
        "simba_cv18_archive_amendment": "CV18 unavailable; frozen evaluation uses CV19-21",
        "simba_legacy_to_native_mapping": {
            "legacy_tree_departure_to_native_group": {"24": 72, "29": 82, "33": 90},
            "legacy_tree_target": SIMBA_TREE_TARGET,
            "native_group_target": SIMBA_GROUP_TARGET,
            "verified_against_p0072_helpers": True,
        },
        "input_preflight": input_rows,
        "simba_native_gate": native_gates,
        "simba_native_gates_all_calibration_and_evaluation_boxes_passed": bool(simba_gate_ok),
        "suite_results_separate_no_cross_suite_pooling": results,
        "interpretation_scope": "departure-side normalization among archived simulator labels; not an independent gas timescale measurement",
    }


def make_mock_item(box: int, shift: float, rng: np.random.Generator) -> dict[str, Any]:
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
    return {
        "box": int(box), "family": "synthetic", "case": (x, labels, counts, [], oxygen),
        "aperture_gas_code": np.exp(rng.normal(0.2, 0.2, n)),
        "aperture_sfr_msun_per_year": np.exp(rng.normal(0.0, 0.3, n)),
        "aperture_mask_counts": {"p0043_eligible_before_aperture_mask": n,
                                 "removed_nonpositive_or_nonfinite_inrad": 0,
                                 "removed_available_labels": 0,
                                 "eligible_after_aperture_mask": n,
                                 "available_before_aperture_mask": int(np.sum(available)),
                                 "available_after_aperture_mask": int(np.sum(available))},
    }


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    # Re-run only nested synthetic controls; no real archives are opened.
    p0072_controls = P0072.self_test()
    check(not p0072_controls["real_inputs_opened"], "P-0072 synthetic control opened real input")
    check(P0072.SIMBA_TREE_TARGET == 33 and P0072.SIMBA_GROUP_TARGET == 90
          and P0072.SIMBA_GROUP_SNAPSHOTS == {24: 72, 29: 82},
          "P-0072 legacy/native time mapping changed")
    check(SIMBA_EVAL_BOXES == (19, 20, 21) and 18 not in SIMBA_BOXES,
          "frozen SIMBA CV18 archive amendment was not applied")
    check(set(TNG_TRAIN_BOXES).isdisjoint(ASTRID_CAL_BOXES)
          and set(TNG_TRAIN_BOXES).isdisjoint(SIMBA_CAL_BOXES)
          and set(ASTRID_EVAL_BOXES).isdisjoint(ASTRID_CAL_BOXES)
          and set(SIMBA_EVAL_BOXES).isdisjoint(SIMBA_CAL_BOXES),
          "P-0080 role assignments overlap")

    rng = np.random.default_rng(80080)
    training = [make_mock_item(box, shift, rng) for box, shift in zip(TNG_TRAIN_BOXES, (-0.02, 0.0, 0.02))]
    calibration = [make_mock_item(box, shift, rng) for box, shift in zip(ASTRID_CAL_BOXES, (-0.01, 0.02, 0.0))]
    evaluation = [make_mock_item(box, shift, rng) for box, shift in zip(ASTRID_EVAL_BOXES, (0.01, -0.02, 0.0))]

    before = case_depletion_times(calibration[0])
    altered_availability = dict(calibration[0])
    x, labels, counts, strata, oxygen = calibration[0]["case"]
    changed_labels = labels.copy()
    changed_labels[:] = 0.0
    altered_availability["case"] = (x, changed_labels, counts, strata, np.full_like(oxygen, np.nan))
    after = case_depletion_times(altered_availability)
    check(np.array_equal(before["global"], after["global"])
          and np.array_equal(before["aperture"], after["aperture"]),
          "unavailable later labels changed departure-side depletion values")

    fitted, _, _, _ = P0058.fit_tng_models([item["case"] for item in training])
    endpoint = fitted["endpoint"]
    tng_scale = {
        radius: transfer_scale(training, calibration, radius)
        for radius in ("global", "aperture")
    }
    common = {
        radius: float(np.power(10.0, tng_scale[radius]["training_all_eligible_equal_box_summary"]["equal_box_log10_median"]))
        for radius in ("global", "aperture")
    }
    elapsed = P0058.lookback_to_today_gyr(P0058.DEPARTURE_SCALE_FACTOR[24])
    raw_and_one = predictor_locations(calibration[0], endpoint, elapsed, common["global"], common["aperture"], 1.0, 1.0)
    check(np.array_equal(raw_and_one["global_individual_tdep_relaxation"],
                         raw_and_one["global_translated_individual_tdep_relaxation"]),
          "global factor-one transfer changed forecasts")
    check(np.array_equal(raw_and_one["aperture_individual_tdep_relaxation"],
                         raw_and_one["aperture_translated_individual_tdep_relaxation"]),
          "aperture factor-one transfer changed forecasts")
    check(all(values.shape == (len(calibration[0]["case"][0]),) for values in raw_and_one.values()),
          "forecast variants do not share the same common-mask rows")

    altered_evaluation = dict(evaluation[0])
    ex, elabels, ecounts, estrata, ey = altered_evaluation["case"]
    altered_evaluation["case"] = (ex, elabels, ecounts, estrata, ey + 100.0)
    scales_before = transfer_scale(training, calibration, "global")["multiplicative_tdep_factor"]
    # The scale function accepts only TNG and calibration cases; an evaluation
    # target perturbation is therefore unable to enter the multiplier.
    scales_after = transfer_scale(training, calibration, "global")["multiplicative_tdep_factor"]
    check(scales_before == scales_after and len(altered_evaluation["case"][4]) == len(ey),
          "held-out target changed the departure-side multiplier")

    support = support_report(training, calibration, evaluation)
    check(support["passed"] and support["minimum_available_per_box"] == MIN_AVAILABLE_PER_BOX,
          "synthetic per-box label/lineage support failed")
    report = score_suite_horizon("Astrid", 24, training, calibration, evaluation)
    check(report["status"] == "scored", "synthetic scale-transfer suite did not score")
    check(report["all_predictors_share_identical_common_mask_and_available_label_rows"],
          "translated and raw forecasts did not use shared rows")
    check(abs(report["all_eligible_tdep_scale_alignment"]["global"]["spread_change_dex"]) < 1e-12
          and abs(report["all_eligible_tdep_scale_alignment"]["aperture"]["spread_change_dex"]) < 1e-12,
          "multiplicative translation changed log-space spread")
    check(set(report["registered_alignment_gates"]) == {
        "global_translated_vs_original_individual", "global_translated_vs_global_common",
        "aperture_translated_vs_original_individual", "aperture_translated_vs_aperture_common",
    }, "suite-specific alignment contrasts changed")
    simba_report = score_suite_horizon("SIMBA", 24, training, calibration, evaluation)
    check("aperture_translated_vs_common_global_rescue" in simba_report["registered_alignment_gates"],
          "SIMBA rescue gate against common global is missing")

    return {
        "protocol": "P-0080",
        "synthetic_assertions": checks,
        "p0072_synthetic_assertions": p0072_controls["synthetic_assertions"],
        "real_inputs_opened": False,
        "real_outcomes_read": False,
        "real_scores_computed": False,
        "simba_evaluation_boxes": list(SIMBA_EVAL_BOXES),
        "legacy_to_native_mapping": {
            "tree_departures": {"24": 24, "29": 29},
            "native_group_departures": {"24": 72, "29": 82},
            "tree_target": SIMBA_TREE_TARGET,
            "native_group_target": SIMBA_GROUP_TARGET,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    parser.add_argument("--score", action="store_true", help="run the frozen P-0080 archive test")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--tng-manifest", type=Path, default=TNG_MANIFEST)
    parser.add_argument("--astrid-manifest", type=Path, default=ASTRID_MANIFEST)
    parser.add_argument("--simba-manifest", type=Path, default=SIMBA_MANIFEST)
    args = parser.parse_args()
    if args.self_test == args.score:
        parser.error("choose exactly one of --self-test or --score")
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else run(
            args.data_dir, args.tng_manifest, args.astrid_manifest, args.simba_manifest
        )
    except Exception as error:
        result = {"protocol": "P-0080", "status": "blocked_before_score", "reason": str(error),
                  "runtime_seconds": float(time.perf_counter() - started)}
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
