#!/usr/bin/env python3
"""P-0072 frozen TNG-to-SIMBA matched-aperture oxygen transport test.

``--self-test`` uses synthetic arrays only. ``--score`` first verifies every
TNG input and runs the full P-0068 exact-row native-field gate for SIMBA
CV12-17 at snapshots 24/29/33 against groups 072/082/090. It scores neither
horizon unless all six boxes pass every pin and epoch gate.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import time
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
TNG_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
SIMBA_MANIFEST = ROOT / "research" / "camels-simba-aperture-hashes.json"
TNG_TRAIN_BOXES = (0, 1, 2)
SIMBA_CAL_BOXES = (12, 13, 14)
SIMBA_EVAL_BOXES = (15, 16, 17)
SIMBA_BOXES = (*SIMBA_CAL_BOXES, *SIMBA_EVAL_BOXES)
HORIZONS = (24, 29)
SIMBA_GROUP_SNAPSHOTS = {24: 72, 29: 82}
SIMBA_TREE_TARGET = 33
SIMBA_GROUP_TARGET = 90
NATIVE_EPOCH_PAIRS = (
    (24, SIMBA_GROUP_SNAPSHOTS[24]),
    (29, SIMBA_GROUP_SNAPSHOTS[29]),
    (SIMBA_TREE_TARGET, SIMBA_GROUP_TARGET),
)
SNAPSHOT_COUNT = 34
SIMBA_ELEMENT_ORDER = ("H", "He", "C", "N", "O", "Ne", "Mg", "Si", "S", "Ca", "Fe")
H_INDEX = SIMBA_ELEMENT_ORDER.index("H")
O_INDEX = SIMBA_ELEMENT_ORDER.index("O")


def load_neighbor(module_name: str, file_name: str):
    source = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


# Reuse the frozen P-0068 row/identity/field gate and P-0065 ancestry,
# aperture-mask, calibration, prediction and scoring implementations.
PROVENANCE = load_neighbor("asap_p0072_p0068", "camels-simba-tree-provenance.py")
APERTURE = load_neighbor("asap_p0072_p0065", "camels-aperture-relaxation.py")
CAMELS = APERTURE.CAMELS
AVAILABILITY = APERTURE.AVAILABILITY


def tree_name(box: int) -> str:
    return f"camels-simba-cv{box}-tree.hdf5"


def group_name(box: int, snapshot: int) -> str:
    return f"camels-simba-cv{box}-groups-{snapshot:03d}.hdf5"


def expected_simba_names() -> tuple[str, ...]:
    return tuple(
        name
        for box in SIMBA_BOXES
        for name in (tree_name(box), *(group_name(box, snap) for _, snap in NATIVE_EPOCH_PAIRS))
    )


def read_manifest(path: Path) -> dict[str, str]:
    value = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{Path(path).name} must be a basename-to-SHA256 object")
    result = {}
    for name, digest in value.items():
        if not isinstance(name, str) or not isinstance(digest, str) or len(digest) != 64:
            raise ValueError(f"{Path(path).name} contains a malformed filename/SHA-256 entry")
        int(digest, 16)
        result[name] = digest.lower()
    return result


def digest_and_schema(path: Path, expected_digest: str, schema_fn) -> dict[str, Any]:
    actual = APERTURE.sha256_file(path)
    if actual != expected_digest:
        raise ValueError(f"{path.name} input SHA-256 mismatch")
    schema = schema_fn(path)
    return {"file": path.name, "sha256": actual, "schema": schema}


def inspect_simba_tree_model_schema(path: Path) -> dict[str, Any]:
    """Check only the tree ancestry/aperture shapes and snapshot labels."""
    h5py = CAMELS.h5py
    required = (
        "SubhaloID", "FirstProgenitorID", "DescendantID", "SnapNum", "SubfindID",
        "SubhaloIDMostbound", "SubhaloPos",
        "SubhaloMassType", "SubhaloSFR", "SubhaloGasMetalFractionsSfrWeighted",
        "SubhaloMassInRadType", "SubhaloSFRinRad",
    )
    with h5py.File(path, "r") as source:
        missing = [field for field in required if field not in source]
        if missing:
            raise ValueError(f"{path.name} lacks forecast/lineage fields {missing}")
        rows = int(source["SubhaloID"].shape[0])
        expected = {
            "SubhaloID": (rows,), "FirstProgenitorID": (rows,), "DescendantID": (rows,),
            "SnapNum": (rows,), "SubfindID": (rows,), "SubhaloIDMostbound": (rows,),
            "SubhaloPos": (rows, 3), "SubhaloMassType": (rows, 6),
            "SubhaloSFR": (rows,),
            "SubhaloGasMetalFractionsSfrWeighted": (rows, len(SIMBA_ELEMENT_ORDER)),
            "SubhaloMassInRadType": (rows, 6), "SubhaloSFRinRad": (rows,),
        }
        schema = {}
        for field, shape in expected.items():
            dataset = source[field]
            if dataset.shape != shape:
                raise ValueError(f"{path.name} has unexpected {field} shape {dataset.shape}")
            schema[field] = {"shape": list(dataset.shape), "dtype": str(dataset.dtype)}
        for field in ("SubhaloID", "FirstProgenitorID", "DescendantID", "SnapNum", "SubfindID",
                      "SubhaloIDMostbound"):
            if source[field].dtype.kind not in "iu":
                raise ValueError(f"{path.name} {field} must be integer-valued")
        for field in ("SubhaloPos", "SubhaloMassType", "SubhaloSFR", "SubhaloMassInRadType",
                      "SubhaloSFRinRad", "SubhaloGasMetalFractionsSfrWeighted"):
            if source[field].dtype.kind not in "fiu":
                raise ValueError(f"{path.name} {field} must be numeric")
        snapshots = np.asarray(source["SnapNum"][:])
        if not np.array_equal(np.unique(snapshots), np.arange(SNAPSHOT_COUNT)):
            raise ValueError(f"{path.name} does not contain snapshots 0 through {SNAPSHOT_COUNT - 1}")
    return {
        "rows": rows,
        "snapshot_count": SNAPSHOT_COUNT,
        "snapshot_range": [0, SNAPSHOT_COUNT - 1],
        "sfr_weighted_element_order": list(SIMBA_ELEMENT_ORDER),
        "hydrogen_index": H_INDEX,
        "oxygen_index": O_INDEX,
        "required_schema": schema,
        "science_values_loaded": False,
    }


def preflight_inputs(data_dir: Path, tng_manifest_path: Path, simba_manifest_path: Path) -> dict[str, Any]:
    tng_names = tuple(f"camels-tng-cv{box}-tree.hdf5" for box in TNG_TRAIN_BOXES)
    try:
        tng_hashes = read_manifest(tng_manifest_path)
        simba_hashes = read_manifest(simba_manifest_path)
    except Exception as error:
        return {"ok": False, "manifest_error": str(error), "tng": [], "simba_trees": [], "simba_groups": []}

    tng = []
    for box, name in zip(TNG_TRAIN_BOXES, tng_names):
        path = Path(data_dir) / name
        try:
            expected = tng_hashes[name]
            row = digest_and_schema(path, expected, lambda p: APERTURE.inspect_schema(p, "IllustrisTNG", SNAPSHOT_COUNT))
            row.update({"cv": int(box), "family": "IllustrisTNG", "status": "pinned_and_schema_valid"})
        except Exception as error:
            row = {"cv": int(box), "file": name, "status": "blocked", "reason": str(error)}
        tng.append(row)

    simba_trees: dict[int, dict[str, Any]] = {}
    simba_groups: dict[tuple[int, int], dict[str, Any]] = {}
    for box in SIMBA_BOXES:
        name = tree_name(box)
        path = Path(data_dir) / name
        try:
            expected = simba_hashes[name]
            row = digest_and_schema(path, expected, inspect_simba_tree_model_schema)
            row.update({"cv": int(box), "family": "SIMBA", "status": "pinned_and_schema_valid"})
        except Exception as error:
            row = {"cv": int(box), "file": name, "status": "blocked", "reason": str(error)}
        simba_trees[box] = row

        for departure, snap in NATIVE_EPOCH_PAIRS:
            catalog_name = group_name(box, snap)
            catalog_path = Path(data_dir) / catalog_name
            try:
                expected = simba_hashes[catalog_name]
                schema = PROVENANCE.inspect_group(catalog_path, expected, departure)
                row = {"file": catalog_name, "sha256": schema["sha256"], "schema": schema}
                row.update({"cv": int(box), "departure_snapshot": departure, "group_snapshot": snap,
                            "status": "pinned_and_schema_valid"})
            except Exception as error:
                row = {"cv": int(box), "file": catalog_name, "departure_snapshot": departure,
                       "group_snapshot": snap, "status": "blocked", "reason": str(error)}
            simba_groups[(box, departure)] = row
    return {
        "ok": all(item.get("status") == "pinned_and_schema_valid" for item in tng)
        and all(item.get("status") == "pinned_and_schema_valid" for item in simba_trees.values())
        and all(item.get("status") == "pinned_and_schema_valid" for item in simba_groups.values()),
        "tng": tng,
        "simba_trees": simba_trees,
        "simba_groups": simba_groups,
        "simba_manifest_extra_names": sorted(set(simba_hashes) - set(expected_simba_names())),
    }


def load_native_gate_tree(path: Path) -> dict[str, np.ndarray]:
    h5py = CAMELS.h5py
    with h5py.File(path, "r") as source:
        return {field: source[field][:] for field in PROVENANCE.TREE_FIELDS}


def load_native_group(path: Path) -> dict[str, np.ndarray]:
    h5py = CAMELS.h5py
    with h5py.File(path, "r") as source:
        group = source["Subhalo"]
        return {field: group[field][:] for field in PROVENANCE.GROUP_FIELDS}


def run_native_gates(data_dir: Path, preflight: dict[str, Any]) -> list[dict[str, Any]]:
    reports = []
    for box in SIMBA_BOXES:
        tree_meta = preflight["simba_trees"][box]
        epoch_reports = []
        if tree_meta.get("status") != "pinned_and_schema_valid":
            for departure, snap in NATIVE_EPOCH_PAIRS:
                epoch_reports.append({
                    "departure_snapshot": departure,
                    "group_snapshot": snap,
                    "status": "blocked_tree_pin_or_schema",
                    "reason": tree_meta.get("reason", "tree pin/schema failed"),
                    "epoch_usable_copy_gate_passed": False,
                })
        else:
            try:
                tree = load_native_gate_tree(Path(data_dir) / tree_name(box))
            except Exception as error:
                for departure, snap in NATIVE_EPOCH_PAIRS:
                    epoch_reports.append({
                        "departure_snapshot": departure,
                        "group_snapshot": snap,
                        "status": "failed_tree_load",
                        "reason": str(error),
                        "epoch_usable_copy_gate_passed": False,
                    })
                reports.append({"family": "SIMBA", "cv": int(box), "epochs": epoch_reports,
                                "all_three_epochs_passed": False})
                continue
            for departure, snap in NATIVE_EPOCH_PAIRS:
                group_meta = preflight["simba_groups"][(box, departure)]
                if group_meta.get("status") != "pinned_and_schema_valid":
                    epoch_reports.append({
                        "departure_snapshot": departure,
                        "group_snapshot": snap,
                        "status": "blocked_group_pin_or_schema",
                        "reason": group_meta.get("reason", "group pin/schema failed"),
                        "epoch_usable_copy_gate_passed": False,
                    })
                    continue
                try:
                    group = load_native_group(Path(data_dir) / group_name(box, snap))
                    detail = PROVENANCE.audit_epoch(
                        tree,
                        group,
                        departure,
                        group_meta["schema"]["header"]["BoxSize_ckpc_h"],
                    )
                    shared_rows = int(detail["unique_exact_native_rows_compared"])
                    passed = bool(detail["epoch_usable_copy_gate_passed"] and shared_rows > 0)
                    detail["nonempty_shared_exact_rows_gate_passed"] = bool(shared_rows > 0)
                    epoch_reports.append({
                        "departure_snapshot": departure,
                        "group_snapshot": snap,
                        "status": "passed" if passed else "failed_native_comparison",
                        "epoch_usable_copy_gate_passed": passed,
                        "audit": detail,
                    })
                except Exception as error:
                    epoch_reports.append({
                        "departure_snapshot": departure,
                        "group_snapshot": snap,
                        "status": "failed_native_comparison",
                        "reason": str(error),
                        "epoch_usable_copy_gate_passed": False,
                    })
        passed = len(epoch_reports) == 3 and all(
            item.get("epoch_usable_copy_gate_passed", False) for item in epoch_reports
        )
        reports.append({
            "family": "SIMBA",
            "cv": int(box),
            "epochs": epoch_reports,
            "all_three_epochs_passed": bool(passed),
        })
    return reports


def all_native_gates_pass(reports: list[dict[str, Any]]) -> bool:
    by_box = {int(item["cv"]): item for item in reports}
    return len(reports) == len(SIMBA_BOXES) and set(by_box) == set(SIMBA_BOXES) and all(
        by_box[box].get("all_three_epochs_passed", False) for box in SIMBA_BOXES
    )


def report_gate_failures(reports: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [
        {"cv": item["cv"], "departure_snapshot": epoch["departure_snapshot"],
         "group_snapshot": epoch["group_snapshot"], "status": epoch["status"],
         "reason": epoch.get("reason")}
        for item in reports for epoch in item["epochs"]
        if not epoch.get("epoch_usable_copy_gate_passed", False)
    ]


def load_tng_training_case(data_dir: Path, input_row: dict[str, Any], horizon: int) -> dict[str, Any]:
    box = int(input_row["cv"])
    path = Path(data_dir) / input_row["file"]
    arrays, digest, _schema = CAMELS.load_checked_tree(
        path, input_row["sha256"], "IllustrisTNG", SNAPSHOT_COUNT
    )
    with CAMELS.h5py.File(path, "r") as source:
        native_ids = source["SubhaloID"][:]
        descendants = source["DescendantID"][:]
        departure_rows, _ = APERTURE.independently_selected_departure_rows(arrays, horizon)
        aperture_gas = np.asarray(source["SubhaloMassInRadType"][departure_rows, 0], dtype=float)
        aperture_sfr = np.asarray(source["SubhaloSFRinRad"][departure_rows], dtype=float)
    case = AVAILABILITY.prepare(arrays, descendants, horizon, target_snapshot=33, include_oxygen=True)
    aligned = APERTURE.align_native_apertures(
        case, arrays, native_ids, departure_rows, aperture_gas, aperture_sfr, horizon
    )
    aligned.update({"box": box, "family": "IllustrisTNG", "source_sha256": digest})
    return aligned


def load_simba_tree_arrays(
    path: Path,
) -> tuple[tuple[np.ndarray, ...], np.ndarray, np.ndarray, np.ndarray]:
    """Load model ancestry/features after all P-0068 gates have passed."""
    h5py = CAMELS.h5py
    field_order = (
        "SubhaloID", "FirstProgenitorID", "SnapNum", "SubhaloMassType", "SubhaloSFR",
        "SubhaloGasMetalFractionsSfrWeighted",
    )
    with h5py.File(path, "r") as source:
        elements = source["SubhaloGasMetalFractionsSfrWeighted"]
        if elements.shape[1] != len(SIMBA_ELEMENT_ORDER):
            raise ValueError("SIMBA feature element width changed after provenance preflight")
        arrays = tuple(source[field][:] for field in field_order)
        native_ids = source["SubhaloID"][:]
        descendants = source["DescendantID"][:]
        subfind_ids = source["SubfindID"][:]
    return arrays, descendants, subfind_ids, native_ids


def prepare_simba_source_case(
    arrays: tuple[np.ndarray, ...],
    descendants: np.ndarray,
    tree_departure: int,
    prepare_fn=None,
) -> tuple:
    """Use legacy tree snapshot labels, independently of native group epochs."""
    if tree_departure not in HORIZONS:
        raise ValueError(f"unsupported legacy SIMBA departure snapshot {tree_departure}")
    prepare = AVAILABILITY.prepare if prepare_fn is None else prepare_fn
    return prepare(
        arrays,
        descendants,
        int(tree_departure),
        target_snapshot=SIMBA_TREE_TARGET,
        include_oxygen=True,
    )


def gather_native_apertures(
    tree_subfind_ids: np.ndarray,
    source_rows: np.ndarray,
    group_mass_inrad: np.ndarray,
    group_sfr_inrad: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Gather group-catalog apertures by exact native row for one departure."""
    subfind_ids = np.asarray(tree_subfind_ids, dtype=np.int64)
    source_rows = np.asarray(source_rows, dtype=np.int64)
    gas = np.asarray(group_mass_inrad, dtype=float)
    sfr = np.asarray(group_sfr_inrad, dtype=float)
    if subfind_ids.ndim != 1 or source_rows.ndim != 1:
        raise ValueError("Subfind IDs and source rows must be vectors")
    if gas.ndim != 2 or gas.shape[1] != 6 or sfr.shape != (gas.shape[0],):
        raise ValueError("native InRad catalogues must have (N,6) mass and (N,) SFR shapes")
    if np.any(source_rows < 0) or np.any(source_rows >= len(subfind_ids)):
        raise ValueError("P-0065 source row is outside the SIMBA tree")
    native_rows = subfind_ids[source_rows]
    if np.any(native_rows < 0) or np.any(native_rows >= len(gas)):
        raise ValueError("SIMBA SubfindID is outside the current native group catalogue")
    if native_rows.size and len(np.unique(native_rows)) != native_rows.size:
        raise ValueError("SIMBA departure rows do not map uniquely to native group rows")
    return native_rows, gas[native_rows, 0].copy(), sfr[native_rows].copy()


def load_simba_case(
    data_dir: Path,
    preflight: dict[str, Any],
    box: int,
    horizon: int,
) -> dict[str, Any]:
    tree_path = Path(data_dir) / tree_name(box)
    arrays, descendants, subfind_ids, native_ids = load_simba_tree_arrays(tree_path)
    if subfind_ids.shape != arrays[0].shape:
        raise ValueError(f"SIMBA CV{box} SubfindID and ancestry rows are not aligned")
    # Ancestry and source features use the legacy tree epochs (24/29 -> 33).
    # The current native catalogues use the corresponding snapshots 72/82.
    tree_departure = horizon
    base_case = prepare_simba_source_case(arrays, descendants, tree_departure)
    source_rows, _independent_features = APERTURE.independently_selected_departure_rows(arrays, tree_departure)
    # Snapshot 72/82 correspond to departures 24/29. Use the fixed registry
    # to avoid deriving an epoch from a filename or model output.
    group_snap = SIMBA_GROUP_SNAPSHOTS[horizon]
    group_path = Path(data_dir) / group_name(box, group_snap)
    with CAMELS.h5py.File(group_path, "r") as source:
        subhalo = source["Subhalo"]
        mass_all = np.asarray(subhalo["SubhaloMassInRadType"][:], dtype=float)
        sfr_all = np.asarray(subhalo["SubhaloSFRinRad"][:], dtype=float)
    native_rows, aperture_gas, aperture_sfr = gather_native_apertures(
        subfind_ids, source_rows, mass_all, sfr_all
    )
    aligned = APERTURE.align_native_apertures(
        base_case, arrays, native_ids, source_rows, aperture_gas, aperture_sfr, tree_departure
    )
    aligned.update({
        "box": int(box),
        "family": "SIMBA",
        "source_sha256": preflight["simba_trees"][box]["sha256"],
        "native_group_snapshot": int(group_snap),
        "legacy_tree_departure_snapshot": int(tree_departure),
        "legacy_tree_target_snapshot": SIMBA_TREE_TARGET,
        "native_subfind_rows_selected_count": int(native_rows.size),
        "native_gate_passed_for_all_epochs": True,
    })
    return aligned


def add_available_fractions(report: dict[str, Any]) -> None:
    for split_name in ("training", "calibration", "evaluation"):
        mapping_key = f"{split_name}_aperture_mask_counts"
        for row in report.get(mapping_key, {}).values():
            counts = row["common_aperture_mask_counts"]
            eligible = int(counts["eligible_after_aperture_mask"])
            available = int(counts["available_after_aperture_mask"])
            counts["available_fraction_after_aperture_mask"] = float(available / eligible) if eligible else None
            initial = int(counts["p0043_eligible_before_aperture_mask"])
            before_available = int(counts["available_before_aperture_mask"])
            counts["available_fraction_before_aperture_mask"] = (
                float(before_available / initial) if initial else None
            )
    for row in report.get("evaluation_per_box", []):
        eligible = int(row["eligible_after_aperture_mask"])
        available = int(row["available_labels_after_aperture_mask"])
        row["available_fraction_after_aperture_mask"] = float(available / eligible) if eligible else None


def label_simba_and_add_descriptive_persistence(report: dict[str, Any]) -> dict[str, Any]:
    report["simba_departure_snapshot"] = report.pop("astrid_departure_snapshot")
    report["aperture_definition"]["simba_native_join"] = (
        "exact departure-row SubfindID to current native group-catalog row, after all P-0068 gates pass"
    )
    report["aperture_definition"]["simba_group_snapshot_by_departure"] = {"24": 72, "29": 82}
    for row in report.get("evaluation_per_box", []):
        row["simba_cv"] = row.pop("astrid_cv")
    add_available_fractions(report)
    gains = [
        float(row["scores"]["persistence"]["conditional_density_loss_nats_per_available_label"]
              - row["scores"]["aperture_individual_tdep_relaxation"]["conditional_density_loss_nats_per_available_label"])
        for row in report.get("evaluation_per_box", [])
    ]
    report["aperture_individual_vs_persistence_descriptive"] = {
        "per_box_gain_nats_per_available_label": gains,
        "equal_box_gain_nats_per_available_label": float(np.mean(gains)) if gains else None,
        "box_wins": int(sum(value > 0.0 for value in gains)),
        "is_primary_gate": False,
    }
    report["native_provenance_gate_required_and_passed_before_fit"] = True
    return report


def score_horizon_after_native_gate(
    gate_passed: bool,
    horizon: int,
    training: list[dict[str, Any]] | None = None,
    calibration: list[dict[str, Any]] | None = None,
    evaluation: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    if not gate_passed:
        return {
            "status": "blocked_native_provenance",
            "horizon_tng_departure_snapshot": int(horizon),
            "forecast_or_score_computed": False,
        }
    if training is None or calibration is None or evaluation is None:
        raise ValueError("passed native gate requires all three prepared source splits")
    report = APERTURE.evaluate_horizon(horizon, training, calibration, evaluation)
    if report.get("status") != "scored":
        return {
            "status": "blocked_model_support",
            "horizon_tng_departure_snapshot": int(horizon),
            "support_diagnostics": report,
            "forecast_or_score_computed": False,
        }
    return label_simba_and_add_descriptive_persistence(report)


def prepare_model_cases(data_dir: Path, preflight: dict[str, Any]) -> dict[int, dict[str, list[dict[str, Any]]]]:
    cases = {horizon: {"training": [], "calibration": [], "evaluation": []} for horizon in HORIZONS}
    for horizon in HORIZONS:
        for item in preflight["tng"]:
            cases[horizon]["training"].append(load_tng_training_case(data_dir, item, horizon))
        for box in SIMBA_CAL_BOXES:
            cases[horizon]["calibration"].append(load_simba_case(data_dir, preflight, box, horizon))
        for box in SIMBA_EVAL_BOXES:
            cases[horizon]["evaluation"].append(load_simba_case(data_dir, preflight, box, horizon))
    return cases


def model_support_preflight(cases: dict[int, dict[str, list[dict[str, Any]]]]) -> dict[str, Any]:
    report = {}
    all_passed = True
    for horizon in HORIZONS:
        split_report = {}
        for split in ("training", "calibration", "evaluation"):
            per_box = []
            for item in cases[horizon][split]:
                case = item["case"]
                labels = np.asarray(case[1], dtype=float)
                counts = case[2]
                available = int(np.sum(labels.astype(bool)))
                bad_lineage = {
                    key: int(counts.get(key, 0))
                    for key in ("main_forward_only", "main_reverse_only", "reverse_duplicate_sources")
                    if int(counts.get(key, 0)) != 0
                }
                passed = available >= APERTURE.MIN_SCORED_PER_CAL_OR_EVAL_BOX and not bad_lineage
                per_box.append({
                    "cv": int(item["box"]),
                    "eligible_after_common_aperture_mask": int(labels.size),
                    "available_after_common_aperture_mask": available,
                    "available_fraction_after_common_aperture_mask": float(available / labels.size) if labels.size else None,
                    "lineage_mismatches": bad_lineage,
                    "passed": bool(passed),
                })
                all_passed = all_passed and passed
            split_report[split] = per_box
        report[str(horizon)] = split_report
    return {"passed": bool(all_passed), "minimum_available_per_box": APERTURE.MIN_SCORED_PER_CAL_OR_EVAL_BOX,
            "horizons": report}


def run(data_dir: Path, tng_manifest_path: Path, simba_manifest_path: Path) -> dict[str, Any]:
    preflight = preflight_inputs(data_dir, tng_manifest_path, simba_manifest_path)
    if "manifest_error" in preflight:
        return {
            "protocol": "P-0072",
            "status": "blocked_input_manifest",
            "reason": preflight["manifest_error"],
            "forecast_scored": False,
        }
    native_gates = run_native_gates(data_dir, preflight)
    native_ok = all_native_gates_pass(native_gates)
    all_pins_ok = preflight["ok"]
    if not native_ok or not all_pins_ok:
        failures = report_gate_failures(native_gates)
        return {
            "protocol": "P-0072",
            "status": "blocked_before_forecast",
            "reason": "every TNG pin and all three P-0068 epochs for SIMBA CV12-17 must pass",
            "native_gate": native_gates,
            "native_gate_failures": failures,
            "input_preflight": {
                "tng": preflight["tng"],
                "simba_trees": list(preflight["simba_trees"].values()),
                "simba_groups": list(preflight["simba_groups"].values()),
            },
            "no_score_at_either_horizon": True,
            "forecast_scored": False,
        }

    cases = prepare_model_cases(data_dir, preflight)
    support = model_support_preflight(cases)
    if not support["passed"]:
        return {
            "protocol": "P-0072",
            "status": "blocked_model_support",
            "reason": "at least 30 common-mask available labels and zero ancestry mismatches are required in every split and horizon",
            "native_gate": native_gates,
            "model_support": support,
            "no_score_at_either_horizon": True,
            "forecast_scored": False,
        }
    horizons = {}
    for horizon in HORIZONS:
        horizon_cases = cases[horizon]
        horizons[str(horizon)] = score_horizon_after_native_gate(
            True,
            horizon,
            horizon_cases["training"],
            horizon_cases["calibration"],
            horizon_cases["evaluation"],
        )
    return {
        "protocol": "P-0072",
        "status": "scored" if all(row.get("status") == "scored" for row in horizons.values()) else "blocked_model_support",
        "training_family": "IllustrisTNG",
        "training_boxes": list(TNG_TRAIN_BOXES),
        "calibration_family": "SIMBA",
        "calibration_boxes": list(SIMBA_CAL_BOXES),
        "evaluation_family": "SIMBA",
        "evaluation_boxes": list(SIMBA_EVAL_BOXES),
        "simba_element_order": list(SIMBA_ELEMENT_ORDER),
        "simba_hydrogen_index": H_INDEX,
        "simba_oxygen_index": O_INDEX,
        "input_preflight": {
            "tng": preflight["tng"],
            "simba_trees": list(preflight["simba_trees"].values()),
            "simba_groups": list(preflight["simba_groups"].values()),
        },
        "native_gate": native_gates,
        "all_six_simba_boxes_passed_all_native_epochs": True,
        "model_support": support,
        "horizons": horizons,
        "no_descendant_or_aperture_target_feature_used": True,
        "interpretation_scope": "transport conditional on labelled galaxies in released simulation merger trees",
    }


def synthetic_native_gate_fixture() -> list[dict[str, Any]]:
    element = np.array([0.70, 0.28, 0.002, 0.001, 0.005, 0.003, 0.002, 0.002, 0.002, 0.001, 0.002])
    element[-1] += 1.0 - float(np.sum(element))
    rows = 4
    group = {
        "SubhaloIDMostbound": np.array([100, 101, 102, 103], dtype=np.int64),
        "SubhaloPos": np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0], [10.0, 11.0, 12.0]]),
        "SubhaloMassType": np.ones((rows, 6), dtype=float),
        "SubhaloMassInRadType": np.ones((rows, 6), dtype=float),
        "SubhaloSFR": np.ones(rows, dtype=float),
        "SubhaloSFRinRad": np.ones(rows, dtype=float),
        "SubhaloGasMetalFractionsSfrWeighted": np.tile(element, (rows, 1)),
    }
    tree = {
        "SnapNum": np.array([24, 29, 33, 33], dtype=np.int16),
        "SubfindID": np.arange(rows, dtype=np.int64),
        "SubhaloIDMostbound": group["SubhaloIDMostbound"].copy(),
        "SubhaloPos": group["SubhaloPos"].copy(),
        "SubhaloMassType": group["SubhaloMassType"].copy(),
        "SubhaloMassInRadType": group["SubhaloMassInRadType"].copy(),
        "SubhaloSFR": group["SubhaloSFR"].copy(),
        "SubhaloSFRinRad": group["SubhaloSFRinRad"].copy(),
        "SubhaloGasMetalFractionsSfrWeighted": group["SubhaloGasMetalFractionsSfrWeighted"].copy(),
    }
    return [
        PROVENANCE.audit_epoch(tree, group, 24, 100.0),
        PROVENANCE.audit_epoch(tree, group, 29, 100.0),
        PROVENANCE.audit_epoch(tree, group, 33, 100.0),
    ]


def synthetic_hdf5_preflight() -> dict[str, Any]:
    h5py = CAMELS.h5py
    with tempfile.TemporaryDirectory(prefix="asap-p0072-") as temporary:
        tree_path = Path(temporary) / tree_name(12)
        group_path = Path(temporary) / group_name(12, 72)
        rows = SNAPSHOT_COUNT
        with h5py.File(tree_path, "w") as target:
            target.create_dataset("SubhaloID", data=np.arange(rows, dtype=np.int64))
            target.create_dataset("FirstProgenitorID", data=np.full(rows, -1, dtype=np.int64))
            target.create_dataset("DescendantID", data=np.full(rows, -1, dtype=np.int64))
            target.create_dataset("SnapNum", data=np.arange(rows, dtype=np.int16))
            target.create_dataset("SubfindID", data=np.arange(rows, dtype=np.int64))
            target.create_dataset("SubhaloIDMostbound", data=np.arange(rows, dtype=np.int64) + 10_000)
            target.create_dataset("SubhaloPos", data=np.zeros((rows, 3), dtype=np.float64))
            target.create_dataset("SubhaloMassType", data=np.ones((rows, 6), dtype=np.float64))
            target.create_dataset("SubhaloSFR", data=np.ones(rows, dtype=np.float64))
            target.create_dataset(
                "SubhaloGasMetalFractionsSfrWeighted",
                data=np.full((rows, len(SIMBA_ELEMENT_ORDER)), 1.0 / len(SIMBA_ELEMENT_ORDER)),
            )
            target.create_dataset("SubhaloMassInRadType", data=np.ones((rows, 6), dtype=np.float64))
            target.create_dataset("SubhaloSFRinRad", data=np.ones(rows, dtype=np.float64))
        with h5py.File(group_path, "w") as target:
            header = target.create_group("Header")
            header.attrs["BoxSize"] = PROVENANCE.EXPECTED_BOX_SIZE
            header.attrs["Time"] = PROVENANCE.EXPECTED_TIME[24]
            header.attrs["HubbleParam"] = PROVENANCE.EXPECTED_HUBBLE_PARAM
            subhalo = target.create_group("Subhalo")
            subhalo.create_dataset("SubhaloIDMostbound", data=np.arange(rows, dtype=np.int64) + 10_000)
            subhalo.create_dataset("SubhaloPos", data=np.zeros((rows, 3), dtype=np.float64))
            subhalo.create_dataset("SubhaloMassType", data=np.ones((rows, 6), dtype=np.float64))
            subhalo.create_dataset("SubhaloMassInRadType", data=np.ones((rows, 6), dtype=np.float64))
            subhalo.create_dataset("SubhaloSFR", data=np.ones(rows, dtype=np.float64))
            subhalo.create_dataset("SubhaloSFRinRad", data=np.ones(rows, dtype=np.float64))
            subhalo.create_dataset(
                "SubhaloGasMetalFractionsSfrWeighted",
                data=np.full((rows, len(SIMBA_ELEMENT_ORDER)), 1.0 / len(SIMBA_ELEMENT_ORDER)),
            )
        tree_schema = inspect_simba_tree_model_schema(tree_path)
        group_schema = PROVENANCE.inspect_group(group_path, APERTURE.sha256_file(group_path), 24)
        return {
            "tree_rows": tree_schema["rows"],
            "element_order": tree_schema["sfr_weighted_element_order"],
            "group_rows": group_schema["catalog_rows"],
            "group_catalog_values_read": group_schema["catalogue_values_read"],
        }


def mock_case_item(box: int, shift: float, rng: np.random.Generator) -> dict[str, Any]:
    count = 72
    x = rng.normal(size=(count, 4))
    x[:, 0] = 0.5 + 0.3 * x[:, 0]
    x[:, 1] = -0.5 + 0.4 * x[:, 1]
    x[:, 2] = 8.4 + 0.1 * x[:, 2]
    x[:, 3] = -0.4 + 0.2 * x[:, 3]
    labels = np.zeros(count, dtype=float)
    labels[:48] = 1.0
    rng.shuffle(labels)
    oxygen = np.full(count, np.nan)
    available = labels.astype(bool)
    oxygen[available] = (8.6 + shift + 0.08 * x[available, 0] - 0.05 * x[available, 1]
                         + rng.normal(0.0, 0.04, np.sum(available)))
    counts = {
        "eligible": count, "main_available": int(np.sum(available)),
        "main_unavailable": int(count - np.sum(available)), "main_forward_only": 0,
        "main_reverse_only": 0, "reverse_duplicate_sources": 0,
    }
    case = (x, labels, counts, [], oxygen)
    return {
        "box": int(box), "family": "synthetic", "case": case,
        "aperture_gas_code": np.exp(rng.normal(0.2, 0.2, count)),
        "aperture_sfr_msun_per_year": np.exp(rng.normal(0.0, 0.3, count)),
        "native_source_rows": np.arange(count),
        "aperture_mask_counts": {
            "p0043_eligible_before_aperture_mask": count,
            "removed_nonpositive_or_nonfinite_inrad": 0,
            "removed_available_labels": 0,
            "eligible_after_aperture_mask": count,
            "available_before_aperture_mask": int(np.sum(available)),
            "available_after_aperture_mask": int(np.sum(available)),
        },
    }


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    p0068_controls = PROVENANCE.self_test()
    p0065_controls = APERTURE.self_test()
    check(not p0068_controls["real_inputs_opened"] and not p0065_controls["real_inputs_opened"],
          "a reused synthetic test unexpectedly opened real inputs")

    check(set(TNG_TRAIN_BOXES).isdisjoint(SIMBA_CAL_BOXES), "TNG and SIMBA calibration boxes overlap")
    check(set(TNG_TRAIN_BOXES).isdisjoint(SIMBA_EVAL_BOXES), "TNG and SIMBA evaluation boxes overlap")
    check(set(SIMBA_CAL_BOXES).isdisjoint(SIMBA_EVAL_BOXES), "SIMBA calibration and evaluation boxes overlap")
    check(SIMBA_GROUP_SNAPSHOTS == {24: 72, 29: 82}
          and SIMBA_TREE_TARGET == 33 and SIMBA_GROUP_TARGET == 90,
          "legacy tree and native group epochs changed")
    check(SIMBA_ELEMENT_ORDER == PROVENANCE.ELEMENT_ORDER and (H_INDEX, O_INDEX) == (0, 4),
          "SIMBA H/O element order differs from P-0068")
    check(expected_simba_names()[0] == "camels-simba-cv12-tree.hdf5"
          and expected_simba_names()[-1] == "camels-simba-cv17-groups-090.hdf5"
          and len(expected_simba_names()) == 24,
          "SIMBA input basename contract changed")
    supplied_epochs = []

    def capture_prepare(_arrays, _descendants, departure, *, target_snapshot, include_oxygen):
        supplied_epochs.append((int(departure), int(target_snapshot), bool(include_oxygen)))
        return (int(departure), int(target_snapshot))

    for departure in HORIZONS:
        prepared_epochs = prepare_simba_source_case((), np.empty(0), departure, capture_prepare)
        check(prepared_epochs == (departure, SIMBA_TREE_TARGET),
              "synthetic source preparation used a native group snapshot")
    check(supplied_epochs == [(24, 33, True), (29, 33, True)],
          "legacy departure/target epochs were not the actual ancestry arguments")
    hdf5_fixture = synthetic_hdf5_preflight()
    check(hdf5_fixture["tree_rows"] == SNAPSHOT_COUNT and hdf5_fixture["group_rows"] == SNAPSHOT_COUNT,
          "synthetic HDF5 schema/header preflight failed")
    check(hdf5_fixture["element_order"] == list(SIMBA_ELEMENT_ORDER)
          and not hdf5_fixture["group_catalog_values_read"],
          "synthetic H/O order or metadata-only group check failed")

    clean_epochs = synthetic_native_gate_fixture()
    reports = [{"cv": box, "all_three_epochs_passed": all(
        epoch["epoch_usable_copy_gate_passed"] for epoch in clean_epochs
    )} for box in SIMBA_BOXES]
    check(all_native_gates_pass(reports), "synthetic all-box P-0068 gate did not pass")
    failed_reports = [dict(row) for row in reports]
    failed_reports[-1]["all_three_epochs_passed"] = False
    check(not all_native_gates_pass(failed_reports), "one failing box did not block the full run")
    blocked = score_horizon_after_native_gate(False, 24, [], [], [])
    check(blocked["status"] == "blocked_native_provenance" and not blocked["forecast_or_score_computed"],
          "native-gate failure did not short-circuit scoring")

    # Same-row native aperture mapping is exercised with intentionally permuted
    # local Subfind IDs. The values come from the group row those IDs denote.
    # Local SubfindIDs may repeat at other snapshots; uniqueness is required
    # only among the current departure rows selected for this comparison.
    subfind_ids = np.array([2, 0, 3, 2], dtype=np.int64)
    source_rows = np.array([0, 1, 2], dtype=np.int64)
    native_gas = np.array([10.0, 20.0, 30.0, 40.0])
    native_sfr = np.array([1.0, 2.0, 3.0, 4.0])
    native_mass = np.column_stack((native_gas, np.ones((4, 5))))
    mapped_rows, mapped_gas, mapped_sfr = gather_native_apertures(
        subfind_ids, source_rows, native_mass, native_sfr
    )
    check(mapped_rows.tolist() == [2, 0, 3], "exact native row IDs were not retained")
    check(mapped_gas.tolist() == [30.0, 10.0, 40.0], "native gas was not gathered by exact SubfindID")
    check(mapped_sfr.tolist() == [3.0, 1.0, 4.0], "native SFR was not gathered by exact SubfindID")

    # Fit and score the untouched P-0065 helper on synthetic cases with P-0072
    # role IDs; preserve its seven predictors and thresholds without edits.
    rng = np.random.default_rng(72065)
    training = [mock_case_item(box, shift, rng) for box, shift in zip(TNG_TRAIN_BOXES, (-0.02, 0.0, 0.02))]
    calibration = [mock_case_item(box, shift, rng) for box, shift in zip(SIMBA_CAL_BOXES, (-0.01, 0.02, 0.0))]
    evaluation = [mock_case_item(box, shift, rng) for box, shift in zip(SIMBA_EVAL_BOXES, (0.01, -0.02, 0.0))]
    scored = score_horizon_after_native_gate(True, 24, training, calibration, evaluation)
    check(scored["status"] == "scored", "synthetic P-0072 role transfer did not score")
    check([row["simba_cv"] for row in scored["evaluation_per_box"]] == list(SIMBA_EVAL_BOXES),
          "evaluation output did not retain the frozen SIMBA boxes")
    check(set(scored["conditional_calibrations_equal_box_student_t5"]) == set(APERTURE.MODEL_NAMES),
          "P-0065 model set changed during transfer")
    check(scored["models_share_identical_aperture_mask_and_case_rows"],
          "P-0065 common mask was not retained")
    check(all(row["available_fraction_after_aperture_mask"] == 48 / 72
              for row in scored["evaluation_per_box"]), "available fractions were not reported")
    support = model_support_preflight({24: {"training": training, "calibration": calibration, "evaluation": evaluation},
                                       29: {"training": training, "calibration": calibration, "evaluation": evaluation}})
    check(support["passed"] and support["minimum_available_per_box"] == 30,
          "common-mask support and lineage preflight did not pass the synthetic boxes")
    check("aperture_individual_vs_persistence_descriptive" in scored
          and not scored["aperture_individual_vs_persistence_descriptive"]["is_primary_gate"],
          "descriptive persistence contrast was not separated from primary gates")

    return {
        "protocol": "P-0072",
        "synthetic_assertions": checks,
        "real_inputs_opened": False,
        "real_native_values_read": False,
        "real_forecast_scored": False,
        "native_gate_short_circuit": True,
        "p0065_model_and_scoring_helpers_reused_unchanged": True,
        "p0068_synthetic_assertions": p0068_controls["synthetic_assertions"],
        "p0065_synthetic_assertions": p0065_controls["synthetic_assertions"],
        "synthetic_hdf5_tree_rows": hdf5_fixture["tree_rows"],
        "synthetic_hdf5_group_rows": hdf5_fixture["group_rows"],
        "training_boxes": list(TNG_TRAIN_BOXES),
        "calibration_boxes": list(SIMBA_CAL_BOXES),
        "evaluation_boxes": list(SIMBA_EVAL_BOXES),
        "simba_element_order": list(SIMBA_ELEMENT_ORDER),
        "legacy_tree_target_snapshot": SIMBA_TREE_TARGET,
        "native_group_target_snapshot": SIMBA_GROUP_TARGET,
        "legacy_departure_to_native_group_snapshot": {
            str(horizon): SIMBA_GROUP_SNAPSHOTS[horizon] for horizon in HORIZONS
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    parser.add_argument("--score", action="store_true", help="run the frozen gated TNG-to-SIMBA test")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--tng-manifest", type=Path, default=TNG_MANIFEST)
    parser.add_argument("--simba-manifest", type=Path, default=SIMBA_MANIFEST)
    args = parser.parse_args()
    if args.self_test == args.score:
        parser.error("choose exactly one of --self-test or --score")
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else run(args.data_dir, args.tng_manifest, args.simba_manifest)
    except Exception as error:
        result = {
            "protocol": "P-0072",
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
