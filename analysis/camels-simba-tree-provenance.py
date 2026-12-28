"""P-0068 exact-row provenance audit for the legacy SIMBA CV11 galaxy tree.

Run ``--self-test`` for synthetic controls.  ``--metadata-only`` checks pinned
input bytes and HDF5 schemas/headers without loading comparison payloads.
``--audit-real`` enables the frozen exact-row comparison; it does not calculate
or forecast descendant abundances.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TREE_NAME = "camels-simba-cv11-tree.hdf5"
GROUP_NAMES = {
    24: "camels-simba-cv11-groups-072.hdf5",
    29: "camels-simba-cv11-groups-082.hdf5",
    33: "camels-simba-cv11-groups-090.hdf5",
}
EXPECTED_TIME = {24: 0.65035995618, 29: 0.82595662325, 33: 1.0}
EXPECTED_HUBBLE_PARAM = 0.6711
EXPECTED_BOX_SIZE = 25_000.0  # ckpc/h, read and verified in each group Header
RELATIVE_TOLERANCE = 2e-5
ABSOLUTE_TOLERANCE = 1e-7
POSITION_TOLERANCE_CKPC_H = 0.02
POSITION_NUMERIC_EPSILON = 1e-12
ELEMENT_ORDER = ("H", "He", "C", "N", "O", "Ne", "Mg", "Si", "S", "Ca", "Fe")
ELEMENT_INDEX = {name: index for index, name in enumerate(ELEMENT_ORDER)}

TREE_FIELDS = (
    "SnapNum",
    "SubfindID",
    "SubhaloIDMostbound",
    "SubhaloPos",
    "SubhaloMassType",
    "SubhaloMassInRadType",
    "SubhaloSFR",
    "SubhaloSFRinRad",
    "SubhaloGasMetalFractionsSfrWeighted",
)
GROUP_FIELDS = (
    "SubhaloIDMostbound",
    "SubhaloPos",
    "SubhaloMassType",
    "SubhaloMassInRadType",
    "SubhaloSFR",
    "SubhaloSFRinRad",
    "SubhaloGasMetalFractionsSfrWeighted",
)
FORECAST_FIELDS = {
    "stellar_mass": ("SubhaloMassType", 4),
    "global_gas_mass": ("SubhaloMassType", 0),
    "inrad_gas_mass": ("SubhaloMassInRadType", 0),
    "global_sfr": ("SubhaloSFR", None),
    "inrad_sfr": ("SubhaloSFRinRad", None),
    "hydrogen_sfr_weighted_fraction": ("SubhaloGasMetalFractionsSfrWeighted", ELEMENT_INDEX["H"]),
    "oxygen_sfr_weighted_fraction": ("SubhaloGasMetalFractionsSfrWeighted", ELEMENT_INDEX["O"]),
}


def get_h5py():
    try:
        import h5py
    except ImportError as error:
        raise RuntimeError("h5py is required for HDF5 input inspection") from error
    return h5py


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_required_hashes(manifest_path: Path, names: tuple[str, ...]) -> dict[str, str]:
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("hash manifest must be a filename-to-SHA256 object")
    result = {}
    for name in names:
        expected = manifest.get(name)
        if not isinstance(expected, str) or len(expected) != 64:
            raise ValueError(f"hash manifest has no SHA-256 for {name}")
        try:
            int(expected, 16)
        except ValueError as error:
            raise ValueError(f"hash manifest has an invalid SHA-256 for {name}") from error
        result[name] = expected.lower()
    return result


def verify_digest(path: Path, expected: str) -> str:
    actual = sha256_file(path)
    if actual != expected:
        raise ValueError(f"{Path(path).name} input SHA-256 mismatch")
    return actual


def expected_vector_shape(row_count: int, field: str) -> tuple[int, ...]:
    if field in ("SnapNum", "SubfindID", "SubhaloIDMostbound", "SubhaloSFR", "SubhaloSFRinRad"):
        return (row_count,)
    widths = {
        "SubhaloPos": 3,
        "SubhaloMassType": 6,
        "SubhaloMassInRadType": 6,
        "SubhaloGasMetalFractionsSfrWeighted": len(ELEMENT_ORDER),
    }
    try:
        return (row_count, widths[field])
    except KeyError as error:
        raise ValueError(f"unrecognized row-aligned field {field}") from error


def validate_tree_shapes(arrays: dict[str, np.ndarray]) -> int:
    missing = [name for name in TREE_FIELDS if name not in arrays]
    if missing:
        raise ValueError(f"tree is missing fields {missing}")
    row_count = int(np.shape(arrays["SubfindID"])[0])
    for field in TREE_FIELDS:
        if np.shape(arrays[field]) != expected_vector_shape(row_count, field):
            raise ValueError(f"tree field {field} has unexpected shape {np.shape(arrays[field])}")
    if np.asarray(arrays["SnapNum"]).dtype.kind not in "iu":
        raise ValueError("tree SnapNum must be integer-valued")
    if np.asarray(arrays["SubfindID"]).dtype.kind not in "iu":
        raise ValueError("tree SubfindID must be integer-valued")
    return row_count


def validate_group_shapes(arrays: dict[str, np.ndarray]) -> int:
    missing = [name for name in GROUP_FIELDS if name not in arrays]
    if missing:
        raise ValueError(f"current group catalog is missing fields {missing}")
    row_count = int(np.shape(arrays["SubhaloIDMostbound"])[0])
    for field in GROUP_FIELDS:
        if np.shape(arrays[field]) != expected_vector_shape(row_count, field):
            raise ValueError(f"group field {field} has unexpected shape {np.shape(arrays[field])}")
    return row_count


def inspect_tree(path: Path, expected_hash: str) -> dict:
    """Verify tree digest and schema; read no row payloads."""
    h5py = get_h5py()
    path = Path(path)
    digest = verify_digest(path, expected_hash)
    with h5py.File(path, "r") as source:
        missing = [name for name in TREE_FIELDS if name not in source]
        if missing:
            raise ValueError(f"{path.name} is missing tree fields {missing}")
        rows = int(source["SubfindID"].shape[0])
        schema = {}
        for name in TREE_FIELDS:
            dataset = source[name]
            expected = expected_vector_shape(rows, name)
            if dataset.shape != expected:
                raise ValueError(f"{path.name} has unexpected {name} shape {dataset.shape}")
            if name in ("SnapNum", "SubfindID"):
                if dataset.dtype.kind not in "iu":
                    raise ValueError(f"{path.name} {name} must be integer-valued")
            elif dataset.dtype.kind not in "fiu":
                raise ValueError(f"{path.name} {name} has a nonnumeric dtype")
            schema[name] = {"shape": list(dataset.shape), "dtype": str(dataset.dtype)}
        # Snapshot labels are read as the one small indexing field needed to
        # verify that each frozen epoch is present; no abundance values load.
        snapshots = np.asarray(source["SnapNum"][:])
        counts = {str(snap): int(np.count_nonzero(snapshots == snap)) for snap in GROUP_NAMES}
    return {
        "filename": path.name,
        "sha256": digest,
        "tree_rows": rows,
        "snapshot_counts": counts,
        "required_schema": schema,
        "abundance_values_read": False,
    }


def inspect_group(path: Path, expected_hash: str, departure: int) -> dict:
    """Verify current group-catalog digest, Header and shapes, without payload reads."""
    h5py = get_h5py()
    path = Path(path)
    digest = verify_digest(path, expected_hash)
    with h5py.File(path, "r") as source:
        if "Header" not in source or "Subhalo" not in source:
            raise ValueError(f"{path.name} lacks Header or Subhalo")
        header = source["Header"].attrs
        needed = ("BoxSize", "Time", "HubbleParam")
        absent = [name for name in needed if name not in header]
        if absent:
            raise ValueError(f"{path.name} Header is missing {absent}")
        group = source["Subhalo"]
        missing = [name for name in GROUP_FIELDS if name not in group]
        if missing:
            raise ValueError(f"{path.name} is missing Subhalo fields {missing}")
        rows = int(group["SubhaloIDMostbound"].shape[0])
        schema = {}
        for name in GROUP_FIELDS:
            dataset = group[name]
            expected = expected_vector_shape(rows, name)
            if dataset.shape != expected:
                raise ValueError(f"{path.name} has unexpected Subhalo/{name} shape {dataset.shape}")
            if dataset.dtype.kind not in "fiu":
                raise ValueError(f"{path.name} Subhalo/{name} has a nonnumeric dtype")
            schema[name] = {"shape": list(dataset.shape), "dtype": str(dataset.dtype)}
        box_size = float(header["BoxSize"])
        time = float(header["Time"])
        hubble_param = float(header["HubbleParam"])
        if not math.isclose(box_size, EXPECTED_BOX_SIZE, rel_tol=0.0, abs_tol=1e-6):
            raise ValueError(f"{path.name} has unexpected BoxSize")
        if not math.isclose(hubble_param, EXPECTED_HUBBLE_PARAM, rel_tol=0.0, abs_tol=1e-8):
            raise ValueError(f"{path.name} has unexpected HubbleParam")
        if not math.isclose(time, EXPECTED_TIME[departure], rel_tol=0.0, abs_tol=2e-8):
            raise ValueError(f"{path.name} has an unexpected target scale factor")
        header_output = {
            "BoxSize_ckpc_h": box_size,
            "Time_scale_factor": time,
            "HubbleParam": hubble_param,
        }
        for attr in ("Nsubgroups_Total", "Nsubhalos_Total", "NumFiles"):
            if attr in header:
                value = np.asarray(header[attr])
                header_output[attr] = int(value.item()) if value.shape == () else value.tolist()
        if "Nsubgroups_Total" in header and int(header["Nsubgroups_Total"]) != rows:
            raise ValueError(f"{path.name} Header subgroup count disagrees with Subhalo rows")
        if "Nsubhalos_Total" in header and int(header["Nsubhalos_Total"]) != rows:
            raise ValueError(f"{path.name} Header subhalo count disagrees with Subhalo rows")
    return {
        "filename": path.name,
        "sha256": digest,
        "departure_snapshot": int(departure),
        "catalog_rows": rows,
        "header": header_output,
        "required_schema": schema,
        "catalogue_values_read": False,
    }


def compare_values(tree_values: np.ndarray, group_values: np.ndarray) -> dict:
    left = np.asarray(tree_values, dtype=np.float64).reshape(-1)
    right = np.asarray(group_values, dtype=np.float64).reshape(-1)
    if left.shape != right.shape:
        raise ValueError("field comparison arrays have different shapes")
    finite_pair = np.isfinite(left) & np.isfinite(right)
    nonfinite = ~finite_pair
    close = np.zeros(left.shape, dtype=bool)
    close[finite_pair] = np.isclose(
        left[finite_pair], right[finite_pair],
        rtol=RELATIVE_TOLERANCE, atol=ABSOLUTE_TOLERANCE,
    )
    zero_positive = finite_pair & (
        ((left == 0.0) & (right > 0.0)) | ((right == 0.0) & (left > 0.0))
    )
    finite_difference = finite_pair & ~close
    mismatch = nonfinite | finite_difference | zero_positive
    abs_diff = np.abs(left[finite_pair] - right[finite_pair])
    return {
        "cell_count": int(left.size),
        "finite_pair_count": int(np.count_nonzero(finite_pair)),
        "nonfinite_either_count": int(np.count_nonzero(nonfinite)),
        "finite_outside_tolerance_count": int(np.count_nonzero(finite_difference)),
        "zero_versus_positive_count": int(np.count_nonzero(zero_positive)),
        "mismatch_count": int(np.count_nonzero(mismatch)),
        "max_abs_difference": float(np.max(abs_diff)) if abs_diff.size else None,
        "rtol": RELATIVE_TOLERANCE,
        "atol": ABSOLUTE_TOLERANCE,
    }


def periodic_position_check(tree_pos: np.ndarray, group_pos: np.ndarray, box_size: float) -> dict:
    old = np.asarray(tree_pos, dtype=np.float64)
    new = np.asarray(group_pos, dtype=np.float64)
    if old.shape != new.shape or old.ndim != 2 or old.shape[1] != 3:
        raise ValueError("position arrays must share shape (N, 3)")
    finite_rows = np.all(np.isfinite(old), axis=1) & np.all(np.isfinite(new), axis=1)
    delta = np.full(old.shape, np.nan, dtype=np.float64)
    raw = old[finite_rows] - new[finite_rows]
    delta[finite_rows] = np.abs((raw + box_size / 2.0) % box_size - box_size / 2.0)
    row_error = np.any(delta > POSITION_TOLERANCE_CKPC_H + POSITION_NUMERIC_EPSILON, axis=1)
    bad_rows = ~finite_rows | row_error
    max_by_axis = [
        float(np.max(delta[finite_rows, axis])) if np.any(finite_rows) else None
        for axis in range(3)
    ]
    return {
        "compared_rows": int(old.shape[0]),
        "nonfinite_position_rows": int(np.count_nonzero(~finite_rows)),
        "rows_over_tolerance": int(np.count_nonzero(row_error & finite_rows)),
        "position_mismatch_rows": int(np.count_nonzero(bad_rows)),
        "max_periodic_abs_error_by_axis_ckpc_h": max_by_axis,
        "tolerance_ckpc_h": POSITION_TOLERANCE_CKPC_H,
    }


def closure_diagnostics(fractions: np.ndarray, sfr: np.ndarray) -> dict:
    values = np.asarray(fractions, dtype=np.float64)
    rate = np.asarray(sfr, dtype=np.float64)
    if values.ndim != 2 or values.shape[1] != len(ELEMENT_ORDER) or rate.shape != (values.shape[0],):
        raise ValueError("closure inputs must be (N, 11) elemental fractions and (N,) SFR")
    positive = np.isfinite(rate) & (rate > 0.0)
    all_finite = np.all(np.isfinite(values), axis=1)
    eligible = positive & all_finite
    sums = np.sum(values[eligible], axis=1)
    residual = np.abs(sums - 1.0)
    return {
        "element_order": list(ELEMENT_ORDER),
        "positive_sfr_rows": int(np.count_nonzero(positive)),
        "positive_sfr_rows_with_all_11_finite_fractions": int(np.count_nonzero(eligible)),
        "positive_sfr_rows_with_nonfinite_fraction": int(np.count_nonzero(positive & ~all_finite)),
        "max_abs_H_He_metals_sum_minus_one": float(np.max(residual)) if residual.size else None,
        "closure_is_descriptive_not_a_lineage_gate": True,
    }


def _slice_field(arrays: dict[str, np.ndarray], field: str, column: int | None, rows: np.ndarray) -> np.ndarray:
    values = np.asarray(arrays[field])[rows]
    return values if column is None else values[..., column]


def audit_epoch(tree: dict[str, np.ndarray], group: dict[str, np.ndarray], departure: int, box_size: float) -> dict:
    tree_rows = np.flatnonzero(np.asarray(tree["SnapNum"]) == departure)
    ids = np.asarray(tree["SubfindID"][tree_rows], dtype=np.int64)
    catalog_rows = validate_group_shapes(group)
    in_range = (ids >= 0) & (ids < catalog_rows)
    negative = ids < 0
    above_range = ids >= catalog_rows
    all_ids, all_inverse, all_counts = np.unique(ids, return_inverse=True, return_counts=True)
    duplicate_id_values = all_ids[all_counts > 1]
    duplicate_tree_rows = int(np.sum(all_counts[all_inverse] > 1)) if all_inverse.size else 0
    unique_row_mask = np.zeros(ids.shape, dtype=bool)
    if all_inverse.size:
        unique_row_mask = in_range & (all_counts[all_inverse] == 1)
    compare_tree_rows = tree_rows[unique_row_mask]
    native_rows = ids[unique_row_mask]

    mostbound_old = np.asarray(tree["SubhaloIDMostbound"])[compare_tree_rows]
    mostbound_new = np.asarray(group["SubhaloIDMostbound"])[native_rows]
    if mostbound_old.shape != mostbound_new.shape:
        raise ValueError("most-bound identity comparison has inconsistent shapes")
    mostbound_mismatch = ~np.isfinite(mostbound_old) | ~np.isfinite(mostbound_new)
    mostbound_mismatch |= mostbound_old != mostbound_new

    position = periodic_position_check(
        tree["SubhaloPos"][compare_tree_rows], group["SubhaloPos"][native_rows], box_size
    )
    field_comparisons = {}
    for label, (field, column) in FORECAST_FIELDS.items():
        old = _slice_field(tree, field, column, compare_tree_rows)
        new = _slice_field(group, field, column, native_rows)
        field_comparisons[label] = compare_values(old, new)

    positive_sfr = np.asarray(tree["SubhaloSFR"], dtype=np.float64)[compare_tree_rows]
    tree_closure = closure_diagnostics(
        np.asarray(tree["SubhaloGasMetalFractionsSfrWeighted"])[compare_tree_rows], positive_sfr
    )
    group_closure = closure_diagnostics(
        np.asarray(group["SubhaloGasMetalFractionsSfrWeighted"])[native_rows],
        np.asarray(group["SubhaloSFR"], dtype=np.float64)[native_rows],
    )
    identity_ok = (
        np.count_nonzero(~in_range) == 0
        and duplicate_tree_rows == 0
        and int(np.count_nonzero(mostbound_mismatch)) == 0
        and position["position_mismatch_rows"] == 0
    )
    fields_ok = all(item["mismatch_count"] == 0 for item in field_comparisons.values())
    return {
        "departure_snapshot": int(departure),
        "group_catalog_rows": int(catalog_rows),
        "tree_rows_at_epoch": int(tree_rows.size),
        "unique_exact_native_rows_compared": int(compare_tree_rows.size),
        "id_counts": {
            "negative_ids": int(np.count_nonzero(negative)),
            "out_of_range_ids": int(np.count_nonzero(above_range)),
            "unmatched_ids_total": int(np.count_nonzero(~in_range)),
            "max_tree_subfind_id": int(np.max(ids)) if ids.size else None,
            "duplicate_id_values": int(duplicate_id_values.size),
            "tree_rows_with_duplicated_id": duplicate_tree_rows,
            "unique_catalog_rows_not_in_tree": int(catalog_rows - np.unique(ids[in_range]).size),
        },
        "mostbound_mismatch_rows": int(np.count_nonzero(mostbound_mismatch)),
        "position_check": position,
        "field_comparisons": field_comparisons,
        "element_closure": {"legacy_tree": tree_closure, "current_group_catalog": group_closure},
        "identity_gate_passed": bool(identity_ok),
        "forecast_fields_gate_passed": bool(fields_ok),
        "epoch_usable_copy_gate_passed": bool(identity_ok and fields_ok),
    }


def load_tree_values(path: Path) -> dict[str, np.ndarray]:
    h5py = get_h5py()
    with h5py.File(path, "r") as source:
        return {name: source[name][:] for name in TREE_FIELDS}


def load_group_values(path: Path) -> dict[str, np.ndarray]:
    h5py = get_h5py()
    with h5py.File(path, "r") as source:
        group = source["Subhalo"]
        return {name: group[name][:] for name in GROUP_FIELDS}


def input_paths(data_dir: Path, manifest_path: Path) -> tuple[dict[str, Path], dict[str, str]]:
    names = (TREE_NAME, *GROUP_NAMES.values())
    hashes = read_required_hashes(manifest_path, names)
    return {name: Path(data_dir) / name for name in names}, hashes


def metadata_only(data_dir: Path, manifest_path: Path) -> dict:
    paths, hashes = input_paths(data_dir, manifest_path)
    tree = inspect_tree(paths[TREE_NAME], hashes[TREE_NAME])
    groups = [
        inspect_group(paths[name], hashes[name], departure)
        for departure, name in GROUP_NAMES.items()
    ]
    return {
        "protocol": "P-0068",
        "mode": "metadata_only",
        "tree": tree,
        "group_catalogs": groups,
        "real_row_values_compared": False,
        "real_forecast_scored": False,
    }


def full_audit(data_dir: Path, manifest_path: Path) -> dict:
    paths, hashes = input_paths(data_dir, manifest_path)
    # Validate all hashes and metadata before any comparison payload is loaded.
    tree_metadata = inspect_tree(paths[TREE_NAME], hashes[TREE_NAME])
    group_metadata = {
        departure: inspect_group(paths[name], hashes[name], departure)
        for departure, name in GROUP_NAMES.items()
    }
    tree = load_tree_values(paths[TREE_NAME])
    validate_tree_shapes(tree)
    epochs = []
    for departure, name in GROUP_NAMES.items():
        group = load_group_values(paths[name])
        epochs.append(audit_epoch(tree, group, departure, group_metadata[departure]["header"]["BoxSize_ckpc_h"]))
    overall_pass = all(item["epoch_usable_copy_gate_passed"] for item in epochs)
    return {
        "protocol": "P-0068",
        "mode": "exact_native_row_provenance_audit",
        "tree_input": tree_metadata,
        "group_catalog_inputs": [group_metadata[departure] for departure in GROUP_NAMES],
        "comparison_tolerances": {
            "rtol": RELATIVE_TOLERANCE,
            "atol": ABSOLUTE_TOLERANCE,
            "position_tolerance_ckpc_h": POSITION_TOLERANCE_CKPC_H,
        },
        "element_order": list(ELEMENT_ORDER),
        "epochs": epochs,
        "usable_copy_gate_passed_all_epochs": bool(overall_pass),
        "interpretation": (
            "legacy tree fields match corrected current native fields on shared exact rows"
            if overall_pass else
            "legacy tree fields cannot be treated as corrected fields on this lineage"
        ),
        "descendant_forecast_computed": False,
    }


def self_test() -> dict:
    # Four native rows, with row 1 deliberately absent from the tree selection.
    box = 100.0
    n = 4
    group = {
        "SubhaloIDMostbound": np.array([901, 902, 903, 904], dtype=np.int64),
        "SubhaloPos": np.array([[box - 0.01, 10.0, 20.0], [1.0, 1.0, 1.0],
                                 [30.0, 40.0, 50.0], [60.0, 70.0, 80.0]]),
        "SubhaloMassType": np.zeros((n, 6), dtype=np.float64),
        "SubhaloMassInRadType": np.zeros((n, 6), dtype=np.float64),
        "SubhaloSFR": np.array([1.0, 2.0, 3.0, 4.0]),
        "SubhaloSFRinRad": np.array([0.5, 1.0, 2.0, 2.5]),
        "SubhaloGasMetalFractionsSfrWeighted": np.tile(
            np.array([0.70, 0.28, 0.002, 0.001, 0.005, 0.003, 0.002, 0.002, 0.002, 0.001, 0.002]),
            (n, 1),
        ),
    }
    group["SubhaloMassType"][:, 0] = [10.0, 11.0, 12.0, 13.0]
    group["SubhaloMassType"][:, 4] = [1.0, 1.1, 1.2, 1.3]
    group["SubhaloMassInRadType"][:, 0] = [5.0, 5.5, 6.0, 6.5]
    # Set the final fraction to make the synthetic 11-component closure exact.
    group["SubhaloGasMetalFractionsSfrWeighted"][:, -1] = 1.0 - np.sum(
        group["SubhaloGasMetalFractionsSfrWeighted"][:, :-1], axis=1
    )
    ids = np.array([0, 2, 3], dtype=np.int64)
    tree = {
        "SnapNum": np.array([24, 24, 24], dtype=np.int16),
        "SubfindID": ids,
        "SubhaloIDMostbound": group["SubhaloIDMostbound"][ids].copy(),
        "SubhaloPos": group["SubhaloPos"][ids].copy(),
        "SubhaloMassType": group["SubhaloMassType"][ids].copy(),
        "SubhaloMassInRadType": group["SubhaloMassInRadType"][ids].copy(),
        "SubhaloSFR": group["SubhaloSFR"][ids].copy(),
        "SubhaloSFRinRad": group["SubhaloSFRinRad"][ids].copy(),
        "SubhaloGasMetalFractionsSfrWeighted": group["SubhaloGasMetalFractionsSfrWeighted"][ids].copy(),
    }
    tree["SubhaloPos"][0, 0] = 0.01  # periodic wrap versus native 99.99
    assert validate_tree_shapes(tree) == 3
    assert validate_group_shapes(group) == n
    clean = audit_epoch(tree, group, 24, box)
    assert clean["id_counts"]["unique_catalog_rows_not_in_tree"] == 1
    assert clean["id_counts"]["unmatched_ids_total"] == 0
    assert clean["unique_exact_native_rows_compared"] == 3
    assert clean["position_check"]["position_mismatch_rows"] == 0
    assert clean["position_check"]["max_periodic_abs_error_by_axis_ckpc_h"][0] <= (
        POSITION_TOLERANCE_CKPC_H + POSITION_NUMERIC_EPSILON
    )
    assert clean["epoch_usable_copy_gate_passed"]
    assert clean["element_closure"]["legacy_tree"]["positive_sfr_rows_with_all_11_finite_fractions"] == 3
    assert clean["element_closure"]["current_group_catalog"]["positive_sfr_rows_with_all_11_finite_fractions"] == 3
    assert clean["element_closure"]["legacy_tree"]["max_abs_H_He_metals_sum_minus_one"] < 1e-12
    assert clean["element_closure"]["current_group_catalog"]["max_abs_H_He_metals_sum_minus_one"] < 1e-12

    # The catalog row index is authoritative; duplicate and out-of-range keys
    # must block exact identity and are never repaired by a nearest match.
    bad_ids = {name: values.copy() for name, values in tree.items()}
    bad_ids["SubfindID"][:] = [2, 2, 4]
    bad = audit_epoch(bad_ids, group, 24, box)
    assert bad["id_counts"]["duplicate_id_values"] == 1
    assert bad["id_counts"]["tree_rows_with_duplicated_id"] == 2
    assert bad["id_counts"]["out_of_range_ids"] == 1
    assert not bad["identity_gate_passed"]

    # Nonfinite is unavailable data, not zero; a zero-to-positive change is
    # retained independently of the absolute tolerance and blocks the gate.
    unavailable_tree = {name: values.copy() for name, values in tree.items()}
    unavailable_tree["SubhaloGasMetalFractionsSfrWeighted"][1, ELEMENT_INDEX["H"]] = np.nan
    unavailable = audit_epoch(unavailable_tree, group, 24, box)
    assert unavailable["field_comparisons"]["hydrogen_sfr_weighted_fraction"]["nonfinite_either_count"] == 1
    assert unavailable["field_comparisons"]["hydrogen_sfr_weighted_fraction"]["mismatch_count"] == 1
    assert not unavailable["forecast_fields_gate_passed"]
    zero_positive = compare_values(np.array([0.0]), np.array([1e-9]))
    assert zero_positive["zero_versus_positive_count"] == 1
    assert zero_positive["mismatch_count"] == 1

    # Snapshot-to-catalog epoch mapping and shape contracts stay fixed.
    assert list(GROUP_NAMES.items()) == [
        (24, "camels-simba-cv11-groups-072.hdf5"),
        (29, "camels-simba-cv11-groups-082.hdf5"),
        (33, "camels-simba-cv11-groups-090.hdf5"),
    ]
    assert expected_vector_shape(7, "SubhaloGasMetalFractionsSfrWeighted") == (7, 11)
    assert EXPECTED_TIME[24] < EXPECTED_TIME[29] < EXPECTED_TIME[33]

    return {
        "protocol": "P-0068",
        "synthetic_assertions": 20,
        "real_inputs_opened": False,
        "real_rows_compared": False,
        "real_forecast_scored": False,
        "tolerances": {
            "rtol": RELATIVE_TOLERANCE,
            "atol": ABSOLUTE_TOLERANCE,
            "position_ckpc_h": POSITION_TOLERANCE_CKPC_H,
        },
        "controls": {
            "exact_row_join": clean["unique_exact_native_rows_compared"],
            "catalog_rows_absent_from_tree": clean["id_counts"]["unique_catalog_rows_not_in_tree"],
            "periodic_wrap_error_ckpc_h": clean["position_check"]["max_periodic_abs_error_by_axis_ckpc_h"][0],
            "duplicate_tree_rows_blocked": bad["id_counts"]["tree_rows_with_duplicated_id"],
            "out_of_range_tree_rows_blocked": bad["id_counts"]["out_of_range_ids"],
            "nonfinite_is_unavailable": unavailable["field_comparisons"]["hydrogen_sfr_weighted_fraction"]["nonfinite_either_count"],
            "zero_positive_retained": zero_positive["zero_versus_positive_count"],
            "synthetic_tree_closure_residual": clean["element_closure"]["legacy_tree"][
                "max_abs_H_He_metals_sum_minus_one"
            ],
            "synthetic_group_closure_residual": clean["element_closure"]["current_group_catalog"][
                "max_abs_H_He_metals_sum_minus_one"
            ],
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only controls")
    parser.add_argument("--metadata-only", action="store_true", help="inspect pinned bytes and schema only")
    parser.add_argument("--audit-real", action="store_true", help="run the full frozen exact-row provenance audit")
    parser.add_argument("--data-dir", type=Path, default=ROOT / ".git" / "asap-session-inputs")
    parser.add_argument(
        "--manifest", type=Path,
        default=ROOT / "research" / "camels-simba-provenance-hashes.json",
    )
    args = parser.parse_args()
    modes = sum((args.self_test, args.metadata_only, args.audit_real))
    if modes != 1:
        parser.error("choose exactly one of --self-test, --metadata-only, or --audit-real")
    if args.self_test:
        result = self_test()
    elif args.metadata_only:
        result = metadata_only(args.data_dir, args.manifest)
    else:
        result = full_audit(args.data_dir, args.manifest)
    print(json.dumps(result, indent=2, allow_nan=False))
