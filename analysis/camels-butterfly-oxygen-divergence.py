#!/usr/bin/env python3
"""P-0100 matched-worldline divergence in the CAMELS TNG Butterfly suite.

``--self-test`` is synthetic-only. ``--metadata-only`` checks pinned hashes,
tree schemas/snapshot labels and the two native BE0 epoch headers without
opening model abundance arrays. ``--score`` is reserved until code freeze.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
MANIFEST_PATH = ROOT / "research" / "camels-butterfly-input-hashes.json"
OUTPUT_PATH = INPUT_DIR / "camels-butterfly-oxygen-divergence.json"
P0085_SCRIPT = ROOT / "analysis" / "camels-midpoint-worldline-update.py"
P0085_SCRIPT_SHA256 = "c9b115631d17367319e3e7aedd46eaf9a6ca3ff19fc6a2110a855e7580c61388"
PINNED_DEPENDENCIES = {
    "analysis/camels-midpoint-worldline-update.py": P0085_SCRIPT_SHA256,
    "analysis/camels-depletion-relaxation.py": "91273d059b12aa18879bf9053e8a0956cd42a1a837e98418fa3d27d062e76575",
    "analysis/camels-two-part-oxygen.py": "fcb751935e887182603e6ff9f987e2d10519bad0ea4bbaf85c389e470438355d",
    "analysis/camels-descendant-oxygen.py": "f2b3a606303c9cc67af0543f45f7fb1e171ce6a01bb1be9b1886957e096b5bc0",
}
P0100_MANIFEST_SHA256 = "c30e9985339cf40d35057eeb44400cd2f8e3054f21553237933068ac1fc79c71"

REALIZATIONS = tuple(range(6))
PAIRS = ((0, 1), (2, 3), (4, 5))
DEPARTURE = 24
TARGET = 33
NATIVE_SNAPSHOTS = {"24": 72, "33": 90}
EXPECTED_BOX_SIZE = 25_000.0  # ckpc/h; native Header metadata
EXPECTED_HUBBLE_PARAM = 0.6711
EXPECTED_TIME = {"24": 0.6505079852691187, "33": 1.0}
EXPECTED_REDSHIFT = {"24": 0.5372601453713048, "33": 0.0}
POSITION_UNITS = "ckpc/h"
DARK_MATTER_INDEX = 1  # SubhaloMassType: gas, dark matter, ..., stars, BH
MAX_SEPARATION = 150.0
MAX_DM_LOG_DIFFERENCE = 0.15
CLOSE_STATE_LIMITS = {
    "stellar_mass_dex": 0.15,
    "sfr_dex": 0.30,
    "gas_to_stellar_mass_dex": 0.20,
    "initial_oxygen_dex": 0.02,
}
MIN_COMPLETE_CLOSE_PER_PAIR = 30
MIN_DIVERGENT_PAIRS = 3
MIN_FINAL_OXYGEN_DIVERGENCE = 0.06
POSITION_TIE_ATOL = 1e-10
TREE_FIELDS = (
    "SubhaloID", "FirstProgenitorID", "DescendantID", "SnapNum", "SubfindID",
    "SubhaloIDMostbound", "SubhaloPos", "SubhaloMassType", "SubhaloSFR",
    "SubhaloGasMetalFractionsSfrWeighted",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_neighbor(module_name: str, path: Path):
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


for dependency, expected_hash in PINNED_DEPENDENCIES.items():
    if sha256_file(ROOT / dependency) != expected_hash:
        raise ValueError(f"{dependency} differs from the frozen P-0100 lineage dependency")
P0085 = load_neighbor("asap_p0100_p0085_helpers", P0085_SCRIPT)
CAMELS = P0085.CAMELS


def tree_name(realization: int) -> str:
    return f"camels-tng-be{int(realization)}-tree.hdf5"


def manifest_inputs(path: Path = MANIFEST_PATH) -> tuple[dict[str, str], dict[str, Any]]:
    if sha256_file(path) != P0100_MANIFEST_SHA256:
        raise ValueError("P-0100 tree/native-header manifest hash differs from the frozen pin")
    manifest = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or manifest.get("protocol") != "P-0100":
        raise ValueError("Butterfly input manifest must identify P-0100")
    files = manifest.get("files")
    if not isinstance(files, dict):
        raise ValueError("P-0100 manifest has no files basename/hash map")
    expected_names = {tree_name(box) for box in REALIZATIONS}
    if set(files) != expected_names:
        raise ValueError("P-0100 tree manifest must contain exactly BE0 through BE5")
    hashes = {}
    for name in sorted(expected_names):
        digest = files[name]
        if not isinstance(digest, str) or len(digest) != 64:
            raise ValueError(f"P-0100 manifest has a malformed digest for {name}")
        int(digest, 16)
        hashes[name] = digest.lower()
    native = manifest.get("native_header_metadata")
    if not isinstance(native, dict) or set(native) != {"24", "33"}:
        raise ValueError("P-0100 manifest lacks both native BE0 epoch-header pins")
    return hashes, native


def inspect_native_epoch_headers(data_dir: Path, native: dict[str, Any]) -> list[dict[str, Any]]:
    """Verify native Header metadata and hashes without reading Subhalo values."""
    import h5py

    output = []
    for legacy_epoch in ("24", "33"):
        entry = native[legacy_epoch]
        name = entry.get("file")
        path = Path(data_dir) / str(name)
        expected_hash = str(entry.get("sha256", "")).lower()
        if not isinstance(name, str) or len(expected_hash) != 64:
            raise ValueError(f"native BE0 epoch {legacy_epoch} pin is malformed")
        if sha256_file(path) != expected_hash:
            raise ValueError(f"{name} native Header file SHA-256 mismatch")
        with h5py.File(path, "r") as source:
            if "Header" not in source or "Subhalo" not in source:
                raise ValueError(f"{name} lacks Header or Subhalo")
            header = source["Header"].attrs
            needed = ("BoxSize", "Time", "HubbleParam", "Redshift")
            if any(key not in header for key in needed):
                raise ValueError(f"{name} Header is missing box, time or Hubble metadata")
            subhalo = source["Subhalo"]
            for field in ("SubhaloIDMostbound", "SubhaloPos"):
                if field not in subhalo:
                    raise ValueError(f"{name} Subhalo lacks {field}")
            rows = int(subhalo["SubhaloIDMostbound"].shape[0])
            if subhalo["SubhaloPos"].shape != (rows, 3):
                raise ValueError(f"{name} has malformed native identity/position shapes")
            box_size = float(header["BoxSize"])
            scale_factor = float(header["Time"])
            hubble = float(header["HubbleParam"])
            redshift = float(header["Redshift"])
            if not math.isclose(box_size, EXPECTED_BOX_SIZE, rel_tol=0.0, abs_tol=1e-8):
                raise ValueError(f"{name} native BoxSize is not 25000 ckpc/h")
            if not math.isclose(hubble, EXPECTED_HUBBLE_PARAM, rel_tol=0.0, abs_tol=1e-10):
                raise ValueError(f"{name} native HubbleParam disagrees with the pinned CAMELS suite")
            if not math.isclose(scale_factor, EXPECTED_TIME[legacy_epoch], rel_tol=0.0, abs_tol=2e-8):
                raise ValueError(f"{name} native Time disagrees with legacy epoch {legacy_epoch}")
            if not math.isclose(redshift, EXPECTED_REDSHIFT[legacy_epoch], rel_tol=0.0, abs_tol=2e-8):
                raise ValueError(f"{name} native Redshift disagrees with legacy epoch {legacy_epoch}")
            if int(entry.get("archive_snapshot", -1)) != NATIVE_SNAPSHOTS[legacy_epoch]:
                raise ValueError(f"{name} manifest maps legacy epoch {legacy_epoch} incorrectly")
            for key, actual in (("box_ckpc_over_h", box_size), ("scale_factor", scale_factor),
                                ("hubble_param", hubble), ("redshift", redshift)):
                if not math.isclose(float(entry.get(key, float("nan"))), actual,
                                    rel_tol=0.0, abs_tol=2e-8):
                    raise ValueError(f"{name} Header disagrees with manifest {key}")
            output.append({
                "file": name,
                "sha256": expected_hash,
                "legacy_tree_snapshot": int(legacy_epoch),
                "native_archive_snapshot": int(NATIVE_SNAPSHOTS[legacy_epoch]),
                "native_subhalo_rows": rows,
                "native_subfind_id_semantics": "Subhalo group-catalog row index",
                "box_ckpc_h": box_size,
                "scale_factor": scale_factor,
                "hubble_param": hubble,
                "redshift": redshift,
                "position_units": POSITION_UNITS,
                "native_payload_read_during_header_check": False,
            })
    return output


def inspect_tree_schema(path: Path, expected_hash: str) -> dict[str, Any]:
    """Check hash, shapes, integer types and snapshot labels, not outcomes."""
    import h5py

    path = Path(path)
    if sha256_file(path) != expected_hash:
        raise ValueError(f"{path.name} input SHA-256 mismatch")
    with h5py.File(path, "r") as source:
        tree_root_header_present = "Header" in source
        missing = [field for field in TREE_FIELDS if field not in source]
        if missing:
            raise ValueError(f"{path.name} lacks required tree fields {missing}")
        rows = int(source["SubhaloID"].shape[0])
        expected_shapes = {
            "SubhaloID": (rows,), "FirstProgenitorID": (rows,), "DescendantID": (rows,),
            "SnapNum": (rows,), "SubfindID": (rows,), "SubhaloIDMostbound": (rows,), "SubhaloPos": (rows, 3),
            "SubhaloMassType": (rows, 6), "SubhaloSFR": (rows,),
            "SubhaloGasMetalFractionsSfrWeighted": (rows, len(CAMELS.ELEMENT_ORDERS["IllustrisTNG"])),
        }
        schema = {}
        for field, expected in expected_shapes.items():
            dataset = source[field]
            if dataset.shape != expected:
                raise ValueError(f"{path.name} {field} shape {dataset.shape} != {expected}")
            if field in ("SubhaloID", "FirstProgenitorID", "DescendantID", "SnapNum", "SubfindID", "SubhaloIDMostbound"):
                if dataset.dtype.kind not in "iu":
                    raise ValueError(f"{path.name} {field} must have native integer dtype")
            elif dataset.dtype.kind not in "fiu":
                raise ValueError(f"{path.name} {field} has nonnumeric dtype")
            schema[field] = {"shape": list(dataset.shape), "dtype": str(dataset.dtype)}
        # Snapshot numbers are tree indexing metadata, not chemistry outcomes.
        snapshots = np.asarray(source["SnapNum"][:])
        unique = np.unique(snapshots)
        if not np.array_equal(unique, np.arange(34, dtype=unique.dtype)):
            raise ValueError(f"{path.name} does not contain legacy snapshots 0 through 33")
        epoch_counts = {str(snap): int(np.count_nonzero(snapshots == snap))
                        for snap in (DEPARTURE, TARGET)}
    return {
        "file": path.name,
        "sha256": expected_hash,
        "rows": rows,
        "snapshot_count": 34,
        "snapshot_counts": epoch_counts,
        "tree_root_header_present": tree_root_header_present,
        "position_units_from_pinned_CAMELS_convention": POSITION_UNITS,
        "box_ckpc_h_from_pinned_native_headers": EXPECTED_BOX_SIZE,
        "schema": schema,
        "abundance_values_accessed": False,
    }


def metadata_only(data_dir: Path = INPUT_DIR, manifest_path: Path = MANIFEST_PATH) -> dict[str, Any]:
    hashes, native = manifest_inputs(manifest_path)
    native_headers = inspect_native_epoch_headers(data_dir, native)
    trees = [inspect_tree_schema(Path(data_dir) / tree_name(box), hashes[tree_name(box)])
             for box in REALIZATIONS]
    anchor = native_position_anchor(Path(data_dir), native)
    anchor_passed = all(bool(item["identity_position_anchor_passed"]) for item in anchor)
    return {
        "protocol": "P-0100",
        "status": "metadata_valid" if anchor_passed else "metadata_anchor_failed",
        "manifest_sha256": sha256_file(manifest_path),
        "native_epoch_headers": native_headers,
        "be0_native_position_identity_anchor": anchor,
        "trees": trees,
        "identity_position_anchor_values_accessed": True,
        "abundance_values_accessed": False,
        "outcome_arrays_accessed": False,
    }


def native_position_anchor(data_dir: Path, native: dict[str, Any]) -> list[dict[str, Any]]:
    """Outcome-free exact BE0 tree SubfindID to native row/position check."""
    import h5py

    reports = []
    for legacy_epoch in ("24", "33"):
        tree_path = Path(data_dir) / tree_name(0)
        group_path = Path(data_dir) / str(native[legacy_epoch]["file"])
        with h5py.File(tree_path, "r") as tree, h5py.File(group_path, "r") as group:
            snap = int(legacy_epoch)
            tree_snapshots = np.asarray(tree["SnapNum"][:])
            tree_subfind_all = np.asarray(tree["SubfindID"][:], dtype=np.int64)
            tree_mostbound_all = np.asarray(tree["SubhaloIDMostbound"][:], dtype=np.int64)
            tree_positions_all = np.asarray(tree["SubhaloPos"][:], dtype=float)
            native_mostbound_all = np.asarray(group["Subhalo"]["SubhaloIDMostbound"][:], dtype=np.int64)
            native_positions_all = np.asarray(group["Subhalo"]["SubhaloPos"][:], dtype=float)
            tree_rows = np.flatnonzero(tree_snapshots == snap)
            subfind = tree_subfind_all[tree_rows]
            group_rows = int(len(native_mostbound_all))
            in_range = (subfind >= 0) & (subfind < group_rows)
            _ids, inverse, counts = np.unique(subfind, return_inverse=True, return_counts=True)
            unique_rows = in_range & (counts[inverse] == 1)
            selected_tree_rows = tree_rows[unique_rows]
            native_rows = subfind[unique_rows]
            native_order = np.argsort(native_rows)
            selected_tree_rows = selected_tree_rows[native_order]
            native_rows = native_rows[native_order]
            old_mostbound = tree_mostbound_all[selected_tree_rows]
            native_mostbound = native_mostbound_all[native_rows]
            mostbound_mismatch = old_mostbound != native_mostbound
            old_positions = tree_positions_all[selected_tree_rows]
            native_positions = native_positions_all[native_rows]
            finite_positions = np.all(np.isfinite(old_positions), axis=1) & np.all(np.isfinite(native_positions), axis=1)
            axis_differences = np.abs(periodic_displacement(old_positions, native_positions, EXPECTED_BOX_SIZE))
            position_mismatch = ~finite_positions | np.any(axis_differences > 0.02, axis=1)
            finite_axis_differences = axis_differences[finite_positions]
            invalid_subfind_count = int(np.count_nonzero(~in_range))
            duplicate_subfind_count = int(np.count_nonzero(in_range & (counts[inverse] > 1)))
            reports.append({
                "legacy_tree_snapshot": snap,
                "native_archive_snapshot": int(NATIVE_SNAPSHOTS[legacy_epoch]),
                "tree_rows_at_epoch": int(len(tree_rows)),
                "negative_or_out_of_range_subfind_ids": invalid_subfind_count,
                "duplicate_valid_subfind_rows": duplicate_subfind_count,
                "unique_exact_native_rows_compared": int(len(selected_tree_rows)),
                "mostbound_mismatch_rows": int(np.count_nonzero(mostbound_mismatch)),
                "position_mismatch_rows_over_0_02_ckpc_h": int(np.count_nonzero(position_mismatch)),
                "maximum_periodic_coordinate_error_ckpc_h": (
                    float(np.max(finite_axis_differences)) if finite_axis_differences.size else None
                ),
                "identity_position_anchor_passed": bool(
                    len(selected_tree_rows) > 0
                    and len(selected_tree_rows) == len(tree_rows)
                    and invalid_subfind_count == 0
                    and duplicate_subfind_count == 0
                    and np.count_nonzero(mostbound_mismatch) == 0
                    and np.count_nonzero(position_mismatch) == 0
                ),
            })
    return reports


def periodic_displacement(first: np.ndarray, second: np.ndarray, box_size: float) -> np.ndarray:
    delta = np.asarray(second, dtype=float) - np.asarray(first, dtype=float)
    return (delta + box_size / 2.0) % box_size - box_size / 2.0


def nearest_unique(
    query_positions: np.ndarray,
    reference_positions: np.ndarray,
    box_size: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return nearest indices/distances and a mask for non-tied minima."""
    query_positions = np.mod(np.asarray(query_positions, dtype=float), box_size)
    reference_positions = np.mod(np.asarray(reference_positions, dtype=float), box_size)
    if query_positions.ndim != 2 or query_positions.shape[1] != 3:
        raise ValueError("nearest-neighbor query positions must be N by 3")
    if reference_positions.ndim != 2 or reference_positions.shape[1] != 3:
        raise ValueError("nearest-neighbor reference positions must be N by 3")
    if not len(query_positions):
        return (np.empty(0, dtype=np.int64), np.empty(0, dtype=float),
                np.empty(0, dtype=bool))
    if not len(reference_positions):
        return (np.full(len(query_positions), -1, dtype=np.int64),
                np.full(len(query_positions), np.inf), np.zeros(len(query_positions), dtype=bool))
    tree = cKDTree(reference_positions, boxsize=box_size)
    if len(reference_positions) == 1:
        distance, index = tree.query(query_positions, k=1)
        return np.asarray(index, dtype=np.int64), np.asarray(distance, dtype=float), np.ones(len(query_positions), dtype=bool)
    distances, indices = tree.query(query_positions, k=2)
    distances = np.asarray(distances, dtype=float)
    indices = np.asarray(indices, dtype=np.int64)
    unique = (distances[:, 1] - distances[:, 0]) > POSITION_TIE_ATOL * np.maximum(1.0, distances[:, 0])
    return indices[:, 0], distances[:, 0], unique


def mutual_nearest_pairs(
    positions_a: np.ndarray,
    rows_a: np.ndarray,
    positions_b: np.ndarray,
    rows_b: np.ndarray,
    box_size: float,
) -> tuple[set[tuple[int, int]], int, int]:
    """Compute mutual nearest neighbors; ambiguous nearest ties are rejected."""
    nearest_b, dist_a, unique_a = nearest_unique(positions_a, positions_b, box_size)
    nearest_a, _dist_b, unique_b = nearest_unique(positions_b, positions_a, box_size)
    pairs = set()
    tied_a = int(np.count_nonzero(~unique_a))
    tied_b = int(np.count_nonzero(~unique_b))
    for local_a, local_b in enumerate(nearest_b):
        if local_b < 0 or not unique_a[local_a] or not unique_b[local_b]:
            continue
        if int(nearest_a[local_b]) == local_a:
            pairs.add((int(rows_a[local_a]), int(rows_b[local_b])))
    return pairs, tied_a, tied_b


def match_departures(
    tree_a: dict[str, Any],
    tree_b: dict[str, Any],
    box_size: float = EXPECTED_BOX_SIZE,
    shift_second_x: float = 0.0,
) -> dict[str, Any]:
    """Use early identity, all-positive-DM MNN, periodic distance and DM mass only."""
    arrays_a, arrays_b = tree_a["arrays"], tree_b["arrays"]
    ids_a, _fp_a, snaps_a, masses_a, _sfr_a, _elements_a = arrays_a
    ids_b, _fp_b, snaps_b, masses_b, _sfr_b, _elements_b = arrays_b
    pos_a = np.asarray(tree_a["positions"], dtype=float)
    pos_b = np.asarray(tree_b["positions"], dtype=float).copy()
    pos_b[:, 0] = (pos_b[:, 0] + float(shift_second_x)) % box_size
    mb_a = np.asarray(tree_a["mostbound"])
    mb_b = np.asarray(tree_b["mostbound"])
    if mb_a.dtype.kind not in "iu" or mb_b.dtype.kind not in "iu":
        raise ValueError("most-bound particle IDs must remain native integers")

    departure_a = np.flatnonzero(snaps_a == DEPARTURE)
    departure_b = np.flatnonzero(snaps_b == DEPARTURE)
    dm_a = np.asarray(masses_a[:, DARK_MATTER_INDEX], dtype=float)
    dm_b = np.asarray(masses_b[:, DARK_MATTER_INDEX], dtype=float)
    usable_a = departure_a[np.isfinite(pos_a[departure_a]).all(axis=1)
                            & np.isfinite(dm_a[departure_a]) & (dm_a[departure_a] > 0.0)]
    usable_b = departure_b[np.isfinite(pos_b[departure_b]).all(axis=1)
                            & np.isfinite(dm_b[departure_b]) & (dm_b[departure_b] > 0.0)]
    if not len(usable_a) or not len(usable_b):
        raise ValueError("a realization has no finite-position positive-DM departure objects")

    duplicate_object_a = {key for key, count in Counter(int(ids_a[row]) for row in departure_a).items() if count > 1}
    duplicate_object_b = {key for key, count in Counter(int(ids_b[row]) for row in departure_b).items() if count > 1}
    unique_object_a = {int(row) for row in usable_a if int(ids_a[row]) not in duplicate_object_a}
    unique_object_b = {int(row) for row in usable_b if int(ids_b[row]) not in duplicate_object_b}

    mb_counts_a = Counter(int(mb_a[row]) for row in departure_a if int(mb_a[row]) >= 0)
    mb_counts_b = Counter(int(mb_b[row]) for row in departure_b if int(mb_b[row]) >= 0)
    valid_mb_a = {int(row) for row in usable_a if int(row) in unique_object_a and int(mb_a[row]) >= 0
                  and mb_counts_a[int(mb_a[row])] == 1}
    valid_mb_b = {int(row) for row in usable_b if int(row) in unique_object_b and int(mb_b[row]) >= 0
                  and mb_counts_b[int(mb_b[row])] == 1}
    by_mb_a = {int(mb_a[row]): int(row) for row in valid_mb_a}
    by_mb_b = {int(mb_b[row]): int(row) for row in valid_mb_b}
    common_mb = sorted(set(by_mb_a).intersection(by_mb_b))
    identity_pairs = [(by_mb_a[key], by_mb_b[key]) for key in common_mb]

    mnn_pairs, ties_a, ties_b = mutual_nearest_pairs(
        pos_a[usable_a], usable_a, pos_b[usable_b], usable_b, box_size
    )
    shared_mnn = [pair for pair in identity_pairs if pair in mnn_pairs]
    accepted_separation = []
    for row_a, row_b in shared_mnn:
        separation = float(np.linalg.norm(periodic_displacement(pos_a[row_a], pos_b[row_b], box_size)))
        if separation <= MAX_SEPARATION:
            accepted_separation.append((row_a, row_b, separation))
    accepted_dm = []
    for row_a, row_b, separation in accepted_separation:
        delta = abs(math.log10(float(dm_a[row_a])) - math.log10(float(dm_b[row_b])))
        if delta <= MAX_DM_LOG_DIFFERENCE:
            accepted_dm.append((row_a, row_b, separation, delta))

    counts = {
        "raw_departure_rows": {"first": int(len(departure_a)), "second": int(len(departure_b))},
        "finite_position_positive_dm_rows": {"first": int(len(usable_a)), "second": int(len(usable_b))},
        "unique_object_rows_in_mnn_universe": {"first": int(len(unique_object_a)), "second": int(len(unique_object_b))},
        "nonnegative_unique_mostbound_rows": {"first": int(len(valid_mb_a)), "second": int(len(valid_mb_b))},
        "shared_unique_mostbound_identity_candidates": int(len(identity_pairs)),
        "mutual_nearest_neighbors_after_tie_rejection": int(len(mnn_pairs)),
        "shared_identity_and_mutual_nearest_candidates": int(len(shared_mnn)),
        "within_periodic_separation_threshold": int(len(accepted_separation)),
        "within_dark_matter_logmass_threshold": int(len(accepted_dm)),
        "nearest_ties_rejected": {"first": ties_a, "second": ties_b},
    }
    return {
        "counts": counts,
        "pairs": [(int(a), int(b)) for a, b, _sep, _dm in accepted_dm],
        "pair_separations_ckpc_h": [float(sep) for _a, _b, sep, _dm in accepted_dm],
        "pair_dark_matter_logmass_differences_dex": [float(dm) for _a, _b, _sep, dm in accepted_dm],
        "periodic_position_shift_second_x_ckpc_h": float(shift_second_x),
    }


def eligible_departure_features(tree: dict[str, Any]) -> dict[int, np.ndarray]:
    arrays = tree["arrays"]
    snapshots = arrays[2]
    return {
        int(row): feature
        for row in np.flatnonzero(snapshots == DEPARTURE)
        if (feature := P0085.feature_for_row(arrays, int(row))) is not None
    }


def unique_available_lineages(tree: dict[str, Any]) -> dict[str, Any]:
    """Use exact P-0085 forward/reverse main links for eligible departures."""
    arrays = tree["arrays"]
    ids, first_progenitors, snapshots, _masses, _sfr, _elements = arrays
    descendants = tree["descendants"]
    id_to_row = {int(identifier): row for row, identifier in enumerate(ids)}
    if len(id_to_row) != len(ids):
        raise ValueError("SubhaloID must be unique within every realization tree")
    eligible = eligible_departure_features(tree)
    candidates = []
    exclusion_counts: Counter[str] = Counter()
    for departure_row in eligible:
        target_row, status = P0085.forward_to_snapshot(
            departure_row, TARGET, ids, first_progenitors, snapshots, descendants, id_to_row
        )
        if target_row is None or status != "main":
            exclusion_counts[f"forward_{status}"] += 1
            continue
        reverse_row, reason = P0085.reverse_main_row(
            target_row, DEPARTURE, id_to_row, first_progenitors, snapshots
        )
        if reason is not None or reverse_row != departure_row:
            exclusion_counts["reverse_mismatch"] += 1
            continue
        candidates.append((int(departure_row), int(target_row)))
    unique_pairs = P0085.pair_is_one_to_one(candidates)
    exclusion_counts["duplicate_or_nonunique_forward_reverse_pair"] = len(candidates) - len(unique_pairs)
    by_departure: dict[int, dict[str, Any]] = {}
    for departure_row, target_row in unique_pairs:
        oxygen = P0085.target_oxygen_for_row(arrays, target_row)
        by_departure[int(departure_row)] = {
            "target_row": int(target_row),
            "available": oxygen is not None,
            "target_oxygen": None if oxygen is None else float(oxygen),
        }
    return {
        "eligible_features": eligible,
        "lineages": by_departure,
        "counts": {
            "p0043_eligible_departures": int(len(eligible)),
            "unique_forward_reverse_main_descendants": int(len(by_departure)),
            "available_unique_star_forming_descendants": int(sum(item["available"] for item in by_departure.values())),
            "lineage_exclusions": {key: int(value) for key, value in exclusion_counts.items()},
        },
    }


def distribution(values: list[float] | np.ndarray) -> dict[str, Any]:
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or not len(values):
        return {"count": int(values.size), "median_dex": None, "p90_dex": None}
    if np.any(~np.isfinite(values)):
        raise ValueError("summary distribution contains a nonfinite value")
    return {
        "count": int(values.size),
        "median_dex": float(np.median(values)),
        "p90_dex": float(np.quantile(values, 0.90)),
    }


def pair_summary(
    realization_a: int,
    realization_b: int,
    tree_a: dict[str, Any],
    tree_b: dict[str, Any],
    match: dict[str, Any],
    lineage_a: dict[str, Any],
    lineage_b: dict[str, Any],
    false_match: dict[str, Any],
) -> dict[str, Any]:
    features_a = lineage_a["eligible_features"]
    features_b = lineage_b["eligible_features"]
    descendants_a = lineage_a["lineages"]
    descendants_b = lineage_b["lineages"]
    matched_rows = match["pairs"]
    early_abs_oxygen = []
    final_abs_oxygen = []
    abs_change_of_change = []
    close_early_abs_oxygen = []
    close_final_abs_oxygen = []
    close_change_of_change = []
    both_feature = []
    close_comparable = []
    complete_close = []
    availability_counts = Counter({
        "both_available": 0, "first_only_available": 0, "second_only_available": 0,
        "neither_available": 0, "unclassifiable_without_both_p0043_departures": 0,
    })

    for row_a, row_b in matched_rows:
        feature_a = features_a.get(row_a)
        feature_b = features_b.get(row_b)
        if feature_a is None or feature_b is None:
            availability_counts["unclassifiable_without_both_p0043_departures"] += 1
            continue
        both_feature.append((row_a, row_b, feature_a, feature_b))
        differences = np.abs(feature_a - feature_b)
        state_close = bool(
            differences[0] <= CLOSE_STATE_LIMITS["stellar_mass_dex"]
            and differences[1] <= CLOSE_STATE_LIMITS["sfr_dex"]
            and differences[2] <= CLOSE_STATE_LIMITS["initial_oxygen_dex"]
            and differences[3] <= CLOSE_STATE_LIMITS["gas_to_stellar_mass_dex"]
        )
        early_abs_oxygen.append(float(differences[2]))
        d_a = descendants_a.get(row_a)
        d_b = descendants_b.get(row_b)
        available_a = d_a is not None and bool(d_a["available"])
        available_b = d_b is not None and bool(d_b["available"])
        if available_a and available_b:
            availability_counts["both_available"] += 1
        elif available_a:
            availability_counts["first_only_available"] += 1
        elif available_b:
            availability_counts["second_only_available"] += 1
        else:
            availability_counts["neither_available"] += 1
        if available_a and available_b:
            final_a = float(d_a["target_oxygen"])
            final_b = float(d_b["target_oxygen"])
            early_a = float(feature_a[2])
            early_b = float(feature_b[2])
            final_diff = abs(final_a - final_b)
            change_diff = abs((final_a - early_a) - (final_b - early_b))
            final_abs_oxygen.append(final_diff)
            abs_change_of_change.append(change_diff)
            if state_close:
                close_comparable.append((row_a, row_b))
                close_early_abs_oxygen.append(float(differences[2]))
                close_final_abs_oxygen.append(final_diff)
                close_change_of_change.append(change_diff)
                complete_close.append((row_a, row_b))
        elif state_close:
            close_comparable.append((row_a, row_b))

    per_realization = []
    for realization, lineage, matched_side in (
        (realization_a, lineage_a, 0), (realization_b, lineage_b, 1)
    ):
        eligible_count = int(len(lineage["eligible_features"]))
        matched_eligible = sum(
            (row_a if matched_side == 0 else row_b) in lineage["eligible_features"]
            for row_a, row_b in matched_rows
        )
        available_eligible = int(lineage["counts"]["available_unique_star_forming_descendants"])
        matched_available = sum(
            (row_a if matched_side == 0 else row_b) in lineage["lineages"]
            and bool(lineage["lineages"].get(row_a if matched_side == 0 else row_b, {}).get("available"))
            for row_a, row_b in matched_rows
        )
        per_realization.append({
            "realization": int(realization),
            "p0043_eligible_departures": eligible_count,
            "matched_p0043_eligible_departures": int(matched_eligible),
            "matched_fraction_of_eligible_departures": (
                float(matched_eligible / eligible_count) if eligible_count else None
            ),
            "available_unique_star_forming_descendants": available_eligible,
            "available_descendant_fraction_of_eligible_departures": (
                float(available_eligible / eligible_count) if eligible_count else None
            ),
            "matched_and_available_unique_descendants": int(matched_available),
            "matched_and_available_fraction_of_eligible_departures": (
                float(matched_available / eligible_count) if eligible_count else None
            ),
        })

    gate_n = len(complete_close)
    gate_final_median = float(np.median(close_final_abs_oxygen)) if close_final_abs_oxygen else None
    support_met = gate_n >= MIN_COMPLETE_CLOSE_PER_PAIR
    divergence_met = bool(support_met and gate_final_median is not None
                          and gate_final_median >= MIN_FINAL_OXYGEN_DIVERGENCE)
    if len(complete_close) != len(set(complete_close)):
        raise ValueError("a close-state matched lineage was retained more than once")
    return {
        "realization_pair": [int(realization_a), int(realization_b)],
        "matched_candidate_counts": match["counts"],
        "false_match_control": {
            "position_shift_second_x_ckpc_h": false_match["periodic_position_shift_second_x_ckpc_h"],
            "counts": false_match["counts"],
            "accepted_after_all_identity_position_and_mass_gates": int(len(false_match["pairs"])),
            "outcome_free": True,
        },
        "eligible_departure_cohort_coverage": per_realization,
        "final_availability_discordance_among_matched_p0043_pairs": {
            key: int(availability_counts[key]) for key in (
                "both_available", "first_only_available", "second_only_available", "neither_available",
                "unclassifiable_without_both_p0043_departures",
            )
        },
        "matched_all_state_summary_descriptive": {
            "matched_pairs_with_p0043_quality_at_both_departures": int(len(both_feature)),
            "early_absolute_oxygen_difference_dex": distribution(early_abs_oxygen),
            "both_descendants_available_pairs": int(len(final_abs_oxygen)),
            "final_absolute_oxygen_difference_dex": distribution(final_abs_oxygen),
            "absolute_change_of_change_dex": distribution(abs_change_of_change),
        },
        "approximate_close_initial_state_subset": {
            "matched_pairs_passing_all_four_initial_state_limits": int(len(close_comparable)),
            "complete_close_state_pairs_with_both_available_unique_descendants": int(gate_n),
            "early_absolute_oxygen_difference_dex": distribution(close_early_abs_oxygen),
            "final_absolute_oxygen_difference_dex": distribution(close_final_abs_oxygen),
            "absolute_change_of_change_dex": distribution(close_change_of_change),
            "limits": dict(CLOSE_STATE_LIMITS),
        },
        "pair_gate": {
            "minimum_complete_close_state_matches": MIN_COMPLETE_CLOSE_PER_PAIR,
            "complete_close_state_matches": int(gate_n),
            "minimum_median_absolute_final_oxygen_difference_dex": MIN_FINAL_OXYGEN_DIVERGENCE,
            "median_absolute_final_oxygen_difference_dex": gate_final_median,
            "support_met": bool(support_met),
            "divergence_met": bool(divergence_met),
        },
        "tree_endpoint_counts": {
            "first": lineage_a["counts"],
            "second": lineage_b["counts"],
        },
        "candidate_match_not_particle_level_proof": True,
    }


def load_tree(data_dir: Path, realization: int) -> dict[str, Any]:
    import h5py

    name = tree_name(realization)
    path = Path(data_dir) / name
    array_fields = (
        "SubhaloID", "FirstProgenitorID", "SnapNum", "SubhaloMassType",
        "SubhaloSFR", "SubhaloGasMetalFractionsSfrWeighted",
    )
    with h5py.File(path, "r") as source:
        arrays = tuple(np.asarray(source[field][:]) for field in array_fields)
        descendants = np.asarray(source["DescendantID"][:])
        positions = np.asarray(source["SubhaloPos"][:])
        mostbound = np.asarray(source["SubhaloIDMostbound"][:])
    ids = arrays[0]
    if len({int(value) for value in ids}) != len(ids):
        raise ValueError(f"{name} contains duplicate SubhaloID keys")
    if descendants.shape != ids.shape or positions.shape != (len(ids), 3) or mostbound.shape != ids.shape:
        raise ValueError(f"{name} row fields lost alignment after loading")
    if mostbound.dtype.kind not in "iu":
        raise ValueError(f"{name} most-bound particle IDs are not integers")
    return {
        "realization": int(realization),
        "name": name,
        "arrays": arrays,
        "descendants": descendants,
        "positions": positions,
        "mostbound": mostbound,
    }


def run(data_dir: Path = INPUT_DIR, manifest_path: Path = MANIFEST_PATH) -> dict[str, Any]:
    # Hash/schema/header preflight completes for all six realizations before
    # any model abundance or target availability array is opened.
    preflight = metadata_only(data_dir, manifest_path)
    if preflight["status"] != "metadata_valid":
        raise ValueError("outcome-free BE0 native position/identity anchor did not pass")
    pair_reports = []
    used_matched_departures: set[tuple[int, int]] = set()
    for realization_a, realization_b in PAIRS:
        tree_a = load_tree(data_dir, realization_a)
        tree_b = load_tree(data_dir, realization_b)
        # Matching is constructed solely from early position, most-bound
        # identity and dark-matter mass. It is fixed before endpoint values.
        matched = match_departures(tree_a, tree_b)
        false_match = match_departures(
            tree_a, tree_b, shift_second_x=EXPECTED_BOX_SIZE / 2.0
        )
        lineage_a = unique_available_lineages(tree_a)
        lineage_b = unique_available_lineages(tree_b)
        for row_a, row_b in matched["pairs"]:
            for key in ((int(realization_a), int(row_a)), (int(realization_b), int(row_b))):
                if key in used_matched_departures:
                    raise ValueError("a retained matched departure appears in multiple phase pairs")
                used_matched_departures.add(key)
        pair_reports.append(pair_summary(
            realization_a, realization_b, tree_a, tree_b, matched,
            lineage_a, lineage_b, false_match,
        ))

    supported_pairs = sum(bool(pair["pair_gate"]["support_met"]) for pair in pair_reports)
    divergent_pairs = sum(bool(pair["pair_gate"]["divergence_met"]) for pair in pair_reports)
    complete_support = supported_pairs >= MIN_DIVERGENT_PAIRS
    passed = bool(complete_support and divergent_pairs >= MIN_DIVERGENT_PAIRS)
    return {
        "protocol": "P-0100",
        "status": "scored_gate_passed" if passed else "scored_gate_not_passed",
        "suite": "CAMELS IllustrisTNG Butterfly, conditional stochastic-realization comparison",
        "realization_pairs": [list(pair) for pair in PAIRS],
        "departure_snapshot": DEPARTURE,
        "target_snapshot": TARGET,
        "position_convention": {
            "units": POSITION_UNITS,
            "periodic_box_size_ckpc_h": EXPECTED_BOX_SIZE,
            "dark_matter_mass_component_index": DARK_MATTER_INDEX,
        },
        "thresholds": {
            "maximum_periodic_separation_ckpc_h": MAX_SEPARATION,
            "maximum_dark_matter_logmass_difference_dex": MAX_DM_LOG_DIFFERENCE,
            "close_initial_state_limits": dict(CLOSE_STATE_LIMITS),
        },
        "pinned_preflight": preflight,
        "pinned_code_dependencies_sha256": dict(PINNED_DEPENDENCIES),
        "pair_results": pair_reports,
        "registered_gate": {
            "minimum_complete_close_state_matches_per_pair": MIN_COMPLETE_CLOSE_PER_PAIR,
            "minimum_pairs_with_supported_divergence": MIN_DIVERGENT_PAIRS,
            "minimum_pair_median_absolute_final_oxygen_difference_dex": MIN_FINAL_OXYGEN_DIVERGENCE,
            "supported_pairs": int(supported_pairs),
            "divergent_pairs": int(divergent_pairs),
            "passed": passed,
        },
        "no_lineage_retained_in_multiple_pairs": True,
        "matching_used_final_oxygen": False,
        "bootstrap_interpretation": "Any within-phase bootstrap is descriptive only; no inferential interval or gate is based on one.",
        "interpretation_limit": (
            "A passing counterpart is a candidate cross-realization match, not particle-level proof. "
            "Divergence is conditional on this suite, matched subset and horizon; it is not a universal "
            "stochastic floor for fully specified physical states. Availability and close-state selection "
            "condition the reported final chemistry."
        ),
    }


def synthetic_tree(n: int, seed: int, first_id: int, final_shift_dex: float = 0.0,
                  position_offset: float = 0.0) -> dict[str, Any]:
    arrays, descendants = P0085.synthetic_arrays(
        n, seed, first_id, family="IllustrisTNG", include_secondary=False
    )
    ids, first_progenitors, snapshots, masses, sfr, elements = arrays
    elements = elements.copy()
    final_rows = np.flatnonzero(snapshots == TARGET)
    elements[final_rows, 4] *= 10.0 ** float(final_shift_dex)
    arrays = (ids, first_progenitors, snapshots, masses, sfr, elements)
    positions = np.zeros((len(ids), 3), dtype=float)
    early_rows = np.flatnonzero(snapshots == DEPARTURE)
    positions[early_rows, 0] = 100.0 + np.arange(n) * 500.0 + position_offset
    positions[early_rows, 1] = 5000.0
    positions[early_rows, 2] = 7000.0
    mostbound = np.full(len(ids), -1, dtype=np.int64)
    mostbound[early_rows] = 1_000_000 + np.arange(n, dtype=np.int64)
    return {
        "arrays": arrays,
        "descendants": np.asarray(descendants, dtype=np.int64),
        "positions": positions,
        "mostbound": mostbound,
    }


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    check(PAIRS == ((0, 1), (2, 3), (4, 5))
          and sorted(value for pair in PAIRS for value in pair) == list(REALIZATIONS),
          "frozen realization pairs are not disjoint and exhaustive")
    wrapped = periodic_displacement(np.array([0.1, 0.0, 0.0]),
                                    np.array([EXPECTED_BOX_SIZE - 0.1, 0.0, 0.0]),
                                    EXPECTED_BOX_SIZE)
    check(math.isclose(float(np.linalg.norm(wrapped)), 0.2, rel_tol=0.0, abs_tol=1e-10),
          "periodic boundary separation was not wrapped to the shortest distance")
    periodic_pairs, _, _ = mutual_nearest_pairs(
        np.array([[0.1, 2.0, 3.0]]), np.array([4]),
        np.array([[EXPECTED_BOX_SIZE - 0.1, 2.0, 3.0]]), np.array([8]),
        EXPECTED_BOX_SIZE,
    )
    check(periodic_pairs == {(4, 8)}, "periodic mutual-nearest match failed at box edge")
    tied_pairs, tied_a, _ = mutual_nearest_pairs(
        np.array([[0.0, 0.0, 0.0]]), np.array([0]),
        np.array([[5.0, 0.0, 0.0], [EXPECTED_BOX_SIZE - 5.0, 0.0, 0.0]]),
        np.array([1, 2]), EXPECTED_BOX_SIZE,
    )
    check(not tied_pairs and tied_a == 1, "ambiguous periodic nearest-neighbor tie was accepted")

    first = synthetic_tree(40, 10001, 100_000, position_offset=0.0)
    second = synthetic_tree(40, 10001, 200_000, final_shift_dex=0.08, position_offset=2.0)
    matching = match_departures(first, second)
    check(len(matching["pairs"]) == 40
          and matching["counts"]["shared_unique_mostbound_identity_candidates"] == 40
          and matching["counts"]["within_dark_matter_logmass_threshold"] == 40,
          "synthetic exact-identity/MNN candidate counts are wrong")
    edge_first = synthetic_tree(1, 10002, 600_000)
    edge_second = synthetic_tree(1, 10002, 700_000, position_offset=MAX_SEPARATION)
    edge_match = match_departures(edge_first, edge_second)
    check(len(edge_match["pairs"]) == 1
          and math.isclose(edge_match["pair_separations_ckpc_h"][0], MAX_SEPARATION, abs_tol=1e-10),
          "periodic separation threshold is not inclusive at 150 ckpc/h")
    outside_second = synthetic_tree(1, 10002, 700_000, position_offset=MAX_SEPARATION + 0.01)
    check(len(match_departures(edge_first, outside_second)["pairs"]) == 0,
          "counterpart beyond the frozen separation gate was retained")
    excessive_mass = synthetic_tree(40, 10001, 750_000, position_offset=2.0)
    excessive_dm_rows = np.flatnonzero(excessive_mass["arrays"][2] == DEPARTURE)
    excessive_mass["arrays"][3][excessive_dm_rows, DARK_MATTER_INDEX] = 10.0 ** 0.151
    mass_rejected = match_departures(first, excessive_mass)
    check(mass_rejected["counts"]["within_periodic_separation_threshold"] == 40
          and mass_rejected["counts"]["within_dark_matter_logmass_threshold"] == 0,
          "dark-matter log-mass threshold did not reject a 0.151 dex difference")
    invalid_mb = synthetic_tree(40, 10001, 800_000)
    invalid_mb_rows = np.flatnonzero(invalid_mb["arrays"][2] == DEPARTURE)
    invalid_mb["mostbound"][invalid_mb_rows[0]] = -1
    valid_id_match = match_departures(first, invalid_mb)
    check(len(valid_id_match["pairs"]) == 39
          and valid_id_match["counts"]["nonnegative_unique_mostbound_rows"]["second"] == 39,
          "negative most-bound ID entered the identity candidate set")
    duplicate_mb = synthetic_tree(40, 10001, 900_000)
    duplicate_mb_rows = np.flatnonzero(duplicate_mb["arrays"][2] == DEPARTURE)
    duplicate_mb["mostbound"][duplicate_mb_rows[1]] = duplicate_mb["mostbound"][duplicate_mb_rows[0]]
    unique_id_match = match_departures(first, duplicate_mb)
    check(len(unique_id_match["pairs"]) == 38,
          "duplicate most-bound identity was treated as a unique counterpart")
    duplicate_object = synthetic_tree(40, 10001, 1_000_000)
    duplicate_object["arrays"][0][duplicate_mb_rows[1]] = duplicate_object["arrays"][0][duplicate_mb_rows[0]]
    object_match = match_departures(first, duplicate_object)
    check(len(object_match["pairs"]) == 38
          and object_match["counts"]["unique_object_rows_in_mnn_universe"]["second"] == 38,
          "duplicate object IDs entered the cross-realization candidate set")
    shifted = match_departures(first, second, shift_second_x=EXPECTED_BOX_SIZE / 2.0)
    check(len(shifted["pairs"]) == 0,
          "half-box outcome-free false-match control retained a candidate")

    # Native IDs are compared as integers. A mismatch beyond float64's exact
    # integer range must not collapse into a false identity match.
    int_a, int_b = synthetic_tree(40, 10001, 300_000), synthetic_tree(40, 10001, 400_000)
    rows_a = np.flatnonzero(int_a["arrays"][2] == DEPARTURE)
    rows_b = np.flatnonzero(int_b["arrays"][2] == DEPARTURE)
    int_a["mostbound"][rows_a[0]] = np.int64(9_007_199_254_740_993)
    int_b["mostbound"][rows_b[0]] = np.int64(9_007_199_254_740_992)
    integer_match = match_departures(int_a, int_b)
    check(len(integer_match["pairs"]) == 39,
          "most-bound particle IDs were coerced through lossy floating point")

    lineage_a = unique_available_lineages(first)
    lineage_b = unique_available_lineages(second)
    check(lineage_a["counts"]["unique_forward_reverse_main_descendants"] == 40
          and lineage_a["counts"]["available_unique_star_forming_descendants"] == 40,
          "synthetic exact forward/reverse main endpoints did not stay unique and available")
    broken = synthetic_tree(40, 10001, 500_000)
    ids = broken["arrays"][0]
    broken["descendants"][40] = ids[81]
    broken_lineages = unique_available_lineages(broken)
    check(40 not in broken_lineages["lineages"]
          and len(broken_lineages["lineages"]) == 39,
          "forward/reverse first-progenitor disagreement was retained")

    # Final abundance perturbation must not change the early-only match set.
    second_changed_after_match = synthetic_tree(40, 10001, 200_000,
                                                final_shift_dex=0.16, position_offset=2.0)
    changed_match = match_departures(first, second_changed_after_match)
    check(matching["pairs"] == changed_match["pairs"],
          "early candidate matching changed when only target oxygen was altered")
    report = pair_summary(0, 1, first, second, matching, lineage_a, lineage_b,
                          shifted)
    median_final = report["pair_gate"]["median_absolute_final_oxygen_difference_dex"]
    check(report["pair_gate"]["complete_close_state_matches"] == 40
          and report["pair_gate"]["support_met"]
          and report["pair_gate"]["divergence_met"]
          and median_final is not None and abs(median_final - 0.08) < 1e-10,
          "planted final-only oxygen divergence did not pass the declared synthetic gate")
    check(report["matched_all_state_summary_descriptive"]["absolute_change_of_change_dex"][
        "median_dex"] is not None,
        "synthetic temporal change-of-change summary is absent")
    return {
        "protocol": "P-0100",
        "status": "synthetic_checks_passed",
        "synthetic_assertions": checks,
        "real_values_accessed": False,
        "real_score_computed": False,
        "categories_checked": [
            "disjoint realization pairs", "periodic boundary distance", "periodic mutual nearest neighbors",
            "ambiguous nearest tie rejection", "exact integer most-bound identity", "finite positive-DM and distance gates",
            "negative/duplicate most-bound and object identity rejection", "inclusive separation boundary",
            "half-box outcome-free false-match control", "P-0085 forward/reverse main lineage concordance",
            "outcome-free early matching", "planted final oxygen divergence and close-state gate",
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    modes.add_argument("--metadata-only", action="store_true", help="verify pins, schemas and headers only")
    modes.add_argument("--score", action="store_true", help="load abundance arrays after code freeze")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--manifest", type=Path, default=MANIFEST_PATH)
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    args = parser.parse_args()
    started = time.perf_counter()
    try:
        if args.self_test:
            result = self_test()
        elif args.metadata_only:
            result = metadata_only(args.data_dir, args.manifest)
        else:
            result = run(args.data_dir, args.manifest)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except Exception as error:
        result = {"protocol": "P-0100", "status": "blocked_before_score", "reason": str(error)}
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
