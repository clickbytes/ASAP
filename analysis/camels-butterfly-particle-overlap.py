#!/usr/bin/env python3
"""P-0109 particle-membership overlap matching for CAMELS Butterfly BE pairs.

Self-test is synthetic-only. Metadata-only checks hashes, native headers,
schemas, NPY headers and pinned HTTP-range records without reading particle
IDs or abundance arrays. Score is reserved until code freeze.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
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


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
MANIFEST_PATH = ROOT / "research" / "camels-butterfly-particle-input-hashes.json"
OUTPUT_PATH = INPUT_DIR / "camels-butterfly-particle-overlap.json"
P0100_SCRIPT = ROOT / "analysis" / "camels-butterfly-oxygen-divergence.py"
P0100_SCRIPT_SHA256 = "9799af627ca12e4f2e91d4fcac7ecf1595a48799d04c1a2b11ad8109f736c4c5"
RETRIEVAL_SCRIPT = ROOT / "analysis" / "camels-butterfly-particle-retrieval.py"
RETRIEVAL_SCRIPT_SHA256 = "253455966153bfb8181b1a6078bc979671c05dea47bde54b360f941cdca120ba"
P0109_MANIFEST_SHA256 = "a53ca2f3dfcb74cfd321f124e5d3ed8c2e2349361570ba2aafcfd5e8652792a8"

REALIZATIONS = tuple(range(6))
PAIRS = ((0, 1), (2, 3), (4, 5))
DEPARTURE = 24
TARGET = 33
NATIVE_SNAPSHOT = 72
PARTICLE_ID_COUNT = 16_777_216
PARTICLE_ID_STORAGE_DTYPE = np.dtype("uint64")
SOURCE_ID_DTYPE = "uint32"
SELECTED_ID_COUNT = 64
MIN_JACCARD = 1.0 / 3.0
MIN_INTERSECTION = 32
MAX_TRANSFER_BYTES = 200_000_000
BOX_SIZE = 25_000.0
EXPECTED_HUBBLE_PARAM = 0.6711
EXPECTED_TIME = 0.6505079852691187
EXPECTED_REDSHIFT = 0.5372601453713048
POSITION_TOLERANCE = 0.02
MAX_PAIR_SEPARATION = 150.0
MAX_DM_LOG_DIFFERENCE = 0.15
GROUP_SOURCE_TEMPLATE = (
    "https://users.flatironinstitute.org/~camels/FOF_Subfind/IllustrisTNG/"
    "L25n256/BE/BE_{realization}/groups_072.hdf5"
)
GROUP_FIELDS = ("GroupLenType", "GroupFirstSub", "GroupNsubs")
SUBHALO_FIELDS = (
    "SubhaloGrNr", "SubhaloLenType", "SubhaloIDMostbound", "SubhaloPos", "SubhaloMassType",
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


for dependency, expected_hash in (
    (P0100_SCRIPT, P0100_SCRIPT_SHA256),
    (RETRIEVAL_SCRIPT, RETRIEVAL_SCRIPT_SHA256),
):
    if sha256_file(dependency) != expected_hash:
        raise ValueError(f"{dependency.name} differs from the frozen P-0109 dependency")
P0100 = load_neighbor("asap_p0109_p0100_helpers", P0100_SCRIPT)


def group_name(realization: int) -> str:
    return f"camels-tng-be{int(realization)}-groups-072.hdf5"


def particle_name(realization: int) -> str:
    return f"camels-tng-be{int(realization)}-dm-072.npy"


def snapshot_url(realization: int) -> str:
    return (
        "https://users.flatironinstitute.org/~camels/Sims/IllustrisTNG/"
        f"L25n256/BE/BE_{int(realization)}/snapshot_072.hdf5"
    )


def read_manifest(path: Path = MANIFEST_PATH) -> tuple[dict[str, str], list[dict[str, Any]]]:
    path = Path(path)
    if sha256_file(path) != P0109_MANIFEST_SHA256:
        raise ValueError("P-0109 particle/group input manifest hash differs from frozen pin")
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or manifest.get("protocol") != "P-0109":
        raise ValueError("input manifest must identify P-0109")
    if manifest.get("group_source_template") != GROUP_SOURCE_TEMPLATE:
        raise ValueError("P-0109 native group source template differs from its frozen source")
    files = manifest.get("files")
    expected_names = {group_name(box) for box in REALIZATIONS} | {particle_name(box) for box in REALIZATIONS}
    if not isinstance(files, dict) or set(files) != expected_names:
        raise ValueError("P-0109 manifest must pin all six native catalogs and six ID arrays")
    hashes = {}
    for name in sorted(expected_names):
        digest = files[name]
        if not isinstance(digest, str) or len(digest) != 64:
            raise ValueError(f"malformed SHA-256 for {name}")
        int(digest, 16)
        hashes[name] = digest.lower()
    transport = manifest.get("snapshot_transport")
    if not isinstance(transport, list) or len(transport) != len(REALIZATIONS):
        raise ValueError("P-0109 manifest must retain all six range-retrieval records")
    by_file = {item.get("file"): item for item in transport if isinstance(item, dict)}
    if set(by_file) != {particle_name(box) for box in REALIZATIONS}:
        raise ValueError("P-0109 range-transport records do not cover the six ID arrays")
    return hashes, [by_file[particle_name(box)] for box in REALIZATIONS]


def inspect_particle_header(path: Path, expected_hash: str, transport: dict[str, Any],
                            realization: int) -> dict[str, Any]:
    """Verify local NPY byte length/dtype/shape without dereferencing any IDs."""
    path = Path(path)
    actual_hash = sha256_file(path)
    if actual_hash != expected_hash:
        raise ValueError(f"{path.name} SHA-256 mismatch")
    array = np.load(path, mmap_mode="r", allow_pickle=False)
    if array.dtype != PARTICLE_ID_STORAGE_DTYPE or array.shape != (PARTICLE_ID_COUNT,):
        raise ValueError(f"{path.name} must be a flat exact uint64 ID array of pinned length")
    if array.offset + array.size * array.dtype.itemsize != path.stat().st_size:
        raise ValueError(f"{path.name} file length does not match its exact NPY payload")
    if transport.get("file") != path.name or transport.get("url") != snapshot_url(realization):
        raise ValueError(f"{path.name} transport record has the wrong source identity")
    if transport.get("dataset") != "/PartType1/ParticleIDs":
        raise ValueError(f"{path.name} was not extracted from PartType1/ParticleIDs")
    if transport.get("id_dtype") != SOURCE_ID_DTYPE or int(transport.get("id_count", -1)) != PARTICLE_ID_COUNT:
        raise ValueError(f"{path.name} source particle ID schema is unexpected")
    if str(transport.get("sha256", "")).lower() != expected_hash:
        raise ValueError(f"{path.name} transport digest differs from the pinned extracted ID file")
    source_length = int(transport.get("content_length", 0))
    transferred = int(transport.get("transferred_bytes", -1))
    ranges = int(transport.get("range_requests", 0))
    if source_length <= 0 or transferred <= 0 or transferred > MAX_TRANSFER_BYTES or ranges <= 0:
        raise ValueError(f"{path.name} range retrieval violates the source-length or byte budget")
    if not transport.get("etag") and not transport.get("last_modified"):
        raise ValueError(f"{path.name} transport record lacks available source identity metadata")
    return {
        "file": path.name,
        "sha256": actual_hash,
        "npy_bytes": int(path.stat().st_size),
        "shape": [int(array.size)],
        "dtype": str(array.dtype),
        "source_dataset": str(transport["dataset"]),
        "source_id_dtype": str(transport["id_dtype"]),
        "source_id_count": int(transport["id_count"]),
        "source_content_length": source_length,
        "source_etag": str(transport.get("etag", "")),
        "source_last_modified": str(transport.get("last_modified", "")),
        "verified_range_transferred_bytes": transferred,
        "range_requests": ranges,
        "particle_values_accessed": False,
    }


def inspect_group_header(path: Path, expected_hash: str, realization: int) -> dict[str, Any]:
    """Check native catalog digest, epoch header and required HDF5 shapes only."""
    import h5py

    path = Path(path)
    actual_hash = sha256_file(path)
    if actual_hash != expected_hash:
        raise ValueError(f"{path.name} SHA-256 mismatch")
    with h5py.File(path, "r") as source:
        if "Header" not in source or "Group" not in source or "Subhalo" not in source:
            raise ValueError(f"{path.name} lacks Header/Group/Subhalo")
        header = source["Header"].attrs
        for key in ("NumFiles", "Time", "BoxSize", "HubbleParam", "Redshift",
                    "Ngroups_Total", "Nsubgroups_Total"):
            if key not in header:
                raise ValueError(f"{path.name} Header lacks {key}")
        if int(header["NumFiles"]) != 1:
            raise ValueError(f"{path.name} is not the required single native file")
        if not math.isclose(float(header["Time"]), EXPECTED_TIME, rel_tol=0.0, abs_tol=2e-8):
            raise ValueError(f"{path.name} has the wrong scale factor")
        if not math.isclose(float(header["BoxSize"]), BOX_SIZE, rel_tol=0.0, abs_tol=1e-8):
            raise ValueError(f"{path.name} has the wrong periodic box")
        if not math.isclose(float(header["HubbleParam"]), EXPECTED_HUBBLE_PARAM, rel_tol=0.0, abs_tol=1e-10):
            raise ValueError(f"{path.name} has the wrong Hubble parameter")
        if not math.isclose(float(header["Redshift"]), EXPECTED_REDSHIFT, rel_tol=0.0, abs_tol=2e-8):
            raise ValueError(f"{path.name} has the wrong redshift")
        group, subhalo = source["Group"], source["Subhalo"]
        missing_group = [key for key in GROUP_FIELDS if key not in group]
        missing_subhalo = [key for key in SUBHALO_FIELDS if key not in subhalo]
        if missing_group or missing_subhalo:
            raise ValueError(f"{path.name} lacks membership fields {missing_group + missing_subhalo}")
        n_groups = int(group["GroupLenType"].shape[0])
        n_subhalos = int(subhalo["SubhaloLenType"].shape[0])
        expected_shapes = {
            "Group/GroupLenType": (n_groups, 6),
            "Group/GroupFirstSub": (n_groups,),
            "Group/GroupNsubs": (n_groups,),
            "Subhalo/SubhaloGrNr": (n_subhalos,),
            "Subhalo/SubhaloLenType": (n_subhalos, 6),
            "Subhalo/SubhaloIDMostbound": (n_subhalos,),
            "Subhalo/SubhaloPos": (n_subhalos, 3),
            "Subhalo/SubhaloMassType": (n_subhalos, 6),
        }
        schema = {}
        for name, shape in expected_shapes.items():
            dataset = source[name]
            if dataset.shape != shape:
                raise ValueError(f"{path.name} {name} has malformed shape")
            if dataset.dtype.kind not in "iuf":
                raise ValueError(f"{path.name} {name} has nonnumeric dtype")
            if ("Len" in name or "FirstSub" in name or "Nsubs" in name or "GrNr" in name
                    or name.endswith("SubhaloIDMostbound")) and dataset.dtype.kind not in "iu":
                raise ValueError(f"{path.name} {name} must be integer-valued")
            schema[name] = {"shape": list(dataset.shape), "dtype": str(dataset.dtype)}
        if n_groups != int(header["Ngroups_Total"]) or n_subhalos != int(header["Nsubgroups_Total"]):
            raise ValueError(f"{path.name} Header row counts disagree with HDF5 shapes")
    return {
        "file": path.name,
        "sha256": actual_hash,
        "realization": int(realization),
        "native_snapshot": NATIVE_SNAPSHOT,
        "group_rows": n_groups,
        "subhalo_rows": n_subhalos,
        "box_ckpc_h": BOX_SIZE,
        "scale_factor": EXPECTED_TIME,
        "num_files": 1,
        "schema": schema,
        "group_payload_values_accessed": False,
    }


def metadata_only(data_dir: Path = INPUT_DIR, manifest_path: Path = MANIFEST_PATH) -> dict[str, Any]:
    hashes, transport = read_manifest(manifest_path)
    groups = [
        inspect_group_header(Path(data_dir) / group_name(box), hashes[group_name(box)], box)
        for box in REALIZATIONS
    ]
    particle_headers = [
        inspect_particle_header(Path(data_dir) / particle_name(box), hashes[particle_name(box)],
                                transport[box], box)
        for box in REALIZATIONS
    ]
    return {
        "protocol": "P-0109",
        "status": "metadata_valid",
        "manifest_sha256": sha256_file(manifest_path),
        "groups": groups,
        "particle_id_arrays": particle_headers,
        "total_recorded_range_bytes": int(sum(item["verified_range_transferred_bytes"] for item in particle_headers)),
        "maximum_range_bytes_per_realization": MAX_TRANSFER_BYTES,
        "tree_and_abundance_values_accessed": False,
        "particle_id_values_accessed": False,
    }


def load_group_arrays(path: Path) -> dict[str, np.ndarray]:
    import h5py

    fields = {
        "group_len_type": ("Group", "GroupLenType"),
        "group_first_sub": ("Group", "GroupFirstSub"),
        "group_nsubs": ("Group", "GroupNsubs"),
        "subhalo_grnr": ("Subhalo", "SubhaloGrNr"),
        "subhalo_len_type": ("Subhalo", "SubhaloLenType"),
        "subhalo_mostbound": ("Subhalo", "SubhaloIDMostbound"),
        "subhalo_pos": ("Subhalo", "SubhaloPos"),
        "subhalo_mass_type": ("Subhalo", "SubhaloMassType"),
    }
    with h5py.File(path, "r") as source:
        return {key: np.asarray(source[group][name][:]) for key, (group, name) in fields.items()}


def build_selected_id_sets(
    group: dict[str, np.ndarray],
    particle_ids: np.ndarray,
) -> tuple[dict[int, np.ndarray], dict[str, int]]:
    """Derive each subhalo's first 64 unique DM IDs from native FOF ordering."""
    group_len = np.asarray(group["group_len_type"])
    first_sub = np.asarray(group["group_first_sub"])
    nsubs = np.asarray(group["group_nsubs"])
    sub_grnr = np.asarray(group["subhalo_grnr"])
    sub_len = np.asarray(group["subhalo_len_type"])
    ids = np.asarray(particle_ids)
    if ids.ndim != 1 or ids.dtype.kind not in "iu":
        raise ValueError("PartType1 particle IDs must be a one-dimensional exact integer array")
    if group_len.ndim != 2 or group_len.shape[1] < 2:
        raise ValueError("GroupLenType is not aligned as group by particle type")
    if sub_len.ndim != 2 or sub_len.shape != (len(sub_grnr), group_len.shape[1]):
        raise ValueError("SubhaloLenType and SubhaloGrNr are not row-aligned")
    if len(first_sub) != len(group_len) or len(nsubs) != len(group_len):
        raise ValueError("FOF group offset/count fields are not aligned")
    if any(array.dtype.kind not in "iu" for array in (group_len, first_sub, nsubs, sub_grnr, sub_len)):
        raise ValueError("particle membership lengths and group offsets must be exact integers")
    dm_group = np.asarray(group_len[:, 1], dtype=np.int64)
    dm_sub = np.asarray(sub_len[:, 1], dtype=np.int64)
    if np.any(dm_group < 0) or np.any(dm_sub < 0) or np.any(nsubs < 0):
        raise ValueError("negative native group or subhalo membership length")
    grouped_dm_count = int(np.sum(dm_group, dtype=np.int64))
    if grouped_dm_count <= 0 or grouped_dm_count > len(ids):
        raise ValueError("cumulative FOF dark-matter length must be positive and no greater than PartType1 ID count")

    group_prefix = np.zeros(len(dm_group), dtype=np.int64)
    if len(dm_group) > 1:
        group_prefix[1:] = np.cumsum(dm_group[:-1], dtype=np.int64)
    offsets = np.full(len(dm_sub), -1, dtype=np.int64)
    assigned = np.zeros(len(dm_sub), dtype=bool)
    group_subtotal = np.zeros(len(dm_group), dtype=np.int64)
    for group_index, (start_raw, count_raw) in enumerate(zip(first_sub, nsubs)):
        start, count = int(start_raw), int(count_raw)
        if count == 0:
            continue
        stop = start + count
        if start < 0 or stop > len(dm_sub):
            raise ValueError("GroupFirstSub/GroupNsubs identify an out-of-range subhalo block")
        rows = np.arange(start, stop, dtype=np.int64)
        if np.any(sub_grnr[rows] != group_index) or np.any(assigned[rows]):
            raise ValueError("native FOF subgroup ranges do not align with SubhaloGrNr")
        lengths = dm_sub[rows]
        group_subtotal[group_index] = int(np.sum(lengths, dtype=np.int64))
        within_group_prefix = np.zeros(count, dtype=np.int64)
        if count > 1:
            within_group_prefix[1:] = np.cumsum(lengths[:-1], dtype=np.int64)
        offsets[rows] = group_prefix[group_index] + within_group_prefix
        assigned[rows] = True
    if not np.all(assigned):
        raise ValueError("some native subhalos have no exact parent FOF offset block")
    group_ends = group_prefix + dm_group
    if np.any(group_ends > grouped_dm_count):
        raise ValueError("a native FOF block leaves the grouped PartType1 ID prefix")
    if np.any(group_subtotal > dm_group):
        raise ValueError("subhalo dark-matter membership exceeds its parent FOF length")
    subhalo_ends = offsets + dm_sub
    if np.any(offsets < 0) or np.any(subhalo_ends > grouped_dm_count):
        raise ValueError("computed dark-matter subhalo particle offsets leave the grouped ID prefix")
    for group_index in range(len(dm_group)):
        rows = np.flatnonzero(sub_grnr == group_index)
        if np.any(offsets[rows] < group_prefix[group_index]) or np.any(subhalo_ends[rows] > group_ends[group_index]):
            raise ValueError("computed dark-matter subhalo particle offsets leave their parent FOF block")

    selected: dict[int, np.ndarray] = {}
    length_eligible = 0
    insufficient_unique = 0
    for row, (offset, length) in enumerate(zip(offsets, dm_sub)):
        if int(length) < SELECTED_ID_COUNT:
            continue
        length_eligible += 1
        segment = ids[int(offset):int(offset + length)]
        chosen: list[int] = []
        seen: set[int] = set()
        for value in segment:
            item = int(value)
            if item in seen:
                continue
            seen.add(item)
            chosen.append(item)
            if len(chosen) == SELECTED_ID_COUNT:
                break
        if len(chosen) != SELECTED_ID_COUNT:
            insufficient_unique += 1
            continue
        selected[int(row)] = np.asarray(chosen, dtype=np.uint64)

    owner: dict[int, int] = {}
    duplicate_selected = 0
    for row, values in selected.items():
        for value in values:
            key = int(value)
            previous = owner.get(key)
            if previous is not None and previous != row:
                duplicate_selected += 1
            else:
                owner[key] = row
    if duplicate_selected:
        raise ValueError("selected dark-matter ID sets overlap within one realization")
    return selected, {
        "native_subhalos": int(len(dm_sub)),
        "subhalos_with_at_least_64_dm_members": int(length_eligible),
        "subhalos_with_exact_64_unique_selected_ids": int(len(selected)),
        "subhalos_with_fewer_than_64_unique_ids_after_length_gate": int(insufficient_unique),
        "selected_id_intersections_between_subhalos": int(duplicate_selected),
        "particle_id_array_length": int(len(ids)),
        "grouped_dm_particle_count": grouped_dm_count,
        "ungrouped_trailing_dm_particle_count": int(len(ids) - grouped_dm_count),
        "derived_offset_rule": "FOF cumulative dark matter length + prior SubhaloLenType DM lengths in same FOF",
    }


def anchor_native_rows(
    rows: np.ndarray,
    subfind: np.ndarray,
    mostbound_tree: np.ndarray,
    positions_tree: np.ndarray,
    mostbound_native: np.ndarray,
    positions_native: np.ndarray,
) -> tuple[dict[int, int], dict[str, int]]:
    """Map exact tree departures to native indices and validate MB/positions."""
    rows = np.asarray(rows, dtype=np.int64)
    subfind = np.asarray(subfind, dtype=np.int64)
    mostbound_tree = np.asarray(mostbound_tree, dtype=np.int64)
    positions_tree = np.asarray(positions_tree, dtype=float)
    mostbound_native = np.asarray(mostbound_native, dtype=np.int64)
    positions_native = np.asarray(positions_native, dtype=float)
    if (subfind.shape != rows.shape or mostbound_tree.shape != rows.shape
            or positions_tree.shape != (len(rows), 3) or positions_native.shape != (len(mostbound_native), 3)):
        raise ValueError("tree and native row identity/position arrays are not aligned")
    native_count = len(mostbound_native)
    in_range = (subfind >= 0) & (subfind < native_count)
    _ids, inverse, counts = np.unique(subfind, return_inverse=True, return_counts=True)
    unique_native = in_range & (counts[inverse] == 1)
    candidate_tree_rows = rows[unique_native]
    candidate_native_rows = subfind[unique_native]
    candidate_mostbound_tree = mostbound_tree[unique_native]
    candidate_positions_tree = positions_tree[unique_native]
    # Native subgroup identifiers are row indices, not a separately stored ID field.
    finite_position = (np.all(np.isfinite(candidate_positions_tree), axis=1)
                       & np.all(np.isfinite(positions_native[candidate_native_rows]), axis=1))
    separation = np.linalg.norm(P0100.periodic_displacement(
        candidate_positions_tree, positions_native[candidate_native_rows], BOX_SIZE
    ), axis=1)
    position_ok = finite_position & (separation <= POSITION_TOLERANCE)
    mostbound_ok = candidate_mostbound_tree == mostbound_native[candidate_native_rows]
    aligned = position_ok & mostbound_ok
    mapping = {
        int(native_row): int(tree_row)
        for native_row, tree_row, valid in zip(candidate_native_rows, candidate_tree_rows, aligned)
        if bool(valid)
    }
    counts_out = {
        "tree_departure_rows": int(len(rows)),
        "negative_or_out_of_range_subfind_ids": int(np.count_nonzero(~in_range)),
        "duplicate_subfind_ids": int(np.count_nonzero(in_range & (counts[inverse] > 1))),
        "exact_native_index_candidates": int(len(candidate_tree_rows)),
        "position_matches_within_0_02_ckpc_h": int(np.count_nonzero(position_ok)),
        "mostbound_identity_matches": int(np.count_nonzero(mostbound_ok)),
        "both_position_and_mostbound_pass": int(np.count_nonzero(aligned)),
        "native_subhalos_without_exact_tree_anchor": int(native_count - len(mapping)),
    }
    return mapping, counts_out


def anchor_tree_departures(tree: dict[str, Any], group: dict[str, np.ndarray]) -> tuple[dict[int, int], dict[str, int]]:
    """Read only tree snapshot/SubfindID and reuse native identity/position values."""
    import h5py

    tree_path = Path(tree["path"])
    with h5py.File(tree_path, "r") as source:
        snapshots = np.asarray(source["SnapNum"][:])
        subfind_all = np.asarray(source["SubfindID"][:], dtype=np.int64)
    rows = np.flatnonzero(snapshots == DEPARTURE)
    return anchor_native_rows(
        rows,
        subfind_all[rows],
        tree["mostbound"][rows],
        tree["positions"][rows],
        group["subhalo_mostbound"],
        group["subhalo_pos"],
    )


def match_particle_sets(
    sets_a: dict[int, np.ndarray],
    sets_b: dict[int, np.ndarray],
    positions_a: dict[int, np.ndarray],
    positions_b: dict[int, np.ndarray],
    dm_mass_a: dict[int, float],
    dm_mass_b: dict[int, float],
    shift_second_x: float = 0.0,
) -> dict[str, Any]:
    """Find mutual unique largest Jaccard matches, then apply spatial/mass gates."""
    for label, sets in (("first", sets_a), ("second", sets_b)):
        if any(np.asarray(values).shape != (SELECTED_ID_COUNT,) for values in sets.values()):
            raise ValueError(f"{label} candidate has a particle set other than exactly 64 IDs")
        if any(len(set(map(int, values))) != SELECTED_ID_COUNT for values in sets.values()):
            raise ValueError(f"{label} candidate particle set is not unique")

    owner_b: dict[int, int] = {}
    for row_b, values in sets_b.items():
        for value in values:
            particle_id = int(value)
            if particle_id in owner_b:
                raise ValueError("second realization selected particle sets are not disjoint")
            owner_b[particle_id] = int(row_b)
    owner_a: dict[int, int] = {}
    for row_a, values in sets_a.items():
        for value in values:
            particle_id = int(value)
            if particle_id in owner_a:
                raise ValueError("first realization selected particle sets are not disjoint")
            owner_a[particle_id] = int(row_a)

    intersections: Counter[tuple[int, int]] = Counter()
    for row_a, values in sets_a.items():
        for value in values:
            row_b = owner_b.get(int(value))
            if row_b is not None:
                intersections[(int(row_a), row_b)] += 1
    by_a: dict[int, list[tuple[int, int]]] = defaultdict(list)
    by_b: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for (row_a, row_b), overlap in intersections.items():
        by_a[row_a].append((row_b, int(overlap)))
        by_b[row_b].append((row_a, int(overlap)))

    top_a: dict[int, tuple[int, int]] = {}
    top_b: dict[int, tuple[int, int]] = {}
    tied_a = tied_b = below_a = below_b = 0
    for row_a, candidates in by_a.items():
        best = max(overlap for _row_b, overlap in candidates)
        winners = [row_b for row_b, overlap in candidates if overlap == best]
        if len(winners) != 1:
            tied_a += 1
        else:
            top_a[int(row_a)] = (int(winners[0]), int(best))
            below_a += int(best < MIN_INTERSECTION)
    for row_b, candidates in by_b.items():
        best = max(overlap for _row_a, overlap in candidates)
        winners = [row_a for row_a, overlap in candidates if overlap == best]
        if len(winners) != 1:
            tied_b += 1
        else:
            top_b[int(row_b)] = (int(winners[0]), int(best))
            below_b += int(best < MIN_INTERSECTION)

    mutual_raw = [
        (row_a, row_b, overlap)
        for row_a, (row_b, overlap) in top_a.items()
        if row_b in top_b and top_b[row_b][0] == row_a
    ]
    mutual_threshold = [
        (row_a, row_b, overlap) for row_a, row_b, overlap in mutual_raw
        if overlap >= MIN_INTERSECTION
    ]
    positions_b_shifted = {
        int(row): np.asarray(position, dtype=float).copy()
        for row, position in positions_b.items()
    }
    if shift_second_x:
        for position in positions_b_shifted.values():
            position[0] = (position[0] + float(shift_second_x)) % BOX_SIZE
    within_distance = []
    invalid_position = 0
    for row_a, row_b, overlap in mutual_threshold:
        first = np.asarray(positions_a[row_a], dtype=float)
        second = np.asarray(positions_b_shifted[row_b], dtype=float)
        if not (np.all(np.isfinite(first)) and np.all(np.isfinite(second))):
            invalid_position += 1
            continue
        separation = float(np.linalg.norm(P0100.periodic_displacement(first, second, BOX_SIZE)))
        if separation <= MAX_PAIR_SEPARATION:
            within_distance.append((row_a, row_b, overlap, separation))
    invalid_mass = 0
    final = []
    for row_a, row_b, overlap, separation in within_distance:
        mass_a = float(dm_mass_a[row_a])
        mass_b = float(dm_mass_b[row_b])
        if not (math.isfinite(mass_a) and math.isfinite(mass_b) and mass_a > 0.0 and mass_b > 0.0):
            invalid_mass += 1
            continue
        delta = abs(math.log10(mass_a) - math.log10(mass_b))
        if delta <= MAX_DM_LOG_DIFFERENCE:
            jaccard = float(overlap / (2 * SELECTED_ID_COUNT - overlap))
            final.append((int(row_a), int(row_b), int(overlap), jaccard, separation, delta))

    all_pairs_with_overlap = int(len(intersections))
    any_a = int(len(by_a))
    any_b = int(len(by_b))
    counts = {
        "selected_particle_sets_exactly_64": {"first": int(len(sets_a)), "second": int(len(sets_b))},
        "sets_with_any_cross_namespace_overlap": {"first": any_a, "second": any_b},
        "sets_without_cross_namespace_overlap": {
            "first": int(len(sets_a) - any_a), "second": int(len(sets_b) - any_b),
        },
        "cross_catalog_pairs_with_nonzero_particle_overlap": all_pairs_with_overlap,
        "sets_with_unique_largest_jaccard": {
            "first": int(len(top_a)), "second": int(len(top_b)),
        },
        "sets_with_tied_largest_overlap_rejected": {"first": int(tied_a), "second": int(tied_b)},
        "unique_best_below_jaccard_one_third": {"first": int(below_a), "second": int(below_b)},
        "unique_best_meeting_jaccard_one_third": {
            "first": int(len(top_a) - below_a), "second": int(len(top_b) - below_b),
        },
        "mutual_unique_max_pairs_before_jaccard_gate": int(len(mutual_raw)),
        "mutual_unique_max_pairs_passing_jaccard": int(len(mutual_threshold)),
        "mutual_max_pairs_rejected_for_invalid_position": int(invalid_position),
        "mutual_max_pairs_rejected_for_separation_threshold": int(
            len(mutual_threshold) - invalid_position - len(within_distance)
        ),
        "mutual_max_pairs_within_150_ckpc_h": int(len(within_distance)),
        "within_distance_rejected_for_invalid_dark_matter_mass": int(invalid_mass),
        "within_distance_rejected_for_dark_matter_mass_threshold": int(
            len(within_distance) - invalid_mass - len(final)
        ),
        "mutual_max_pairs_passing_all_gates": int(len(final)),
    }
    return {
        "counts": counts,
        "pairs": [(a, b) for a, b, _k, _j, _d, _m in final],
        "overlap_counts": [int(k) for _a, _b, k, _j, _d, _m in final],
        "jaccard_values": [float(j) for _a, _b, _k, j, _d, _m in final],
        "separations_ckpc_h": [float(d) for _a, _b, _k, _j, d, _m in final],
        "dark_matter_logmass_differences_dex": [float(m) for _a, _b, _k, _j, _d, m in final],
        "second_catalog_x_shift_ckpc_h": float(shift_second_x),
    }


def distribution(values: list[float] | np.ndarray) -> dict[str, Any]:
    values = np.asarray(values, dtype=float)
    if not values.size:
        return {"count": 0, "median": None, "p90": None, "minimum": None, "maximum": None}
    if values.ndim != 1 or np.any(~np.isfinite(values)):
        raise ValueError("distribution input is not a finite one-dimensional vector")
    return {
        "count": int(values.size),
        "median": float(np.median(values)),
        "p90": float(np.quantile(values, 0.90)),
        "minimum": float(np.min(values)),
        "maximum": float(np.max(values)),
    }


def load_realization(data_dir: Path, realization: int) -> dict[str, Any]:
    path = Path(data_dir) / group_name(realization)
    particle_path = Path(data_dir) / particle_name(realization)
    tree = P0100.load_tree(Path(data_dir), int(realization))
    tree["path"] = Path(data_dir) / P0100.tree_name(int(realization))
    group = load_group_arrays(path)
    particle_ids = np.load(particle_path, mmap_mode="r", allow_pickle=False)
    selected_native, selection_counts = build_selected_id_sets(group, particle_ids)
    del particle_ids
    native_to_tree, anchor_counts = anchor_tree_departures(tree, group)
    selected_tree = {
        int(tree_row): selected_native[int(native_row)]
        for native_row, tree_row in native_to_tree.items()
        if int(native_row) in selected_native
    }
    native_positions = {
        int(native_row): np.asarray(group["subhalo_pos"][native_row], dtype=float)
        for native_row in selected_native
    }
    native_dm_mass = {
        int(native_row): float(group["subhalo_mass_type"][native_row, 1])
        for native_row in selected_native
    }
    anchor_retention = {
        "selected_particle_sets_in_native_catalog": int(len(selected_native)),
        "selected_particle_sets_with_exact_tree_anchor": int(len(selected_tree)),
        "selected_particle_sets_without_exact_tree_anchor": int(len(selected_native) - len(selected_tree)),
    }
    positions = {
        int(native_to_tree[native_row]): np.asarray(group["subhalo_pos"][native_row], dtype=float)
        for native_row in selected_native
        if native_row in native_to_tree
    }
    dark_matter_mass = {
        int(native_to_tree[native_row]): float(group["subhalo_mass_type"][native_row, 1])
        for native_row in selected_native
        if native_row in native_to_tree
    }
    roundtrip = match_particle_sets(
        selected_native, selected_native, native_positions, native_positions,
        native_dm_mass, native_dm_mass,
    )
    expected_self = {(int(row), int(row)) for row in selected_native}
    roundtrip_passed = set(roundtrip["pairs"]) == expected_self and len(roundtrip["pairs"]) == len(selected_native)
    if not roundtrip_passed:
        raise ValueError(f"{group_name(realization)} same-catalog particle overlap round trip failed")
    return {
        "realization": int(realization),
        "tree": tree,
        "group": group,
        "selected_particle_sets_by_tree_row": selected_tree,
        "positions_by_tree_row": positions,
        "dark_matter_mass_by_tree_row": dark_matter_mass,
        "selection_counts": selection_counts,
        "native_tree_anchor_counts": anchor_counts,
        "anchor_retention_counts": anchor_retention,
        "round_trip_control": {
            "candidate_sets": int(len(selected_native)),
            "self_matches": int(len(roundtrip["pairs"])),
            "passed": bool(roundtrip_passed),
        },
    }


def score_realization_pair(first: dict[str, Any], second: dict[str, Any]) -> dict[str, Any]:
    match = match_particle_sets(
        first["selected_particle_sets_by_tree_row"],
        second["selected_particle_sets_by_tree_row"],
        first["positions_by_tree_row"],
        second["positions_by_tree_row"],
        first["dark_matter_mass_by_tree_row"],
        second["dark_matter_mass_by_tree_row"],
    )
    false_match = match_particle_sets(
        first["selected_particle_sets_by_tree_row"],
        second["selected_particle_sets_by_tree_row"],
        first["positions_by_tree_row"],
        second["positions_by_tree_row"],
        first["dark_matter_mass_by_tree_row"],
        second["dark_matter_mass_by_tree_row"],
        shift_second_x=BOX_SIZE / 2.0,
    )
    lineage_first = P0100.unique_available_lineages(first["tree"])
    lineage_second = P0100.unique_available_lineages(second["tree"])
    false_for_p0100 = {
        "counts": false_match["counts"],
        "pairs": false_match["pairs"],
        "periodic_position_shift_second_x_ckpc_h": false_match["second_catalog_x_shift_ckpc_h"],
    }
    base = P0100.pair_summary(
        first["realization"], second["realization"], first["tree"], second["tree"],
        match, lineage_first, lineage_second, false_for_p0100,
    )
    base["particle_overlap_matching"] = {
        "counts_after_each_gate": match["counts"],
        "intersection_count_distribution": distribution(match["overlap_counts"]),
        "jaccard_distribution": distribution(match["jaccard_values"]),
        "periodic_separation_ckpc_h_distribution": distribution(match["separations_ckpc_h"]),
        "dark_matter_logmass_difference_dex_distribution": distribution(
            match["dark_matter_logmass_differences_dex"]
        ),
        "round_trip_controls": {
            "first": first["round_trip_control"],
            "second": second["round_trip_control"],
        },
        "within_realization_id_set_counts": {
            "first": first["selection_counts"],
            "second": second["selection_counts"],
        },
        "selected_set_tree_anchor_retention": {
            "first": first["anchor_retention_counts"],
            "second": second["anchor_retention_counts"],
        },
        "tree_source_sha256": {
            "first": first["tree"].get("source_sha256"),
            "second": second["tree"].get("source_sha256"),
        },
        "tree_to_native_anchor_counts": {
            "first": first["native_tree_anchor_counts"],
            "second": second["native_tree_anchor_counts"],
        },
        "false_match_control": {
            "second_catalog_x_shift_ckpc_h": BOX_SIZE / 2.0,
            "counts_after_each_gate": false_match["counts"],
            "accepted_matches": int(len(false_match["pairs"])),
            "outcome_free": True,
        },
        "selected_particle_ids_reported": False,
    }
    return base


def run(data_dir: Path = INPUT_DIR, manifest_path: Path = MANIFEST_PATH) -> dict[str, Any]:
    parent_metadata = P0100.metadata_only(Path(data_dir))
    if parent_metadata.get("status") != "metadata_valid":
        raise ValueError("P-0100 tree/header preflight did not pass")
    preflight = metadata_only(data_dir, manifest_path)
    pair_results = []
    for realization_a, realization_b in PAIRS:
        first = load_realization(data_dir, realization_a)
        second = load_realization(data_dir, realization_b)
        pair_results.append(score_realization_pair(first, second))
    supported_pairs = sum(bool(item["pair_gate"]["support_met"]) for item in pair_results)
    divergent_pairs = sum(bool(item["pair_gate"]["divergence_met"]) for item in pair_results)
    gate_passed = supported_pairs == len(PAIRS) and divergent_pairs >= len(PAIRS)
    return {
        "protocol": "P-0109",
        "status": "scored_gate_passed" if gate_passed else "scored_gate_not_passed",
        "parent_protocol": "P-0100",
        "suite": "CAMELS IllustrisTNG Butterfly, conditional particle-overlap counterpart comparison",
        "realization_pairs": [list(pair) for pair in PAIRS],
        "departure_snapshot": DEPARTURE,
        "native_snapshot": NATIVE_SNAPSHOT,
        "target_snapshot": TARGET,
        "selected_dark_matter_particles_per_subhalo": SELECTED_ID_COUNT,
        "minimum_jaccard": MIN_JACCARD,
        "particle_retrieval": {
            "dataset": "/PartType1/ParticleIDs",
            "source_template": (
                "https://users.flatironinstitute.org/~camels/Sims/IllustrisTNG/"
                "L25n256/BE/BE_{realization}/snapshot_072.hdf5"
            ),
            "local_storage_dtype": str(PARTICLE_ID_STORAGE_DTYPE),
            "maximum_transferred_bytes_per_snapshot": MAX_TRANSFER_BYTES,
            "manifest_and_transport_records_pinned": True,
            "range_retrieval_helper_sha256": RETRIEVAL_SCRIPT_SHA256,
            "no_whole_snapshot_fallback": True,
            "per_id_values_reported": False,
        },
        "pinned_preflight": preflight,
        "pinned_code_dependencies_sha256": {
            "analysis/camels-butterfly-oxygen-divergence.py": P0100_SCRIPT_SHA256,
            "analysis/camels-butterfly-particle-retrieval.py": RETRIEVAL_SCRIPT_SHA256,
        },
        "p0100_tree_preflight": {
            "manifest_sha256": parent_metadata["manifest_sha256"],
            "tree_files": [
                {"file": tree["file"], "sha256": tree["sha256"],
                 "snapshot_counts": tree["snapshot_counts"]}
                for tree in parent_metadata["trees"]
            ],
            "be0_native_position_identity_anchor": parent_metadata["be0_native_position_identity_anchor"],
            "abundance_values_accessed": parent_metadata["abundance_values_accessed"],
        },
        "pair_results": pair_results,
        "registered_gate": {
            "minimum_complete_close_state_matches_per_pair": P0100.MIN_COMPLETE_CLOSE_PER_PAIR,
            "minimum_pairs_with_supported_divergence": P0100.MIN_DIVERGENT_PAIRS,
            "minimum_pair_median_absolute_final_oxygen_difference_dex": P0100.MIN_FINAL_OXYGEN_DIVERGENCE,
            "supported_pairs": int(supported_pairs),
            "divergent_pairs": int(divergent_pairs),
            "passed": bool(gate_passed),
        },
        "interpretation_limit": (
            "Particle-overlap matching is an approximate cross-realization identity criterion, not a "
            "particle-level proof. The result is conditional on one initial phase, three prespecified "
            "pairs, selected 64-particle sets, matched state and final availability; it is not a universal "
            "physical stochastic floor."
        ),
    }


def synthetic_group_fixture() -> tuple[dict[str, np.ndarray], np.ndarray]:
    group_len = np.zeros((2, 6), dtype=np.int64)
    group_len[:, 1] = (200, 130)
    subhalo_len = np.zeros((3, 6), dtype=np.int64)
    subhalo_len[:, 1] = (70, 80, 70)
    group = {
        "group_len_type": group_len,
        "group_first_sub": np.asarray([0, 2], dtype=np.int64),
        "group_nsubs": np.asarray([2, 1], dtype=np.int64),
        "subhalo_grnr": np.asarray([0, 0, 1], dtype=np.int64),
        "subhalo_len_type": subhalo_len,
    }
    ids = np.arange(10_000, 10_330, dtype=np.uint64)
    return group, ids


def make_overlap_sets(n: int, base: int = 0) -> dict[int, np.ndarray]:
    result = {}
    for row in range(n):
        start = int(base + row * 128)
        result[row] = np.arange(start, start + SELECTED_ID_COUNT, dtype=np.uint64)
    return result


def make_half_overlap_sets(first: dict[int, np.ndarray]) -> dict[int, np.ndarray]:
    result = {}
    for row, values in first.items():
        start = 1_000_000 + int(row) * 128
        result[int(row)] = np.concatenate((
            np.asarray(values[:32], dtype=np.uint64),
            np.arange(start, start + 32, dtype=np.uint64),
        ))
    return result


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    group, ids = synthetic_group_fixture()
    selected, selection_counts = build_selected_id_sets(group, ids)
    check(set(selected) == {0, 1, 2}
          and selected[0].tolist() == list(range(10_000, 10_064))
          and selected[1].tolist() == list(range(10_070, 10_134))
          and selected[2].tolist() == list(range(10_200, 10_264)),
          "FOF and prior-subhalo cumulative offsets or archived order are wrong")
    check(selection_counts["selected_id_intersections_between_subhalos"] == 0,
          "synthetic disjoint particle sets were not preserved")
    ids_with_trailing_ungrouped = np.concatenate((
        ids,
        np.arange(10_330, 10_338, dtype=np.uint64),
    ))
    trailing_selected, trailing_counts = build_selected_id_sets(group, ids_with_trailing_ungrouped)
    check(
        set(trailing_selected) == set(selected)
        and all(np.array_equal(trailing_selected[row], selected[row]) for row in selected)
        and trailing_counts["grouped_dm_particle_count"] == len(ids)
        and trailing_counts["ungrouped_trailing_dm_particle_count"] == 8
        and trailing_counts["particle_id_array_length"] == len(ids_with_trailing_ungrouped),
        "trailing ungrouped DM particles were not retained outside the FOF prefix",
    )
    oversized_group = {key: value.copy() for key, value in group.items()}
    oversized_group["group_len_type"][0, 1] += 1
    try:
        build_selected_id_sets(oversized_group, ids)
        grouped_prefix_overflow_failed = False
    except ValueError:
        grouped_prefix_overflow_failed = True
    check(grouped_prefix_overflow_failed, "grouped FOF prefix longer than PartType1 IDs was accepted")
    misaligned_group = {key: value.copy() for key, value in group.items()}
    misaligned_group["subhalo_grnr"][1] = 1
    try:
        build_selected_id_sets(misaligned_group, ids)
        offset_alignment_failed = False
    except ValueError:
        offset_alignment_failed = True
    check(offset_alignment_failed, "misaligned native FOF/subhalo offsets were accepted")

    anchored, anchor_counts = anchor_native_rows(
        np.asarray([10, 11], dtype=np.int64),
        np.asarray([1, 0], dtype=np.int64),
        np.asarray([501, 500], dtype=np.int64),
        np.asarray([[BOX_SIZE - 0.001, 2.0, 3.0], [1.0, 2.0, 3.0]], dtype=float),
        np.asarray([500, 501], dtype=np.int64),
        np.asarray([[1.0, 2.0, 3.0], [0.001, 2.0, 3.0]], dtype=float),
    )
    check(anchored == {1: 10, 0: 11}
          and anchor_counts["both_position_and_mostbound_pass"] == 2,
          "within-file Subfind row, most-bound ID and periodic position anchor failed")
    broken_anchor, broken_counts = anchor_native_rows(
        np.asarray([10, 11], dtype=np.int64),
        np.asarray([1, 0], dtype=np.int64),
        np.asarray([501, 999], dtype=np.int64),
        np.asarray([[BOX_SIZE - 0.001, 2.0, 3.0], [1.0, 2.0, 3.0]], dtype=float),
        np.asarray([500, 501], dtype=np.int64),
        np.asarray([[1.0, 2.0, 3.0], [0.001, 2.0, 3.0]], dtype=float),
    )
    check(broken_anchor == {1: 10} and broken_counts["mostbound_identity_matches"] == 1,
          "within-file most-bound mismatch was retained")

    roundtrip_sets = make_overlap_sets(4)
    positions = {row: np.asarray([100.0 * row, 0.0, 0.0]) for row in roundtrip_sets}
    masses = {row: 10.0 for row in roundtrip_sets}
    roundtrip = match_particle_sets(roundtrip_sets, roundtrip_sets, positions, positions, masses, masses)
    check(set(roundtrip["pairs"]) == {(row, row) for row in roundtrip_sets},
          "same-catalog overlap round trip did not recover every identity")

    # Exactly 32 shared of 64 gives J=1/3 and passes; periodic positions wrap.
    first_sets = {0: np.arange(64, dtype=np.uint64)}
    second_sets = {1: np.concatenate((np.arange(32, dtype=np.uint64),
                                      np.arange(100, 132, dtype=np.uint64)))}
    overlap = match_particle_sets(
        first_sets, second_sets,
        {0: np.asarray([0.1, 0.0, 0.0])},
        {1: np.asarray([BOX_SIZE - 0.1, 0.0, 0.0])},
        {0: 10.0}, {1: 10.0},
    )
    check(overlap["pairs"] == [(0, 1)]
          and overlap["overlap_counts"] == [32]
          and abs(overlap["jaccard_values"][0] - MIN_JACCARD) < 1e-12
          and overlap["separations_ckpc_h"][0] < 0.21,
          "Jaccard threshold or periodic position match is incorrect")
    tie_sets_a = {0: np.arange(64, dtype=np.uint64)}
    tie_sets_b = {
        1: np.concatenate((np.arange(0, 32, dtype=np.uint64), np.arange(100, 132, dtype=np.uint64))),
        2: np.concatenate((np.arange(32, 64, dtype=np.uint64), np.arange(200, 232, dtype=np.uint64))),
    }
    ties = match_particle_sets(
        tie_sets_a, tie_sets_b,
        {0: np.zeros(3)}, {1: np.zeros(3), 2: np.zeros(3)},
        {0: 1.0}, {1: 1.0, 2: 1.0},
    )
    check(not ties["pairs"] and ties["counts"]["sets_with_tied_largest_overlap_rejected"]["first"] == 1,
          "tied largest Jaccard counterpart was not rejected")
    subthreshold = {1: np.concatenate((np.arange(31, dtype=np.uint64),
                                       np.arange(100, 133, dtype=np.uint64)))}
    below = match_particle_sets(
        tie_sets_a, subthreshold,
        {0: np.zeros(3)}, {1: np.zeros(3)}, {0: 1.0}, {1: 1.0},
    )
    check(not below["pairs"]
          and below["counts"]["unique_best_below_jaccard_one_third"] == {"first": 1, "second": 1},
          "subthreshold Jaccard candidate was retained")
    shifted = match_particle_sets(
        tie_sets_a, second_sets,
        {0: np.zeros(3)}, {1: np.asarray([0.0, 0.0, 0.0])},
        {0: 1.0}, {1: 1.0}, shift_second_x=BOX_SIZE / 2.0,
    )
    check(not shifted["pairs"] and shifted["counts"]["mutual_max_pairs_rejected_for_separation_threshold"] == 1,
          "half-box spatial false-match control retained a counterpart")

    # Use P-0100 synthetic lineages to exercise both matched-state definitions.
    tree_a = P0100.synthetic_tree(40, 10001, 1_000_000, final_shift_dex=0.0)
    tree_b = P0100.synthetic_tree(40, 10001, 2_000_000, final_shift_dex=0.08, position_offset=2.0)
    departure_rows = np.flatnonzero(tree_a["arrays"][2] == DEPARTURE)
    state_sets_a = {}
    state_sets_b = {}
    for index, row in enumerate(departure_rows):
        start = index * 128
        state_sets_a[int(row)] = np.arange(start, start + 64, dtype=np.uint64)
        state_sets_b[int(row)] = np.concatenate((
            np.arange(start, start + 32, dtype=np.uint64),
            np.arange(100_000 + index * 32, 100_032 + index * 32, dtype=np.uint64),
        ))
    state_pos_a = {int(row): tree_a["positions"][row] for row in departure_rows}
    state_pos_b = {int(row): tree_b["positions"][row] for row in departure_rows}
    state_mass_a = {int(row): 1.0 for row in departure_rows}
    state_mass_b = {int(row): 1.0 for row in departure_rows}
    state_match = match_particle_sets(state_sets_a, state_sets_b, state_pos_a, state_pos_b,
                                      state_mass_a, state_mass_b)
    tree_a["path"] = Path("synthetic-a")
    tree_b["path"] = Path("synthetic-b")
    synthetic_first = {
        "realization": 0, "tree": tree_a, "selected_particle_sets_by_tree_row": state_sets_a,
        "positions_by_tree_row": state_pos_a, "dark_matter_mass_by_tree_row": state_mass_a,
        "round_trip_control": {"candidate_sets": 40, "self_matches": 40, "passed": True},
        "selection_counts": {"exact64": 40}, "native_tree_anchor_counts": {"anchored": 40},
        "anchor_retention_counts": {"anchored": 40},
    }
    synthetic_second = {
        "realization": 1, "tree": tree_b, "selected_particle_sets_by_tree_row": state_sets_b,
        "positions_by_tree_row": state_pos_b, "dark_matter_mass_by_tree_row": state_mass_b,
        "round_trip_control": {"candidate_sets": 40, "self_matches": 40, "passed": True},
        "selection_counts": {"exact64": 40}, "native_tree_anchor_counts": {"anchored": 40},
        "anchor_retention_counts": {"anchored": 40},
    }
    summary = score_realization_pair(synthetic_first, synthetic_second)
    check(len(state_match["pairs"]) == 40
          and summary["pair_gate"]["complete_close_state_matches"] == 40
          and summary["pair_gate"]["divergence_met"]
          and summary["particle_overlap_matching"]["false_match_control"]["accepted_matches"] == 0
          and abs(summary["pair_gate"]["median_absolute_final_oxygen_difference_dex"] - 0.08) < 1e-10,
          "planted final divergence failed P-0100 close-state gate through overlap matching")
    changed = P0100.synthetic_tree(40, 10001, 2_000_000, final_shift_dex=0.20, position_offset=2.0)
    changed_pos = {int(row): changed["positions"][row] for row in departure_rows}
    changed_match = match_particle_sets(state_sets_a, state_sets_b, state_pos_a, changed_pos,
                                        state_mass_a, state_mass_b)
    check(state_match["pairs"] == changed_match["pairs"],
          "particle matching changed when only synthetic final oxygen changed")
    return {
        "protocol": "P-0109",
        "status": "synthetic_checks_passed",
        "synthetic_assertions": checks,
        "real_particle_values_accessed": False,
        "real_oxygen_values_accessed": False,
        "real_score_computed": False,
        "categories_checked": [
            "cumulative FOF and subgroup offsets", "trailing ungrouped DM particle handling",
            "first 64 unique IDs in archived order",
            "within-file ID set disjointness", "exact Subfind row and most-bound anchor",
            "periodic anchor position", "same-catalog round trip", "Jaccard threshold",
            "Jaccard tie rejection", "subthreshold overlap rejection", "periodic wraparound",
            "half-box false-match control", "P-0100 all-state/close-state integration",
            "final-abundance-independent overlap matching",
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    modes.add_argument("--metadata-only", action="store_true", help="verify input hashes and schemas only")
    modes.add_argument("--score", action="store_true", help="read pinned particle/abundance arrays after freeze")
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
        result = {"protocol": "P-0109", "status": "blocked_before_score", "reason": str(error)}
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
