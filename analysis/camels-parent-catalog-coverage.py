"""P-0040 audit of the original CAMELS TNG catalogue denominator.

The default mode performs the frozen join and reports aggregate counts only.
Use --metadata-only to verify pinned bytes and HDF5 metadata without reading
any real Subhalo values; --self-test uses temporary synthetic HDF5 fixtures.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import tempfile

import h5py
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
BOXES = (12, 13, 14)
DEPARTURE_TO_GROUP_SNAPSHOT = {24: 72, 29: 82}
EXPECTED_REDSHIFT = {24: 0.54, 29: 0.21}
EXPECTED_BOX_SIZE = 25_000.0
RELATIVE_TOLERANCE = 1e-6
ABSOLUTE_TOLERANCE = 1e-9
MAX_FIELD_MISMATCH_FRACTION = 0.01

GROUP_FIELDS = (
    "SubhaloMassType",
    "SubhaloSFR",
    "SubhaloGasMetalFractionsSfrWeighted",
)
TREE_FIELDS = (
    "SnapNum",
    "SubfindID",
    *GROUP_FIELDS,
)
FIELD_SLICES = {
    "gas_mass": ("SubhaloMassType", 0),
    "stellar_mass": ("SubhaloMassType", 4),
    "sfr": ("SubhaloSFR", None),
    "hydrogen_sfr_weighted": ("SubhaloGasMetalFractionsSfrWeighted", 0),
    "oxygen_sfr_weighted": ("SubhaloGasMetalFractionsSfrWeighted", 4),
}


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_required_hashes(manifest_path, names):
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError(f"{manifest_path} must contain a filename-to-SHA256 object")
    result = {}
    for name in names:
        expected = manifest.get(name)
        if not isinstance(expected, str) or len(expected) != 64:
            raise ValueError(f"Hash manifest has no valid SHA-256 for {name}")
        try:
            int(expected, 16)
        except ValueError as error:
            raise ValueError(f"Hash manifest has an invalid SHA-256 for {name}") from error
        result[name] = expected.lower()
    return result


def verify_digest(path, expected):
    actual = sha256_file(path)
    if actual != expected:
        raise ValueError(f"{Path(path).name} input SHA-256 mismatch")
    return actual


def plain_scalar(value):
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.ndarray):
        return [plain_scalar(item) for item in value.tolist()]
    if isinstance(value, np.generic):
        return plain_scalar(value.item())
    return value


def dataset_schema(dataset):
    return {"shape": list(dataset.shape), "dtype": str(dataset.dtype)}


def inspect_catalog(path, expected_hash, legacy_departure, expected_box_size=EXPECTED_BOX_SIZE):
    """Verify a catalog's bytes, schema, and header without reading data arrays."""
    path = Path(path)
    digest = verify_digest(path, expected_hash)
    with h5py.File(path, "r") as source:
        if "Header" not in source or "Subhalo" not in source:
            raise ValueError(f"{path.name} lacks Header or Subhalo group")
        header = source["Header"].attrs
        required_header = ("BoxSize", "Time", "Redshift", "Nsubgroups_Total", "NumFiles")
        absent = [name for name in required_header if name not in header]
        if absent:
            raise ValueError(f"{path.name} Header is missing {absent}")

        schema = {}
        subhalo_count = int(header["Nsubgroups_Total"])
        for name, dataset in source["Subhalo"].items():
            if not isinstance(dataset, h5py.Dataset):
                continue
            schema[name] = dataset_schema(dataset)
            if not dataset.shape or dataset.shape[0] != subhalo_count:
                raise ValueError(f"{path.name} has inconsistent Subhalo/{name} row count")

        expected_shapes = {
            "SubhaloMassType": (subhalo_count, 6),
            "SubhaloSFR": (subhalo_count,),
            "SubhaloGasMetalFractionsSfrWeighted": (subhalo_count, 10),
        }
        for name, shape in expected_shapes.items():
            if name not in source["Subhalo"] or source["Subhalo"][name].shape != shape:
                actual = source["Subhalo"][name].shape if name in source["Subhalo"] else None
                raise ValueError(f"{path.name} has unexpected Subhalo/{name} shape: {actual}")
            if source["Subhalo"][name].dtype.kind != "f":
                raise ValueError(f"{path.name} Subhalo/{name} must use a floating-point dtype")

        box_size = float(header["BoxSize"])
        time = float(header["Time"])
        redshift = float(header["Redshift"])
        if not math.isclose(box_size, expected_box_size, rel_tol=0.0, abs_tol=1e-6):
            raise ValueError(f"{path.name} has unexpected BoxSize {box_size}")
        if not (math.isfinite(time) and 0.0 < time <= 1.0):
            raise ValueError(f"{path.name} has invalid Header Time {time}")
        if not (math.isfinite(redshift) and redshift >= 0.0):
            raise ValueError(f"{path.name} has invalid Header Redshift {redshift}")
        if abs(redshift - EXPECTED_REDSHIFT[legacy_departure]) > 0.03:
            raise ValueError(f"{path.name} does not match legacy departure {legacy_departure}")
        if not math.isclose(time, 1.0 / (1.0 + redshift), rel_tol=0.0, abs_tol=1e-4):
            raise ValueError(f"{path.name} has inconsistent Time and Redshift")
        if "Nsubgroups_ThisFile" in header and int(header["Nsubgroups_ThisFile"]) != subhalo_count:
            raise ValueError(f"{path.name} has inconsistent Nsubgroups_ThisFile")
        if int(header["NumFiles"]) != 1:
            raise ValueError(f"{path.name} is split across multiple catalog files")

        version_keys = ("CatalogueVersion", "CatalogVersion", "Version", "Git_commit", "Git_date")
        version_metadata = {
            name: plain_scalar(header[name]) for name in version_keys if name in header
        }
        return {
            "filename": path.name,
            "sha256": digest,
            "group_snapshot": DEPARTURE_TO_GROUP_SNAPSHOT[legacy_departure],
            "header": {
                "BoxSize": box_size,
                "Time": time,
                "Redshift": redshift,
                "Nsubgroups_Total": subhalo_count,
                "Nsubgroups_ThisFile": int(header["Nsubgroups_ThisFile"])
                if "Nsubgroups_ThisFile" in header else None,
                "NumFiles": int(header["NumFiles"]),
                "version_metadata": version_metadata,
            },
            "subhalo_rows": subhalo_count,
            "subhalo_dataset_count": len(schema),
            "required_schema": {name: schema[name] for name in expected_shapes},
            "catalogue_values_read": False,
        }


def inspect_tree(path, expected_hash):
    """Verify tree bytes and the fields needed by P-0040 without reading rows."""
    path = Path(path)
    digest = verify_digest(path, expected_hash)
    with h5py.File(path, "r") as source:
        missing = [name for name in TREE_FIELDS if name not in source]
        if missing:
            raise ValueError(f"{path.name} is missing required tree fields {missing}")
        rows = source["SubfindID"].shape[0]
        expected_shapes = {
            "SnapNum": (rows,),
            "SubfindID": (rows,),
            "SubhaloMassType": (rows, 6),
            "SubhaloSFR": (rows,),
            "SubhaloGasMetalFractionsSfrWeighted": (rows, 10),
        }
        schema = {}
        for name, shape in expected_shapes.items():
            dataset = source[name]
            if dataset.shape != shape:
                raise ValueError(f"{path.name} has unexpected {name} shape {dataset.shape}")
            if name not in ("SnapNum", "SubfindID") and dataset.dtype.kind != "f":
                raise ValueError(f"{path.name} {name} must use a floating-point dtype")
            schema[name] = dataset_schema(dataset)
        for name in ("SnapNum", "SubfindID"):
            if source[name].dtype.kind not in "iu":
                raise ValueError(f"{path.name} {name} must use an integer dtype")
        return {
            "filename": path.name,
            "sha256": digest,
            "tree_rows": rows,
            "required_schema": schema,
            "tree_values_read": False,
        }


def finite_positive(*values):
    return np.logical_and.reduce([np.isfinite(value) & (value > 0) for value in values])


def eligible_rows(mass_type, sfr, elements):
    gas = mass_type[:, 0]
    stellar = mass_type[:, 4]
    hydrogen = elements[:, 0]
    oxygen = elements[:, 4]
    return (stellar >= 0.1) & finite_positive(gas, stellar, sfr, hydrogen, oxygen)


def checked_departure_keys(snapshots, subfind_ids, departure, catalogue_rows):
    if snapshots.shape != subfind_ids.shape:
        raise ValueError("SnapNum and SubfindID must have matching shapes")
    mask = snapshots == departure
    keys = np.asarray(subfind_ids[mask], dtype=np.int64)
    if np.any(keys < 0):
        raise ValueError("negative SubfindID at the requested departure")
    if np.any(keys >= catalogue_rows):
        raise ValueError("SubfindID is outside the native catalog row range")
    if len(np.unique(keys)) != len(keys):
        raise ValueError("duplicate SubfindID at the requested departure")
    return mask, keys


def payload_diagnostics(tree_fields, group_fields, keys):
    """Compare only the five P-0040 shared scalar values; return aggregates."""
    diagnostics = {}
    for label, (field, component) in FIELD_SLICES.items():
        tree_values = tree_fields[field]
        group_values = group_fields[field][keys]
        if component is not None:
            tree_values = tree_values[:, component]
            group_values = group_values[:, component]
        close = np.isclose(
            tree_values,
            group_values,
            rtol=RELATIVE_TOLERANCE,
            atol=ABSOLUTE_TOLERANCE,
            equal_nan=True,
        )
        difference = np.abs(tree_values - group_values)
        finite_difference = difference[np.isfinite(difference)]
        mismatch_count = int(np.count_nonzero(~close))
        tree_count = len(keys)
        diagnostics[label] = {
            "compared_tree_records": tree_count,
            "mismatch_count": mismatch_count,
            "mismatch_fraction": mismatch_count / tree_count if tree_count else None,
            "absolute_difference_summary": {
                "finite_count": int(finite_difference.size),
                "mean": float(np.mean(finite_difference)) if finite_difference.size else None,
                "median": float(np.median(finite_difference)) if finite_difference.size else None,
                "p95": float(np.quantile(finite_difference, 0.95)) if finite_difference.size else None,
                "max": float(np.max(finite_difference)) if finite_difference.size else None,
            },
        }
    rates = [item["mismatch_fraction"] for item in diagnostics.values()]
    compatible = bool(rates and all(rate is not None and rate <= MAX_FIELD_MISMATCH_FRACTION for rate in rates))
    return diagnostics, compatible


def coverage_counts(tree_fields, group_fields, keys):
    group_eligible = eligible_rows(
        group_fields["SubhaloMassType"],
        group_fields["SubhaloSFR"],
        group_fields["SubhaloGasMetalFractionsSfrWeighted"],
    )
    tree_eligible = eligible_rows(
        tree_fields["SubhaloMassType"],
        tree_fields["SubhaloSFR"],
        tree_fields["SubhaloGasMetalFractionsSfrWeighted"],
    )
    present = np.zeros(len(group_eligible), dtype=bool)
    present[keys] = True
    catalog_matched_eligible = group_eligible[keys]
    discrepancies = int(np.count_nonzero(tree_eligible != catalog_matched_eligible))
    return {
        "catalog_eligible": int(np.count_nonzero(group_eligible)),
        "matched_catalog_eligible": int(np.count_nonzero(catalog_matched_eligible)),
        "eligible_absent_from_tree": int(np.count_nonzero(group_eligible & ~present)),
        "tree_eligible": int(np.count_nonzero(tree_eligible)),
        "shared_row_eligibility_discrepancies": discrepancies,
        "tree_records_at_departure": int(len(keys)),
    }


def availability_fraction_summary(available, catalog_eligible, absent_eligible):
    if catalog_eligible == 0:
        return {
            "identified_fraction_of_catalog_eligible": None,
            "absent_status_sensitivity_range": None,
        }
    if available < 0 or absent_eligible < 0 or available + absent_eligible > catalog_eligible:
        raise ValueError("availability counts do not fit the catalog denominator")
    return {
        "identified_fraction_of_catalog_eligible": available / catalog_eligible,
        "absent_status_sensitivity_range": [
            available / catalog_eligible,
            (available + absent_eligible) / catalog_eligible,
        ],
    }


def read_i39_counts(result_path, box, departure):
    result = json.loads(Path(result_path).read_text(encoding="utf-8"))
    horizon = result["horizons"][str(departure)]
    row = next(item for item in horizon["test_boxes"] if int(item["box"]) == box)
    return {
        "main_available": int(row["counts"]["main_available"]),
        "eligible": int(row["counts"]["eligible"]),
    }


def load_group_fields(path):
    with h5py.File(path, "r") as source:
        return {name: source["Subhalo"][name][:] for name in GROUP_FIELDS}


def load_tree_fields(path):
    with h5py.File(path, "r") as source:
        return {name: source[name][:] for name in TREE_FIELDS}


def audit_pair(tree_fields, group_fields, departure):
    catalogue_rows = len(group_fields["SubhaloSFR"])
    mask, keys = checked_departure_keys(
        tree_fields["SnapNum"], tree_fields["SubfindID"], departure, catalogue_rows
    )
    selected_tree = {
        name: values[mask] for name, values in tree_fields.items() if name != "SnapNum"
    }
    selected_group = {name: values for name, values in group_fields.items()}
    payload, compatible = payload_diagnostics(selected_tree, selected_group, keys)
    if not compatible:
        return {
            "payload_compatible": False,
            "field_comparisons": payload,
            "denominator_audit": {"status": "blocked_payload_mismatch"},
        }
    counts = coverage_counts(selected_tree, selected_group, keys)
    return {
        "payload_compatible": True,
        "field_comparisons": payload,
        "denominator_audit": counts,
    }


def filenames():
    group_names = {
        (box, departure): f"camels-tng-cv{box}-groups-{group_snapshot:03d}.hdf5"
        for box in BOXES
        for departure, group_snapshot in DEPARTURE_TO_GROUP_SNAPSHOT.items()
    }
    tree_names = {box: f"camels-tng-cv{box}-tree.hdf5" for box in BOXES}
    return group_names, tree_names


def metadata_only(data_dir, group_manifest, tree_manifest):
    data_dir = Path(data_dir)
    group_names, tree_names = filenames()
    group_hashes = read_required_hashes(group_manifest, group_names.values())
    tree_hashes = read_required_hashes(tree_manifest, tree_names.values())
    tree_metadata = {
        box: inspect_tree(data_dir / tree_names[box], tree_hashes[tree_names[box]])
        for box in BOXES
    }
    catalogues = {}
    for (box, departure), name in group_names.items():
        catalogues[f"cv{box}_departure{departure}"] = inspect_catalog(
            data_dir / name, group_hashes[name], departure
        )
    return {
        "protocol": "P-0040",
        "stage": "metadata_only",
        "snapshot_mapping_legacy_to_group": DEPARTURE_TO_GROUP_SNAPSHOT,
        "source_sha256": {**tree_hashes, **group_hashes},
        "tree_metadata": tree_metadata,
        "group_catalogues": catalogues,
        "real_tree_values_read": False,
        "real_catalogue_values_read": False,
        "eligibility_compared": False,
    }


def full_audit(data_dir, group_manifest, tree_manifest, i39_result):
    data_dir = Path(data_dir)
    group_names, tree_names = filenames()
    group_hashes = read_required_hashes(group_manifest, group_names.values())
    tree_hashes = read_required_hashes(tree_manifest, tree_names.values())
    by_departure = {departure: [] for departure in DEPARTURE_TO_GROUP_SNAPSHOT}
    for box in BOXES:
        tree_name = tree_names[box]
        tree_path = data_dir / tree_name
        tree_meta = inspect_tree(tree_path, tree_hashes[tree_name])
        tree_fields_all = load_tree_fields(tree_path)
        if len(tree_fields_all["SnapNum"]) != tree_meta["tree_rows"]:
            raise ValueError(f"{tree_name} changed between metadata check and read")
        for departure, group_snapshot in DEPARTURE_TO_GROUP_SNAPSHOT.items():
            group_name = group_names[(box, departure)]
            group_path = data_dir / group_name
            catalog_meta = inspect_catalog(group_path, group_hashes[group_name], departure)
            group_fields = load_group_fields(group_path)
            audit = audit_pair(tree_fields_all, group_fields, departure)
            row = {
                "box": box,
                "legacy_departure": departure,
                "group_snapshot": group_snapshot,
                "group_catalog_header": catalog_meta["header"],
                "payload_compatible": audit["payload_compatible"],
                "field_comparisons": audit["field_comparisons"],
                "denominator_audit": audit["denominator_audit"],
            }
            if audit["payload_compatible"]:
                counts = audit["denominator_audit"]
                i39 = read_i39_counts(i39_result, box, departure)
                reconciled = i39["eligible"] == counts["tree_eligible"]
                row["i0039_counts"] = i39
                row["eligible_count_reconciles_with_i0039"] = reconciled
                if not reconciled:
                    row["availability_transfer"] = {
                        "status": "blocked_i0039_eligibility_reconciliation",
                        "identified_fraction_of_catalog_eligible": None,
                        "absent_status_sensitivity_range": None,
                    }
                elif counts["shared_row_eligibility_discrepancies"]:
                    row["availability_transfer"] = {
                        "status": "blocked_shared_row_eligibility_discrepancy",
                        "identified_fraction_of_catalog_eligible": None,
                        "absent_status_sensitivity_range": None,
                    }
                else:
                    fractions = availability_fraction_summary(
                        i39["main_available"],
                        counts["catalog_eligible"],
                        counts["eligible_absent_from_tree"],
                    )
                    row["availability_transfer"] = {
                        "status": "aggregate_numerator_reconciled",
                        "main_available_numerator_from_i0039": i39["main_available"],
                        **fractions,
                        "absent_rows_interpretation": "fate_unclassified",
                    }
            by_departure[departure].append(row)

    horizons = {}
    for departure, rows in by_departure.items():
        valid = [row for row in rows if row.get("availability_transfer", {}).get("status") == "aggregate_numerator_reconciled"]
        overall = None
        if len(valid) == len(BOXES):
            total_eligible = sum(row["denominator_audit"]["catalog_eligible"] for row in valid)
            total_absent = sum(row["denominator_audit"]["eligible_absent_from_tree"] for row in valid)
            total_available = sum(row["i0039_counts"]["main_available"] for row in valid)
            overall = availability_fraction_summary(total_available, total_eligible, total_absent)
            overall["catalog_eligible"] = total_eligible
            overall["main_available_numerator_from_i0039"] = total_available
            overall["eligible_absent_from_tree"] = total_absent
            overall["absent_rows_interpretation"] = "fate_unclassified"
        horizons[str(departure)] = {"boxes": rows, "overall": overall}
    return {
        "protocol": "P-0040",
        "stage": "full_audit",
        "snapshot_mapping_legacy_to_group": DEPARTURE_TO_GROUP_SNAPSHOT,
        "field_tolerance": {"rtol": RELATIVE_TOLERANCE, "atol": ABSOLUTE_TOLERANCE},
        "max_per_field_mismatch_fraction": MAX_FIELD_MISMATCH_FRACTION,
        "source_sha256": {**tree_hashes, **group_hashes},
        "horizons": horizons,
    }


def write_synthetic_catalog(path):
    with h5py.File(path, "w") as target:
        header = target.create_group("Header")
        header.attrs["BoxSize"] = EXPECTED_BOX_SIZE
        header.attrs["Time"] = 1.0 / 1.54
        header.attrs["Redshift"] = 0.54
        header.attrs["Nsubgroups_Total"] = 4
        header.attrs["Nsubgroups_ThisFile"] = 4
        header.attrs["NumFiles"] = 1
        header.attrs["Git_commit"] = b"synthetic-fixture"
        subhalo = target.create_group("Subhalo")
        subhalo.create_dataset("SubhaloMassType", data=np.zeros((4, 6), dtype=np.float32))
        subhalo.create_dataset("SubhaloSFR", data=np.zeros(4, dtype=np.float32))
        subhalo.create_dataset(
            "SubhaloGasMetalFractionsSfrWeighted", data=np.zeros((4, 10), dtype=np.float32)
        )


def self_test():
    with tempfile.TemporaryDirectory(prefix="asap-p0040-") as temporary:
        path = Path(temporary) / "synthetic-groups-072.hdf5"
        write_synthetic_catalog(path)
        metadata = inspect_catalog(path, sha256_file(path), legacy_departure=24)
        assert metadata["subhalo_rows"] == 4
        assert metadata["catalogue_values_read"] is False
        assert metadata["header"]["version_metadata"]["Git_commit"] == "synthetic-fixture"

    group_mass = np.zeros((4, 6), dtype=np.float64)
    group_mass[:, 0] = [1.0, 1.0, 0.0, 1.0]
    group_mass[:, 4] = [0.2, 0.2, 0.0, 0.3]
    group_sfr = np.array([1.0, 1.0, 0.0, 2.0])
    group_elements = np.ones((4, 10), dtype=np.float64)
    group_elements[2, 0] = 0.0
    group = {
        "SubhaloMassType": group_mass,
        "SubhaloSFR": group_sfr,
        "SubhaloGasMetalFractionsSfrWeighted": group_elements,
    }
    keys = np.array([0, 2, 3], dtype=np.int64)
    tree = {
        "SnapNum": np.array([24, 24, 24], dtype=np.int16),
        "SubfindID": keys,
        "SubhaloMassType": group_mass[keys].copy(),
        "SubhaloSFR": group_sfr[keys].copy(),
        "SubhaloGasMetalFractionsSfrWeighted": group_elements[keys].copy(),
    }
    audit = audit_pair(tree, group, departure=24)
    counts = audit["denominator_audit"]
    assert audit["payload_compatible"]
    assert counts["catalog_eligible"] == 3
    assert counts["matched_catalog_eligible"] == 2
    assert counts["eligible_absent_from_tree"] == 1
    assert counts["shared_row_eligibility_discrepancies"] == 0
    fraction = availability_fraction_summary(1, 3, 1)
    assert np.allclose(fraction["absent_status_sensitivity_range"], [1 / 3, 2 / 3])

    bad_tree = {name: values.copy() for name, values in tree.items()}
    bad_tree["SubfindID"][1] = bad_tree["SubfindID"][0]
    try:
        audit_pair(bad_tree, group, departure=24)
    except ValueError as error:
        assert "duplicate" in str(error)
    else:
        raise AssertionError("duplicate SubfindID guard did not fire")

    bad_tree = {name: values.copy() for name, values in tree.items()}
    bad_tree["SubfindID"][0] = 4
    try:
        audit_pair(bad_tree, group, departure=24)
    except ValueError as error:
        assert "outside" in str(error)
    else:
        raise AssertionError("out-of-range SubfindID guard did not fire")

    mismatch_tree = {name: values.copy() for name, values in tree.items()}
    mismatch_tree["SubhaloSFR"][0] += 0.1
    mismatch = audit_pair(mismatch_tree, group, departure=24)
    assert not mismatch["payload_compatible"]
    assert mismatch["denominator_audit"]["status"] == "blocked_payload_mismatch"
    assert mismatch["field_comparisons"]["sfr"]["mismatch_count"] == 1

    keys_at_gate = np.arange(100, dtype=np.int64)
    gate_group = {
        "SubhaloMassType": np.zeros((100, 6), dtype=np.float64),
        "SubhaloSFR": np.zeros(100, dtype=np.float64),
        "SubhaloGasMetalFractionsSfrWeighted": np.zeros((100, 10), dtype=np.float64),
    }
    gate_tree = {
        "SnapNum": np.full(100, 24, dtype=np.int16),
        "SubfindID": keys_at_gate.copy(),
        "SubhaloMassType": gate_group["SubhaloMassType"].copy(),
        "SubhaloSFR": gate_group["SubhaloSFR"].copy(),
        "SubhaloGasMetalFractionsSfrWeighted": gate_group["SubhaloGasMetalFractionsSfrWeighted"].copy(),
    }
    gate_tree["SubhaloSFR"][0] = 0.1
    at_gate = audit_pair(gate_tree, gate_group, departure=24)
    assert at_gate["payload_compatible"]
    assert at_gate["field_comparisons"]["sfr"]["mismatch_fraction"] == 0.01
    return {
        "protocol": "P-0040",
        "synthetic_assertions": 16,
        "real_inputs_opened": False,
        "real_eligibility_compared": False,
        "real_copied_fields_compared": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--metadata-only", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=ROOT / ".git" / "asap-session-inputs")
    parser.add_argument(
        "--group-manifest",
        type=Path,
        default=ROOT / "research" / "camels-tng-parent-catalog-hashes.json",
    )
    parser.add_argument(
        "--tree-manifest",
        type=Path,
        default=ROOT / "research" / "camels-tng-departure-hashes.json",
    )
    parser.add_argument(
        "--i39-result",
        type=Path,
        default=ROOT / "results" / "camels-departure-availability.json",
    )
    args = parser.parse_args()
    if args.self_test:
        output = self_test()
    elif args.metadata_only:
        output = metadata_only(args.data_dir, args.group_manifest, args.tree_manifest)
    else:
        output = full_audit(args.data_dir, args.group_manifest, args.tree_manifest, args.i39_result)
    print(json.dumps(output, indent=2, allow_nan=False))
