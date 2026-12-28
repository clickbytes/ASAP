"""P-0026 oxygen forecast and opt-in P-0027 Astrid transfer control."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEPARTURES = (24, 29)
TARGET = 33
ASTRID_DEPARTURES = {24: 72, 29: 82}
ASTRID_TARGET = 90
ASTRID_SNAPSHOT_COUNT = 91
MODELS = {"mass_sfr": (0, 1), "mass_sfr_oxygen": (0, 1, 2),
          "mass_sfr_oxygen_gas": (0, 1, 2, 3)}
FIELDS = ("SubhaloID", "FirstProgenitorID", "SnapNum", "SubhaloMassType",
          "SubhaloSFR", "SubhaloGasMetalFractionsSfrWeighted")
ELEMENT_ORDERS = {
    "IllustrisTNG": ("H", "He", "C", "N", "O", "Ne", "Mg", "Si", "Fe", "other"),
    "Astrid": ("H", "He", "C", "N", "O", "Ne", "Mg", "Si", "Fe"),
}


class RankError(ValueError):
    def __init__(self, rank, columns):
        super().__init__("Rank-deficient training design")
        self.rank = rank
        self.columns = columns


def main_progenitor(start, departure, id_to_row, progenitor_ids, snapshots):
    row = start
    while snapshots[row] > departure:
        parent = id_to_row.get(int(progenitor_ids[row]))
        if parent is None:
            return None, "missing_link"
        if snapshots[parent] >= snapshots[row]:
            return None, "nondecreasing_snapshot"
        row = parent
    return (row, None) if snapshots[row] == departure else (None, "skipped_snapshot")


def finite_positive(*values):
    return all(np.isfinite(value) and value > 0 for value in values)


def oxygen_number_proxy(hydrogen, oxygen):
    return 12 + np.log10(float(oxygen) / (16 * float(hydrogen)))


def prepare_horizon(arrays, departure, target_snapshot=TARGET, snapshot_count=34):
    ids, progenitors, snapshots, masses, sfr, elements = arrays
    id_to_row = {int(identifier): row for row, identifier in enumerate(ids)}
    if len(id_to_row) != len(ids):
        raise ValueError("SubhaloID must be unique within a realization")
    if not np.array_equal(np.unique(snapshots), np.arange(snapshot_count)):
        raise ValueError(f"Expected the archived {snapshot_count}-snapshot numbering")
    target_rows = np.flatnonzero(snapshots == target_snapshot)
    links = []
    counts = Counter(target_rows=len(target_rows))
    for row in target_rows:
        source, reason = main_progenitor(row, departure, id_to_row, progenitors, snapshots)
        if reason is None:
            links.append((source, row))
        else:
            counts[reason] += 1
    source_counts = Counter(source for source, _ in links)
    inputs = []
    outcomes = []
    for source, target in links:
        if source_counts[source] > 1:
            counts["duplicate_departure_link"] += 1
            continue
        gas_mass, stellar_mass = masses[source, [0, 4]]
        hydrogen, oxygen = elements[source, [0, 4]]
        if stellar_mass < 0.1 or not finite_positive(stellar_mass, gas_mass, sfr[source], hydrogen, oxygen):
            counts["departure_selection"] += 1
            continue
        counts["eligible_departures"] += 1
        later_h, later_o = elements[target, [0, 4]]
        if not finite_positive(sfr[target], later_h, later_o):
            counts["unavailable_target"] += 1
            continue
        inputs.append([np.log10(float(stellar_mass)), np.log10(float(sfr[source])),
                       oxygen_number_proxy(hydrogen, oxygen), np.log10(float(gas_mass) / float(stellar_mass))])
        outcomes.append(oxygen_number_proxy(later_h, later_o))
    counts["scored"] = len(outcomes)
    if sum(counts[key] for key in ("missing_link", "nondecreasing_snapshot", "skipped_snapshot",
                                   "duplicate_departure_link", "departure_selection", "eligible_departures")) != len(target_rows):
        raise ValueError("Tree selection counts do not close")
    counts["target_availability_fraction"] = (
        len(outcomes) / counts["eligible_departures"] if counts["eligible_departures"] else None
    )
    return np.array(inputs, dtype=float).reshape(-1, 4), np.array(outcomes, dtype=float), dict(counts)


def fit_predictor(x, y, columns):
    features = x[:, columns]
    center, scale = features.mean(axis=0), features.std(axis=0)
    # A constant feature becomes zero after centering and is counted in the
    # rank check below rather than removed from the frozen design.
    design = np.column_stack((np.ones(len(features)), (features - center) / np.where(scale > 0, scale, 1)))
    coefficient, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
    if rank != design.shape[1]:
        raise RankError(int(rank), design.shape[1])
    return (coefficient, center, scale, int(rank))


def metrics(prediction, actual):
    if not len(actual):
        return {"mae_dex": None, "signed_error_dex": None}
    error = prediction - actual
    return {"mae_dex": float(np.mean(np.abs(error))), "signed_error_dex": float(np.mean(error))}


def evaluate_horizon(cases):
    train_x = np.concatenate([case[0] for case in cases[:3]])
    train_y = np.concatenate([case[1] for case in cases[:3]])
    if not len(train_y):
        return {"status": "blocked", "reason": "No eligible training targets",
                "training_counts": [case[2] for case in cases[:3]],
                "heldout_counts": [case[2] for case in cases[3:]]}
    trained = {}
    for name, columns in MODELS.items():
        try:
            trained[name] = fit_predictor(train_x, train_y, columns)
        except RankError as error:
            return {"status": "blocked", "reason": str(error), "model": name,
                    "rank": error.rank, "design_columns": error.columns,
                    "training_counts": [case[2] for case in cases[:3]],
                    "heldout_counts": [case[2] for case in cases[3:]]}
    boxes = []
    for box, (x, y, counts) in enumerate(cases[3:], start=3):
        test = {"training_median": metrics(np.median(train_y), y), "persistence": metrics(x[:, 2], y)}
        for name, columns in MODELS.items():
            coefficient, center, scale, _ = trained[name]
            design = np.column_stack((np.ones(len(x)), (x[:, columns] - center) / scale))
            test[name] = metrics(design @ coefficient, y)
        boxes.append({"cv": box, "counts": counts, "metrics": test})
    supported = all(box["counts"]["scored"] >= 30 for box in boxes)
    mean_mae = {
        model: (None if any(box["metrics"][model]["mae_dex"] is None for box in boxes)
                else float(np.mean([box["metrics"][model]["mae_dex"] for box in boxes])))
        for model in boxes[0]["metrics"]
    }
    gains = [box["metrics"]["mass_sfr_oxygen"]["mae_dex"] -
             box["metrics"]["mass_sfr_oxygen_gas"]["mae_dex"] for box in boxes
             if box["counts"]["scored"]]
    mean_gain = float(np.mean(gains)) if len(gains) == len(boxes) else None
    return {"training_counts": [case[2] for case in cases[:3]], "heldout_boxes": boxes,
            "training_ranks": {name: fitted[3] for name, fitted in trained.items()},
            "equal_box_mean_mae_dex": mean_mae, "candidate_gain_dex": mean_gain,
            "candidate_positive_boxes": int(sum(gain > 0 for gain in gains)),
            "support_met": supported,
            "gate_met": bool(supported and mean_gain is not None and mean_gain >= 0.01
                             and sum(gain > 0 for gain in gains) >= 2)}


def run(data_dir, manifest_path):
    expected_hashes = json.loads(manifest_path.read_text(encoding="utf-8"))
    cases = {departure: [] for departure in DEPARTURES}
    for box in range(6):
        name = f"camels-tng-cv{box}-tree.hdf5"
        path = data_dir / name
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != expected_hashes[name]:
            raise ValueError(f"{name} input SHA-256 mismatch")
        with h5py.File(path) as data:
            arrays = tuple(data[key][:] for key in FIELDS)
        for departure in DEPARTURES:
            cases[departure].append(prepare_horizon(arrays, departure))
    return {"scope": "CAMELS model-family benchmark, no empirical forecast",
            "sha256": expected_hashes, "target_snapshot": TARGET,
            "departure_horizons": {str(departure): evaluate_horizon(cases[departure]) for departure in DEPARTURES}}


def read_required_hashes(manifest_path, names):
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    missing = [name for name in names if name not in manifest]
    if missing:
        raise ValueError(f"Hash manifest is missing required inputs: {missing}")
    return {name: manifest[name] for name in names}


def load_checked_tree(path, expected_hash, family, snapshot_count):
    """Verify pinned bytes and schema before loading a tree's model arrays."""
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != expected_hash:
        raise ValueError(f"{path.name} input SHA-256 mismatch")

    element_order = ELEMENT_ORDERS[family]
    with h5py.File(path) as data:
        missing = [field for field in FIELDS if field not in data]
        if missing:
            raise ValueError(f"{path.name} is missing required tree fields: {missing}")
        rows = data["SubhaloID"].shape[0]
        for field in ("FirstProgenitorID", "SnapNum", "SubhaloSFR"):
            if data[field].shape != (rows,):
                raise ValueError(f"{path.name} has an unexpected {field} shape: {data[field].shape}")
        if data["SubhaloMassType"].shape != (rows, 6):
            raise ValueError(f"{path.name} has an unexpected SubhaloMassType shape: {data['SubhaloMassType'].shape}")
        if data["SubhaloGasMetalFractionsSfrWeighted"].shape != (rows, len(element_order)):
            raise ValueError(
                f"{path.name} has an unexpected SFR-weighted element shape: "
                f"{data['SubhaloGasMetalFractionsSfrWeighted'].shape}; "
                f"{family} documentation specifies {len(element_order)} tracked elements"
            )

        # Snapshot numbers are metadata for this audit. Verify the complete
        # archive numbering before reading any abundance-response values.
        snapshots = data["SnapNum"][:]
        if not np.array_equal(np.unique(snapshots), np.arange(snapshot_count)):
            raise ValueError(f"{path.name} does not contain snapshots 0 through {snapshot_count - 1}")
        arrays = tuple(data[key][:] for key in FIELDS)
    schema = {
        "file": path.name,
        "rows": int(rows),
        "snapshot_count": snapshot_count,
        "snapshot_range": [0, snapshot_count - 1],
        "sfr_weighted_element_width": len(element_order),
        "sfr_weighted_element_order": list(element_order),
    }
    return arrays, digest, schema


def evaluate_transfer_horizon(training_cases, astrid_cases, astrid_box_ids):
    if len(training_cases) != 3 or len(astrid_cases) != 3 or len(astrid_box_ids) != 3:
        raise ValueError("P-0027 requires three TNG training boxes and three Astrid transfer boxes")
    # evaluate_horizon trains from the first three cases and evaluates the last
    # three. Passing only TNG CV_0-2 followed by Astrid CV_6-8 preserves the
    # frozen fit/standardization code while leaving P-0026's default unchanged.
    report = evaluate_horizon(training_cases + astrid_cases)
    report["heldout_family"] = "Astrid"
    report["heldout_box_ids"] = list(astrid_box_ids)
    report["training_family"] = "IllustrisTNG"
    if "heldout_boxes" in report:
        for box, astrid_id in zip(report["heldout_boxes"], astrid_box_ids):
            box["cv"] = astrid_id

        transport_gains = [
            box["metrics"]["persistence"]["mae_dex"]
            - box["metrics"]["mass_sfr_oxygen"]["mae_dex"]
            for box in report["heldout_boxes"]
            if box["counts"]["scored"]
        ]
        transport_gain = float(np.mean(transport_gains)) if len(transport_gains) == 3 else None
        transport_wins = int(sum(gain > 0 for gain in transport_gains))
        report["transport_gain_over_persistence_dex"] = transport_gain
        report["transport_positive_boxes"] = transport_wins
        report["transport_gate_met"] = bool(
            report["support_met"] and transport_gain is not None
            and transport_gain >= 0.01 and transport_wins >= 2
        )
        report["secondary_gas_increment_gate_met"] = report["gate_met"]
    else:
        report["transport_gain_over_persistence_dex"] = None
        report["transport_positive_boxes"] = 0
        report["transport_gate_met"] = False
        report["secondary_gas_increment_gate_met"] = False
    return report


def run_astrid_transfer(tng_data_dir, tng_manifest_path, astrid_data_dir, astrid_manifest_path):
    tng_names = [f"camels-tng-cv{box}-tree.hdf5" for box in range(3)]
    astrid_names = [f"camels-astrid-cv{box}-tree.hdf5" for box in (6, 7, 8)]
    tng_hashes = read_required_hashes(tng_manifest_path, tng_names)
    astrid_hashes = read_required_hashes(astrid_manifest_path, astrid_names)

    train_cases = {departure: [] for departure in DEPARTURES}
    transfer_cases = {departure: [] for departure in DEPARTURES}
    schema = {"IllustrisTNG_training": [], "Astrid_transfer": []}
    for name in tng_names:
        arrays, _, file_schema = load_checked_tree(
            tng_data_dir / name, tng_hashes[name], "IllustrisTNG", snapshot_count=34
        )
        schema["IllustrisTNG_training"].append(file_schema)
        for departure in DEPARTURES:
            train_cases[departure].append(
                prepare_horizon(arrays, departure, target_snapshot=TARGET, snapshot_count=34)
            )

    astrid_box_ids = (6, 7, 8)
    for name, box_id in zip(astrid_names, astrid_box_ids):
        arrays, _, file_schema = load_checked_tree(
            astrid_data_dir / name, astrid_hashes[name], "Astrid", snapshot_count=ASTRID_SNAPSHOT_COUNT
        )
        schema["Astrid_transfer"].append(file_schema)
        for tng_departure, astrid_departure in ASTRID_DEPARTURES.items():
            transfer_cases[tng_departure].append(
                prepare_horizon(
                    arrays, astrid_departure,
                    target_snapshot=ASTRID_TARGET,
                    snapshot_count=ASTRID_SNAPSHOT_COUNT,
                )
            )

    horizons = {}
    for tng_departure, astrid_departure in ASTRID_DEPARTURES.items():
        horizons[str(tng_departure)] = {
            "tng_departure_snapshot": tng_departure,
            "astrid_departure_snapshot": astrid_departure,
            "astrid_target_snapshot": ASTRID_TARGET,
            "results": evaluate_transfer_horizon(
                train_cases[tng_departure], transfer_cases[tng_departure], astrid_box_ids
            ),
        }
    return {
        "protocol": "P-0027",
        "scope": "fixed IllustrisTNG-to-Astrid simulation-family transfer; not observational validation",
        "training_boxes": [0, 1, 2],
        "transfer_boxes": list(astrid_box_ids),
        "input_sha256": {"IllustrisTNG_training": tng_hashes, "Astrid_transfer": astrid_hashes},
        "verified_schema": schema,
        "element_field_sources": {
            "IllustrisTNG": "https://www.tng-project.org/data/docs/specifications/",
            "Astrid": "https://astrid.psc.edu/data-structure/",
        },
        "departure_horizons": horizons,
        "interpretation_limit": "Differences include feedback prescription, output cadence, and progenitor samples.",
    }


def self_test():
    ids = {100: 0, 200: 1, 300: 2, 400: 3}
    parents = np.array([200, 300, -1, 300])
    snapshots = np.array([33, 30, 24, 24])
    assert main_progenitor(0, 24, ids, parents, snapshots) == (2, None)
    assert main_progenitor(0, 29, ids, parents, snapshots) == (None, "skipped_snapshot")
    assert main_progenitor(0, 21, ids, parents, snapshots) == (None, "missing_link")
    assert abs(oxygen_number_proxy(0.75, 0.012) - 9) < 1e-12
    rng = np.random.default_rng(26)
    cases = []
    for _ in range(6):
        x = rng.normal(size=(64, 4))
        y = 8.6 + 0.3 * x[:, 2] + 0.2 * x[:, 3]
        cases.append((x, y, {"scored": len(y)}))
    report = evaluate_horizon(cases)
    assert report["gate_met"] and report["equal_box_mean_mae_dex"]["mass_sfr_oxygen_gas"] < 1e-12

    # A synthetic 91-snapshot branch checks the Astrid departure/target path
    # and the nine-column H, He, C, N, O, Ne, Mg, Si, Fe fixture schema.
    astrid_ids = np.arange(1000, 1091, dtype=np.int64)
    astrid_parents = np.full(91, -1, dtype=np.int64)
    astrid_parents[1:] = astrid_ids[:-1]
    astrid_snapshots = np.arange(91, dtype=np.int16)
    astrid_masses = np.ones((91, 6), dtype=float)
    astrid_sfr = np.ones(91, dtype=float)
    astrid_elements = np.zeros((91, 9), dtype=float)
    astrid_elements[:, 0] = 0.75
    astrid_elements[:, 4] = 0.012
    astrid_arrays = (astrid_ids, astrid_parents, astrid_snapshots,
                     astrid_masses, astrid_sfr, astrid_elements)
    long_horizon = prepare_horizon(
        astrid_arrays, 72, target_snapshot=90, snapshot_count=ASTRID_SNAPSHOT_COUNT
    )
    short_horizon = prepare_horizon(
        astrid_arrays, 82, target_snapshot=90, snapshot_count=ASTRID_SNAPSHOT_COUNT
    )
    assert long_horizon[2]["scored"] == 1 and short_horizon[2]["scored"] == 1
    assert long_horizon[2]["target_availability_fraction"] == 1.0

    transfer = evaluate_transfer_horizon(cases[:3], cases[3:], (6, 7, 8))
    assert transfer["training_family"] == "IllustrisTNG" and transfer["heldout_family"] == "Astrid"
    assert [box["cv"] for box in transfer["heldout_boxes"]] == [6, 7, 8]
    assert transfer["support_met"] and transfer["transport_gate_met"]
    return {"synthetic_checks_passed": 11, "real_inputs_opened": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=ROOT / ".git" / "asap-session-inputs")
    parser.add_argument("--manifest", type=Path, default=ROOT / "research" / "camels-cv-input-hashes.json")
    parser.add_argument("--transfer-astrid", action="store_true", help="run the frozen P-0027 TNG-to-Astrid transfer")
    parser.add_argument("--astrid-data-dir", type=Path, default=None)
    parser.add_argument("--astrid-manifest", type=Path, default=ROOT / "research" / "camels-astrid-input-hashes.json")
    args = parser.parse_args()
    if args.self_test:
        result = self_test()
    elif args.transfer_astrid:
        result = run_astrid_transfer(
            args.data_dir, args.manifest,
            args.astrid_data_dir or args.data_dir,
            args.astrid_manifest,
        )
    else:
        result = run(args.data_dir, args.manifest)
    print(json.dumps(result, indent=2, allow_nan=False))
