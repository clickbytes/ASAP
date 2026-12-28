"""P-0026 oxygen forecast across simulated main progenitor branches."""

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
MODELS = {"mass_sfr": (0, 1), "mass_sfr_oxygen": (0, 1, 2),
          "mass_sfr_oxygen_gas": (0, 1, 2, 3)}
FIELDS = ("SubhaloID", "FirstProgenitorID", "SnapNum", "SubhaloMassType",
          "SubhaloSFR", "SubhaloGasMetalFractionsSfrWeighted")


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


def prepare_horizon(arrays, departure):
    ids, progenitors, snapshots, masses, sfr, elements = arrays
    id_to_row = {int(identifier): row for row, identifier in enumerate(ids)}
    if len(id_to_row) != len(ids):
        raise ValueError("SubhaloID must be unique within a realization")
    if not np.array_equal(np.unique(snapshots), np.arange(34)):
        raise ValueError("Expected the archived 34-snapshot numbering")
    target_rows = np.flatnonzero(snapshots == TARGET)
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
    return {"synthetic_checks_passed": 5}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=ROOT / ".git" / "asap-session-inputs")
    parser.add_argument("--manifest", type=Path, default=ROOT / "research" / "camels-cv-input-hashes.json")
    args = parser.parse_args()
    result = self_test() if args.self_test else run(args.data_dir, args.manifest)
    print(json.dumps(result, indent=2, allow_nan=False))
