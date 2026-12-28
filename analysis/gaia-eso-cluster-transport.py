"""P-0050 locked local open-cluster chemical-age transport."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


FIELDS = ("GESField", "[Fe/H]", "Age", "Rgc", "[YII/Fe]", "[BaII/Fe]")
DIGEST = "9f6ccb075a4c1c406d0015b307c475431b3738618ce26a946bc768ebb2c2ed38"
MODELS = {"median": (), "iron": (0,), "iron_y_ba": (0, 3, 4)}


def read_clusters(path):
    lines = [line for line in path.read_text(encoding="utf-8").splitlines()
             if line and not line.startswith("#")]
    rows = csv.DictReader([lines[0], *lines[3:]], delimiter="\t")
    if tuple(rows.fieldnames) != FIELDS:
        raise ValueError(f"unexpected fields: {rows.fieldnames}")
    return complete_clusters(list(rows))


def complete_clusters(rows):
    names = Counter(row[FIELDS[0]].strip() for row in rows)
    data = []
    for row in rows:
        name = row[FIELDS[0]].strip()
        if not name or names[name] != 1:
            continue
        try:
            values = [float(row[column]) for column in FIELDS[1:]]
        except (ValueError, TypeError):
            continue
        if not np.all(np.isfinite(values)) or values[1] <= 0:
            continue
        data.append(values)
    return np.array(data, dtype=float).reshape(-1, 5), {
        "native_rows": len(rows),
        "duplicate_name_rows": sum(n for name, n in names.items() if name and n > 1),
        "complete_unique_clusters": len(data),
    }


def region_masks(data):
    radius = data[:, 2]
    return {"local": (radius >= 7.5) & (radius < 9.0),
            "inner": radius < 7.5, "outer": radius >= 9.0}


def predictions(training, test):
    log_age = np.log10(training[:, 1])
    forecasts = {"median": np.full(len(test), np.median(log_age))}
    for model in ("iron", "iron_y_ba"):
        columns = MODELS[model]
        features = training[:, columns]
        center = np.mean(features, axis=0)
        scale = np.std(features, axis=0)
        scale[scale == 0] = 1
        standardized = (features - center) / scale
        slopes = np.linalg.solve(
            standardized.T @ standardized + np.eye(len(columns)),
            standardized.T @ (log_age - np.mean(log_age)),
        )
        forecasts[model] = np.mean(log_age) + (test[:, columns] - center) / scale @ slopes
    return forecasts


def metrics(data, forecast):
    if not len(data):
        return {"clusters": 0}
    actual = np.log10(data[:, 1])
    errors = {name: values - actual for name, values in forecast.items()}
    models = {
        name: {"mae_dex": float(np.mean(np.abs(error))),
               "median_absolute_dex": float(np.median(np.abs(error))),
               "median_signed_dex": float(np.median(error))}
        for name, error in errors.items()
    }
    reference_gains = {}
    for reference in ("median", "iron"):
        changes = np.abs(errors[reference]) - np.abs(errors["iron_y_ba"])
        deleted = (np.sum(changes) - changes) / (len(data) - 1) if len(data) > 1 else None
        reference_gains[reference] = {
            "mean_gain_dex": float(np.mean(changes)),
            "delete_one_gain_range_dex": ([float(deleted.min()), float(deleted.max())]
                                          if deleted is not None else None),
        }
    return {
        "clusters": len(data), "models": models, "gains_over": reference_gains,
        "column_ranges": {key: [float(data[:, i].min()), float(data[:, i].max())]
                          for i, key in enumerate(FIELDS[1:])},
    }


def evaluate(data):
    masks = region_masks(data)
    local = data[masks["local"]]
    result = {"local_clusters": len(local), "local_minimum": 12,
              "overlap_minimum_per_region": 6, "gain_gate_dex": 0.05}
    if len(local) < 12:
        return {**result, "support_met": False, "transfer_gate_passed": False}
    iron_lo, iron_hi = local[:, 0].min(), local[:, 0].max()
    inner_outer = {}
    for region in ("inner", "outer"):
        test = data[masks[region]]
        overlap = test[(test[:, 0] >= iron_lo) & (test[:, 0] <= iron_hi)]
        inner_outer[region] = {
            "all": metrics(test, predictions(local, test)),
            "iron_overlap": metrics(overlap, predictions(local, overlap)),
        }
    local_predictions = {name: np.empty(len(local)) for name in MODELS}
    for i in range(len(local)):
        training = local[np.arange(len(local)) != i]
        for name, forecast in predictions(training, local[i:i + 1]).items():
            local_predictions[name][i] = forecast[0]
    support = all(entry["iron_overlap"]["clusters"] >= 6 for entry in inner_outer.values())
    passed = support and all(
        gain["mean_gain_dex"] >= 0.05
        for entry in inner_outer.values() for gain in entry["iron_overlap"]["gains_over"].values()
    )
    return {**result, "local_leave_one_out": metrics(local, local_predictions),
            "holdouts": inner_outer, "support_met": support, "transfer_gate_passed": passed}


def self_test():
    sample = [["one", "0", "1", "7.5", ".2", ".1"],
              ["two", "0", "1", "9", ".2", ".1"],
              ["two", "1", "2", "8", ".3", ".5"],
              ["three", "0", "1", "6", "NaN", ".1"],
              ["four", "0", "1", "9", ".2", ".1"]]
    data, headline = complete_clusters([dict(zip(FIELDS, line)) for line in sample])
    assert len(data) == 2 and headline["duplicate_name_rows"] == 2
    assert region_masks(data)["local"].tolist() == [True, False]
    assert region_masks(data)["outer"].tolist() == [False, True]
    training = np.array([[i, np.exp(i / 10), 8, i % 2, i % 3] for i in range(12)])
    test = training[[3, 8]].copy()
    baseline = predictions(training, test)
    test[:, 1] = 100
    for name in MODELS:
        np.testing.assert_array_equal(predictions(training, test)[name], baseline[name])
    training[:, 3] += 11
    test[:, 3] += 11
    training[:, 4] *= 100
    test[:, 4] *= 100
    np.testing.assert_allclose(predictions(training, test)["iron_y_ba"], baseline["iron_y_ba"])
    assert not evaluate(training)["support_met"]
    print("P-0050: eight synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--input", type=Path,
                        default=Path(".git/asap-session-inputs/gaia-eso-open-clusters.tsv"))
    parser.add_argument("--output", type=Path,
                        default=Path(".git/asap-session-inputs/gaia-eso-cluster-transport-report.json"))
    args = parser.parse_args()
    self_test()
    if args.score:
        digest = hashlib.sha256(args.input.read_bytes()).hexdigest()
        if digest != DIGEST:
            raise ValueError("archive input digest mismatch")
        data, headline = read_clusters(args.input)
        result = {"protocol": "P-0050", "input_sha256": digest, **headline, **evaluate(data)}
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
