"""P-0055 cluster-age regression across composition measurements."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np


DATA = Path(".git/asap-session-inputs")
SCHEMAS = {
    "gaia_eso": ("GESField", "Age", "Rgc", "[Fe/H]", "[YII/Fe]", "[BaII/Fe]"),
    "occaso": ("Cluster", "Age", "Rgc", "[Fe/H]", "[Y2/Fe]", "[Ba2/Fe]"),
}
DIGESTS = {
    "gaia_eso": "9f6ccb075a4c1c406d0015b307c475431b3738618ce26a946bc768ebb2c2ed38",
    "occaso": "d2c45edcd7c6bb9b804d6db22f3bf32c4823273ddf2d92e782ffdb724410263b",
}
FEATURES = {"iron_radius": (1, 2), "augmented": (1, 2, 3, 4)}


def normalize(name):
    return re.sub("[^a-z0-9]", "", name.lower())


def unique_rows(rows):
    counts = Counter(normalize(row[0]) for row in rows)
    kept = {normalize(row[0]): tuple(row[1:]) for row in rows
            if normalize(row[0]) and counts[normalize(row[0])] == 1}
    ambiguous = {key for key, count in counts.items() if key and count > 1}
    return kept, {"native_rows": len(rows), "unique_name_rows": len(kept),
                  "ambiguous_name_keys": len(ambiguous)}, ambiguous


def read_source(path, source):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGESTS[source]:
        raise ValueError(f"{source} input digest mismatch")
    lines = [line for line in path.read_text(encoding="utf-8").splitlines()
             if line and not line.startswith("#")]
    indices = [lines[0].split("\t").index(name) for name in SCHEMAS[source]]
    return unique_rows([[row[index] for index in indices]
                        for row in csv.reader(lines[3:], delimiter="\t")])


def numbers(values):
    try:
        values = np.asarray(values, dtype=float)
    except (ValueError, TypeError):
        return None
    return values if np.all(np.isfinite(values)) else None


def complete(mapping, keys, radius_scale):
    records = []
    for key in sorted(keys):
        values = numbers(mapping[key])
        if values is not None and np.all(values[:2] > 0):
            values[1] *= radius_scale
            records.append(values)
    return np.asarray(records, dtype=float).reshape(-1, 5)


def anchors(first, second, shared):
    differences = []
    for key in sorted(shared):
        left = numbers(first[key][2:])
        right = numbers(second[key][2:])
        if left is not None and right is not None:
            differences.append(left - right)
    return np.asarray(differences, dtype=float).reshape(-1, 3)


def corrected(data, offset):
    values = data.copy()
    values[:, 2:] += offset
    return values


def fit(train):
    target = np.log10(train[:, 0])
    models = {}
    for model, columns in FEATURES.items():
        feature = train[:, columns]
        mean, scale = feature.mean(axis=0), feature.std(axis=0)
        scale[scale == 0] = 1
        z = (feature - mean) / scale
        weights = np.linalg.solve(z.T @ z + np.eye(len(columns)),
                                  z.T @ (target - target.mean()))
        models[model] = (mean, scale, float(target.mean()), weights)
    return float(np.median(target)), models


def evaluate(data, fits):
    if len(data) == 0:
        return {"clusters": 0}
    median, models = fits
    goal = np.log10(data[:, 0])
    residuals = {"median": median - goal}
    for model, (center, scale, intercept, weights) in models.items():
        z = (data[:, FEATURES[model]] - center) / scale
        residuals[model] = intercept + z @ weights - goal
    scores = {
        model: {"mae_dex": float(np.mean(np.abs(error))),
                "median_absolute_dex": float(np.median(np.abs(error))),
                "median_signed_dex": float(np.median(error))}
        for model, error in residuals.items()
    }
    gains = {name: scores[name]["mae_dex"] - scores["augmented"]["mae_dex"]
             for name in ("median", "iron_radius")}
    return {"clusters": len(data), "models": scores, "augmented_gain_dex": gains}


def score(first, second):
    shared = first.keys() & second.keys()
    train = complete(first, first.keys() - shared, 1)
    test = complete(second, second.keys() - shared, 0.001)
    anchor = anchors(first, second, shared)
    result = {"shared_names": len(shared), "available_anchors": len(anchor),
              "training_clusters": len(train), "evaluation_clusters": len(test),
              "support_met": False, "transfer_gate_passed": False}
    if len(anchor) < 4 or len(train) < 20 or len(test) < 10:
        return result

    offset = np.median(anchor, axis=0)
    leave_out = [np.median(np.delete(anchor, i, axis=0), axis=0) for i in range(len(anchor))]
    transformed = corrected(test, offset)
    lo, hi = train[:, 1:3].min(axis=0), train[:, 1:3].max(axis=0)

    raw = test[:, 1:3]
    adj = transformed[:, 1:3]
    common = np.all((raw >= lo) & (raw <= hi) & (adj >= lo) & (adj <= hi), axis=1)
    fits = fit(train)
    raw_score = evaluate(test[common], fits)
    calibrated_score = evaluate(transformed[common], fits)
    supported = int(common.sum()) >= 10
    paired = [evaluate(corrected(test[common], candidate), fits) for candidate in leave_out]

    result.update({
        "common_support_clusters": int(common.sum()),
        "training_span_radius_kpc_and_iron_dex": [lo.tolist(), hi.tolist()],
        "offset_order": ["iron", "yttrium", "barium"],
        "offset_dex": offset.tolist(),
        "leave_one_anchor_offset_ranges_dex": np.column_stack(
            (np.min(leave_out, axis=0), np.max(leave_out, axis=0))).tolist(),
        "anchor_residual_mae_dex": np.mean(np.abs(anchor - offset), axis=0).tolist(),
        "raw_all": evaluate(test, fits), "corrected_all": evaluate(transformed, fits),
        "raw_common": raw_score, "corrected_common": calibrated_score,
        "leave_one_anchor_common_gain_dex": [entry.get("augmented_gain_dex") for entry in paired],
        "support_met": supported,
        "transfer_gate_passed": supported and all(
            gain >= 0.05 for gain in calibrated_score["augmented_gain_dex"].values()),
    })
    return result


def self_test():
    assert normalize("NGC 2355-") == "ngc2355"
    rows, counts, ambiguous = unique_rows([["NGC-1", "x"], ["NGC 1", "y"], ["NGC 2", "z"]])
    assert rows == {"ngc2": ("z",)} and counts["ambiguous_name_keys"] == 1 and ambiguous == {"ngc1"}
    assert complete({"a": (1, 9000, 0, 0, 0)}, {"a"}, 0.001)[0, 1] == 9
    first = {f"x{i}": (1+i/10, 7+i/10, i/100, i % 2, i % 3) for i in range(25)}
    second = {f"y{i}": (2, 7500+i*100, i/100+0.03, i % 2, i % 3) for i in range(12)}
    for i in range(4):
        first[f"a{i}"] = ("unused", "unused", 0.03, 0, 0)
        second[f"a{i}"] = ("bad age", -8, 0.02, 0, 0)
    result = score(first, second)
    assert result["available_anchors"] == 4 and result["shared_names"] == 4
    assert result["training_clusters"] == 25 and result["evaluation_clusters"] == 12
    assert abs(result["offset_dex"][0] - 0.01) < 1e-14
    assert result["support_met"] and result["common_support_clusters"] == 12
    print("P-0055: seven synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "cluster-survey-transport-report.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        first, first_counts, first_ambiguous = read_source(DATA / "gaia-eso-open-clusters.tsv", "gaia_eso")
        second, second_counts, second_ambiguous = read_source(DATA / "occaso-cluster-transfer.tsv", "occaso")
        for key in first_ambiguous | second_ambiguous:
            first.pop(key, None)
            second.pop(key, None)
        result = {"protocol": "P-0055", "input_sha256": DIGESTS,
                  "gaia_eso": first_counts, "occaso": second_counts, **score(first, second)}
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
