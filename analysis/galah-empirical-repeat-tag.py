"""P-0111 empirical dependence in repeated GALAH abundance errors."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/galah-empirical-repeat-input-hashes.json"
DRAWS = 2048
SEEDS = 11111, 11112
spec = importlib.util.spec_from_file_location("p0111_galah", ROOT / "analysis/galah-repeat-chemical-tag.py")
galah = importlib.util.module_from_spec(spec)
spec.loader.exec_module(galah)


def vector_bank(residuals, seed, fold, size=DRAWS):
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, fold])))
    chosen = rng.choice(len(residuals), size=size, replace=False)
    joint = residuals[chosen]
    independent = np.column_stack([rng.permutation(values) for values in joint.T])
    return joint, independent


def empirical_probabilities(first, residual_draws):
    probabilities = []
    for group in np.array_split(first, max(1, (len(first) + 127) // 128)):
        centers = group[:, None, :] + residual_draws[None, :, :]
        probabilities.extend(np.all(np.abs(centers) <= galah.HALF_WIDTHS, axis=2).mean(axis=1))
    return np.asarray(probabilities)


def evaluate(pairs, seed):
    rows = []
    pooled = {method: [] for method in ("common_normal", "joint_empirical", "marginal_empirical")}
    labels = []
    support = True
    for fold in range(5):
        train = [row for row in pairs if row["fold"] != fold]
        test = [row for row in pairs if row["fold"] == fold]
        actual = np.asarray([galah.tag_label(row["latest_abundances"]) for row in test])
        fold_support = len(train) >= DRAWS and len(test) >= 500 and np.sum(actual) >= 50
        report = {"fold": fold, "training_pairs": len(train), "heldout_pairs": len(test),
                  "heldout_positive": int(np.sum(actual)), "passed_support": bool(fold_support)}
        rows.append(report)
        support &= fold_support
        if not fold_support:
            continue
        first = np.vstack([row["first_abundances"] for row in test])
        late = np.vstack([row["latest_abundances"] for row in test])
        r = np.vstack([row["latest_abundances"] - row["first_abundances"] for row in train])
        joint, independent = vector_bank(r, seed, fold)
        old = galah.fit_probability_parameters(train)
        probabilities = {
            "common_normal": np.array([galah.abundance_probability(row, old["biases"], old["common_scales"])
                                       for row in first]),
            "joint_empirical": empirical_probabilities(first, joint),
            "marginal_empirical": empirical_probabilities(first, independent),
        }
        report["brier_loss"] = {name: galah._brier(actual, values) for name, values in probabilities.items()}
        report["heldout_repeat_residual_correlation_descriptive"] = np.corrcoef((late - first).T).tolist()
        for name, values in probabilities.items():
            pooled[name].extend(values)
        labels.extend(actual)
    result = {"seed": seed, "folds": rows, "support_all_folds": bool(support)}
    if not support:
        return result
    means = {name: float(np.mean([row["brier_loss"][name] for row in rows])) for name in pooled}
    gains = [row["brier_loss"]["common_normal"] - row["brier_loss"]["joint_empirical"] for row in rows]
    common_gain = means["common_normal"] - means["joint_empirical"]
    marginal_gain = means["marginal_empirical"] - means["joint_empirical"]
    gate = common_gain >= .003 and sum(gain > 0 for gain in gains) >= 4 and marginal_gain > 0
    y = np.asarray(labels)
    result.update({
        "equal_fold_brier": means, "per_fold_joint_gain_over_normal": gains,
        "joint_gain_over_normal": common_gain, "joint_gain_over_marginals": marginal_gain,
        "marginal_gain_over_normal": means["common_normal"] - means["marginal_empirical"],
        "fold_wins_over_normal": sum(gain > 0 for gain in gains), "registered_gate_passed": bool(gate),
        "repeat_label_reliability": {name: galah._reliability(y, np.asarray(values)) for name, values in pooled.items()},
        "auc_descriptive": {name: galah._auc(y, np.asarray(values)) for name, values in pooled.items()},
    })
    return result


def self_test():
    r = np.arange(60, dtype=float).reshape(12, 5)
    joint, independent = vector_bank(r, 1, 0, 7)
    assert np.array_equal(np.sort(joint, axis=0), np.sort(independent, axis=0))
    assert np.array_equal(joint, vector_bank(r, 1, 0, 7)[0])
    assert not np.array_equal(joint, vector_bank(r, 1, 1, 7)[0])
    zeros = np.zeros(5)
    outside = np.full(5, .2)
    assert empirical_probabilities(np.asarray([zeros]), np.asarray([zeros, outside]))[0] == .5
    assert galah._brier(np.array([1., 0.]), np.array([.5, .5])) == .25
    return 5


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    checks = self_test()
    if not args.score:
        print(f"{checks} synthetic assertions passed")
        return
    start = perf_counter()
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    arrays, input_meta = galah.read_selected_arrays(galah.DEFAULT_INPUT, galah.DEFAULT_MANIFEST)
    pairs, counts = galah.assemble_pairs(arrays)
    reports = [evaluate(pairs, seed) for seed in SEEDS]
    result = {"protocol": "P-0111", "same_pipeline_repeat_scope": True, "source_pins": pins,
              "retained_pair_count": len(pairs), "input_metadata": input_meta, "pair_counts": counts,
              "residual_draws_per_fold": DRAWS, "seed_runs": reports, "both_seed_gates_pass": all(
                  report.get("registered_gate_passed", False) for report in reports),
              "synthetic_assertions": checks, "runtime_seconds": perf_counter() - start}
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
