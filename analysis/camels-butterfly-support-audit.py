"""P-0123 support-only audit of frozen Butterfly candidate matching."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/camels-butterfly-support-input-hashes.json"
spec = importlib.util.spec_from_file_location(
    "p0109_support", ROOT / "analysis/camels-butterfly-particle-overlap.py")
overlap = importlib.util.module_from_spec(spec)
spec.loader.exec_module(overlap)


def cross_counts(pairs, first, second):
    a = sum(x in first for x, _ in pairs)
    b = sum(y in second for _, y in pairs)
    both = sum(x in first and y in second for x, y in pairs)
    return {"pairs": len(pairs), "eligible_first": a, "eligible_second": b,
            "eligible_both": both, "eligible_either": a + b - both}


def audit(first, second, prior):
    keys = ("selected_particle_sets_by_tree_row", "positions_by_tree_row", "dark_matter_mass_by_tree_row")
    args = [side[key] for key in keys for side in (first, second)]
    eligible = [set(overlap.P0100.eligible_departure_features(side["tree"])) for side in (first, second)]
    stages = [
        ("mutual_maximum", 1, float("inf"), float("inf"), "mutual_unique_max_pairs_before_jaccard_gate"),
        ("jaccard", overlap.MIN_INTERSECTION, float("inf"), float("inf"), "mutual_unique_max_pairs_passing_jaccard"),
        ("position", overlap.MIN_INTERSECTION, overlap.MAX_PAIR_SEPARATION, float("inf"),
         "mutual_max_pairs_within_150_ckpc_h"),
        ("mass", overlap.MIN_INTERSECTION, overlap.MAX_PAIR_SEPARATION, overlap.MAX_DM_LOG_DIFFERENCE,
         "mutual_max_pairs_passing_all_gates"),
    ]
    results = {}
    previous = None
    for label, shared, position, mass, prior_key in stages:
        with patch.multiple(overlap, MIN_INTERSECTION=shared, MAX_PAIR_SEPARATION=position,
                            MAX_DM_LOG_DIFFERENCE=mass):
            pairs = overlap.match_particle_sets(*args)["pairs"]
        if len(pairs) != prior["matched_candidate_counts"][prior_key]:
            raise ValueError(f"{label} match counts disagree with the published nested stage")
        if previous is not None and not set(pairs).issubset(previous):
            raise ValueError(f"{label} recalculation is not strictly nested in the preceding stage")
        previous = set(pairs)
        results[label] = cross_counts(pairs, *eligible)
    prior_coverage = prior["eligible_departure_cohort_coverage"]
    counts = [{"eligible": len(allowed), "eligible_with_64_ids": len(set(side[keys[0]]) & allowed)}
              for side, allowed in zip((first, second), eligible)]
    if ([x["eligible"] for x in counts] != [p["p0043_eligible_departures"] for p in prior_coverage]
            or [results["mass"]["eligible_first"], results["mass"]["eligible_second"]]
            != [p["matched_p0043_eligible_departures"] for p in prior_coverage]):
        raise ValueError("eligibility counts disagree with the published result")
    return {"realizations": [first["realization"], second["realization"]],
            "cohort_counts": counts, "stages": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    assert cross_counts([(1, 2), (3, 4), (5, 6), (7, 8)], {1, 3}, {2, 6}) == {
        "pairs": 4, "eligible_first": 2, "eligible_second": 2, "eligible_both": 1, "eligible_either": 3}
    if not args.score:
        print("1 synthetic assertion passed")
        return
    start = perf_counter()
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    overlap.metadata_only()
    prior = json.loads((ROOT / "results/camels-butterfly-particle-overlap.json").read_text())
    audits = []
    for (a, b), record in zip(overlap.PAIRS, prior["pair_results"], strict=True):
        assert [a, b] == record["realization_pair"]
        first = overlap.load_realization(overlap.INPUT_DIR, a)
        second = overlap.load_realization(overlap.INPUT_DIR, b)
        audits.append(audit(first, second, record))
    result = {"protocol": "P-0123", "pins": pins, "outcome_comparison_performed": False,
              "synthetic_assertions": 1, "audits": audits, "runtime_seconds": perf_counter() - start}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
