"""P-0094 deterministic age feasibility with published actinide-production scenarios."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/actinide-isotope-information-input-hashes.json"
AGE_CAP = 13.8
AGES = (1, 3, 6, 9, 12)
HALF_LIVES = (14.05, 4.468, 0.7038)
RATIO_ERROR = 0.05
LIMIT_MA = 0.01


def drift(half_lives):
    th, u238, u235 = half_lives
    return tuple(
        math.log10(2) * difference
        for difference in (1 / th - 1 / u238, 1 / u238 - 1 / u235)
    )


def production_coordinates(th_u238, th_u235):
    return -math.log10(th_u238), math.log10(th_u238 / th_u235)


def feasible_interval(coordinates, observed, slopes, tolerance):
    lower, upper = 0.0, AGE_CAP
    for (p_min, p_max), value, slope in zip(coordinates, observed, slopes):
        low, high = value - tolerance - p_max, value + tolerance - p_min
        if slope == 0:
            if low > 1e-12 or high < -1e-12:
                return None
            continue
        a, b = sorted((low / slope, high / slope))
        lower, upper = max(lower, a), min(upper, b)
        if lower > upper + 1e-12:
            return None
    return lower, max(lower, upper)


def merge_intervals(intervals):
    merged = []
    for lower, upper in sorted(interval for interval in intervals if interval is not None):
        if merged and lower <= merged[-1][1] + 1e-12:
            merged[-1][1] = max(merged[-1][1], upper)
        else:
            merged.append([lower, upper])
    return merged


def summarize(merged):
    if not merged:
        raise ValueError("the planted coeval solution is missing")
    return {
        "intervals_gyr": merged,
        "envelope_width_gyr": merged[-1][1] - merged[0][0],
        "total_interval_length_gyr": sum(hi - lo for lo, hi in merged),
    }


def calculate(positions):
    slopes = drift(HALF_LIVES)
    paired = [tuple((value, value) for value in position) for position in positions]
    rectangle = [tuple((min(column), max(column)) for column in zip(*positions))]
    reports = []
    for age in AGES:
        survival = []
        by_specification = {}
        for label, production_sets in (("paired_models", paired), ("independent_rectangle", rectangle)):
            for tolerance in (RATIO_ERROR, 0.0):
                cases = []
                for position in positions:
                    observed = tuple(initial + slope * age for initial, slope in zip(position, slopes))
                    baseline, augmented = [
                        summarize(merge_intervals(
                            feasible_interval(bounds, observed[:size], slopes[:size], tolerance)
                            for bounds in production_sets
                        ))
                        for size in (1, 2)
                    ]
                    for fit in (baseline, augmented):
                        assert any(lo - 1e-10 <= age <= hi + 1e-10 for lo, hi in fit["intervals_gyr"])
                    cases.append({"single_ratio": baseline, "two_ratios": augmented})
                median_gain = median(
                    item["single_ratio"]["envelope_width_gyr"] -
                    item["two_ratios"]["envelope_width_gyr"] for item in cases
                )
                key = "tolerance_0p05_dex" if tolerance else "noiseless"
                by_specification.setdefault(label, {})[key] = {
                    "median_single_ratio_width_gyr": median(
                        case["single_ratio"]["envelope_width_gyr"] for case in cases),
                    "median_two_ratio_width_gyr": median(
                        case["two_ratios"]["envelope_width_gyr"] for case in cases),
                    "median_paired_gain_gyr": median_gain,
                    "per_source_scenario": cases,
                }
        for _, u235_u238_log in positions:
            ratio = 10 ** (u235_u238_log + slopes[1] * age)
            survival.append(ratio)
        reports.append({
            "age_gyr": age,
            "fit": by_specification,
            "surviving_u235_u238_number_ratio_min_max": [min(survival), max(survival)],
            "surviving_u235_fraction_of_uranium_min_max": [
                value / (1 + value) for value in (min(survival), max(survival))],
            "ideal_line_equivalent_width_milliangstrom_min_max": [2 * min(survival), 2 * max(survival)],
            "at_ten_percent_continuum_milliangstrom_min_max": [.2 * min(survival), .2 * max(survival)],
            "counts_below_line_limit_undiluted_and_diluted": [
                sum(multiplier * ratio < LIMIT_MA for ratio in survival) for multiplier in (2, .2)],
        })
    across_ages = {
        label: median(r["fit"][label]["tolerance_0p05_dex"]["median_paired_gain_gyr"] for r in reports)
        for label in ("paired_models", "independent_rectangle")
    }
    return {
        "protocol": "P-0094",
        "scope": "closed coeval scenarios; conditional ideal isotope observations",
        "half_lives_gyr": HALF_LIVES,
        "slopes_dex_per_gyr": slopes,
        "scenario_count": len(positions),
        "age_results": reports,
        "median_gain_across_ages_gyr": across_ages,
        "material_gain_at_least_one_gyr_in_both_specs": all(gain >= 1 for gain in across_ages.values()),
        "ideal_line_area_comparison_limit_milliangstrom": LIMIT_MA,
    }


def self_test():
    assert production_coordinates(10, 1) == (-1, 1)
    assert drift((1, 1, 1)) == (0, 0)
    assert feasible_interval(((0, 0),), (-2,), (-1,), 0) == (2, 2)
    assert feasible_interval(((0, 0),), (1,), (0,), .1) is None
    assert feasible_interval(((0, 2),), (1,), (0,), 0) == (0, AGE_CAP)
    assert feasible_interval(((0, 2), (0, 0)), (-2, -3), (-1, -1), 0) == (3, 3)
    assert merge_intervals([(5, 6), None, (1, 3), (2, 4)]) == [[1, 4], [5, 6]]
    examples = calculate([(0, 0), (.04, .03)])
    ratios = [r["surviving_u235_u238_number_ratio_min_max"][0] for r in examples["age_results"]]
    assert all(a > b for a, b in zip(ratios, ratios[1:]))
    assert math.isclose(ratios[0], 2 ** (1 / HALF_LIVES[1] - 1 / HALF_LIVES[2]), abs_tol=1e-14)
    return 9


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
    pins = json.loads(PIN_FILE.read_text(encoding="utf-8"))
    path = ROOT / ".git/asap-session-inputs" / pins["local_extraction"]["file"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != pins["local_extraction"]["sha256"]:
        raise ValueError("production table digest mismatch")
    with path.open(newline="", encoding="ascii") as source:
        rows = list(csv.DictReader(source))
    identities = [(row["eos"], row["binary_masses_solar"]) for row in rows]
    if len(identities) != 8 or len(set(identities)) != len(identities):
        raise ValueError("expected eight distinct Table 2 entries")
    positions = [production_coordinates(float(row["th232_u238"]), float(row["th232_u235"])) for row in rows]
    result = calculate(positions)
    result["source_scenario_order"] = [list(identity) for identity in identities]
    result["pins"] = pins
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
