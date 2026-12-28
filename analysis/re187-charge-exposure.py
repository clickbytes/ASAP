"""P-0106 neutral and bare Re-187 as an environmental-history control."""
import argparse
import itertools
import json
import math
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.special import logsumexp
from scipy.stats import poisson

PROPER_GYR = (1, 5, 10, 13)
RESIDENCE_Y = (0, .1, 1, 3, 10, 30, 100)
EPISODE_Y = (.1, 1, 10, 30, 100)
HALF_NEUTRAL_GYR = 42.3
HALF_BARE_Y = 32.9


def rates(half_neutral_gyr, half_bare_y):
    return math.log(2) / (half_neutral_gyr * 1e9), math.log(2) / half_bare_y


def poisson_log_survivor(nu, event, duration, excess_rate):
    if nu == 0:
        return 0., 0., None
    gain_per_event = -excess_rate * event
    expectation = nu * math.expm1(gain_per_event)
    physically_allowed = int(duration // event)
    truncation = min(physically_allowed, int(poisson.ppf(1 - 1e-14, nu)))
    counts = np.arange(truncation + 1)
    direct = float(logsumexp(poisson.logpmf(counts, nu) + gain_per_event * counts))
    excessive = physically_allowed + 1
    if excessive <= nu:
        raise ValueError("the episode model has non-negligible impossible exposure")
    log10_upper = (excessive * (1 + math.log(nu / excessive)) - nu) / math.log(10)
    if log10_upper > -12 or abs(expectation - direct) > 1e-10:
        raise ValueError("Poisson survival cannot be verified on the stated support")
    return expectation, expectation - direct, log10_upper


def scenario(proper_gyr, mean_exposure, event, neutral, bare):
    duration = proper_gyr * 1e9
    extra = bare - neutral
    base = -neutral * duration
    uniform = -extra * mean_exposure
    if extra == 0:
        poisson_effect, direct_delta, log_upper = 0., 0., None
    else:
        poisson_effect, direct_delta, log_upper = poisson_log_survivor(mean_exposure / event, event, duration, extra)
    two_point = math.log1p(.1 * math.expm1(-extra * mean_exposure / .1))
    results = {}
    for family, delta in (("uniform", uniform), ("poisson", poisson_effect), ("ten_percent", two_point)):
        total = base + delta
        results[family] = {
            "log_ratio_shift_dex": delta / math.log(10),
            "parent_surviving_fraction": math.exp(total),
            "daughter_fraction_when_retained": -math.expm1(total),
            "neutral_only_apparent_age_gyr": -total / (neutral * 1e9),
            "jensen_gap_vs_uniform_dex": (delta - uniform) / math.log(10),
        }
    return {
        "elapsed_proper_gyr": proper_gyr, "mean_bare_exposure_y": mean_exposure, "episode_duration_y": event,
        "poisson_log_survival_analytic_minus_direct": direct_delta,
        "log10_excess_exposure_probability_upper_bound": log_upper, "histories": results,
    }


def run():
    output = {"protocol": "P-0106", "scope": "closed two-state endpoint kinetics"}
    corners = []
    for hn, hb in itertools.product((41.0, 42.3, 43.6), (30.9, 32.9, 34.9)):
        neutral, bare = rates(hn, hb)
        excess = bare - neutral
        neutral_equivalence = {"bare_y_per_one_neutral_gyr": neutral * 1e9 / excess,
                               "bare_y_for_0p05_dex_decrement": .05 * math.log(10) / excess}
        same_as_ten = {str(t): (10 - t) * 1e9 * neutral / excess for t in PROPER_GYR if t <= 10}
        rows = [scenario(*values, neutral, bare) for values in itertools.product(PROPER_GYR, RESIDENCE_Y, EPISODE_Y)]
        gaps = {case: max(row["histories"][case]["jensen_gap_vs_uniform_dex"] for row in rows)
                for case in ("poisson", "ten_percent")}
        corners.append({"half_neutral_gyr": hn, "half_bare_y": hb, "rate_ratio": bare / neutral,
                        "equivalences": neutral_equivalence, "same_as_10_gyr_neutral_y": same_as_ten,
                        "maximum_gaps_dex": gaps})
        if (hn, hb) == (HALF_NEUTRAL_GYR, HALF_BARE_Y):
            output["reference_rows"] = rows
    output["endpoint_sensitivities"] = corners
    return output


def self_test():
    neutral, bare = rates(HALF_NEUTRAL_GYR, HALF_BARE_Y)
    no_exposure = scenario(10, 0, 10, neutral, bare)
    assert all(abs(result["neutral_only_apparent_age_gyr"] - 10) < 1e-12
               for result in no_exposure["histories"].values())
    example = scenario(5, 10, 10, neutral, bare)
    assert all(abs(result["parent_surviving_fraction"] + result["daughter_fraction_when_retained"] - 1) < 1e-12
               for result in example["histories"].values())
    assert example["histories"]["poisson"]["jensen_gap_vs_uniform_dex"] > 0
    assert example["histories"]["ten_percent"]["jensen_gap_vs_uniform_dex"] > 0
    no_charge_effect = scenario(13, 100, .1, neutral, neutral)
    assert all(abs(result["neutral_only_apparent_age_gyr"] - 13) < 1e-12
               for result in no_charge_effect["histories"].values())
    matching = (10 - 5) * 1e9 * neutral / (bare - neutral)
    assert abs(scenario(5, matching, 1, neutral, bare)["histories"]["uniform"]["neutral_only_apparent_age_gyr"] - 10) < 1e-12
    return 6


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
    result = run()
    result["runtime_seconds"] = perf_counter() - start
    result["synthetic_assertions"] = checks
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
