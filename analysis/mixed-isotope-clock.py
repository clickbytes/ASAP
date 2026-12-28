"""Reproduce the fixed-production, stable-reference control in P-0030."""

import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def mean_survival(ages, rate):
    return sum(math.exp(-rate * age) for age in ages) / len(ages)


def run():
    source = ROOT / "results/atomic-reference-audit.json"
    rates = json.loads(source.read_text())["uranium_thorium_clock"]["decay_constants_per_gyr"]
    th, u = rates["Th-232"], rates["U-238"]
    exponent = u / th
    floor = math.exp(-th * 13)
    slope = (1 - floor**exponent) / (1 - floor)
    intercept = 1 - slope

    def gap(x, y):
        return math.log10(y) - exponent * math.log10(x)

    def envelope(x):
        return gap(x, intercept + slope * x)

    maximum_x = exponent * intercept / (slope * (1 - exponent))
    assert floor < maximum_x < 1
    maximum = envelope(maximum_x)
    grid_maximum = max(envelope(floor + (1 - floor) * i / 10_000) for i in range(10_001))
    assert abs(grid_maximum - maximum) < 1e-7

    ratios = (0.03, 0.09)
    independent_errors = [uncertainty * math.hypot(1, exponent) for uncertainty in ratios]
    rows = []
    for ages in ((0, 4), (0, 8), (0, 13), (3, 10), (6.5, 6.5)):
        x, y = mean_survival(ages, th), mean_survival(ages, u)
        residual = gap(x, y)
        assert -1e-12 < residual < envelope(x) + 1e-12
        if ages[0] == ages[1]:
            assert abs(residual) < 1e-12
        shifted_ages = tuple(age + 5 for age in ages)
        shifted = gap(mean_survival(shifted_ages, th), mean_survival(shifted_ages, u))
        assert abs(shifted - residual) < 1e-12
        rows.append({
            "ages_Gyr": ages,
            "normalized_th": x,
            "normalized_u": y,
            "gap_dex": residual,
            "gap_after_5_Gyr_dex": shifted,
            "endpoint_bound_dex": envelope(x),
            "gap_over_independent_error": [residual / err for err in independent_errors],
        })

    return {
        "protocol": "P-0030",
        "scope": "Synthetic fixed-production control with an ideal stable reference",
        "rate_ratio": exponent,
        "equal_per_ratio_errors_dex": ratios,
        "propagated_independent_errors_dex": independent_errors,
        "maximum_gap_dex": maximum,
        "maximum_gap_endpoint_young_weight": (maximum_x - floor) / (1 - floor),
        "grid_maximum_gap_dex": grid_maximum,
        "mixtures": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
