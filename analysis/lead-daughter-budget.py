"""P-0052 one-cohort daughter-budget bound from elemental lead."""
import argparse
from itertools import product
import json
from math import expm1, log, log10, log1p
from pathlib import Path

from scipy.optimize import brentq


LAMBDA_U = log(2) / 4.468
LAMBDA_TH = log(2) / 14.05
PUBLISHED = {"u238": (-1.92, 0.11), "th232": (-0.98, 0.05), "pb": (-0.55, 0.15)}


def radiogenic(age_gyr, u_now, th_now):
    return u_now * expm1(LAMBDA_U * age_gyr) + th_now * expm1(LAMBDA_TH * age_gyr)


def upper_age(u_now, th_now, lead_total, retention=1):
    if retention == 0:
        return None
    if not (u_now > 0 and th_now > 0 and lead_total >= 0 and 0 < retention <= 1):
        raise ValueError("invalid closed-cohort abundances or retention")
    # Either individual channel can already fill the lead budget at this endpoint.
    end = max(log1p(lead_total / (retention * u_now)) / LAMBDA_U,
              log1p(lead_total / (retention * th_now)) / LAMBDA_TH)
    if end == 0:
        return 0.0
    return brentq(lambda age: retention * radiogenic(age, u_now, th_now) - lead_total, 0, end)


def from_log(abundances, retention=1):
    return upper_age(*(10**x for x in abundances), retention=retention)


def report():
    estimates = tuple(value for value, error in PUBLISHED.values())
    u, th, lead = (10**value for value in estimates)
    corners = {}
    for size in (1, 2):
        scenarios = [{"signs_u_th_pb": signs,
                      "upper_gyr": from_log(tuple(value + size * sign * error
                                                  for (value, error), sign in zip(PUBLISHED.values(), signs)))}
                     for signs in product((-1, 1), repeat=3)]
        ordered = sorted(scenarios, key=lambda a: a["upper_gyr"])
        assert ordered[0]["signs_u_th_pb"] == (1, 1, -1)
        assert ordered[-1]["signs_u_th_pb"] == (-1, -1, 1)
        corners[str(size)] = {"min": ordered[0], "max": ordered[-1], "all": scenarios}
    isotope_age = 12.0
    daughters = {"Pb206_radiogenic": u * expm1(LAMBDA_U * isotope_age),
                 "Pb208_radiogenic": th * expm1(LAMBDA_TH * isotope_age)}
    direct_206 = 0.5 * daughters["Pb206_radiogenic"]
    isotope_limits = [log1p((daughters["Pb206_radiogenic"] + direct_206) / u) / LAMBDA_U,
                      log1p(daughters["Pb208_radiogenic"] / th) / LAMBDA_TH]
    return {
        "protocol": "P-0052",
        "scope": "retrospective single closed cohort; quoted LTE inputs",
        "inputs_log_epsilon_dex_value_quoted_error": PUBLISHED,
        "decay_rates_per_gyr": {"u238": LAMBDA_U, "th232": LAMBDA_TH},
        "nominal_feasible_age_interval_gyr": [0.0, upper_age(u, th, lead)],
        "external_age_reference_gyr": 13.8,
        "log_input_box_sensitivities": corners,
        "pb_only_systematic": [{"shift_dex": shift,
                                "upper_gyr": from_log((estimates[0], estimates[1], estimates[2] + shift))}
                               for shift in (-0.3, 0.3)],
        "retention_half_upper_gyr": upper_age(u, th, lead, retention=0.5),
        "zero_retention_has_finite_upper_bound": False,
        "minimum_required_radiogenic_abundance": [
            {"age_gyr": age, "log_epsilon_pb_dex": log10(radiogenic(age, u, th)),
             "slack_on_linear_abundance_scale": lead - radiogenic(age, u, th)}
            for age in (8, 12, 13.8)
        ],
        "synthetic_isotope_resolved_control": {
            "age_gyr": isotope_age, **daughters, "Pb206_direct_added": direct_206,
            "upper_limits_u_th_gyr": isotope_limits,
            "combined_upper_limit_gyr": min(isotope_limits),
        },
    }


def self_test():
    u, th, age = 0.1, 0.2, 12
    total = radiogenic(age, u, th)
    assert radiogenic(0, u, th) == 0
    assert abs(radiogenic(4.468, 1, 0) - 1) < 1e-14
    assert abs(upper_age(u, th, total) - age) < 1e-10
    assert abs(upper_age(5*u, 5*th, 5*total) - age) < 1e-10
    assert upper_age(u, th, total, retention=0.5) > age
    assert upper_age(u, th, total, retention=0) is None
    assert upper_age(u*2, th, total) < age
    assert upper_age(u, th*2, total) < age
    assert upper_age(u, th, 0) == 0
    assert total - radiogenic(0.75 * age, u, th) > 0
    print("P-0052: ten synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path,
                        default=Path(".git/asap-session-inputs/lead-daughter-budget-report.json"))
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n",
                               encoding="utf-8")


if __name__ == "__main__":
    main()
