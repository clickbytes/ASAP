"""P-0062 linear bounds on mixed ages weighted by surviving thorium."""
import argparse
from itertools import product
import json
from math import log, log1p
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


L_U = log(2) / 4.468
L_TH = log(2) / 14.05
CHANGE = L_U - L_TH
LIMIT_GYR = 13.8
OLD_GYR = 8.0
STEPS = (0.02, 0.005)
PRODUCTION_LOG10 = ((-0.26, -0.06), (-0.40, -0.20), (-0.60, -0.10))
PUBLISHED = ((-1.92, 0.11), (-0.98, 0.05), (-0.55, 0.15))


def components(age, production):
    th = np.exp(L_TH * age)
    u_th = production * np.exp(-CHANGE * age)
    # The radiogenic U term equals q exp(-CHANGE*a) expm1(lambda_U*a).
    pb_th = np.expm1(L_TH * age) + u_th * np.expm1(L_U * age)
    return u_th, pb_th


def grid(step, q_range):
    ages = np.linspace(0, LIMIT_GYR, round(LIMIT_GYR / step) + 1)
    return np.repeat(ages, 2), np.tile(q_range, len(ages))


def continuous_bounds(u, pb, q_lower):
    return {"minimum_mean_from_uranium_gyr": max(0, log(q_lower/u) / CHANGE),
            "maximum_mean_from_thorium_lead_only_gyr": log1p(pb) / L_TH,
            "cap_gyr": LIMIT_GYR,
            "impossible_by_minimum_current_u_th": bool(u < q_lower * np.exp(-CHANGE * LIMIT_GYR))}


def fit_box(ages, q, observed_u, max_pb):
    u, pb = components(ages, q)
    old = (ages >= OLD_GYR - 1e-10).astype(float)
    inputs = {
        "A_eq": np.stack((np.ones(len(ages)), u)), "b_eq": (1, observed_u),
        "A_ub": pb[None, :], "b_ub": (max_pb,), "bounds": (0, None), "method": "highs",
        "options": {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    }
    out = {}
    residual = 0.0
    for name, objective in (("current_th_weighted_mean_gyr", ages), ("current_th_fraction_age_ge_8", old)):
        out[name] = []
        for sign in (1, -1):
            solved = linprog(sign * objective, **inputs)
            if solved.status == 2:
                return {"feasible": False, "reason": "grid constraints infeasible"}
            if not solved.success:
                raise RuntimeError(f"linear program failed: {solved.message}")
            w = solved.x
            error = max(abs(w.sum()-1), abs(w @ u-observed_u), max(0.0, w @ pb-max_pb),
                        -float(w.min()))
            if error > 1e-8:
                raise ValueError(f"mixture constraint residual exceeded tolerance: {error}")
            residual = max(residual, error)
            out[name].append(float(w @ objective))
    return {"feasible": True, **out, "max_constraint_residual": residual}


def score_case(measured, q_range):
    u = 10**(measured[0] - measured[1])
    pb = 10**(measured[2] - measured[1])
    checks = continuous_bounds(u, pb, q_range[0])
    coarse, fine = [fit_box(*grid(step, q_range), u, pb) for step in STEPS]
    result = {"observed_u_over_th": u, "observed_pb_over_th": pb,
              "continuous_analytic": checks, "by_step_gyr": dict(zip(map(str, STEPS), [coarse, fine]))}
    if coarse["feasible"] != fine["feasible"]:
        result["refinement_agreement"] = False
    elif fine["feasible"]:
        for label in ("current_th_weighted_mean_gyr", "current_th_fraction_age_ge_8"):
            result[label + "_maximum_refinement_change"] = max(
                abs(x-y) for x, y in zip(coarse[label], fine[label]))
        result["refinement_agreement"] = (
            result["current_th_weighted_mean_gyr_maximum_refinement_change"] <= 0.03
            and result["current_th_fraction_age_ge_8_maximum_refinement_change"] <= 0.02
        )
        assert fine["current_th_weighted_mean_gyr"][0] >= checks["minimum_mean_from_uranium_gyr"] - 1e-7
        assert fine["current_th_weighted_mean_gyr"][1] <= checks["maximum_mean_from_thorium_lead_only_gyr"] + 1e-7
    else:
        result["refinement_agreement"] = True
    return result


def report():
    rows = []
    center = tuple(row[0] for row in PUBLISHED)
    for production in PRODUCTION_LOG10:
        q = tuple(10**value for value in production)
        nominal = score_case(center, q)
        corners = [{"signs_u_th_pb": signs, **score_case(
            tuple(v+s*e for (v, e), s in zip(PUBLISHED, signs)), q)}
                   for signs in product((-1, 1), repeat=3)]
        feasible = [corner["by_step_gyr"]["0.005"] for corner in corners
                    if corner["by_step_gyr"]["0.005"]["feasible"]]
        envelopes = {}
        for label in ("current_th_weighted_mean_gyr", "current_th_fraction_age_ge_8"):
            envelopes[label] = ([min(x[label][0] for x in feasible), max(x[label][1] for x in feasible)]
                                if feasible else None)
        rows.append({"production_log10_u_th_range": production, "nominal": nominal,
                     "sensitivity_corners": corners, "feasible_corners": len(feasible),
                     "feasible_corner_envelope": envelopes})
    return {"protocol": "P-0062", "published_log_values_and_quoted_errors_u_th_pb": PUBLISHED,
            "age_step_gyr": STEPS, "scenarios": rows}


def self_test():
    u, pb = components(np.asarray([0., 12.]), np.asarray([.3, .3]))
    assert u[0] == 0.3 and pb[0] == 0
    assert u[1] < u[0] and pb[1] > 0
    grid_ages, q = grid(0.02, (.3, .4))
    u12, p12 = [float(x) for x in components(12.0, .3)]
    result = fit_box(grid_ages, q, u12, p12)
    assert result["feasible"]
    assert abs(result["current_th_weighted_mean_gyr"][0] - 12) < 1e-7
    assert fit_box(grid_ages, q, u12, p12 + 0.1)["feasible"]
    assert not fit_box(grid_ages, q, u12 * 1e-2, p12)["feasible"]
    a, qr, weights = np.array([3., 12.]), np.array([.3, .4]), np.array([.4, .6])
    ua, pa = components(a, qr)
    mixture = fit_box(grid_ages, q, weights @ ua, weights @ pa)
    low, high = mixture["current_th_weighted_mean_gyr"]
    assert low <= weights @ a <= high
    low, high = mixture["current_th_fraction_age_ge_8"]
    assert low <= 0.6 <= high
    print("P-0062: eight synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path,
                        default=Path(".git/asap-session-inputs/lead-mixed-age-bounds.json"))
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n",
                               encoding="utf-8")


if __name__ == "__main__":
    main()
