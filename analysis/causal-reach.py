"""P-0051 FLRW causal reach, with two identical past expansion histories."""
import argparse
import json
from math import exp, inf, log, log10, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq


C_KM_S = 299792.458
MPC_KM = 3.0856775814913673e19
GYR_S = 1e9 * 365.25 * 86400
H0 = 67.4
OMEGA_M = 0.315
LOG_TWO = log(2)
REDSHIFTS = (0.1, 0.5, 1, 1.5, 2, 3, 6)


def dark_density_ratio(a, future_dust):
    if not future_dust or a <= 1:
        return 1.0
    u = log(a)
    if a >= 2:
        return exp(-3 * (u - LOG_TWO / 2))
    x = u / LOG_TWO
    return exp(-3 * LOG_TWO * (x**3 - x**4 / 2))


def expansion(a, matter, future_dust=False):
    return sqrt(matter / a**3 + (1 - matter) * dark_density_ratio(a, future_dust))


def integrate(function, lo, hi):
    return quad(function, lo, hi, epsabs=1e-12, epsrel=1e-12)[0]


def distance(z, matter, future_dust=False):
    return integrate(lambda z: 1 / expansion(1 / (1 + z), matter, future_dust), 0, z)


def conformal_rate(u, matter, future_dust):
    # u is reciprocal scale factor, so du = -da/a².
    if u == 0:
        return 1 / sqrt(1 - matter)
    return 1 / expansion(1 / u, matter, future_dust)


def age_between(a0, a1, matter, future_dust=False):
    return integrate(lambda ln_a: 1 / expansion(exp(ln_a), matter, future_dust),
                     log(a0), log(a1))


def reach_budget(matter, future_dust):
    if future_dust or matter == 1:
        return inf
    return integrate(lambda u: conformal_rate(u, matter, False), 0, 1)


def reception(conformal_distance, matter, future_dust=False):
    if conformal_distance >= reach_budget(matter, future_dust):
        return None

    def residual(u):
        return integrate(lambda u: conformal_rate(u, matter, future_dust),
                         u, 1) - conformal_distance

    lower = 0 if not future_dust and matter < 1 else 0.5
    while lower and residual(lower) < 0:
        lower /= 2
    reciprocal_arrival = brentq(residual, lower, 1, xtol=1e-14)
    assert abs(residual(reciprocal_arrival)) < 1e-9
    return 1 / reciprocal_arrival


def latest_lambda_emission(chi, lookback_z, matter, horizon):
    if chi < horizon:
        def residual(u):
            return integrate(lambda u: conformal_rate(u, matter, False), 0, u) - chi

        u = brentq(residual, 0, 1, xtol=1e-14)
        assert abs(residual(u)) < 1e-9
        return 1 / u
    z = brentq(lambda z: distance(z, matter) + horizon - chi, 0, lookback_z, xtol=1e-14)
    assert abs(distance(z, matter) + horizon - chi) < 1e-9
    return 1 / (1 + z)


def report():
    hubble_gyr = MPC_KM / (H0 * GYR_S)
    horizon = reach_budget(OMEGA_M, False)
    one_way_z = brentq(lambda z: distance(z, OMEGA_M) - horizon, 0, 6)
    echo_z = brentq(lambda z: 2 * distance(z, OMEGA_M) - horizon, 0, 6)
    result = []
    for z in REDSHIFTS:
        emission = 1 / (1 + z)
        chi = distance(z, OMEGA_M)
        lookback = age_between(emission, 1, OMEGA_M) * hubble_gyr
        assert abs(chi - distance(z, OMEGA_M, True)) < 1e-10
        assert abs(lookback - age_between(emission, 1, OMEGA_M, True) * hubble_gyr) < 1e-10
        row = {"observed_redshift_today": z, "source_comoving_mpc": chi * C_KM_S / H0,
               "lookback_gyr": lookback}
        for label, future_dust in (("constant_lambda", False), ("future_dust", True)):
            a_receive = reception(chi, OMEGA_M, future_dust)
            a_limit = None if future_dust else latest_lambda_emission(chi, z, OMEGA_M, horizon)
            gap = age_between(a_limit, 1, OMEGA_M) * hubble_gyr if a_limit and a_limit < 1 else 0.0
            row[label] = {
                "present_emission_reaches": a_receive is not None,
                "future_arrival_delay_gyr": (age_between(1, a_receive, OMEGA_M, future_dust)
                                             * hubble_gyr if a_receive else None),
                "arrival_measured_redshift": a_receive - 1 if a_receive else None,
                "prompt_echo_reaches": 2 * chi < reach_budget(OMEGA_M, future_dust),
                "past_to_present_observable_fraction_supremum": 1 - gap / lookback,
                "latest_emission_scale_factor_supremum": a_limit,
                "latest_emission_supremum_unbounded": future_dust,
                "last_emission_to_present_gyr": gap,
                "closed_u_th_log10_ratio_change_dex": -log10(2) * (1 / 4.468 - 1 / 14.05) * gap,
            }
        result.append(row)
    return {"protocol": "P-0051", "hubble_km_s_mpc": H0, "omega_m": OMEGA_M,
            "constant_lambda": {"future_conformal_budget_hubble_units": horizon,
                                "event_horizon_today_comoving_mpc": horizon * C_KM_S / H0,
                                "present_signal_boundary_observed_z": one_way_z,
                                "prompt_echo_boundary_observed_z": echo_z},
            "future_dust": {"future_conformal_budget": "infinite"},
            "sources": result}


def self_test():
    assert abs(distance(2, 0) - 2) < 1e-12
    assert abs(reach_budget(0, False) - 1) < 1e-12
    assert reception(1, 0) is None
    assert abs(reception(0.75, 0) - 4) < 1e-10
    assert abs(reception(2 * 0.25, 0) - 2) < 1e-10
    assert 2 * 0.5 >= reach_budget(0, False)
    assert abs(latest_lambda_emission(2, 2, 0, 1) - 0.5) < 1e-12
    z = 2.0
    assert abs(distance(z, 1) - 2 * (1 - 1 / sqrt(1 + z))) < 1e-12
    a = 1 / (1 + z)
    assert abs(age_between(a, 1, 1) - (2 / 3) * (1 - a**1.5)) < 1e-12
    assert abs(reception(2, 1) - 4) < 1e-10
    assert abs(dark_density_ratio(2, True) - 2 ** -1.5) < 1e-12
    assert abs(dark_density_ratio(4, True) / dark_density_ratio(2, True) - 1 / 8) < 1e-12
    assert abs(latest_lambda_emission(0.25, 0.25, 0, 1) - 4) < 1e-12
    print("P-0051: thirteen analytic and fixture checks pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path,
                        default=Path(".git/asap-session-inputs/causal-reach-report.json"))
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n",
                               encoding="utf-8")


if __name__ == "__main__":
    main()
