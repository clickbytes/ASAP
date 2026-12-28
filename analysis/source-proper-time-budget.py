"""P-0090 weak-field emission redshift versus subsequent clock duration."""
import argparse
import json
import math
from pathlib import Path

from scipy.integrate import quad


ROOT = Path(__file__).resolve().parents[1]
C_KM_S = 299792.458
H0 = 70.0
OMEGA_M = 0.3
MPC_KM = 3.0856775814913673e19
SECONDS_PER_GYR = 365.25 * 86400 * 1e9
HUBBLE_GYR = MPC_KM / (H0 * SECONDS_PER_GYR)
SLOPE = -0.04586
YEAR = 1e9
OUT = ROOT / ".git/asap-session-inputs/source-proper-time-budget.json"


def lookback(z):
    a = 1 / (1 + z)
    dark = 1 - OMEGA_M
    ratio = math.sqrt(dark / OMEGA_M)
    return HUBBLE_GYR * (2 / (3 * math.sqrt(dark))) * (math.asinh(ratio) - math.asinh(ratio * a ** 1.5))


def lookback_quadrature(z):
    return HUBBLE_GYR * quad(lambda zs: 1 / ((1 + zs) * math.sqrt(OMEGA_M * (1 + zs) ** 3 + 1 - OMEGA_M)),
                             0, z, epsabs=1e-13, epsrel=1e-13)[0]


def recover_cosmological_z(observed_z, compactness, beta, los_fraction):
    lapse = math.sqrt(1 - 2 * compactness)
    inverse_gamma = math.sqrt(1 - beta * beta)
    return (1 + observed_z) * lapse * inverse_gamma / (1 + beta * los_fraction) - 1


def clock_loss_fraction(compactness, beta):
    loss_in_rate_squared = 2 * compactness + beta * beta * (1 - 2 * compactness)
    return loss_in_rate_squared / (1 + math.sqrt(1 - loss_in_rate_squared))


def scenarios():
    rows = []
    for z_observed in (0.01, 0.1, 0.54, 1.5):
        naive = lookback(z_observed)
        for escape in (0, 600, 1500, 3000):
            u = 0.5 * (escape / C_KM_S) ** 2
            for speed in (0, 300, 1000):
                beta = speed / C_KM_S
                loss = clock_loss_fraction(u, beta)
                weak_error = abs(loss - (u + 0.5 * beta ** 2))
                if weak_error > 1e-7:
                    raise ValueError("the proper-time rate departed from weak field tolerance")
                for los in ((0,) if speed == 0 else (-1, 0, 1)):
                    z_cos = recover_cosmological_z(z_observed, u, beta, los)
                    assigned = lookback(z_cos)
                    if not math.isclose(assigned, lookback_quadrature(z_cos), rel_tol=1e-11, abs_tol=1e-11):
                        raise ValueError("calendar implementations diverged")
                    for fraction in (0., 0.1, 0.5, 1.):
                        correction = -assigned * loss * fraction
                        explicit = assigned * ((1 - fraction) + fraction * math.sqrt((1 - 2 * u) * (1 - beta * beta)))
                        if not math.isclose(assigned + correction, explicit, rel_tol=1e-12):
                            raise ValueError("clock integrations diverged")
                        shift = assigned - naive
                        rows.append({"observed_z": z_observed, "inferred_cosmological_z": z_cos,
                                     "escape_speed_km_s": escape, "emission_speed_km_s": speed,
                                     "line_of_sight_fraction": los, "dilated_clock_time_fraction": fraction,
                                     "assigned_lookback_gyr": assigned, "weak_fractional_rate_remainder": weak_error,
                                     "emission_assignment_difference_years": shift * YEAR,
                                     "clock_accumulation_difference_years": correction * YEAR,
                                     "combined_clock_difference_years": (shift + correction) * YEAR,
                                     "emission_assignment_difference_dex": SLOPE * shift,
                                     "clock_accumulation_difference_dex": SLOPE * correction,
                                     "combined_clock_difference_dex": SLOPE * (shift + correction)})
    return rows


def score():
    rows = scenarios()
    columns = ("emission_assignment_difference_dex", "clock_accumulation_difference_dex",
               "combined_clock_difference_dex")
    by_z = {}
    for observed in sorted({row["observed_z"] for row in rows}):
        subset = [row for row in rows if row["observed_z"] == observed]
        by_z[observed] = {field: max(abs(row[field]) for row in subset) for field in columns}
    fixed_interval = 9.266
    necessary_rate = 1 - 0.10 / abs(SLOPE * fixed_interval)
    beta = math.sqrt(1 - necessary_rate ** 2)
    return {"protocol": "P-0090", "scope": "weak local patch clock budget and separate static strong-limit thought experiment",
            "differential_slope_dex_per_gyr": SLOPE, "weak_patch_scenarios": rows,
            "maximum_absolute_dex_by_observed_z": by_z, "production_comparison_dex": 0.10,
            "required_rate_experiment": {"fixed_coordinate_interval_gyr": fixed_interval,
                                         "required_proper_to_coordinate_time_rate": necessary_rate,
                                         "static_schwarzschild_compactness_GM_over_Rc2": 0.5 * beta ** 2,
                                         "flat_sustained_speed_over_c": beta}}


def self_test():
    assert lookback(0.0) == 0.0
    assert recover_cosmological_z(1.5, 0, 0, 0) == 1.5
    assert clock_loss_fraction(0, 0) == 0
    assert math.isclose(clock_loss_fraction(0.1, 0), 1 - math.sqrt(0.8), rel_tol=1e-14)
    assert recover_cosmological_z(1.5, 0, 0.001, -1) > 1.5 > recover_cosmological_z(1.5, 0, 0.001, 1)
    assert math.isclose(lookback_quadrature(0.5), lookback(0.5), rel_tol=1e-14)
    print("P-0090: six synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(score(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
