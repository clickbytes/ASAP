"""Conditional exact Schwarzschild test-clock bound, synthetic inputs only.

This is a stationary-model information example, not a cosmological orbit fit.
All orbital constants are supplied exactly; no model parameters are estimated.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

from scipy.integrate import quad


HERE = Path(__file__).resolve().parent
C_KM_S = 299792.458
SECONDS_PER_GYR = 365.25 * 86400 * 1e9
KPC_KM = 3.0856775814913673e16


def bound_orbit(compactness_a, eccentricity, a_over_c_gyr):
    """Integrate one radial period between r/a=1-e and r/a=1+e.

    E=f*dt/dtau and L=r^2*dphi/dtau are conserved. With x=r/a,
    (dx/d(tau*c/a))^2 = E^2-(1-2A/x)(1+j^2/x^2).
    The substitution x=1-e*cos(chi) removes both turning singularities.
    """
    A, e = compactness_a, eccentricity
    if not (0 < e < 1 and A > 0 and a_over_c_gyr > 0):
        raise ValueError("positive scale, noncircular bound eccentricity and positive A required")
    q = 1 - e * e
    denominator = q - A * (3 + e * e)
    if denominator <= 0 or q <= 4 * A:
        raise ValueError("orbit outside the declared regular bound branch")
    angular_momentum_squared = A * q * q / denominator
    binding = A * (q - 4 * A) / denominator  # 1-E^2, evaluated without cancellation.
    energy = math.sqrt(1 - binding)
    inner_root = 2 * A * q / (q - 4 * A)
    if 1 - e <= inner_root:
        raise ValueError("inner radial root overlaps the pericentre")

    def integrands(chi):
        x = 1 - e * math.cos(chi)
        f = 1 - 2 * A / x
        proper = x ** 1.5 / math.sqrt(binding * (x - inner_root))
        coordinate = proper * energy / f
        loss = proper * (-binding / (1 + energy) + 2 * A / x) / f
        return coordinate, proper, loss

    integrals = [quad(lambda chi: integrands(chi)[i], 0, math.pi,
                      epsabs=1e-12, epsrel=1e-12, limit=200) for i in range(3)]
    coordinate, proper, loss = [2 * a_over_c_gyr * pair[0] for pair in integrals]
    assert math.isclose(coordinate - proper, loss, rel_tol=1e-8, abs_tol=1e-15)
    # Check the factorized radial polynomial independently away from turns.
    for x in (1 - .8 * e, 1, 1 + .8 * e):
        radial = -binding + 2 * A / x - angular_momentum_squared / x ** 2 + 2 * A * angular_momentum_squared / x ** 3
        factorized = binding * (1 + e - x) * (x - 1 + e) * (x - inner_root) / x ** 3
        # Near circularity, the direct polynomial subtracts terms O(A) to
        # obtain O(A*e^2); retain a scale-aware roundoff allowance.
        assert math.isclose(radial, factorized, rel_tol=1e-10, abs_tol=32 * math.ulp(A))
    mean_loss = loss / coordinate
    # The periodic primitive of (loss - mean_loss*coordinate) bounds all
    # unknown initial phases. Its extrema occur where instantaneous loss
    # equals the orbit mean; symmetry gives twice the first-half maximum.
    crossing_x = 2 * A / (binding / (1 + energy) + energy * mean_loss)
    if not (1 - e < crossing_x < 1 + e):
        raise ValueError("mean clock rate does not fall between turning rates")
    crossing_chi = math.acos((1 - crossing_x) / e)
    primitive, primitive_error = quad(lambda chi: integrands(chi)[2] - mean_loss * integrands(chi)[0],
                                      0, crossing_chi, epsabs=1e-14, epsrel=1e-11)
    phase_range_bound = 2 * a_over_c_gyr * abs(primitive)
    assert 0 < phase_range_bound <= loss
    weak_period = 2 * math.pi * a_over_c_gyr / math.sqrt(A)
    assert abs(mean_loss / (1.5 * A) - 1) < 100 * A / q
    assert abs(coordinate / weak_period - 1) < 100 * A / q
    return {"energy_E": energy, "dimensionless_angular_momentum_squared_j2": angular_momentum_squared,
            "radial_period_gyr": coordinate, "proper_time_per_radial_period_gyr": proper,
            "loss_per_radial_period_years": loss * 1e9,
            "mean_fractional_rate_loss": mean_loss,
            "phase_primitive_range_bound_years": phase_range_bound * 1e9,
            "phase_primitive_quad_error_years": 2 * a_over_c_gyr * primitive_error * 1e9,
            "leading_weak_rate_loss": 1.5 * A,
            "leading_weak_kepler_period_gyr": weak_period,
            "quad_error_bounds_gyr": [2 * a_over_c_gyr * pair[1] for pair in integrals]}


def calculate():
    source = (HERE / "history-bounds.json").read_bytes().replace(b"\r\n", b"\n")
    reference = json.loads(source)["reference"]
    duration = reference["duration_gyr"]
    slope = reference["slope_magnitude_dex_per_gyr"]
    # Illustrative scale: GM/a=(300 km/s)^2 and a=10 kpc. These are not measurements.
    a_kpc, circular_speed, e = 10, 300, .5
    A = (circular_speed / C_KM_S) ** 2
    a_over_c = a_kpc * KPC_KM / C_KM_S / SECONDS_PER_GYR
    orbit = bound_orbit(A, e, a_over_c)
    center_years = duration * orbit["mean_fractional_rate_loss"] * 1e9
    phase_error_years = orbit["phase_primitive_range_bound_years"]
    # The range of the periodic primitive gives a phase-independent bound.
    # The coarser positive-integrand bound I_P is retained in the orbit record.
    interval = [max(0, center_years - phase_error_years), center_years + phase_error_years]
    controls = []
    for ee in (.1, .5, .8):
        controls.append({"eccentricity": ee, **bound_orbit(A, ee, a_over_c)})
    near_circular = bound_orbit(A, 1e-5, a_over_c)
    exact_circular_loss = 3 * A / (1 + math.sqrt(1 - 3 * A))
    assert math.isclose(near_circular["mean_fractional_rate_loss"], exact_circular_loss, rel_tol=1e-9)
    return {"status": "conditional stationary Schwarzschild model calculation; synthetic exact parameters; not astrophysical validation",
            "input_history_bounds": {"path": "analysis/round2/04/history-bounds.json",
                                     "sha256_after_crlf_to_lf": hashlib.sha256(source).hexdigest()},
            "inputs": {"a_kpc": a_kpc, "synthetic_GM_over_a_km2_per_s2": circular_speed ** 2,
                       "compactness_A_GM_over_ac2": A, "eccentricity": e,
                       "conditional_duration_gyr": duration, "slope_magnitude_dex_per_gyr": slope},
            "orbit": orbit,
            "arbitrary_initial_phase_bound": {"mean_loss_prediction_years": center_years,
                                              "conservative_phase_half_width_years": phase_error_years,
                                              "loss_interval_years": interval,
                                              "ratio_error_half_width_dex": slope * phase_error_years / 1e9},
            "eccentricity_controls": controls,
            "circular_limit_control": {"eccentricity": 1e-5,
                                       "computed_mean_fractional_loss": near_circular["mean_fractional_rate_loss"],
                                       "exact_circular_schwarzschild_loss": exact_circular_loss},
            "limitations": ["Mass, orbital constants and metric stationarity are stipulated without measured uncertainty.",
                            "A stationary Schwarzschild test-mass orbit is not a joined FLRW host or a galaxy assembly history.",
                            "Gas, scattering, mergers, dynamical friction and non-gravitational forces invalidate the conserved-orbit assumption.",
                            "The model does not make an isotope formation or production time observable.",
                            "This is an analytic information example, not a newly scored physical hypothesis."]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(calculate(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
