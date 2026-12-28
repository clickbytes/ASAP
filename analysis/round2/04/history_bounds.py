"""Exploratory proper-time identifiability bounds; no observational inference.

Reads the frozen P-0090 grid. All new trajectories are labelled synthetic.
Run with Python -B; --output selects a research JSON record, not build output.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

from scipy.integrate import quad
from scipy.special import ellipe


ROOT = Path(__file__).resolve().parents[3]
INPUT = ROOT / "results/source-proper-time-budget.json"
DIGEST = "2ce13488aeafe0aaac986cedcdda8fd204679475d35fb013a34b9fa14418c6ce"
C_KM_S = 299792.458


def loss_rate(u: float, beta: float) -> float:
    """Stable evaluation of 1 - sqrt((1-2u)(1-beta^2))."""
    delta = 2 * u + beta * beta * (1 - 2 * u)
    return delta / (1 + math.sqrt(1 - delta))


def segment_bounds(a: float, b: float, duration: float, cap: float | None = None):
    """Integral of nonincreasing loss with known endpoints; rate in Gyr^-1.

    Without cap, endpoints bound the closure of attainable integrals. With
    finite derivative cap, the extrema are attained by Lipschitz ramps.
    """
    if duration <= 0 or a < b or b < 0:
        raise ValueError("positive duration and nonnegative decreasing endpoints required")
    drop = a - b
    if cap is None:
        return b * duration, a * duration
    if cap < 0 or drop > cap * duration + 1e-14 * max(a, 1e-30):
        raise ValueError("endpoints incompatible with derivative cap")
    if cap == 0:
        return a * duration, a * duration
    triangle = drop * drop / (2 * cap)
    return b * duration + triangle, a * duration - triangle


def knot_bounds(times, losses, cap=None):
    if len(times) != len(losses) or len(times) < 2:
        raise ValueError("matching time and loss knots required")
    bounds = [segment_bounds(a, b, t1 - t0, cap)
              for t0, t1, a, b in zip(times, times[1:], losses, losses[1:])]
    return tuple(sum(pair[i] for pair in bounds) for i in (0, 1))


def interval_intersection(interval, center, half_width):
    if half_width < 0:
        raise ValueError("nonnegative error bound required")
    low, high = max(interval[0], center - half_width), min(interval[1], center + half_width)
    if low > high:
        return None
    return low, high


def lipschitz_snapshot_bounds(times, lower, upper, cap, global_max):
    """Sharp integral bounds from uncertain rate snapshots, no monotonicity.

    The pointwise maximal lower cones and minimal upper cones are themselves
    feasible Lipschitz functions whenever all pairs of snapshot intervals are
    compatible. Returns exact integrals of their piecewise-linear envelopes.
    The intervals are simultaneous deterministic bounds, not independent draws.
    """
    if len(times) != len(lower) or len(times) != len(upper) or len(times) < 2:
        raise ValueError("matching time and interval arrays required")
    if cap < 0 or global_max < 0 or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("ordered distinct times and nonnegative caps required")
    lower = [max(0, v) for v in lower]
    upper = [min(global_max, v) for v in upper]
    for i, t in enumerate(times):
        for j, tj in enumerate(times):
            if lower[i] > upper[j] + cap * abs(t - tj) + 1e-14 * max(global_max, 1e-30):
                raise ValueError("snapshot intervals incompatible with derivative or global cap")

    def lo(t):
        return max(0, *(a - cap * abs(t - ti) for a, ti in zip(lower, times)))

    def hi(t):
        return min(global_max, *(b + cap * abs(t - ti) for b, ti in zip(upper, times)))

    # On a segment between sample times, each cone is affine. Include every
    # pairwise line intersection; trapezoids then integrate the envelope exactly.
    totals = [0.0, 0.0]
    for left, right in zip(times, times[1:]):
        for k, (values, envelope, base) in enumerate(((lower, lo, 0), (upper, hi, global_max))):
            lines = [(0.0, base)]
            for value, ti in zip(values, times):
                sign = 1 if (left + right) / 2 >= ti else -1
                slope = (-cap if k == 0 else cap) * sign
                intercept = value - slope * ti
                lines.append((slope, intercept))
            knots = {left, right}
            for i, (m, b) in enumerate(lines):
                for mm, bb in lines[i + 1:]:
                    if m != mm:
                        crossing = (bb - b) / (m - mm)
                        if left < crossing < right:
                            knots.add(crossing)
            ordered = sorted(knots)
            totals[k] += sum((y - x) * (envelope(x) + envelope(y)) / 2
                             for x, y in zip(ordered, ordered[1:]))
    return tuple(totals)


def integrate(function):
    value, error = quad(function, 0, 1, epsabs=1e-14, epsrel=1e-11, limit=200)
    return value, error


def calendar_lookback(log_one_plus_z):
    """The frozen flat P-0090 calendar, parameterized by log(1+z)."""
    hubble_gyr = 3.0856775814913673e19 / (70 * 365.25 * 86400 * 1e9)
    ratio = math.sqrt(.7 / .3)
    return hubble_gyr * 2 / (3 * math.sqrt(.7)) * (
        math.asinh(ratio) - math.asinh(ratio * math.exp(-1.5 * log_one_plus_z)))


def inverse_hubble(log_one_plus_z):
    hubble_gyr = 3.0856775814913673e19 / (70 * 365.25 * 86400 * 1e9)
    return hubble_gyr / math.sqrt(.3 * math.exp(3 * log_one_plus_z) + .7)


def total_correction(parameters):
    log_observed, log_endpoint_factor, mean_loss = parameters
    return ((1 - mean_loss) * calendar_lookback(log_observed + log_endpoint_factor)
            - calendar_lookback(log_observed))


def correction_gradient(parameters):
    log_observed, log_endpoint_factor, mean_loss = parameters
    cos = log_observed + log_endpoint_factor
    return [(1 - mean_loss) * inverse_hubble(cos) - inverse_hubble(log_observed),
            (1 - mean_loss) * inverse_hubble(cos),
            -calendar_lookback(cos)]


def finite_difference_gradient(parameters):
    values = []
    for i, step in enumerate((1e-4, 1e-4, 1e-5)):
        samples = []
        for offset in (-2, -1, 1, 2):
            changed = list(parameters)
            changed[i] += step * offset
            samples.append(total_correction(changed))
        values.append((samples[0] - 8 * samples[1] + 8 * samples[2] - samples[3]) / (12 * step))
    return values


def scaled_physical_parameters(h, u0, beta0, loss0):
    """Synthetic algebraic local lapse factor, not a solved dynamical metric."""
    beta = beta0 * h
    # Algebraically impose lapse/gamma = 1-loss0*h. Stable numerator.
    beta2 = beta * beta
    u = (2 * loss0 * h - loss0 * loss0 * h * h - beta2) / (2 * (1 - beta2))
    return u, beta


def assertions():
    checks = 0

    def check(condition):
        nonlocal checks
        assert condition
        checks += 1

    check(segment_bounds(1, 0, 1) == (0, 1))
    check(segment_bounds(1, 0, 1, 1) == (0.5, 0.5))
    check(segment_bounds(1, 0, 1, 2) == (0.25, 0.75))
    check(segment_bounds(0.3, 0.3, 7, 0) == (2.1, 2.1))
    check(knot_bounds([0, .5, 1], [1, .5, 0]) == (.25, .75))
    check(interval_intersection((0, 1), .5, .1) == (.4, .6))
    check(interval_intersection((0, 1), 2, .1) is None)
    check(lipschitz_snapshot_bounds([0, 1], [1, 0], [1, 0], 2, 1) == (.25, .75))
    check(lipschitz_snapshot_bounds([0, 1], [1, 0], [1, 0], 1, 1) == (.5, .5))
    check(lipschitz_snapshot_bounds([0, 1], [0, 0], [0, 0], 2, 1) == (0, .5))
    check(lipschitz_snapshot_bounds([0, 1], [.5, .5], [.5, .5], 0, 1) == (.5, .5))
    try:
        lipschitz_snapshot_bounds([0, 1], [1, 0], [1, 0], .9, 1)
    except ValueError:
        check(True)
    else:
        raise AssertionError("inconsistent uncertain snapshots accepted")
    for bad in ((0, 1, 1, 1), (1, 0, 1, .9), (1, 0, -1, 1)):
        try:
            segment_bounds(*bad)
        except ValueError:
            check(True)
        else:
            raise AssertionError("incompatible bounds accepted")
    for power in (1, 2, 3, 8, 32):
        early, _ = integrate(lambda x: (1 - x) ** power)
        late, _ = integrate(lambda x: 1 - x ** power)
        check(math.isclose(early, 1 / (power + 1), abs_tol=1e-13))
        check(math.isclose(late, power / (power + 1), abs_tol=1e-13))
        for n in (1, 2, 4, 16):
            times = [i / n for i in range(n + 1)]
            losses = [(1 - x) ** power for x in times]
            bounds = knot_bounds(times, losses)
            check(bounds[0] - 1e-14 <= early <= bounds[1] + 1e-14)
            check(math.isclose(bounds[1] - bounds[0], 1 / n, abs_tol=1e-13))
    for q in (1, 1.5, 2, 10):
        bounds = segment_bounds(1, 0, 1, q)
        early = integrate(lambda x: max(1 - q * x, 0))[0]
        late = integrate(lambda x: min(q * (1 - x), 1))[0]
        check(math.isclose(early, bounds[0], abs_tol=1e-11))
        check(math.isclose(late, bounds[1], abs_tol=1e-11))
    return checks


def calculate():
    source = INPUT.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(source).hexdigest() == DIGEST
    data = json.loads(source)
    rows = data["weak_patch_scenarios"]
    full = [row for row in rows if row["dilated_clock_time_fraction"] == 1]
    strongest = min(full, key=lambda row: row["clock_accumulation_difference_years"])
    duration = strongest["assigned_lookback_gyr"]
    u0 = .5 * (strongest["escape_speed_km_s"] / C_KM_S) ** 2
    beta0 = strongest["emission_speed_km_s"] / C_KM_S
    loss0 = loss_rate(u0, beta0)
    scale = duration * loss0
    assert math.isclose(scale * 1e9, -strongest["clock_accumulation_difference_years"], rel_tol=1e-14)
    slope = abs(data["differential_slope_dex_per_gyr"])
    histories = []
    for power in (1, 2, 3, 8, 32):
        early, early_error = integrate(lambda x: (1 - x) ** power)
        late, late_error = integrate(lambda x: 1 - x ** power)
        physical_errors = []
        for x in (0, .1, .3, .7, .9, 1):
            h = (1 - x) ** power
            u, beta = scaled_physical_parameters(h, u0, beta0, loss0)
            assert 0 <= u <= u0 * (1 + 1e-10)
            assert 0 <= beta <= beta0
            physical_errors.append(abs(loss_rate(u, beta) - loss0 * h))
        assert max(physical_errors) < 1e-18
        histories.append({"power": power, "early_integral_fraction": early,
                          "late_integral_fraction": late,
                          "pair_separation_years": scale * (late - early) * 1e9,
                          "pair_separation_dex": slope * scale * (late - early),
                          "quad_absolute_error_in_fraction": max(early_error, late_error),
                          "maximum_algebraic_rate_error": max(physical_errors)})
    derivative = []
    for q in (1, 1.5, 2, 5, 10):
        low, high = segment_bounds(loss0, 0, duration, q * loss0 / duration)
        derivative.append({"q_KT_over_L": q,
                           "derivative_cap_per_gyr": q * loss0 / duration,
                           "loss_integral_bounds_years": [low * 1e9, high * 1e9],
                           "minimax_error_years": (high - low) * .5e9,
                           "minimax_error_dex": slope * (high - low) / 2})
    knots = []
    for n in (1, 2, 4, 8, 16):
        # Linear losses provide a labelled synthetic snapshot control.
        times = [duration * i / n for i in range(n + 1)]
        losses = [loss0 * (1 - i / n) for i in range(n + 1)]
        low, high = knot_bounds(times, losses)
        assert math.isclose(high - low, scale / n, rel_tol=1e-13)
        knots.append({"equal_time_intervals": n,
                      "exact_synthetic_rate_snapshots": n + 1,
                      "loss_integral_bounds_years": [low * 1e9, high * 1e9],
                      "minimax_error_dex": slope * (high - low) / 2})
    # A fully physical special-relativistic counterexample: signed odd sine
    # powers return to the same spatial point, with v(0)=v(T)=0.
    minkowski = []
    for power in (1, 3, 5):
        def speed(x):
            return beta0 * math.sin(2 * math.pi * x) ** power
        deficit, error = integrate(lambda x: loss_rate(0, speed(x)))
        if power == 1:
            assert abs(deficit - (1 - 2 * ellipe(beta0 * beta0) / math.pi)) < 1e-15
        displacement, _ = integrate(speed)
        assert abs(displacement) < 1e-16
        mean_beta2 = beta0 ** 2 * math.comb(2 * power, power) / 4 ** power
        assert abs(deficit - .5 * mean_beta2) < beta0 ** 4
        for cycles in (2, 3):
            periodic_deficit = integrate(lambda x: loss_rate(0, beta0 * math.sin(2 * math.pi * cycles * x) ** power))[0]
            assert math.isclose(periodic_deficit, deficit, abs_tol=1e-14)
        minkowski.append({"odd_sine_power": power, "loss_years": duration * deficit * 1e9,
                          "loss_dex": slope * duration * deficit,
                          "net_displacement_over_cT": displacement,
                          "quad_absolute_error_in_rate": error,
                          "max_coordinate_acceleration_over_c_per_gyr_upper_bound": 2 * math.pi * power * beta0 / duration})
    excursions = []
    for power in (1, 3, 5):
        half_cycle_area = math.sqrt(math.pi) * math.gamma((power + 1) / 2) / math.gamma((power + 2) / 2)
        for cycles in (1, 1000, 100000):
            excursions.append({"odd_sine_power": power, "complete_cycles": cycles,
                               "maximum_displacement_light_years": beta0 * duration * 1e9 * half_cycle_area / (2 * math.pi * cycles),
                               "coordinate_acceleration_upper_bound_m_per_s2": 2 * math.pi * cycles * power * beta0 * C_KM_S * 1000 / (duration * 365.25 * 86400 * 1e9),
                               "same_integrated_proper_time_for_all_integer_cycle_counts": True})
    # A synthetic integral observation is an interval constraint, not a posterior.
    constraint = interval_intersection((0, scale), scale / 2, scale / 10)
    assert constraint is not None
    uncertain = []
    for fraction in (0, .01, .05, .2):
        lower = [value - fraction * loss0 for value in (loss0, .5 * loss0, 0)]
        upper = [value + fraction * loss0 for value in (loss0, .5 * loss0, 0)]
        bounds = lipschitz_snapshot_bounds([0, duration / 2, duration], lower, upper,
                                          2 * loss0 / duration, loss0)
        uncertain.append({"simultaneous_rate_error_fraction_of_L": fraction,
                          "derivative_q_KT_over_L": 2,
                          "loss_integral_bounds_years": [v * 1e9 for v in bounds],
                          "minimax_error_dex": slope * (bounds[1] - bounds[0]) / 2})
    seconds_per_gyr = 365.25 * 86400 * 1e9
    hubble_gyr = 3.0856775814913673e19 / (70 * seconds_per_gyr)
    zcos = strongest["inferred_cosmological_z"]
    inverse_H = hubble_gyr / math.sqrt(.3 * (1 + zcos) ** 3 + .7)
    precision = []
    for epsilon in (1e-5, 1e-6, 1e-7):
        # Design conversions, not acceptance thresholds or forecasts.
        ratio = 2 * epsilon / (slope * scale)
        precision.append({"illustrative_absolute_precision_dex": epsilon,
                          "integrated_loss_half_width_years": epsilon / slope * 1e9,
                          "minimum_equal_intervals_exact_monotone_snapshots": math.ceil(slope * scale / (2 * epsilon)),
                          "maximum_derivative_q_for_endpoint_only_bound": 1 / (1 - ratio) if ratio < 1 else None,
                          "maximum_fractional_one_plus_z_error_if_assignment_alone": epsilon / (slope * inverse_H),
                          "equivalent_small_los_speed_error_km_s": C_KM_S * epsilon / (slope * inverse_H)})
    observed_log = math.log1p(strongest["observed_z"])
    endpoint_log = math.log1p(zcos) - observed_log
    parameters = [observed_log, endpoint_log, loss0]
    assert math.isclose(total_correction(parameters), strongest["combined_clock_difference_years"] / 1e9,
                        rel_tol=1e-12, abs_tol=1e-14)
    gradient = correction_gradient(parameters)
    numerical_gradient = finite_difference_gradient(parameters)
    assert all(math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-9)
               for a, b in zip(gradient, numerical_gradient))
    null_gradient = correction_gradient([observed_log, 0, 0])
    assert null_gradient[0] == 0
    # This ratio is an algebraic covariance diagnostic, not an error forecast:
    # compare the same measured redshift used twice with two independent copies.
    independent_copy_coefficient = math.hypot((1 - loss0) * inverse_hubble(observed_log + endpoint_log),
                                             inverse_hubble(observed_log))
    calibration_path = ROOT / "results/atomic-reference-audit.json"
    calibration_bytes = calibration_path.read_bytes().replace(b"\r\n", b"\n")
    calibration = json.loads(calibration_bytes)["uranium_thorium_clock"]
    rate_error_sum = (calibration["linearized_half_life_error"]["conservative_absolute_sum_dex"]
                      / calibration["elapsed_proper_time_gyr"])
    return {"status": "exploratory analytic bounds and synthetic controls; no empirical scoring",
            "input": {"path": str(INPUT.relative_to(ROOT)).replace("\\", "/"),
                      "sha256_after_crlf_to_lf": DIGEST,
                      "protocol": data["protocol"], "rows": len(rows)},
            "reference": {"observed_z": strongest["observed_z"],
                          "duration_gyr": duration, "loss_rate_cap_L": loss0,
                          "full_exposure_loss_years": scale * 1e9,
                          "slope_magnitude_dex_per_gyr": slope,
                          "escape_speed_km_s": strongest["escape_speed_km_s"],
                          "emission_speed_km_s": strongest["emission_speed_km_s"],
                          "los_fraction": strongest["line_of_sight_fraction"]},
            "smooth_monotone_pairs": histories,
            "conditional_derivative_bounds": derivative,
            "conditional_snapshot_bounds": knots,
            "uncertain_nonmonotone_snapshot_bounds": uncertain,
            "precision_design_conversions": precision,
            "endpoint_linearization": {"inferred_cosmological_z": zcos,
                                       "inverse_H_gyr": inverse_H,
                                       "assignment_dex_per_fractional_one_plus_z_error": slope * inverse_H},
            "shared_observed_redshift_jacobian": {
                "parameter_order": ["ln_one_plus_z_observed", "ln_endpoint_factor", "mean_rate_loss_J"],
                "reference_parameters": parameters,
                "correction_definition_gyr": "(1-J)*F(ln(1+z_obs)+d)-F(ln(1+z_obs))",
                "reference_combined_correction_years": total_correction(parameters) * 1e9,
                "analytic_gradient_gyr": gradient,
                "five_point_finite_difference_gradient_gyr": numerical_gradient,
                "null_gradient_for_shared_observed_redshift": null_gradient[0],
                "independent_copies_redshift_coefficient_gyr": independent_copy_coefficient,
                "shared_measurement_redshift_coefficient_gyr": abs(gradient[0]),
                "independent_copies_over_shared_coefficient": independent_copy_coefficient / abs(gradient[0]),
                "interpretation": "same observed redshift is reused; endpoint and history errors need their joint covariance"},
            "historical_clock_calibration_context": {
                "source": "results/atomic-reference-audit.json",
                "sha256_after_crlf_to_lf": hashlib.sha256(calibration_bytes).hexdigest(),
                "reading_level": "saved selected results and I-0027; source measurements not revalidated",
                "linearized_half_life_rate_error_conservative_sum_dex_per_gyr": rate_error_sum,
                "same_error_budget_scaled_to_full_weak_grid_loss_dex": rate_error_sum * scale,
                "rounded_P0090_slope_difference_scaled_to_full_loss_dex": abs(slope - abs(calibration["log10_U238_over_Th232_slope_dex_per_gyr"])) * scale,
                "covariance": calibration["linearized_half_life_error"]["covariance"],
                "comparison_abundance_error_dex": .09,
                "comparison_production_error_dex": .10,
                "comparison_labels": calibration["uncertainty_labels"],
                "interpretation": "linearized historical budget, not a simultaneous confidence bound or universal precision floor"},
            "minkowski_returning_worldlines": minkowski,
            "minkowski_excursion_acceleration_tradeoff": excursions,
            "synthetic_integral_constraint": {"half_width_fraction_of_LT": .1,
                                              "intersection_bounds_years": [x * 1e9 for x in constraint],
                                              "minimax_error_dex": slope * (constraint[1] - constraint[0]) / 2},
            "assertion_count": assertions(),
            "limitations": ["No measured history constraints or covariance supplied.",
                            "L is an imposed global history cap, not inferred from an emission endpoint.",
                            "Local lapse histories do not solve a joined dynamical spacetime.",
                            "Minkowski controls are timelike accelerated test-clock worldlines, not galaxy histories.",
                            "Known duration and production slope are conditional P-0090 inputs.",
                            "Snapshots and derivative caps are synthetic constraints, not feasible observations asserted here."]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = calculate()
    output = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
