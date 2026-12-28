"""P-0023 constant bang-time central light-cone control."""

import argparse
import json

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


OMEGA_M = 0.3
OMEGA_LAMBDA = 0.7
REDSHIFTS = (0.01, 0.1, 0.5, 1.0, 1.5)
TOLERANCES = {"standard": (1e-8, 1e-10), "tight": (1e-11, 1e-13)}


def age_integral(scale, curvature, power=0.5):
    # Substitution u=s² regularizes the lower endpoint.
    return quad(
        lambda s: 2 * s**(1 + 2 * power)
        / (OMEGA_M + curvature * s**2 + OMEGA_LAMBDA * s**6)**power,
        0, np.sqrt(scale), epsabs=1e-13, epsrel=1e-13,
    )[0]


def shell_state(t, r, nonuniform):
    if not np.isfinite(t) or t <= 0 or r < 0:
        raise ValueError(f"Invalid coordinate age or radius: t={t}, r={r}")
    curvature = 0.12 * r**2 * np.exp(-r**2) if nonuniform else 0.0
    curvature_prime = 0.24 * r * (1 - r**2) * np.exp(-r**2) if nonuniform else 0.0
    scale = brentq(lambda a: age_integral(a, curvature) - t, 0, 2, xtol=5e-15)
    speed = np.sqrt(OMEGA_M / scale + curvature + OMEGA_LAMBDA * scale**2)
    scale_k = 0.5 * speed * age_integral(scale, curvature, power=1.5)
    speed_k = (1 + (-OMEGA_M / scale**2 + 2 * OMEGA_LAMBDA * scale) * scale_k) / (2 * speed)
    radial = scale + r * scale_k * curvature_prime
    radial_speed = speed + r * speed_k * curvature_prime
    metric = 1 + r**2 * curvature
    if min(radial, radial_speed, metric) <= 0:
        raise ValueError(f"Invalid ray shell at r={r}, t={t}")
    density_8piG = 3 * OMEGA_M / (scale**2 * radial)
    if not np.isfinite(density_8piG) or density_8piG < 0:
        raise ValueError(f"Invalid density at r={r}, t={t}")
    return r * scale, radial, r * speed, radial_speed, metric


def verify_derivatives():
    errors = []
    half_step = 1e-4
    for t in (0.5, 0.8):
        for r in (0.2, 0.7, 1.2):
            _, radial, _, radial_speed, _ = shell_state(t, r, True)
            low = shell_state(t, r - half_step, True)
            high = shell_state(t, r + half_step, True)
            numeric_radial = (high[0] - low[0]) / (2 * half_step)
            numeric_radial_speed = (high[2] - low[2]) / (2 * half_step)
            errors.extend((abs(radial - numeric_radial), abs(radial_speed - numeric_radial_speed)))
    maximum = float(max(errors))
    if maximum >= 1e-7:
        raise ValueError(f"Radial derivative gate failed: {maximum}")
    return maximum


def distance_curve(nonuniform, rtol, atol):
    def rhs(r, state):
        t, z = state
        _, radial, _, radial_speed, metric = shell_state(t, r, nonuniform)
        radial_metric = np.sqrt(metric)
        return -radial / radial_metric, (1 + z) * radial_speed / radial_metric

    def endpoint(_r, state):
        return state[1] - REDSHIFTS[-1]

    endpoint.terminal = True
    endpoint.direction = 1
    solution = solve_ivp(rhs, (0, 2), (age_integral(1, 0), 0), method="DOP853",
                         atol=atol, rtol=rtol, dense_output=True, events=endpoint)
    if not solution.success or len(solution.t_events[0]) != 1 or np.any(np.diff(solution.y[1]) <= 0):
        raise ValueError("Integration failed to reach the final redshift monotonically")
    r_end = float(solution.t_events[0][0])
    distances = []
    for target in REDSHIFTS:
        r = (r_end if target == REDSHIFTS[-1] else
             brentq(lambda radius: solution.sol(radius)[1] - target, 0, r_end, xtol=1e-14))
        t, z = solution.sol(r)
        areal, *_ = shell_state(t, r, nonuniform)
        distances.append(float((1 + z)**2 * areal))
    return np.array(distances)


def flat_distance(z):
    return (1 + z) * quad(lambda u: 1 / np.sqrt(OMEGA_M * (1 + u)**3 + OMEGA_LAMBDA), 0, z)[0]


def relative_error(actual, reference):
    return float(np.max(np.abs(actual / reference - 1)))


def run():
    derivative_error = verify_derivatives()
    flat = np.array([flat_distance(z) for z in REDSHIFTS])
    homogeneous = {name: distance_curve(False, *tol) for name, tol in TOLERANCES.items()}
    curved = {name: distance_curve(True, *tol) for name, tol in TOLERANCES.items()}
    maximum_flat_error = max(relative_error(curve, flat) for curve in homogeneous.values())
    curvature_refinement = relative_error(curved["standard"], curved["tight"])
    if max(maximum_flat_error, curvature_refinement) >= 1e-6:
        raise ValueError("Distance or refinement gate failed")
    return {
        "scope": "Simultaneous bang-time central curvature fixture, no observational fit",
        "redshift": REDSHIFTS,
        "tolerances": TOLERANCES,
        "flat_luminosity_distance": flat.tolist(),
        "curved_luminosity_distance": {name: curve.tolist() for name, curve in curved.items()},
        "relative_deviation": (curved["tight"] / flat - 1).tolist(),
        "maximum_derivative_absolute_error": derivative_error,
        "maximum_homogeneous_relative_error": maximum_flat_error,
        "maximum_nonuniform_refinement_relative_error": curvature_refinement,
        "protocol_gates_passed": True,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    arguments = parser.parse_args()
    if arguments.self_test:
        result = {"derivative_max_absolute_error": verify_derivatives()}
    else:
        result = run()
    print(json.dumps(result, indent=2, allow_nan=False))
