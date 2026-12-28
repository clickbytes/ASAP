#!/usr/bin/env python3
"""Central-observer radial light-cone verification for the parabolic LambdaLTB branch.

This is a solver check and conditional synthetic calculation. It has no data input,
does not fit an observer displacement, and cannot infer a center from direction.
"""

import argparse
import json

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


TARGET_REDSHIFTS = np.array([0.01, 0.1, 0.5, 1.0, 1.5], dtype=float)
TOLERANCES = {
    "standard": {"rtol": 1e-8, "atol": 1e-10},
    "tight": {"rtol": 1e-11, "atol": 1e-13},
}
T_B_NONUNIFORM = "-0.03*r^2/(1+r^2)"


class InvalidTrajectory(RuntimeError):
    """Raised immediately when the requested radial ray leaves the valid model domain."""


def lambda_fraction(omega_m):
    return 1.0 - omega_m


def age_at_scale_factor_one(omega_m):
    """Flat dust+Lambda age integral in units c=H0=1."""
    omega_lambda = lambda_fraction(omega_m)
    value, _ = quad(
        lambda a: 1.0 / np.sqrt(omega_m / a + omega_lambda * a * a),
        0.0,
        1.0,
        epsabs=2e-13,
        epsrel=2e-13,
        limit=200,
    )
    return value


def scale_factor_and_derivatives(proper_age, omega_m):
    """Return a, da/dT, d²a/dT² on the expanding parabolic branch."""
    if not np.isfinite(proper_age) or proper_age <= 0.0:
        raise InvalidTrajectory(f"nonpositive or invalid proper age T={proper_age}")
    omega_lambda = lambda_fraction(omega_m)
    if omega_m <= 0.0 or omega_lambda < -1e-14:
        raise ValueError("This verification path requires 0 < Omega_m <= 1.")
    if abs(omega_lambda) <= 1e-14:
        a = (1.5 * np.sqrt(omega_m) * proper_age) ** (2.0 / 3.0)
    else:
        argument = 1.5 * np.sqrt(omega_lambda) * proper_age
        a = (omega_m / omega_lambda) ** (1.0 / 3.0) * np.sinh(argument) ** (2.0 / 3.0)
    adot_squared = omega_m / a + omega_lambda * a * a
    if not np.isfinite(a) or not np.isfinite(adot_squared) or a <= 0.0 or adot_squared <= 0.0:
        raise InvalidTrajectory("invalid expanding scale-factor state")
    adot = np.sqrt(adot_squared)
    addot = -omega_m / (2.0 * a * a) + omega_lambda * a
    if not np.isfinite(adot) or not np.isfinite(addot):
        raise InvalidTrajectory("nonfinite scale-factor derivative")
    return a, adot, addot


def bang_time_and_derivative(radius, nonuniform):
    if not nonuniform:
        return 0.0, 0.0
    denominator = 1.0 + radius * radius
    bang_time = -0.03 * radius * radius / denominator
    bang_time_prime = -0.06 * radius / (denominator * denominator)
    return bang_time, bang_time_prime


def radial_state(radius, coordinate_time, omega_m, nonuniform):
    bang_time, bang_time_prime = bang_time_and_derivative(radius, nonuniform)
    proper_age = coordinate_time - bang_time
    a, adot, addot = scale_factor_and_derivatives(proper_age, omega_m)
    # Mass gauge 2GM=Omega_m*r^3 and E=0 give R=r*a(t-t_B(r)).
    areal_radius = radius * a
    radial_derivative = a - radius * bang_time_prime * adot
    time_radial_derivative = adot - radius * bang_time_prime * addot
    scaled_density = 3.0 * omega_m / (a * a * radial_derivative)
    if not np.isfinite(radial_derivative) or radial_derivative <= 0.0:
        raise InvalidTrajectory(f"nonpositive R_r at r={radius}: {radial_derivative}")
    if not np.isfinite(scaled_density) or scaled_density < 0.0:
        raise InvalidTrajectory(f"negative or invalid density at r={radius}: {scaled_density}")
    return {
        "proper_age": proper_age,
        "bang_time": bang_time,
        "scale_factor": a,
        "scale_factor_dot": adot,
        "scale_factor_ddot": addot,
        "areal_radius": areal_radius,
        "R_r": radial_derivative,
        "R_tr": time_radial_derivative,
        "scaled_density_8piG": scaled_density,
    }


def integrate_central_ray(omega_m, nonuniform, rtol, atol, target_redshifts=TARGET_REDSHIFTS):
    """Integrate incoming central radial null ray using r as the independent variable."""
    target_redshifts = np.asarray(target_redshifts, dtype=float)
    if target_redshifts.ndim != 1 or len(target_redshifts) == 0:
        raise ValueError("target_redshifts must be a nonempty one-dimensional array")
    if np.any(~np.isfinite(target_redshifts)) or np.any(target_redshifts <= 0.0):
        raise ValueError("target redshifts must be finite and positive")
    if np.any(np.diff(target_redshifts) <= 0.0):
        raise ValueError("target redshifts must be strictly increasing")

    t0 = age_at_scale_factor_one(omega_m)
    diagnostics = {
        "minimum_proper_age": np.inf,
        "minimum_R_r": np.inf,
        "minimum_scaled_density_8piG": np.inf,
        "minimum_dz_dr": np.inf,
    }

    def rhs(radius, state):
        coordinate_time, redshift = state
        local = radial_state(radius, coordinate_time, omega_m, nonuniform)
        dz_dr = (1.0 + redshift) * local["R_tr"]
        if not np.isfinite(dz_dr) or dz_dr <= 0.0:
            raise InvalidTrajectory(f"nonmonotone redshift at r={radius}: dz/dr={dz_dr}")
        diagnostics["minimum_proper_age"] = min(diagnostics["minimum_proper_age"], local["proper_age"])
        diagnostics["minimum_R_r"] = min(diagnostics["minimum_R_r"], local["R_r"])
        diagnostics["minimum_scaled_density_8piG"] = min(
            diagnostics["minimum_scaled_density_8piG"], local["scaled_density_8piG"]
        )
        diagnostics["minimum_dz_dr"] = min(diagnostics["minimum_dz_dr"], dz_dr)
        return [-local["R_r"], dz_dr]

    def reaches_final_redshift(_radius, state):
        return state[1] - target_redshifts[-1]

    reaches_final_redshift.terminal = True
    reaches_final_redshift.direction = 1.0
    solution = solve_ivp(
        rhs,
        (0.0, 100.0),
        (t0, 0.0),
        method="DOP853",
        rtol=rtol,
        atol=atol,
        dense_output=True,
        events=reaches_final_redshift,
        max_step=np.inf,
    )
    if not solution.success:
        raise InvalidTrajectory(f"integrator failed: {solution.message}")
    if solution.status != 1 or not solution.t_events or len(solution.t_events[0]) != 1:
        raise InvalidTrajectory("final redshift was not reached before the radial integration bound")
    r_end = float(solution.t_events[0][0])
    if np.any(np.diff(solution.y[1]) <= 0.0):
        raise InvalidTrajectory("accepted integration mesh has nonmonotone redshift")

    distances = []
    for target in target_redshifts:
        # The integrator already root-found the final redshift. Interpolating
        # there can round to either side of the endpoint and lose the bracket.
        if target == target_redshifts[-1]:
            radius = r_end
        else:
            radius = brentq(
                lambda value: float(solution.sol(value)[1] - target),
                0.0,
                r_end,
                xtol=2e-14,
                rtol=8.881784197001252e-16,
            )
        coordinate_time, actual_redshift = solution.sol(radius)
        local = radial_state(radius, float(coordinate_time), omega_m, nonuniform)
        distances.append({
            "z": float(target),
            "r": float(radius),
            "t": float(coordinate_time),
            "actual_z": float(actual_redshift),
            "D_A": float(local["areal_radius"]),
            "D_L": float((1.0 + actual_redshift) ** 2 * local["areal_radius"]),
        })
    return {"t0": t0, "distances": distances, "diagnostics": diagnostics, "steps": len(solution.t), "nfev": solution.nfev}


def flrw_distance(omega_m, redshift):
    omega_lambda = lambda_fraction(omega_m)
    radial, _ = quad(
        lambda z: 1.0 / np.sqrt(omega_m * (1.0 + z) ** 3 + omega_lambda),
        0.0,
        redshift,
        epsabs=2e-13,
        epsrel=2e-13,
        limit=200,
    )
    return (1.0 + redshift) * radial


def eds_distance(redshift):
    # c/H0=1; independently integrated EdS chi(z) in closed form.
    return 2.0 * (1.0 + redshift) * (1.0 - 1.0 / np.sqrt(1.0 + redshift))


def maximum_relative_error(left, right):
    return float(max(abs(a - b) / abs(b) for a, b in zip(left, right)))


def distance_vector(integration):
    return np.array([row["D_L"] for row in integration["distances"]], dtype=float)


def run_protocol():
    homogeneous = {}
    for omega_m in (1.0, 0.3):
        references = np.array([flrw_distance(omega_m, z) for z in TARGET_REDSHIFTS], dtype=float)
        results = {}
        for name, tolerance in TOLERANCES.items():
            integrated = integrate_central_ray(omega_m, False, **tolerance)
            distances = distance_vector(integrated)
            relative_error = maximum_relative_error(distances, references)
            result = {
                "rtol": tolerance["rtol"],
                "atol": tolerance["atol"],
                "distances": distances.tolist(),
                "max_relative_error_vs_independent_flat_FLRW": relative_error,
                "integration_steps": integrated["steps"],
                "rhs_evaluations": integrated["nfev"],
            }
            if omega_m == 1.0:
                eds = np.array([eds_distance(z) for z in TARGET_REDSHIFTS], dtype=float)
                result["max_relative_error_vs_independent_EdS_closed_form"] = maximum_relative_error(distances, eds)
            results[name] = result
        homogeneous[str(omega_m)] = {
            "omega_m": omega_m,
            "omega_lambda": lambda_fraction(omega_m),
            "t0": age_at_scale_factor_one(omega_m),
            "target_redshifts": TARGET_REDSHIFTS.tolist(),
            "independent_flat_FLRW_distances": references.tolist(),
            "tolerance_runs": results,
        }

    nonuniform_runs = {}
    for name, tolerance in TOLERANCES.items():
        nonuniform_runs[name] = integrate_central_ray(0.3, True, **tolerance)
    loose = distance_vector(nonuniform_runs["standard"])
    tight = distance_vector(nonuniform_runs["tight"])
    homogeneous_flat = np.array([flrw_distance(0.3, z) for z in TARGET_REDSHIFTS], dtype=float)
    refinement_error = maximum_relative_error(loose, tight)
    protocol_checks = {
        "homogeneous_max_relative_error_vs_flat_FLRW_below_1e-6": all(
            homogeneous[str(omega_m)]["tolerance_runs"][name]["max_relative_error_vs_independent_flat_FLRW"] < 1e-6
            for omega_m in (1.0, 0.3)
            for name in TOLERANCES
        ),
        "eds_homogeneous_max_relative_error_below_1e-6": all(
            homogeneous["1.0"]["tolerance_runs"][name]["max_relative_error_vs_independent_EdS_closed_form"] < 1e-6
            for name in TOLERANCES
        ),
        "nonuniform_tolerance_refinement_below_1e-6": refinement_error < 1e-6,
    }
    if not all(protocol_checks.values()):
        raise AssertionError(f"P-0016 numerical gate failed: {protocol_checks}")

    nonuniform = {
        "omega_m": 0.3,
        "bang_time_profile": T_B_NONUNIFORM,
        "target_redshifts": TARGET_REDSHIFTS.tolist(),
        "tolerance_runs": {
            name: {
                "rtol": TOLERANCES[name]["rtol"],
                "atol": TOLERANCES[name]["atol"],
                "distances": distance_vector(result).tolist(),
                "distance_fractional_deviation_vs_homogeneous": (
                    distance_vector(result) / homogeneous_flat - 1.0
                ).tolist(),
                "diagnostics": result["diagnostics"],
                "integration_steps": result["steps"],
                "rhs_evaluations": result["nfev"],
            }
            for name, result in nonuniform_runs.items()
        },
        "max_relative_distance_change_on_tolerance_refinement": refinement_error,
    }
    return {
        "schema": "asap-central-lambda-ltb/1",
        "scope": "synthetic central-observer solver verification in the parabolic LambdaLTB branch; no observational fitting or off-axis inference",
        "units": "c=H0=1; distances in Hubble-distance units and times in Hubble-time units",
        "equations": {
            "mass_gauge": "2GM=Omega_m*r^3",
            "energy_function": "E(r)=0",
            "R": "r*a(t-t_B(r))",
            "R_r": "a-r*t_B_prime*a_dot",
            "R_tr": "a_dot-r*t_B_prime*a_ddot",
            "incoming_central_null_ray": ["dt/dr=-R_r", "dz/dr=(1+z)*R_tr"],
            "distance": "D_L=(1+z)^2*R",
        },
        "tolerances": TOLERANCES,
        "homogeneous_controls": homogeneous,
        "nonuniform_bang_time_control": nonuniform,
        "failure_checks": [
            "proper age T=t-t_B must remain positive",
            "R_r must remain positive",
            "scaled density 8*pi*G*rho must remain nonnegative",
            "dz/dr must remain positive and the accepted redshift mesh strictly increasing",
            "the final requested redshift must be reached",
        ],
        "protocol_checks": protocol_checks,
        "limits": [
            "A central observer sees no angular direction in this spherically symmetric model; the calculation cannot infer a center displacement.",
            "The nonuniform bang-time profile is a decaying-mode verification fixture, not a viable cosmology claim.",
            "Off-axis null geodesics and beam optics remain unimplemented.",
        ],
    }


def self_test():
    checks = 0
    for omega_m in (1.0, 0.3):
        t0 = age_at_scale_factor_one(omega_m)
        a, adot, _ = scale_factor_and_derivatives(t0, omega_m)
        assert abs(a - 1.0) < 1e-12
        assert abs(adot - 1.0) < 1e-12
        checks += 2
    central = radial_state(0.0, age_at_scale_factor_one(0.3), 0.3, True)
    assert abs(central["proper_age"] - age_at_scale_factor_one(0.3)) < 1e-12
    assert abs(central["R_r"] - 1.0) < 1e-12
    checks += 2
    fixture = integrate_central_ray(0.3, True, **TOLERANCES["standard"], target_redshifts=np.array([0.01, 0.1, 0.5]))
    assert all(row["D_L"] > 0.0 and np.isfinite(row["D_L"]) for row in fixture["distances"])
    assert fixture["diagnostics"]["minimum_proper_age"] > 0.0
    assert fixture["diagnostics"]["minimum_R_r"] > 0.0
    assert fixture["diagnostics"]["minimum_dz_dr"] > 0.0
    checks += 4
    return {"self_test": "passed", "synthetic_assertions": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic solver sanity checks only")
    arguments = parser.parse_args()
    output = self_test() if arguments.self_test else run_protocol()
    print(json.dumps(output, indent=2, allow_nan=False))
