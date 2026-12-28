#!/usr/bin/env python3
"""Off-axis null rays and screen distances for the P-0016 LambdaLTB fixture.

The full P-0020 grid is a conditional synthetic forward calculation. It has no
observational input and does not infer a center, dipole, or physical boundary.
"""

import os

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def load_helper(module_name, file_name):
    module_path = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper from {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


CENTRAL = load_helper("asap_central_ltb_p0020", "central-ltb.py")
AXIAL = load_helper("asap_axial_ltb_p0020", "axial-ltb.py")

TARGET_REDSHIFTS = np.array([0.1, 0.5, 1.0, 1.5], dtype=float)
OBSERVER_OFFSETS = (0.1, 0.5)
ANGLES_DEGREES = (2.0, 30.0, 60.0, 90.0, 120.0, 150.0, 178.0)
ANGULAR_HALF_STEPS = (1e-4, 5e-5)
TOLERANCE = AXIAL.TOLERANCES["tight"]
HOMOGENEOUS_DISTANCE_LIMIT = 2e-5
ANGULAR_REFINEMENT_LIMIT = 2e-5
NULL_CONSTRAINT_LIMIT = 1e-7


def bang_time_derivatives(radius, nonuniform):
    """Return t_B, t_B', t_B'' for the prescribed regular P-0016 fixture."""
    if not nonuniform:
        return 0.0, 0.0, 0.0
    denominator = 1.0 + radius * radius
    bang_time = -0.03 * radius * radius / denominator
    first = -0.06 * radius / (denominator * denominator)
    second = -0.06 * (1.0 - 3.0 * radius * radius) / (denominator ** 3)
    return bang_time, first, second


def offaxis_radial_state(radius, coordinate_time, omega_m, nonuniform):
    """Central state plus R_t and R_rr at fixed coordinate time."""
    if not np.isfinite(radius) or radius <= 0.0:
        raise CENTRAL.InvalidTrajectory(f"non-axial ray reached polar origin: r={radius}")
    base = CENTRAL.radial_state(radius, coordinate_time, omega_m, nonuniform)
    _, bang_prime, bang_second = bang_time_derivatives(radius, nonuniform)
    adot = base["scale_factor_dot"]
    addot = base["scale_factor_ddot"]
    # From R=r*a(t-t_B(r)): R_rr=-(2t_B'+r*t_B'')*a_dot+r*(t_B')^2*a_ddot.
    R_rr = -(2.0 * bang_prime + radius * bang_second) * adot + radius * bang_prime * bang_prime * addot
    R_t = radius * adot
    if not np.isfinite(R_rr) or not np.isfinite(R_t):
        raise CENTRAL.InvalidTrajectory(f"nonfinite second radial state at r={radius}")
    return {
        **base,
        "R_rr": R_rr,
        "R_t": R_t,
        "A": base["R_r"],
        "A_r": R_rr,
        "A_t": base["R_tr"],
    }


def normalized_null_residual(state, local, angular_momentum):
    _, radius, _, radial_momentum, frequency = state
    areal_radius = local["areal_radius"]
    radial_term = (radial_momentum / local["A"]) ** 2
    angular_term = (angular_momentum / areal_radius) ** 2
    return abs(frequency * frequency - radial_term - angular_term) / max(frequency * frequency, 1e-300)


def integrate_offaxis_ray(
    displacement,
    angle_radians,
    omega_m,
    nonuniform,
    *,
    rtol,
    atol,
    target_redshifts=None,
    final_affine=None,
    state_provider=None,
    observer_time=None,
):
    """Integrate one non-axial geodesic; target rays stop by z, neighbors by affine v."""
    displacement = float(displacement)
    angle_radians = float(angle_radians)
    if not np.isfinite(displacement) or displacement <= 0.0:
        raise ValueError("off-axis observer displacement must be finite and positive")
    if not np.isfinite(angle_radians) or not 0.0 < angle_radians < np.pi:
        raise ValueError("off-axis angle must lie strictly between 0 and pi")
    if abs(np.sin(angle_radians)) < 1e-12:
        raise ValueError("non-axial integration requires nonzero angular momentum")
    if (target_redshifts is None) == (final_affine is None):
        raise ValueError("provide exactly one of target_redshifts or final_affine")

    if target_redshifts is not None:
        target_redshifts = np.asarray(target_redshifts, dtype=float)
        if target_redshifts.ndim != 1 or target_redshifts.size == 0:
            raise ValueError("target_redshifts must be a nonempty one-dimensional array")
        if np.any(~np.isfinite(target_redshifts)) or np.any(target_redshifts <= 0.0):
            raise ValueError("target redshifts must be finite and positive")
        if np.any(np.diff(target_redshifts) <= 0.0):
            raise ValueError("target redshifts must be strictly increasing")
    else:
        final_affine = float(final_affine)
        if not np.isfinite(final_affine) or final_affine <= 0.0:
            raise ValueError("final affine parameter must be finite and positive")

    t0 = CENTRAL.age_at_scale_factor_one(omega_m) if observer_time is None else float(observer_time)
    if not np.isfinite(t0) or t0 <= 0.0:
        raise ValueError("observer coordinate time must be finite and positive")
    provider = state_provider or offaxis_radial_state
    initial_local = provider(displacement, t0, omega_m, nonuniform)
    areal_initial = initial_local["areal_radius"]
    radial_momentum_initial = initial_local["A"] * np.cos(angle_radians)
    angular_momentum = areal_initial * np.sin(angle_radians)
    initial = (t0, displacement, 0.0, radial_momentum_initial, 1.0)
    diagnostics = {
        "max_normalized_null_constraint_residual": normalized_null_residual(initial, initial_local, angular_momentum),
        "minimum_proper_age": initial_local["proper_age"],
        "minimum_R_r": initial_local["R_r"],
        "minimum_A": initial_local["A"],
        "minimum_scaled_density_8piG": initial_local["scaled_density_8piG"],
        "minimum_dz_dv": np.inf,
        "minimum_radius": displacement,
    }

    def rhs(affine, state):
        coordinate_time, radius, _phi, radial_momentum, frequency = state
        local = provider(float(radius), float(coordinate_time), omega_m, nonuniform)
        if not np.isfinite(frequency) or frequency <= 0.0:
            raise CENTRAL.InvalidTrajectory(f"nonpositive photon frequency at v={affine}")
        areal_radius = local["areal_radius"]
        if not np.isfinite(areal_radius) or areal_radius <= 0.0:
            raise CENTRAL.InvalidTrajectory(f"nonpositive areal radius at v={affine}")
        # A Runge-Kutta trial stage is not a point on the accepted numerical
        # trajectory, so evaluate the conserved null constraint below on the
        # accepted mesh and requested dense-output points instead.
        redshift_derivative = (
            radial_momentum * radial_momentum * local["A_t"] / local["A"] ** 3
            + angular_momentum * angular_momentum * local["R_t"] / areal_radius ** 3
        )
        if not np.isfinite(redshift_derivative) or redshift_derivative <= 0.0:
            raise CENTRAL.InvalidTrajectory(f"nonmonotone redshift at v={affine}: W'={redshift_derivative}")
        diagnostics["minimum_proper_age"] = min(diagnostics["minimum_proper_age"], local["proper_age"])
        diagnostics["minimum_R_r"] = min(diagnostics["minimum_R_r"], local["R_r"])
        diagnostics["minimum_A"] = min(diagnostics["minimum_A"], local["A"])
        diagnostics["minimum_scaled_density_8piG"] = min(
            diagnostics["minimum_scaled_density_8piG"], local["scaled_density_8piG"]
        )
        diagnostics["minimum_dz_dv"] = min(diagnostics["minimum_dz_dv"], redshift_derivative)
        diagnostics["minimum_radius"] = min(diagnostics["minimum_radius"], float(radius))
        return [
            -frequency,
            radial_momentum / local["A"] ** 2,
            angular_momentum / areal_radius ** 2,
            radial_momentum ** 2 * local["A_r"] / local["A"] ** 3
            # The angular contribution is d(R^2)/dr, so it retains R_r even
            # when the radial metric coefficient is A^2 rather than R_r^2.
            + angular_momentum ** 2 * local["R_r"] / areal_radius ** 3,
            radial_momentum ** 2 * local["A_t"] / local["A"] ** 3
            + angular_momentum ** 2 * local["R_t"] / areal_radius ** 3,
        ]

    events = None
    if target_redshifts is not None:
        final_frequency = 1.0 + target_redshifts[-1]

        def reaches_final_redshift(_affine, state):
            return state[4] - final_frequency

        reaches_final_redshift.terminal = True
        reaches_final_redshift.direction = 1.0
        integration_end = 100.0
        events = reaches_final_redshift
    else:
        integration_end = final_affine

    solution = solve_ivp(
        rhs,
        (0.0, integration_end),
        initial,
        method="DOP853",
        rtol=rtol,
        atol=atol,
        dense_output=True,
        events=events,
        max_step=np.inf,
    )
    if not solution.success:
        raise CENTRAL.InvalidTrajectory(f"off-axis integrator failed: {solution.message}")
    if target_redshifts is None:
        if solution.status != 0:
            raise CENTRAL.InvalidTrajectory("fixed-affine neighbor did not reach its endpoint")
        affine_end = final_affine
    else:
        if solution.status != 1 or not solution.t_events or solution.t_events[0].size != 1:
            raise CENTRAL.InvalidTrajectory("final redshift was not reached before the affine integration bound")
        affine_end = float(solution.t_events[0][0])
    if np.any(np.diff(solution.y[4]) <= 0.0):
        raise CENTRAL.InvalidTrajectory("accepted affine mesh has nonmonotone redshift")

    for column in range(solution.y.shape[1]):
        state = solution.y[:, column]
        local = provider(float(state[1]), float(state[0]), omega_m, nonuniform)
        diagnostics["max_normalized_null_constraint_residual"] = max(
            diagnostics["max_normalized_null_constraint_residual"],
            normalized_null_residual(state, local, angular_momentum),
        )
    # Include the exact dense-output endpoint for fixed-affine neighbors and
    # target-redshift rays, which can differ slightly from the final mesh row.
    endpoint_state = solution.sol(affine_end)
    endpoint_local = provider(float(endpoint_state[1]), float(endpoint_state[0]), omega_m, nonuniform)
    diagnostics["max_normalized_null_constraint_residual"] = max(
        diagnostics["max_normalized_null_constraint_residual"],
        normalized_null_residual(endpoint_state, endpoint_local, angular_momentum),
    )
    return {
        "solution": solution,
        "affine_end": float(affine_end),
        "target_redshifts": target_redshifts,
        "angle_radians": angle_radians,
        "angular_momentum": angular_momentum,
        "state_provider": provider,
        "diagnostics": diagnostics,
        "steps": int(solution.t.size),
        "rhs_evaluations": int(solution.nfev),
    }


def affine_at_redshift(ray, target_redshift):
    if target_redshift == ray["target_redshifts"][-1]:
        return ray["affine_end"]
    return brentq(
        lambda affine: float(ray["solution"].sol(affine)[4] - (1.0 + target_redshift)),
        0.0,
        ray["affine_end"],
        xtol=2e-14,
        rtol=8.881784197001252e-16,
    )


def screen_factors(base_ray, plus_ray, minus_ray, affine, angle_radians, half_step, omega_m, nonuniform, state_provider=None):
    base_state = base_ray["solution"].sol(affine)
    plus_state = plus_ray["solution"].sol(affine)
    minus_state = minus_ray["solution"].sol(affine)
    provider = state_provider or base_ray.get("state_provider", offaxis_radial_state)
    for ray, state in ((base_ray, base_state), (plus_ray, plus_state), (minus_ray, minus_state)):
        local_state = provider(float(state[1]), float(state[0]), omega_m, nonuniform)
        residual = normalized_null_residual(state, local_state, ray["angular_momentum"])
        ray["diagnostics"]["max_normalized_null_constraint_residual"] = max(
            ray["diagnostics"]["max_normalized_null_constraint_residual"], residual
        )
    coordinate_time, radius, phi, radial_momentum, frequency = base_state
    local = provider(float(radius), float(coordinate_time), omega_m, nonuniform)
    radial_derivative = local["A"]
    areal_radius = local["areal_radius"]
    delta_r_dalpha = float((plus_state[1] - minus_state[1]) / (2.0 * half_step))
    delta_phi_dalpha = float((plus_state[2] - minus_state[2]) / (2.0 * half_step))
    local_radial_separation = radial_derivative * delta_r_dalpha
    local_azimuthal_separation = areal_radius * delta_phi_dalpha
    direction_radial = radial_momentum / (radial_derivative * frequency)
    direction_azimuthal = base_ray["angular_momentum"] / (areal_radius * frequency)
    meridional = (
        -direction_azimuthal * local_radial_separation
        + direction_radial * local_azimuthal_separation
    )
    polar_rotation = areal_radius * np.sin(phi) / np.sin(angle_radians)
    if not np.isfinite(meridional) or not np.isfinite(polar_rotation):
        raise CENTRAL.InvalidTrajectory("nonfinite optical screen factor")
    if affine > 0.0 and (meridional <= 0.0 or polar_rotation <= 0.0):
        raise CENTRAL.InvalidTrajectory(
            f"post-launch nonpositive optical factor at v={affine}: meridional={meridional}, rotated={polar_rotation}"
        )
    if meridional * polar_rotation <= 0.0:
        raise CENTRAL.InvalidTrajectory("screen-factor product is not positive")
    angular_distance = float(np.sqrt(meridional * polar_rotation))
    return {
        "meridional_screen_factor": float(meridional),
        "rotated_plane_screen_factor": float(polar_rotation),
        "D_A": angular_distance,
    }


def evaluate_angle_grid(displacement, angle_degrees, omega_m, nonuniform, target_redshifts=TARGET_REDSHIFTS, state_provider=None):
    angle = np.deg2rad(angle_degrees)
    base = integrate_offaxis_ray(
        displacement,
        angle,
        omega_m,
        nonuniform,
        **TOLERANCE,
        target_redshifts=target_redshifts,
        state_provider=state_provider,
    )
    adjacent = {}
    for half_step in ANGULAR_HALF_STEPS:
        adjacent[half_step] = [
            integrate_offaxis_ray(
                displacement,
                angle + sign * half_step,
                omega_m,
                nonuniform,
                **TOLERANCE,
                final_affine=base["affine_end"],
                state_provider=state_provider,
            )
            for sign in (-1.0, 1.0)
        ]

    # Check the optical factors along each sampled post-launch ray, not only at
    # the four requested redshifts, so a resolved caustic blocks the run.
    sample_affines = np.linspace(base["affine_end"] / 32.0, base["affine_end"], 32)
    for half_step in ANGULAR_HALF_STEPS:
        minus_ray, plus_ray = adjacent[half_step]
        for affine in sample_affines:
            screen_factors(base, plus_ray, minus_ray, float(affine), angle, half_step, omega_m, nonuniform, state_provider)

    distance_rows = []
    max_null_residual = base["diagnostics"]["max_normalized_null_constraint_residual"]
    for half_step in ANGULAR_HALF_STEPS:
        for ray in adjacent[half_step]:
            max_null_residual = max(
                max_null_residual,
                ray["diagnostics"]["max_normalized_null_constraint_residual"],
            )
    for target_redshift in target_redshifts:
        affine = affine_at_redshift(base, float(target_redshift))
        base_state = base["solution"].sol(affine)
        distance_by_step = {}
        for half_step in ANGULAR_HALF_STEPS:
            minus_ray, plus_ray = adjacent[half_step]
            factors = screen_factors(base, plus_ray, minus_ray, affine, angle, half_step, omega_m, nonuniform, state_provider)
            distance_by_step[f"{half_step:.1e}"] = {
                **factors,
                "D_L": float(base_state[4] ** 2 * factors["D_A"]),
            }
        coarse = distance_by_step[f"{ANGULAR_HALF_STEPS[0]:.1e}"]["D_A"]
        refined = distance_by_step[f"{ANGULAR_HALF_STEPS[1]:.1e}"]["D_A"]
        distance_rows.append({
            "target_z": float(target_redshift),
            "actual_z": float(base_state[4] - 1.0),
            "affine_v": float(affine),
            "r": float(base_state[1]),
            "phi": float(base_state[2]),
            "D_A_by_angular_half_step": distance_by_step,
            "relative_refinement_change_D_A": float(abs(coarse - refined) / abs(refined)),
        })
    return {
        "observer_offset_c_over_H0": float(displacement),
        "alpha_degrees_from_outward_radial": float(angle_degrees),
        "omega_m": float(omega_m),
        "model": "nonuniform_fixture" if nonuniform else "homogeneous",
        "distance_rows": distance_rows,
        "max_normalized_null_constraint_residual": float(max_null_residual),
        "integration_steps": base["steps"],
        "rhs_evaluations_including_neighbors": base["rhs_evaluations"] + sum(
            ray["rhs_evaluations"] for pair in adjacent.values() for ray in pair
        ),
    }


def run_protocol():
    flat_reference = np.array([CENTRAL.flrw_distance(0.3, z) for z in TARGET_REDSHIFTS], dtype=float)
    runs = {"homogeneous": {}, "nonuniform_fixture": {}}
    max_homogeneous_error = 0.0
    max_refinement_error = 0.0
    max_null_residual = 0.0
    axial_limit_comparisons = {}

    for model_name, nonuniform in (("homogeneous", False), ("nonuniform_fixture", True)):
        model_results = {}
        for displacement in OBSERVER_OFFSETS:
            offset_results = []
            for angle_degrees in ANGLES_DEGREES:
                result = evaluate_angle_grid(displacement, angle_degrees, 0.3, nonuniform)
                offset_results.append(result)
                max_null_residual = max(max_null_residual, result["max_normalized_null_constraint_residual"])
                for row in result["distance_rows"]:
                    by_step = row["D_A_by_angular_half_step"]
                    max_refinement_error = max(max_refinement_error, row["relative_refinement_change_D_A"])
                    if not nonuniform:
                        for item in by_step.values():
                            max_homogeneous_error = float(max(
                                max_homogeneous_error,
                                abs(item["D_L"] - flat_reference[TARGET_REDSHIFTS.tolist().index(row["target_z"])]) /
                                abs(flat_reference[TARGET_REDSHIFTS.tolist().index(row["target_z"])]),
                            ))
            model_results[f"{displacement:g}"] = offset_results
        runs[model_name] = model_results

    for model_name, nonuniform in (("homogeneous", False), ("nonuniform_fixture", True)):
        for displacement in OBSERVER_OFFSETS:
            angles = runs[model_name][f"{displacement:g}"]
            for near_degrees, direction in ((2.0, 1), (178.0, -1)):
                near = next(result for result in angles if result["alpha_degrees_from_outward_radial"] == near_degrees)
                axial = AXIAL.integrate_axial_ray(
                    displacement,
                    direction,
                    0.3,
                    nonuniform,
                    **AXIAL.TOLERANCES["tight"],
                    target_redshifts=TARGET_REDSHIFTS,
                )
                comparisons = []
                for row, axial_row in zip(near["distance_rows"], axial["distances"]):
                    near_distance = row["D_A_by_angular_half_step"][f"{ANGULAR_HALF_STEPS[-1]:.1e}"]["D_L"]
                    axial_distance = axial_row["D_L"]
                    comparisons.append({
                        "z": row["target_z"],
                        "near_angle_D_L": near_distance,
                        "axial_limit_D_L": axial_distance,
                        "relative_difference": float((near_distance - axial_distance) / axial_distance),
                    })
                axial_limit_comparisons[f"{model_name}/d={displacement:g}/alpha={near_degrees:g}"] = comparisons

    protocol_checks = {
        "homogeneous_distance_error_below_2e-5": max_homogeneous_error < HOMOGENEOUS_DISTANCE_LIMIT,
        "angular_step_refinement_below_2e-5": max_refinement_error < ANGULAR_REFINEMENT_LIMIT,
        "maximum_normalized_null_residual_below_1e-7": max_null_residual < NULL_CONSTRAINT_LIMIT,
    }
    if not all(protocol_checks.values()):
        raise AssertionError(f"P-0020 numerical gate failed: {protocol_checks}")
    return {
        "schema": "asap-offaxis-lambda-ltb/1",
        "scope": "synthetic off-axis light-cone and optical-distance calculation in the P-0016 fixture; no observational fit",
        "units": "c=H0=1; distances and radii in Hubble-distance units; t and affine v in Hubble-time units",
        "equations": {
            "metric": "-dt^2 + R_r^2 dr^2 + R^2 dphi^2 (E=0, equatorial plane)",
            "affine_state": [
                "t'=-W",
                "r'=P/R_r^2",
                "phi'=J/R^2",
                "P'=P^2*R_rr/R_r^3 + J^2*R_r/R^3",
                "W'=P^2*R_tr/R_r^3 + J^2*R_t/R^3",
            ],
            "initial_conditions": "phi=0, W=1, P=R_r*cos(alpha), J=R*sin(alpha)",
            "R_rr": "-(2*t_B_prime+r*t_B_second)*a_dot + r*t_B_prime^2*a_ddot",
            "screen_factors": [
                "meridional: project (R_r*d(r)/d(alpha), R*d(phi)/d(alpha)) perpendicular to local spatial ray",
                "rotated plane: R*sin(phi)/sin(alpha)",
                "D_A=sqrt(meridional*rotated_plane) when both are positive",
            ],
            "luminosity_distance": "D_L=(1+z)^2*D_A",
        },
        "bang_time_profiles": {"homogeneous": "t_B(r)=0", "nonuniform_fixture": CENTRAL.T_B_NONUNIFORM},
        "observer_offsets_c_over_H0": list(OBSERVER_OFFSETS),
        "alpha_degrees_from_outward_radial": list(ANGLES_DEGREES),
        "target_redshifts": TARGET_REDSHIFTS.tolist(),
        "angular_half_steps_radians": list(ANGULAR_HALF_STEPS),
        "solver_tolerance": TOLERANCE,
        "independent_flat_FLRW_distances": flat_reference.tolist(),
        "max_errors": {
            "homogeneous_distance_error": max_homogeneous_error,
            "angular_step_refinement": max_refinement_error,
            "normalized_null_constraint_residual": max_null_residual,
        },
        "protocol_checks": protocol_checks,
        "near_axial_comparisons": axial_limit_comparisons,
        "runs": runs,
        "limits": [
            "Angular distances are conditional predictions for one fixed prescribed model, not an inferred dipole or observer position.",
            "The nonuniform bang-time profile is a decaying-mode computational fixture, not a cosmology viability claim.",
            "The optical screen calculation uses finite angular differences and a rotational Jacobi factor; it does not include survey selection, covariance, or light propagation beyond the LTB dust-plus-Lambda model.",
        ],
    }


def self_test():
    checks = 0
    radius = 0.35
    time = CENTRAL.age_at_scale_factor_one(0.3) - 0.1
    state = offaxis_radial_state(radius, time, 0.3, True)
    delta = 1e-5
    left = CENTRAL.radial_state(radius - delta, time, 0.3, True)["R_r"]
    right = CENTRAL.radial_state(radius + delta, time, 0.3, True)["R_r"]
    numerical_second = (right - left) / (2.0 * delta)
    assert abs(numerical_second - state["R_rr"]) < 1e-8
    checks += 1

    targets = np.array([0.1, 0.5], dtype=float)
    homogeneous = evaluate_angle_grid(0.1, 60.0, 0.3, False, targets)
    for row in homogeneous["distance_rows"]:
        distance = row["D_A_by_angular_half_step"][f"{ANGULAR_HALF_STEPS[-1]:.1e}"]["D_L"]
        assert abs(distance - CENTRAL.flrw_distance(0.3, row["target_z"])) / distance < HOMOGENEOUS_DISTANCE_LIMIT
    assert homogeneous["max_normalized_null_constraint_residual"] < NULL_CONSTRAINT_LIMIT
    checks += 2

    nonuniform = evaluate_angle_grid(0.1, 90.0, 0.3, True, targets)
    assert all(
        row["D_A_by_angular_half_step"][f"{half_step:.1e}"]["D_A"] > 0.0
        for row in nonuniform["distance_rows"]
        for half_step in ANGULAR_HALF_STEPS
    )
    assert nonuniform["max_normalized_null_constraint_residual"] < NULL_CONSTRAINT_LIMIT
    checks += 2

    for alpha, direction in ((2.0, 1), (178.0, -1)):
        near = evaluate_angle_grid(0.1, alpha, 0.3, False, np.array([0.1], dtype=float))
        axial = AXIAL.integrate_axial_ray(
            0.1,
            direction,
            0.3,
            False,
            **AXIAL.TOLERANCES["tight"],
            target_redshifts=np.array([0.1], dtype=float),
        )
        offaxis_distance = near["distance_rows"][0]["D_A_by_angular_half_step"][f"{ANGULAR_HALF_STEPS[-1]:.1e}"]["D_L"]
        assert abs(offaxis_distance - axial["distances"][0]["D_L"]) / axial["distances"][0]["D_L"] < HOMOGENEOUS_DISTANCE_LIMIT
        checks += 1

    return {
        "self_test": "passed",
        "synthetic_assertions": checks,
        "full_protocol_scored": False,
        "scope": "R_rr derivative, homogeneous angular distance, null constraint, positive optical screens, and near-axial homogeneous limits",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic solver checks only")
    arguments = parser.parse_args()
    result = self_test() if arguments.self_test else run_protocol()
    print(json.dumps(result, indent=2, allow_nan=False))
