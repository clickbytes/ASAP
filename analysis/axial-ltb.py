#!/usr/bin/env python3
"""Axial light-cone and optical-distance checks for a displaced LTB observer.

This is a conditional synthetic calculation using the P-0016 parabolic
LambdaLTB fixture. It does not fit an observer displacement or use observations.
"""

import argparse
import importlib.util
import json
import os
import sys
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def load_central_module():
    module_path = Path(__file__).with_name("central-ltb.py")
    spec = importlib.util.spec_from_file_location("asap_central_ltb", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared central LTB implementation from {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


CENTRAL = load_central_module()
TARGET_REDSHIFTS = CENTRAL.TARGET_REDSHIFTS.copy()
TOLERANCES = CENTRAL.TOLERANCES
OBSERVER_OFFSETS = (0.0, 0.1, 0.25, 0.5)
PROTOCOL_LIMIT = 1e-6


def integrate_axial_ray(
    displacement,
    direction,
    omega_m,
    nonuniform,
    rtol,
    atol,
    target_redshifts=TARGET_REDSHIFTS,
):
    """Integrate one signed axial ray in affine parameter v.

    ``direction=+1`` moves toward increasing x (outward from the center for
    x>=0); ``direction=-1`` moves toward decreasing x and may pass through
    x=0. Shell functions use r=abs(x), so the second half of a crossing ray
    continues with the same even radial state.
    """
    displacement = float(displacement)
    if not np.isfinite(displacement) or displacement < 0.0:
        raise ValueError("observer displacement must be finite and nonnegative")
    if direction not in (-1, 1):
        raise ValueError("axial direction must be -1 or +1")
    target_redshifts = np.asarray(target_redshifts, dtype=float)
    if target_redshifts.ndim != 1 or target_redshifts.size == 0:
        raise ValueError("target_redshifts must be a nonempty one-dimensional array")
    if np.any(~np.isfinite(target_redshifts)) or np.any(target_redshifts <= 0.0):
        raise ValueError("target redshifts must be finite and positive")
    if np.any(np.diff(target_redshifts) <= 0.0):
        raise ValueError("target redshifts must be strictly increasing")

    t0 = CENTRAL.age_at_scale_factor_one(omega_m)
    diagnostics = {
        "minimum_proper_age": np.inf,
        "minimum_R_r": np.inf,
        "minimum_scaled_density_8piG": np.inf,
        "minimum_dz_dv": np.inf,
        "minimum_post_origin_D_A": np.inf,
    }

    def rhs(affine, state):
        coordinate_time, x, redshift, distance, distance_prime = state
        radius = abs(float(x))
        local = CENTRAL.radial_state(radius, float(coordinate_time), omega_m, nonuniform)
        redshift_weight = 1.0 + redshift
        dz_dv = (local["R_tr"] / local["R_r"]) * redshift_weight**2
        if not np.isfinite(dz_dv) or dz_dv <= 0.0:
            raise CENTRAL.InvalidTrajectory(f"nonpositive affine redshift derivative at v={affine}: {dz_dv}")
        diagnostics["minimum_proper_age"] = min(diagnostics["minimum_proper_age"], local["proper_age"])
        diagnostics["minimum_R_r"] = min(diagnostics["minimum_R_r"], local["R_r"])
        diagnostics["minimum_scaled_density_8piG"] = min(
            diagnostics["minimum_scaled_density_8piG"], local["scaled_density_8piG"]
        )
        diagnostics["minimum_dz_dv"] = min(diagnostics["minimum_dz_dv"], dz_dv)
        if affine > 0.0 and distance > 0.0:
            diagnostics["minimum_post_origin_D_A"] = min(
                diagnostics["minimum_post_origin_D_A"], distance
            )
        # CENTRAL.radial_state returns 8*pi*G*rho. The Sachs focusing
        # coefficient is 4*pi*G*rho = (8*pi*G*rho)/2; Lambda has no null
        # Ricci-focusing term.
        distance_second = -0.5 * local["scaled_density_8piG"] * redshift_weight**2 * distance
        return [
            -redshift_weight,
            direction * redshift_weight / local["R_r"],
            dz_dv,
            distance_prime,
            distance_second,
        ]

    def reaches_final_redshift(_affine, state):
        return state[2] - target_redshifts[-1]

    reaches_final_redshift.terminal = True
    reaches_final_redshift.direction = 1.0

    def post_origin_caustic(_affine, state):
        return state[3]

    post_origin_caustic.terminal = True
    post_origin_caustic.direction = -1.0

    solution = solve_ivp(
        rhs,
        (0.0, 100.0),
        (t0, displacement, 0.0, 0.0, 1.0),
        method="DOP853",
        rtol=rtol,
        atol=atol,
        dense_output=True,
        events=(reaches_final_redshift, post_origin_caustic),
        max_step=np.inf,
    )
    if not solution.success:
        raise CENTRAL.InvalidTrajectory(f"axial integrator failed: {solution.message}")
    if solution.t_events[1].size:
        raise CENTRAL.InvalidTrajectory("post-origin angular distance reached zero before the final redshift")
    if solution.status != 1 or solution.t_events[0].size != 1:
        raise CENTRAL.InvalidTrajectory("final redshift was not reached before the affine integration bound")
    if np.any(np.diff(solution.y[2]) <= 0.0):
        raise CENTRAL.InvalidTrajectory("accepted affine integration mesh has nonmonotone redshift")

    affine_end = float(solution.t_events[0][0])
    end_x = float(solution.sol(affine_end)[1])
    crossed_center = bool(direction < 0 and displacement > 0.0 and end_x < 0.0)
    crossing_redshift = None
    if crossed_center:
        crossing_affine = brentq(
            lambda value: float(solution.sol(value)[1]),
            0.0,
            affine_end,
            xtol=2e-14,
            rtol=8.881784197001252e-16,
        )
        crossing_redshift = float(solution.sol(crossing_affine)[2])

    distances = []
    for index, target in enumerate(target_redshifts):
        # The terminal-event root is the authoritative endpoint for the last
        # target. Re-bracketing it against dense output can fail at the final
        # ulp because the event state and interpolation are rounded separately.
        if index == target_redshifts.size - 1:
            affine = affine_end
        else:
            affine = brentq(
                lambda value: float(solution.sol(value)[2] - target),
                0.0,
                affine_end,
                xtol=2e-14,
                rtol=8.881784197001252e-16,
            )
        coordinate_time, x, actual_redshift, angular_distance, _ = solution.sol(affine)
        local = CENTRAL.radial_state(abs(float(x)), float(coordinate_time), omega_m, nonuniform)
        if not np.isfinite(angular_distance) or angular_distance <= 0.0:
            raise CENTRAL.InvalidTrajectory("nonpositive post-origin angular distance at a requested redshift")
        if not np.isfinite(actual_redshift) or actual_redshift <= 0.0:
            raise CENTRAL.InvalidTrajectory("nonpositive redshift at a requested endpoint")
        distances.append({
            "z": float(target),
            "actual_z": float(actual_redshift),
            "affine_v": float(affine),
            "x": float(x),
            "r": abs(float(x)),
            "t": float(coordinate_time),
            "proper_age": float(local["proper_age"]),
            "D_A": float(angular_distance),
            "D_L": float((1.0 + actual_redshift) ** 2 * angular_distance),
            "crossed_center_by_target": bool(direction < 0 and displacement > 0.0 and x < 0.0),
        })
    return {
        "observer_x": displacement,
        "direction": "outward" if direction > 0 else "inward",
        "omega_m": float(omega_m),
        "nonuniform_bang_time": bool(nonuniform),
        "rtol": float(rtol),
        "atol": float(atol),
        "distances": distances,
        "crossed_center_by_final_redshift": crossed_center,
        "center_crossing_redshift": crossing_redshift,
        "diagnostics": diagnostics,
        "integration_steps": int(solution.t.size),
        "rhs_evaluations": int(solution.nfev),
    }


def distance_vector(integration):
    return np.array([row["D_L"] for row in integration["distances"]], dtype=float)


def max_relative_error(left, right):
    return float(CENTRAL.maximum_relative_error(np.asarray(left, dtype=float), np.asarray(right, dtype=float)))


def run_protocol():
    target_redshifts = TARGET_REDSHIFTS.copy()
    flat_reference = np.array([
        CENTRAL.flrw_distance(0.3, redshift) for redshift in target_redshifts
    ])
    all_runs = {}
    homogeneous_max_error = 0.0
    central_p0016_max_error = 0.0
    refinement_max_error = 0.0
    axial_contrasts = {}

    for model_name, nonuniform in (("homogeneous", False), ("nonuniform_fixture", True)):
        model_results = {}
        for displacement in OBSERVER_OFFSETS:
            offset_key = f"{displacement:g}"
            directions = {}
            for direction_name, direction_sign in (("outward", 1), ("inward", -1)):
                runs = {}
                for tolerance_name, tolerance in TOLERANCES.items():
                    result = integrate_axial_ray(
                        displacement,
                        direction_sign,
                        0.3,
                        nonuniform,
                        **tolerance,
                        target_redshifts=target_redshifts,
                    )
                    runs[tolerance_name] = result
                standard = distance_vector(runs["standard"])
                tight = distance_vector(runs["tight"])
                refinement_error = max_relative_error(standard, tight)
                refinement_max_error = max(refinement_max_error, refinement_error)
                if not nonuniform:
                    homogeneous_max_error = max(
                        homogeneous_max_error,
                        max_relative_error(standard, flat_reference),
                        max_relative_error(tight, flat_reference),
                    )
                directions[direction_name] = {
                    "tolerance_runs": runs,
                    "max_relative_change_on_refinement": refinement_error,
                }

            for tolerance_name in TOLERANCES:
                outward = distance_vector(directions["outward"]["tolerance_runs"][tolerance_name])
                inward = distance_vector(directions["inward"]["tolerance_runs"][tolerance_name])
                axial_contrasts[f"{model_name}/d={offset_key}/{tolerance_name}"] = (
                    (outward - inward) / (0.5 * (outward + inward))
                ).tolist()
            model_results[offset_key] = {
                "observer_offset_c_over_H0": displacement,
                "directions": directions,
            }
        all_runs[model_name] = model_results

    for tolerance_name, tolerance in TOLERANCES.items():
        central_reference = CENTRAL.integrate_central_ray(
            0.3,
            True,
            **tolerance,
            target_redshifts=target_redshifts,
        )
        central_distances = CENTRAL.distance_vector(central_reference)
        central_directions = all_runs["nonuniform_fixture"]["0"]["directions"]
        for direction in central_directions.values():
            axial_central = direction["tolerance_runs"][tolerance_name]
            central_p0016_max_error = max(
                central_p0016_max_error,
                max_relative_error(distance_vector(axial_central), central_distances),
            )

    protocol_checks = {
        "homogeneous_all_axes_match_flat_FLRW_below_1e-6": homogeneous_max_error < PROTOCOL_LIMIT,
        "nonuniform_d0_matches_central_P0016_below_1e-6": central_p0016_max_error < PROTOCOL_LIMIT,
        "all_standard_tight_refinements_below_1e-6": refinement_max_error < PROTOCOL_LIMIT,
    }
    if not all(protocol_checks.values()):
        raise AssertionError(f"P-0018 numerical gate failed: {protocol_checks}")

    return {
        "schema": "asap-axial-lambda-ltb/1",
        "scope": "synthetic axial distances for a displaced observer in the P-0016 parabolic dust-plus-Lambda fixture",
        "units": "c=H0=1; x, r, D_A and D_L in Hubble-distance units; t and affine v in Hubble-time units",
        "equations": {
            "signed_shell_radius": "r=abs(x)",
            "observer": "x=d, t=T0, z=0, D_A=0, dD_A/dv=1",
            "axial_null_ray": ["dt/dv=-(1+z)", "dx/dv=±(1+z)/R_r"],
            "redshift": "dz/dv=(R_tr/R_r)*(1+z)^2",
            "optical_equation": "d2D_A/dv2=-(4*pi*G*rho)*(1+z)^2*D_A; axial shear=0 by rotational symmetry around the ray",
            "density_mapping": "central_ltb.radial_state()['scaled_density_8piG']=8*pi*G*rho",
            "luminosity_distance": "D_L=(1+z)^2*D_A",
        },
        "omega_m": 0.3,
        "omega_lambda": 0.7,
        "bang_time_profiles": {"homogeneous": "t_B(r)=0", "nonuniform_fixture": CENTRAL.T_B_NONUNIFORM},
        "observer_offsets_c_over_H0": list(OBSERVER_OFFSETS),
        "target_redshifts": target_redshifts.tolist(),
        "tolerances": TOLERANCES,
        "independent_flat_FLRW_distances": flat_reference.tolist(),
        "max_relative_errors": {
            "homogeneous_vs_flat_FLRW": homogeneous_max_error,
            "d0_nonuniform_vs_central_P0016": central_p0016_max_error,
            "standard_vs_tight_refinement": refinement_max_error,
        },
        "protocol_checks": protocol_checks,
        "axial_signed_contrast_outward_minus_inward_over_mean": axial_contrasts,
        "runs": all_runs,
        "limits": [
            "A two-axis contrast is not a fitted dipole, observer-position estimate, or empirical result.",
            "General angular predictions require rays away from the symmetry axis and their own optical calculation.",
            "The nonuniform bang-time profile is a decaying-mode computational fixture, not a cosmological viability claim.",
        ],
    }


def self_test():
    checks = 0
    test_redshifts = np.array([0.1, 0.5], dtype=float)
    references = np.array([CENTRAL.flrw_distance(0.3, z) for z in test_redshifts])

    homogeneous = [
        integrate_axial_ray(0.25, direction, 0.3, False, **TOLERANCES["standard"],
                            target_redshifts=test_redshifts)
        for direction in (1, -1)
    ]
    for result in homogeneous:
        assert max_relative_error(distance_vector(result), references) < PROTOCOL_LIMIT
        checks += 1
    assert max_relative_error(distance_vector(homogeneous[0]), distance_vector(homogeneous[1])) < PROTOCOL_LIMIT
    checks += 1

    central_axial = [
        integrate_axial_ray(0.0, direction, 0.3, True, **TOLERANCES["standard"],
                            target_redshifts=test_redshifts)
        for direction in (1, -1)
    ]
    central_reference = CENTRAL.integrate_central_ray(
        0.3, True, **TOLERANCES["standard"], target_redshifts=test_redshifts
    )
    for result in central_axial:
        assert max_relative_error(distance_vector(result), CENTRAL.distance_vector(central_reference)) < PROTOCOL_LIMIT
        checks += 1
    assert max_relative_error(distance_vector(central_axial[0]), distance_vector(central_axial[1])) < PROTOCOL_LIMIT
    checks += 1

    inward_loose = integrate_axial_ray(
        0.25, -1, 0.3, True, **TOLERANCES["standard"], target_redshifts=test_redshifts
    )
    inward_tight = integrate_axial_ray(
        0.25, -1, 0.3, True, **TOLERANCES["tight"], target_redshifts=test_redshifts
    )
    assert inward_loose["distances"][-1]["crossed_center_by_target"]
    assert inward_loose["crossed_center_by_final_redshift"]
    assert inward_loose["center_crossing_redshift"] is not None
    checks += 1
    assert max_relative_error(distance_vector(inward_loose), distance_vector(inward_tight)) < PROTOCOL_LIMIT
    checks += 1
    assert all(row["D_A"] > 0.0 and row["D_L"] > 0.0 for row in inward_tight["distances"])
    assert inward_tight["diagnostics"]["minimum_proper_age"] > 0.0
    assert inward_tight["diagnostics"]["minimum_R_r"] > 0.0
    assert inward_tight["diagnostics"]["minimum_dz_dv"] > 0.0
    checks += 3

    return {
        "self_test": "passed",
        "synthetic_assertions": checks,
        "scope": "two-redshift homogeneous translation, central P-0016, axial symmetry, center crossing, and solver refinement checks only",
        "full_protocol_scored": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic/limit checks only")
    arguments = parser.parse_args()
    result = self_test() if arguments.self_test else run_protocol()
    print(json.dumps(result, indent=2, allow_nan=False))
