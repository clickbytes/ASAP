#!/usr/bin/env python3
"""P-0025 off-axis optical distances for the simultaneous-bang curvature fixture."""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from pathlib import Path
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
P0020_ARCHIVE = ROOT / "results" / "offaxis-ltb.json"
ANGULAR_HALF_STEP_KEY = "5.0e-05"
DERIVATIVE_HALF_STEP = 1e-4
DERIVATIVE_LIMIT = 1e-7


def load_helper(module_name: str, file_name: str):
    module_path = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load helper {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


CURVATURE = load_helper("asap_curvature_ltb_p0025", "curvature-ltb.py")
OFFAXIS = load_helper("asap_offaxis_ltb_p0025", "offaxis-ltb.py")
OMEGA_M = CURVATURE.OMEGA_M


def curvature_profile(radius: float, nonuniform: bool) -> tuple[float, float, float]:
    """Return k, k_r, k_rr for the frozen regular P-0023 curvature profile."""
    if not nonuniform:
        return 0.0, 0.0, 0.0
    exponential = np.exp(-radius * radius)
    curvature = 0.12 * radius * radius * exponential
    first = 0.24 * radius * (1.0 - radius * radius) * exponential
    second = 0.24 * (1.0 - 5.0 * radius * radius + 2.0 * radius**4) * exponential
    return curvature, first, second


def scale_derivative_state(proper_age: float, curvature: float) -> tuple[float, float, float, float, float]:
    """Return a, a_t, a_k, a_tk and a_kk at fixed proper age.

    For T(a,k)=integral_0^a dx/sqrt(Om/x+k+Ol*x^2), implicit differentiation
    gives T_a=1/a_t, T_aa=-Q_a/(2 Q^(3/2)), T_ak=-1/(2 Q^(3/2)), and
    T_kk=3/4 integral_0^a Q^(-5/2) dx. The final derivative is
    a_kk=-(T_aa*a_k^2+2*T_ak*a_k+T_kk)/T_a.
    """
    if not np.isfinite(proper_age) or proper_age <= 0.0:
        raise ValueError(f"Invalid proper age: {proper_age}")
    scale = CURVATURE.brentq(
        lambda value: CURVATURE.age_integral(value, curvature) - proper_age,
        0.0,
        2.0,
        xtol=5e-15,
    )
    q = OMEGA_M / scale + curvature + CURVATURE.OMEGA_LAMBDA * scale**2
    if not np.isfinite(q) or q <= 0.0:
        raise ValueError(f"Invalid Friedmann radicand Q={q} at a={scale}, k={curvature}")
    speed = np.sqrt(q)
    q_scale = -OMEGA_M / scale**2 + 2.0 * CURVATURE.OMEGA_LAMBDA * scale
    scale_k = 0.5 * speed * CURVATURE.age_integral(scale, curvature, power=1.5)
    speed_k = (1.0 + q_scale * scale_k) / (2.0 * speed)
    t_aa = -0.5 * q_scale / speed**3
    t_ak = -0.5 / speed**3
    t_kk = 0.75 * CURVATURE.age_integral(scale, curvature, power=2.5)
    scale_kk = -speed * (t_aa * scale_k**2 + 2.0 * t_ak * scale_k + t_kk)
    values = (scale, speed, scale_k, speed_k, scale_kk)
    if not all(np.isfinite(value) for value in values):
        raise ValueError(f"Nonfinite implicit scale derivatives at T={proper_age}, k={curvature}")
    return values


def offaxis_metric_state(radius: float, coordinate_time: float, omega_m: float, nonuniform: bool) -> dict[str, float]:
    """Explicit metric provider expected by the reusable P-0020 off-axis solver."""
    if not np.isfinite(omega_m) or abs(float(omega_m) - OMEGA_M) > 1e-14:
        raise ValueError(f"P-0025 provider is fixed at Omega_m={OMEGA_M}")
    if not np.isfinite(radius) or radius <= 0.0:
        raise ValueError(f"Invalid non-axial radius r={radius}")
    k, k_r, k_rr = curvature_profile(radius, nonuniform)
    scale, speed, scale_k, speed_k, scale_kk = scale_derivative_state(coordinate_time, k)
    one_plus_2E = 1.0 + radius * radius * k
    derivative_one_plus_2E = 2.0 * radius * k + radius * radius * k_r
    if not np.isfinite(one_plus_2E) or one_plus_2E <= 0.0:
        raise ValueError(f"Invalid 1+2E={one_plus_2E} at r={radius}")

    areal = radius * scale
    radial = scale + radius * scale_k * k_r
    radial_time = speed + radius * speed_k * k_r
    radial_second = 2.0 * scale_k * k_r + radius * (scale_kk * k_r**2 + scale_k * k_rr)
    if not np.isfinite(radial) or radial <= 0.0:
        raise ValueError(f"Invalid physical R_r={radial} at r={radius}, t={coordinate_time}")
    metric_a = radial / np.sqrt(one_plus_2E)
    metric_a_r = (
        radial_second / np.sqrt(one_plus_2E)
        - radial * derivative_one_plus_2E / (2.0 * one_plus_2E**1.5)
    )
    metric_a_t = radial_time / np.sqrt(one_plus_2E)
    density_8piG = 3.0 * OMEGA_M / (scale**2 * radial)
    values = (areal, radial, metric_a, metric_a_r, metric_a_t, density_8piG)
    if not all(np.isfinite(value) for value in values):
        raise ValueError(f"Nonfinite physical or metric state at r={radius}, t={coordinate_time}")
    if areal <= 0.0 or metric_a <= 0.0 or density_8piG < 0.0:
        raise ValueError(f"Invalid metric or density state at r={radius}, t={coordinate_time}")
    return {
        "proper_age": coordinate_time,
        "scale_factor": scale,
        "scale_factor_dot": speed,
        "areal_radius": areal,
        "R_r": radial,
        "R_t": radius * speed,
        "R_tr": radial_time,
        "scaled_density_8piG": density_8piG,
        "metric_factor_1_plus_2E": one_plus_2E,
        "A": metric_a,
        "A_r": metric_a_r,
        "A_t": metric_a_t,
    }


def verify_metric_derivatives() -> dict[str, Any]:
    errors = []
    records = []
    h = DERIVATIVE_HALF_STEP
    for time in (0.5, 0.8):
        for radius in (0.2, 0.7, 1.2):
            state = offaxis_metric_state(radius, time, OMEGA_M, True)
            numeric_a_r = (
                offaxis_metric_state(radius + h, time, OMEGA_M, True)["A"]
                - offaxis_metric_state(radius - h, time, OMEGA_M, True)["A"]
            ) / (2.0 * h)
            numeric_a_t = (
                offaxis_metric_state(radius, time + h, OMEGA_M, True)["A"]
                - offaxis_metric_state(radius, time - h, OMEGA_M, True)["A"]
            ) / (2.0 * h)
            radial_error = abs(state["A_r"] - numeric_a_r)
            time_error = abs(state["A_t"] - numeric_a_t)
            errors.extend((radial_error, time_error))
            records.append({
                "t": time,
                "r": radius,
                "absolute_A_r_discrepancy": float(radial_error),
                "absolute_A_t_discrepancy": float(time_error),
            })
    maximum = float(max(errors))
    if maximum >= DERIVATIVE_LIMIT:
        raise ValueError(f"P-0025 A derivative validation failed at max absolute error {maximum}")
    return {
        "half_step": h,
        "maximum_absolute_discrepancy": maximum,
        "records": records,
        "passed": True,
    }


def load_archive(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as stream:
        result = json.load(stream)
    if not isinstance(result, dict):
        raise ValueError(f"P-0020 archive is not an object: {path}")
    if result.get("schema") != "asap-offaxis-lambda-ltb/1":
        raise ValueError(f"P-0020 archive schema mismatch: {path}")
    return result


def run_protocol() -> dict[str, Any]:
    derivative_check = verify_metric_derivatives()
    p0020 = load_archive(P0020_ARCHIVE)
    flat = np.asarray([OFFAXIS.CENTRAL.flrw_distance(OMEGA_M, z) for z in OFFAXIS.TARGET_REDSHIFTS])
    runs: dict[str, dict[str, list[dict[str, Any]]]] = {"homogeneous": {}, "curvature_fixture": {}}
    maximum_homogeneous_error = 0.0
    maximum_refinement = 0.0
    maximum_null_residual = 0.0
    maximum_p0020_relative_difference: dict[str, float] = {}

    for model_key, nonuniform in (("homogeneous", False), ("curvature_fixture", True)):
        for displacement in OFFAXIS.OBSERVER_OFFSETS:
            offset_rows = []
            for angle in OFFAXIS.ANGLES_DEGREES:
                result = OFFAXIS.evaluate_angle_grid(
                    displacement,
                    angle,
                    OMEGA_M,
                    nonuniform,
                    state_provider=offaxis_metric_state,
                )
                matched = next(
                    row for row in p0020["runs"]["nonuniform_fixture" if nonuniform else "homogeneous"][f"{displacement:g}"]
                    if float(row["alpha_degrees_from_outward_radial"]) == float(angle)
                )
                max_comparison = 0.0
                for distance_row, p0020_row in zip(result["distance_rows"], matched["distance_rows"]):
                    p0020_distance = p0020_row["D_A_by_angular_half_step"][ANGULAR_HALF_STEP_KEY]["D_L"]
                    curvature_distance = distance_row["D_A_by_angular_half_step"][ANGULAR_HALF_STEP_KEY]["D_L"]
                    relative = curvature_distance / p0020_distance - 1.0
                    distance_row["p0020_bang_time_fixture_D_L"] = float(p0020_distance)
                    distance_row["relative_difference_from_p0020_bang_time_fixture"] = float(relative)
                    max_comparison = max(max_comparison, abs(relative))
                    if not nonuniform:
                        reference = flat[OFFAXIS.TARGET_REDSHIFTS.tolist().index(distance_row["target_z"])]
                        maximum_homogeneous_error = float(max(
                            maximum_homogeneous_error, abs(curvature_distance - reference) / abs(reference)
                        ))
                    maximum_refinement = max(maximum_refinement, distance_row["relative_refinement_change_D_A"])
                maximum_p0020_relative_difference[f"{model_key}/d={displacement:g}/alpha={angle:g}"] = max_comparison
                maximum_null_residual = max(maximum_null_residual, result["max_normalized_null_constraint_residual"])
                offset_rows.append(result)
            runs[model_key][f"{displacement:g}"] = offset_rows

    checks = {
        "maximum_A_derivative_error_below_1e-7": derivative_check["maximum_absolute_discrepancy"] < DERIVATIVE_LIMIT,
        "homogeneous_distance_error_below_2e-5": maximum_homogeneous_error < OFFAXIS.HOMOGENEOUS_DISTANCE_LIMIT,
        "angular_refinement_below_2e-5": maximum_refinement < OFFAXIS.ANGULAR_REFINEMENT_LIMIT,
        "normalized_null_residual_below_1e-7": maximum_null_residual < OFFAXIS.NULL_CONSTRAINT_LIMIT,
    }
    if not all(checks.values()):
        raise AssertionError(f"P-0025 protocol gate failed: {checks}")
    return {
        "schema": "asap-curvature-offaxis/1",
        "protocol": "P-0025",
        "scope": "synthetic off-axis distances for the P-0023 simultaneous-bang curvature fixture; no observational fit",
        "units": "c=H0=1; distances and radii in Hubble-distance units; coordinate time and affine parameter in Hubble-time units",
        "metric": "-dt^2 + A^2 dr^2 + R^2 dphi^2, A=R_r/sqrt(1+2E)",
        "equations": {
            "affine_state": [
                "t'=-W",
                "r'=P/A^2",
                "phi'=J/R^2",
                "P'=P^2*A_r/A^3 + J^2*R_r/R^3",
                "W'=P^2*A_t/A^3 + J^2*R_t/R^3",
            ],
            "null_constraint": "W^2=P^2/A^2+J^2/R^2",
            "density": "8*pi*G*rho=3*Omega_m/(a^2*R_r); R_r is retained in density",
            "screen": "meridional local radial separation uses A*delta_r; rotated screen uses R*sin(phi)/sin(alpha)",
            "angular_geodesic_term": "P' retains R_r in J^2*R_r/R^3 because this term comes from one half of partial_r(g_phi_phi)=partial_r(R^2); A replaces the radial metric coefficient and its derivatives",
        },
        "derivative_validation": derivative_check,
        "limits": {
            "homogeneous_relative_distance_error": maximum_homogeneous_error,
            "angular_refinement_relative_change": maximum_refinement,
            "normalized_null_constraint_residual": maximum_null_residual,
            "maximum_relative_difference_from_p0020_by_model_offset_angle": maximum_p0020_relative_difference,
        },
        "protocol_checks": checks,
        "observer_offsets_c_over_H0": list(OFFAXIS.OBSERVER_OFFSETS),
        "alpha_degrees_from_outward_radial": list(OFFAXIS.ANGLES_DEGREES),
        "target_redshifts": OFFAXIS.TARGET_REDSHIFTS.tolist(),
        "runs": runs,
        "limits_text": [
            "The P-0023 curvature profile is a numerical fixture, not an empirically viable cosmology claim.",
            "Matched differences from P-0020 compare two prescribed synthetic profiles at the same d, alpha and z.",
            "An observational test requires independently constrained profiles and a preregistered distance likelihood.",
        ],
    }


def self_test() -> dict[str, Any]:
    derivative_check = verify_metric_derivatives()
    targets = np.array([0.1, 0.5], dtype=float)
    homogeneous = OFFAXIS.evaluate_angle_grid(
        0.1, 60.0, OMEGA_M, False, targets, state_provider=offaxis_metric_state
    )
    homogeneous_errors = []
    for row in homogeneous["distance_rows"]:
        distance = row["D_A_by_angular_half_step"][ANGULAR_HALF_STEP_KEY]["D_L"]
        reference = OFFAXIS.CENTRAL.flrw_distance(OMEGA_M, row["target_z"])
        homogeneous_errors.append(abs(distance - reference) / reference)
    if max(homogeneous_errors) >= OFFAXIS.HOMOGENEOUS_DISTANCE_LIMIT:
        raise AssertionError(f"curvature-provider homogeneous self-test failed: {homogeneous_errors}")
    if homogeneous["max_normalized_null_constraint_residual"] >= OFFAXIS.NULL_CONSTRAINT_LIMIT:
        raise AssertionError("homogeneous curvature-provider null constraint failed")
    nonuniform = OFFAXIS.evaluate_angle_grid(
        0.1, 90.0, OMEGA_M, True, targets, state_provider=offaxis_metric_state
    )
    if nonuniform["max_normalized_null_constraint_residual"] >= OFFAXIS.NULL_CONSTRAINT_LIMIT:
        raise AssertionError("nonuniform curvature-provider null constraint failed")
    if any(row["D_A_by_angular_half_step"][ANGULAR_HALF_STEP_KEY]["D_A"] <= 0.0
           for row in nonuniform["distance_rows"]):
        raise AssertionError("nonuniform curvature-provider optical screen became nonpositive")
    return {
        "self_test": "passed",
        "synthetic_assertions": 5,
        "maximum_A_derivative_discrepancy": derivative_check["maximum_absolute_discrepancy"],
        "homogeneous_relative_distance_error": max(homogeneous_errors),
        "curvature_fixture_maximum_null_residual": nonuniform["max_normalized_null_constraint_residual"],
        "full_protocol_scored": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic solver checks only")
    arguments = parser.parse_args()
    result = self_test() if arguments.self_test else run_protocol()
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
