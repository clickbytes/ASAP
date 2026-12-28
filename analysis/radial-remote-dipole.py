#!/usr/bin/env python3
"""P-0053 remote radiation dipole in a fixed central LambdaLTB fixture.

This is a geometry-only transport control. Its early isotropic temperature
slice is prescribed and is not a last-scattering model or a kSZ prediction.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.integrate import solve_ivp


ROOT = Path(__file__).resolve().parents[1]
TARGET_REDSHIFTS = (0.1, 0.3, 0.5, 1.0)
SEEDING_SCALES = (0.01, 0.02)
GAUSS_ORDERS = (12, 24)
STANDARD_TOLERANCE = {"rtol": 1e-8, "atol": 1e-10}
STRICT_TOLERANCE = {"rtol": 1e-10, "atol": 1e-12}
C_KM_S = 299_792.458
MAX_DIPOLE_REFINEMENT_KM_S = 0.5
MAX_DIPOLE_REFINEMENT_FRACTION = 0.02
MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR = 1e-6
MAX_HOMOGENEOUS_REDSHIFT_RELATIVE_ERROR = 1e-7
MAX_HOMOGENEOUS_MULTIPOLE_KM_S = 0.1
DESCRIPTIVE_DIPOLE_KM_S = 100.0


def load_neighbor(module_name: str, file_name: str):
    module_path = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


BAO = load_neighbor("asap_p0053_bao_transport", "radial-bao-transport.py")
CURVATURE = BAO.CURVATURE


class GateFailure(RuntimeError):
    def __init__(self, gate: str, detail: str):
        super().__init__(detail)
        self.gate = gate
        self.detail = detail


def require(condition: bool, gate: str, detail: str):
    if not condition:
        raise GateFailure(gate, detail)


def local_state(coordinate_time: float, radius: float, nonuniform: bool, gate: str) -> dict[str, float]:
    if not math.isfinite(coordinate_time) or coordinate_time <= 0.0:
        raise GateFailure(gate, f"nonpositive proper age t={coordinate_time}")
    if not math.isfinite(radius) or radius < 0.0:
        raise GateFailure(gate, f"invalid shell radius r={radius}")
    try:
        areal, radial, areal_time, radial_time, metric = CURVATURE.shell_state(
            coordinate_time, radius, nonuniform
        )
    except Exception as error:
        raise GateFailure(gate, f"shell-state evaluation failed: {error}") from error
    if not all(math.isfinite(value) for value in (areal, radial, areal_time, radial_time, metric)):
        raise GateFailure(gate, "shell state contains a nonfinite value")
    require(radial > 0.0, gate, f"R_r is not positive: {radial}")
    require(metric > 0.0, gate, f"1+2E is not positive: {metric}")
    a_radial = radial / math.sqrt(metric)
    require(a_radial > 0.0 and math.isfinite(a_radial), gate, f"A is not positive: {a_radial}")
    return {
        "areal_radius": float(areal),
        "R_r": float(radial),
        "R_t": float(areal_time),
        "R_tr": float(radial_time),
        "metric": float(metric),
        "A": float(a_radial),
        "H_parallel": float(radial_time / radial),
        "age": float(coordinate_time),
    }


def angular_momentum_log_rate(
    areal_radius: float,
    radial_derivative: float,
    a_radial: float,
    h_parallel: float,
    h_perpendicular: float,
    mu: float,
) -> float:
    """Compute d log(R W sqrt(1-mu^2))/ds from the frozen ray equations.

    Since dt/ds=-1 and dr/ds=mu/A, dlogR/ds=-H_perp+mu*R_r/(A R).
    The other terms are dlogW/ds=H_parallel*mu^2+H_perp*(1-mu^2) and
    dlog(sqrt(1-mu^2))/ds=-mu*mu'/(1-mu^2). Their sum cancels identically
    for the stated mu' equation.
    """
    if areal_radius <= 0.0 or a_radial <= 0.0 or not abs(mu) < 1.0:
        raise ValueError("angular-momentum identity requires R,A>0 and |mu|<1")
    mu_rate = (1.0 - mu * mu) * (
        (h_parallel - h_perpendicular) * mu + radial_derivative / (a_radial * areal_radius)
    )
    dlog_r = -h_perpendicular + mu * radial_derivative / (a_radial * areal_radius)
    dlog_w = h_parallel * mu * mu + h_perpendicular * (1.0 - mu * mu)
    dlog_angular = -mu * mu_rate / (1.0 - mu * mu)
    return dlog_r + dlog_w + dlog_angular


def integrate_nonradial_ray(
    scatter_time: float,
    scatter_radius: float,
    initial_mu: float,
    seed_time: float,
    nonuniform: bool,
    *,
    rtol: float,
    atol: float,
) -> dict[str, Any]:
    if not math.isfinite(initial_mu) or not -1.0 < initial_mu < 1.0:
        raise GateFailure("nonradial initial direction", f"invalid initial mu={initial_mu}")
    if not 0.0 < seed_time < scatter_time:
        raise GateFailure("early-slice reach", f"seed t={seed_time} is not before scatter t={scatter_time}")
    initial = local_state(scatter_time, scatter_radius, nonuniform, "positive R_r, A, and age")
    if initial["areal_radius"] <= 0.0:
        raise GateFailure("nonradial initial radius", "scatterer has nonpositive areal radius")
    initial_angular_momentum = initial["areal_radius"] * math.sqrt(1.0 - initial_mu * initial_mu)
    duration = scatter_time - seed_time
    minimums = {"R_r": initial["R_r"], "A": initial["A"], "age": initial["age"]}

    def rhs(lookback: float, state):
        radius, log_w, mu = state
        coordinate_time = scatter_time - lookback
        if radius <= 0.0:
            raise GateFailure("nonradial center avoidance", f"nonradial trial reached r={radius}")
        if abs(mu) > 1.0 + 1e-9:
            raise GateFailure("nonradial direction domain", f"trial reached |mu|={abs(mu)}")
        local = local_state(coordinate_time, float(radius), nonuniform, "positive R_r, A, and age")
        areal = local["areal_radius"]
        if areal <= 0.0:
            raise GateFailure("nonradial areal radius", f"R={areal}")
        h_perpendicular = local["R_t"] / areal
        mu_rate = (1.0 - mu * mu) * (
            (local["H_parallel"] - h_perpendicular) * mu
            + local["R_r"] / (local["A"] * areal)
        )
        log_w_rate = local["H_parallel"] * mu * mu + h_perpendicular * (1.0 - mu * mu)
        return (mu / local["A"], log_w_rate, mu_rate)

    try:
        solution = solve_ivp(
            rhs,
            (0.0, duration),
            (scatter_radius, 0.0, initial_mu),
            method="DOP853",
            rtol=rtol,
            atol=atol,
            dense_output=True,
        )
    except GateFailure:
        raise
    except Exception as error:
        raise GateFailure("nonradial integration", str(error)) from error
    if not solution.success:
        raise GateFailure("nonradial integration", solution.message)

    max_conservation_error = 0.0
    for lookback, state in zip(solution.t, solution.y.T):
        radius, log_w, mu = map(float, state)
        coordinate_time = scatter_time - float(lookback)
        local = local_state(coordinate_time, radius, nonuniform, "positive R_r, A, and age")
        require(abs(mu) < 1.0, "nonradial direction domain", f"accepted mesh has mu={mu}")
        angular_momentum = local["areal_radius"] * math.exp(log_w) * math.sqrt(1.0 - mu * mu)
        max_conservation_error = max(
            max_conservation_error,
            abs(angular_momentum / initial_angular_momentum - 1.0),
        )
        minimums["R_r"] = min(minimums["R_r"], local["R_r"])
        minimums["A"] = min(minimums["A"], local["A"])
        minimums["age"] = min(minimums["age"], local["age"])

    endpoint = solution.y[:, -1]
    temperature_ratio = math.exp(-float(endpoint[1]))
    require(math.isfinite(temperature_ratio) and temperature_ratio > 0.0,
            "positive transported temperature", f"T/T_seed={temperature_ratio}")
    require(max_conservation_error <= MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR,
            "angular-momentum conservation",
            f"relative error {max_conservation_error} exceeds {MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR}")
    return {
        "initial_mu": float(initial_mu),
        "temperature_over_seed": float(temperature_ratio),
        "endpoint_mu": float(endpoint[2]),
        "angular_momentum_initial": float(initial_angular_momentum),
        "max_angular_momentum_relative_error": float(max_conservation_error),
        "minimums": {key: float(value) for key, value in minimums.items()},
        "steps": int(solution.t.size),
        "rhs_evaluations": int(solution.nfev),
    }


def integrate_radial_ray(
    scatter_time: float,
    scatter_radius: float,
    direction: int,
    seed_time: float,
    nonuniform: bool,
    *,
    rtol: float,
    atol: float,
) -> dict[str, Any]:
    """Integrate an exact axial ray on signed radius without using 1/R."""
    if direction not in (-1, 1):
        raise ValueError("radial direction must be -1 or +1")
    if not 0.0 < seed_time < scatter_time:
        raise GateFailure("early-slice reach", f"seed t={seed_time} is not before scatter t={scatter_time}")
    initial = local_state(scatter_time, scatter_radius, nonuniform, "positive R_r, A, and age")
    duration = scatter_time - seed_time
    minimums = {"R_r": initial["R_r"], "A": initial["A"], "age": initial["age"]}

    def rhs(lookback: float, state):
        signed_radius, log_w = state
        coordinate_time = scatter_time - lookback
        local = local_state(coordinate_time, abs(float(signed_radius)), nonuniform,
                            "positive R_r, A, and age")
        return (float(direction) / local["A"], local["H_parallel"])

    try:
        solution = solve_ivp(
            rhs,
            (0.0, duration),
            (scatter_radius, 0.0),
            method="DOP853",
            rtol=rtol,
            atol=atol,
            dense_output=True,
        )
    except GateFailure:
        raise
    except Exception as error:
        raise GateFailure("signed radial integration", str(error)) from error
    if not solution.success:
        raise GateFailure("signed radial integration", solution.message)
    for lookback, state in zip(solution.t, solution.y.T):
        signed_radius = float(state[0])
        local = local_state(scatter_time - float(lookback), abs(signed_radius), nonuniform,
                            "positive R_r, A, and age")
        minimums["R_r"] = min(minimums["R_r"], local["R_r"])
        minimums["A"] = min(minimums["A"], local["A"])
        minimums["age"] = min(minimums["age"], local["age"])
    endpoint = solution.y[:, -1]
    temperature_ratio = math.exp(-float(endpoint[1]))
    require(math.isfinite(temperature_ratio) and temperature_ratio > 0.0,
            "positive transported temperature", f"T/T_seed={temperature_ratio}")
    return {
        "direction": int(direction),
        "temperature_over_seed": float(temperature_ratio),
        "endpoint_signed_radius": float(endpoint[0]),
        "crossed_center": bool(direction < 0 and endpoint[0] < 0.0),
        "minimums": {key: float(value) for key, value in minimums.items()},
        "steps": int(solution.t.size),
        "rhs_evaluations": int(solution.nfev),
    }


def compute_angular_distribution(
    scatter_time: float,
    scatter_radius: float,
    node_count: int,
    seed_time: float,
    nonuniform: bool,
    *,
    rtol: float,
    atol: float,
    expected_scatter_redshift: float | None = None,
    seed_scale: float | None = None,
) -> dict[str, Any]:
    nodes, weights = np.polynomial.legendre.leggauss(node_count)
    rays = [
        integrate_nonradial_ray(
            scatter_time,
            scatter_radius,
            float(mu),
            seed_time,
            nonuniform,
            rtol=rtol,
            atol=atol,
        )
        for mu in nodes
    ]
    temperatures = np.asarray([ray["temperature_over_seed"] for ray in rays], dtype=float)
    temperature_mean = 0.5 * float(weights @ temperatures)
    require(temperature_mean > 0.0 and math.isfinite(temperature_mean),
            "positive angular temperature mean", f"mean={temperature_mean}")
    anisotropy = temperatures / temperature_mean - 1.0
    p1 = nodes
    p2 = 0.5 * (3.0 * nodes * nodes - 1.0)
    dipole_coefficient = 1.5 * float(weights @ (anisotropy * p1))
    quadrupole_coefficient = 2.5 * float(weights @ (anisotropy * p2))
    max_conservation_error = max(ray["max_angular_momentum_relative_error"] for ray in rays)
    homogeneous_redshift_error = None
    if expected_scatter_redshift is not None and seed_scale is not None:
        expected_w = 1.0 / ((1.0 + expected_scatter_redshift) * seed_scale)
        observed_w = 1.0 / temperatures
        homogeneous_redshift_error = float(np.max(np.abs(observed_w / expected_w - 1.0)))
    minimums = {
        name: min(ray["minimums"][name] for ray in rays)
        for name in ("R_r", "A", "age")
    }
    return {
        "node_count": int(node_count),
        "rtol": float(rtol),
        "atol": float(atol),
        "angular_mean_temperature_over_seed": temperature_mean,
        "dipole_coefficient": dipole_coefficient,
        "quadrupole_coefficient": quadrupole_coefficient,
        "c_times_dipole_km_s": C_KM_S * dipole_coefficient,
        "c_times_quadrupole_km_s": C_KM_S * quadrupole_coefficient,
        "max_angular_momentum_relative_error": float(max_conservation_error),
        "homogeneous_redshift_max_fractional_error": homogeneous_redshift_error,
        "minimums": minimums,
        "ray_steps_total": int(sum(ray["steps"] for ray in rays)),
        "rhs_evaluations_total": int(sum(ray["rhs_evaluations"] for ray in rays)),
        "temperature_samples_over_seed": temperatures.tolist(),
        "mu_nodes": nodes.tolist(),
    }


def central_scatterers(nonuniform: bool) -> tuple[dict[float, dict[str, float]], dict[str, float]]:
    try:
        return BAO.trace_central_ray(TARGET_REDSHIFTS, nonuniform=nonuniform)
    except Exception as error:
        raise GateFailure("central scatterer light cone", str(error)) from error


def dipole_refinement_tolerance(tighter_dipole_km_s: float) -> float:
    return max(MAX_DIPOLE_REFINEMENT_KM_S,
               MAX_DIPOLE_REFINEMENT_FRACTION * abs(tighter_dipole_km_s))


def analyze_scatterer(
    redshift: float,
    scatter_time: float,
    scatter_radius: float,
    seed_scale: float,
    nonuniform: bool,
) -> dict[str, Any]:
    seed_time = CURVATURE.age_integral(seed_scale, 0.0)
    results = {
        "nodes_12_standard": compute_angular_distribution(
            scatter_time, scatter_radius, 12, seed_time, nonuniform,
            **STANDARD_TOLERANCE,
            expected_scatter_redshift=None if nonuniform else redshift,
            seed_scale=seed_scale,
        ),
        "nodes_24_standard": compute_angular_distribution(
            scatter_time, scatter_radius, 24, seed_time, nonuniform,
            **STANDARD_TOLERANCE,
            expected_scatter_redshift=None if nonuniform else redshift,
            seed_scale=seed_scale,
        ),
        "nodes_24_strict": compute_angular_distribution(
            scatter_time, scatter_radius, 24, seed_time, nonuniform,
            **STRICT_TOLERANCE,
            expected_scatter_redshift=None if nonuniform else redshift,
            seed_scale=seed_scale,
        ),
    }
    for label, item in results.items():
        require(item["max_angular_momentum_relative_error"] <= MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR,
                "angular-momentum conservation",
                f"{label} error {item['max_angular_momentum_relative_error']}")
        require(all(value > 0.0 for value in item["minimums"].values()),
                "positive R_r, A, and age", f"{label} minima {item['minimums']}")
        if not nonuniform:
            require(item["homogeneous_redshift_max_fractional_error"] is not None
                    and item["homogeneous_redshift_max_fractional_error"] <= MAX_HOMOGENEOUS_REDSHIFT_RELATIVE_ERROR,
                    "homogeneous redshift", f"{label} fractional error {item['homogeneous_redshift_max_fractional_error']}")

    node_delta = abs(
        results["nodes_24_standard"]["c_times_dipole_km_s"]
        - results["nodes_12_standard"]["c_times_dipole_km_s"]
    )
    node_limit = dipole_refinement_tolerance(results["nodes_24_standard"]["c_times_dipole_km_s"])
    tolerance_delta = abs(
        results["nodes_24_strict"]["c_times_dipole_km_s"]
        - results["nodes_24_standard"]["c_times_dipole_km_s"]
    )
    tolerance_limit = dipole_refinement_tolerance(results["nodes_24_strict"]["c_times_dipole_km_s"])
    require(node_delta <= node_limit, "Gauss-Legendre dipole convergence",
            f"difference={node_delta} km/s, limit={node_limit} km/s")
    require(tolerance_delta <= tolerance_limit, "solver-tolerance dipole convergence",
            f"difference={tolerance_delta} km/s, limit={tolerance_limit} km/s")

    if not nonuniform:
        for key in ("nodes_12_standard", "nodes_24_standard", "nodes_24_strict"):
            item = results[key]
            require(abs(item["c_times_dipole_km_s"]) < MAX_HOMOGENEOUS_MULTIPOLE_KM_S,
                    "homogeneous angular dipole", f"{key}={item['c_times_dipole_km_s']} km/s")
            require(abs(item["c_times_quadrupole_km_s"]) < MAX_HOMOGENEOUS_MULTIPOLE_KM_S,
                    "homogeneous angular quadrupole", f"{key}={item['c_times_quadrupole_km_s']} km/s")

    plus = integrate_radial_ray(
        scatter_time, scatter_radius, +1, seed_time, nonuniform, **STRICT_TOLERANCE
    )
    minus = integrate_radial_ray(
        scatter_time, scatter_radius, -1, seed_time, nonuniform, **STRICT_TOLERANCE
    )
    axial_estimate = C_KM_S * (
        plus["temperature_over_seed"] - minus["temperature_over_seed"]
    ) / (plus["temperature_over_seed"] + minus["temperature_over_seed"])
    tight = results["nodes_24_strict"]
    dipole = tight["c_times_dipole_km_s"]
    quadrupole = tight["c_times_quadrupole_km_s"]
    ratio = None if abs(dipole) < 1e-15 else abs(quadrupole / dipole)
    return {
        "redshift": float(redshift),
        "scatterer_coordinate_time": float(scatter_time),
        "scatterer_comoving_radius_c_over_H0": float(scatter_radius),
        "seed_scale_factor": float(seed_scale),
        "seed_coordinate_time": float(seed_time),
        "angular_runs": results,
        "node_refinement_dipole_difference_km_s": float(node_delta),
        "node_refinement_dipole_limit_km_s": float(node_limit),
        "tolerance_refinement_dipole_difference_km_s": float(tolerance_delta),
        "tolerance_refinement_dipole_limit_km_s": float(tolerance_limit),
        "dipole_temperature_scale_c_times_a1_km_s": float(dipole),
        "quadrupole_c_times_a2_km_s": float(quadrupole),
        "absolute_quadrupole_to_dipole_ratio": ratio,
        "axial_two_ray_estimate_km_s": float(axial_estimate),
        "axial_minus_angular_dipole_km_s": float(axial_estimate - dipole),
        "absolute_dipole_exceeds_100_km_s": bool(abs(dipole) > DESCRIPTIVE_DIPOLE_KM_S),
    }


def run_fixture(nonuniform: bool) -> dict[str, Any]:
    scatterers, cone_diagnostics = central_scatterers(nonuniform)
    rows = []
    for seed_scale in SEEDING_SCALES:
        for redshift in TARGET_REDSHIFTS:
            scatter = scatterers[float(redshift)]
            rows.append(analyze_scatterer(
                float(redshift),
                float(scatter["coordinate_time"]),
                float(scatter["radius"]),
                seed_scale,
                nonuniform,
            ))
    both_seed_slices = {}
    for redshift in TARGET_REDSHIFTS:
        row_results = [row for row in rows if row["redshift"] == redshift]
        both_seed_slices[str(redshift)] = bool(
            len(row_results) == len(SEEDING_SCALES)
            and all(row["absolute_dipole_exceeds_100_km_s"] for row in row_results)
        )
    return {
        "curvature_fixture": "P-0023 simultaneous-bang central curvature profile" if nonuniform else "flat homogeneous zero-curvature reference",
        "central_cone_diagnostics": cone_diagnostics,
        "scatterer_results": rows,
        "redshifts_exceeding_100_km_s_at_both_seed_slices": [
            float(z) for z, passed in both_seed_slices.items() if passed
        ],
        "dipole_above_100_at_both_slices_by_redshift": both_seed_slices,
    }


def run() -> dict[str, Any]:
    homogeneous = run_fixture(nonuniform=False)
    nonuniform = run_fixture(nonuniform=True)
    return {
        "protocol": "P-0053",
        "scope": "late geometric propagation of a prescribed isotropic early dust-slice temperature; no cluster outcomes or actual kSZ model",
        "ray_equations": {
            "parameter": "s=t_scatter-t increasing into the scatterer's past",
            "A": "R_r/sqrt(1+2E)",
            "H_parallel": "A_t/A=R_tr/R_r",
            "H_perpendicular": "R_t/R",
            "dr_ds": "mu/A",
            "dlogW_ds": "H_parallel*mu^2+H_perpendicular*(1-mu^2)",
            "dmu_ds": "(1-mu^2)*((H_parallel-H_perpendicular)*mu+R_r/(A*R))",
            "conserved_nonradial_quantity": "R*W*sqrt(1-mu^2)",
            "temperature_ratio_at_seed": "T/T_seed=1/W",
            "axial_rays": "independent signed-radius integration through r=0; no division by R",
        },
        "numerics": {
            "scatterer_redshifts": list(TARGET_REDSHIFTS),
            "seeding_scale_factors": list(SEEDING_SCALES),
            "gauss_legendre_nodes": list(GAUSS_ORDERS),
            "standard_tolerances": STANDARD_TOLERANCE,
            "strict_24_node_tolerances": STRICT_TOLERANCE,
            "dipole_convergence_limit": "max(0.5 km/s, 2% of tighter dipole magnitude)",
            "angular_momentum_relative_error_limit": MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR,
            "homogeneous_redshift_relative_error_limit": MAX_HOMOGENEOUS_REDSHIFT_RELATIVE_ERROR,
            "homogeneous_multipole_limit_km_s": MAX_HOMOGENEOUS_MULTIPOLE_KM_S,
        },
        "homogeneous_reference": homogeneous,
        "nonuniform_fixture": nonuniform,
        "interpretation_limits": [
            "The early uniform radiation temperature is a prescribed boundary on a dust slice, not a physical last-scattering surface.",
            "The c*a1 value is a dipole temperature scale, not a measured peculiar velocity.",
            "Radiation-era propagation, primordial anisotropy, cluster optical depth, velocity errors, and survey covariance are absent.",
            "No inference is made about the actual center.",
        ],
    }


def self_test() -> dict[str, Any]:
    started = time.perf_counter()
    algebra_error = 0.0
    algebra_cases = 0
    for radius in (0.2, 0.7, 1.3):
        for mu in (-0.8, -0.2, 0.3, 0.9):
            value = angular_momentum_log_rate(
                areal_radius=0.7 + radius,
                radial_derivative=1.1 + 0.1 * radius,
                a_radial=0.9 + 0.05 * radius,
                h_parallel=0.4 + radius,
                h_perpendicular=0.2 + 0.03 * radius,
                mu=mu,
            )
            algebra_error = max(algebra_error, abs(value))
            algebra_cases += 1
    require(algebra_error < 2e-15, "angular-momentum equation derivation", f"log-rate residual {algebra_error}")

    homogeneous = run_fixture(nonuniform=False)
    rows = homogeneous["scatterer_results"]
    max_redshift_error = max(
        result["angular_runs"]["nodes_24_strict"]["homogeneous_redshift_max_fractional_error"]
        for result in rows
    )
    max_multipole_km_s = max(
        max(
            abs(result["angular_runs"][key]["c_times_dipole_km_s"]),
            abs(result["angular_runs"][key]["c_times_quadrupole_km_s"]),
        )
        for result in rows
        for key in ("nodes_12_standard", "nodes_24_standard", "nodes_24_strict")
    )
    max_conservation_error = max(
        result["angular_runs"][key]["max_angular_momentum_relative_error"]
        for result in rows
        for key in ("nodes_12_standard", "nodes_24_standard", "nodes_24_strict")
    )
    return {
        "protocol": "P-0053",
        "scope": "synthetic derivation, homogeneous limit, quadrature refinement, and solver tolerance checks only",
        "algebraic_angular_momentum_identity_cases": algebra_cases,
        "algebraic_max_log_rate_residual": float(algebra_error),
        "homogeneous_max_redshift_fractional_error": float(max_redshift_error),
        "homogeneous_max_abs_dipole_or_quadrupole_km_s": float(max_multipole_km_s),
        "max_nonradial_angular_momentum_relative_error": float(max_conservation_error),
        "first_failing_gate": None,
        "nonuniform_fixture_scored": False,
        "runtime_seconds": float(time.perf_counter() - started),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="homogeneous and algebraic checks only")
    parser.add_argument("--score", action="store_true", help="evaluate homogeneous and fixed nonuniform fixtures")
    args = parser.parse_args()
    if not args.self_test and not args.score:
        parser.error("choose --self-test or --score")
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else run()
    except GateFailure as error:
        result = {
            "protocol": "P-0053",
            "status": "failed_at_first_gate",
            "first_failing_gate": error.gate,
            "detail": error.detail,
            "runtime_seconds": float(time.perf_counter() - started),
        }
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
