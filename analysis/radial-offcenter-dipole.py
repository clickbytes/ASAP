"""P-0061 direction-dependent radiation dipole projection in the P-0025 fixture.

Default invocation and --self-test use homogeneous and small diagnostic
synthetic fixtures only.  --score is the frozen nonuniform calculation and
must be run only after code review/freeze; it reads no observational data.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
OBSERVER_OFFSETS = (0.1, 0.5)
ANGLES_DEGREES = (2.0, 30.0, 60.0, 90.0, 120.0, 150.0, 178.0)
TARGET_REDSHIFTS = (0.1, 0.3, 0.5, 0.75, 1.0)
SEEDING_SCALES = (0.01, 0.02)
REFINEMENT_ANGLES = (30.0, 90.0, 150.0)
REFINEMENT_REDSHIFTS = (0.3, 0.75)
INTERPOLATION_ANGLES = (45.0, 135.0)
INTERPOLATION_REDSHIFT = 0.4
MAX_NULL_RESIDUAL = 1e-7
MAX_ANGULAR_MOMENTUM_ERROR = 1e-6
MAX_HOMOGENEOUS_MULTIPOLE_KM_S = 0.1
MAX_REFINEMENT_ABSOLUTE_KM_S = 0.5
MAX_REFINEMENT_FRACTION = 0.02
MAX_INTERPOLATION_ERROR_KM_S = 30.0
CENTRAL_LIMIT_OFFSET = 1e-3
CENTRAL_LIMIT_ANGLE_DEGREES = (30.0, 90.0, 150.0)
CENTRAL_LIMIT_REDSHIFT = 0.5
CENTRAL_LIMIT_SEED = 0.01
CENTRAL_LIMIT_REFERENCE_KM_S = 755.39  # I-0060 table value, rounded to 0.01 km/s.
CENTRAL_LIMIT_TOLERANCE_KM_S = 5.0
C_KM_S = 299_792.458
MAX_REGULARIZED_ETA = 1e6


def load_neighbor(module_name: str, file_name: str):
    path = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0025 = load_neighbor("asap_p0061_curvature_offaxis", "curvature-offaxis.py")
P0053 = load_neighbor("asap_p0061_remote_dipole", "radial-remote-dipole.py")
CURVATURE = P0025.CURVATURE
OFFAXIS = P0025.OFFAXIS
OMEGA_M = CURVATURE.OMEGA_M


class GateFailure(RuntimeError):
    def __init__(self, gate: str, detail: str):
        super().__init__(detail)
        self.gate = gate
        self.detail = detail


def require(condition: bool, gate: str, detail: str) -> None:
    if not condition:
        raise GateFailure(gate, detail)


def integrate_nonradial_ray_regularized(
    scatter_time: float,
    scatter_radius: float,
    initial_mu: float,
    seed_time: float,
    nonuniform: bool,
    *,
    rtol: float,
    atol: float,
) -> dict[str, Any]:
    """P-0061 reparameterization of the frozen P-0053 nonradial equations.

    With old lookback s=t_scatter-t, set ds/deta=r and evolve log(r).  The
    geodesic and radiation equations are unchanged; the chart remains positive
    through the close central turn that can make an RK trial stage of the old
    direct-r integrator cross r=0.
    """
    if not math.isfinite(initial_mu) or not -1.0 < initial_mu < 1.0:
        raise GateFailure("nonradial initial direction", f"invalid initial mu={initial_mu}")
    if not (math.isfinite(scatter_time) and math.isfinite(scatter_radius)
            and math.isfinite(seed_time) and 0.0 < seed_time < scatter_time
            and scatter_radius > 0.0):
        raise GateFailure("regularized ray domain", "scatterer or seed event is outside the positive-age domain")
    try:
        initial = P0053.local_state(scatter_time, scatter_radius, nonuniform,
                                    "positive R_r, A, and age")
    except GateFailure:
        raise
    except P0053.GateFailure as error:
        raise GateFailure(error.gate, error.detail) from error
    areal = float(initial["areal_radius"])
    initial_angular_momentum = areal * math.sqrt(1.0 - initial_mu * initial_mu)
    duration = scatter_time - seed_time
    minimums = {
        "R_r": float(initial["R_r"]),
        "A": float(initial["A"]),
        "age": float(initial["age"]),
        "radius": float(scatter_radius),
    }

    def rhs(_eta: float, state):
        log_radius, log_w, mu, lookback = map(float, state)
        if not math.isfinite(log_radius) or log_radius < -700.0:
            raise GateFailure("regularized positive radius", f"log(r)={log_radius}")
        radius = math.exp(log_radius)
        coordinate_time = scatter_time - lookback
        if not math.isfinite(radius) or radius <= 0.0:
            raise GateFailure("regularized positive radius", f"r={radius}")
        if not math.isfinite(mu) or abs(mu) >= 1.0:
            raise GateFailure("nonradial direction domain", f"mu={mu}")
        try:
            local = P0053.local_state(coordinate_time, radius, nonuniform,
                                      "positive R_r, A, and age")
        except P0053.GateFailure as error:
            raise GateFailure(error.gate, error.detail) from error
        areal_radius = float(local["areal_radius"])
        radial_derivative = float(local["R_r"])
        a_radial = float(local["A"])
        h_parallel = float(local["H_parallel"])
        h_perpendicular = float(local["R_t"] / areal_radius)
        dlogr = mu / a_radial
        dlogw = radius * (h_parallel * mu * mu + h_perpendicular * (1.0 - mu * mu))
        dmu = (1.0 - mu * mu) * (
            radius * (h_parallel - h_perpendicular) * mu
            + radial_derivative * radius / (a_radial * areal_radius)
        )
        ds = radius
        return (dlogr, dlogw, dmu, ds)

    def reaches_seed_slice(_eta: float, state):
        return float(state[3]) - duration

    reaches_seed_slice.terminal = True
    reaches_seed_slice.direction = 1.0
    try:
        solution = P0053.solve_ivp(
            rhs,
            (0.0, MAX_REGULARIZED_ETA),
            (math.log(scatter_radius), 0.0, initial_mu, 0.0),
            method="DOP853",
            rtol=rtol,
            atol=atol,
            dense_output=True,
            events=reaches_seed_slice,
            max_step=math.inf,
        )
    except GateFailure:
        raise
    except Exception as error:
        raise GateFailure("regularized nonradial integration", str(error)) from error
    if not solution.success:
        raise GateFailure("regularized nonradial integration", solution.message)
    if solution.status != 1 or not solution.t_events or solution.t_events[0].size != 1:
        raise GateFailure("fixed old-lookback endpoint", f"seed slice not reached by eta={MAX_REGULARIZED_ETA:g}")

    max_conservation_error = 0.0
    for eta, state in zip(solution.t, solution.y.T):
        log_radius, log_w, mu, lookback = map(float, state)
        if log_radius < -700.0:
            raise GateFailure("regularized positive radius", f"accepted log(r)={log_radius}")
        radius = math.exp(log_radius)
        coordinate_time = scatter_time - lookback
        local = P0053.local_state(coordinate_time, radius, nonuniform,
                                  "positive R_r, A, and age")
        require(abs(mu) < 1.0, "nonradial direction domain", f"accepted mesh has mu={mu}")
        angular_momentum = float(local["areal_radius"]) * math.exp(log_w) * math.sqrt(1.0 - mu * mu)
        max_conservation_error = max(
            max_conservation_error,
            abs(angular_momentum / initial_angular_momentum - 1.0),
        )
        minimums["R_r"] = min(minimums["R_r"], float(local["R_r"]))
        minimums["A"] = min(minimums["A"], float(local["A"]))
        minimums["age"] = min(minimums["age"], float(local["age"]))
        minimums["radius"] = min(minimums["radius"], radius)

    endpoint_eta = float(solution.t_events[0][0])
    endpoint = solution.sol(endpoint_eta)
    temperature_ratio = math.exp(-float(endpoint[1]))
    require(math.isfinite(temperature_ratio) and temperature_ratio > 0.0,
            "positive transported temperature", f"T/T_seed={temperature_ratio}")
    require(max_conservation_error <= P0053.MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR,
            "angular-momentum conservation",
            f"relative error {max_conservation_error} exceeds {P0053.MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR}")
    return {
        "initial_mu": float(initial_mu),
        "temperature_over_seed": float(temperature_ratio),
        "endpoint_mu": float(endpoint[2]),
        "angular_momentum_initial": float(initial_angular_momentum),
        "max_angular_momentum_relative_error": float(max_conservation_error),
        "minimums": {key: float(value) for key, value in minimums.items()},
        "steps": int(solution.t.size),
        "rhs_evaluations": int(solution.nfev),
        "regularized_eta_endpoint": endpoint_eta,
        "old_lookback_endpoint": float(endpoint[3]),
    }


def compute_angular_distribution_regularized(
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
    """P-0053 Gauss projection using only the P-0061 positive-radius solver."""
    nodes, weights = np.polynomial.legendre.leggauss(node_count)
    rays = [
        integrate_nonradial_ray_regularized(
            scatter_time, scatter_radius, float(mu), seed_time, nonuniform,
            rtol=rtol, atol=atol,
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
    dipole = 1.5 * float(weights @ (anisotropy * p1))
    quadrupole = 2.5 * float(weights @ (anisotropy * p2))
    redshift_error = None
    if expected_scatter_redshift is not None and seed_scale is not None:
        expected_w = 1.0 / ((1.0 + expected_scatter_redshift) * seed_scale)
        observed_w = 1.0 / temperatures
        redshift_error = float(np.max(np.abs(observed_w / expected_w - 1.0)))
    return {
        "node_count": int(node_count),
        "rtol": float(rtol),
        "atol": float(atol),
        "angular_mean_temperature_over_seed": temperature_mean,
        "dipole_coefficient": float(dipole),
        "quadrupole_coefficient": float(quadrupole),
        "c_times_dipole_km_s": float(C_KM_S * dipole),
        "c_times_quadrupole_km_s": float(C_KM_S * quadrupole),
        "max_angular_momentum_relative_error": float(max(
            ray["max_angular_momentum_relative_error"] for ray in rays)),
        "homogeneous_redshift_max_fractional_error": redshift_error,
        "minimums": {name: float(min(ray["minimums"][name] for ray in rays))
                     for name in ("R_r", "A", "age", "radius")},
        "ray_steps_total": int(sum(ray["steps"] for ray in rays)),
        "rhs_evaluations_total": int(sum(ray["rhs_evaluations"] for ray in rays)),
        "regularized_eta_max": float(max(ray["regularized_eta_endpoint"] for ray in rays)),
        "temperature_samples_over_seed": temperatures.tolist(),
        "mu_nodes": nodes.tolist(),
    }


def trace_events(
    displacement: float,
    angle_degrees: float,
    redshifts: tuple[float, ...] | list[float],
    *,
    nonuniform: bool,
) -> tuple[dict[float, dict[str, float]], dict[str, Any]]:
    """Trace one P-0025 observer ray and sample its exact dense-output events."""
    try:
        ray = OFFAXIS.integrate_offaxis_ray(
            float(displacement),
            math.radians(float(angle_degrees)),
            OMEGA_M,
            nonuniform,
            **OFFAXIS.TOLERANCE,
            target_redshifts=np.asarray(redshifts, dtype=float),
            state_provider=P0025.offaxis_metric_state,
        )
    except Exception as error:
        raise GateFailure("P-0025 off-axis geodesic", str(error)) from error
    events: dict[float, dict[str, float]] = {}
    for z in redshifts:
        affine = OFFAXIS.affine_at_redshift(ray, float(z))
        coordinate_time, radius, phi, radial_momentum, frequency = map(
            float, ray["solution"].sol(affine)
        )
        local = P0025.offaxis_metric_state(radius, coordinate_time, OMEGA_M, nonuniform)
        areal = float(local["areal_radius"])
        a_radial = float(local["A"])
        angular_momentum = float(ray["angular_momentum"])
        mu = radial_momentum / (a_radial * frequency)
        angular_direction = angular_momentum / (areal * frequency)
        projected_norm = mu * mu + angular_direction * angular_direction
        null_residual = abs(projected_norm - 1.0)
        require(math.isfinite(mu) and abs(mu) <= 1.0 + MAX_NULL_RESIDUAL,
                "local projection domain", f"d={displacement}, alpha={angle_degrees}, z={z}: mu={mu}")
        require(null_residual <= MAX_NULL_RESIDUAL, "local null normalization",
                f"d={displacement}, alpha={angle_degrees}, z={z}: residual={null_residual}")
        require(abs(frequency - (1.0 + float(z))) <= 2e-8,
                "scatterer redshift event", f"requested z={z}, actual z={frequency - 1.0}")
        events[float(z)] = {
            "affine": float(affine),
            "coordinate_time": coordinate_time,
            "radius": radius,
            "azimuth": phi,
            "frequency": frequency,
            "radial_momentum": radial_momentum,
            "angular_momentum": angular_momentum,
            "local_A": a_radial,
            "local_areal_radius": areal,
            "mu": float(mu),
            "angular_direction_component": float(angular_direction),
            "projection_normalization": float(projected_norm),
            "normalized_null_residual": float(null_residual),
        }
    require(ray["diagnostics"]["max_normalized_null_constraint_residual"] <= MAX_NULL_RESIDUAL,
            "P-0025 ray null constraint",
            f"trajectory residual={ray['diagnostics']['max_normalized_null_constraint_residual']}")
    return events, ray["diagnostics"]


def remote_distribution(
    event: dict[str, float],
    seed_scale: float,
    *,
    nonuniform: bool,
    node_count: int,
    rtol: float,
    atol: float,
    expected_scatter_redshift: float | None = None,
) -> dict[str, Any]:
    seed_time = CURVATURE.age_integral(float(seed_scale), 0.0)
    try:
        output = compute_angular_distribution_regularized(
            event["coordinate_time"],
            event["radius"],
            int(node_count),
            seed_time,
            nonuniform,
            rtol=float(rtol),
            atol=float(atol),
            expected_scatter_redshift=expected_scatter_redshift,
            seed_scale=seed_scale if expected_scatter_redshift is not None else None,
        )
    except GateFailure:
        raise
    except P0053.GateFailure as error:
        raise GateFailure(error.gate, error.detail) from error
    except Exception as error:
        raise GateFailure("P-0053 angular transport", str(error)) from error
    require(output["max_angular_momentum_relative_error"] <= MAX_ANGULAR_MOMENTUM_ERROR,
            "P-0053 angular-momentum conservation",
            f"relative error={output['max_angular_momentum_relative_error']}")
    require(math.isfinite(output["dipole_coefficient"]), "finite remote dipole coefficient",
            f"a1={output['dipole_coefficient']}")
    projected = C_KM_S * output["dipole_coefficient"] * event["mu"]
    return {
        "angular_solver": "P-0061 positive log-radius with ds/deta=r",
        "node_count": int(node_count),
        "rtol": float(rtol),
        "atol": float(atol),
        "a1": float(output["dipole_coefficient"]),
        "c_a1_km_s": float(output["c_times_dipole_km_s"]),
        "mu": float(event["mu"]),
        "projected_c_a1_mu_km_s": float(projected),
        "quadrupole_coefficient": float(output["quadrupole_coefficient"]),
        "max_angular_momentum_relative_error": float(output["max_angular_momentum_relative_error"]),
        "homogeneous_redshift_max_fractional_error": output["homogeneous_redshift_max_fractional_error"],
        "minimum_radius": float(output["minimums"]["radius"]),
        "regularized_eta_max": float(output["regularized_eta_max"]),
        "ray_steps_total": int(output["ray_steps_total"]),
        "rhs_evaluations_total": int(output["rhs_evaluations_total"]),
    }


def project_event(
    event: dict[str, float],
    seed_scale: float,
    *,
    nonuniform: bool,
    node_count: int = 24,
    rtol: float | None = None,
    atol: float | None = None,
    expected_scatter_redshift: float | None = None,
) -> dict[str, Any]:
    if rtol is None or atol is None:
        if node_count == 24:
            tolerance = P0053.STRICT_TOLERANCE
        else:
            tolerance = P0053.STANDARD_TOLERANCE
        rtol, atol = tolerance["rtol"], tolerance["atol"]
    return remote_distribution(
        event,
        seed_scale,
        nonuniform=nonuniform,
        node_count=node_count,
        rtol=rtol,
        atol=atol,
        expected_scatter_redshift=expected_scatter_redshift,
    )


def metric_provider_check() -> dict[str, float]:
    errors = []
    for nonuniform in (False, True):
        for coordinate_time, radius in ((0.5, 0.2), (0.8, 0.7), (1.0, 1.2)):
            p25 = P0025.offaxis_metric_state(radius, coordinate_time, OMEGA_M, nonuniform)
            p53 = P0053.local_state(coordinate_time, radius, nonuniform, "shared metric")
            for key, shared_key in (("areal_radius", "areal_radius"), ("R_r", "R_r"),
                                    ("R_t", "R_t"), ("R_tr", "R_tr"), ("A", "A")):
                errors.append(abs(p25[key] - p53[shared_key]))
    maximum = float(max(errors))
    require(maximum < 1e-12, "P-0025/P-0053 metric identity", f"max absolute error={maximum}")
    return {"maximum_absolute_metric_difference": maximum, "samples": 6}


def homogeneous_controls() -> dict[str, Any]:
    checks = []
    for displacement in OBSERVER_OFFSETS:
        events, ray_diagnostics = trace_events(
            displacement, 90.0, (0.5,), nonuniform=False
        )
        event = events[0.5]
        for seed_scale in SEEDING_SCALES:
            result = project_event(
                event,
                seed_scale,
                nonuniform=False,
                node_count=24,
                expected_scatter_redshift=0.5,
            )
            require(abs(result["projected_c_a1_mu_km_s"]) < MAX_HOMOGENEOUS_MULTIPOLE_KM_S,
                    "homogeneous dipole leakage",
                    f"d={displacement}, seed={seed_scale}: {result['projected_c_a1_mu_km_s']} km/s")
            require(abs(result["quadrupole_coefficient"] * C_KM_S) < MAX_HOMOGENEOUS_MULTIPOLE_KM_S,
                    "homogeneous quadrupole leakage",
                    f"d={displacement}, seed={seed_scale}: {result['quadrupole_coefficient'] * C_KM_S} km/s")
            require(result["homogeneous_redshift_max_fractional_error"] is not None
                    and result["homogeneous_redshift_max_fractional_error"] <= P0053.MAX_HOMOGENEOUS_REDSHIFT_RELATIVE_ERROR,
                    "homogeneous redshift", f"error={result['homogeneous_redshift_max_fractional_error']}")
            checks.append({
                "observer_offset_c_over_H0": float(displacement),
                "seed_scale_factor": float(seed_scale),
                "scatterer_redshift": 0.5,
                "observer_alpha_degrees": 90.0,
                **result,
                "trajectory_max_null_residual": float(ray_diagnostics["max_normalized_null_constraint_residual"]),
            })
    return {
        "passed": True,
        "homogeneous_multipole_limit_km_s": MAX_HOMOGENEOUS_MULTIPOLE_KM_S,
        "angular_momentum_relative_error_limit": MAX_ANGULAR_MOMENTUM_ERROR,
        "homogeneous_redshift_relative_error_limit": P0053.MAX_HOMOGENEOUS_REDSHIFT_RELATIVE_ERROR,
        "checks": checks,
    }


def interpolation_in_cosine(
    grid: dict[tuple[float, float, float, float], dict[str, Any]],
    displacement: float,
    seed_scale: float,
    query_angle: float,
    query_z: float,
) -> float:
    angles = np.asarray(ANGLES_DEGREES, dtype=float)
    cosines = np.cos(np.radians(angles))
    query_cos = math.cos(math.radians(query_angle))
    pair = None
    for i in range(len(angles) - 1):
        lo, hi = sorted((float(cosines[i]), float(cosines[i + 1])))
        if lo <= query_cos <= hi:
            pair = (i, i + 1)
            break
    if pair is None:
        raise ValueError(f"query alpha={query_angle} is outside the frozen angular grid")
    z_lo = max(z for z in TARGET_REDSHIFTS if z <= query_z)
    z_hi = min(z for z in TARGET_REDSHIFTS if z >= query_z)
    if z_lo == z_hi:
        z_weights = ((z_lo, 1.0),)
    else:
        z_weights = ((z_lo, (z_hi - query_z) / (z_hi - z_lo)),
                     (z_hi, (query_z - z_lo) / (z_hi - z_lo)))
    i0, i1 = pair
    alpha_weight = (query_cos - cosines[i0]) / (cosines[i1] - cosines[i0])
    at_z = []
    for z, weight in z_weights:
        v0 = grid[(displacement, seed_scale, float(angles[i0]), float(z))]["projected_c_a1_mu_km_s"]
        v1 = grid[(displacement, seed_scale, float(angles[i1]), float(z))]["projected_c_a1_mu_km_s"]
        at_z.append((z, weight, (1.0 - alpha_weight) * v0 + alpha_weight * v1))
    return float(sum(weight * value for _z, weight, value in at_z))


def score(*, progress: bool = False) -> dict[str, Any]:
    started = time.perf_counter()
    try:
        metric_check = P0025.verify_metric_derivatives()
    except Exception as error:
        raise GateFailure("P-0025 metric derivative validation", str(error)) from error
    shared_metric_check = metric_provider_check()
    homogeneous = homogeneous_controls()
    events: dict[tuple[float, float, float], dict[str, float]] = {}
    trajectory_checks: dict[str, Any] = {}
    for displacement in OBSERVER_OFFSETS:
        for angle in ANGLES_DEGREES:
            ray_events, diagnostics = trace_events(
                displacement, angle, TARGET_REDSHIFTS, nonuniform=True
            )
            trajectory_checks[f"d={displacement:g}/alpha={angle:g}"] = {
                "max_normalized_null_constraint_residual": float(diagnostics["max_normalized_null_constraint_residual"]),
                "minimum_A": float(diagnostics["minimum_A"]),
                "minimum_proper_age": float(diagnostics["minimum_proper_age"]),
            }
            for z, event in ray_events.items():
                events[(float(displacement), float(angle), float(z))] = event

    projected_grid: dict[tuple[float, float, float, float], dict[str, Any]] = {}
    for displacement in OBSERVER_OFFSETS:
        for seed_scale in SEEDING_SCALES:
            for angle_index, angle in enumerate(ANGLES_DEGREES, start=1):
                for z in TARGET_REDSHIFTS:
                    result = project_event(
                        events[(float(displacement), float(angle), float(z))],
                        seed_scale,
                        nonuniform=True,
                        node_count=24,
                    )
                    projected_grid[(float(displacement), float(seed_scale), float(angle), float(z))] = result
                if progress:
                    print(
                        f"P-0061 d={displacement:g}, seed={seed_scale:g}: angle {angle_index}/{len(ANGLES_DEGREES)} done",
                        file=sys.stderr,
                        flush=True,
                    )

    refinement = []
    for displacement in OBSERVER_OFFSETS:
        for seed_scale in SEEDING_SCALES:
            for angle in REFINEMENT_ANGLES:
                for z in REFINEMENT_REDSHIFTS:
                    event = events[(float(displacement), float(angle), float(z))]
                    coarse = project_event(event, seed_scale, nonuniform=True, node_count=12)
                    fine = projected_grid[(float(displacement), float(seed_scale), float(angle), float(z))]
                    discrepancy = abs(coarse["projected_c_a1_mu_km_s"] - fine["projected_c_a1_mu_km_s"])
                    limit = max(MAX_REFINEMENT_ABSOLUTE_KM_S,
                                MAX_REFINEMENT_FRACTION * abs(fine["projected_c_a1_mu_km_s"]))
                    passed = discrepancy <= limit
                    refinement.append({
                        "observer_offset_c_over_H0": float(displacement),
                        "seed_scale_factor": float(seed_scale),
                        "observer_alpha_degrees": float(angle),
                        "scatterer_redshift": float(z),
                        "nodes_12_standard_projected_km_s": coarse["projected_c_a1_mu_km_s"],
                        "nodes_24_strict_projected_km_s": fine["projected_c_a1_mu_km_s"],
                        "absolute_discrepancy_km_s": discrepancy,
                        "limit_km_s": limit,
                        "passed": bool(passed),
                    })

    central_limit = []
    for angle in CENTRAL_LIMIT_ANGLE_DEGREES:
        ray_events, _diagnostics = trace_events(
            CENTRAL_LIMIT_OFFSET, angle, (CENTRAL_LIMIT_REDSHIFT,), nonuniform=True
        )
        event = ray_events[CENTRAL_LIMIT_REDSHIFT]
        projected = project_event(event, CENTRAL_LIMIT_SEED, nonuniform=True, node_count=24)
        difference = abs(projected["projected_c_a1_mu_km_s"] - CENTRAL_LIMIT_REFERENCE_KM_S)
        central_limit.append({
            "observer_offset_c_over_H0": CENTRAL_LIMIT_OFFSET,
            "observer_alpha_degrees": float(angle),
            "scatterer_redshift": CENTRAL_LIMIT_REDSHIFT,
            "seed_scale_factor": CENTRAL_LIMIT_SEED,
            **projected,
            "central_I0060_reference_km_s": CENTRAL_LIMIT_REFERENCE_KM_S,
            "absolute_difference_km_s": difference,
            "limit_km_s": CENTRAL_LIMIT_TOLERANCE_KM_S,
            "passed": bool(difference <= CENTRAL_LIMIT_TOLERANCE_KM_S),
        })

    angular_ranges = {}
    for displacement in OBSERVER_OFFSETS:
        for z in (0.3, 0.75):
            by_seed = {}
            for seed_scale in SEEDING_SCALES:
                values = [projected_grid[(float(displacement), float(seed_scale), float(angle), float(z))]
                          ["projected_c_a1_mu_km_s"] for angle in ANGLES_DEGREES]
                low, high = float(min(values)), float(max(values))
                by_seed[f"{seed_scale:g}"] = {
                    "minimum_projected_km_s": low,
                    "maximum_projected_km_s": high,
                    "signed_angular_range_km_s": high - low,
                    "range_reaches_100_km_s": bool(high - low >= 100.0),
                }
            angular_ranges[f"d={displacement:g}/z={z:g}"] = {
                "by_seed": by_seed,
                "range_reaches_100_at_both_seed_slices": bool(
                    all(item["range_reaches_100_km_s"] for item in by_seed.values())
                ),
            }

    interpolation = []
    for displacement in OBSERVER_OFFSETS:
        for seed_scale in SEEDING_SCALES:
            for angle in INTERPOLATION_ANGLES:
                direct_events, _diagnostics = trace_events(
                    displacement, angle, (INTERPOLATION_REDSHIFT,), nonuniform=True
                )
                direct = project_event(
                    direct_events[INTERPOLATION_REDSHIFT], seed_scale,
                    nonuniform=True, node_count=24,
                )["projected_c_a1_mu_km_s"]
                estimate = interpolation_in_cosine(
                    projected_grid, float(displacement), float(seed_scale),
                    float(angle), INTERPOLATION_REDSHIFT,
                )
                error = abs(direct - estimate)
                interpolation.append({
                    "observer_offset_c_over_H0": float(displacement),
                    "seed_scale_factor": float(seed_scale),
                    "observer_alpha_degrees": float(angle),
                    "scatterer_redshift": INTERPOLATION_REDSHIFT,
                    "direct_projected_km_s": direct,
                    "interpolated_projected_km_s": estimate,
                    "absolute_error_km_s": error,
                    "limit_km_s": MAX_INTERPOLATION_ERROR_KM_S,
                    "passed": bool(error <= MAX_INTERPOLATION_ERROR_KM_S),
                })

    failures = []
    if metric_check["maximum_absolute_discrepancy"] >= P0025.DERIVATIVE_LIMIT:
        failures.append("P-0025 metric derivative validation")
    if not homogeneous["passed"]:
        failures.append("homogeneous spectral isotropy/angular momentum")
    if not all(row["passed"] for row in refinement):
        failures.append("12/24-node projection refinement")
    if not all(row["passed"] for row in central_limit):
        failures.append("d=1e-3 central limit")
    if not all(row["passed"] for row in interpolation):
        failures.append("linear-in-z/cos(alpha) interpolation")
    return {
        "protocol": "P-0061",
        "scope": "synthetic off-center projection of a prescribed P-0053 radiation dipole; no observed cluster temperatures or sky-axis fit",
        "units": "c=H0=1 for coordinates; projected c*a1*mu in km/s",
        "conventions": {
            "observer_angle": "alpha is the initial angle from the observer's outward radial direction",
            "scatterer_local_look_direction": "mu=P/(A*W), evaluated from the dense P-0025 geodesic at the requested redshift",
            "projection": "c*a1(r,t)*mu; P-0053 a1 is computed on the same prescribed seed slice at each scatterer event",
            "P0025_solver_tolerances": OFFAXIS.TOLERANCE,
            "P0053_primary_nodes": 24,
            "P0053_primary_tolerances": P0053.STRICT_TOLERANCE,
        },
        "observer_offsets_c_over_H0": list(OBSERVER_OFFSETS),
        "observer_angles_degrees_from_outward": list(ANGLES_DEGREES),
        "target_redshifts": list(TARGET_REDSHIFTS),
        "seed_scale_factors": list(SEEDING_SCALES),
        "metric_checks": {"p0025_derivatives": metric_check, "p0025_p0053_shared_metric": shared_metric_check},
        "homogeneous_controls": homogeneous,
        "trajectory_checks": trajectory_checks,
        "projected_grid": [
            {"observer_offset_c_over_H0": d, "seed_scale_factor": seed,
             "observer_alpha_degrees": alpha, "scatterer_redshift": z,
             **projected_grid[(d, seed, alpha, z)],
             "coordinate_time": events[(d, alpha, z)]["coordinate_time"],
             "scatterer_radius_c_over_H0": events[(d, alpha, z)]["radius"],
             "normalized_null_residual": events[(d, alpha, z)]["normalized_null_residual"]}
            for d in OBSERVER_OFFSETS for seed in SEEDING_SCALES
            for alpha in ANGLES_DEGREES for z in TARGET_REDSHIFTS
        ],
        "node_refinement": {"checks": refinement, "all_passed": all(row["passed"] for row in refinement)},
        "central_limit": {"reference_source": "I-0060 seed 0.01, z=0.5 central dipole table value",
                          "checks": central_limit, "all_passed": all(row["passed"] for row in central_limit)},
        "angular_ranges_at_z_0p3_and_0p75": angular_ranges,
        "interpolation_check": {"rule": "bilinear in z and cos(observer alpha)",
                                "maximum_error_km_s": MAX_INTERPOLATION_ERROR_KM_S,
                                "checks": interpolation,
                                "all_passed": all(row["passed"] for row in interpolation)},
        "first_failing_gate": failures[0] if failures else None,
        "all_checks_passed": not failures,
        "runtime_seconds": float(time.perf_counter() - started),
    }


def self_test() -> dict[str, Any]:
    started = time.perf_counter()
    metric_check = metric_provider_check()
    derivative_check = P0025.verify_metric_derivatives()
    homogeneous = homogeneous_controls()

    # One deliberately off-grid fixture checks the nonuniform ray-to-radiation
    # handoff without evaluating any point from the frozen P-0061 grid.
    diagnostic_events, diagnostic_ray = trace_events(0.07, 45.0, (0.2,), nonuniform=True)
    diagnostic = project_event(
        diagnostic_events[0.2], 0.015, nonuniform=True,
        node_count=8, rtol=P0053.STANDARD_TOLERANCE["rtol"],
        atol=P0053.STANDARD_TOLERANCE["atol"],
    )
    require(math.isfinite(diagnostic["projected_c_a1_mu_km_s"]),
            "tiny nonuniform diagnostic", "projected coefficient is not finite")
    require(diagnostic_ray["max_normalized_null_constraint_residual"] <= MAX_NULL_RESIDUAL,
            "tiny nonuniform diagnostic null constraint",
            f"residual={diagnostic_ray['max_normalized_null_constraint_residual']}")
    legacy_diagnostic = P0053.compute_angular_distribution(
        diagnostic_events[0.2]["coordinate_time"],
        diagnostic_events[0.2]["radius"],
        8,
        CURVATURE.age_integral(0.015, 0.0),
        True,
        **P0053.STANDARD_TOLERANCE,
    )
    legacy_a1_difference = abs(legacy_diagnostic["dipole_coefficient"] - diagnostic["a1"])
    require(legacy_a1_difference <= max(1e-8, 1e-5 * abs(legacy_diagnostic["dipole_coefficient"])),
            "regularized-equation equivalence",
            f"legacy/new a1 difference={legacy_a1_difference}")

    near_events, near_ray = trace_events(0.1, 178.0, (0.1,), nonuniform=True)
    near_axis = project_event(
        near_events[0.1], 0.01, nonuniform=True, node_count=24,
        rtol=P0053.STRICT_TOLERANCE["rtol"], atol=P0053.STRICT_TOLERANCE["atol"],
    )
    require(near_axis["minimum_radius"] > 0.0,
            "near-axis positive radius", f"minimum radius={near_axis['minimum_radius']}")
    require(near_axis["max_angular_momentum_relative_error"] <= MAX_ANGULAR_MOMENTUM_ERROR,
            "near-axis angular-momentum conservation",
            f"error={near_axis['max_angular_momentum_relative_error']}")
    require(near_ray["max_normalized_null_constraint_residual"] <= MAX_NULL_RESIDUAL,
            "near-axis null normalization",
            f"error={near_ray['max_normalized_null_constraint_residual']}")

    return {
        "protocol": "P-0061",
        "scope": "synthetic controls only; frozen nonuniform grid and ACT temperatures not read",
        "metric_identity": metric_check,
        "p0025_metric_derivative_max_absolute_discrepancy": derivative_check["maximum_absolute_discrepancy"],
        "homogeneous_control": homogeneous,
        "tiny_off_grid_nonuniform_diagnostic": {
            "observer_offset_c_over_H0": 0.07,
            "observer_alpha_degrees": 45.0,
            "scatterer_redshift": 0.2,
            "seed_scale_factor": 0.015,
            **diagnostic,
            "trajectory_max_null_residual": diagnostic_ray["max_normalized_null_constraint_residual"],
            "legacy_p0053_a1": legacy_diagnostic["dipole_coefficient"],
            "regularized_a1_absolute_difference": legacy_a1_difference,
        },
        "near_axis_positive_radius_control": {
            "observer_offset_c_over_H0": 0.1,
            "observer_alpha_degrees": 178.0,
            "scatterer_redshift": 0.1,
            "seed_scale_factor": 0.01,
            **near_axis,
            "trajectory_max_null_residual": near_ray["max_normalized_null_constraint_residual"],
        },
        "frozen_nonuniform_grid_scored": False,
        "act_temperature_data_read": False,
        "runtime_seconds": float(time.perf_counter() - started),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="homogeneous and tiny diagnostic synthetic controls only")
    parser.add_argument("--score", action="store_true", help="run the frozen P-0061 synthetic grid")
    parser.add_argument("--progress", action="store_true", help="write offset/seed/angle progress to stderr during score")
    parser.add_argument("--output", type=Path, default=ROOT / "results/radial-offcenter-dipole.json")
    args = parser.parse_args()
    if not args.self_test and not args.score:
        parser.error("choose --self-test or --score")
    if args.self_test and args.score:
        parser.error("choose only one mode")
    try:
        result = self_test() if args.self_test else score(progress=args.progress)
    except GateFailure as error:
        result = {
            "protocol": "P-0061",
            "status": "failed_at_first_gate",
            "first_failing_gate": error.gate,
            "detail": error.detail,
            "frozen_nonuniform_grid_scored": False if args.self_test else None,
            "act_temperature_data_read": False,
        }
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    if args.score:
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"P-0061 completed; all_checks_passed={result['all_checks_passed']}; output={args.output}")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
