"""P-0077 angular and redshift drifts of comoving endpoints in ΛLTB."""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import root


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("curvature_offaxis", Path(__file__).with_name("curvature-offaxis.py"))
curvature = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = curvature
spec.loader.exec_module(curvature)
ray = curvature.OFFAXIS
OMEGA_M = curvature.OMEGA_M
H0_PER_YEAR = 70.0 * 31557600.0 / 3.0856775814913673e19
UAS_PER_RADIAN = 180.0 / math.pi * 3600e6
STEPS = (1e-3, 5e-4, 2.5e-4)
OFFSETS = (0.1, 0.5)
ANGLES = (30, 60, 90, 120, 150)
REDSHIFTS = (0.1, 0.3, 0.5, 0.75, 1.0)
TOL = {"rtol": 1e-11, "atol": 1e-13}
OUTPUT = ROOT / ".git/asap-session-inputs/radial-fixed-worldline-drift.json"


def integrate(displacement, angle, observer_time, nonuniform, **terminal):
    return ray.integrate_offaxis_ray(displacement, angle, OMEGA_M, nonuniform,
                                    state_provider=curvature.offaxis_metric_state,
                                    observer_time=observer_time, **TOL, **terminal)


def base_sources(displacement, angle, redshifts, nonuniform):
    t0 = ray.CENTRAL.age_at_scale_factor_one(OMEGA_M)
    trajectory = integrate(displacement, angle, t0, nonuniform, target_redshifts=np.asarray(redshifts))
    sources = []
    for z in redshifts:
        affine = ray.affine_at_redshift(trajectory, z)
        endpoint = trajectory["solution"].sol(affine)
        sources.append((t0, affine, np.asarray(endpoint[1:3])))
    if trajectory["diagnostics"]["max_normalized_null_constraint_residual"] > 1e-7:
        raise ValueError("reference light cone failed null constraint")
    return sources


def continue_worldline(displacement, angle0, affine0, endpoint, observer_time, nonuniform):
    last_draw = None

    def residual(parameters):
        nonlocal last_draw
        angle, affine = parameters
        trial = integrate(displacement, angle, observer_time, nonuniform, final_affine=affine)
        y = trial["solution"].y[:, -1]
        last_draw = (np.array(parameters), trial, y)
        return y[1:3] - endpoint

    fit = root(residual, np.array([angle0, affine0]), method="hybr", options={"xtol": 1e-10})
    if last_draw is None or not np.array_equal(last_draw[0], fit.x):
        residual(fit.x)
    parameters, trajectory, y = last_draw
    mismatch = float(np.max(np.abs(y[1:3] - endpoint)))
    null_error = trajectory["diagnostics"]["max_normalized_null_constraint_residual"]
    if mismatch > 1e-10 or null_error > 1e-7 or not np.all(np.isfinite(parameters)):
        raise ValueError(f"fixed emitter solution failed: endpoint={mismatch:.3g}, null={null_error:.3g}")
    return {"angle_rad": float(parameters[0]), "affine": float(parameters[1]), "redshift": float(y[4] - 1),
            "endpoint_max_abs": mismatch, "null_max": float(null_error), "root_reported_success": bool(fit.success)}


def derivatives(minus, plus, h):
    angular = (plus["angle_rad"] - minus["angle_rad"]) / (2 * h) * H0_PER_YEAR * UAS_PER_RADIAN
    frequency = (plus["redshift"] - minus["redshift"]) / (2 * h) * H0_PER_YEAR * 10
    return angular, frequency


def analytic_flat_drift(z):
    expansion_ratio = math.sqrt(OMEGA_M * (1 + z) ** 3 + 1 - OMEGA_M)
    return 10 * H0_PER_YEAR * ((1 + z) - expansion_ratio)


def evaluate_source(displacement, angle, z, source, nonuniform):
    t0, affine0, endpoint = source
    rows = []
    for h in STEPS:
        minus = continue_worldline(displacement, angle, affine0, endpoint, t0 - h, nonuniform)
        plus = continue_worldline(displacement, angle, affine0, endpoint, t0 + h, nonuniform)
        for side in (minus, plus):
            side["angle_change_rad"] = side["angle_rad"] - angle
            side["affine_change"] = side["affine"] - affine0
        angular, redshift = derivatives(minus, plus, h)
        rows.append({"half_step": h, "minus": minus, "plus": plus,
                     "angular_rate_uas_per_year": angular, "redshift_drift_per_decade": redshift})
    fine, middle = rows[-1], rows[-2]
    drift, angular = fine["redshift_drift_per_decade"], fine["angular_rate_uas_per_year"]
    angular_difference = abs(angular - middle["angular_rate_uas_per_year"])
    drift_difference = abs(drift - middle["redshift_drift_per_decade"])
    result = {"displacement_c_over_H0": displacement, "angle_degrees": float(np.degrees(angle)),
              "base_redshift": z, "fixed_emitter_comoving": endpoint.tolist(),
              "base_affine": float(affine0), "angular_rate_uas_per_year": angular,
              "redshift_drift_per_decade": drift, "refinement": {
                  "angular_difference_uas_per_year": angular_difference,
                  "redshift_difference_per_decade": drift_difference,
                  "passed": angular_difference <= max(0.005, 0.01 * abs(angular))
                  and drift_difference <= max(1e-13, 0.01 * abs(drift))}, "half_steps": rows}
    if not nonuniform:
        flat = analytic_flat_drift(z)
        result["homogeneous_control"] = {"analytic_drift_per_decade": flat, "drift_error_per_decade": abs(drift - flat),
                                         "passed": abs(angular) <= 0.005 and abs(drift - flat) <= max(1e-13, 0.01 * abs(flat))}
    return result


def summarize(rows):
    angles = np.array([item["angle_degrees"] for item in rows])
    z = np.array([item["base_redshift"] for item in rows])
    angular = np.array([item["angular_rate_uas_per_year"] for item in rows])
    drift = np.array([item["redshift_drift_per_decade"] for item in rows])
    shape = np.sin(np.radians(angles))
    global_coeff = float(shape @ angular / (shape @ shape))
    global_residual = angular - global_coeff * shape
    by_z, per_z_residual = {}, np.zeros_like(angular)
    for epoch in np.unique(z):
        select = z == epoch
        angular_shape = shape[select]
        correction = float(angular_shape @ angular[select] / (angular_shape @ angular_shape))
        per_z_residual[select] = angular[select] - correction * angular_shape
        centered_drift = drift[select] - np.mean(drift[select])
        values = {round(a): float(v) for a, v in zip(angles[select], angular[select], strict=True)}
        by_z[str(epoch)] = {"dipole_sin_angle_amplitude_uas_per_year": correction,
                           "paired_30_minus_150_uas_per_year": values[30] - values[150],
                           "paired_60_minus_120_uas_per_year": values[60] - values[120],
                           "centered_redshift_drift_per_decade": centered_drift.tolist(),
                           "redshift_angular_range_per_decade": float(np.ptp(centered_drift))}
    rms = lambda values: float(np.sqrt(np.mean(values ** 2)))
    total = rms(angular)
    return {"raw_angular_rms_uas_per_year": total,
            "global_sin_angle_amplitude_uas_per_year": global_coeff,
            "global_dipole_subtracted_rms_uas_per_year": rms(global_residual),
            "global_dipole_subtracted_fraction": rms(global_residual) / total if total else None,
            "redshift_dependent_dipole_subtracted_rms_uas_per_year": rms(per_z_residual),
            "redshift_dependent_dipole_subtracted_fraction": rms(per_z_residual) / total if total else None,
            "by_redshift": by_z}


def trajectory_grid(nonuniform, redshifts):
    output = []
    for d in OFFSETS:
        for angle_deg in ANGLES:
            angle = math.radians(angle_deg)
            sources = base_sources(d, angle, redshifts, nonuniform)
            output.extend(evaluate_source(d, angle, z, source, nonuniform)
                          for z, source in zip(redshifts, sources, strict=True))
    return output


def self_test():
    angular, frequency = derivatives({"angle_rad": 0.4, "redshift": 1.1},
                                     {"angle_rad": 0.6, "redshift": 1.3}, 0.1)
    assert math.isclose(angular, H0_PER_YEAR * UAS_PER_RADIAN, rel_tol=1e-14)
    assert math.isclose(frequency, 10 * H0_PER_YEAR, rel_tol=1e-14)
    assert analytic_flat_drift(0) == 0 and analytic_flat_drift(0.5) > 0
    angle, z = math.pi / 3, 0.5
    source = base_sources(0.1, angle, (z,), False)[0]
    result = evaluate_source(0.1, angle, z, source, False)
    assert result["homogeneous_control"]["passed"] and result["refinement"]["passed"]
    print("P-0077: four synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    self_test()
    if not args.score:
        return
    start = time.perf_counter()
    homogeneous = trajectory_grid(False, (0.1, 0.5, 1.0))
    assert all(row["homogeneous_control"]["passed"] and row["refinement"]["passed"] for row in homogeneous)
    fixture = trajectory_grid(True, REDSHIFTS)
    passed = all(row["refinement"]["passed"] for row in fixture)
    report = {"protocol": "P-0077", "scope": "fixed synthetic comoving sources; no observed proper motions",
              "time_unit_conversion_H0_per_year": H0_PER_YEAR, "angular_conversion_uas_per_rad": UAS_PER_RADIAN,
              "half_steps_H0_inverse": STEPS, "homogeneous": homogeneous, "curvature": fixture,
              "refinement_passed": passed, "geometry_summary": {
                  str(d): summarize([row for row in fixture if row["displacement_c_over_H0"] == d])
                  for d in OFFSETS} if passed else None, "runtime_seconds": time.perf_counter() - start}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
