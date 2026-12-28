"""P-0033 fixed-worldline redshift drift in prescribed radial metrics."""

import importlib.util
import json
import math
from pathlib import Path

from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def load_neighbor(filename):
    path = Path(__file__).with_name(filename)
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CENTRAL = load_neighbor("central-ltb.py")
CURVED = load_neighbor("curvature-ltb.py")
OMEGA_M = 0.3
OMEGA_LAMBDA = 0.7
REDSHIFTS = (0.1, 0.5, 1.0, 1.5)
PATHS = (("central", 0.0, 1), ("outward", 0.5, 1), ("inward", 0.5, -1))
H0_PER_SECOND = 70.0 / 3.0856775814913673e19
SPEED_CONVERSION = 299_792_458 * 100 * H0_PER_SECOND * 20 * 365.25 * 86400


def radial_metric(r, time, fixture):
    if fixture == "curvature":
        areal, radial, _, radial_t, metric = CURVED.shell_state(time, r, True)
        scale = areal / r if r else CENTRAL.scale_factor_and_derivatives(time, OMEGA_M)[0]
    else:
        shell = CENTRAL.radial_state(r, time, OMEGA_M, fixture == "bang_time")
        scale = shell["scale_factor"]
        radial = shell["R_r"]
        radial_t = shell["R_tr"]
        metric = 1.0
    metric_root = math.sqrt(metric)
    radial_tt = radial * (OMEGA_M / scale**3 + OMEGA_LAMBDA) - 1.5 * OMEGA_M / scale**2
    return radial / metric_root, radial_t / metric_root, radial_tt / metric_root


def trace(fixture, offset, sign, observer_time, end=None):
    def rhs(s, state):
        a, a_t, a_tt = radial_metric(abs(offset + sign * s), state[0], fixture)
        tangent = state[2]
        return -a, a_t, -a_t * tangent, a_tt * tangent

    def target(_s, state):
        return state[1] - math.log1p(REDSHIFTS[-1])

    target.terminal = True
    target.direction = 1
    solution = solve_ivp(
        rhs, (0, 2.0 if end is None else end), (observer_time, 0, 1, 0),
        method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True,
        events=target if end is None else None,
    )
    if not solution.success or (end is None and len(solution.t_events[0]) != 1):
        raise ValueError(f"{fixture} ray did not reach its declared endpoint")
    if any(right <= left for left, right in zip(solution.y[1], solution.y[1, 1:])):
        raise ValueError(f"{fixture} ray failed the monotonic redshift guard")
    return solution


def run():
    observer_time = CENTRAL.age_at_scale_factor_one(OMEGA_M)
    result = {}
    errors = {"homogeneous": 0.0, "fixed_source_refinement": 0.0, "time_ratio": 0.0}
    for fixture in ("homogeneous", "bang_time", "curvature"):
        paths = {}
        for path, offset, sign in PATHS:
            baseline = trace(fixture, offset, sign, observer_time)
            rows = []
            for z in REDSHIFTS:
                root = (baseline.t[-1] if z == REDSHIFTS[-1] else brentq(
                    lambda s: baseline.sol(s)[1] - math.log1p(z), 0, baseline.t[-1],
                    xtol=1e-14,
                ))
                t, log_redshift, tangent, drift = baseline.sol(root)
                estimate = {}
                for step in (1e-4, 5e-5):
                    low = trace(fixture, offset, sign, observer_time - step, root)
                    high = trace(fixture, offset, sign, observer_time + step, root)
                    estimate[f"{step:.0e}"] = (high.y[1, -1] - low.y[1, -1]) / (2 * step)
                errors["fixed_source_refinement"] = max(
                    errors["fixed_source_refinement"], abs(estimate["5e-05"] - drift)
                )
                errors["time_ratio"] = max(errors["time_ratio"], abs(tangent * math.exp(log_redshift) - 1))
                if fixture == "homogeneous":
                    expected = 1 - math.sqrt(OMEGA_M * (1 + z)**3 + OMEGA_LAMBDA) / (1 + z)
                    errors["homogeneous"] = max(errors["homogeneous"], abs(expected - drift))
                rows.append({
                    "initial_redshift": z,
                    "signed_comoving_source_c_over_H0": offset + sign * root,
                    "emission_coordinate_time_H0_inverse": t,
                    "drift_per_H0": drift,
                    "fixed_source_finite_difference_per_H0": estimate,
                    "illustrative_20_year_shift_cm_per_s": drift * SPEED_CONVERSION,
                })
            paths[path] = rows
        result[fixture] = paths
    assert errors["homogeneous"] < 1e-8
    assert errors["time_ratio"] < 1e-8
    assert errors["fixed_source_refinement"] < 1e-6
    return {
        "protocol": "P-0033",
        "scope": "Prescribed toy metrics, no fitted parameters or observed redshift drift",
        "drift_definition": "d ln(1+z) / d(H0 time) at fixed signed comoving source coordinate",
        "omega_m": OMEGA_M,
        "omega_lambda": OMEGA_LAMBDA,
        "observer_time_H0_inverse": observer_time,
        "conversion_cm_per_s_per_drift_unit": SPEED_CONVERSION,
        "max_absolute_verification_errors": errors,
        "profiles": result,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
