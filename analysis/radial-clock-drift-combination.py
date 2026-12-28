"""Verify P-0038 drift and differential proper-time closure in radial fixtures."""

import importlib.util
import json
import math
from pathlib import Path

from scipy.integrate import quad


ROOT = Path(__file__).resolve().parents[1]
path = Path(__file__).with_name("radial-redshift-drift.py")
spec = importlib.util.spec_from_file_location(path.stem, path)
drift = importlib.util.module_from_spec(spec)
spec.loader.exec_module(drift)
YEARS_PER_H0 = 1 / (drift.H0_PER_SECOND * 365.25 * 86400)


def longitudinal_expansion(radius, time, fixture):
    a, a_t, _ = drift.radial_metric(abs(radius), time, fixture)
    return a_t / a


def integrated_gradient(baseline, distance, offset, sign, fixture, step):
    def integrand(s):
        time, log_redshift, *_ = baseline.sol(s)
        position = offset + sign * s
        hi = longitudinal_expansion(position + sign * step, time, fixture)
        lo = longitudinal_expansion(position - sign * step, time, fixture)
        return (hi - lo) / (2 * step) * math.exp(-log_redshift)

    center = [offset] if sign == -1 and 0 < offset < distance else []
    return quad(integrand, 0, distance, points=center, epsabs=1e-10, epsrel=1e-8)[0]


def run():
    archive_path = ROOT / "results/radial-redshift-drift.json"
    archive = json.loads(archive_path.read_text(encoding="utf-8"))
    observer_time = archive["observer_time_H0_inverse"]
    profiles = {}
    errors = {"homogeneous_zero": 0.0, "integral_identity": 0.0, "formation_cancellation": 0.0}
    for fixture, paths in archive["profiles"].items():
        profiles[fixture] = {}
        for name, offset, sign in drift.PATHS:
            baseline = drift.trace(fixture, offset, sign, observer_time)
            local = longitudinal_expansion(offset, observer_time, fixture)
            rows = []
            for record in paths[name]:
                z = record["initial_redshift"]
                signed_radius = record["signed_comoving_source_c_over_H0"]
                source_h = longitudinal_expansion(signed_radius, record["emission_coordinate_time_H0_inverse"], fixture)
                k = record["drift_per_H0"] + source_h / (1 + z) - local
                distance = (signed_radius - offset) / sign
                integrals = {
                    f"{step:.0e}": integrated_gradient(baseline, distance, offset, sign, fixture, step)
                    for step in (1e-4, 5e-5)
                }
                errors["integral_identity"] = max(errors["integral_identity"], abs(k - integrals["5e-05"]))
                if fixture == "homogeneous":
                    errors["homogeneous_zero"] = max(errors["homogeneous_zero"], abs(k))
                fractional = k * (1 + z) / source_h
                formation_by_time = -fractional / (1 - fractional)
                apparent_h = source_h / (1 - formation_by_time)
                canceled = record["drift_per_H0"] + apparent_h / (1 + z) - local
                errors["formation_cancellation"] = max(errors["formation_cancellation"], abs(canceled))
                rows.append({
                    "redshift": z,
                    "emission_H_over_H0": source_h,
                    "observer_H_over_H0": local,
                    "closure_residual_over_H0": k,
                    "integrated_gradient_over_H0": integrals,
                    "emission_H_fractional_offset_to_mimic_residual": fractional,
                    "maximum_emission_H_sigma_for_3sigma_km_s_Mpc": abs(k) * (1 + z) * 70 / 3,
                    "formation_time_gradient_to_cancel_Gyr_per_redshift": -formation_by_time / ((1 + z) * source_h) * YEARS_PER_H0 / 1e9,
                })
            profiles[fixture][name] = rows
    assert errors["homogeneous_zero"] < 1e-8
    assert errors["integral_identity"] < 1e-7
    assert errors["formation_cancellation"] < 1e-12
    return {"protocol": "P-0038", "drift_source": archive_path.name,
            "max_absolute_errors": errors, "profiles": profiles}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
