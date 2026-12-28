"""Numerical audit of P-0136. Same templates, nuisance columns and covariance."""
import json
import runpy
from pathlib import Path
import time

import numpy as np

here = Path(__file__).resolve().parent
root = here.parents[1]


def audit():
    # Keep D02's definitions but whiten dimensionless sums and differences
    # analytically. Every sampled angle has five redshifts. Per-angle
    # calibration contributes variance five along each normalized mean.
    solver = runpy.run_path(str(here / "02/verify-paired-drift.py"))
    fixture = json.loads((root / "results/radial-fixed-worldline-drift.json").read_text())
    primary = json.loads((here / "05/paired-drift.json").read_text())
    errors = []
    for row in primary["cases"]:
        samples = [v for v in fixture["curvature"] if v["displacement_c_over_H0"] == row["offset"]]
        a = np.deg2rad([v["angle_degrees"] for v in samples])
        z = np.array([v["base_redshift"] for v in samples])
        y = np.r_[[v["angular_rate_uas_per_year"] for v in samples],
                  [solver["C"]*v["redshift_drift_per_decade"]/(1+v["base_redshift"]) for v in samples]]
        sa, sv = row["angular_sd_uas_yr"], row["velocity_sd_cm_s_decade"]
        rho, cal = row["rho"], row["calibration"]
        cov, linked, split, _, _ = solver["inputs"](a, z, sa, sv, rho, cal, fixture["angular_conversion_uas_per_rad"])
        eye = np.eye(len(a))
        mean = (a[:, None] == a[None, :])/5
        assert np.allclose(mean @ mean, mean)
        def part(v):
            return (eye-mean)/np.sqrt(v) + mean/np.sqrt(v+5*int(cal))
        plus, minus = part(1+rho), part(1-rho)
        w = np.block([[plus/sa, plus/sv], [minus/sa, -minus/sv]]) / np.sqrt(2)
        assert np.max(abs(w @ cov @ w.T - np.eye(len(y)))) < 1e-12
        for key, columns in (("linked_norm", linked), ("split_norm", split)):
            design = w @ columns
            q, r = np.linalg.qr(design / np.linalg.norm(design, axis=0))
            assert np.min(np.abs(np.diag(r))) > 1e-9
            whitened = w @ y
            value = np.linalg.norm(whitened - q @ (q.T @ whitened))
            errors.append(abs(value-row[key])/row[key])
    assert len(errors) == 216 and max(errors) < 1e-9
    return {"protocol": "P-0136", "scope": "same-design numerical audit",
            "joint_norms": len(errors), "maximum_relative_error_vs_primary": float(max(errors))}


if __name__ == "__main__":
    start = time.perf_counter()
    result = audit()
    result["runtime_seconds"] = time.perf_counter()-start
    print(json.dumps(result, indent=2))
