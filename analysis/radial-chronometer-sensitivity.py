"""Outcome-free P-0044 forecast using the published chronometer error recipe."""

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / ".git/asap-session-inputs"
path = Path(__file__).with_name("radial-clock-drift-combination.py")
spec = importlib.util.spec_from_file_location(path.stem, path)
closure = importlib.util.module_from_spec(spec)
spec.loader.exec_module(closure)
DRIFT = closure.drift


def template(redshifts, fixture):
    observer_time = DRIFT.CENTRAL.age_at_scale_factor_one(DRIFT.OMEGA_M)
    ray = DRIFT.trace(fixture, 0, 1, observer_time)
    local = closure.longitudinal_expansion(0, observer_time, fixture)
    residuals = []
    for z in redshifts:
        s = brentq(lambda distance: ray.sol(distance)[1] - math.log1p(z), 0, ray.t[-1], xtol=1e-14)
        time, _, _, b = ray.sol(s)
        emission = closure.longitudinal_expansion(s, time, fixture)
        residuals.append(70 * ((1 + z) * (b - local) + emission))
    return np.asarray(residuals)


def run():
    time_table = INPUT / "cc-moresco-Hz.dat"
    systematics = INPUT / "cc-moresco-sys.dat"
    method = INPUT / "cc-moresco-covariance.ipynb"
    z, statistical = np.loadtxt(time_table, delimiter=",", usecols=(0, 2), unpack=True)
    assert len(z) == 15
    kept = (z >= 0.1) & (z <= 1.5)
    z, statistical = z[kept], statistical[kept]
    sys_z, imf, sps = np.loadtxt(systematics, usecols=(0, 1, 4), unpack=True)
    if not np.all(np.diff(sys_z) > 0) or not np.all(statistical > 0):
        raise ValueError("Unexpected systematic grid ordering or nonpositive measurement error")
    h_fiducial = 70 * np.sqrt(0.3 * (1 + z)**3 + 0.7)
    imf_effect = h_fiducial * np.interp(z, sys_z, imf) / 100
    sps_effect = h_fiducial * np.interp(z, sys_z, sps) / 100
    base = np.diag(statistical**2) + np.outer(imf_effect, imf_effect) + np.outer(sps_effect, sps_effect)
    local = (1 + z)[:, None]
    local_age = np.column_stack((1 + z, (1 + z) * (h_fiducial / 70)**2))
    models = {}
    for fixture in ("homogeneous", "bang_time", "curvature"):
        signal = template(z, fixture)
        if fixture == "homogeneous":
            assert np.max(np.abs(signal)) < 1e-8
        designs = {}
        previous = np.full(3, np.inf)
        for drift_noise in (0, 0.25, 1):
            drift_error = 70 * (1 + z) * drift_noise / DRIFT.SPEED_CONVERSION
            covariance = base + np.diag(drift_error**2)
            factor = cholesky(covariance, lower=True)
            whitened = solve_triangular(factor, signal, lower=True)
            norms = [float(np.linalg.norm(whitened))]
            for columns in (local, local_age):
                projected = solve_triangular(factor, columns, lower=True)
                coef, _, rank, _ = np.linalg.lstsq(projected, whitened, rcond=None)
                assert rank == columns.shape[1]
                norms.append(float(np.linalg.norm(whitened - projected @ coef)))
            assert np.all(np.diff(norms) <= 1e-10)
            assert np.all(np.asarray(norms) <= previous + 1e-10)
            previous = np.asarray(norms)
            designs[str(drift_noise)] = dict(zip(("fixed", "free_local_H", "free_local_H_and_formation_derivative"), norms))
        models[fixture] = {"signal_km_s_Mpc": signal.tolist(), "whitened_norm_by_drift_noise": designs}
    return {
        "protocol": "P-0044",
        "scope": "Conditional central design. Catalogue H outcome column unused",
        "redshifts": z.tolist(),
        "source_sha256": {file.name: hashlib.sha256(file.read_bytes()).hexdigest() for file in (time_table, systematics, method)},
        "models": models,
        "comparison_threshold": 3,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
