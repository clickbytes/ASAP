"""P-0141. Numerical interpolation of drift in two synthetic radial metrics."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "results/radial-fixed-worldline-drift.json"
D = (0.1, 0.5)
S = (1.0, 0.65)
KNOTS = (30, 60, 90, 120, 150)
PROBES = (52.5, 82.5, 97.5, 127.5)
Z = (0.35, 0.45)
GRIDS = {"coarse": (0.3, 0.5), "fine": (0.3, 0.4, 0.5)}
C = 29979245800.0
spec = importlib.util.spec_from_file_location("rays", ROOT / "analysis/radial-fixed-worldline-drift.py")
rays = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rays)
base_profile = rays.curvature.curvature_profile


def configure(scale):
    # This imported provider is local to the current process. No historical file changes.
    def profile(r, nonuniform):
        k, dk, ddk = base_profile(r/scale, nonuniform)
        return k, dk/scale, ddk/(scale*scale)
    rays.curvature.curvature_profile = profile


def background(z):
    return C*rays.analytic_flat_drift(z)/(1+z)


def integrate(job):
    kind, scale, d, degrees, zs = job
    configure(scale)
    angle = math.radians(degrees)
    curved = kind != "flat"
    rows = []
    try:
        sources = rays.base_sources(d, angle, zs, curved)
        for z, source in zip(zs, sources, strict=True):
            row = rays.evaluate_source(d, angle, z, source, curved)
            rows.append(dict(kind=kind, scale=scale, **row))
    except Exception as exc:
        return rows, {"job": job, "error": repr(exc)}
    return rows, None


def observable(row):
    return [row["angular_rate_uas_per_year"], C*row["redshift_drift_per_decade"]/(1+row["base_redshift"])]


def interpolate(grid, knots, z, angles, subtract):
    """grid[redshift, angle, channel], with mu in uas/year and v in cm/s per decade."""
    field = np.array(grid, dtype=float, copy=True)
    field[:, :, 0] /= np.sin(np.radians(KNOTS))
    if subtract:
        field[:, :, 1] -= np.array([background(k) for k in knots])[:, None]
    x = -np.cos(np.radians(angles))
    interp = RegularGridInterpolator((knots, -np.cos(np.radians(KNOTS))), field)
    result = interp(np.column_stack((np.full(len(x), z), x)))
    result[:, 0] *= np.sin(np.radians(angles))
    if subtract:
        result[:, 1] += background(z)
    return result


def controls():
    diagnostics = {}
    for scale in S:
        configure(scale)
        diagnostics[str(scale)] = rays.curvature.verify_metric_derivatives()["maximum_absolute_discrepancy"]
        height, slope, _ = rays.curvature.curvature_profile(scale, True)
        assert abs(height-0.12/math.e)<1e-14 and slope == 0
    for knots in GRIDS.values():
        grid = [[[-math.sin(math.radians(a)), background(k)-math.cos(math.radians(a))]
                 for a in KNOTS] for k in knots]
        for k, expected in zip(knots, grid, strict=True):
            for sub in (False, True):
                np.testing.assert_allclose(interpolate(grid, knots, k, KNOTS, sub), expected, atol=1e-13, rtol=0)
        for z in Z:
            target = np.column_stack((-np.sin(np.radians(PROBES)), background(z)-np.cos(np.radians(PROBES))))
            np.testing.assert_allclose(interpolate(grid, knots, z, PROBES, True), target, atol=1e-13, rtol=0)
            flat = [[[0, background(k)] for a in KNOTS] for k in knots]
            np.testing.assert_allclose(interpolate(flat, knots, z, PROBES, True)[:, 1], background(z), atol=1e-13)
    return diagnostics


def collect(rows):
    expected = {(kind, s, d, a, z) for s in S for d in D
                for kind, angles, zs in [("node", KNOTS, GRIDS["fine"]), ("probe", PROBES, Z)]
                for a in angles for z in zs}
    expected |= {("flat", 1.0, d, 82.5, z) for d in D for z in Z}
    keys = [(r["kind"], r["scale"], r["displacement_c_over_H0"], round(r["angle_degrees"], 8),
             r["base_redshift"]) for r in rows]
    if len(keys) != len(expected) or set(keys) != expected:
        raise ValueError("Incomplete or duplicated design")
    if not all(r["refinement"]["passed"] and
               (r["kind"] != "flat" or r["homogeneous_control"]["passed"]) for r in rows):
        raise ValueError("Failed time-step or homogeneous control")
    return dict(zip(keys, map(observable, rows), strict=True))


def stats(e):
    return {"rms": float(np.sqrt(np.mean(e**2))), "max_abs": float(np.max(np.abs(e)))}


def compare(rows):
    obs = collect(rows)
    cases = []
    for s in S:
        for z in Z:
            truth = np.array([[obs["probe", s, d, a, z] for a in PROBES] for d in D])
            case = {"scale": s, "z": z}
            for name, knots in GRIDS.items():
                reference = None
                for sub in (False, True):
                    predicted = []
                    for d in D:
                        grid = [[obs["node", s, d, a, k] for a in KNOTS] for k in knots]
                        predicted.append(interpolate(grid, knots, z, PROBES, sub))
                    error = np.asarray(predicted)-truth
                    v = error[:, :, 1]
                    means = v.mean(axis=1)
                    centered = v - means[:, None]
                    if sub:
                        np.testing.assert_allclose(centered, reference, atol=1e-11, rtol=0)
                    else:
                        reference = centered
                    case[name + ("_reference" if sub else "")] = {
                        "angular": stats(error[:, :, 0]), "raw": stats(v), "centered": stats(centered),
                        "mean_v_by_offset": means.tolist(), "errors": error.tolist()}
            cases.append(case)
    return {"cases": cases,
            "reference_beats_coarse_all": all(c["coarse_reference"]["raw"]["rms"] < c["coarse"]["raw"]["rms"] for c in cases),
            "fine_beats_coarse_all": all(c["fine"]["raw"]["rms"] < c["coarse"]["raw"]["rms"] for c in cases),
            "max_mu_step_change": max(r["refinement"]["angular_difference_uas_per_year"] for r in rows),
            "max_v_step_change": max(C*r["refinement"]["redshift_difference_per_decade"]/(1+r["base_redshift"]) for r in rows),
            "reported_root_failures": sum(not h[k]["root_reported_success"] for r in rows for h in r["half_steps"] for k in ("minus","plus"))}


def execute(workers, out):
    payload = FIXTURE.read_bytes().replace(b"\r\n", b"\n")
    digest = hashlib.sha256(payload).hexdigest()
    assert digest == "ef7ae255960fa69ec21fdbb499ed226f38ce27726f9d5acd4096960ca22b3471"
    out["fixture_sha256_lf"] = digest
    rows = [dict(kind="node", scale=1., **r) for r in json.loads(payload)["curvature"]
            if r["base_redshift"] in GRIDS["coarse"]]
    jobs = [("node", s, d, a, (.4,) if s == 1. else GRIDS["fine"]) for s in S for d in D for a in KNOTS]
    jobs += [("probe", s, d, a, Z) for s in S for d in D for a in PROBES]
    out.update(rows=rows, failures=[], workers=workers)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for batch in ([("flat",1.,d,82.5,Z) for d in D], jobs):
            for result, failure in pool.map(integrate, batch):
                rows.extend(result)
                if failure:
                    out["failures"].append(failure)
            if out["failures"] or not all(r["refinement"]["passed"] and
                    (r["kind"]!="flat" or r["homogeneous_control"]["passed"]) for r in rows):
                return
    out["comparison"] = compare(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--score", action="store_true")
    mode.add_argument("--check", action="store_true")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    start = time.perf_counter()
    out = dict(protocol="P-0141", synthetic=True, metric_derivative_errors=controls(),
               angular_unit="microarcseconds/year", velocity_unit="cm/s per decade",
               order="d=0.1 then 0.5, increasing probe angles, mu then v, prediction minus direct")
    if args.score:
        execute(args.workers, out)
    elif args.check:
        saved = json.loads((ROOT / "results/redshift-grid.json").read_text())
        actual = compare(saved["rows"])
        for case, stored in zip(actual["cases"], saved["comparison"]["cases"], strict=True):
            for name in ("coarse","coarse_reference","fine","fine_reference"):
                np.testing.assert_allclose(case[name]["errors"],stored[name]["errors"],atol=1e-11,rtol=0)
        out["replay"] = True
    out["runtime_seconds"] = time.perf_counter()-start
    print(json.dumps(out, indent=2, allow_nan=False))
    if args.score and "comparison" not in out:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
