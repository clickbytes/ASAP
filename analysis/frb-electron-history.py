"""P-0103 uses localized FRB metadata to test fixed-template dispersion shape."""
import argparse
from collections import Counter
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import cholesky, solve_triangular

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/frb-electron-history-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs/frbsample_connor0924.csv"
METADATA = ("TNSname", "redshift", "redshift_type", "ra", "dec", "secure_host", "survey")
COLUMN_SCALE_PC_CM3 = 299792.458 / 70 * 1e6 * 2.2e-7


def read_metadata(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        reader = csv.DictReader(file)
        if not set(METADATA).issubset(reader.fieldnames or ()):
            raise ValueError("FRB source metadata missing")
        records = [{name: row[name].strip() for name in METADATA} for row in reader]
    keys = Counter(row["TNSname"].upper() for row in records)
    audit = Counter(native_rows=len(records))
    selected = []
    for row in records:
        name = row["TNSname"].upper()
        if not name or keys[name] != 1:
            audit["blank_or_duplicate_keys"] += 1
            continue
        if row["redshift_type"].lower() != "spec" or row["secure_host"].lower() != "yes":
            audit["host_quality"] += 1
            continue
        z, ra, dec = [float(row[key]) for key in ("redshift", "ra", "dec")]
        survey = row["survey"].strip()
        if not 0 <= ra < 360 or not -90 <= dec <= 90 or not survey:
            audit["invalid_coordinates_or_survey"] += 1
            continue
        if not .02 <= z <= 1.35:
            audit["redshift_range"] += 1
            continue
        selected.append((z, survey))
    selected.sort()
    audit["eligible"] = len(selected)
    return selected, dict(audit)


def flat_h(z):
    return np.sqrt(.3 * (1 + z) ** 3 + .7)


def model(solver, z_target, curved):
    def equations(z, state):
        t, r = state[:2]
        shell = solver.local_state(t, r, curved, "FRB cone")
        h = shell["H_parallel"]
        dr = 1 / ((1 + z) * shell["A"] * h)
        flat_scaling = (1 + z) ** 3
        trace = r ** 2 / (shell["areal_radius"] ** 2 * shell["R_r"]) if r else shell["R_r"] ** -3
        factor = COLUMN_SCALE_PC_CM3 / ((1 + z) ** 2 * h)
        return (-shell["A"] * dr, dr, factor * flat_scaling, factor * trace,
                factor * flat_scaling * z / (1 + z), factor * trace * z / (1 + z))

    result = solve_ivp(
        equations, (0, z_target[-1]), (solver.CURVATURE.age_integral(1.0, 0), 0, 0, 0, 0, 0),
        t_eval=z_target, method="DOP853", rtol=2e-11, atol=1e-13,
    )
    if not result.success or len(result.t) != len(z_target):
        raise ValueError("FRB cone integration incomplete")
    state = [solver.local_state(t, r, curved, "FRB nodal opacity") for t, r in zip(*result.y[:2])]
    ratio = np.array([s["H_parallel"] for s in state]) / flat_h(z_target)
    dust = np.array([r ** 2 / (s["areal_radius"] ** 2 * s["R_r"]) for s, r in zip(state, result.y[1])])
    density_ratio = dust / (1 + z_target) ** 3
    return dict(column_homogeneous=result.y[2], column_dust=result.y[3],
                evolution_homogeneous=result.y[4], evolution_dust=result.y[5],
                required_density_over_flat=ratio, actual_dust_density_over_flat=density_ratio)


def residual_norm(observed, covariance, columns):
    lower = cholesky(covariance, lower=True)
    target = solve_triangular(lower, observed, lower=True)
    if not columns:
        return float(np.linalg.norm(target))
    templates = solve_triangular(lower, np.column_stack(columns), lower=True)
    fit = np.linalg.lstsq(templates, target, rcond=1e-11)[0]
    return float(np.linalg.norm(target - templates @ fit))


def summarize(values):
    return dict(minimum=float(np.min(values)), median=float(np.median(values)),
                maximum=float(np.max(values)), maximum_absolute=float(np.max(np.abs(values))))


def design(selected, audit, solver, pins):
    z = np.array([row[0] for row in selected])
    survey = np.array([row[1] for row in selected])
    result = {"protocol": "P-0103", "metadata_counts": audit, "metadata_columns": METADATA,
              "measured_dispersion_outcomes_accessed": False, "source_pins": pins}
    if len(z) < 30:
        return {**result, "status": "blocked_by_host_support"}
    grid_z, inverse = np.unique(z, return_inverse=True)
    flat = model(solver, grid_z, False)
    curved = model(solver, grid_z, True)
    theory = np.array([quad(lambda zz: COLUMN_SCALE_PC_CM3 * (1 + zz) / flat_h(zz), 0, zz)[0]
                       for zz in grid_z])
    discrepancy = max(np.max(np.abs(flat[mode] - theory)) for mode in ("column_homogeneous", "column_dust"))
    if discrepancy > 1e-5:
        raise ValueError(f"homogeneous DM discrepancy exceeds 1e-5: {discrepancy}")
    base = flat["column_homogeneous"][inverse]
    base_evolution = flat["evolution_homogeneous"][inverse]
    nuisance = [base, np.ones_like(z), 1 / (1 + z)]
    sigma2 = 150 ** 2 * z / (1 + z) + (70 / (1 + z)) ** 2 + 20 ** 2
    approaches = {
        "diagonal": np.diag(sigma2),
        "survey_correlated": np.diag(sigma2) + 20 ** 2 * (survey[:, None] == survey),
    }
    scenarios = {}
    for electrons in ("homogeneous", "dust"):
        tested = curved[f"column_{electrons}"][inverse]
        tested_evolution = curved[f"evolution_{electrons}"][inverse]
        delta = tested - base
        scenarios[electrons] = {
            "raw_curved_minus_flat_pc_cm3": summarize(delta),
            "projected_norms": {
                key: {
                    "fixed": residual_norm(delta, cov, []),
                    "normalization_host_and_offset_free": residual_norm(tested, cov, nuisance),
                    "full_tilt_free": residual_norm(tested, cov, [*nuisance, base_evolution]),
                    "reciprocal_full_tilt_free": residual_norm(
                        base, cov, [tested, np.ones_like(z), 1 / (1 + z), tested_evolution]),
                } for key, cov in approaches.items()
            },
        }
    required, dust = (curved[key][inverse] for key in ("required_density_over_flat", "actual_dust_density_over_flat"))
    return {**result, "status": "scored", "redshift_summary": summarize(z),
            "survey_counts": dict(Counter(survey.tolist())),
            "flat_independent_quadrature_max_difference_pc_cm3": float(discrepancy),
            "required_matched_electron_density_relative_to_flat": summarize(required),
            "unadjusted_curved_dust_electron_density_relative_to_flat": summarize(dust),
            "fractional_reweighting_relative_to_curved_dust": summarize(required / dust - 1),
            "scenarios": scenarios,
            "full_dust_survey_correlated_gate_passes":
                scenarios["dust"]["projected_norms"]["survey_correlated"]["full_tilt_free"] >= 3}


def self_test():
    assert 941 < COLUMN_SCALE_PC_CM3 < 943
    assert flat_h(0) == 1
    base = np.array([1., 2., 4.])
    ones = np.ones(3)
    cov = np.eye(3) + .1 * ones[:, None] * ones
    assert residual_norm(2 * base + 3 * ones, cov, [base, ones]) < 1e-12
    assert residual_norm(base, cov, []) > 4
    h1, h2, electrons = np.array([1., 2.]), np.array([2., 3.]), np.array([2., 2.])
    assert np.allclose(electrons / h1, (electrons * h2 / h1) / h2)
    return 5


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    checks = self_test()
    if not args.score:
        print(f"{checks} synthetic assertions passed")
        return
    start = perf_counter()
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    spec = importlib.util.spec_from_file_location("p0103_remote", ROOT / "analysis/radial-remote-dipole.py")
    solver = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = solver
    spec.loader.exec_module(solver)
    selected, audit = read_metadata(DATA)
    result = design(selected, audit, solver, pins)
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
