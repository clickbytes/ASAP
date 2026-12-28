"""P-0095, second-order Thomson mixing on the supported central light-cone slice."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/radial-thomson-mixing-input-hashes.json"
REDSHIFTS = (0.1, 0.3, 0.5, 1.0)
SEEDS = (0.01, 0.02)
DENSITIES_CM3 = (1e-7, 2.2e-7, 4e-7)
FIRAS_LIMIT = 1.5e-5
OPTICAL_DEPTH_FACTOR_CM3 = 6.6524587321e-25 * (299792.458 / 70) * 3.08567758149e24


def thomson_moment(temperatures, reference, nodes, weights):
    kernel = 3 / 8 * (1 + nodes ** 2)
    if not np.isclose(weights @ kernel, 1.0, atol=1e-13, rtol=0.0):
        raise ValueError("Thomson kernel is not normalized")
    return float(0.5 * (weights @ (kernel * (temperatures / reference - 1) ** 2)))


def integrate(y, z=REDSHIFTS):
    z = np.asarray(z)
    y = np.asarray(y)
    if not np.all(np.isfinite(y) & (y >= 0.0)):
        raise ValueError("integrand must be finite and nonnegative")
    return {
        "trapezoid": float(np.diff(z) @ (y[1:] + y[:-1]) / 2),
        "pchip": float(PchipInterpolator(z, y).integrate(z[0], z[-1])),
    }


def temperature_moment(sample, reference):
    nodes, weights = np.polynomial.legendre.leggauss(sample["node_count"])
    if not np.allclose(nodes, sample["mu_nodes"], atol=1e-14, rtol=0.0):
        raise ValueError("saved angular quadrature nodes mismatch")
    return thomson_moment(np.asarray(sample["temperature_samples_over_seed"]), reference, nodes, weights)


def analyze_node(row, solver, nonuniform):
    z = row["redshift"]
    t = row["scatterer_coordinate_time"]
    radius = row["scatterer_comoving_radius_c_over_H0"]
    seed_time = row["seed_coordinate_time"]
    axial = solver.integrate_radial_ray(t, radius, 1, seed_time, nonuniform, **solver.STRICT_TOLERANCE)
    temperature = axial["temperature_over_seed"]
    values = {key: temperature_moment(sample, temperature) for key, sample in row["angular_runs"].items()}
    reference = values["nodes_24_strict"]
    differences = {key: abs(value - reference) for key, value in values.items() if key != "nodes_24_strict"}
    if any(error > max(0.03 * reference, 1e-10) for error in differences.values()):
        raise ValueError(f"angular-mixing convergence gate failed at z={z}: {differences}")
    beta = row["angular_runs"]["nodes_24_strict"]["dipole_coefficient"]
    state = solver.local_state(t, radius, nonuniform, "Thomson opacity along a central ray")
    if state["H_parallel"] <= 0 or state["areal_radius"] <= 0:
        raise ValueError("nonpositive H_parallel or areal radius")
    return {
        "redshift": z,
        "y_per_unit_optical_depth": reference,
        "converged_moment_differences": differences,
        "dipole_approximation_y_per_unit_optical_depth": 0.7 * beta ** 2,
        "axial_temperature_over_seed": temperature,
        "hparallel_over_h0": float(state["H_parallel"]),
        "fixture_density_over_background_present": radius ** 2 / (state["areal_radius"] ** 2 * state["R_r"]),
    }


def mechanism(nodes, density_zeros, fill):
    rows = []
    z = np.array([node["redshift"] for node in nodes])
    h = np.array([node["hparallel_over_h0"] for node in nodes])
    exact = np.array([node["y_per_unit_optical_depth"] for node in nodes])
    dipole = np.array([node["dipole_approximation_y_per_unit_optical_depth"] for node in nodes])
    for n0 in density_zeros:
        tau = OPTICAL_DEPTH_FACTOR_CM3 * n0 * fill / ((1 + z) * h)
        y = integrate(tau * exact)
        rows.append({
            "electron_density_reference_cm3": n0,
            "slice_optical_depth": integrate(tau),
            "slice_y": y,
            "slice_y_dipole": integrate(tau * dipole),
            "firas_bound_fraction": y["trapezoid"] / FIRAS_LIMIT,
            "n0_required_cm3_for_slice_at_limit": FIRAS_LIMIT / y["trapezoid"] * n0 if y["trapezoid"] else None,
        })
    return rows


def analyze_fixture(fixture, solver, nonuniform):
    output = []
    for seed in SEEDS:
        rows = sorted(
            (row for row in fixture["scatterer_results"] if row["seed_scale_factor"] == seed),
            key=lambda row: row["redshift"],
        )
        if tuple(row["redshift"] for row in rows) != REDSHIFTS:
            raise ValueError(f"fixture has wrong central ray support for seed {seed}")
        nodes = [analyze_node(row, solver, nonuniform) for row in rows]
        output.append({
            "seed_scale_factor": seed,
            "nodal_results": nodes,
            "homogeneous_electron_scaling": mechanism(nodes, DENSITIES_CM3, (1 + np.array(REDSHIFTS)) ** 3),
            "mass_gauge_electron_scaling": mechanism(nodes, DENSITIES_CM3,
                np.array([row["fixture_density_over_background_present"] for row in nodes])),
        })
    return output


def self_test():
    mu, weights = np.polynomial.legendre.leggauss(24)
    assert thomson_moment(np.ones(24), 1.0, mu, weights) == 0
    beta = 1e-6
    numerical = thomson_moment(1 + beta * mu, 1 + beta, mu, weights)
    assert abs(numerical / (0.7 * beta ** 2) - 1) < 1e-5
    assert np.isclose(numerical, 0.7 * (beta / (1 + beta)) ** 2, rtol=1e-9, atol=0)
    linear = integrate([1, 2, 3], (0, 1, 2))
    assert linear["trapezoid"] == linear["pchip"] == 4
    assert abs(OPTICAL_DEPTH_FACTOR_CM3 / 8792 - 1) < 0.002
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
    pins = json.loads(PIN_FILE.read_text(encoding="utf-8"))
    for relpath, sha in pins["inputs"].items():
        if hashlib.sha256((ROOT / relpath).read_bytes()).hexdigest() != sha:
            raise ValueError(f"pinned file differs: {relpath}")
    spec = importlib.util.spec_from_file_location("p0095_remote", ROOT / "analysis/radial-remote-dipole.py")
    solver = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = solver
    spec.loader.exec_module(solver)
    source = json.loads((ROOT / "results/radial-remote-dipole.json").read_text(encoding="utf-8"))
    curved = analyze_fixture(source["nonuniform_fixture"], solver, True)
    homogeneous = analyze_fixture(source["homogeneous_reference"], solver, False)
    result = {
        "protocol": "P-0095",
        "scope": "central synthetic fixture; optical depth supported only on z=[0.1,1.0]",
        "source_pins": pins,
        "firas_full_sky_95_percent_reference": FIRAS_LIMIT,
        "nonuniform_curvature_fixture": curved,
        "flat_reference": homogeneous,
        "slice_reaches_full_sky_reference_in_both_seeds": all(
            row["homogeneous_electron_scaling"][1]["slice_y"]["trapezoid"] >= FIRAS_LIMIT for row in curved),
        "synthetic_assertions": checks,
        "runtime_seconds": perf_counter() - start,
    }
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
