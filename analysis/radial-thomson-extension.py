"""P-0096 extend the conditional central Thomson-mixing cone."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/radial-thomson-extension-input-hashes.json"
Z = np.array([.01, .05, .1, .2, .3, .4, .5, .75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8])
EDGES = (.01, .1, 1, 3, 6, 7, 8)
FLAT_CHECKS = (1.5, 4, 8)


def use_helper(file_name):
    spec = importlib.util.spec_from_file_location(file_name.removesuffix(".py"), ROOT / "analysis" / file_name)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def central_cone(z_nodes, uniform, solver):
    def equations(redshift, state):
        time, radius = state
        shell = solver.local_state(time, radius, not uniform, "P-0096 redshift-coordinate central cone")
        h = shell["H_parallel"]
        dr_dz = 1 / ((1 + redshift) * shell["A"] * h)
        return -shell["A"] * dr_dz, dr_dz

    present = solver.CURVATURE.age_integral(1.0, 0.0)
    solution = solve_ivp(equations, (0, z_nodes[-1]), (present, 0), t_eval=z_nodes, method="DOP853",
                        rtol=1e-11, atol=1e-13)
    if not solution.success or len(solution.t) != len(z_nodes):
        raise ValueError(f"central ray did not reach all target redshifts: {solution.message}")
    if not np.all(np.diff(solution.y[0]) < 0) or not np.all(np.diff(solution.y[1]) > 0):
        raise ValueError("the cone is not monotone in time and radius")
    return {float(z): (float(t), float(r)) for z, t, r in zip(solution.t, *solution.y)}


def solve_node(z, state, seed, uniform, solver, mixing):
    t, r = state
    tseed = solver.CURVATURE.age_integral(seed, 0)
    arguments = dict(solver.STRICT_TOLERANCE)
    temperature = solver.integrate_radial_ray(t, r, 1, tseed, not uniform, **arguments)["temperature_over_seed"]
    moments = {}
    conservation = {}
    for count in (12, 24, 48, 96):
        sample = solver.compute_angular_distribution(t, r, count, tseed, not uniform, **arguments)
        moments[count] = mixing.temperature_moment(sample, temperature)
        conservation[count] = sample["max_angular_momentum_relative_error"]
        if conservation[count] > solver.MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR:
            break
        if count >= 48 and abs(moments[count] - moments[count // 2]) <= max(.03 * moments[count], 1e-10):
            break
    converged = count >= 48 and abs(moments[count] - moments[count // 2]) <= max(.03 * moments[count], 1e-10)
    conservation_ok = max(conservation.values()) <= solver.MAX_ANGULAR_MOMENTUM_RELATIVE_ERROR
    local = solver.local_state(t, r, not uniform, "P-0096 optical patch")
    return {
        "redshift": z,
        "seed_scale_factor": seed,
        "node_origin": "new integration",
        "angular_resolution_gate_passed": bool(converged and conservation_ok),
        "angular_mixing_by_resolution": moments,
        "angular_momentum_residual_by_resolution": conservation,
        "y_per_unit_optical_depth": moments[count],
        "hparallel_over_h0": local["H_parallel"],
        "fixture_density_over_background_present": r ** 2 / (local["areal_radius"] ** 2 * local["R_r"]),
    }


def comparisons(z, integrand):
    fit = PchipInterpolator(z, integrand)
    cuts = {edge: int(np.searchsorted(z, edge)) for edge in EDGES}
    if any(z[index] != edge for edge, index in cuts.items()):
        raise ValueError("slice boundaries do not match nodes")
    slices = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        left, right = cuts[lo], cuts[hi] + 1
        segment = integrand[left:right]
        trapezoid = float(np.diff(z[left:right]) @ (segment[1:] + segment[:-1]) / 2)
        slices.append({"redshift": [lo, hi], "pchip": float(fit.integrate(lo, hi)), "trapezoid": trapezoid})
    return {
        "disjoint_slices": slices,
        "totals_by_end_redshift": {str(limit): {
            kind: sum(s[kind] for s in slices if s["redshift"][1] <= limit)
            for kind in ("pchip", "trapezoid")} for limit in (6, 7, 8)},
    }


def integrated_scenarios(nodes, mixing):
    z = np.array([node["redshift"] for node in nodes])
    h = np.array([node["hparallel_over_h0"] for node in nodes])
    moment = np.array([node["y_per_unit_optical_depth"] for node in nodes])
    densities = {
        "homogeneous": (1 + z) ** 3,
        "mass_gauge": np.array([node["fixture_density_over_background_present"] for node in nodes]),
    }
    scenarios = {}
    for density, factor in densities.items():
        scenarios[density] = {}
        for n0 in mixing.DENSITIES_CM3:
            dtau = mixing.OPTICAL_DEPTH_FACTOR_CM3 * n0 * factor / ((1 + z) * h)
            scenarios[density][str(n0)] = {"tau": comparisons(z, dtau), "y": comparisons(z, dtau * moment)}
    return scenarios


def write_json(path, payload):
    if path:
        path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def run(args, pins):
    solver = use_helper("radial-remote-dipole.py")
    mixing = use_helper("radial-thomson-mixing.py")
    prior = json.loads((ROOT / "results/radial-remote-dipole.json").read_text())
    baseline = json.loads((ROOT / "results/radial-thomson-mixing.json").read_text())
    curved_cone = central_cone(Z, False, solver)
    flat_cone = central_cone(FLAT_CHECKS, True, solver)
    old = prior["nonuniform_fixture"]["scatterer_results"]
    for row in old:
        expected = [row["scatterer_coordinate_time"], row["scatterer_comoving_radius_c_over_H0"]]
        if np.max(np.abs(np.asarray(curved_cone[row["redshift"]]) - expected)) > 1e-8:
            raise ValueError("new central trace fails reproduction of source anchors")
    result = {"protocol": "P-0096", "source_pins": pins, "status": "in_progress", "seeds": []}
    for seed in mixing.SEEDS:
        report = {"seed_scale_factor": seed, "new_flat_controls": [], "curvature_nodes": []}
        result["seeds"].append(report)
        for z, position in flat_cone.items():
            report["new_flat_controls"].append(solve_node(z, position, seed, True, solver, mixing))
            write_json(args.progress, result)
        anchors = next(row["nodal_results"] for row in baseline["nonuniform_curvature_fixture"]
                       if row["seed_scale_factor"] == seed)
        anchors = {row["redshift"]: row for row in anchors}
        for z, position in curved_cone.items():
            node = ({**anchors[z], "angular_resolution_gate_passed": True, "node_origin": "P-0095 pinned anchor"}
                    if z in anchors else solve_node(z, position, seed, False, solver, mixing))
            report["curvature_nodes"].append(node)
            write_json(args.progress, result)
        report["numerical_gate"] = all(
            node["angular_resolution_gate_passed"] and node["y_per_unit_optical_depth"] < 1e-10
            for node in report["new_flat_controls"]
        ) and all(node["angular_resolution_gate_passed"] for node in report["curvature_nodes"])
        if report["numerical_gate"]:
            report["integration"] = integrated_scenarios(report["curvature_nodes"], mixing)
            dense_slice = report["integration"]["homogeneous"]["2.2e-07"]["y"]["disjoint_slices"][1]
            sparse = next(row["homogeneous_electron_scaling"][1]["slice_y"]
                          for row in baseline["nonuniform_curvature_fixture"] if row["seed_scale_factor"] == seed)
            report["low_redshift_densification"] = {"densified": dense_slice, "prior_on_four_nodes": sparse}
    if all(report["numerical_gate"] for report in result["seeds"]):
        result["status"] = "scored"
        result["firas_slice_gate_passes_in_both_seeds"] = all(
            row["integration"]["mass_gauge"]["2.2e-07"]["y"]["totals_by_end_redshift"]["7"]["pchip"] >= mixing.FIRAS_LIMIT
            for row in result["seeds"])
    else:
        result["status"] = "blocked_by_angular_or_homogeneous_gate"
    return result


def self_test():
    assert np.all(np.diff(Z) > 0)
    assert comparisons(Z, np.ones(len(Z)))["totals_by_end_redshift"]["8"]["pchip"] == 7.99
    cases = comparisons(Z, Z ** 2)
    assert abs(cases["totals_by_end_redshift"]["8"]["pchip"] - (8 ** 3 - .01 ** 3) / 3) < 0.1
    assert [row["redshift"] for row in cases["disjoint_slices"]] == [list(pair) for pair in zip(EDGES, EDGES[1:])]
    return 4


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--progress", type=Path)
    args = parser.parse_args()
    checks = self_test()
    if not args.score:
        print(f"{checks} synthetic assertions passed")
        return
    start = perf_counter()
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != sha:
            raise ValueError(f"input digest mismatch: {name}")
    result = run(args, pins)
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    if args.output:
        write_json(args.output, result)
    else:
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
