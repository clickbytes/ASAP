"""P-0086 reciprocal separation of two fixed synthetic observer displacements."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "act_dipole_response", Path(__file__).with_name("act-offcenter-dipole-response.py"))
geometry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geometry)
act = geometry.act
OFFSETS = (0.1, 0.5)
PIN = ROOT / "research/act-offset-distance-identifiability-pins.json"
OUTPUT = ROOT / ".git/asap-session-inputs/act-offset-distance-identifiability.json"


def residual_templates(operator, nuisance, signal):
    if not len(operator):
        return np.empty((0, signal.shape[1])), {"covariance": 0, "nuisance": 0, "residual": 0}
    covariance = act.NOISE_UK**2 * (operator @ operator.T)
    values, vectors = np.linalg.eigh(covariance)
    keep = values > geometry.REL_CUTOFF * max(0, values.max())
    transform = (vectors[:, keep] / np.sqrt(values[keep])).T @ operator
    residual, nuisance_rank = geometry.remove_nuisance(transform @ signal, transform @ nuisance)
    return residual, {"covariance": int(keep.sum()), "nuisance": nuisance_rank,
                      "residual": int(keep.sum()) - nuisance_rank}


def reciprocal_distances(templates, bound):
    raw_norms = np.linalg.norm(templates, axis=0)
    left, right = templates.T
    dot = float(left @ right)
    correlation = float(np.clip(dot / np.prod(raw_norms), -1, 1)) if np.all(raw_norms > 0) else None
    rows = []
    for i, j in ((0, 1), (1, 0)):
        denominator = raw_norms[j] ** 2
        scale = dot / denominator if denominator else None
        distance = float(np.linalg.norm(templates[:, i] - scale * templates[:, j])) if scale is not None else float(raw_norms[i])
        nonnegative = distance if scale is None or scale >= 0 else float(raw_norms[i])
        # If both template errors have norm at most bound, the line projector
        # can rotate by a sine at most bound / its nominal norm, capped at one.
        stress = bound + raw_norms[i] * min(1.0, bound / raw_norms[j] if raw_norms[j] else 1.0)
        rows.append({"signal_displacement_c_over_H0": OFFSETS[i], "alternative_displacement_c_over_H0": OFFSETS[j],
                     "alternative_fitted_amplitude": scale, "free_amplitude_residual_norm": distance,
                     "nonnegative_amplitude_residual_norm": nonnegative,
                     "hypothetical_error_lower_bound": float(max(0.0, distance - stress))})
    return {"projected_template_norms": raw_norms.tolist(), "normalized_signed_dot": correlation,
            "reciprocal_fits": rows,
            "minimum_reciprocal_residual": min(row["free_amplitude_residual_norm"] for row in rows)}


def run_axis(z, xyz, mass, axis, grids):
    angle = np.degrees(np.arccos(np.clip(xyz @ axis, -1.0, 1.0)))
    support = (angle >= 2.0) & (angle <= 178.0)
    z, xyz, mass, angle = z[support], xyz[support], mass[support], angle[support]
    chi = np.asarray([act.flat_distance(redshift) for redshift in z])
    raw, denominators, counts = geometry.hemisphere_pairs(chi, xyz, axis)
    operator, kept = geometry.normal_rows(raw, denominators)
    if not len(operator):
        raise ValueError("P-0086 axis has no supported hemisphere pairs")
    smoother = act.subtract_mean(z, 0.01)
    pair_operator = operator - operator @ smoother
    nuisance = np.column_stack((xyz, z - z.mean()))
    cluster_nuisance = np.column_stack((nuisance, np.ones(len(z))))
    rows = []
    for seed in (0.01, 0.02):
        km_s = np.column_stack([grids[d][seed](angle, z)[:, 0] for d in OFFSETS])
        for scenario, optical_depth in (("fixed", np.full(len(z), act.TAU)),
                                        ("mass_scaled", act.TAU * (mass / 3) ** (1 / 3))):
            conversion = act.T0_UK * optical_depth / geometry.C_KM_S
            temperature = conversion[:, None] * km_s
            bound = float(np.linalg.norm(conversion * geometry.ASSUMED_VELOCITY_BOUND_KM_S / act.NOISE_UK))
            cluster, rank = geometry.remove_nuisance(temperature / act.NOISE_UK, cluster_nuisance)
            pair, pair_ranks = residual_templates(pair_operator, nuisance, temperature)
            ideal = reciprocal_distances(cluster, bound)
            elapsed = reciprocal_distances(pair, bound)
            if any(a["free_amplitude_residual_norm"] > b["free_amplitude_residual_norm"] + 1e-9
                   for a, b in zip(elapsed["reciprocal_fits"], ideal["reciprocal_fits"], strict=True)):
                raise ValueError("compressed distance contrast exceeded full-cluster information")
            rows.append({"seed_scale_factor": seed, "optical_depth_scenario": scenario,
                         "interpolation_stress_bound_per_template": bound,
                         "cluster_space": {"ranks": {"nuisance": rank}, **ideal},
                         "hemisphere_pair_space": {"ranks": pair_ranks, **elapsed}})
    return {"outward_icrs_axis": axis.tolist(), "cluster_count": int(len(z)),
            "excluded_angle_coverage": int((~support).sum()), "retained_pair_bins": kept.tolist(),
            "hemisphere_pair_counts": counts.tolist(), "comparisons": rows}


def read_grid(entry, displacement):
    path = ROOT / entry["file"]
    payload = path.read_bytes()
    if hashlib.sha256(payload).hexdigest() != entry["sha256"]:
        raise ValueError(f"{path.name}: refined grid digest changed")
    report = json.loads(payload)
    gate = report["interpolation_validation"]["primary_gate"]
    if report["grid_spec"]["observer_offset_c_over_H0"] != displacement:
        raise ValueError("refined result and displacement pin disagree")
    if gate["maximum_absolute_error_limit_km_s"] != 30 or gate["maximum_absolute_error_km_s"] > 30:
        return None, gate
    if not gate["passed"] or len(report["interpolation_validation"]["heldout_checks"]) != 12:
        return None, gate
    return geometry.load_refined_grid(report, displacement=displacement), gate


def score():
    pins = json.loads(PIN.read_text())
    entries = {d: read_grid(pins["grids"][str(d)], d) for d in OFFSETS}
    base = {"protocol": "P-0086", "input_pins": pins, "upstream_gates": {key: pair[1] for key, pair in entries.items()}}
    if any(pair[0] is None for pair in entries.values()):
        return {**base, "status": "blocked_by_interpolation_gate", "act_metadata_opened": False}
    grids = {d: pair[0] for d, pair in entries.items()}
    act_path = ROOT / act.ACT_PATH
    if hashlib.sha256(act_path.read_bytes()).hexdigest() != act.DIGESTS["act"]:
        raise ValueError("ACT metadata source digest mismatch")
    z, xyz, mass, coverage_counts = act.load_design(act_path)
    axes = [run_axis(z, xyz, mass, axis, grids) for axis in geometry.AXES]
    summary = {}
    for space in ("cluster_space", "hemisphere_pair_space"):
        n_pass = sum(all(row[space]["minimum_reciprocal_residual"] >= 3 for row in axis["comparisons"]
                         if row["optical_depth_scenario"] == "fixed") for axis in axes)
        summary[space] = {"axes_passing_both_seed_slices": n_pass, "gate_passed": n_pass >= 4}
    return {**base, "status": "scored", "act_metadata_opened": True, "act_sha256": act.DIGESTS["act"],
            "coverage_counts": coverage_counts, "assumed_independent_noise_uk": act.NOISE_UK,
            "displacements_c_over_H0": OFFSETS, "fixed_depth_gates": summary, "axis_results": axes}


def self_test():
    same = reciprocal_distances(np.array([[0, 0], [1, 2]]), 0)
    assert same["minimum_reciprocal_residual"] == 0 and same["normalized_signed_dot"] == 1
    separate = reciprocal_distances(np.array([[2, 0], [0, 3]]), 0.1)
    assert separate["minimum_reciprocal_residual"] == 2 and separate["normalized_signed_dot"] == 0
    assert 0 < separate["reciprocal_fits"][0]["hypothetical_error_lower_bound"] < 2
    inverted = reciprocal_distances(np.array([[1, -3], [0, 0]]), 0)
    assert inverted["minimum_reciprocal_residual"] == 0 and inverted["normalized_signed_dot"] == -1
    assert inverted["reciprocal_fits"][0]["nonnegative_amplitude_residual_norm"] == 1
    op = np.array([[1., -1, 0], [0, 1., -1]])
    nuisance = np.array([[1.], [1.], [0.]])
    signal = np.array([[1., 0.], [0., 0.], [0., 1.]])
    compressed, rank = residual_templates(op, nuisance, signal)
    expanded, _ = geometry.remove_nuisance(signal / act.NOISE_UK, np.column_stack((nuisance, np.ones(3))))
    np.testing.assert_allclose(compressed.T @ compressed, expanded.T @ expanded, atol=1e-14)
    assert rank == {"covariance": 2, "nuisance": 1, "residual": 1}
    print("P-0086: seven synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(score(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
