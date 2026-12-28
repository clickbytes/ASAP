"""P-0076 conditional ACT pair estimator design; no measured temperatures."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "act_pairwise", Path(__file__).with_name("act-pairwise-radial-response.py"))
act = importlib.util.module_from_spec(spec)
spec.loader.exec_module(act)
AXES = np.concatenate((np.eye(3), -np.eye(3)))
C_KM_S = 299792.458
REL_CUTOFF = 1e-10
ASSUMED_VELOCITY_BOUND_KM_S = 30.0
DEFAULT_PINS = ROOT / "research/act-offcenter-dipole-pins.json"
DEFAULT_OUTPUT = ROOT / ".git/asap-session-inputs/act-offcenter-dipole-response.json"


def hemisphere_pairs(chi, xyz, axis, bins=act.BINS_MPC):
    bin_count = len(bins) - 1
    operators = np.zeros((2, bin_count, len(chi)))
    denominators = np.zeros((2, bin_count))
    counts = np.zeros((2, bin_count), dtype=int)
    hemispheres = xyz @ axis
    for i, radius in enumerate(chi[:-1]):
        j = np.arange(i + 1, len(chi))
        cosine = np.clip(xyz[j] @ xyz[i], -1, 1)
        separation = np.sqrt(np.maximum(0, (radius - chi[j]) ** 2 + 2 * radius * chi[j] * (1 - cosine)))
        bin_id = np.searchsorted(bins, separation, side="right") - 1
        keep = (separation > 0) & (bin_id >= 0) & (bin_id < bin_count)
        j, b = j[keep], bin_id[keep]
        side = (hemispheres[i] + hemispheres[j] >= 0).astype(int)
        weight = (radius - chi[j]) * (1 + cosine[keep]) / (2 * separation[keep])
        np.add.at(operators[:, :, i], (side, b), -weight)
        np.add.at(operators, (side, b, j), weight)
        np.add.at(denominators, (side, b), weight ** 2)
        np.add.at(counts, (side, b), 1)
    return operators, denominators, counts


def normal_rows(numerators, denominators):
    keep = denominators > 0
    return numerators[keep] / denominators[keep, None], keep


def remove_nuisance(signal, nuisance):
    u, values, _ = np.linalg.svd(nuisance, full_matrices=False)
    keep = values > REL_CUTOFF * max(1e-30, values[0])
    basis = u[:, keep]
    return signal - basis @ (basis.T @ signal), int(keep.sum())


def projection(operator, design, temperature_columns):
    if not len(operator):
        return {"ranks": {"covariance": 0, "nuisance": 0, "residual": 0},
                "covariance_uk2": [], "temperature_uk": [],
                "residual_norm": np.zeros(temperature_columns.shape[1]).tolist()}
    covariance = act.NOISE_UK ** 2 * (operator @ operator.T)
    values, vectors = np.linalg.eigh(covariance)
    keep = values > REL_CUTOFF * values.max()
    whitening = (vectors[:, keep] / np.sqrt(values[keep])).T
    transformed = whitening @ operator
    pair_signal = operator @ temperature_columns
    residual, nuisance_rank = remove_nuisance(transformed @ temperature_columns, transformed @ design)
    return {"ranks": {"covariance": int(keep.sum()), "nuisance": nuisance_rank,
                      "residual": int(keep.sum()) - nuisance_rank},
            "covariance_uk2": covariance.tolist(),
            "temperature_uk": pair_signal.tolist(),
            "residual_norm": np.linalg.norm(residual, axis=0).tolist()}


def check_operator(full, split, aggregate_count, split_counts, cluster_count):
    if not np.array_equal(aggregate_count, split_counts.sum(axis=0)):
        raise ValueError("the pair hemisphere split did not preserve the number of pairs")
    for operator in (full, split):
        np.testing.assert_allclose(operator @ np.ones(cluster_count), 0, atol=1e-12, rtol=0)


def evaluate_axis(z, xyz, mass, axis, predictions, heldout_error):
    alpha = np.degrees(np.arccos(np.clip(xyz @ axis, -1, 1)))
    support = (alpha >= 2.0) & (alpha <= 178.0)
    z, xyz, mass, alpha = z[support], xyz[support], mass[support], alpha[support]
    if z.size < 2:
        raise ValueError("insufficient ACT angle support")
    chi = np.array([act.flat_distance(redshift) for redshift in z])
    raw_split, denom_split, count_split = hemisphere_pairs(chi, xyz, axis)
    standard, count_standard, denom_standard, standard_bins = act.pair_operator(chi, xyz)
    merged, merged_bins = normal_rows(raw_split.sum(axis=0), denom_split.sum(axis=0))
    np.testing.assert_array_equal(standard_bins, merged_bins)
    np.testing.assert_allclose(merged, standard, atol=1e-12, rtol=0)
    np.testing.assert_allclose(denom_split.sum(axis=0), denom_standard, atol=1e-10, rtol=1e-12)
    split, split_bins = normal_rows(raw_split, denom_split)
    check_operator(standard, split, count_standard, count_split, len(z))
    smoother = act.subtract_mean(z, 0.01)
    pair_operators = {"standard": standard - standard @ smoother,
                      "hemispheres": split - split @ smoother}
    nuisance = np.column_stack((xyz, z - z.mean()))
    full_nuisance = np.column_stack((nuisance, np.ones(len(z))))
    # Pair operators cancel an exactly constant input. Keep that column only in
    # the full-cluster benchmark so round-off cannot create a fitted mode.
    cases = []
    for seed, predict in predictions.items():
        velocities = predict(alpha, z)
        if velocities.shape != (len(z), 2) or not np.all(np.isfinite(velocities)):
            raise ValueError("refined sky template failed shape or interpolation domain")
        for depth_name, tau in (("fixed", np.full(len(z), act.TAU)),
                                ("mass_power_one_third", act.TAU * (mass / 3) ** (1 / 3))):
            conversion = act.T0_UK * tau / C_KM_S
            temperature_columns = conversion[:, None] * velocities
            full, full_rank = remove_nuisance(temperature_columns / act.NOISE_UK, full_nuisance)
            ceiling = np.linalg.norm(full, axis=0)
            bound = float(np.linalg.norm(conversion * ASSUMED_VELOCITY_BOUND_KM_S / act.NOISE_UK))
            pairs = {name: projection(operator, nuisance, temperature_columns)
                     for name, operator in pair_operators.items()}
            for case in pairs.values():
                norms = np.array(case["residual_norm"])
                if np.any(norms > ceiling + 1e-9):
                    raise ValueError("compressed information exceeds full-cluster ceiling")
                case["full_cluster_norm_fraction"] = [
                    float(n / denom) if denom > 0 else None for n, denom in zip(norms, ceiling, strict=True)]
            primary = pairs["hemispheres"]
            primary_fraction = primary["full_cluster_norm_fraction"][0]
            margin = float(primary["residual_norm"][0] - bound)
            cases.append({"seed_scale_factor": seed, "optical_depth_scenario": depth_name,
                          "max_heldout_interpolation_residual_km_s": heldout_error[seed],
                          "max_heldout_interpolation_residual_at_sample_tau_uk": float(conversion.max() * heldout_error[seed]),
                          "hypothetical_uniform_error_norm_bound": bound,
                          "max_bilinear_minus_cubic_temperature_uk": float(np.max(np.abs(np.diff(temperature_columns, axis=1)))),
                          "full_cluster": {"norms": ceiling.tolist(), "nuisance_rank": full_rank},
                          "pair_models": pairs,
                          "primary_hemisphere_norm_minus_error_stress": margin,
                          "primary_axis_gate": margin >= 3 and primary_fraction is not None and primary_fraction >= 0.1})
    return {"outward_icrs_cartesian_axis": axis.tolist(), "cluster_count": int(len(z)),
            "outside_angle_support": int((~support).sum()),
            "pair_counts_standard": count_standard.tolist(), "pair_counts_hemispheres_negative_then_positive": count_split.tolist(),
            "kept_bins_standard": standard_bins.tolist(), "kept_bins_hemispheres": split_bins.tolist(), "cases": cases}


def interpolators(angles, redshifts, velocity):
    cosine = np.cos(np.radians(angles[::-1]))
    values = np.asarray(velocity, dtype=float)[::-1]
    linear = RegularGridInterpolator((cosine, redshifts), values, bounds_error=True)
    angular_cubic = PchipInterpolator(cosine, values, axis=0, extrapolate=False)

    def evaluate(alpha, z):
        x = np.cos(np.radians(alpha))
        cubic_rows = angular_cubic(x)
        cubic = np.array([PchipInterpolator(redshifts, amplitudes, extrapolate=False)(redshift)
                          for amplitudes, redshift in zip(cubic_rows, z, strict=True)])
        return np.column_stack((linear(np.column_stack((x, z))), cubic))

    return evaluate


def load_refined_grid(report, *, displacement=0.5):
    rows = report["full_anchor_grid"]
    seeds = sorted({row["seed_scale_factor"] for row in rows})
    angles = sorted({row["observer_alpha_degrees"] for row in rows})
    redshifts = sorted({row["scatterer_redshift"] for row in rows})
    if seeds != [0.01, 0.02] or angles[0] != 2 or angles[-1] != 178 or redshifts[0] != 0.1 or redshifts[-1] != 1.0:
        raise ValueError("refined grid support does not match the P-0076 design")
    keys = {(r["seed_scale_factor"], r["observer_alpha_degrees"], r["scatterer_redshift"]):
            r["projected_c_a1_mu_km_s"] for r in rows}
    if len(keys) != len(rows) or len(keys) != len(seeds) * len(angles) * len(redshifts):
        raise ValueError("refined grid is not a unique full tensor")
    if any(row["observer_offset_c_over_H0"] != displacement for row in rows):
        raise ValueError("refined grid displacement does not match requested template")
    return {seed: interpolators(angles, np.array(redshifts),
                                [[keys[seed, angle, z] for z in redshifts] for angle in angles])
            for seed in seeds}


def score(pins_path):
    pins = json.loads(pins_path.read_text())
    refined_path = ROOT / pins["refined_grid"]["file"]
    raw = refined_path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pins["refined_grid"]["sha256"]:
        raise ValueError("refined-grid digest mismatch")
    refined = json.loads(raw)
    gate = refined["interpolation_validation"]["primary_gate"]
    if refined["protocol"] != "P-0074" or gate["maximum_absolute_error_limit_km_s"] != 30.0:
        raise ValueError("not a frozen P-0074 interpolation report")
    if not gate["passed"]:
        return {"protocol": "P-0076", "status": "blocked_by_P-0074", "act_metadata_opened": False,
                "source_pins": pins, "upstream_gate": gate}
    if gate["maximum_absolute_error_km_s"] > 30.0:
        raise ValueError("the P-0074 interpolation gate is inconsistent")
    predictions = load_refined_grid(refined)
    checks = refined["interpolation_validation"]["heldout_checks"]
    per_seed = {seed: [row for row in checks if row["seed_scale_factor"] == seed] for seed in predictions}
    if any(len(entries) != 6 for entries in per_seed.values()):
        raise ValueError("each seed requires exactly six independent interpolation checks")
    heldout_error = {seed: max(row["bilinear_absolute_error_km_s"] for row in entries)
                     for seed, entries in per_seed.items()}
    if max(heldout_error.values()) != gate["maximum_absolute_error_km_s"]:
        raise ValueError("the gate and per-seed errors disagree")
    act_path = ROOT / act.ACT_PATH
    with act_path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != act.DIGESTS["act"]:
        raise ValueError("ACT metadata input digest mismatch")
    z, xyz, mass, counts = act.load_design(act_path)
    axes = [evaluate_axis(z, xyz, mass, axis, predictions, heldout_error) for axis in AXES]
    joint_count = sum(all(case["primary_axis_gate"] for case in axis["cases"] if case["optical_depth_scenario"] == "fixed")
                      for axis in axes)
    return {"protocol": "P-0076", "status": "simulated_templates_on_observed_metadata_coverage",
            "act_metadata_opened": True, "act_sha256": digest, "source_pins": pins,
            "assumed_independent_noise_uk": act.NOISE_UK, "redshift_smoothing_sigma": 0.01,
            "pair_separation_edges_mpc": act.BINS_MPC.tolist(), "column_order": ["bilinear", "cubic_descriptive"],
            "cluster_counts": counts, "axes": axes,
            "primary_gate": {"passes_jointly_at_both_slices_axes": joint_count, "passed": joint_count >= 4}}


def self_test():
    xyz = np.array([[1., 0, 0], [1., 0, 0], [-1., 0, 0], [-1., 0, 0]])
    chi = np.array([10., 12., 15., 22.])
    raw, denoms, counts = hemisphere_pairs(chi, xyz, AXES[0])
    standard, count, denom, _ = act.pair_operator(chi, xyz)
    merged, _ = normal_rows(raw.sum(axis=0), denoms.sum(axis=0))
    np.testing.assert_allclose(merged, standard, atol=1e-12, rtol=0)
    np.testing.assert_allclose(denom, denoms.sum(axis=0), atol=1e-12, rtol=0)
    split, _ = normal_rows(raw, denoms)
    check_operator(standard, split, count, counts, len(chi))
    op = np.array([[1., -1, 0], [0, 1., -1]])
    nuisance = np.array([[1.], [1.], [0.]])
    amp = np.array([[1., 0.], [0., 0.], [0., 1.]])
    result = projection(op, nuisance, amp)
    direct, _ = remove_nuisance(amp / act.NOISE_UK, np.column_stack((nuisance, np.ones(3))))
    np.testing.assert_allclose(result["residual_norm"], np.linalg.norm(direct, axis=0), atol=1e-14)
    assert result["ranks"] == {"covariance": 2, "nuisance": 1, "residual": 1}
    assert projection(np.empty((0, 3)), nuisance, amp)["residual_norm"] == [0, 0]
    angle, redshift = [2, 45, 80, 178], np.array([0.1, 0.4, 0.7, 1.0])
    grid = np.cos(np.radians(angle))[:, None] + redshift
    test_angles, test_z = np.array([2, 30, 66, 178]), np.array([0.1, 0.2, 0.6, 1.0])
    actual = interpolators(angle, redshift, grid)(test_angles, test_z)
    expected = np.cos(np.radians(test_angles)) + test_z
    np.testing.assert_allclose(actual, np.column_stack((expected, expected)), atol=1e-12, rtol=0)
    print("P-0076: eight synthetic assertions pass")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--pins", type=Path, default=DEFAULT_PINS)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(score(args.pins), indent=2, allow_nan=False) + "\n", encoding="utf-8")
