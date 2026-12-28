"""Exploratory fixed-Gaussian template compression controls and P-0086 replay.

No new predictions, temperatures or observational outcomes are scored. The
optional metadata audit reuses the already-scored fixture and its exact pins.
"""
import argparse
from fractions import Fraction
import hashlib
import importlib.util
import json
from pathlib import Path
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
RTOL = 1e-10


def basis(matrix, absolute_floor=0.0):
    """Orthonormal column range with an explicit numerical rank convention."""
    if not matrix.size:
        return np.empty((matrix.shape[0], 0)), np.empty(0)
    u, s, _ = np.linalg.svd(matrix, full_matrices=False)
    return u[:, s > max(RTOL*s[0], absolute_floor)], s


def residualize(matrix, nuisance):
    q, _ = basis(nuisance)
    return matrix - q @ (q.T @ matrix)


def prepare(covariance, nuisance, templates):
    """SPD covariance only; no silent truncation of covariance eigenvalues."""
    chol = np.linalg.cholesky(covariance)
    whitened_nuisance = np.linalg.solve(chol, nuisance)
    whitened_templates = np.linalg.solve(chol, templates)
    residual = residualize(whitened_templates, whitened_nuisance)
    # A template wholly absorbed by nuisance leaves only subtraction roundoff.
    # Judge zero projected signal against its pre-projection scale, rather than
    # promoting arbitrary roundoff to a numerically full-rank signal bank.
    roundoff_floor = np.finfo(float).eps*max(whitened_templates.shape)*np.linalg.norm(whitened_templates, 2)
    q, singular = basis(residual, absolute_floor=roundoff_floor)
    # t = operator @ y; its covariance is I and its nuisance response is zero.
    operator = np.linalg.solve(chol.T, q).T
    return operator, q.T @ residual, residual, singular


def distances(templates):
    answer = []
    for i, j in ((0, 1), (1, 0)):
        a, b = templates[:, i], templates[:, j]
        denominator = b @ b
        scale = (a @ b) / denominator if denominator else 0.0
        answer.append(float(np.linalg.norm(a - scale * b)))
    return answer


def rational_control():
    """Independent exact sufficient-score identity, without SVD or Cholesky."""
    f = Fraction
    variance = list(map(f, (1, 2, 3, 5)))
    nuisance = list(map(f, (1, 1, 1, 1)))
    signal = [list(map(f, column)) for column in ((1, -1, 2, 0), (0, 1, -1, 3))]
    data = list(map(f, (2, 0, -1, 4)))

    def dot(left, right):
        return sum(a*b/v for a, b, v in zip(left, right, variance))

    def project(vector):
        coefficient = dot(nuisance, vector)/dot(nuisance, nuisance)
        return [v-coefficient*n for v, n in zip(vector, nuisance)]

    projected = [project(column) for column in signal]
    gram = [[dot(a, b) for b in projected] for a in projected]
    score = [dot(column, data) for column in projected]
    y = project(data)
    for amplitudes in ((f(1, 3), f(-2, 5)), (f(-7, 2), f(4, 3)), (f(0), f(0))):
        difference = [v-sum(amplitudes[j]*projected[j][i] for j in range(2)) for i, v in enumerate(y)]
        direct = dot(difference, difference)-dot(y, y)
        reduced = (sum(amplitudes[i]*gram[i][j]*amplitudes[j] for i in range(2) for j in range(2))
                   -2*sum(a*b for a,b in zip(amplitudes, score)))
        assert direct == reduced
    return {"gram": [[str(x) for x in row] for row in gram], "score": [str(x) for x in score],
            "amplitude_pairs": 3, "identity": "exact rational equality; no floating-point tolerance"}


def low_rank_covariance_control():
    """Finite known covariance modes admit an augmented exact Gaussian bank."""
    rng = np.random.default_rng(2026122802)
    n = 31
    sigma = np.sqrt(np.linspace(0.7, 2.3, n))
    s = rng.normal(size=(n, 2))/sigma[:, None]
    nuisance = rng.normal(size=(n, 3))/sigma[:, None]
    modes = rng.normal(size=(n, 2))/sigma[:, None]
    bank, _ = basis(np.column_stack((s, nuisance, modes)))
    assert bank.shape[1] == 7
    y = rng.normal(size=n)/sigma
    small_y, small_s, small_n, small_z = [bank.T @ item for item in (y, s, nuisance, modes)]
    discarded_norm = float(y @ y-small_y @ small_y)
    max_error = 0.0
    evaluations = 0
    for lamb in (np.zeros((2,2)), np.diag([0.2, 1.5]), np.array([[0.7, 0.2], [0.2, 0.8]])):
        full_c = np.eye(n)+modes @ lamb @ modes.T
        small_c = np.eye(7)+small_z @ lamb @ small_z.T
        for amplitudes in (np.array([0., 0.]), np.array([0.5,-1.2]), np.array([-2., 3.])):
            for beta in (np.zeros(3), np.array([0.2,-0.5,1.1])):
                full_r = y-s @ amplitudes-nuisance @ beta
                small_r = small_y-small_s @ amplitudes-small_n @ beta
                full_nll = np.linalg.slogdet(full_c)[1]+full_r @ np.linalg.solve(full_c, full_r)
                small_nll = np.linalg.slogdet(small_c)[1]+small_r @ np.linalg.solve(small_c, small_r)
                max_error = max(max_error, abs(full_nll-small_nll-discarded_norm))
                evaluations += 1
    assert max_error < 1e-10
    return {"label": "synthetic identity, known finite low-rank covariance modes only", "seed": 2026122802,
            "rows": n, "signal_columns": 2, "nuisance_columns": 3, "covariance_modes": 2,
            "augmented_rank": bank.shape[1], "evaluations": evaluations,
            "maximum_full_minus_compressed_nll_constant_error": max_error,
            "discarded_noise_quadratic_constant": discarded_norm}


def controls():
    rng = np.random.default_rng(20261228)
    n = 37
    matrix = rng.normal(size=(n, n))
    covariance = matrix @ matrix.T / n + np.diag(np.linspace(0.5, 2, n))
    nuisance = rng.normal(size=(n, 3))
    nuisance = np.column_stack((nuisance, nuisance[:, 0] + nuisance[:, 1]))
    templates = rng.normal(size=(n, 2))
    operator, small, residual, singular = prepare(covariance, nuisance, templates)
    np.testing.assert_allclose(small.T @ small, residual.T @ residual, atol=1e-11)
    np.testing.assert_allclose(operator @ covariance @ operator.T, np.eye(2), atol=1e-12)
    np.testing.assert_allclose(operator @ nuisance, 0, atol=1e-12)
    np.testing.assert_allclose(distances(small), distances(residual), atol=1e-12)
    chol = np.linalg.cholesky(covariance)
    wn = np.linalg.solve(chol, nuisance)
    y = rng.normal(size=n)
    ry = residualize(np.linalg.solve(chol, y[:, None]), wn)[:, 0]
    cy = operator @ y
    max_delta_error = 0.0
    for amplitude in (-2.0, 0.0, 0.3, 2.0):
        for column in range(2):
            full = np.linalg.norm(ry - amplitude * residual[:, column])**2 - ry @ ry
            compressed = np.linalg.norm(cy - amplitude * small[:, column])**2 - cy @ cy
            max_delta_error = max(max_delta_error, abs(full - compressed))
    assert max_delta_error < 1e-10
    absorbed_operator, absorbed_small, absorbed_residual, _ = prepare(covariance, nuisance, nuisance[:, :2])
    assert absorbed_operator.shape == (0,n) and absorbed_small.shape == (0,2)
    absorbed_roundoff = float(np.linalg.norm(absorbed_residual))
    assert absorbed_roundoff < 1e-12

    # A missing independent direction is exactly lost by rank-one compression.
    e = np.eye(5)
    _, s1, r1, _ = prepare(np.eye(5), e[:, :1], np.column_stack((e[:, 1], 3*e[:, 1])))
    assert s1.shape[0] == 1
    np.testing.assert_allclose(distances(s1), [0, 0], atol=1e-14)
    rank_one = e[:, 1:2].T
    pair = e[:, 1:3]
    np.testing.assert_allclose(distances(pair), [1, 1])
    np.testing.assert_allclose(distances(rank_one @ pair), [1, 0])

    # New nuisance requires rebuilding or augmenting the bank. Its discarded
    # component constrains its coefficient in the full likelihood.
    extra = (e[:, 1] + e[:, 3])[:, None]
    full_extra = residualize(pair, extra)
    old_compressed_extra = residualize(pair.T @ pair, pair.T @ extra)
    new_nuisance_full_norm = float(np.linalg.norm(full_extra[:, 0]))
    new_nuisance_old_norm = float(np.linalg.norm(old_compressed_extra[:, 0]))
    assert new_nuisance_full_norm > 0.7 and new_nuisance_old_norm == 0
    bank, _ = basis(np.column_stack((pair, extra)))
    augmented = residualize(bank.T @ pair, bank.T @ extra)
    np.testing.assert_allclose(augmented.T @ augmented, full_extra.T @ full_extra, atol=1e-14)

    # A covariance change also invalidates a previously lossless operator.
    changed_covariance = np.eye(5)
    changed_covariance[1, 3] = changed_covariance[3, 1] = 0.8
    full_information = float(e[:, 1] @ np.linalg.solve(changed_covariance, e[:, 1]))
    old_information = 1.0
    assert full_information > old_information
    depth_derivatives = np.diag([1.0, 2.0, 3.0, 4.0])
    independent_depth_rank = np.linalg.matrix_rank(depth_derivatives)
    shared_depth_rank = np.linalg.matrix_rank(depth_derivatives @ np.ones((4, 1)))
    assert independent_depth_rank == 4 and shared_depth_rank == 1
    return {
        "label": "synthetic deterministic algebra controls; not a new preregistered prediction",
        "seed": 20261228, "rows": n, "nuisance_columns": 4, "nuisance_rank": 3,
        "compressed_rank": operator.shape[0], "maximum_profile_delta_chi2_error": max_delta_error,
        "wholly_nuisance_absorbed_signal_rank": absorbed_operator.shape[0],
        "wholly_nuisance_absorbed_roundoff_norm": absorbed_roundoff,
        "gram_max_abs_error": float(np.max(np.abs(small.T @ small - residual.T @ residual))),
        "new_nuisance_full_signal_norm": new_nuisance_full_norm,
        "new_nuisance_old_compression_signal_norm": new_nuisance_old_norm,
        "changed_covariance_full_fisher": full_information,
        "changed_covariance_old_compression_fisher": old_information,
        "rational_control": rational_control(),
        "optical_depth_derivative_rank": {"independent_four_depths": int(independent_depth_rank),
                                          "one_shared_depth": int(shared_depth_rank)},
        "checks": ["correlated SPD noise", "dependent nuisance columns", "unit compressed covariance",
                   "nuisance annihilation", "template Gram preservation", "reciprocal distances",
                   "profile likelihood differences", "wholly nuisance-absorbed signal", "collinear rank one", "omitted direction loss",
                   "expanded nuisance counterexample", "augmented bank restoration", "changed covariance counterexample",
                   "independent versus shared optical-depth rank"],
    }


def load_historical():
    spec = importlib.util.spec_from_file_location("historical_act", ROOT / "analysis/act-offset-distance-identifiability.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def retrospective():
    old = load_historical()
    pins = json.loads(old.PIN.read_text())
    entries = {d: old.read_grid(pins["grids"][str(d)], d) for d in old.OFFSETS}
    assert all(value[0] is not None for value in entries.values())
    path = ROOT / old.act.ACT_PATH
    if not path.exists():
        return {"status": "blocked", "reason": "pinned ACT metadata absent", "path": str(old.act.ACT_PATH)}
    assert hashlib.sha256(path.read_bytes()).hexdigest() == old.act.DIGESTS["act"]
    z0, xyz0, mass0, counts = old.act.load_design(path)
    saved_path = ROOT / "results/act-offset-distance-identifiability.json"
    saved = json.loads(saved_path.read_text())
    rows = []
    banks = []
    for axis_number, axis in enumerate(old.geometry.AXES):
        angle0 = np.degrees(np.arccos(np.clip(xyz0 @ axis, -1, 1)))
        keep = (angle0 >= 2) & (angle0 <= 178)
        z, xyz, mass, angle = z0[keep], xyz0[keep], mass0[keep], angle0[keep]
        nuisance = np.column_stack((xyz, z-z.mean(), np.ones(len(z))))
        projected = []
        axis_rows = []
        for seed in (0.01, 0.02):
            velocity = np.column_stack([entries[d][0][seed](angle, z)[:, 0] for d in old.OFFSETS])
            for scenario, depth in (("fixed", np.full(len(z), old.act.TAU)),
                                    ("mass_scaled", old.act.TAU * (mass/3)**(1/3))):
                temperature = (old.act.T0_UK * depth / old.geometry.C_KM_S)[:, None] * velocity
                residual, _ = old.geometry.remove_nuisance(temperature / old.act.NOISE_UK, nuisance)
                # Independent least-squares route to the nuisance projection.
                direct = temperature / old.act.NOISE_UK
                direct = direct-nuisance @ np.linalg.lstsq(nuisance, direct, rcond=RTOL)[0]
                np.testing.assert_allclose(direct, residual, atol=1e-13, rtol=1e-10)
                q, s = basis(residual)
                small = q.T @ residual
                full_distances = distances(residual)
                small_distances = distances(small)
                expected = next(row for row in saved["axis_results"][axis_number]["comparisons"]
                                if row["seed_scale_factor"] == seed and row["optical_depth_scenario"] == scenario)
                expected_distances = [x["free_amplitude_residual_norm"] for x in expected["cluster_space"]["reciprocal_fits"]]
                np.testing.assert_allclose(full_distances, expected_distances, rtol=2e-10, atol=1e-11)
                np.testing.assert_allclose(small_distances, full_distances, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(q.T @ nuisance, 0, atol=1e-10)
                row = {"axis": axis.tolist(), "seed": seed, "scenario": scenario,
                       "rows": len(z), "pair_rank": q.shape[1], "pair_singular_values": s.tolist(),
                       "full_reciprocal_distances": full_distances,
                       "pair_compressed_reciprocal_distances": small_distances,
                       "least_squares_projection_max_abs_error": float(np.max(np.abs(direct-residual))),
                       "pair_gram_max_abs_error": float(np.max(np.abs(small.T @ small-residual.T @ residual)))}
                rows.append(row)
                axis_rows.append(row)
                projected.append(residual)
        all_templates = np.column_stack(projected)
        bank, spectrum = basis(all_templates)
        small_bank = bank.T @ all_templates
        # Compare equally dimensional spaces: the old hemisphere estimator has
        # eight residual dimensions but a different orientation in cluster space.
        chi = np.asarray([old.act.flat_distance(redshift) for redshift in z])
        raw_pairs, denominators, _ = old.geometry.hemisphere_pairs(chi, xyz, axis)
        pair_operator, _ = old.geometry.normal_rows(raw_pairs, denominators)
        pair_operator = pair_operator-pair_operator @ old.act.subtract_mean(z, 0.01)
        pair_bank, pair_ranks = old.residual_templates(pair_operator, nuisance[:, :4], old.act.NOISE_UK*bank)
        principal_overlaps = np.linalg.svd(pair_bank, compute_uv=False)
        assert max(principal_overlaps) <= 1+1e-10
        for index, row in enumerate(axis_rows):
            pair = pair_bank @ small_bank[:, 2*index:2*index+2]
            expected = next(item for item in saved["axis_results"][axis_number]["comparisons"]
                            if item["seed_scale_factor"] == row["seed"] and item["optical_depth_scenario"] == row["scenario"])
            np.testing.assert_allclose(distances(pair), [item["free_amplitude_residual_norm"]
                                                       for item in expected["hemisphere_pair_space"]["reciprocal_fits"]], atol=1e-11)
            for compressed_distance, full_distance in zip(distances(pair), row["full_reciprocal_distances"]):
                retention = compressed_distance/full_distance
                assert min(principal_overlaps)-1e-11 <= retention <= max(principal_overlaps)+1e-11
        for index, row in enumerate(axis_rows):
            bank_pair = small_bank[:, 2*index:2*index+2]
            row["bank_reciprocal_distances"] = distances(bank_pair)
            np.testing.assert_allclose(row["bank_reciprocal_distances"], row["full_reciprocal_distances"], atol=1e-12)
        truncations = []
        for rank in range(1, bank.shape[1]+1):
            low = bank[:, :rank].T @ all_templates
            lost = all_templates-bank[:, :rank] @ low
            ratios, triangle_slack = [], []
            for index in range(len(axis_rows)):
                full_distance = axis_rows[index]["full_reciprocal_distances"]
                compressed_pair = low[:, 2*index:2*index+2]
                lost_pair = lost[:, 2*index:2*index+2]
                for direction, (i,j) in enumerate(((0,1),(1,0))):
                    a,b = compressed_pair[:,i],compressed_pair[:,j]
                    alpha = a @ b / (b @ b) if b @ b else 0.0
                    compressed_distance = float(np.linalg.norm(a-alpha*b))
                    error_bound = float(np.linalg.norm(lost_pair[:,i]-alpha*lost_pair[:,j]))
                    delta = full_distance[direction]-compressed_distance
                    assert delta >= -1e-12 and delta <= error_bound+1e-12
                    ratios.append(compressed_distance/full_distance[direction])
                    triangle_slack.append(error_bound-delta)
            truncations.append({"rank": rank, "minimum_reciprocal_norm_retention": min(ratios),
                                "maximum_reciprocal_norm_retention": max(ratios),
                                "discarded_frobenius_norm": float(np.linalg.norm(lost)),
                                "smallest_triangle_bound_slack": min(triangle_slack)})
        banks.append({"axis": axis.tolist(), "rank": bank.shape[1], "singular_values": spectrum.tolist(),
                      "gram_max_abs_error": float(np.max(np.abs(small_bank.T @ small_bank-all_templates.T @ all_templates))),
                      "nuisance_max_abs_leakage": float(np.max(np.abs(bank.T @ nuisance))),
                      "historical_pair_ranks": pair_ranks,
                      "hemisphere_principal_overlaps_with_bank": principal_overlaps.tolist(),
                      "descriptive_truncations": truncations})
    noise_scaling = []
    for scenario in ("fixed", "mass_scaled"):
        for space in ("cluster_space", "hemisphere_pair_space"):
            per_axis = [min(row[space]["minimum_reciprocal_residual"] for row in axis["comparisons"]
                            if row["optical_depth_scenario"] == scenario) for axis in saved["axis_results"]]
            fourth_largest = sorted(per_axis, reverse=True)[3]
            noise_scaling.append({"scenario": scenario, "space": space,
                                  "per_axis_worst_seed_distance_at_30uk": per_axis,
                                  "fourth_largest_axis_worst_seed_distance": fourth_largest,
                                  "maximum_uniform_independent_noise_uk_for_original_gate": old.act.NOISE_UK*fourth_largest/3})
    return {"status": "retrospective previously scored design only", "source_metadata_sha256": old.act.DIGESTS["act"],
            "saved_score_lf_sha256": hashlib.sha256(saved_path.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
            "pins": pins, "coverage_counts": counts,
            "noise_assumption": "30 microkelvin independent cluster noise; fixed covariance",
            "bank_columns": 8, "banks": banks, "comparisons": rows,
            "conditional_uniform_noise_rescaling": noise_scaling,
            "summary": {"rows": len(rows), "pair_rank_range": [min(x["pair_rank"] for x in rows), max(x["pair_rank"] for x in rows)],
                        "bank_rank_range": [min(x["rank"] for x in banks), max(x["rank"] for x in banks)],
                        "maximum_reciprocal_absolute_error": max(abs(a-b) for row in rows for a,b in zip(row["full_reciprocal_distances"], row["bank_reciprocal_distances"])),
                        "maximum_gram_absolute_error": max(row["gram_max_abs_error"] for row in banks),
                        "maximum_least_squares_projection_absolute_error": max(row["least_squares_projection_max_abs_error"] for row in rows),
                        "maximum_bank_nuisance_leakage": max(row["nuisance_max_abs_leakage"] for row in banks),
                        "full_minimum_distance_range": [min(min(x["full_reciprocal_distances"]) for x in rows), max(min(x["full_reciprocal_distances"]) for x in rows)]}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retrospective", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--check", type=Path, help="compare saved audit, excluding measured runtime")
    args = parser.parse_args()
    start = time.perf_counter()
    result = {"status": "exploratory algebra/software audit", "synthetic": controls(),
              "low_rank_covariance": low_rank_covariance_control()}
    if args.retrospective:
        result["retrospective"] = retrospective()
    result["runtime_seconds"] = time.perf_counter()-start
    if args.check:
        expected = json.loads(args.check.read_text(encoding="utf-8"))

        def compare(left, right, path="root"):
            if isinstance(left, dict):
                assert left.keys() == right.keys(), path
                for key in left:
                    if key != "runtime_seconds":
                        compare(left[key], right[key], path+"."+key)
            elif isinstance(left, list):
                assert len(left) == len(right), path
                for index, (a,b) in enumerate(zip(left,right)):
                    compare(a,b,f"{path}[{index}]")
            elif isinstance(left, (float, int)):
                assert abs(left-right) <= 1e-10*max(1,abs(left),abs(right)), path
            else:
                assert left == right, path

        compare(result, expected)
        print(f"Saved audit matched: {args.check}")
    payload = json.dumps(result, indent=2, allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(payload, encoding="utf-8")
        print(json.dumps({"output": str(args.output), "runtime_seconds": result["runtime_seconds"],
                          "summary": result.get("retrospective", {}).get("summary", {}), "synthetic": result["synthetic"]}))
    else:
        print(payload, end="")


if __name__ == "__main__":
    main()
