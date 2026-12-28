#!/usr/bin/env python3
"""P-0028 covariance-only separation of two fixed synthetic radial histories."""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import solve_triangular


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TABLE = ROOT / ".git" / "asap-session-inputs" / "pantheon.dat"
DEFAULT_COVARIANCE = ROOT / ".git" / "asap-session-inputs" / "pantheon-stat-sys.cov"
DEFAULT_P0020 = ROOT / "results" / "offaxis-ltb.json"
DEFAULT_P0025 = ROOT / "results" / "curvature-offaxis.json"
OFFSET = 0.5
ANGULAR_HALF_STEP_KEY = "5.0e-05"
NONAXIAL_ANGLES_DEGREES = np.array([2.0, 30.0, 60.0, 90.0, 120.0, 150.0, 178.0])
SEPARATION_THRESHOLD = 3.0


def load_helper(module_name: str, file_name: str):
    module_path = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


# P-0022 owns the pinned metadata parser, covariance loader, angular conversion,
# nuisance construction and Cholesky/SVD whitening. Importing it reads no files.
P0022 = load_helper("asap_ltb_survey_sensitivity_p0028", "ltb-survey-sensitivity.py")


def load_json(path: Path, expected_schema: str) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as stream:
        value = json.load(stream)
    if not isinstance(value, dict) or value.get("schema") != expected_schema:
        raise ValueError(f"archive schema mismatch for {path}; expected {expected_schema}")
    return value


def _angle_rows(archive: dict[str, Any], model: str, angle: float) -> list[dict[str, Any]]:
    rows = archive["runs"][model][f"{OFFSET:g}"]
    selected = [
        result for result in rows
        if float(result["alpha_degrees_from_outward_radial"]) == float(angle)
    ]
    if len(selected) != 1:
        raise ValueError(f"{archive['schema']} has {len(selected)} rows for {model}, alpha={angle}")
    return selected[0]["distance_rows"]


def _by_redshift(rows: list[dict[str, Any]], redshift_key: str) -> dict[float, dict[str, Any]]:
    by_z = {float(row[redshift_key]): row for row in rows}
    if len(by_z) != len(rows):
        raise ValueError("duplicate target redshift in a distance table")
    return by_z


def template_grid(archive: dict[str, Any], fixture: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    z_nodes = np.asarray(archive["target_redshifts"], dtype=float)
    angle_nodes = NONAXIAL_ANGLES_DEGREES.copy()
    cosine_nodes = np.cos(np.deg2rad(angle_nodes))
    by_angle = []
    for angle in angle_nodes:
        fixture_rows = _by_redshift(_angle_rows(archive, fixture, float(angle)), "target_z")
        homogeneous_rows = _by_redshift(_angle_rows(archive, "homogeneous", float(angle)), "target_z")
        signal = []
        for z in z_nodes:
            if float(z) not in fixture_rows or float(z) not in homogeneous_rows:
                raise ValueError(f"{archive['schema']} is missing z={z} at alpha={angle}")
            fixture_distance = fixture_rows[float(z)]["D_A_by_angular_half_step"][ANGULAR_HALF_STEP_KEY]["D_L"]
            homogeneous = homogeneous_rows[float(z)]["D_A_by_angular_half_step"][ANGULAR_HALF_STEP_KEY]["D_L"]
            if min(fixture_distance, homogeneous) <= 0.0:
                raise ValueError("luminosity distance must be positive")
            signal.append(5.0 * np.log10(fixture_distance / homogeneous))
        by_angle.append(signal)
    order = np.argsort(cosine_nodes)
    return z_nodes, cosine_nodes[order], np.asarray(by_angle, dtype=float).T[:, order]


def common_support_mask(xyz: np.ndarray, axis_vector: np.ndarray, cosine_nodes: np.ndarray) -> np.ndarray:
    cosine_alpha = xyz @ axis_vector
    return (cosine_alpha >= cosine_nodes[0]) & (cosine_alpha <= cosine_nodes[-1])


def project_pair(
    template_p0020: np.ndarray,
    template_p0025: np.ndarray,
    design: dict[str, Any],
    nuisance_name: str,
) -> dict[str, Any]:
    factor = design["cholesky"]
    whitened_20 = solve_triangular(factor, template_p0020, lower=True, check_finite=True)
    whitened_25 = solve_triangular(factor, template_p0025, lower=True, check_finite=True)
    nuisance_basis = design[f"{nuisance_name}_basis"]
    projected_20 = whitened_20 - nuisance_basis @ (nuisance_basis.T @ whitened_20)
    projected_25 = whitened_25 - nuisance_basis @ (nuisance_basis.T @ whitened_25)
    norm_20 = float(np.linalg.norm(projected_20))
    norm_25 = float(np.linalg.norm(projected_25))
    inner_product = float(projected_20 @ projected_25)
    cosine = None if norm_20 == 0.0 or norm_25 == 0.0 else float(np.clip(inner_product / (norm_20 * norm_25), -1.0, 1.0))
    pair_basis, pair_singular, pair_tolerance = P0022.orthogonal_columns(
        np.column_stack((projected_20, projected_25))
    )
    remaining_20 = (
        float(np.linalg.norm(projected_20 - projected_25 * (inner_product / (norm_25**2))))
        if norm_25 > 0.0 else norm_20
    )
    remaining_25 = (
        float(np.linalg.norm(projected_25 - projected_20 * (inner_product / (norm_20**2))))
        if norm_20 > 0.0 else norm_25
    )
    return {
        "nuisance_rank": design[f"{nuisance_name}_rank"],
        "p0020_projected_norm": norm_20,
        "p0025_projected_norm": norm_25,
        "signed_cosine_between_projected_templates": cosine,
        "two_template_span_rank_after_nuisance": int(pair_basis.shape[1]),
        "two_template_span_singular_values": pair_singular.tolist(),
        "two_template_span_svd_tolerance": pair_tolerance,
        "p0020_remaining_norm_after_p0025_free_amplitude": remaining_20,
        "p0025_remaining_norm_after_p0020_free_amplitude": remaining_25,
    }


def analyze_axis(
    rows: list[dict[str, Any]],
    xyz: np.ndarray,
    full_covariance: np.ndarray,
    axis_name: str,
    axis_vector: np.ndarray,
    p0020_grid: tuple[np.ndarray, np.ndarray, np.ndarray],
    p0025_grid: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> dict[str, Any]:
    z20, mu20, values20 = p0020_grid
    z25, mu25, values25 = p0025_grid
    if not np.array_equal(z20, z25) or not np.array_equal(mu20, mu25):
        raise ValueError("P-0020/P-0025 grids do not share identical z and cos(alpha) knots")
    support = common_support_mask(xyz, axis_vector, mu20)
    kept_indices = np.flatnonzero(support)
    selected_rows = [rows[index] for index in kept_indices]
    selected_xyz = xyz[support]
    source_indices = np.asarray([row["source_row"] for row in selected_rows], dtype=np.int64)
    covariance = full_covariance[np.ix_(source_indices, source_indices)]
    if not np.allclose(covariance, covariance.T, rtol=0.0, atol=1e-12):
        raise ValueError(f"selected covariance is not symmetric for axis {axis_name}")
    primary_nuisance, restrictive_nuisance = P0022.build_nuisance(selected_rows, selected_xyz)
    design = P0022.prepare_whitened_design(covariance, primary_nuisance, restrictive_nuisance)
    cosine_alpha = selected_xyz @ axis_vector
    redshifts = np.asarray([row["zHD"] for row in selected_rows], dtype=float)
    template20 = np.asarray([
        P0022.bilinear_interpolate(z, mu, z20, mu20, values20)
        for z, mu in zip(redshifts, cosine_alpha)
    ], dtype=float)
    template25 = np.asarray([
        P0022.bilinear_interpolate(z, mu, z25, mu25, values25)
        for z, mu in zip(redshifts, cosine_alpha)
    ], dtype=float)
    primary = project_pair(template20, template25, design, "primary")
    restrictive = project_pair(template20, template25, design, "restrictive")
    return {
        "axis": axis_name,
        "retained_rows": len(selected_rows),
        "excluded_rows_outside_common_angular_support": len(rows) - len(selected_rows),
        "distinct_CID_count": len({row["cid"] for row in selected_rows}),
        "common_cos_alpha_support": [float(mu20[0]), float(mu20[-1])],
        "primary_nuisance": primary,
        "restrictive_nuisance": restrictive,
        "primary_separation_gate_passed": min(
            primary["p0020_remaining_norm_after_p0025_free_amplitude"],
            primary["p0025_remaining_norm_after_p0020_free_amplitude"],
        ) > SEPARATION_THRESHOLD,
    }


def evaluate_profile_separation(
    rows: list[dict[str, Any]],
    source_row_count: int,
    full_covariance: np.ndarray,
    p0020: dict[str, Any],
    p0025: dict[str, Any],
) -> dict[str, Any]:
    xyz = P0022.xyz_from_metadata(rows)
    p0020_grid = template_grid(p0020, "nonuniform_fixture")
    p0025_grid = template_grid(p0025, "curvature_fixture")
    axes = [
        analyze_axis(rows, xyz, full_covariance, name, vector, p0020_grid, p0025_grid)
        for name, vector in P0022.AXES.items()
    ]
    passing_axes = [result["axis"] for result in axes if result["primary_separation_gate_passed"]]
    angular_knots = np.cos(np.deg2rad(NONAXIAL_ANGLES_DEGREES))
    return {
        "schema": "asap-ltb-profile-separation/1",
        "protocol": "P-0028",
        "scope": "metadata and STAT+SYS covariance only; comparison of two fixed synthetic distance templates",
        "template_definition": "for each model, 5*log10(D_L_fixture/D_L_homogeneous) at d=0.5 c/H0",
        "interpolation": {
            "redshift_knots": p0020_grid[0].tolist(),
            "alpha_degrees_knots": NONAXIAL_ANGLES_DEGREES.tolist(),
            "cos_alpha_support": [float(np.min(angular_knots)), float(np.max(angular_knots))],
            "method": "bilinear interpolation in zHD and cos(alpha); no extrapolation",
            "angular_half_step_radians": 5e-5,
        },
        "sample": {
            "metadata_source_rows": source_row_count,
            "metadata_eligible_rows_0p1_to_1p5": len(rows),
            "excluded_by_metadata_filter": source_row_count - len(rows),
            "repeat_rows_retained": True,
            "source_covariance_rows": int(full_covariance.shape[0]),
            "redshift_range_inclusive": [0.1, 1.5],
        },
        "nuisance_models": {
            "primary": "P-0022 survey x equatorial octant intercepts and occupied redshift-bin intercepts",
            "restrictive": "P-0022 primary nuisance plus fixed x/zHD, y/zHD, z/zHD dipoles",
            "projection": "reuse P-0022 Cholesky whitening and SVD nuisance bases",
        },
        "remaining_norm_interpretation": {
            "p0020_remaining_norm_after_p0025_free_amplitude": "noise-unit mismatch if P-0020 is true at unit amplitude and P-0025 refits only one real amplitude",
            "p0025_remaining_norm_after_p0020_free_amplitude": "noise-unit mismatch if P-0025 is true at unit amplitude and P-0020 refits only one real amplitude",
        },
        "directional_separation": axes,
        "criterion": {
            "definition": "minimum of both remaining norms exceeds 3 in at least one of six axes under primary nuisance",
            "threshold_noise_units_strictly_greater_than": SEPARATION_THRESHOLD,
            "passing_axes": passing_axes,
            "passed": bool(passing_axes),
        },
        "limits": [
            "Both profiles are prescribed numerical fixtures, not fitted histories or viable cosmology claims.",
            "The free-amplitude comparison is a template-separation diagnostic under the stated nuisance spaces.",
            "No observed distance outcomes enter this calculation.",
        ],
    }


def run(table_path: Path, covariance_path: Path, p0020_path: Path, p0025_path: Path) -> dict[str, Any]:
    table_hash = P0022.verify_digest(table_path, P0022.TABLE_SHA256)
    covariance_hash = P0022.verify_digest(covariance_path, P0022.COVARIANCE_SHA256)
    rows, source_row_count = P0022.read_metadata_table(table_path)
    if not rows:
        raise ValueError("metadata filtering retained no rows")
    full_covariance = P0022.read_covariance(covariance_path, source_row_count)
    if full_covariance.shape[0] != source_row_count:
        raise ValueError("source covariance dimension and table row count differ")
    if not np.allclose(full_covariance, full_covariance.T, rtol=0.0, atol=1e-12):
        raise ValueError("source STAT+SYS covariance is not symmetric within 1e-12")
    p0020 = load_json(p0020_path, "asap-offaxis-lambda-ltb/1")
    p0025 = load_json(p0025_path, "asap-curvature-offaxis/1")
    result = evaluate_profile_separation(rows, source_row_count, full_covariance, p0020, p0025)
    result["input"] = {
        "table_file": table_path.name,
        "table_sha256": table_hash,
        "covariance_file": covariance_path.name,
        "covariance_sha256": covariance_hash,
        "p0020_archive": p0020_path.name,
        "p0025_archive": p0025_path.name,
    }
    return result


def synthetic_archives() -> tuple[dict[str, Any], dict[str, Any]]:
    z_nodes = [0.1, 0.5, 1.0, 1.5]
    p0020_runs: dict[str, Any] = {"homogeneous": {"0.5": []}, "nonuniform_fixture": {"0.5": []}}
    p0025_runs: dict[str, Any] = {"homogeneous": {"0.5": []}, "curvature_fixture": {"0.5": []}}
    for angle in NONAXIAL_ANGLES_DEGREES:
        cosine = float(np.cos(np.deg2rad(angle)))
        twenty_homogeneous = []
        twenty_fixture = []
        twenty_five_homogeneous = []
        twenty_five_fixture = []
        for z in z_nodes:
            base = 1.0 + z
            signal20 = 0.03 * z + 0.04 * cosine + 0.05 * z * cosine
            signal25 = 0.02 * z**2 - 0.03 * cosine + 0.04 * z * cosine**2
            twenty_homogeneous.append({"target_z": z, "D_A_by_angular_half_step": {ANGULAR_HALF_STEP_KEY: {"D_L": base}}})
            twenty_fixture.append({"target_z": z, "D_A_by_angular_half_step": {ANGULAR_HALF_STEP_KEY: {"D_L": base * 10.0 ** (signal20 / 5.0)}}})
            twenty_five_homogeneous.append({"target_z": z, "D_A_by_angular_half_step": {ANGULAR_HALF_STEP_KEY: {"D_L": base}}})
            twenty_five_fixture.append({"target_z": z, "D_A_by_angular_half_step": {ANGULAR_HALF_STEP_KEY: {"D_L": base * 10.0 ** (signal25 / 5.0)}}})
        p0020_runs["homogeneous"]["0.5"].append({"alpha_degrees_from_outward_radial": float(angle), "distance_rows": twenty_homogeneous})
        p0020_runs["nonuniform_fixture"]["0.5"].append({"alpha_degrees_from_outward_radial": float(angle), "distance_rows": twenty_fixture})
        p0025_runs["homogeneous"]["0.5"].append({"alpha_degrees_from_outward_radial": float(angle), "distance_rows": twenty_five_homogeneous})
        p0025_runs["curvature_fixture"]["0.5"].append({"alpha_degrees_from_outward_radial": float(angle), "distance_rows": twenty_five_fixture})
    return (
        {"schema": "asap-offaxis-lambda-ltb/1", "target_redshifts": z_nodes, "runs": p0020_runs},
        {"schema": "asap-curvature-offaxis/1", "target_redshifts": z_nodes, "runs": p0025_runs},
    )


def self_test() -> dict[str, Any]:
    metadata = [
        "CID IDSURVEY zHD RA DEC UNUSED",
        "SN-A 1 0.1 5 10 unused",
        "SN-B 1 0.2 10 10 unused",
        "SN-C 1 0.5 20 10 unused",
        "SN-D 1 1.0 30 10 unused",
        "SN-A 1 0.15 15 10 unused",
        "SN-E 1 0.1 185 10 unused",
        "SN-F 1 0.2 190 10 unused",
        "SN-G 1 0.5 200 10 unused",
        "SN-H 1 1.0 210 10 unused",
        "SN-I 2 0.5 0 0 unused",
    ]
    rows, source_count = P0022.parse_metadata_lines(metadata)
    assert source_count == 10 and len(rows) == 10
    p0020, p0025 = synthetic_archives()
    grid20 = template_grid(p0020, "nonuniform_fixture")
    grid25 = template_grid(p0025, "curvature_fixture")
    assert np.array_equal(grid20[0], grid25[0]) and np.array_equal(grid20[1], grid25[1])
    xyz = P0022.xyz_from_metadata(rows)
    plus_x_support = common_support_mask(xyz, P0022.AXES["+X"], grid20[1])
    assert np.count_nonzero(~plus_x_support) == 1
    source_indices = np.asarray([rows[index]["source_row"] for index in np.flatnonzero(plus_x_support)])
    assert source_indices.tolist() == list(range(9))
    covariance = 0.04 * np.eye(source_count)
    result = analyze_axis(rows, xyz, covariance, "+X", P0022.AXES["+X"], grid20, grid25)
    assert result["retained_rows"] == 9 and result["distinct_CID_count"] == 8
    assert result["primary_nuisance"]["two_template_span_rank_after_nuisance"] == 2
    assert result["primary_nuisance"]["p0020_remaining_norm_after_p0025_free_amplitude"] > 0.0
    assert result["primary_nuisance"]["p0025_remaining_norm_after_p0020_free_amplitude"] > 0.0
    assert result["restrictive_nuisance"]["p0020_projected_norm"] <= result["primary_nuisance"]["p0020_projected_norm"] + 1e-10
    assert result["restrictive_nuisance"]["p0025_projected_norm"] <= result["primary_nuisance"]["p0025_projected_norm"] + 1e-10
    all_axes = evaluate_profile_separation(rows, source_count, covariance, p0020, p0025)
    assert len(all_axes["directional_separation"]) == 6
    assert all(item["primary_nuisance"]["two_template_span_rank_after_nuisance"] in (0, 1, 2)
               for item in all_axes["directional_separation"])
    return {
        "self_test": "passed",
        "synthetic_assertions": 10,
        "scope": "shared P-0022 metadata/covariance/whitening helpers, common support, interpolation, pair projection and free-amplitude separation",
        "real_table_opened": False,
        "real_covariance_opened": False,
        "official_profiles_scored": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only fixtures; no real inputs are opened")
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    parser.add_argument("--covariance", type=Path, default=DEFAULT_COVARIANCE)
    parser.add_argument("--p0020", type=Path, default=DEFAULT_P0020)
    parser.add_argument("--p0025", type=Path, default=DEFAULT_P0025)
    arguments = parser.parse_args()
    output = self_test() if arguments.self_test else run(arguments.table, arguments.covariance, arguments.p0020, arguments.p0025)
    print(json.dumps(output, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
