#!/usr/bin/env python3
"""P-0022 covariance-only sensitivity of Pantheon+ coverage to the fixed LTB template.

The scored path reads only CID, IDSURVEY, zHD, RA and DEC from the pinned table,
the aligned STAT+SYS covariance, and archived synthetic P-0018/P-0020 distances.
It never loads an observed distance or residual column.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import chi2, ncx2


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TABLE = ROOT / ".git" / "asap-session-inputs" / "pantheon.dat"
DEFAULT_COVARIANCE = ROOT / ".git" / "asap-session-inputs" / "pantheon-stat-sys.cov"
DEFAULT_AXIAL = ROOT / "results" / "axial-ltb.json"
DEFAULT_OFFAXIS = ROOT / "results" / "offaxis-ltb.json"
TABLE_SHA256 = "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8"
COVARIANCE_SHA256 = "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc"
ALLOWED_COLUMNS = ("CID", "IDSURVEY", "zHD", "RA", "DEC")
REDSHIFT_KNOTS = np.array([0.1, 0.5, 1.0, 1.5], dtype=float)
ANGLE_KNOTS_DEGREES = np.array([0.0, 2.0, 30.0, 60.0, 90.0, 120.0, 150.0, 178.0, 180.0])
ANGULAR_HALF_STEP_KEY = "5.0e-05"
AXES = {
    "+X": np.array([1.0, 0.0, 0.0]),
    "-X": np.array([-1.0, 0.0, 0.0]),
    "+Y": np.array([0.0, 1.0, 0.0]),
    "-Y": np.array([0.0, -1.0, 0.0]),
    "+Z": np.array([0.0, 0.0, 1.0]),
    "-Z": np.array([0.0, 0.0, -1.0]),
}
POWER_ALPHA = 0.01
POWER_THRESHOLD = float(chi2.ppf(1.0 - POWER_ALPHA, 1))
DETECTABLE_POWER = 0.8


def verify_digest(path: Path, expected: str) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    actual = digest.hexdigest()
    if actual.lower() != expected.lower():
        raise ValueError(f"{path.name} SHA-256 mismatch: {actual}")
    return actual


def parse_metadata_lines(lines: list[str]) -> tuple[list[dict[str, Any]], int]:
    if not lines:
        raise ValueError("Pantheon+ table is empty")
    header = lines[0].split()
    missing = [field for field in ALLOWED_COLUMNS if field not in header]
    if missing:
        raise ValueError(f"metadata header is missing required fields: {missing}")
    indexes = {field: header.index(field) for field in ALLOWED_COLUMNS}
    rows: list[dict[str, Any]] = []
    source_row_count = 0
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) < len(header):
            raise ValueError(f"source row {source_row_count} has fewer fields than the header")
        source_row = source_row_count
        source_row_count += 1
        cid = fields[indexes["CID"]]
        survey = fields[indexes["IDSURVEY"]]
        try:
            redshift = float(fields[indexes["zHD"]])
            ra = float(fields[indexes["RA"]])
            dec = float(fields[indexes["DEC"]])
        except ValueError:
            continue
        if not cid or not survey or not all(np.isfinite(value) for value in (redshift, ra, dec)):
            continue
        if redshift < 0.1 or redshift > 1.5 or ra < 0.0 or ra > 360.0 or dec < -90.0 or dec > 90.0:
            continue
        rows.append({
            "cid": cid,
            "survey": survey,
            "zHD": redshift,
            "ra_deg": ra,
            "dec_deg": dec,
            "source_row": source_row,
        })
    return rows, source_row_count


def read_metadata_table(path: Path) -> tuple[list[dict[str, Any]], int]:
    with path.open("r", encoding="utf-8") as stream:
        return parse_metadata_lines(stream.readlines())


def read_covariance(path: Path, expected_size: int) -> np.ndarray:
    vector = np.loadtxt(path, dtype=float)
    if vector.ndim != 1 or vector.size == 0:
        raise ValueError("STAT+SYS covariance must be the pinned flat matrix format")
    size_value = float(vector[0])
    size = int(size_value)
    if size_value != size or size != expected_size or vector.size != 1 + size * size:
        raise ValueError(
            f"covariance dimensions do not match table rows: header={size_value}, rows={expected_size}, values={vector.size}"
        )
    matrix = vector[1:].reshape(size, size)
    if not np.all(np.isfinite(matrix)):
        raise ValueError("STAT+SYS covariance contains nonfinite entries")
    return matrix


def xyz_from_metadata(rows: list[dict[str, Any]]) -> np.ndarray:
    ra = np.deg2rad(np.mod(np.asarray([row["ra_deg"] for row in rows], dtype=float), 360.0))
    dec = np.deg2rad(np.asarray([row["dec_deg"] for row in rows], dtype=float))
    cos_dec = np.cos(dec)
    return np.column_stack((cos_dec * np.cos(ra), cos_dec * np.sin(ra), np.sin(dec)))


def build_nuisance(rows: list[dict[str, Any]], xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    cell_keys = [
        (row["survey"], *(1 if component >= 0.0 else -1 for component in direction))
        for row, direction in zip(rows, xyz)
    ]
    distinct_cells = sorted(set(cell_keys))
    cell_index = {key: index for index, key in enumerate(distinct_cells)}
    codes = np.asarray([cell_index[key] for key in cell_keys], dtype=np.int64)
    cell_columns = np.eye(len(distinct_cells), dtype=float)[codes]
    redshifts = np.asarray([row["zHD"] for row in rows], dtype=float)
    redshift_bin_codes = np.searchsorted(np.array([0.2, 0.4, 0.8]), redshifts, side="right")
    occupied_bins = np.unique(redshift_bin_codes)
    redshift_columns = np.column_stack([redshift_bin_codes == value for value in occupied_bins]).astype(float)
    primary = np.column_stack((cell_columns, redshift_columns))
    velocity_dipoles = xyz / redshifts[:, None]
    restrictive = np.column_stack((primary, velocity_dipoles))
    return primary, restrictive


def _bracket(nodes: np.ndarray, value: float, label: str) -> tuple[int, int, float]:
    if not np.isfinite(value) or value < nodes[0] or value > nodes[-1]:
        raise ValueError(f"{label}={value} is outside the archived model grid [{nodes[0]}, {nodes[-1]}]")
    if value == nodes[-1]:
        return len(nodes) - 2, len(nodes) - 1, 1.0
    upper = int(np.searchsorted(nodes, value, side="right"))
    lower = max(0, upper - 1)
    fraction = (value - nodes[lower]) / (nodes[upper] - nodes[lower])
    return lower, upper, float(fraction)


def bilinear_interpolate(
    redshift: float,
    cosine_angle: float,
    redshift_nodes: np.ndarray,
    cosine_nodes: np.ndarray,
    values: np.ndarray,
) -> float:
    z0, z1, fz = _bracket(redshift_nodes, redshift, "zHD")
    a0, a1, fa = _bracket(cosine_nodes, cosine_angle, "cos(alpha)")
    v00 = values[z0, a0]
    v01 = values[z0, a1]
    v10 = values[z1, a0]
    v11 = values[z1, a1]
    low_z = v00 * (1.0 - fa) + v01 * fa
    high_z = v10 * (1.0 - fa) + v11 * fa
    return float(low_z * (1.0 - fz) + high_z * fz)


def distance_grid_from_archives(axial: dict[str, Any], offaxis: dict[str, Any], offset: float) -> tuple[np.ndarray, np.ndarray]:
    if axial.get("schema") != "asap-axial-lambda-ltb/1" or offaxis.get("schema") != "asap-offaxis-lambda-ltb/1":
        raise ValueError("P-0018/P-0020 archived distance schema mismatch")
    z_nodes = np.asarray(offaxis["target_redshifts"], dtype=float)
    if not np.array_equal(z_nodes, REDSHIFT_KNOTS):
        raise ValueError(f"off-axis archive redshift grid mismatch: {z_nodes.tolist()}")
    cosine_nodes = np.cos(np.deg2rad(ANGLE_KNOTS_DEGREES))
    order = np.argsort(cosine_nodes)
    cosine_nodes = cosine_nodes[order]
    models = ("homogeneous", "nonuniform_fixture")
    distance_by_model: dict[str, np.ndarray] = {}
    for model in models:
        by_angle = []
        for alpha in ANGLE_KNOTS_DEGREES:
            if alpha == 0.0 or alpha == 180.0:
                direction = "outward" if alpha == 0.0 else "inward"
                axial_rows = axial["runs"][model][f"{offset:g}"]["directions"][direction]["tolerance_runs"]["tight"]["distances"]
                distance_values = np.asarray([row["D_L"] for row in axial_rows if row["z"] in REDSHIFT_KNOTS], dtype=float)
            else:
                angle_rows = offaxis["runs"][model][f"{offset:g}"]
                angle_row = next(
                    result for result in angle_rows
                    if float(result["alpha_degrees_from_outward_radial"]) == float(alpha)
                )
                distance_values = np.asarray([
                    row["D_A_by_angular_half_step"][ANGULAR_HALF_STEP_KEY]["D_L"]
                    for row in angle_row["distance_rows"]
                ], dtype=float)
            if distance_values.size != z_nodes.size or np.any(~np.isfinite(distance_values)) or np.any(distance_values <= 0.0):
                raise ValueError(f"invalid archived D_L values for {model}, d={offset}, alpha={alpha}")
            by_angle.append(distance_values)
        distance_by_model[model] = np.asarray(by_angle, dtype=float).T[:, order]
    template = 5.0 * np.log10(distance_by_model["nonuniform_fixture"] / distance_by_model["homogeneous"])
    return z_nodes, template


def orthogonal_columns(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    left, singular, _right = np.linalg.svd(matrix, full_matrices=False)
    if singular.size == 0:
        return np.empty((matrix.shape[0], 0)), singular, 0.0
    tolerance = max(matrix.shape) * np.finfo(float).eps * singular[0]
    keep = singular > tolerance
    return left[:, keep], singular[keep], float(tolerance)


def prepare_whitened_design(covariance: np.ndarray, primary: np.ndarray, restrictive: np.ndarray) -> dict[str, Any]:
    factor = cholesky(covariance, lower=True, check_finite=True)
    primary_whitened = solve_triangular(factor, primary, lower=True, check_finite=True)
    restrictive_whitened = solve_triangular(factor, restrictive, lower=True, check_finite=True)
    primary_basis, primary_singular, primary_tolerance = orthogonal_columns(primary_whitened)
    restrictive_basis, restrictive_singular, restrictive_tolerance = orthogonal_columns(restrictive_whitened)
    return {
        "cholesky": factor,
        "primary_whitened": primary_whitened,
        "restrictive_whitened": restrictive_whitened,
        "primary_basis": primary_basis,
        "restrictive_basis": restrictive_basis,
        "primary_rank": int(primary_basis.shape[1]),
        "restrictive_rank": int(restrictive_basis.shape[1]),
        "primary_singular_max": float(primary_singular[0]) if primary_singular.size else 0.0,
        "restrictive_singular_max": float(restrictive_singular[0]) if restrictive_singular.size else 0.0,
        "primary_tolerance": primary_tolerance,
        "restrictive_tolerance": restrictive_tolerance,
    }


def sensitivity_for_template(template: np.ndarray, design: dict[str, Any]) -> dict[str, Any]:
    whitened = solve_triangular(design["cholesky"], template, lower=True, check_finite=True)
    raw_squared_norm = float(whitened @ whitened)
    results: dict[str, Any] = {}
    for name in ("primary", "restrictive"):
        basis = design[f"{name}_basis"]
        residual = whitened - basis @ (basis.T @ whitened)
        projected_squared_norm = max(0.0, float(residual @ residual))
        combined = np.column_stack((design[f"{name}_whitened"], whitened))
        combined_basis, _combined_singular, _combined_tolerance = orthogonal_columns(combined)
        increment = int(combined_basis.shape[1] - design[f"{name}_rank"])
        power = float(ncx2.sf(POWER_THRESHOLD, 1, projected_squared_norm))
        results[name] = {
            "nuisance_rank": design[f"{name}_rank"],
            "rank_with_template": design[f"{name}_rank"] + increment,
            "template_rank_increment": increment,
            "whitened_squared_norm_before_projection": raw_squared_norm,
            "projected_squared_norm": projected_squared_norm,
            "unit_fixture_noncentrality": projected_squared_norm,
            "chi_square_1_critical_value_at_1pct": POWER_THRESHOLD,
            "unit_fixture_power": power,
        }
    return results


def evaluate_sensitivity(
    rows: list[dict[str, Any]],
    xyz: np.ndarray,
    covariance: np.ndarray,
    axial: dict[str, Any],
    offaxis: dict[str, Any],
) -> dict[str, Any]:
    primary_nuisance, restrictive_nuisance = build_nuisance(rows, xyz)
    design = prepare_whitened_design(covariance, primary_nuisance, restrictive_nuisance)
    z_nodes = None
    cosine_nodes = np.sort(np.cos(np.deg2rad(ANGLE_KNOTS_DEGREES)))
    axis_results: list[dict[str, Any]] = []
    for offset in (0.1, 0.5):
        z_nodes, template_grid = distance_grid_from_archives(axial, offaxis, offset)
        for axis_name, axis_vector in AXES.items():
            cosine_alpha = xyz @ axis_vector
            template = np.asarray([
                bilinear_interpolate(float(row["zHD"]), float(cosine), z_nodes, cosine_nodes, template_grid)
                for row, cosine in zip(rows, cosine_alpha)
            ], dtype=float)
            information = sensitivity_for_template(template, design)
            axis_results.append({
                "observer_offset_c_over_H0": offset,
                "outward_axis": axis_name,
                "sample_rows": len(rows),
                "distinct_CID_count": len({row["cid"] for row in rows}),
                "template_rms_magnitude_contrast": float(np.sqrt(np.mean(template * template))),
                "primary_nuisance": information["primary"],
                "velocity_dipole_restrictive_nuisance": information["restrictive"],
            })
    offset_half = [
        result for result in axis_results
        if result["observer_offset_c_over_H0"] == 0.5
    ]
    detectable_directions = [
        result["outward_axis"] for result in offset_half
        if result["primary_nuisance"]["unit_fixture_power"] >= DETECTABLE_POWER
    ]
    return {
        "schema": "asap-ltb-survey-sensitivity/1",
        "scope": "metadata and STAT+SYS covariance only; synthetic unit-template expected signal, no observed distance outcomes",
        "units": {
            "template": "magnitude contrast 5*log10(D_L_fixture/D_L_homogeneous)",
            "distance": "c=H0=1 archive units",
        },
        "sample": {
            "rows": len(rows),
            "distinct_CID_count": len({row["cid"] for row in rows}),
            "repeat_rows_retained": True,
            "redshift_range_inclusive": [0.1, 1.5],
            "redshift_bin_starts": [0.1, 0.2, 0.4, 0.8],
            "survey_sky_cell_count": int(primary_nuisance.shape[1] - len(np.unique(np.searchsorted([0.2, 0.4, 0.8], [row["zHD"] for row in rows], side="right")))),
        },
        "archive_interpolation": {
            "redshift_knots": REDSHIFT_KNOTS.tolist(),
            "alpha_degrees_knots": ANGLE_KNOTS_DEGREES.tolist(),
            "angular_coordinate": "cos(alpha)",
            "interpolated_quantity": "5*log10(D_L_nonuniform_fixture/D_L_homogeneous)",
            "offaxis_angular_half_step_radians": 5e-5,
            "axial_endpoints": "P-0018 tight outward at alpha=0 and inward at alpha=180 degrees",
            "extrapolation": "blocked",
        },
        "nuisance_models": {
            "primary": "one indicator per observed IDSURVEY x equatorial Cartesian octant cell plus one per occupied redshift bin",
            "restrictive": "primary nuisance plus x/zHD, y/zHD, z/zHD fixed velocity-dipole columns",
            "orthogonalization": "Cholesky whitening followed by SVD with max(matrix dimensions)*machine epsilon*largest singular value tolerance",
        },
        "power_definition": {
            "test": "single fixed unit-amplitude template; chi-square with 1 degree of freedom",
            "two_sided_tail_probability": POWER_ALPHA,
            "power_gate": DETECTABLE_POWER,
            "noncentrality": "projected squared whitened norm of unit fixture",
        },
        "directions": axis_results,
        "detectability_criterion_at_offset_0p5": {
            "criterion": "at least 80% pointwise power for at least one of six declared outward directions under primary nuisance",
            "passing_directions": detectable_directions,
            "passed": bool(detectable_directions),
        },
        "limits": [
            "The nonuniform bang-time profile is a numerical fixture, not an empirically viable cosmology claim.",
            "Power is conditional on the fixed template, selected sample, covariance and stated nuisance spans.",
            "No measured residuals or observed outcomes enter this calculation.",
        ],
    }


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as stream:
        value = json.load(stream)
    if not isinstance(value, dict):
        raise ValueError(f"archive is not a JSON object: {path}")
    return value


def run(table_path: Path, covariance_path: Path, axial_path: Path, offaxis_path: Path) -> dict[str, Any]:
    table_digest = verify_digest(table_path, TABLE_SHA256)
    covariance_digest = verify_digest(covariance_path, COVARIANCE_SHA256)
    rows, source_row_count = read_metadata_table(table_path)
    full_covariance = read_covariance(covariance_path, source_row_count)
    if not rows:
        raise ValueError("metadata selection retained no rows")
    source_indices = np.asarray([row["source_row"] for row in rows], dtype=np.int64)
    covariance = full_covariance[np.ix_(source_indices, source_indices)]
    if not np.allclose(covariance, covariance.T, rtol=0.0, atol=1e-12):
        raise ValueError("Selected STAT+SYS covariance is not symmetric within 1e-12")
    xyz = xyz_from_metadata(rows)
    axial = load_json(axial_path)
    offaxis = load_json(offaxis_path)
    result = evaluate_sensitivity(rows, xyz, covariance, axial, offaxis)
    result["input"] = {
        "table_path": str(table_path.resolve()),
        "table_sha256": table_digest,
        "covariance_path": str(covariance_path.resolve()),
        "covariance_sha256": covariance_digest,
        "table_source_rows": source_row_count,
        "covariance_source_rows": int(full_covariance.shape[0]),
        "axial_archive": str(axial_path.resolve()),
        "offaxis_archive": str(offaxis_path.resolve()),
    }
    result["sample"]["excluded_source_rows"] = source_row_count - len(rows)
    result["sample"]["covariance_positive_definite"] = True
    return result


def synthetic_archives() -> tuple[dict[str, Any], dict[str, Any]]:
    z_values = REDSHIFT_KNOTS.tolist()
    alpha_values = [float(value) for value in ANGLE_KNOTS_DEGREES]
    axial_runs: dict[str, Any] = {}
    offaxis_runs: dict[str, Any] = {}
    for model in ("homogeneous", "nonuniform_fixture"):
        sign = 0.0 if model == "homogeneous" else 1.0
        axial_runs[model] = {}
        offaxis_runs[model] = {}
        for offset in (0.1, 0.5):
            offset_key = f"{offset:g}"
            axial_runs[model][offset_key] = {"directions": {}}
            for direction, alpha in (("outward", 0.0), ("inward", 180.0)):
                values = [
                    (1.0 + 0.2 * z) * 10.0 ** (sign * (0.01 * z + 0.02 * np.cos(np.deg2rad(alpha))) / 5.0)
                    for z in z_values
                ]
                axial_runs[model][offset_key]["directions"][direction] = {
                    "tolerance_runs": {"tight": {"distances": [{"z": z, "D_L": value} for z, value in zip(z_values, values)]}}
                }
            offaxis_runs[model][offset_key] = []
            for alpha in alpha_values[1:-1]:
                values = [
                    (1.0 + 0.2 * z) * 10.0 ** (sign * (0.01 * z + 0.02 * np.cos(np.deg2rad(alpha))) / 5.0)
                    for z in z_values
                ]
                offaxis_runs[model][offset_key].append({
                    "alpha_degrees_from_outward_radial": alpha,
                    "distance_rows": [
                        {"D_A_by_angular_half_step": {ANGULAR_HALF_STEP_KEY: {"D_L": value}}}
                        for value in values
                    ],
                })
    return (
        {"schema": "asap-axial-lambda-ltb/1", "runs": axial_runs},
        {"schema": "asap-offaxis-lambda-ltb/1", "target_redshifts": z_values, "runs": offaxis_runs},
    )


def self_test() -> dict[str, Any]:
    fixture = io.StringIO(
        "CID IDSURVEY zHD RA DEC UNUSED\n"
        "SN-A 1 0.1 0 0 ignored\n"
        "SN-B 1 0.5 90 0 ignored\n"
        "SN-C 2 1.0 0 90 ignored\n"
        "SN-A 2 1.5 180 0 ignored\n"
        "SN-OUT 3 1.6 30 30 ignored\n"
    )
    rows, source_count = parse_metadata_lines(fixture.readlines())
    assert source_count == 5
    assert len(rows) == 4 and len({row["cid"] for row in rows}) == 3
    assert [row["source_row"] for row in rows] == [0, 1, 2, 3]

    axial, offaxis = synthetic_archives()
    z_nodes, template_grid = distance_grid_from_archives(axial, offaxis, 0.1)
    cosine_nodes = np.sort(np.cos(np.deg2rad(ANGLE_KNOTS_DEGREES)))
    z_probe = 0.3
    mu_probe = 0.5
    interpolated = bilinear_interpolate(z_probe, mu_probe, z_nodes, cosine_nodes, template_grid)
    expected = 0.01 * z_probe + 0.02 * mu_probe
    assert abs(interpolated - expected) < 2e-6
    try:
        bilinear_interpolate(1.5001, 0.0, z_nodes, cosine_nodes, template_grid)
    except ValueError:
        pass
    else:
        raise AssertionError("interpolation must reject redshift extrapolation")

    design_rows = [
        {"cid": f"D{i}", "survey": "1", "zHD": z, "ra_deg": ra, "dec_deg": 10.0}
        for i, (z, ra) in enumerate(zip(
            [0.1, 0.2, 0.5, 1.0, 0.1, 0.2, 0.5, 1.0],
            [5.0, 10.0, 20.0, 30.0, 185.0, 190.0, 200.0, 210.0],
        ))
    ]
    xyz = xyz_from_metadata(design_rows)
    primary, restrictive = build_nuisance(design_rows, xyz)
    covariance = np.eye(len(design_rows)) * 0.04
    design = prepare_whitened_design(covariance, primary, restrictive)
    constant = np.ones(len(design_rows))
    info = sensitivity_for_template(constant, design)
    assert info["primary"]["projected_squared_norm"] < 1e-20
    assert abs(info["primary"]["unit_fixture_power"] - POWER_ALPHA) < 1e-12
    assert info["restrictive"]["projected_squared_norm"] <= info["primary"]["projected_squared_norm"] + 1e-12
    planted_template = np.array([-0.02, 0.03, -0.01, 0.04, 0.05, -0.03, 0.02, 0.08])
    planted_info = sensitivity_for_template(planted_template, design)
    assert planted_info["primary"]["projected_squared_norm"] > 0.0
    assert planted_info["restrictive"]["projected_squared_norm"] <= planted_info["primary"]["projected_squared_norm"] + 1e-12

    full_synthetic = evaluate_sensitivity(rows, xyz_from_metadata(rows), np.eye(len(rows)) * 0.04, axial, offaxis)
    assert len(full_synthetic["directions"]) == 12
    assert all("unit_fixture_power" in item["primary_nuisance"] for item in full_synthetic["directions"])

    return {
        "self_test": "passed",
        "synthetic_assertions": 12,
        "scope": "metadata whitelist, repeated CID retention, archive interpolation/no-extrapolation, and covariance projection only",
        "real_table_opened": False,
        "real_covariance_opened": False,
        "real_power_path_scored": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic fixture only; no real source files are opened")
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    parser.add_argument("--covariance", type=Path, default=DEFAULT_COVARIANCE)
    parser.add_argument("--axial", type=Path, default=DEFAULT_AXIAL)
    parser.add_argument("--offaxis", type=Path, default=DEFAULT_OFFAXIS)
    args = parser.parse_args()
    output = self_test() if args.self_test else run(args.table, args.covariance, args.axial, args.offaxis)
    print(json.dumps(output, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
