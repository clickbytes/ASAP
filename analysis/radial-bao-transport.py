#!/usr/bin/env python3
"""P-0045 transported-ruler BAO design in the simultaneous-bang curvature fixture.

No observed DESI mean value is parsed or used. The mean file supplies only its
redshift and quantity columns; the covariance supplies the frozen weighting.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import sys

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MEAN = ROOT / ".git" / "asap-session-inputs" / "desi-dr2-bao-mean.txt"
DEFAULT_COVARIANCE = ROOT / ".git" / "asap-session-inputs" / "desi-dr2-bao-cov.txt"
DEFAULT_MANIFEST = ROOT / "research" / "desi-dr2-bao-input-hashes.json"
SEEDING_SCALES = (0.01, 0.02)
OMEGA_M = 0.3
RD_MPC = 147.09
H0_KM_S_MPC = 70.0
C_KM_S = 299_792.458
RD_HUBBLE_UNITS = RD_MPC * H0_KM_S_MPC / C_KM_S
MAX_HOMOGENEITY_RELATIVE_ERROR = 1e-8
MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT = 1e-5
NOISE_UNIT_THRESHOLD = 3.0
QUANTITY_FIELDS = {
    "DM_over_rs": "transverse",
    "DH_over_rs": "radial",
    "DV_over_rs": "angle_averaged",
}


def load_neighbor(module_name: str, file_name: str):
    module_path = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


# Reuse the simultaneous-bang curvature shell solution and the established
# rank-aware SVD helper. Importing either module reads no survey files.
CURVATURE = load_neighbor("asap_p0045_curvature_solver", "curvature-ltb.py")
P0022 = load_neighbor("asap_p0045_whitening_helper", "ltb-survey-sensitivity.py")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_required_hashes(manifest_path: Path, names: tuple[str, ...]) -> dict[str, str]:
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("input hash manifest must be a filename-to-SHA256 object")
    hashes = {}
    for name in names:
        value = manifest.get(name)
        if not isinstance(value, str) or len(value) != 64:
            raise ValueError(f"input hash manifest has no valid SHA-256 for {name}")
        try:
            int(value, 16)
        except ValueError as error:
            raise ValueError(f"input hash manifest has an invalid SHA-256 for {name}") from error
        hashes[name] = value.lower()
    return hashes


def verify_digest(path: Path, expected: str) -> str:
    actual = sha256_file(path)
    if actual.lower() != expected.lower():
        raise ValueError(f"{Path(path).name} SHA-256 mismatch")
    return actual


def _selected_tokens(line: str, selected_columns: set[int]) -> dict[int, str]:
    """Slice only requested whitespace tokens; skipped tokens are never captured."""
    if not selected_columns or min(selected_columns) < 0:
        raise ValueError("selected metadata columns must be nonnegative")
    output = {}
    cursor = 0
    for column in range(max(selected_columns) + 1):
        while cursor < len(line) and line[cursor].isspace():
            cursor += 1
        start = cursor
        while cursor < len(line) and not line[cursor].isspace():
            cursor += 1
        if start == cursor:
            raise ValueError("mean row is missing a selected metadata token")
        if column in selected_columns:
            output[column] = line[start:cursor]
    return output


def parse_mean_metadata_lines(lines) -> tuple[list[dict[str, object]], dict[str, int]]:
    """Parse redshift and quantity only; the outcome token is skipped by position."""
    labels = None
    metadata_rows: list[dict[str, object]] = []
    for line_number, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#"):
            bracket_labels = re.findall(r"\[([^\]]+)\]", stripped)
            if bracket_labels:
                normalized = [label.strip().lower().replace(" ", "_") for label in bracket_labels]
                if "z" not in normalized or "quantity" not in normalized:
                    raise ValueError("mean header must identify z and quantity columns")
                labels = {name: index for index, name in enumerate(normalized)}
            continue
        if labels is None:
            raise ValueError("mean file has no bracketed metadata header")
        z_column = labels["z"]
        quantity_column = labels["quantity"]
        tokens = _selected_tokens(stripped, {z_column, quantity_column})
        try:
            redshift = float(tokens[z_column])
        except ValueError as error:
            raise ValueError(f"invalid redshift on mean row {len(metadata_rows)}") from error
        quantity = tokens[quantity_column]
        if not math.isfinite(redshift) or redshift <= 0.0:
            raise ValueError(f"invalid redshift on mean row {len(metadata_rows)}")
        if quantity not in QUANTITY_FIELDS:
            raise ValueError(f"unsupported BAO quantity {quantity!r} on mean row {len(metadata_rows)}")
        metadata_rows.append({
            "source_index": len(metadata_rows),
            "redshift": redshift,
            "quantity": quantity,
        })
    if labels is None or not metadata_rows:
        raise ValueError("mean input is missing its metadata header or rows")
    return metadata_rows, labels


def read_mean_metadata(path: Path) -> tuple[list[dict[str, object]], dict[str, int]]:
    with Path(path).open("r", encoding="utf-8") as stream:
        return parse_mean_metadata_lines(stream)


def covariance_shape(path: Path) -> tuple[int, int]:
    rows = 0
    width = None
    with Path(path).open("r", encoding="utf-8") as stream:
        for line in stream:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            count = sum(1 for _ in re.finditer(r"\S+", stripped))
            if width is None:
                width = count
            elif count != width:
                raise ValueError("covariance rows do not have a constant column count")
            rows += 1
    if rows == 0 or width is None:
        raise ValueError("covariance input is empty")
    return rows, width


def read_covariance(path: Path, expected_size: int) -> np.ndarray:
    covariance = np.loadtxt(path, dtype=float)
    if covariance.shape != (expected_size, expected_size):
        raise ValueError(
            f"covariance shape {covariance.shape} does not match {expected_size} mean rows"
        )
    if np.any(~np.isfinite(covariance)):
        raise ValueError("covariance contains nonfinite entries")
    if not np.allclose(covariance, covariance.T, rtol=0.0, atol=1e-12):
        raise ValueError("covariance is not symmetric")
    return covariance


def retained_metadata(metadata_rows: list[dict[str, object]]) -> list[dict[str, object]]:
    return [row for row in metadata_rows if float(row["redshift"]) <= 1.5]


def flat_expansion(redshift: float, omega_m: float = OMEGA_M) -> tuple[float, float]:
    if not (0.0 < omega_m < 1.0) or redshift <= 0.0:
        raise ValueError("flat reference requires 0 < Omega_m < 1 and positive redshift")
    e_z = math.sqrt(omega_m * (1.0 + redshift) ** 3 + 1.0 - omega_m)
    chi = quad(
        lambda value: 1.0 / math.sqrt(omega_m * (1.0 + value) ** 3 + 1.0 - omega_m),
        0.0,
        redshift,
        epsabs=2e-13,
        epsrel=2e-13,
        limit=200,
    )[0]
    return chi, e_z


def flat_bao_summary(redshift: float, quantity: str, omega_m: float = OMEGA_M) -> float:
    chi, e_z = flat_expansion(redshift, omega_m)
    dm = chi / RD_HUBBLE_UNITS
    dh = 1.0 / (e_z * RD_HUBBLE_UNITS)
    if quantity == "DM_over_rs":
        return dm
    if quantity == "DH_over_rs":
        return dh
    if quantity == "DV_over_rs":
        return (redshift * chi * chi / e_z) ** (1.0 / 3.0) / RD_HUBBLE_UNITS
    raise ValueError(f"unsupported BAO quantity {quantity!r}")


def trace_central_ray(target_redshifts, nonuniform: bool, rtol: float = 1e-11, atol: float = 1e-13):
    targets = np.asarray(target_redshifts, dtype=float)
    if targets.ndim != 1 or len(targets) == 0 or np.any(~np.isfinite(targets)):
        raise ValueError("target redshifts must be a finite nonempty vector")
    if np.any(targets <= 0.0) or np.any(np.diff(targets) <= 0.0):
        raise ValueError("target redshifts must be positive and strictly increasing")
    initial_time = CURVATURE.age_integral(1.0, 0.0)
    diagnostics = {"minimum_R_r": math.inf, "minimum_metric": math.inf, "minimum_A_t": math.inf}

    def rhs(radius, state):
        coordinate_time, redshift = state
        _areal, radial, _time_derivative, radial_speed, metric = CURVATURE.shell_state(
            coordinate_time, radius, nonuniform
        )
        if metric <= 0.0:
            raise ValueError("central ray encountered nonpositive radial metric")
        a = radial / math.sqrt(metric)
        a_t = radial_speed / math.sqrt(metric)
        if a <= 0.0 or a_t <= 0.0:
            raise ValueError("central ray encountered a nonpositive radial scale or expansion")
        diagnostics["minimum_R_r"] = min(diagnostics["minimum_R_r"], float(radial))
        diagnostics["minimum_metric"] = min(diagnostics["minimum_metric"], float(metric))
        diagnostics["minimum_A_t"] = min(diagnostics["minimum_A_t"], float(a_t))
        return -a, (1.0 + redshift) * a_t

    def endpoint(_radius, state):
        return state[1] - float(targets[-1])

    endpoint.terminal = True
    endpoint.direction = 1.0
    solution = solve_ivp(
        rhs,
        (0.0, 2.0),
        (initial_time, 0.0),
        method="DOP853",
        rtol=rtol,
        atol=atol,
        dense_output=True,
        events=endpoint,
    )
    if not solution.success or len(solution.t_events[0]) != 1:
        raise ValueError("central ray did not reach the largest requested redshift")
    if np.any(np.diff(solution.y[1]) <= 0.0):
        raise ValueError("central ray redshift is nonmonotone")
    end_radius = float(solution.t_events[0][0])
    result = {}
    for target in targets:
        if target == targets[-1]:
            radius = end_radius
        else:
            radius = brentq(
                lambda value: float(solution.sol(value)[1] - target),
                0.0,
                end_radius,
                xtol=2e-14,
                rtol=8.881784197001252e-16,
            )
        coordinate_time, actual_redshift = solution.sol(radius)
        result[float(target)] = {
            "radius": float(radius),
            "coordinate_time": float(coordinate_time),
            "redshift": float(actual_redshift),
        }
    diagnostics = {name: float(value) for name, value in diagnostics.items()}
    return result, diagnostics


def transported_bao_summaries(redshifts, nonuniform: bool, seeding_scale: float) -> tuple[dict[float, dict[str, float]], dict[str, float]]:
    targets = np.asarray(sorted(set(float(z) for z in redshifts)), dtype=float)
    ray, ray_diagnostics = trace_central_ray(targets, nonuniform)
    seed_time = CURVATURE.age_integral(seeding_scale, 0.0)
    ruler_length = seeding_scale * RD_HUBBLE_UNITS
    output = {}
    for redshift in targets:
        endpoint = ray[float(redshift)]
        radius = endpoint["radius"]
        initial_areal, initial_radial, _initial_rt, _initial_rtr, initial_metric = CURVATURE.shell_state(
            seed_time, radius, nonuniform
        )
        _emission_areal, _emission_radial, _emission_rt, emission_radial_speed, emission_metric = CURVATURE.shell_state(
            endpoint["coordinate_time"], radius, nonuniform
        )
        initial_a = initial_radial / math.sqrt(initial_metric)
        emission_a_t = emission_radial_speed / math.sqrt(emission_metric)
        if min(initial_areal, initial_a, emission_a_t, ruler_length) <= 0.0:
            raise ValueError("ruler transport encountered a nonpositive geometric scale")
        delta_theta = ruler_length / initial_areal
        delta_z = (1.0 + float(redshift)) * emission_a_t * ruler_length / initial_a
        if min(delta_theta, delta_z) <= 0.0:
            raise ValueError("ruler transport produced a nonpositive angular or redshift separation")
        output[float(redshift)] = {
            "DM_over_rs": float(1.0 / delta_theta),
            "DH_over_rs": float(1.0 / delta_z),
            "DV_over_rs": float((float(redshift) / (delta_theta * delta_theta * delta_z)) ** (1.0 / 3.0)),
            "delta_theta": float(delta_theta),
            "delta_z": float(delta_z),
            "initial_areal_radius": float(initial_areal),
            "initial_radial_scale_A": float(initial_a),
            "emission_radial_rate_A_t": float(emission_a_t),
        }
    return output, ray_diagnostics


def vector_from_model(metadata_rows, summary_by_redshift):
    return np.asarray([
        summary_by_redshift[float(row["redshift"])][str(row["quantity"])]
        for row in metadata_rows
    ], dtype=float)


def omega_m_derivatives(metadata_rows, half_steps=(1e-4, 5e-5)):
    columns = []
    for step in half_steps:
        plus = np.asarray([
            flat_bao_summary(float(row["redshift"]), str(row["quantity"]), OMEGA_M + step)
            for row in metadata_rows
        ], dtype=float)
        minus = np.asarray([
            flat_bao_summary(float(row["redshift"]), str(row["quantity"]), OMEGA_M - step)
            for row in metadata_rows
        ], dtype=float)
        columns.append((plus - minus) / (2.0 * step))
    relative_disagreement = float(
        np.linalg.norm(columns[0] - columns[1]) / max(np.linalg.norm(columns[1]), np.finfo(float).tiny)
    )
    if relative_disagreement >= MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT:
        raise ValueError(f"Omega_m derivative half-step agreement failed: {relative_disagreement}")
    return columns[1], relative_disagreement


def project_template(template, homogeneous, omega_derivative, covariance):
    factor = cholesky(covariance, lower=True, check_finite=True)
    whitened_template = solve_triangular(factor, template, lower=True, check_finite=True)
    whitened_homogeneous = solve_triangular(factor, homogeneous, lower=True, check_finite=True)
    whitened_omega = solve_triangular(factor, omega_derivative, lower=True, check_finite=True)
    common_basis, common_singular, common_tolerance = P0022.orthogonal_columns(
        whitened_homogeneous[:, None]
    )
    both_basis, both_singular, both_tolerance = P0022.orthogonal_columns(
        np.column_stack((whitened_homogeneous, whitened_omega))
    )
    common_residual = whitened_template - common_basis @ (common_basis.T @ whitened_template)
    both_residual = whitened_template - both_basis @ (both_basis.T @ whitened_template)
    return {
        "raw_noise_norm": float(np.linalg.norm(whitened_template)),
        "after_common_distance_normalization_noise_norm": float(np.linalg.norm(common_residual)),
        "after_normalization_and_first_order_omega_m_noise_norm": float(np.linalg.norm(both_residual)),
        "common_normalization_nuisance_rank": int(common_basis.shape[1]),
        "normalization_plus_omega_m_nuisance_rank": int(both_basis.shape[1]),
        "common_normalization_singular_values": common_singular.tolist(),
        "joint_nuisance_singular_values": both_singular.tolist(),
        "common_normalization_svd_tolerance": common_tolerance,
        "joint_nuisance_svd_tolerance": both_tolerance,
    }


def paired_ap_ratios(metadata_rows, summaries):
    by_z = {}
    for row in metadata_rows:
        quantity = str(row["quantity"])
        by_z.setdefault(float(row["redshift"]), set()).add(quantity)
    output = []
    for redshift in sorted(by_z):
        if {"DM_over_rs", "DH_over_rs"}.issubset(by_z[redshift]):
            dm = summaries[redshift]["DM_over_rs"]
            dh = summaries[redshift]["DH_over_rs"]
            output.append({"redshift": redshift, "AP_ratio_DM_over_DH": float(dm / dh)})
    return output


def analyze_model(metadata_rows, covariance, seeding_scale):
    redshifts = [float(row["redshift"]) for row in metadata_rows]
    homogeneous_summary, homogeneous_diagnostics = transported_bao_summaries(
        redshifts, nonuniform=False, seeding_scale=seeding_scale
    )
    curved_summary, curved_diagnostics = transported_bao_summaries(
        redshifts, nonuniform=True, seeding_scale=seeding_scale
    )
    homogeneous_vector = vector_from_model(metadata_rows, homogeneous_summary)
    flat_analytic = np.asarray([
        flat_bao_summary(float(row["redshift"]), str(row["quantity"]))
        for row in metadata_rows
    ], dtype=float)
    per_row_relative = np.abs(homogeneous_vector / flat_analytic - 1.0)
    homogeneity = {
        quantity: float(max(
            error for error, row in zip(per_row_relative, metadata_rows)
            if row["quantity"] == quantity
        ))
        for quantity in QUANTITY_FIELDS
    }
    if any(value >= MAX_HOMOGENEITY_RELATIVE_ERROR for value in homogeneity.values()):
        raise ValueError(f"homogeneous BAO transport gate failed: {homogeneity}")

    curved_vector = vector_from_model(metadata_rows, curved_summary)
    template = curved_vector - flat_analytic
    derivative, derivative_agreement = omega_m_derivatives(metadata_rows)
    projection = project_template(template, flat_analytic, derivative, covariance)
    dilation_rows = []
    for redshift in sorted(set(redshifts)):
        flat_dm = flat_bao_summary(redshift, "DM_over_rs")
        flat_dh = flat_bao_summary(redshift, "DH_over_rs")
        curved_dm = curved_summary[redshift]["DM_over_rs"]
        curved_dh = curved_summary[redshift]["DH_over_rs"]
        dilation_rows.append({
            "redshift": redshift,
            "transverse_relative_dilation_change": float(curved_dm / flat_dm - 1.0),
            "radial_relative_dilation_change": float(curved_dh / flat_dh - 1.0),
        })
    return {
        "seeding_scale_factor": seeding_scale,
        "curvature_fixture": "P-0023 simultaneous-bang curvature profile, Omega_m=0.3",
        "homogeneous_max_fractional_error_by_quantity": homogeneity,
        "curvature_fixture_ray_diagnostics": curved_diagnostics,
        "homogeneous_ray_diagnostics": homogeneous_diagnostics,
        "relative_ruler_dilation_changes": dilation_rows,
        "curvature_equivalent_summaries_by_retained_row": curved_vector.tolist(),
        "homogeneous_equivalent_summaries_by_retained_row": flat_analytic.tolist(),
        "paired_ap_ratio_curvature": paired_ap_ratios(metadata_rows, curved_summary),
        "paired_ap_ratio_homogeneous": paired_ap_ratios(metadata_rows, homogeneous_summary),
        "ap_ratio_is_descriptive_only_not_projected_again": True,
        "omega_m_derivative": {
            "central_value": OMEGA_M,
            "half_steps": [1e-4, 5e-5],
            "used_half_step": 5e-5,
            "relative_half_step_disagreement": derivative_agreement,
        },
        "fixed_curvature_minus_homogeneous_projection": projection,
        "at_least_three_noise_units_after_both_nuisances": bool(
            projection["after_normalization_and_first_order_omega_m_noise_norm"] >= NOISE_UNIT_THRESHOLD
        ),
    }


def input_metadata(mean_path: Path, covariance_path: Path, manifest_path: Path) -> dict[str, object]:
    names = (Path(mean_path).name, Path(covariance_path).name)
    hashes = read_required_hashes(manifest_path, names)
    actual = {
        name: verify_digest(path, hashes[name])
        for name, path in zip(names, (mean_path, covariance_path))
    }
    metadata_rows, header = read_mean_metadata(mean_path)
    cov_shape = covariance_shape(covariance_path)
    if cov_shape != (len(metadata_rows), len(metadata_rows)):
        raise ValueError("covariance dimensions do not match the number of mean metadata rows")
    retained = retained_metadata(metadata_rows)
    return {
        "protocol": "P-0045",
        "stage": "input_metadata_only",
        "sha256": actual,
        "mean_rows": len(metadata_rows),
        "mean_header_metadata_columns_used": {
            "redshift_column_index": header["z"],
            "quantity_column_index": header["quantity"],
        },
        "retained_rows_z_le_1p5": retained,
        "retained_original_covariance_indices": [int(row["source_index"]) for row in retained],
        "covariance_shape_from_structure_only": list(cov_shape),
        "observed_mean_values_read": False,
        "covariance_numeric_values_read": False,
    }


def run(mean_path: Path, covariance_path: Path, manifest_path: Path) -> dict[str, object]:
    metadata = input_metadata(mean_path, covariance_path, manifest_path)
    metadata_rows, _header = read_mean_metadata(mean_path)
    retained = retained_metadata(metadata_rows)
    covariance_all = read_covariance(covariance_path, len(metadata_rows))
    original_indices = np.asarray([int(row["source_index"]) for row in retained], dtype=np.int64)
    covariance = covariance_all[np.ix_(original_indices, original_indices)]
    if not np.all(np.isfinite(covariance)):
        raise ValueError("retained covariance contains nonfinite entries")
    derivative, derivative_agreement = omega_m_derivatives(retained)
    del derivative
    seeding_results = [
        analyze_model(retained, covariance, seeding_scale)
        for seeding_scale in SEEDING_SCALES
    ]
    return {
        "protocol": "P-0045",
        "scope": "covariance-only geometric ruler-transport sensitivity in one fixed central fixture; no DESI observed means used",
        "input_sha256": metadata["sha256"],
        "mean_values_used": False,
        "row_selection": {
            "redshift_cut_inclusive": 1.5,
            "retained_original_covariance_indices": original_indices.tolist(),
            "retained_rows": retained,
            "covariance_subset_preserves_original_indices": True,
        },
        "ruler_assumptions": {
            "sound_horizon_Mpc": RD_MPC,
            "H0_km_s_Mpc": H0_KM_S_MPC,
            "c_km_s": C_KM_S,
            "sound_horizon_in_c_over_H0_units": RD_HUBBLE_UNITS,
            "seeding_scale_factors": list(SEEDING_SCALES),
            "locally_isotropic_proper_length": "ell_i=a_i*r_d",
            "radial_initial_coordinate_separation": "ell_i/A_i",
            "transverse_initial_coordinate_separation": "ell_i/R_i",
            "infinitesimal_transport": [
                "Delta_z=(1+z)*A_t(em)*ell_i/A_i",
                "Delta_theta=ell_i/R_i",
            ],
            "equivalent_summaries": {
                "transverse": "1/Delta_theta",
                "radial": "1/Delta_z",
                "angle_averaged": "[z/(Delta_theta^2*Delta_z)]^(1/3)",
            },
        },
        "omega_m_derivative_check": {
            "half_steps": [1e-4, 5e-5],
            "relative_disagreement": derivative_agreement,
            "gate_below": MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT,
            "used_half_step": 5e-5,
        },
        "covariance_shape": list(covariance.shape),
        "covariance_positive_definite": True,
        "homogeneity_gate_fractional_error_below": MAX_HOMOGENEITY_RELATIVE_ERROR,
        "noise_unit_threshold": NOISE_UNIT_THRESHOLD,
        "seeding_slices": seeding_results,
        "at_least_three_noise_units_after_both_nuisances_at_both_slices": bool(
            all(item["at_least_three_noise_units_after_both_nuisances"] for item in seeding_results)
        ),
        "limits": [
            "The mean BAO values and actual BAO signal are excluded; growth, scale, velocities, selection, and reconstruction are not modeled.",
            "The early locally isotropic ruler is an explicit assumption, not an inference from early dust homogeneity.",
            "The projected norms describe this bounded geometric fixture and do not infer an observer displacement or survey-level center.",
        ],
    }


def self_test() -> dict[str, object]:
    synthetic_lines = [
        "# [z] [value at z] [quantity]\n",
        "0.5 SENTINEL_OUTCOME DM_over_rs\n",
        "0.5 OTHER_SENTINEL DH_over_rs\n",
        "2.0 MUST_NOT_PARSE DV_over_rs\n",
    ]
    rows, header = parse_mean_metadata_lines(synthetic_lines)
    kept = retained_metadata(rows)
    assert header == {"z": 0, "value_at_z": 1, "quantity": 2}
    assert [row["quantity"] for row in kept] == ["DM_over_rs", "DH_over_rs"]
    assert [row["source_index"] for row in kept] == [0, 1]

    synthetic_covariance = np.array([
        [2.0, 0.1, 0.0],
        [0.1, 3.0, 0.2],
        [0.0, 0.2, 4.0],
    ])
    original_indices = np.array([0, 2], dtype=np.int64)
    selected_covariance = synthetic_covariance[np.ix_(original_indices, original_indices)]
    assert np.array_equal(selected_covariance, np.array([[2.0, 0.0], [0.0, 4.0]]))

    target_redshifts = np.array([0.1, 0.5, 1.0], dtype=float)
    for seeding_scale in SEEDING_SCALES:
        homogeneous, _diagnostics = transported_bao_summaries(
            target_redshifts, nonuniform=False, seeding_scale=seeding_scale
        )
        for z in target_redshifts:
            for quantity in QUANTITY_FIELDS:
                expected = flat_bao_summary(float(z), quantity)
                assert abs(homogeneous[float(z)][quantity] / expected - 1.0) < MAX_HOMOGENEITY_RELATIVE_ERROR

    _derivative, derivative_agreement = omega_m_derivatives(kept)
    assert derivative_agreement < MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT
    derivative_error = CURVATURE.verify_derivatives()
    assert derivative_error < 1e-7

    demo_homogeneous = np.array([2.0, 1.0, 3.0])
    demo_derivative = np.array([0.2, -0.5, 0.7])
    demo_signal = np.array([0.1, 0.3, -0.2])
    demo_projection = project_template(
        demo_signal, demo_homogeneous, demo_derivative, np.eye(3)
    )
    assert demo_projection["raw_noise_norm"] >= demo_projection["after_common_distance_normalization_noise_norm"]
    assert demo_projection["after_common_distance_normalization_noise_norm"] >= demo_projection[
        "after_normalization_and_first_order_omega_m_noise_norm"
    ]
    return {
        "protocol": "P-0045",
        "synthetic_assertions": 26,
        "real_inputs_opened": False,
        "observed_mean_values_read": False,
        "synthetic_curvature_derivative_max_absolute_error": float(derivative_error),
        "synthetic_omega_m_derivative_relative_disagreement": derivative_agreement,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic solver and projection checks only")
    parser.add_argument("--metadata-only", action="store_true", help="verify hashes and read only z/quantity metadata")
    parser.add_argument("--mean", type=Path, default=DEFAULT_MEAN)
    parser.add_argument("--covariance", type=Path, default=DEFAULT_COVARIANCE)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    args = parser.parse_args()
    if args.self_test:
        result = self_test()
    elif args.metadata_only:
        result = input_metadata(args.mean, args.covariance, args.manifest)
    else:
        result = run(args.mean, args.covariance, args.manifest)
    print(json.dumps(result, indent=2, allow_nan=False))
