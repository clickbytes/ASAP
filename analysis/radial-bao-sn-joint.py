#!/usr/bin/env python3
"""P-0049 covariance-only joint BAO and supernova fixture sensitivity.

Observed DESI BAO means and Pantheon+ supernova outcomes are never used. The
analysis combines fixed geometric response templates with their survey
covariances under an explicit block-diagonal noise assumption.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.linalg import cholesky, solve_triangular


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BAO_MEAN = ROOT / ".git" / "asap-session-inputs" / "desi-dr2-bao-mean.txt"
DEFAULT_BAO_COVARIANCE = ROOT / ".git" / "asap-session-inputs" / "desi-dr2-bao-cov.txt"
DEFAULT_BAO_MANIFEST = ROOT / "research" / "desi-dr2-bao-input-hashes.json"
DEFAULT_SN_TABLE = ROOT / ".git" / "asap-session-inputs" / "pantheon.dat"
DEFAULT_SN_COVARIANCE = ROOT / ".git" / "asap-session-inputs" / "pantheon-stat-sys.cov"
MAX_HOMOGENEITY_RELATIVE_ERROR = 1e-8
MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT = 1e-5
OMEGA_M = 0.3
OMEGA_HALF_STEPS = (1e-4, 5e-5)


def load_neighbor(module_name: str, file_name: str):
    module_path = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


# Reuse the frozen P-0045 BAO implementation and its P-0022 metadata/covariance
# helpers. Importing these modules does not open survey inputs.
BAO = load_neighbor("asap_p0049_bao_helpers", "radial-bao-transport.py")
SN = BAO.P0022


def flat_luminosity_distance(redshift: float, omega_m: float = OMEGA_M) -> float:
    chi, _e_z = BAO.flat_expansion(float(redshift), float(omega_m))
    return (1.0 + float(redshift)) * chi


def flat_sn_magnitude_shape(redshift: float, omega_m: float = OMEGA_M) -> float:
    distance = flat_luminosity_distance(redshift, omega_m)
    if distance <= 0.0 or not math.isfinite(distance):
        raise ValueError("flat reference produced an invalid luminosity distance")
    return 5.0 * math.log10(distance)


def sn_omega_m_derivative(redshifts, half_steps=OMEGA_HALF_STEPS) -> tuple[np.ndarray, float]:
    z_values = np.asarray(redshifts, dtype=float)
    if z_values.ndim != 1 or z_values.size == 0 or np.any(~np.isfinite(z_values)):
        raise ValueError("supernova redshifts must be a finite nonempty vector")
    columns = []
    for step in half_steps:
        plus = np.asarray([flat_sn_magnitude_shape(z, OMEGA_M + step) for z in z_values])
        minus = np.asarray([flat_sn_magnitude_shape(z, OMEGA_M - step) for z in z_values])
        columns.append((plus - minus) / (2.0 * step))
    relative_disagreement = float(
        np.linalg.norm(columns[0] - columns[1])
        / max(np.linalg.norm(columns[1]), np.finfo(float).tiny)
    )
    if relative_disagreement >= MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT:
        raise ValueError(f"supernova Omega_m derivative half-step agreement failed: {relative_disagreement}")
    return columns[1], relative_disagreement


def fixture_luminosity_distances(redshifts, nonuniform: bool) -> tuple[dict[float, float], dict[str, float]]:
    targets = np.asarray(sorted(set(float(z) for z in redshifts)), dtype=float)
    if targets.size == 0 or np.any(~np.isfinite(targets)) or np.any(targets <= 0.0):
        raise ValueError("fixture redshifts must be a finite positive set")
    ray, ray_diagnostics = BAO.trace_central_ray(targets, nonuniform=nonuniform)
    result = {}
    for target in targets:
        endpoint = ray[float(target)]
        areal, _radial, _time_derivative, _radial_speed, _metric = BAO.CURVATURE.shell_state(
            endpoint["coordinate_time"], endpoint["radius"], nonuniform
        )
        distance = (1.0 + float(target)) ** 2 * areal
        if distance <= 0.0 or not math.isfinite(distance):
            raise ValueError("fixture produced an invalid luminosity distance")
        result[float(target)] = float(distance)
    return result, ray_diagnostics


def p0045_bao_response(metadata_rows, seeding_scale: float) -> dict[str, Any]:
    redshifts = [float(row["redshift"]) for row in metadata_rows]
    homogeneous_summary, homogeneous_diagnostics = BAO.transported_bao_summaries(
        redshifts, nonuniform=False, seeding_scale=seeding_scale
    )
    curved_summary, curved_diagnostics = BAO.transported_bao_summaries(
        redshifts, nonuniform=True, seeding_scale=seeding_scale
    )
    homogeneous_vector = BAO.vector_from_model(metadata_rows, homogeneous_summary)
    reference_vector = np.asarray([
        BAO.flat_bao_summary(float(row["redshift"]), str(row["quantity"]))
        for row in metadata_rows
    ], dtype=float)
    homogeneity_error = float(np.max(np.abs(homogeneous_vector / reference_vector - 1.0)))
    if homogeneity_error >= MAX_HOMOGENEITY_RELATIVE_ERROR:
        raise ValueError(f"homogeneous BAO agreement gate failed: {homogeneity_error}")
    curved_vector = BAO.vector_from_model(metadata_rows, curved_summary)
    omega_derivative, derivative_agreement = BAO.omega_m_derivatives(metadata_rows, OMEGA_HALF_STEPS)
    return {
        "template": curved_vector - reference_vector,
        "normalization": reference_vector,
        "omega_derivative": omega_derivative,
        "homogeneous_max_fractional_error": homogeneity_error,
        "omega_derivative_relative_half_step_disagreement": derivative_agreement,
        "curvature_ray_diagnostics": curved_diagnostics,
        "homogeneous_ray_diagnostics": homogeneous_diagnostics,
    }


def block_diagonal_columns(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    first = np.asarray(first, dtype=float)
    second = np.asarray(second, dtype=float)
    if first.ndim != 2 or second.ndim != 2:
        raise ValueError("nuisance designs must be matrices")
    result = np.zeros((first.shape[0] + second.shape[0], first.shape[1] + second.shape[1]))
    result[:first.shape[0], :first.shape[1]] = first
    result[first.shape[0]:, first.shape[1]:] = second
    return result


def project_response(response: np.ndarray, design: np.ndarray) -> dict[str, Any]:
    response = np.asarray(response, dtype=float)
    design = np.asarray(design, dtype=float)
    if response.ndim != 1 or design.ndim != 2 or design.shape[0] != response.size:
        raise ValueError("projection dimensions do not agree")
    basis, singular, tolerance = SN.orthogonal_columns(design)
    residual = response - basis @ (basis.T @ response)
    squared_norm = max(0.0, float(residual @ residual))
    return {
        "residual": residual,
        "residual_norm": float(math.sqrt(squared_norm)),
        "residual_squared_norm": squared_norm,
        "design_rank": int(basis.shape[1]),
        "singular_values": singular.tolist(),
        "svd_tolerance": tolerance,
    }


def project_with_one_tangent(
    response: np.ndarray,
    base_design: np.ndarray,
    tangent: np.ndarray,
) -> dict[str, Any]:
    response = np.asarray(response, dtype=float)
    base_design = np.asarray(base_design, dtype=float)
    tangent = np.asarray(tangent, dtype=float)
    if tangent.shape != response.shape:
        raise ValueError("tangent must have one value per response row")
    base = project_response(response, base_design)
    tangent_fit = project_response(tangent, base_design)
    augmented = project_response(response, np.column_stack((base_design, tangent)))
    rank_increased = augmented["design_rank"] > base["design_rank"]
    if not rank_increased:
        return {
            "residual": base["residual"],
            "residual_norm": base["residual_norm"],
            "residual_squared_norm": base["residual_squared_norm"],
            "omega_m_coefficient": None,
            "omega_m_coefficient_identifiable": False,
            "base_nuisance_rank": base["design_rank"],
            "rank_with_omega_m": augmented["design_rank"],
            "tangent_after_base_projection_norm": tangent_fit["residual_norm"],
        }
    tangent_residual = tangent_fit["residual"]
    denominator = float(tangent_residual @ tangent_residual)
    if denominator <= 0.0 or not math.isfinite(denominator):
        raise ValueError("rank increased but Omega_m tangent has no finite residual norm")
    coefficient = float(tangent_residual @ base["residual"] / denominator)
    residual = base["residual"] - coefficient * tangent_residual
    squared_norm = max(0.0, float(residual @ residual))
    return {
        "residual": residual,
        "residual_norm": float(math.sqrt(squared_norm)),
        "residual_squared_norm": squared_norm,
        "omega_m_coefficient": coefficient,
        "omega_m_coefficient_identifiable": True,
        "base_nuisance_rank": base["design_rank"],
        "rank_with_omega_m": augmented["design_rank"],
        "tangent_after_base_projection_norm": tangent_fit["residual_norm"],
    }


def whiten_inputs(
    bao_covariance: np.ndarray,
    sn_covariance: np.ndarray,
    bao_template: np.ndarray,
    bao_normalization: np.ndarray,
    bao_tangent: np.ndarray,
    sn_template: np.ndarray,
    sn_nuisance: np.ndarray,
    sn_tangent: np.ndarray,
    bao_factor: np.ndarray | None = None,
    sn_factor: np.ndarray | None = None,
) -> dict[str, Any]:
    if bao_factor is None:
        bao_factor = cholesky(bao_covariance, lower=True, check_finite=True)
    if sn_factor is None:
        sn_factor = cholesky(sn_covariance, lower=True, check_finite=True)
    return {
        "bao_template": solve_triangular(bao_factor, bao_template, lower=True, check_finite=True),
        "bao_normalization": solve_triangular(bao_factor, bao_normalization, lower=True, check_finite=True),
        "bao_tangent": solve_triangular(bao_factor, bao_tangent, lower=True, check_finite=True),
        "sn_template": solve_triangular(sn_factor, sn_template, lower=True, check_finite=True),
        "sn_nuisance": solve_triangular(sn_factor, sn_nuisance, lower=True, check_finite=True),
        "sn_tangent": solve_triangular(sn_factor, sn_tangent, lower=True, check_finite=True),
    }


def evaluate_nuisance_span(whitened: dict[str, np.ndarray], name: str) -> dict[str, Any]:
    bao_response = whitened["bao_template"]
    sn_response = whitened["sn_template"]
    bao_base = whitened["bao_normalization"][:, None]
    sn_base = whitened["sn_nuisance"]
    bao_tangent = whitened["bao_tangent"]
    sn_tangent = whitened["sn_tangent"]

    bao_fit = project_with_one_tangent(bao_response, bao_base, bao_tangent)
    sn_fit = project_with_one_tangent(sn_response, sn_base, sn_tangent)
    joint_response = np.concatenate((bao_response, sn_response))
    joint_base = block_diagonal_columns(bao_base, sn_base)
    shared_tangent = np.concatenate((bao_tangent, sn_tangent))
    shared_fit = project_with_one_tangent(joint_response, joint_base, shared_tangent)

    separate_tangents = np.column_stack((
        np.concatenate((bao_tangent, np.zeros(sn_response.size))),
        np.concatenate((np.zeros(bao_response.size), sn_tangent)),
    ))
    independent_fit = project_response(joint_response, np.column_stack((joint_base, separate_tangents)))
    sum_individual_squared = bao_fit["residual_squared_norm"] + sn_fit["residual_squared_norm"]
    independent_squared_error = abs(independent_fit["residual_squared_norm"] - sum_individual_squared)
    equality_tolerance = 1e-9 * max(1.0, sum_individual_squared)
    if independent_squared_error > equality_tolerance:
        raise ValueError("independently freed joint norm does not equal the sum of block norms")
    if shared_fit["residual_squared_norm"] + equality_tolerance < independent_fit["residual_squared_norm"]:
        raise ValueError("sharing Omega_m reduced the residual below independent fits")

    normalization_only = project_response(joint_response, joint_base)
    return {
        "supernova_nuisance_span": name,
        "after_bao_normalization_and_sn_intercept_only_joint_norm": normalization_only["residual_norm"],
        "shared_omega_m": {
            "joint_residual_norm": shared_fit["residual_norm"],
            "omega_m_coefficient": shared_fit["omega_m_coefficient"],
            "omega_m_coefficient_identifiable": shared_fit["omega_m_coefficient_identifiable"],
            "nuisance_rank": shared_fit["base_nuisance_rank"],
            "rank_with_shared_omega_m": shared_fit["rank_with_omega_m"],
        },
        "independent_omega_m": {
            "bao_residual_norm": bao_fit["residual_norm"],
            "sn_residual_norm": sn_fit["residual_norm"],
            "joint_residual_norm": independent_fit["residual_norm"],
            "joint_residual_squared_norm": independent_fit["residual_squared_norm"],
            "sum_of_individual_residual_squared_norms": sum_individual_squared,
            "squared_norm_identity_absolute_error": independent_squared_error,
            "bao_omega_m_coefficient": bao_fit["omega_m_coefficient"],
            "bao_omega_m_coefficient_identifiable": bao_fit["omega_m_coefficient_identifiable"],
            "sn_omega_m_coefficient": sn_fit["omega_m_coefficient"],
            "sn_omega_m_coefficient_identifiable": sn_fit["omega_m_coefficient_identifiable"],
        },
        "shared_norm_not_below_independent_norm": True,
        "algebra_checks_passed": True,
    }


def read_pantheon_metadata_covariance(table_path: Path, covariance_path: Path):
    table_digest = SN.verify_digest(table_path, SN.TABLE_SHA256)
    covariance_digest = SN.verify_digest(covariance_path, SN.COVARIANCE_SHA256)
    rows, source_row_count = SN.read_metadata_table(table_path)
    if not rows:
        raise ValueError("P-0022 metadata loader retained no supernova rows")
    full_covariance = SN.read_covariance(covariance_path, source_row_count)
    indices = np.asarray([int(row["source_row"]) for row in rows], dtype=np.int64)
    covariance = full_covariance[np.ix_(indices, indices)]
    if not np.all(np.isfinite(covariance)) or not np.allclose(covariance, covariance.T, rtol=0.0, atol=1e-12):
        raise ValueError("selected P-0022 covariance is nonfinite or asymmetric")
    return rows, covariance, {
        "table_sha256": table_digest,
        "covariance_sha256": covariance_digest,
        "source_row_count": source_row_count,
        "retained_rows": len(rows),
        "retained_covariance_indices": indices.tolist(),
    }


def run(
    bao_mean_path: Path,
    bao_covariance_path: Path,
    bao_manifest_path: Path,
    sn_table_path: Path,
    sn_covariance_path: Path,
) -> dict[str, Any]:
    bao_metadata = BAO.input_metadata(bao_mean_path, bao_covariance_path, bao_manifest_path)
    all_bao_rows, _header = BAO.read_mean_metadata(bao_mean_path)
    retained_bao_rows = BAO.retained_metadata(all_bao_rows)
    bao_indices = np.asarray([int(row["source_index"]) for row in retained_bao_rows], dtype=np.int64)
    bao_covariance_full = BAO.read_covariance(bao_covariance_path, len(all_bao_rows))
    bao_covariance = bao_covariance_full[np.ix_(bao_indices, bao_indices)]
    if not np.allclose(bao_covariance, bao_covariance.T, rtol=0.0, atol=1e-12):
        raise ValueError("selected P-0045 covariance is asymmetric")

    sn_rows, sn_covariance, sn_input = read_pantheon_metadata_covariance(sn_table_path, sn_covariance_path)
    # Factor each covariance block once; the same factors whiten both declared
    # supernova nuisance spans and both BAO seed slices.
    bao_factor = cholesky(bao_covariance, lower=True, check_finite=True)
    sn_factor = cholesky(sn_covariance, lower=True, check_finite=True)
    xyz = SN.xyz_from_metadata(sn_rows)
    sn_p0022_primary, _p0022_with_velocity_dipoles = SN.build_nuisance(sn_rows, xyz)
    sn_single_intercept = np.ones((len(sn_rows), 1), dtype=float)

    unique_sn_redshifts = sorted(set(float(row["zHD"]) for row in sn_rows))
    flat_sn_distance = {
        z: flat_luminosity_distance(z, OMEGA_M)
        for z in unique_sn_redshifts
    }
    homogeneous_sn_distance, homogeneous_diagnostics = fixture_luminosity_distances(
        unique_sn_redshifts, nonuniform=False
    )
    sn_homogeneity_error = max(
        abs(homogeneous_sn_distance[z] / flat_sn_distance[z] - 1.0)
        for z in unique_sn_redshifts
    )
    if sn_homogeneity_error >= MAX_HOMOGENEITY_RELATIVE_ERROR:
        raise ValueError(f"homogeneous luminosity-distance gate failed: {sn_homogeneity_error}")
    curved_sn_distance, curved_diagnostics = fixture_luminosity_distances(
        unique_sn_redshifts, nonuniform=True
    )
    sn_template_by_z = {
        z: 5.0 * math.log10(curved_sn_distance[z] / flat_sn_distance[z])
        for z in unique_sn_redshifts
    }
    sn_template = np.asarray([sn_template_by_z[float(row["zHD"])] for row in sn_rows], dtype=float)
    sn_tangent_unique, sn_derivative_agreement = sn_omega_m_derivative(unique_sn_redshifts)
    sn_tangent_by_z = dict(zip(unique_sn_redshifts, sn_tangent_unique.tolist()))
    sn_tangent = np.asarray([sn_tangent_by_z[float(row["zHD"])] for row in sn_rows], dtype=float)

    seeding_results = []
    for seeding_scale in BAO.SEEDING_SCALES:
        bao_response = p0045_bao_response(retained_bao_rows, seeding_scale)
        whitened = whiten_inputs(
            bao_covariance,
            sn_covariance,
            bao_response["template"],
            bao_response["normalization"],
            bao_response["omega_derivative"],
            sn_template,
            sn_single_intercept,
            sn_tangent,
            bao_factor,
            sn_factor,
        )
        minimal = evaluate_nuisance_span(whitened, "single_supernova_absolute_magnitude_intercept")
        restrictive_white = whiten_inputs(
            bao_covariance,
            sn_covariance,
            bao_response["template"],
            bao_response["normalization"],
            bao_response["omega_derivative"],
            sn_template,
            sn_p0022_primary,
            sn_tangent,
            bao_factor,
            sn_factor,
        )
        restrictive = evaluate_nuisance_span(
            restrictive_white, "P-0022_survey_by_sky_octant_plus_redshift_bin_intercepts"
        )
        seeding_results.append({
            "seeding_scale_factor": float(seeding_scale),
            "bao_homogeneous_max_fractional_error": bao_response["homogeneous_max_fractional_error"],
            "bao_omega_derivative_relative_half_step_disagreement": bao_response[
                "omega_derivative_relative_half_step_disagreement"
            ],
            "minimal_supernova_intercept_span": minimal,
            "restrictive_supernova_intercept_span": restrictive,
        })

    restrictive_gate = all(
        item["restrictive_supernova_intercept_span"]["shared_omega_m"]["joint_residual_norm"] >= 3.0
        for item in seeding_results
    )
    return {
        "protocol": "P-0049",
        "scope": "covariance-only joint sensitivity of one central simultaneous-bang curvature fixture; observed BAO means and SN outcomes excluded",
        "input": {
            "bao_mean_sha256": bao_metadata["sha256"][bao_mean_path.name],
            "bao_covariance_sha256": bao_metadata["sha256"][bao_covariance_path.name],
            "bao_retained_original_covariance_indices": bao_indices.tolist(),
            "pantheon_plus": sn_input,
            "pantheon_covariance_model": "P-0022 pinned full STAT+SYS covariance, selected by original source row index",
        },
        "assumptions": {
            "fixed_fixture": "P-0023 central simultaneous-bang curvature profile at Omega_m=0.3",
            "bao_response_and_tangent": "P-0045 implementation, with both frozen ruler seeding slices",
            "supernova_template": "5*log10(D_L fixture / D_L flat reference)",
            "supernova_distance": "D_L=(1+z)^2 R on the central null ray",
            "joint_noise": "block diagonal BAO and Pantheon+ covariance; cross-survey independence is a design assumption",
            "independent_calibrations": "BAO normalization and SN absolute-magnitude intercepts vary independently",
            "omega_m": OMEGA_M,
            "omega_m_derivative_half_steps": list(OMEGA_HALF_STEPS),
        },
        "supernova_checks": {
            "homogeneous_max_fractional_error_against_independent_flat_quadrature": float(sn_homogeneity_error),
            "homogeneity_gate_below": MAX_HOMOGENEITY_RELATIVE_ERROR,
            "omega_m_derivative_relative_half_step_disagreement": sn_derivative_agreement,
            "omega_m_derivative_gate_below": MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT,
            "unique_redshift_count": len(unique_sn_redshifts),
            "homogeneous_ray_diagnostics": homogeneous_diagnostics,
            "curvature_ray_diagnostics": curved_diagnostics,
        },
        "seeding_slices": seeding_results,
        "restrictive_shared_density_joint_norm_at_least_three_at_both_slices": bool(restrictive_gate),
        "observed_bao_means_read": False,
        "observed_supernova_outcomes_read": False,
        "limits": [
            "The block-diagonal covariance is a declared design assumption and does not establish independent cross-survey systematics.",
            "The minimal single-intercept supernova span is a calibration sensitivity; the P-0022 survey-by-sky and redshift span is restrictive.",
            "The central profile is a fixed fixture and the passive BAO ruler excludes correlation-feature evolution.",
            "No inference is made about the existence, direction, or distance of a real center.",
        ],
    }


def self_test() -> dict[str, Any]:
    assertions = 0

    def check(condition: bool, message: str):
        nonlocal assertions
        assertions += 1
        if not condition:
            raise AssertionError(message)

    synthetic_bao_lines = [
        "# [z] [value at z] [quantity]\n",
        "0.5 OUTCOME_SENTINEL DM_over_rs\n",
        "0.5 OTHER_OUTCOME_SENTINEL DH_over_rs\n",
    ]
    bao_rows, _header = BAO.parse_mean_metadata_lines(synthetic_bao_lines)
    check(len(bao_rows) == 2, "synthetic BAO metadata rows were not parsed")
    check("OUTCOME_SENTINEL" not in json.dumps(bao_rows), "BAO outcome sentinel leaked into metadata")

    synthetic_sn = [
        "CID IDSURVEY zHD RA DEC MU_SENTINEL\n",
        "SN-A 1 0.1 0 0 OUTCOME_SENTINEL\n",
        "SN-B 1 0.5 90 0 OTHER_OUTCOME_SENTINEL\n",
        "SN-C 2 1.0 0 90 THIRD_OUTCOME_SENTINEL\n",
        "SN-D 2 1.5 180 0 FOURTH_OUTCOME_SENTINEL\n",
    ]
    sn_rows, source_count = SN.parse_metadata_lines(synthetic_sn)
    check(source_count == 4 and len(sn_rows) == 4, "synthetic P-0022 metadata selection changed")
    check("OUTCOME_SENTINEL" not in json.dumps(sn_rows), "SN outcome sentinel leaked into metadata")
    synthetic_xyz = SN.xyz_from_metadata(sn_rows)
    p0022_nuisance, _p0022_restrictive = SN.build_nuisance(sn_rows, synthetic_xyz)
    intercept_check = project_response(np.ones(len(sn_rows)), p0022_nuisance)
    check(intercept_check["residual_norm"] < 1e-12, "P-0022 calibration span should contain a global intercept")

    redshifts = [0.1, 0.5, 1.0, 1.5]
    homogeneous, _diagnostics = fixture_luminosity_distances(redshifts, nonuniform=False)
    errors = [
        abs(homogeneous[z] / flat_luminosity_distance(z) - 1.0)
        for z in redshifts
    ]
    check(max(errors) < MAX_HOMOGENEITY_RELATIVE_ERROR, "synthetic homogeneous SN limit failed")
    curved, _curved_diagnostics = fixture_luminosity_distances(redshifts, nonuniform=True)
    check(all(np.isfinite(curved[z]) and curved[z] > 0.0 for z in redshifts), "synthetic curved SN distances are invalid")
    check(any(abs(curved[z] / homogeneous[z] - 1.0) > 1e-10 for z in redshifts), "synthetic curvature template should be nonzero")
    _sn_derivative, sn_derivative_error = sn_omega_m_derivative(redshifts)
    check(sn_derivative_error < MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT, "synthetic SN derivative check failed")
    synthetic_typed_bao = [
        {"source_index": 0, "redshift": 0.5, "quantity": "DM_over_rs"},
        {"source_index": 1, "redshift": 0.5, "quantity": "DH_over_rs"},
    ]
    _bao_derivative, bao_derivative_error = BAO.omega_m_derivatives(synthetic_typed_bao, OMEGA_HALF_STEPS)
    check(bao_derivative_error < MAX_OMEGA_DERIVATIVE_RELATIVE_DISAGREEMENT, "synthetic BAO derivative check failed")

    base = np.column_stack((np.ones(8), np.array([0, 1, 0, 1, 0, 1, 0, 1], dtype=float)))
    derivative = np.array([1.0, -1.0, 2.0, -2.0, 0.5, -0.5, 1.5, -1.5])
    response = base @ np.array([0.3, -0.2]) + 0.17 * derivative
    recovered = project_with_one_tangent(response, base, derivative)
    check(recovered["omega_m_coefficient_identifiable"], "synthetic tangent should be identifiable")
    check(abs(recovered["omega_m_coefficient"] - 0.17) < 1e-12, "synthetic tangent coefficient was not recovered")
    check(recovered["residual_norm"] < 1e-12, "synthetic tangent residual should vanish")

    # A tangent exactly contained in the nuisance span must yield a null
    # coefficient, not a numerically unstable estimate.
    collinear = project_with_one_tangent(response, base, base[:, 0])
    check(not collinear["omega_m_coefficient_identifiable"], "rank-deficient tangent should be marked unidentifiable")
    check(collinear["omega_m_coefficient"] is None, "rank-deficient coefficient should serialize as null")

    b_cov = np.diag([1.0, 2.0, 3.0, 4.0])
    s_cov = np.diag([0.5, 1.5, 2.5, 3.5, 4.5])
    b_template = np.array([0.2, -0.1, 0.4, 0.3])
    b_norm = np.array([1.0, 1.0, 1.0, 1.0])
    b_tangent = np.array([0.1, -0.3, 0.2, 0.5])
    s_template = np.array([0.1, 0.4, -0.2, 0.3, 0.5])
    s_nuisance = np.column_stack((np.ones(5), np.array([0, 1, 0, 1, 0], dtype=float)))
    s_tangent = np.array([-0.2, 0.3, 0.1, -0.4, 0.5])
    white = whiten_inputs(b_cov, s_cov, b_template, b_norm, b_tangent, s_template, s_nuisance, s_tangent)
    joint = evaluate_nuisance_span(white, "synthetic")
    independent = joint["independent_omega_m"]
    shared = joint["shared_omega_m"]
    check(joint["algebra_checks_passed"], "synthetic joint algebra checks did not pass")
    check(independent["squared_norm_identity_absolute_error"] < 1e-12, "independent squared norm identity failed")
    check(shared["joint_residual_norm"] + 1e-12 >= independent["joint_residual_norm"], "shared fit beat unconstrained independent fit")

    return {
        "protocol": "P-0049",
        "synthetic_assertions": assertions,
        "real_inputs_opened": False,
        "observed_bao_means_read": False,
        "observed_supernova_outcomes_read": False,
        "homogeneous_sn_max_fractional_error": float(max(errors)),
        "synthetic_sn_omega_derivative_relative_disagreement": sn_derivative_error,
        "synthetic_bao_omega_derivative_relative_disagreement": bao_derivative_error,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic solver and projection checks only")
    parser.add_argument("--bao-mean", type=Path, default=DEFAULT_BAO_MEAN)
    parser.add_argument("--bao-covariance", type=Path, default=DEFAULT_BAO_COVARIANCE)
    parser.add_argument("--bao-manifest", type=Path, default=DEFAULT_BAO_MANIFEST)
    parser.add_argument("--sn-table", type=Path, default=DEFAULT_SN_TABLE)
    parser.add_argument("--sn-covariance", type=Path, default=DEFAULT_SN_COVARIANCE)
    args = parser.parse_args()
    if args.self_test:
        result = self_test()
    else:
        result = run(
            args.bao_mean,
            args.bao_covariance,
            args.bao_manifest,
            args.sn_table,
            args.sn_covariance,
        )
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
