#!/usr/bin/env python3
"""Outcome-free P-0083 coverage and covariance design for SDSS DR7 quasars.

The empirical mode reads only the pinned SDSS identity, position, redshift, and
PSF i magnitude columns. It never requests Gaia motion values. Run
``python -B analysis/quasar-astrometric-drift-design.py --self-test`` for
synthetic-only controls; ``--design`` computes metadata/template design scores
after P-0083 implementation freeze.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = ROOT / "research/quasar-astrometric-drift-inputs.json"
EXPECTED_COLUMNS = ["SDSS", "RAdeg", "DEdeg", "z", "imag"]
EXPECTED_SOURCE_FIELDS = ["SDSSJ", "RA", "DEC", "z", "IMAG"]
Z_RANGES = ((0.1, 0.3, "[0.1,0.3)"), (0.3, 0.6, "[0.3,0.6)"), (0.6, 1.0, "[0.6,1.0]"))
AXES = (
    ("+X", np.array([1.0, 0.0, 0.0])),
    ("-X", np.array([-1.0, 0.0, 0.0])),
    ("+Y", np.array([0.0, 1.0, 0.0])),
    ("-Y", np.array([0.0, -1.0, 0.0])),
    ("+Z", np.array([0.0, 0.0, 1.0])),
    ("-Z", np.array([0.0, 0.0, -1.0])),
)
RA_CELLS = 36
SIN_DEC_CELLS = 18
SIGMA_INDEPENDENT_UAS_YR = 100.0
SIGMA_CELL_UAS_YR = 3.2
OMEGA_M = 0.3
CMB_L_DEG = 264.0
CMB_B_DEG = 48.0

# ICRS Cartesian coordinates = transpose of the standard ICRS-to-Galactic
# J2000 rotation, applied to a unit vector in Galactic Cartesian coordinates.
GAL_TO_ICRS = np.array(
    [
        [-0.0548755604162154, 0.4941094278755837, -0.8676661490190047],
        [-0.8734370902348850, -0.4448296299600112, -0.1980763734312015],
        [-0.4838350155487132, 0.7469822444972180, 0.4559837761750669],
    ],
    dtype=float,
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def resolve_repo_path(value: str) -> Path:
    path = (ROOT / value).resolve()
    try:
        path.relative_to(ROOT.resolve())
    except ValueError as error:
        raise ValueError(f"manifest path escapes repository: {value}") from error
    return path


def read_and_validate_manifest(manifest_path: Path) -> tuple[dict, Path, Path]:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("protocol") != "P-0083":
        raise ValueError("input manifest is not pinned to P-0083")
    source = manifest.get("source", {})
    if source.get("catalog") != "VII/260/dr7qso":
        raise ValueError("manifest is not pinned to VII/260/dr7qso")
    if source.get("columns") != EXPECTED_COLUMNS:
        raise ValueError(f"manifest columns must be exactly {EXPECTED_COLUMNS}")
    if source.get("source_fields") != EXPECTED_SOURCE_FIELDS:
        raise ValueError(f"manifest source fields must be exactly {EXPECTED_SOURCE_FIELDS}")

    metadata = manifest.get("metadata_file", {})
    metadata_path = resolve_repo_path(metadata.get("path", ""))
    if not metadata_path.is_file():
        raise FileNotFoundError(metadata_path)
    if metadata_path.stat().st_size != metadata.get("size_bytes"):
        raise ValueError("metadata TSV size differs from the pinned manifest")
    if sha256_file(metadata_path) != metadata.get("sha256"):
        raise ValueError("metadata TSV SHA-256 differs from the pinned manifest")
    if metadata.get("rows") != 105783:
        raise ValueError("P-0083 expects the pinned 105,783-row VII/260/dr7qso table")

    p0077 = manifest.get("p0077_result", {})
    p0077_path = resolve_repo_path(p0077.get("path", ""))
    if not p0077_path.is_file():
        raise FileNotFoundError(p0077_path)
    if sha256_file(p0077_path) != p0077.get("sha256"):
        raise ValueError("P-0077 aggregate result SHA-256 differs from the pinned manifest")
    return manifest, metadata_path, p0077_path


def read_metadata_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != EXPECTED_COLUMNS:
            raise ValueError(f"metadata header must be exactly {EXPECTED_COLUMNS}; got {reader.fieldnames}")
        rows = list(reader)
    return rows


def galactic_latitude_deg(ra_deg: float, dec_deg: float) -> float:
    n = radec_to_unit(ra_deg, dec_deg)
    gal = np.linalg.solve(GAL_TO_ICRS, n)
    return math.degrees(math.asin(float(np.clip(gal[2], -1.0, 1.0))))


def galactic_latitudes_deg(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    directions = np.column_stack((np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)))
    galactic = directions @ GAL_TO_ICRS
    return np.degrees(np.arcsin(np.clip(galactic[:, 2], -1.0, 1.0)))


def radec_to_unit(ra_deg: float, dec_deg: float) -> np.ndarray:
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    return np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])


def tangent_basis(ra_deg: float, dec_deg: float) -> tuple[np.ndarray, np.ndarray]:
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    east = np.array([-math.sin(ra), math.cos(ra), 0.0])
    north = np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])
    return east, north


def increasing_alpha_tangent(n: np.ndarray, outward_axis: np.ndarray) -> tuple[float, np.ndarray]:
    cosine = float(np.clip(np.dot(n, outward_axis), -1.0, 1.0))
    alpha = math.acos(cosine)
    sine = math.sqrt(max(0.0, 1.0 - cosine * cosine))
    if sine < 1e-14:
        raise ValueError("alpha tangent is singular at the outward axis")
    tangent = (cosine * n - outward_axis) / sine
    tangent /= np.linalg.norm(tangent)
    return alpha, tangent


def cmb_direction_icrs() -> np.ndarray:
    longitude = math.radians(CMB_L_DEG)
    latitude = math.radians(CMB_B_DEG)
    gal = np.array(
        [math.cos(latitude) * math.cos(longitude), math.cos(latitude) * math.sin(longitude), math.sin(latitude)]
    )
    result = GAL_TO_ICRS @ gal
    return result / np.linalg.norm(result)


def redshift_bin(z: float) -> int:
    if 0.1 <= z < 0.3:
        return 0
    if 0.3 <= z < 0.6:
        return 1
    if 0.6 <= z <= 1.0:
        return 2
    raise ValueError(f"redshift outside P-0083 interval: {z}")


def prepare_metadata(raw_rows: list[dict]) -> tuple[dict[str, np.ndarray], dict]:
    ids = [row.get("SDSS", "").strip() for row in raw_rows]
    id_counts = Counter(value for value in ids if value)
    duplicate_ids = {value for value, count in id_counts.items() if count > 1}
    parsed = []
    for row, identity in zip(raw_rows, ids, strict=True):
        try:
            ra, dec, z, imag = (float(row[name]) for name in ("RAdeg", "DEdeg", "z", "imag"))
        except (TypeError, ValueError):
            parsed.append((identity, math.nan, math.nan, math.nan, math.nan))
            continue
        if not (math.isfinite(ra) and math.isfinite(dec) and math.isfinite(z) and math.isfinite(imag)):
            parsed.append((identity, ra, dec, z, imag))
            continue
        parsed.append((identity, ra, dec, z, imag))

    finite_rows = [row for row in parsed if all(math.isfinite(value) for value in row[1:])]
    finite_count = len(finite_rows)
    coord_rows = [row for row in finite_rows if 0.0 <= row[1] < 360.0 and -90.0 <= row[2] <= 90.0]
    z_rows = [row for row in coord_rows if 0.1 <= row[3] <= 1.0]
    imag_rows = [row for row in z_rows if row[4] < 20.0]
    id_rows = [row for row in imag_rows if row[0] and row[0] not in duplicate_ids]
    if id_rows:
        galactic_b = galactic_latitudes_deg(
            np.array([row[1] for row in id_rows]), np.array([row[2] for row in id_rows])
        )
    else:
        galactic_b = np.empty(0, dtype=float)
    accepted = []
    for row, b in zip(id_rows, galactic_b, strict=True):
        identity, ra, dec, z, imag = row
        if abs(b) < 10.0:
            continue
        accepted.append((identity, ra, dec, z, imag, float(b)))

    result = {
        "id": np.array([row[0] for row in accepted], dtype=object),
        "ra_deg": np.array([row[1] for row in accepted], dtype=float),
        "dec_deg": np.array([row[2] for row in accepted], dtype=float),
        "z": np.array([row[3] for row in accepted], dtype=float),
        "imag": np.array([row[4] for row in accepted], dtype=float),
        "galactic_b_deg": np.array([row[5] for row in accepted], dtype=float),
    }
    counts = {
        "input_rows": len(raw_rows),
        "nonempty_identity_rows": sum(bool(value) for value in ids),
        "unique_nonempty_identities": sum(count == 1 for count in id_counts.values()),
        "duplicate_identity_values": len(duplicate_ids),
        "finite_numeric_rows": finite_count,
        "valid_coordinate_rows": len(coord_rows),
        "z_in_0p1_to_1_rows": len(z_rows),
        "i_lt_20_rows": len(imag_rows),
        "nonempty_unique_identity_rows_after_other_filters": len(id_rows),
        "base_selected_rows_after_abs_b_ge_10": len(accepted),
    }
    return result, counts


def cell_ids(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra_bin = np.floor(np.mod(ra_deg, 360.0) / 10.0).astype(int)
    sin_dec = np.sin(np.radians(dec_deg))
    sin_bin = np.floor((sin_dec + 1.0) * 9.0).astype(int)
    ra_bin = np.clip(ra_bin, 0, RA_CELLS - 1)
    sin_bin = np.clip(sin_bin, 0, SIN_DEC_CELLS - 1)
    return ra_bin * SIN_DEC_CELLS + sin_bin


def bracket(values: np.ndarray, x: float) -> tuple[int, int, float]:
    if x < values[0] - 1e-12 or x > values[-1] + 1e-12:
        raise ValueError(f"template interpolation would extrapolate: {x}")
    if x <= values[0]:
        return 0, 0, 0.0
    if x >= values[-1]:
        last = len(values) - 1
        return last, last, 0.0
    right = int(np.searchsorted(values, x, side="right"))
    left = right - 1
    weight = (x - values[left]) / (values[right] - values[left])
    return left, right, float(weight)


def load_p0077_surfaces(path: Path) -> dict[float, dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("protocol") != "P-0077" or not data.get("refinement_passed"):
        raise ValueError("P-0077 source must be the frozen, refinement-passing synthetic result")
    if data.get("scope") != "fixed synthetic comoving sources; no observed proper motions":
        raise ValueError("P-0077 source scope is not the expected synthetic-only record")
    grid_rows = data.get("curvature", [])
    if len(grid_rows) != 50:
        raise ValueError(f"expected 50 P-0077 curvature grid rows, got {len(grid_rows)}")
    surfaces: dict[float, dict] = {}
    for displacement in (0.1, 0.5):
        rows = [row for row in grid_rows if math.isclose(row["displacement_c_over_H0"], displacement, abs_tol=1e-12)]
        angles = np.array(sorted({float(row["angle_degrees"]) for row in rows}))
        redshifts = np.array(sorted({float(row["base_redshift"]) for row in rows}))
        values = np.full((len(redshifts), len(angles)), np.nan)
        for row in rows:
            i = int(np.searchsorted(redshifts, float(row["base_redshift"])))
            j = int(np.searchsorted(angles, float(row["angle_degrees"])))
            values[i, j] = float(row["angular_rate_uas_per_year"])
        if values.shape != (5, 5) or not np.isfinite(values).all():
            raise ValueError(f"P-0077 template grid incomplete for displacement {displacement}")
        surfaces[displacement] = {"z": redshifts, "alpha_deg": angles, "rate": values}
    return surfaces


def interpolate_rate(surface: dict, z: float, alpha_deg: float, nearest: bool = False) -> float:
    zs, angles, rates = surface["z"], surface["alpha_deg"], surface["rate"]
    if nearest:
        i = int(np.argmin(np.abs(zs - z)))
        j = int(np.argmin(np.abs(angles - alpha_deg)))
        return float(rates[i, j])
    i0, i1, wz = bracket(zs, z)
    j0, j1, wa = bracket(angles, alpha_deg)
    if i0 == i1 and j0 == j1:
        return float(rates[i0, j0])
    v00 = rates[i0, j0]
    v01 = rates[i0, j1]
    v10 = rates[i1, j0]
    v11 = rates[i1, j1]
    low_z = (1.0 - wa) * v00 + wa * v01
    high_z = (1.0 - wa) * v10 + wa * v11
    return float((1.0 - wz) * low_z + wz * high_z)


def dimensionless_comoving_distance(z: float) -> float:
    if not 0.0 < z <= 1.0:
        raise ValueError(f"comoving-distance kernel requested outside (0,1]: {z}")
    nodes, weights = np.polynomial.legendre.leggauss(64)
    zz = 0.5 * z * (nodes + 1.0)
    expansion = np.sqrt(OMEGA_M * (1.0 + zz) ** 3 + (1.0 - OMEGA_M))
    return float(0.5 * z * np.dot(weights, 1.0 / expansion))


def dimensionless_comoving_distances(z: np.ndarray) -> np.ndarray:
    values = np.asarray(z, dtype=float)
    if np.any(values <= 0.0) or np.any(values > 1.0):
        raise ValueError("comoving-distance kernel requested outside (0,1]")
    nodes, weights = np.polynomial.legendre.leggauss(64)
    samples = 0.5 * values[:, None] * (nodes[None, :] + 1.0)
    expansion = np.sqrt(OMEGA_M * (1.0 + samples) ** 3 + (1.0 - OMEGA_M))
    return 0.5 * values * (1.0 / expansion @ weights)


def design_matrix(obs: dict[str, np.ndarray], axis: np.ndarray, surface: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ra, dec, z = obs["ra_deg"], obs["dec_deg"], obs["z"]
    n = len(z)
    directions = np.stack([radec_to_unit(a, d) for a, d in zip(ra, dec, strict=True)])
    east_north = [tangent_basis(a, d) for a, d in zip(ra, dec, strict=True)]
    alpha_rad = np.arccos(np.clip(directions @ axis, -1.0, 1.0))
    alpha_deg = np.degrees(alpha_rad)
    t_alpha = np.stack(
        [increasing_alpha_tangent(direction, axis)[1] for direction in directions]
    )

    nuisance = np.zeros((2 * n, 7), dtype=float)
    for j in range(3):
        basis_axis = np.eye(3)[j]
        e_field = basis_axis[None, :] - (directions @ basis_axis)[:, None] * directions
        b_field = np.cross(np.broadcast_to(basis_axis, directions.shape), directions)
        for i, (east, north) in enumerate(east_north):
            nuisance[2 * i, j] = float(np.dot(e_field[i], east))
            nuisance[2 * i + 1, j] = float(np.dot(e_field[i], north))
            nuisance[2 * i, 3 + j] = float(np.dot(b_field[i], east))
            nuisance[2 * i + 1, 3 + j] = float(np.dot(b_field[i], north))

    cmb = cmb_direction_icrs()
    chi = obs.get("chi")
    if chi is None:
        chi = dimensionless_comoving_distances(z)
    secular_field = (cmb[None, :] - (directions @ cmb)[:, None] * directions) / chi[:, None]
    nuisance[:, 6] = np.asarray(
        [component for vector, (east, north) in zip(secular_field, east_north, strict=True)
         for component in (float(np.dot(vector, east)), float(np.dot(vector, north)))]
    )

    rate = np.array(
        [interpolate_rate(surface, float(zz), float(aa)) for zz, aa in zip(z, alpha_deg, strict=True)]
    )
    nearest_rate = np.array(
        [interpolate_rate(surface, float(zz), float(aa), nearest=True) for zz, aa in zip(z, alpha_deg, strict=True)]
    )
    signal = np.asarray(
        [component for value, tangent, (east, north) in zip(rate, t_alpha, east_north, strict=True)
         for component in (float(value * np.dot(tangent, east)), float(value * np.dot(tangent, north)))]
    )
    nearest_signal = np.asarray(
        [component for value, tangent, (east, north) in zip(nearest_rate, t_alpha, east_north, strict=True)
         for component in (float(value * np.dot(tangent, east)), float(value * np.dot(tangent, north)))]
    )
    return nuisance, signal, nearest_signal


def apply_covariance_inverse(
    rhs: np.ndarray,
    cells: np.ndarray,
    bins: np.ndarray,
    sigma_independent: float = SIGMA_INDEPENDENT_UAS_YR,
    sigma_cell: float = 0.0,
    sigma_cell_bin: float = 0.0,
) -> np.ndarray:
    """Apply C^-1 blockwise using Woodbury; rows are source tangent components."""
    values = np.asarray(rhs, dtype=float)
    one_dimensional = values.ndim == 1
    if one_dimensional:
        values = values[:, None]
    n = len(cells)
    if values.shape[0] != 2 * n or len(bins) != n:
        raise ValueError("covariance RHS must contain exactly two components per source")
    variance = sigma_independent**2
    inverse_variance = 1.0 / variance
    result = values * inverse_variance
    if sigma_cell <= 0.0 and sigma_cell_bin <= 0.0:
        return result[:, 0] if one_dimensional else result

    for cell in np.unique(cells):
        source_indices = np.flatnonzero(cells == cell)
        for component in range(2):
            row_indices = 2 * source_indices + component
            local = values[row_indices]
            columns = []
            random_variances = []
            if sigma_cell > 0.0:
                columns.append(np.ones(len(source_indices), dtype=float))
                random_variances.append(sigma_cell**2)
            if sigma_cell_bin > 0.0:
                for redshift_group in np.unique(bins[source_indices]):
                    columns.append((bins[source_indices] == redshift_group).astype(float))
                    random_variances.append(sigma_cell_bin**2)
            u = np.column_stack(columns)
            small = np.diag(1.0 / np.asarray(random_variances)) + inverse_variance * (u.T @ u)
            dinv_rhs = inverse_variance * local
            correction = inverse_variance * u @ np.linalg.solve(small, u.T @ dinv_rhs)
            result[row_indices] = dinv_rhs - correction
    return result[:, 0] if one_dimensional else result


def psd_pseudoinverse(matrix: np.ndarray) -> tuple[np.ndarray, int]:
    symmetric = 0.5 * (matrix + matrix.T)
    eigenvalues, eigenvectors = np.linalg.eigh(symmetric)
    largest = max(float(np.max(np.abs(eigenvalues))), 0.0)
    tolerance = np.finfo(float).eps * max(matrix.shape) * largest
    keep = eigenvalues > tolerance
    if not np.any(keep):
        return np.zeros_like(matrix), 0
    inverse = (eigenvectors[:, keep] / eigenvalues[keep]) @ eigenvectors[:, keep].T
    return inverse, int(np.sum(keep))


def weighted_metrics(
    nuisance: np.ndarray,
    signal: np.ndarray,
    cells: np.ndarray,
    bins: np.ndarray,
    sigma_cell: float,
    sigma_cell_bin: float = 0.0,
) -> dict:
    matrix = np.column_stack((nuisance, signal))
    inverse_matrix = apply_covariance_inverse(
        matrix, cells, bins, sigma_cell=sigma_cell, sigma_cell_bin=sigma_cell_bin
    )
    gram = 0.5 * (matrix.T @ inverse_matrix + inverse_matrix.T @ matrix)
    nuisance_gram = gram[:-1, :-1]
    cross = gram[:-1, -1]
    nuisance_inverse, nuisance_rank = psd_pseudoinverse(nuisance_gram)
    projected_information = float(gram[-1, -1] - cross @ nuisance_inverse @ cross)
    projected_information = max(0.0, projected_information)
    total_norm = math.sqrt(max(0.0, float(gram[-1, -1])))
    projected_norm = math.sqrt(projected_information)

    diagonal = np.sqrt(np.maximum(np.diag(gram), 0.0))
    nonzero = diagonal > 0.0
    normalized_gram = np.zeros_like(gram)
    normalized_gram[np.ix_(nonzero, nonzero)] = (
        gram[np.ix_(nonzero, nonzero)] / np.outer(diagonal[nonzero], diagonal[nonzero])
    )
    normalized_eigenvalues = np.linalg.eigvalsh(0.5 * (normalized_gram + normalized_gram.T))
    singular = np.sqrt(np.maximum(normalized_eigenvalues[::-1], 0.0))
    if len(singular) and singular[0] > 0.0:
        normalized_singular = singular / singular[0]
        rank_threshold = np.finfo(float).eps * max(matrix.shape) * singular[0]
        full_rank = int(np.sum(singular > rank_threshold))
    else:
        normalized_singular = singular
        rank_threshold = 0.0
        full_rank = 0
    return {
        "projected_signal_error_units": projected_norm,
        "no_nuisance_signal_error_units": total_norm,
        "retained_fraction": projected_norm / total_norm if total_norm > 0.0 else 0.0,
        "normalized_singular_values": normalized_singular.tolist(),
        "rank": full_rank,
        "nuisance_rank": nuisance_rank,
        "rank_threshold": rank_threshold,
        "normalized_weighted_gram": normalized_gram.tolist(),
    }


def support_summary(obs: dict[str, np.ndarray], selected_indices: np.ndarray) -> dict:
    z = obs["z"][selected_indices]
    cells = cell_ids(obs["ra_deg"][selected_indices], obs["dec_deg"][selected_indices])
    supports = {}
    cell_sets = []
    for low, high, label in Z_RANGES:
        in_bin = (z >= low) & ((z < high) if high < 1.0 else (z <= high))
        supports[label] = {
            "sources": int(np.sum(in_bin)),
            "sky_cells": int(len(np.unique(cells[in_bin]))),
        }
        cell_sets.append(set(int(value) for value in np.unique(cells[in_bin])))
    common = set.intersection(*cell_sets) if cell_sets else set()
    return {
        "redshift_ranges": supports,
        "sky_cells_with_all_three_ranges": len(common),
        "sky_cells_total": int(len(np.unique(cells))),
    }


def evaluate_axis(obs: dict[str, np.ndarray], axis_name: str, axis: np.ndarray, surface: dict) -> dict:
    directions = np.stack([radec_to_unit(a, d) for a, d in zip(obs["ra_deg"], obs["dec_deg"], strict=True)])
    alpha_deg = np.degrees(np.arccos(np.clip(directions @ axis, -1.0, 1.0)))
    selected = (alpha_deg >= 30.0 - 1e-12) & (alpha_deg <= 150.0 + 1e-12)
    indices = np.flatnonzero(selected)
    sub = {key: values[indices] for key, values in obs.items()}
    if len(indices) == 0:
        empty_support = {
            "redshift_ranges": {label: {"sources": 0, "sky_cells": 0} for _, _, label in Z_RANGES},
            "sky_cells_with_all_three_ranges": 0,
            "sky_cells_total": 0,
        }
        empty_metric = {
            "projected_signal_error_units": 0.0,
            "no_nuisance_signal_error_units": 0.0,
            "retained_fraction": 0.0,
            "normalized_singular_values": [0.0] * 8,
            "rank": 0,
            "nuisance_rank": 0,
            "rank_threshold": 0.0,
            "normalized_weighted_gram": np.zeros((8, 8)).tolist(),
        }
        return {
            "axis": axis_name,
            "selected_sources": 0,
            "support": empty_support,
            "covariance": {
                "independent_only": {**empty_metric, "independent_sigma_for_3_error_units_uas_per_year": 0.0,
                                      "scaling": "SNR(sigma) = SNR(100 uas/yr) * 100 / sigma"},
                "primary_cell_shared": empty_metric,
                "plus_independent_cell_and_cell_z_shared_3p2": empty_metric,
            },
            "nearest_node_sensitivity": {"projected_signal_error_units": 0.0,
                                         "difference_from_interpolated_error_units": 0.0,
                                         "fractional_difference": None},
            "primary_viability_axis_gate": False,
        }
    cells = cell_ids(sub["ra_deg"], sub["dec_deg"])
    bins = np.array([redshift_bin(float(value)) for value in sub["z"]], dtype=int)
    nuisance, signal, nearest_signal = design_matrix(sub, axis, surface)

    independent = weighted_metrics(nuisance, signal, cells, bins, sigma_cell=0.0)
    primary = weighted_metrics(nuisance, signal, cells, bins, sigma_cell=SIGMA_CELL_UAS_YR)
    extra = weighted_metrics(
        nuisance, signal, cells, bins, sigma_cell=SIGMA_CELL_UAS_YR, sigma_cell_bin=SIGMA_CELL_UAS_YR
    )
    nearest = weighted_metrics(nuisance, nearest_signal, cells, bins, sigma_cell=SIGMA_CELL_UAS_YR)
    independent_norm = independent["projected_signal_error_units"]
    independent_required_sigma = (
        SIGMA_INDEPENDENT_UAS_YR * independent_norm / 3.0 if independent_norm > 0.0 else 0.0
    )
    primary_pass = primary["rank"] == 8 and primary["projected_signal_error_units"] >= 3.0
    nearest_norm = nearest["projected_signal_error_units"]
    return {
        "axis": axis_name,
        "selected_sources": int(len(indices)),
        "support": support_summary(sub, np.arange(len(indices))),
        "covariance": {
            "independent_only": {
                **independent,
                "independent_sigma_for_3_error_units_uas_per_year": independent_required_sigma,
                "scaling": "SNR(sigma) = SNR(100 uas/yr) * 100 / sigma",
            },
            "primary_cell_shared": primary,
            "plus_independent_cell_and_cell_z_shared_3p2": extra,
        },
        "nearest_node_sensitivity": {
            "projected_signal_error_units": nearest_norm,
            "difference_from_interpolated_error_units": nearest_norm - primary["projected_signal_error_units"],
            "fractional_difference": (
                (nearest_norm - primary["projected_signal_error_units"]) / primary["projected_signal_error_units"]
                if primary["projected_signal_error_units"] > 0.0 else None
            ),
        },
        "primary_viability_axis_gate": bool(primary_pass),
    }


def design_run(manifest_path: Path) -> dict:
    manifest, metadata_path, p0077_path = read_and_validate_manifest(manifest_path)
    raw_rows = read_metadata_tsv(metadata_path)
    if len(raw_rows) != manifest["metadata_file"]["rows"]:
        raise ValueError("metadata TSV row count differs from the pinned manifest")
    obs, counts = prepare_metadata(raw_rows)
    obs["chi"] = dimensionless_comoving_distances(obs["z"])
    surfaces = load_p0077_surfaces(p0077_path)
    started = time.perf_counter()
    result = {
        "protocol": "P-0083",
        "scope": "metadata and fixed synthetic template design only; no observed astrometric motions",
        "inputs": {
            "metadata_sha256": manifest["metadata_file"]["sha256"],
            "metadata_rows": manifest["metadata_file"]["rows"],
            "p0077_result_sha256": manifest["p0077_result"]["sha256"],
            "p0077_template_scope": "fixed synthetic comoving sources; no observed proper motions",
            "allowed_columns": EXPECTED_COLUMNS,
        },
        "selection_counts": counts,
        "covariance_assumptions": {
            "independent_component_sigma_uas_per_year": SIGMA_INDEPENDENT_UAS_YR,
            "primary_cell_common_sigma_uas_per_year": SIGMA_CELL_UAS_YR,
            "cells": RA_CELLS * SIN_DEC_CELLS,
            "cell_definition": "36 uniform RA bins by 18 uniform sin(Dec) bins; one independent offset per cell and tangent component",
            "extra_sensitivity": "adds one independent 3.2 uas/yr offset per cell, redshift bin, and tangent component",
            "smoothness_assumption": "none between neighboring cells",
        },
        "model": {
            "axes": [name for name, _ in AXES],
            "displacements_c_over_H0": [0.1, 0.5],
            "redshift_ranges": [label for _, _, label in Z_RANGES],
            "fixed_cmb_galactic_direction_deg": {"l": CMB_L_DEG, "b": CMB_B_DEG},
            "secular_parallax_kernel": "1 / dimensionless chi(z), flat Omega_m=0.3",
            "interpolation": "bilinear in (z, alpha) inside the P-0077 tabulated domain",
            "template_tangent_orientation": "signed d(alpha)/dt times unit tangent toward increasing separation from the outward axis",
            "nuisance_columns": ["common E1 acceleration vector (3)", "B1 frame rotation vector (3)", "CMB-directed E1 secular-parallax amplitude (1)"],
        },
        "displacements": {},
    }
    for displacement in (0.1, 0.5):
        axis_rows = [evaluate_axis(obs, name, axis, surfaces[displacement]) for name, axis in AXES]
        passing_axes = sum(row["primary_viability_axis_gate"] for row in axis_rows)
        result["displacements"][str(displacement)] = {
            "axes": axis_rows,
            "passing_axes": passing_axes,
            "primary_coverage_viable": passing_axes >= 4,
        }
    result["runtime_seconds"] = time.perf_counter() - started
    return result


def dense_covariance(cells: np.ndarray, bins: np.ndarray, sigma: float, sigma_cell: float, sigma_cell_bin: float) -> np.ndarray:
    n = len(cells)
    covariance = (sigma**2) * np.eye(2 * n)
    if sigma_cell > 0.0:
        groups = sorted(set((int(cell), component) for cell in cells for component in (0, 1)))
        group_index = {group: column for column, group in enumerate(groups)}
        u = np.zeros((2 * n, len(groups)))
        for source, cell in enumerate(cells):
            for component in (0, 1):
                u[2 * source + component, group_index[(int(cell), component)]] = 1.0
        covariance += sigma_cell**2 * (u @ u.T)
    if sigma_cell_bin > 0.0:
        groups = sorted(set((int(cell), int(zbin), component) for cell, zbin in zip(cells, bins, strict=True) for component in (0, 1)))
        group_index = {group: column for column, group in enumerate(groups)}
        u = np.zeros((2 * n, len(groups)))
        for source, (cell, zbin) in enumerate(zip(cells, bins, strict=True)):
            for component in (0, 1):
                u[2 * source + component, group_index[(int(cell), int(zbin), component)]] = 1.0
        covariance += sigma_cell_bin**2 * (u @ u.T)
    return covariance


def self_test() -> dict:
    start = time.perf_counter()
    # Tangent orientation: a positive alpha change must point away from p.
    p = np.array([1.0, 0.0, 0.0])
    q = np.array([0.0, 1.0, 0.0])
    alpha = 0.73
    n = math.cos(alpha) * p + math.sin(alpha) * q
    measured_alpha, tangent = increasing_alpha_tangent(n, p)
    step = 1e-7
    n_plus = math.cos(alpha + step) * p + math.sin(alpha + step) * q
    finite_difference = (n_plus - n) / step
    assert abs(measured_alpha - alpha) < 1e-12
    assert abs(np.linalg.norm(tangent) - 1.0) < 1e-12
    assert abs(float(np.dot(tangent, n))) < 1e-12
    assert float(np.dot(tangent, finite_difference)) > 0.999999

    # Coordinate transformation sanity check at the Galactic centre.
    galactic_centre = GAL_TO_ICRS @ np.array([1.0, 0.0, 0.0])
    ra_gc = math.degrees(math.atan2(galactic_centre[1], galactic_centre[0])) % 360.0
    dec_gc = math.degrees(math.asin(galactic_centre[2]))
    assert abs(ra_gc - 266.4051) < 0.001 and abs(dec_gc + 28.9362) < 0.001

    # Low-rank block inverse equals an explicit dense covariance solve.
    cells = np.array([0, 0, 0, 1, 1, 2, 2], dtype=int)
    bins = np.array([0, 1, 2, 0, 2, 1, 2], dtype=int)
    rhs = np.arange(2 * len(cells) * 3, dtype=float).reshape(2 * len(cells), 3) / 17.0 - 2.0
    low_rank = apply_covariance_inverse(rhs, cells, bins, sigma_independent=100.0, sigma_cell=3.2, sigma_cell_bin=3.2)
    dense = dense_covariance(cells, bins, sigma=100.0, sigma_cell=3.2, sigma_cell_bin=3.2)
    exact = np.linalg.solve(dense, rhs)
    assert np.allclose(low_rank, exact, rtol=2e-12, atol=2e-15)
    gram_low = rhs.T @ low_rank
    gram_dense = rhs.T @ exact
    assert np.allclose(gram_low, gram_dense, rtol=2e-12, atol=2e-15)

    # E/B nuisance projection controls and zero signal control.
    directions = []
    redshifts = []
    ras = np.linspace(0.0, 345.0, 24)
    decs = np.linspace(-75.0, 75.0, 11)
    for j, dec in enumerate(decs):
        for ra in ras:
            directions.append((float(ra), float(dec)))
            redshifts.append((0.1, 0.3, 0.6, 1.0)[(len(redshifts) + j) % 4])
    synth = {
        "id": np.array([f"synthetic-{i}" for i in range(len(ras) * len(decs))], dtype=object),
        "ra_deg": np.array([item[0] for item in directions]),
        "dec_deg": np.array([item[1] for item in directions]),
        "z": np.array(redshifts),
        "imag": np.full(len(directions), 19.0),
        "galactic_b_deg": np.zeros(len(directions)),
    }
    synth_vectors = np.stack(
        [radec_to_unit(ra, dec) for ra, dec in zip(synth["ra_deg"], synth["dec_deg"], strict=True)]
    )
    synth_alpha = np.degrees(np.arccos(np.clip(synth_vectors @ np.array([1.0, 0.0, 0.0]), -1.0, 1.0)))
    in_domain = (synth_alpha >= 30.0) & (synth_alpha <= 150.0)
    synth = {key: value[in_domain] for key, value in synth.items()}
    synthetic_cells = cell_ids(synth["ra_deg"], synth["dec_deg"])
    synthetic_bins = np.array([redshift_bin(float(value)) for value in synth["z"]])
    dummy_surface = {"z": np.array([0.1, 1.0]), "alpha_deg": np.array([30.0, 150.0]), "rate": np.array([[0.0, 0.0], [0.0, 0.0]])}
    nuisance, _, _ = design_matrix(synth, np.array([1.0, 0.0, 0.0]), dummy_surface)
    for col in (0, 3, 6):
        control = weighted_metrics(nuisance, nuisance[:, col], synthetic_cells, synthetic_bins, sigma_cell=3.2)
        assert control["projected_signal_error_units"] <= 1e-8
    zero = weighted_metrics(nuisance, np.zeros(2 * len(synth["z"])), synthetic_cells, synthetic_bins, sigma_cell=3.2)
    assert zero["projected_signal_error_units"] == 0.0

    # P-0077 node interpolation is exact, with no extrapolation.
    p0077_path = ROOT / "results/radial-fixed-worldline-drift.json"
    surfaces = load_p0077_surfaces(p0077_path)
    surface = surfaces[0.5]
    node_value = interpolate_rate(surface, 0.5, 90.0)
    expected = surface["rate"][int(np.where(surface["z"] == 0.5)[0][0]), int(np.where(surface["alpha_deg"] == 90.0)[0][0])]
    assert math.isclose(node_value, float(expected), rel_tol=0.0, abs_tol=1e-15)
    try:
        interpolate_rate(surface, 1.01, 90.0)
    except ValueError:
        extrapolation_rejected = True
    else:
        extrapolation_rejected = False
    assert extrapolation_rejected

    return {
        "protocol": "P-0083",
        "mode": "synthetic-only self-test",
        "passed": True,
        "checks": {
            "increasing_alpha_tangent_and_sign": True,
            "ICRS_Galactic_rotation": True,
            "block_Woodbury_equals_dense_inverse": True,
            "weighted_Gram_equals_dense_analog": True,
            "E1_B1_and_secular_E1_nuisance_projection": True,
            "zero_template_projection": True,
            "P0077_node_interpolation_and_no_extrapolation": True,
            "empirical_metadata_rows_read": False,
            "Gaia_motion_values_read": False,
        },
        "runtime_seconds": time.perf_counter() - start,
        "full_design_runtime_estimate_seconds": "about 5-30 s for 105,783 metadata rows on a typical desktop CPU; not measured on empirical rows",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-test", action="store_true", help="run synthetic-only geometry and covariance controls")
    mode.add_argument("--design", action="store_true", help="compute outcome-free metadata/template design metrics")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    args = parser.parse_args()
    output = self_test() if args.self_test else design_run(args.manifest)
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
