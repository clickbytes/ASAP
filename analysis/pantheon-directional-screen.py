"""P-0015 directional residual screen with full covariance."""

import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import chi2


TABLE_SHA256 = "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8"
COV_SHA256 = "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc"
COLUMNS = ("CID", "IDSURVEY", "zHD", "zHEL", "RA", "DEC", "m_b_corr")


def verify_digest(path, expected):
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if actual != expected:
        raise ValueError(f"{path.name} SHA-256 mismatch: {actual}")


def load_table(stream):
    header = stream.readline().split()
    stream.seek(0)
    indices = sorted(header.index(column) for column in COLUMNS)
    return np.genfromtxt(stream, names=True, usecols=indices, dtype=None,
                         encoding="utf-8", ndmin=1)


def orthogonal_columns(matrix):
    left, singular, right = np.linalg.svd(matrix, full_matrices=False)
    tolerance = max(matrix.shape) * np.finfo(float).eps * singular[0]
    keep = singular > tolerance
    return left[:, keep], singular[keep], right[keep]


def compare_models(y, nuisance, templates, covariance):
    factor = cholesky(covariance, lower=True)
    yw = solve_triangular(factor, y, lower=True)
    nw = solve_triangular(factor, np.asarray(nuisance, dtype=float), lower=True)
    tw = solve_triangular(factor, templates, lower=True)
    q_nuisance, _, _ = orthogonal_columns(nw)
    null_residual = yw - q_nuisance @ (q_nuisance.T @ yw)
    residual_templates = tw - q_nuisance @ (q_nuisance.T @ tw)
    q_signal, singular_signal, modes = orthogonal_columns(residual_templates)
    q_full, _, _ = orthogonal_columns(np.column_stack((nw, tw)))
    added_rank = q_full.shape[1] - q_nuisance.shape[1]
    if added_rank != 3 or len(singular_signal) != 3:
        raise ValueError(f"Three independent contrasts required; added rank is {added_rank}")
    projected = q_signal.T @ null_residual
    coefficients = modes.T @ (projected / singular_signal)
    covariance_coefficients = (modes.T / singular_signal**2) @ modes
    alternative_residual = null_residual - q_signal @ projected
    delta = float(projected @ projected)
    return {
        "nuisance_rank": q_nuisance.shape[1],
        "full_rank": q_full.shape[1],
        "null_chi_square": float(null_residual @ null_residual),
        "alternative_chi_square": float(alternative_residual @ alternative_residual),
        "delta_chi_square": delta,
        "p_value": float(chi2.sf(delta, 3)),
        "coefficients_mag": coefficients.tolist(),
        "coefficient_covariance_mag2": covariance_coefficients.tolist(),
    }


def synthetic_checks():
    fixture = io.StringIO("CID IDSURVEY zHD zHEL m_b_corr RA DEC\nA 1 .1 .11 17 42 21\n")
    row = load_table(fixture)[0]
    assert (row["m_b_corr"], row["RA"], row["DEC"]) == (17, 42, 21)
    nuisance = np.ones((8, 1))
    templates = np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)])
    covariance = np.eye(8) + 0.1
    zero = compare_models(nuisance[:, 0], nuisance, templates, covariance)
    assert zero["delta_chi_square"] < 1e-20
    planted = np.array([0.04, -0.02, 0.08])
    found = compare_models(nuisance[:, 0] + templates @ planted, nuisance, templates, covariance)
    np.testing.assert_allclose(found["coefficients_mag"], planted, atol=1e-12)
    np.testing.assert_allclose(
        found["null_chi_square"] - found["alternative_chi_square"], found["delta_chi_square"]
    )


def run(table_path, covariance_path):
    verify_digest(table_path, TABLE_SHA256)
    verify_digest(covariance_path, COV_SHA256)
    with table_path.open(encoding="utf-8") as stream:
        table = load_table(stream)
    covariance_vector = np.loadtxt(covariance_path)
    size = table.size
    if covariance_vector[0] != size or covariance_vector.size != 1 + size**2:
        raise ValueError("Covariance does not match the table dimensions")
    in_redshift_window = (table["zHD"] >= 0.02) & (table["zHD"] < 1.6)
    finite = np.logical_and.reduce([np.isfinite(table[field]) for field in COLUMNS[2:]])
    mask = in_redshift_window & finite
    data = table[mask]
    if np.any(data["zHEL"] <= -1) or np.any(np.abs(data["DEC"]) > 90):
        raise ValueError("Selected row has physically invalid zHEL or declination")
    covariance = covariance_vector[1:].reshape(size, size)[np.ix_(mask, mask)]
    np.testing.assert_allclose(covariance, covariance.T, rtol=0, atol=1e-12)
    ra, dec = np.radians(data["RA"]), np.radians(data["DEC"])
    xyz = np.column_stack((np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)))
    signs = np.where(xyz >= 0, 1, -1)
    cells = np.column_stack((data["IDSURVEY"], signs))
    _, cell_codes = np.unique(cells, axis=0, return_inverse=True)
    bin_codes = np.digitize(data["zHD"], [0.1, 0.2, 0.4, 0.8])
    nuisance = np.column_stack((
        cell_codes[:, None] == np.unique(cell_codes),
        bin_codes[:, None] == np.unique(bin_codes),
    ))
    shape = np.array([0.047619, 0.130435, 0.230769, 0.375, 0.545455])
    templates = signs * shape[bin_codes, None]
    integrals = np.array([
        quad(lambda z: 1 / np.sqrt(0.3 * (1 + z)**3 + 0.7), 0, z_hd)[0]
        for z_hd in data["zHD"]
    ])
    residuals = data["m_b_corr"] - 5 * np.log10((1 + data["zHEL"]) * integrals)
    statistics = compare_models(residuals, nuisance, templates, covariance)
    return {
        "scope": "Prespecified phenomenological screen, not an off-centre metric fit",
        "source_rows": size,
        "included_rows": len(data),
        "excluded_rows": size - len(data),
        "nonfinite_rows": int(np.count_nonzero(~finite)),
        "finite_rows_outside_redshift_window": int(np.count_nonzero(finite & ~in_redshift_window)),
        "distinct_cid": int(np.unique(data["CID"]).size),
        "axis_order": ["X", "Y", "Z"],
        "statistics": statistics,
        "p_below_gate": statistics["p_value"] < 0.01,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path)
    parser.add_argument("covariance", nargs="?", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    synthetic_checks()
    if args.self_test:
        print("Four synthetic parser and GLS checks passed.")
    elif args.table is None or args.covariance is None:
        parser.error("Provide the original table and STAT+SYS covariance")
    else:
        print(json.dumps(run(args.table, args.covariance), indent=2))
