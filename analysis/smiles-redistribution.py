#!/usr/bin/env python3
"""P-0014 marginal-preserving age–metallicity redistribution modes.

The model mode reads sixteen selected FITS members from the documented sMILES
archive. The self-test constructs an entirely synthetic in-memory tar/FITS
fixture and never opens downloaded model spectra.

Run the frozen model calculation explicitly with:
    python analysis/smiles-redistribution.py --archive PATH_TO_SMILES_TAR_GZ

Run only the synthetic checks with:
    python analysis/smiles-redistribution.py --self-test
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import io
import json
import math
import sys
import tarfile
from pathlib import Path, PurePosixPath
from typing import Sequence

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ARCHIVE = ROOT / ".git" / "asap-session-inputs" / "smiles.tar.gz"
AGES_GYR = (1.0, 3.0, 6.0, 9.0)
METALLICITIES_MH_DEX = (-0.66, -0.35, 0.15, 0.26)
SNRS_PER_BIN = (20.0, 50.0, 100.0)
WAVE_START_A = 4000.0
WAVE_END_A = 6800.0
BIN_WIDTH_A = 10.0
CALIBRATION_SIGMA = 0.002
CALIBRATION_CORRELATION_LENGTH_A = 20.0
MIXED_SENSITIVITY_STRONG_DISTANCE = 3.0
MIXED_SENSITIVITY_WEAK_DISTANCE = 1.0
MARGINAL_TOLERANCE = 1e-12


class InputError(RuntimeError):
    """Raised when input files cannot satisfy P-0014."""


def load_pairing_module():
    """Load the shared P-0013 archive/FITS/binning implementation."""
    module_path = Path(__file__).with_name("smiles-pairing.py")
    spec = importlib.util.spec_from_file_location("asap_smiles_pairing", module_path)
    if spec is None or spec.loader is None:
        raise InputError(f"cannot load shared P-0013 helpers from {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


PAIRING = load_pairing_module()


def expected_nodes() -> tuple[tuple[float, float], ...]:
    return tuple((age, metallicity) for age in AGES_GYR for metallicity in METALLICITIES_MH_DEX)


def select_grid(members: Sequence[tarfile.TarInfo]) -> dict[tuple[float, float], object]:
    """Select all sixteen exact P-0014 nodes from tar metadata only."""
    selected: dict[tuple[float, float], object] = {}
    for member in members:
        if not member.isfile():
            continue
        name = PAIRING.canonical_member_name(member.name)
        parts = PurePosixPath(name).parts
        if any(part.startswith("._") for part in parts):
            continue
        if len(parts) < 3 or parts[0] != PAIRING.IMF_PATH or parts[1] != PAIRING.ALPHA_PATH:
            continue
        if not name.lower().endswith((".fits", ".fit")):
            continue
        parsed = PAIRING.parse_model_name(name)
        if parsed is None:
            continue
        age, metallicity = parsed
        node = next(
            (
                target
                for target in expected_nodes()
                if PAIRING.close(age, target[0]) and PAIRING.close(metallicity, target[1])
            ),
            None,
        )
        if node is None:
            continue
        if node in selected:
            raise InputError(f"duplicate exact sMILES node in archive: age={age:g}, [M/H]={metallicity:g}")
        selected[node] = PAIRING.ModelRef(name, age, metallicity, member)

    missing = [node for node in expected_nodes() if node not in selected]
    if missing:
        formatted = ", ".join(f"({age:g} Gyr, {metallicity:+g})" for age, metallicity in missing)
        raise InputError(f"missing exact P-0014 sMILES nodes: {formatted}")
    if len(selected) != 16:
        raise InputError(f"expected 16 exact P-0014 nodes, found {len(selected)}")
    return selected


def read_grid_from_tar(archive: tarfile.TarFile) -> tuple[dict[tuple[float, float], object], dict[tuple[float, float], object]]:
    selected = select_grid(archive.getmembers())
    spectra = {}
    for node in expected_nodes():
        reference = selected[node]
        assert reference.member is not None
        stream = archive.extractfile(reference.member)
        if stream is None:
            raise InputError(f"cannot read selected sMILES member {reference.archive_name}")
        spectra[node] = PAIRING.read_spectrum_bytes(stream.read())
    return spectra, selected


def read_grid_from_archive(archive_path: Path):
    try:
        with tarfile.open(archive_path, mode="r:*") as archive:
            return read_grid_from_tar(archive)
    except (OSError, tarfile.TarError) as exc:
        raise InputError(f"could not read sMILES archive {archive_path}: {exc}") from exc


def archive_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bin_grid(spectra: dict[tuple[float, float], object]):
    """Align nodes and overlap-bin native flux densities on P-0014's grid."""
    ordered = [spectra[node] for node in expected_nodes()]
    wave = PAIRING.assert_wavelength_alignment(
        {str(node): spectrum for node, spectrum in zip(expected_nodes(), ordered)}
    )
    binned = {}
    centers = None
    for node in expected_nodes():
        candidate_centers, flux = PAIRING.overlap_bin_average(
            wave,
            spectra[node].flux_per_formed_mass,
            start=WAVE_START_A,
            end=WAVE_END_A,
            bin_width=BIN_WIDTH_A,
        )
        if centers is None:
            centers = candidate_centers
        elif candidate_centers.shape != centers.shape or not np.allclose(
            candidate_centers, centers, rtol=0.0, atol=1e-12
        ):
            raise InputError("aligned 10-Angstrom output bins disagree across sMILES nodes")
        binned[node] = flux
    if centers is None or centers.size != 280:
        found = 0 if centers is None else centers.size
        raise InputError(f"expected 280 full 10-Angstrom bins from 4000–6800 A, found {found}")
    return centers, binned


def zero_sum_orthonormal_basis(size: int = 4) -> np.ndarray:
    """Return Helmert contrasts spanning the zero-sum subspace."""
    basis = np.zeros((size, size - 1), dtype=float)
    for column in range(size - 1):
        count = column + 1
        denominator = math.sqrt(count * (count + 1))
        basis[:count, column] = 1.0 / denominator
        basis[count, column] = -count / denominator
    return basis


def redistribution_basis() -> np.ndarray:
    """Build nine Frobenius-orthonormal zero-row/zero-column 4×4 modes."""
    contrasts = zero_sum_orthonormal_basis(4)
    modes = []
    for age_axis in range(3):
        for metal_axis in range(3):
            modes.append(np.outer(contrasts[:, age_axis], contrasts[:, metal_axis]))
    result = np.stack(modes, axis=0)
    return result


def spectral_matrix(binned: dict[tuple[float, float], np.ndarray]) -> np.ndarray:
    return np.column_stack([binned[node] for node in expected_nodes()])


def nuisance_design(wave: np.ndarray) -> np.ndarray:
    center = 0.5 * (float(wave.min()) + float(wave.max()))
    half_range = 0.5 * (float(wave.max()) - float(wave.min()))
    if half_range <= 0:
        raise InputError("wavelength range must be positive")
    scaled = (wave - center) / half_range
    return np.column_stack((np.ones(wave.size), scaled, scaled**2))


def fractional_covariance(wave: np.ndarray, snr: float) -> np.ndarray:
    delta = np.abs(wave[:, None] - wave[None, :])
    correlated = CALIBRATION_SIGMA**2 * np.exp(-delta / CALIBRATION_CORRELATION_LENGTH_A)
    return np.eye(wave.size, dtype=float) / snr**2 + correlated


def whiten_project(response: np.ndarray, nuisance: np.ndarray, covariance: np.ndarray):
    try:
        cholesky = np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as exc:
        raise InputError(f"fractional covariance is not positive definite: {exc}") from exc
    whitened_response = np.linalg.solve(cholesky, response)
    whitened_nuisance = np.linalg.solve(cholesky, nuisance)
    q, _ = np.linalg.qr(whitened_nuisance, mode="reduced")
    if q.shape[1] != 3:
        raise InputError("whitened nuisance templates do not have rank three")
    projected_response = whitened_response - q @ (q.T @ whitened_response)
    return projected_response, cholesky, q


def largest_nonnegative_shift(baseline: np.ndarray, mode: np.ndarray) -> float:
    nonzero = np.abs(mode) > 0.0
    if not np.any(nonzero):
        raise InputError("cannot scale a zero redistribution mode")
    return float(np.min(baseline[nonzero] / np.abs(mode[nonzero])))


def paired_mode_metrics(
    flux_matrix: np.ndarray,
    baseline_spectrum: np.ndarray,
    baseline_weights: np.ndarray,
    mode: np.ndarray,
    covariance: np.ndarray,
    nuisance: np.ndarray,
) -> dict[str, object]:
    epsilon = largest_nonnegative_shift(baseline_weights, mode)
    plus = baseline_weights + epsilon * mode
    minus = baseline_weights - epsilon * mode
    marginal_delta = {
        "age": float(np.max(np.abs(plus.sum(axis=1) - minus.sum(axis=1)))),
        "metallicity": float(np.max(np.abs(plus.sum(axis=0) - minus.sum(axis=0)))),
    }
    if min(float(plus.min()), float(minus.min())) < -1e-14:
        raise InputError("nonnegative mode scaling produced a negative formed-mass weight")
    if max(marginal_delta.values()) > MARGINAL_TOLERANCE:
        raise InputError("paired redistribution does not preserve marginals to tolerance")
    plus_spectrum = flux_matrix @ plus.reshape(-1)
    minus_spectrum = flux_matrix @ minus.reshape(-1)
    if np.any(baseline_spectrum <= 0) or not np.all(np.isfinite(baseline_spectrum)):
        raise InputError("baseline spectrum must be finite and positive in all retained bins")
    plus_fractional_response = (plus_spectrum - baseline_spectrum) / baseline_spectrum
    minus_fractional_response = (minus_spectrum - baseline_spectrum) / baseline_spectrum
    projected_plus, _, _ = whiten_project(
        plus_fractional_response[:, None], nuisance, covariance
    )
    projected_minus, _, _ = whiten_project(
        minus_fractional_response[:, None], nuisance, covariance
    )
    projected_distance = projected_plus[:, 0] - projected_minus[:, 0]
    return {
        "epsilon_largest_common_nonnegative_shift": epsilon,
        "plus_min_weight": float(plus.min()),
        "minus_min_weight": float(minus.min()),
        "plus_weights": plus.tolist(),
        "minus_weights": minus.tolist(),
        "redistribution_mode": mode.tolist(),
        "max_marginal_difference": marginal_delta,
        "marginals_preserved_to_1e-12": bool(max(marginal_delta.values()) <= MARGINAL_TOLERANCE),
        "whitened_projected_spectral_distance": float(np.linalg.norm(projected_distance)),
    }


def evaluate_spectra(spectra: dict[tuple[float, float], object]) -> dict[str, object]:
    wave, binned = bin_grid(spectra)
    fluxes = spectral_matrix(binned)
    baseline_weights = np.full((4, 4), 1.0 / 16.0, dtype=float)
    baseline_spectrum = fluxes @ baseline_weights.reshape(-1)
    if np.any(~np.isfinite(baseline_spectrum)) or np.any(baseline_spectrum <= 0):
        raise InputError("uniform baseline spectrum is nonfinite or nonpositive in the common bins")

    modes = redistribution_basis()
    responses = np.column_stack(
        [
            (fluxes @ mode.reshape(-1)) / baseline_spectrum
            for mode in modes
        ]
    )
    nuisance = nuisance_design(wave)
    noise_results = {}
    mode_pairs = {}
    for snr in SNRS_PER_BIN:
        covariance = fractional_covariance(wave, snr)
        projected, _, _ = whiten_project(responses, nuisance, covariance)
        _, singular_values, right_vectors_t = np.linalg.svd(projected, full_matrices=False)
        key = f"snr_{int(snr)}"
        noise_results[key] = {
            "snr_per_10_angstrom_bin": snr,
            "nuisance_templates": ["constant", "centered_scaled_wavelength", "centered_scaled_wavelength_squared"],
            "singular_values": singular_values.tolist(),
        }
        strongest_mode = np.tensordot(right_vectors_t[0], modes, axes=(0, 0))
        weakest_mode = np.tensordot(right_vectors_t[-1], modes, axes=(0, 0))
        mode_pairs[key] = {
            "strongest": paired_mode_metrics(
                fluxes,
                baseline_spectrum,
                baseline_weights,
                strongest_mode,
                covariance,
                nuisance,
            ),
            "weakest": paired_mode_metrics(
                fluxes,
                baseline_spectrum,
                baseline_weights,
                weakest_mode,
                covariance,
                nuisance,
            ),
        }

    snr_50 = mode_pairs["snr_50"]
    strongest_distance = snr_50["strongest"]["whitened_projected_spectral_distance"]
    weakest_distance = snr_50["weakest"]["whitened_projected_spectral_distance"]
    mixed_sensitivity = (
        strongest_distance > MIXED_SENSITIVITY_STRONG_DISTANCE
        and weakest_distance < MIXED_SENSITIVITY_WEAK_DISTANCE
    )
    return {
        "common_grid": {
            "wavelength_interval_angstrom": [WAVE_START_A, WAVE_END_A],
            "bin_width_angstrom": BIN_WIDTH_A,
            "n_bins": int(wave.size),
            "bin_centers_angstrom": wave.tolist(),
            "native_line_spread_function_retained_before_binning": True,
        },
        "redistribution_basis": {
            "shape": list(modes.shape),
            "dimension": int(modes.shape[0]),
            "construction": "outer products of two 4-vector Helmert zero-sum bases; Frobenius orthonormal",
            "baseline_formed_mass_weights": baseline_weights.tolist(),
        },
        "noise_cases": noise_results,
        "strongest_weakest_pairs": mode_pairs,
        "snr_50_mixed_sensitivity_case": {
            "strongest_distance_gate": MIXED_SENSITIVITY_STRONG_DISTANCE,
            "weakest_distance_gate": MIXED_SENSITIVITY_WEAK_DISTANCE,
            "strongest_distance": strongest_distance,
            "weakest_distance": weakest_distance,
            "passed": bool(mixed_sensitivity),
            "scope": "declared model diagnostic only; no recovery probability or telescope interpretation",
        },
    }


def evaluate_archive(archive_path: Path) -> dict[str, object]:
    spectra, selected = read_grid_from_archive(archive_path)
    result = evaluate_spectra(spectra)
    input_files = []
    for node in expected_nodes():
        ref = selected[node]
        input_files.append(
            {
                "age_gyr": ref.age_gyr,
                "metallicity_mh_dex": ref.metallicity_mh_dex,
                "archive_member": ref.archive_name,
                "sha256": spectra[node].sha256,
            }
        )
    return {
        "schema": "asap-smiles-redistribution/1",
        "mode": "sMILES model calculation",
        "scope": "P-0014 model diagnostic; no empirical population or telescope claim",
        "dataset": PAIRING.DATASET,
        "archive": str(archive_path.resolve()),
        "archive_sha256": archive_sha256(archive_path),
        "selection": {
            "imf": "Universal Kroupa",
            "alpha_fe_dex": 0.0,
            "ages_gyr": list(AGES_GYR),
            "metallicity_mh_dex": list(METALLICITIES_MH_DEX),
            "metallicity_coordinate": "[M/H]_SSP, not [Fe/H]",
            "input_files": input_files,
        },
        **result,
    }


def synthetic_flux(wave: np.ndarray, age: float, metallicity: float) -> np.ndarray:
    """Invented positive spectra with several non-continuum redistribution modes."""
    age_scaled = (age - 5.0) / 4.0
    metal_scaled = (metallicity + 0.2) / 0.5
    continuum_x = (wave - 5400.0) / 1400.0
    line_a = np.exp(-0.5 * ((wave - 4861.0) / 12.0) ** 2)
    line_b = np.exp(-0.5 * ((wave - 5170.0) / 18.0) ** 2)
    line_c = np.exp(-0.5 * ((wave - 5890.0) / 25.0) ** 2)
    return (
        1.0
        + 0.02 * continuum_x
        + 0.01 * continuum_x**2
        + 0.035 * age_scaled * line_a
        + 0.028 * metal_scaled * line_b
        + 0.06 * age_scaled * metal_scaled * line_c
    )


def add_tar_file(archive: tarfile.TarFile, name: str, raw: bytes) -> None:
    info = tarfile.TarInfo(name)
    info.size = len(raw)
    archive.addfile(info, io.BytesIO(raw))


def synthetic_member_name(age: float, metallicity: float) -> str:
    ztoken = f"Zm{abs(metallicity):.2f}" if metallicity < 0 else f"Zp{metallicity:.2f}"
    return (
        f"./{PAIRING.IMF_PATH}/{PAIRING.ALPHA_PATH}/"
        f"Mku1.30{ztoken}T{age:07.4f}_iTp0.00_ACFep00_aFep00.fits"
    )


def run_self_test() -> dict[str, object]:
    checks = 0

    def check(condition: bool, label: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(f"synthetic check failed: {label}")

    modes = redistribution_basis()
    check(modes.shape == (9, 4, 4), "nine 4-by-4 redistribution modes")
    flattened = modes.reshape(9, -1)
    check(np.allclose(flattened @ flattened.T, np.eye(9), rtol=0.0, atol=1e-14), "Frobenius orthonormal modes")
    check(np.max(np.abs(modes.sum(axis=1))) < 1e-14, "zero age-marginal shift")
    check(np.max(np.abs(modes.sum(axis=2))) < 1e-14, "zero metallicity-marginal shift")

    wave = np.arange(4000.5, 6800.0, 1.0, dtype=float)
    fixture_buffer = io.BytesIO()
    with tarfile.open(fileobj=fixture_buffer, mode="w:gz") as fixture:
        for age, metallicity in expected_nodes():
            flux = synthetic_flux(wave, age, metallicity)
            raw = PAIRING.make_synthetic_fits(wave, flux)
            add_tar_file(fixture, synthetic_member_name(age, metallicity), raw)
            add_tar_file(fixture, f"./{PAIRING.IMF_PATH}/{PAIRING.ALPHA_PATH}/._{Path(synthetic_member_name(age, metallicity)).name}", b"metadata only")
    fixture_buffer.seek(0)
    with tarfile.open(fileobj=fixture_buffer, mode="r:gz") as fixture:
        fixture_members = fixture.getmembers()
        spectra, selected = read_grid_from_tar(fixture)
    check(len(spectra) == 16 and len(selected) == 16, "select all sixteen synthetic exact nodes")
    check(
        {node for node in spectra} == set(expected_nodes()),
        "synthetic grid coordinates",
    )
    check(
        len({spectrum.sha256 for spectrum in spectra.values()}) == 16,
        "selected member hashes are reported independently",
    )
    omitted_member = next(
        member
        for member in fixture_members
        if member.isfile()
        and not PurePosixPath(PAIRING.canonical_member_name(member.name)).name.startswith("._")
        and PAIRING.parse_model_name(member.name) == (9.0, 0.26)
    )
    missing_blocker = False
    try:
        select_grid([member for member in fixture_members if member is not omitted_member])
    except InputError:
        missing_blocker = True
    check(missing_blocker, "missing exact grid node is a blocker")

    result = evaluate_spectra(spectra)
    check(result["common_grid"]["n_bins"] == 280, "280 overlap-averaged 10-Angstrom bins")
    check(result["redistribution_basis"]["dimension"] == 9, "nine-dimensional projected operator")
    check(set(result["noise_cases"]) == {"snr_20", "snr_50", "snr_100"}, "three frozen S/N cases")
    check(all(len(case["singular_values"]) == 9 for case in result["noise_cases"].values()), "all nine singular values per noise case")
    for pairs in result["strongest_weakest_pairs"].values():
        for role in ("strongest", "weakest"):
            pair = pairs[role]
            check(pair["marginals_preserved_to_1e-12"], f"{role} pair preserves both marginals")
            check(pair["plus_min_weight"] >= -1e-14 and pair["minus_min_weight"] >= -1e-14, f"{role} pair remains nonnegative")
            check(pair["whitened_projected_spectral_distance"] >= 0, f"{role} pair has a nonnegative distance")

    return {
        "schema": "asap-smiles-redistribution/1",
        "mode": "synthetic self-test only",
        "scope": "invented spectra and in-memory FITS/tar fixture; no downloaded model spectra opened",
        "checks_passed": checks,
        "synthetic_summary": {
            "n_bins": result["common_grid"]["n_bins"],
            "basis_dimension": result["redistribution_basis"]["dimension"],
            "noise_cases": list(result["noise_cases"]),
        },
    }


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--archive", type=Path, help="documented sMILES SSP tar archive")
    group.add_argument("--self-test", action="store_true", help="run synthetic FITS/tar checks only")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    try:
        result = run_self_test() if args.self_test else evaluate_archive(args.archive)
    except (InputError, AssertionError, OSError, ValueError, np.linalg.LinAlgError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
