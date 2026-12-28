#!/usr/bin/env python3
"""P-0019 model-family transfer check for sMILES redistribution modes.

`--metadata-only` validates pinned input identities and grid axes without
opening SSP flux values. `--self-test` uses synthetic in-memory spectra only.
The model calculation requires the explicit `--score` option.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import sys
import tarfile
from pathlib import Path
from typing import Sequence

import h5py
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SMILES_ARCHIVE = ROOT / ".git" / "asap-session-inputs" / "smiles.tar.gz"
DEFAULT_ALPHA_MC_FILE = ROOT / ".git" / "asap-session-inputs" / "amist_c3k_hr_krou_afe.h5"
EXPECTED_ALPHA_MC_MD5 = "9498110ad91f35f5ce58ec21c40b4e59"
EXPECTED_ALPHA_MC_SHA256 = "f6af03d813569f5982891d969f030d9345278a60de907b90b2a910d56af32a16"
ZENODO_DOI = "10.5281/zenodo.22937956"
ZENODO_LICENSE = "CC BY 4.0"
ALPHA_MC_ZSUN = 0.0185
SMILES_ZSUN = 0.0198
ALPHA_MC_LOG_AGE_YR = (9.0, 9.5, 9.8, 9.95)
ALPHA_MC_FEH_DEX = (-0.75, -0.25, 0.0, 0.25)
ALPHA_MC_ALPHA_FE = 0.0
COMMON_GRID_START_A = 3950.0
COMMON_GRID_END_A = 6850.0
COMMON_GRID_STEP_A = 1.0
TARGET_FWHM_A = 5.0
SNR_PER_BIN = 50.0
EXPECTED_SMI_METALLICITIES = (-0.66, -0.35, 0.15, 0.26)
EXPECTED_RELATIVE_METAL_DELTAS = (-0.09, 0.10, -0.15, -0.01)


class InputError(RuntimeError):
    """Raised when input files cannot satisfy frozen P-0019 metadata."""


def load_redistribution_module():
    module_path = Path(__file__).with_name("smiles-redistribution.py")
    spec = importlib.util.spec_from_file_location("asap_smiles_redistribution", module_path)
    if spec is None or spec.loader is None:
        raise InputError(f"cannot load shared P-0014 helpers from {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P14 = load_redistribution_module()
PAIRING = P14.PAIRING


def md5_file(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def decode_attr(value: object) -> object:
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.ndarray):
        return [decode_attr(item) for item in value.tolist()]
    if isinstance(value, np.generic):
        return value.item()
    return value


def hdf5_metadata(path: Path, *, verify_hashes: bool = True) -> dict[str, object]:
    """Read axes, attributes, and shapes only; never index `ssp_flux` values."""
    if not path.is_file():
        raise InputError(f"alpha-MC file does not exist: {path}")
    if path.stat().st_size < 1_000_000:
        raise InputError(f"alpha-MC file appears incomplete: {path.stat().st_size} bytes")
    file_md5 = md5_file(path)
    file_sha256 = sha256_file(path)
    if verify_hashes and file_md5 != EXPECTED_ALPHA_MC_MD5:
        raise InputError(
            f"alpha-MC MD5 mismatch: expected {EXPECTED_ALPHA_MC_MD5}, found {file_md5}"
        )
    if verify_hashes and file_sha256 != EXPECTED_ALPHA_MC_SHA256:
        raise InputError(
            f"alpha-MC SHA256 mismatch: expected {EXPECTED_ALPHA_MC_SHA256}, found {file_sha256}"
        )

    with h5py.File(path, "r") as handle:
        required = ("ssp_afe", "ssp_lgmet", "ssp_lg_age_gyr", "ssp_wave", "ssp_flux")
        missing = [name for name in required if name not in handle]
        if missing:
            raise InputError(f"alpha-MC HDF5 is missing datasets: {', '.join(missing)}")
        axes = {
            "ssp_afe": np.asarray(handle["ssp_afe"][...], dtype=float),
            "ssp_lgmet": np.asarray(handle["ssp_lgmet"][...], dtype=float),
            "ssp_lg_age_gyr": np.asarray(handle["ssp_lg_age_gyr"][...], dtype=float),
            "ssp_wave": np.asarray(handle["ssp_wave"][...], dtype=float),
        }
        flux_shape = tuple(int(value) for value in handle["ssp_flux"].shape)
        flux_dtype = str(handle["ssp_flux"].dtype)
        if len(flux_shape) != 4:
            raise InputError(f"expected 4-D ssp_flux, found shape {flux_shape}")
        expected_shape = (
            axes["ssp_afe"].size,
            axes["ssp_lgmet"].size,
            axes["ssp_lg_age_gyr"].size,
            axes["ssp_wave"].size,
        )
        if flux_shape != expected_shape:
            raise InputError(f"ssp_flux shape {flux_shape} does not match axes {expected_shape}")
        root_attrs = {str(key): decode_attr(value) for key, value in handle.attrs.items()}
        dataset_attrs = {
            name: {str(key): decode_attr(value) for key, value in handle[name].attrs.items()}
            for name in required
        }

    axis_order = str(root_attrs.get("flux_axis_order", ""))
    if axis_order.replace(" ", "") != "(afe,met,age,wave)":
        raise InputError(f"unexpected alpha-MC flux axis order: {axis_order!r}")
    if "MIST v2.5" not in str(root_attrs.get("isoc_type", "")):
        raise InputError("alpha-MC file does not identify MIST v2.5 isochrones")
    if "C3K v2.3" not in str(root_attrs.get("spec_library", "")):
        raise InputError("alpha-MC file does not identify C3K v2.3 spectra")
    if "L_sun Hz^-1 M_sun^-1" not in str(root_attrs.get("units_flux", "")):
        raise InputError("alpha-MC flux units do not match luminosity per formed solar mass")
    try:
        fsps_metadata = json.loads(str(root_attrs["fsps_kwargs_json"]))
    except (KeyError, json.JSONDecodeError, TypeError) as exc:
        raise InputError("alpha-MC file has no parseable FSPS model metadata") from exc
    if fsps_metadata.get("imf_name") != "Kroupa":
        raise InputError(f"unexpected alpha-MC IMF: {fsps_metadata.get('imf_name')!r}")
    if not math.isclose(
        float(fsps_metadata.get("zsun_reference", float("nan"))),
        ALPHA_MC_ZSUN,
        rel_tol=0.0,
        abs_tol=1e-12,
    ):
        raise InputError("alpha-MC solar metallicity metadata disagrees with P-0019")

    for name, axis in axes.items():
        if axis.ndim != 1 or axis.size == 0 or np.any(~np.isfinite(axis)):
            raise InputError(f"invalid alpha-MC axis {name}")
    if np.any(np.diff(axes["ssp_wave"]) <= 0.0):
        raise InputError("alpha-MC wavelength axis is not strictly increasing")

    alpha_index = closest_axis_index(axes["ssp_afe"], ALPHA_MC_ALPHA_FE, "[alpha/Fe]")
    logz = axes["ssp_lgmet"]
    feh = logz - math.log10(ALPHA_MC_ZSUN)
    met_indices = [closest_axis_index(feh, target, "[Fe/H]") for target in ALPHA_MC_FEH_DEX]
    log_age_gyr_target = np.asarray(ALPHA_MC_LOG_AGE_YR, dtype=float) - 9.0
    age_axis = axes["ssp_lg_age_gyr"]
    age_indices = [closest_axis_index(age_axis, target, "log10(age/Gyr)") for target in log_age_gyr_target]
    selected_feh = feh[met_indices]
    selected_log_age_yr = age_axis[age_indices] + 9.0
    if not np.allclose(selected_feh, ALPHA_MC_FEH_DEX, rtol=0.0, atol=1e-8):
        raise InputError(f"alpha-MC [Fe/H] nodes do not match frozen P-0019: {selected_feh.tolist()}")
    if not np.allclose(selected_log_age_yr, ALPHA_MC_LOG_AGE_YR, rtol=0.0, atol=1e-8):
        raise InputError(
            f"alpha-MC age nodes do not match frozen P-0019: {selected_log_age_yr.tolist()}"
        )
    if abs(float(axes["ssp_afe"][alpha_index]) - ALPHA_MC_ALPHA_FE) > 1e-12:
        raise InputError("alpha-MC zero-alpha selection failed")

    # Keep the actual axis values in this metadata result; no spectral flux data
    # has been read. The published `ssp_resolution` indicates a sampling floor,
    # so P-0019's R=3000 LSF remains an explicit approximation.
    resolution_metadata = {}
    with h5py.File(path, "r") as handle:
        if "ssp_resolution" in handle:
            dataset = handle["ssp_resolution"]
            resolution_metadata = {
                "shape": list(dataset.shape),
                "dtype": str(dataset.dtype),
                "attributes": {str(key): decode_attr(value) for key, value in dataset.attrs.items()},
            }
        elif "ssp_resolution" in handle.attrs:
            resolution_metadata = {"attribute": decode_attr(handle.attrs["ssp_resolution"])}

    axis_summary = {
        "ssp_afe": axes["ssp_afe"].tolist(),
        "ssp_lgmet": {
            "n": int(axes["ssp_lgmet"].size),
            "minimum": float(np.min(axes["ssp_lgmet"])),
            "maximum": float(np.max(axes["ssp_lgmet"])),
            "selected": axes["ssp_lgmet"][met_indices].tolist(),
        },
        "ssp_lg_age_gyr": {
            "n": int(age_axis.size),
            "minimum": float(np.min(age_axis)),
            "maximum": float(np.max(age_axis)),
            "selected": age_axis[age_indices].tolist(),
        },
        "ssp_wave": {
            "n": int(axes["ssp_wave"].size),
            "minimum_angstrom": float(axes["ssp_wave"][0]),
            "maximum_angstrom": float(axes["ssp_wave"][-1]),
        },
    }
    return {
        "file": str(path.resolve()),
        "size_bytes": path.stat().st_size,
        "declared_md5": EXPECTED_ALPHA_MC_MD5,
        "md5": file_md5,
        "declared_sha256": EXPECTED_ALPHA_MC_SHA256,
        "sha256": file_sha256,
        "zenodo_doi": ZENODO_DOI,
        "license": ZENODO_LICENSE,
        "model": "alpha-MC, MIST v2.5 + C3K v2.3, Kroupa IMF",
        "ssp_flux_values_opened": False,
        "flux_shape": list(flux_shape),
        "flux_dtype": flux_dtype,
        "axis_order": axis_order,
        "root_attributes": root_attrs,
        "dataset_attributes": dataset_attrs,
        "axes": axis_summary,
        "resolution_metadata": resolution_metadata,
        "selected_indices": {
            "alpha_zero_index": alpha_index,
            "metallicity_indices_in_frozen_order": met_indices,
            "age_indices_in_frozen_order": age_indices,
        },
        "selected_feh_dex": selected_feh.tolist(),
        "selected_log_age_yr": selected_log_age_yr.tolist(),
        "conversion": "[Fe/H] = ssp_lgmet - log10(0.0185) at [alpha/Fe]=0",
    }


def closest_axis_index(axis: np.ndarray, target: float, label: str) -> int:
    distances = np.abs(axis - target)
    index = int(np.argmin(distances))
    if distances[index] > 1e-8:
        raise InputError(f"no exact alpha-MC {label} node for {target:g}")
    return index


def archive_metadata(path: Path) -> dict[str, object]:
    if not path.is_file():
        raise InputError(f"sMILES archive does not exist: {path}")
    try:
        with tarfile.open(path, mode="r:*") as archive:
            selected = P14.select_grid(archive.getmembers())
    except (OSError, tarfile.TarError) as exc:
        raise InputError(f"could not read sMILES archive metadata: {exc}") from exc
    nodes = []
    for node in P14.expected_nodes():
        ref = selected[node]
        member = ref.member
        nodes.append({
            "age_gyr": float(ref.age_gyr),
            "metallicity_mh_dex": float(ref.metallicity_mh_dex),
            "member": ref.archive_name,
            "member_size_bytes": None if member is None else int(member.size),
            "flux_bytes_opened": False,
        })
    return {
        "file": str(path.resolve()),
        "size_bytes": path.stat().st_size,
        "sha256": P14.archive_sha256(path),
        "dataset_doi": PAIRING.DATASET["dataset_doi"],
        "license": PAIRING.DATASET["license"],
        "selection": {
            "imf": "Universal Kroupa",
            "alpha_fe_dex": 0.0,
            "ages_gyr": list(P14.AGES_GYR),
            "metallicities_mh_dex": list(P14.METALLICITIES_MH_DEX),
            "nodes": nodes,
        },
    }


def run_metadata_only(smiles_path: Path, alpha_path: Path) -> dict[str, object]:
    return {
        "schema": "asap-smiles-alpha-mc-transfer/1",
        "mode": "metadata-only; no model flux evaluated",
        "scope": "input identity and grid verification for frozen P-0019",
        "sMILES": archive_metadata(smiles_path),
        "alpha_mc": hdf5_metadata(alpha_path),
        "frozen_grid_pairing": grid_pair_metadata(),
    }


def grid_pair_metadata() -> dict[str, object]:
    pairs = []
    for smiles_mh, alpha_feh, delta in zip(
        EXPECTED_SMI_METALLICITIES,
        ALPHA_MC_FEH_DEX,
        EXPECTED_RELATIVE_METAL_DELTAS,
    ):
        if abs((alpha_feh - smiles_mh) - delta) > 1e-12:
            raise InputError("frozen relative-metallicity deltas are internally inconsistent")
        z_smiles = SMILES_ZSUN * 10.0**smiles_mh
        z_alpha = ALPHA_MC_ZSUN * 10.0**alpha_feh
        pairs.append({
            "smiles_mh_dex": smiles_mh,
            "alpha_mc_feh_dex": alpha_feh,
            "relative_delta_alpha_minus_smiles_dex": delta,
            "smiles_absolute_Z": z_smiles,
            "alpha_mc_absolute_Z": z_alpha,
            "absolute_Z_difference_alpha_minus_smiles": z_alpha - z_smiles,
        })
    return {
        "alpha_mc_log_age_years": list(ALPHA_MC_LOG_AGE_YR),
        "alpha_mc_feh_dex": list(ALPHA_MC_FEH_DEX),
        "alpha_fe_dex": ALPHA_MC_ALPHA_FE,
        "solar_Z": {"sMILES": SMILES_ZSUN, "alpha_MC": ALPHA_MC_ZSUN},
        "metallicity_pairs": pairs,
    }


def air_to_vacuum_angstrom(wave_air: np.ndarray) -> np.ndarray:
    """Convert optical air wavelengths with the standard Edlen refractive index."""
    wave_air = np.asarray(wave_air, dtype=float)
    if wave_air.ndim != 1 or np.any(~np.isfinite(wave_air)) or np.any(wave_air <= 0.0):
        raise InputError("air wavelengths must be a finite positive vector")
    sigma = 1.0e4 / wave_air  # inverse microns
    sigma2 = sigma**2
    refractive_index = 1.0 + 1.0e-8 * (
        8342.13
        + 2406030.0 / (130.0 - sigma2)
        + 15997.0 / (38.9 - sigma2)
    )
    return wave_air * refractive_index


def gaussian_smooth_variable(flux: np.ndarray, sigma_angstrom: np.ndarray) -> np.ndarray:
    """Discrete Gaussian convolution with a wavelength-dependent sigma."""
    flux = np.asarray(flux, dtype=float)
    sigma_angstrom = np.asarray(sigma_angstrom, dtype=float)
    if flux.ndim != 1 or sigma_angstrom.shape != flux.shape:
        raise InputError("Gaussian smoothing requires aligned flux and sigma vectors")
    if np.any(~np.isfinite(flux)) or np.any(~np.isfinite(sigma_angstrom)) or np.any(sigma_angstrom <= 0):
        raise InputError("Gaussian smoothing inputs must be finite and sigma positive")
    radius = int(math.ceil(6.0 * float(np.max(sigma_angstrom))))
    offsets = np.arange(-radius, radius + 1, dtype=float)[:, None]
    weights = np.exp(-0.5 * (offsets / sigma_angstrom[None, :]) ** 2)
    padded = np.pad(flux, (radius, radius), mode="reflect")
    result = np.zeros_like(flux)
    for row, offset in enumerate(range(-radius, radius + 1)):
        source = padded[radius + offset : radius + offset + flux.size]
        result += weights[row] * source
    normalization = weights.sum(axis=0)
    if np.any(normalization <= 0) or np.any(~np.isfinite(normalization)):
        raise InputError("invalid Gaussian kernel normalization")
    return result / normalization


def prepare_and_bin(wave: np.ndarray, flux: np.ndarray, library: str) -> tuple[np.ndarray, np.ndarray]:
    """Map one spectrum to vacuum 1-A sampling, common 5-A FWHM, and P-0019 bins."""
    wave = np.asarray(wave, dtype=float)
    flux = np.asarray(flux, dtype=float)
    if wave.ndim != 1 or flux.ndim != 1 or wave.size != flux.size or wave.size < 3:
        raise InputError("spectrum wavelengths and flux must be matching vectors")
    if np.any(~np.isfinite(wave)) or np.any(~np.isfinite(flux)) or np.any(np.diff(wave) <= 0):
        raise InputError("spectrum contains invalid or non-monotone wavelength/flux values")

    if library == "smiles":
        wave_vac = air_to_vacuum_angstrom(wave)
        flambda = flux
    elif library == "alpha_mc":
        wave_vac = wave
        flambda = flux / wave**2
    else:
        raise InputError(f"unknown synthesis family {library!r}")

    common_wave = np.arange(
        COMMON_GRID_START_A,
        COMMON_GRID_END_A + 0.5 * COMMON_GRID_STEP_A,
        COMMON_GRID_STEP_A,
        dtype=float,
    )
    if wave_vac[0] > common_wave[0] or wave_vac[-1] < common_wave[-1]:
        raise InputError(
            f"{library} spectrum does not cover the full common 1-A grid: "
            f"[{wave_vac[0]:.4f},{wave_vac[-1]:.4f}] A"
        )
    interpolated = np.interp(common_wave, wave_vac, flambda)
    if library == "smiles":
        native_fwhm_common = np.full(common_wave.size, 2.5, dtype=float)
    else:
        native_fwhm_common = common_wave / 3000.0
    if np.any(native_fwhm_common >= TARGET_FWHM_A):
        raise InputError("native LSF is broader than or equal to frozen 5-A target")
    extra_fwhm = np.sqrt(TARGET_FWHM_A**2 - native_fwhm_common**2)
    sigma = extra_fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    smoothed = gaussian_smooth_variable(interpolated, sigma)
    centers, binned = PAIRING.overlap_bin_average(
        common_wave,
        smoothed,
        start=P14.WAVE_START_A,
        end=P14.WAVE_END_A,
        bin_width=P14.BIN_WIDTH_A,
    )
    if centers.size != 280:
        raise InputError(f"expected 280 full 10-Angstrom bins, found {centers.size}")
    return centers, binned


def bin_smiles(spectra: dict[tuple[float, float], object]) -> tuple[np.ndarray, dict[tuple[float, float], np.ndarray]]:
    binned = {}
    centers = None
    for node in P14.expected_nodes():
        candidate, flux = prepare_and_bin(
            spectra[node].wave_angstrom,
            spectra[node].flux_per_formed_mass,
            "smiles",
        )
        if centers is None:
            centers = candidate
        elif not np.allclose(candidate, centers, rtol=0.0, atol=1e-12):
            raise InputError("sMILES matched-resolution wavelength bins are inconsistent")
        binned[node] = flux
    if centers is None:
        raise InputError("no sMILES spectra were prepared")
    return centers, binned


def read_alpha_flux_grid(path: Path, meta: dict[str, object]) -> tuple[np.ndarray, dict[tuple[float, float], np.ndarray]]:
    indices = meta["selected_indices"]
    assert isinstance(indices, dict)
    alpha_index = int(indices["alpha_zero_index"])
    met_indices = [int(value) for value in indices["metallicity_indices_in_frozen_order"]]
    age_indices = [int(value) for value in indices["age_indices_in_frozen_order"]]
    with h5py.File(path, "r") as handle:
        wave = np.asarray(handle["ssp_wave"][...], dtype=float)
        flux_dataset = handle["ssp_flux"]
        result: dict[tuple[float, float], np.ndarray] = {}
        for age, age_index in zip(P14.AGES_GYR, age_indices):
            for metal, met_index in zip(P14.METALLICITIES_MH_DEX, met_indices):
                # Dataset axis order is frozen and verified from metadata:
                # (alpha, metallicity, age, wavelength).
                flux = np.asarray(flux_dataset[alpha_index, met_index, age_index, :], dtype=float)
                result[(age, metal)] = flux
    return wave, result


def bin_alpha_mc(
    wave: np.ndarray,
    spectra: dict[tuple[float, float], np.ndarray],
) -> tuple[np.ndarray, dict[tuple[float, float], np.ndarray]]:
    binned = {}
    centers = None
    for node in P14.expected_nodes():
        candidate, flux = prepare_and_bin(wave, spectra[node], "alpha_mc")
        if centers is None:
            centers = candidate
        elif not np.allclose(candidate, centers, rtol=0.0, atol=1e-12):
            raise InputError("alpha-MC matched-resolution wavelength bins are inconsistent")
        binned[node] = flux
    if centers is None:
        raise InputError("no alpha-MC spectra were prepared")
    return centers, binned


def response_operator(flux_matrix: np.ndarray, wave: np.ndarray) -> dict[str, object]:
    baseline_weights = np.full((4, 4), 1.0 / 16.0, dtype=float)
    baseline_spectrum = flux_matrix @ baseline_weights.reshape(-1)
    if np.any(~np.isfinite(baseline_spectrum)) or np.any(baseline_spectrum <= 0.0):
        raise InputError("uniform baseline spectrum is nonfinite or nonpositive")
    modes = P14.redistribution_basis()
    responses = np.column_stack([
        (flux_matrix @ mode.reshape(-1)) / baseline_spectrum for mode in modes
    ])
    covariance = P14.fractional_covariance(wave, SNR_PER_BIN)
    nuisance = P14.nuisance_design(wave)
    projected, _, _ = P14.whiten_project(responses, nuisance, covariance)
    _, singular_values, right_vectors_t = np.linalg.svd(projected, full_matrices=False)
    if singular_values.size != 9 or right_vectors_t.shape != (9, 9):
        raise InputError("expected nine projected redistribution singular modes")
    return {
        "baseline_weights": baseline_weights,
        "baseline_spectrum": baseline_spectrum,
        "modes": modes,
        "covariance": covariance,
        "nuisance": nuisance,
        "singular_values": singular_values,
        "right_vectors_t": right_vectors_t,
        "strongest_mode": np.tensordot(right_vectors_t[0], modes, axes=(0, 0)),
        "weakest_mode": np.tensordot(right_vectors_t[-1], modes, axes=(0, 0)),
    }


def paired_results_for_modes(
    flux_matrix: np.ndarray,
    operator: dict[str, object],
    modes: dict[str, np.ndarray],
) -> dict[str, dict[str, object]]:
    return {
        role: P14.paired_mode_metrics(
            flux_matrix,
            operator["baseline_spectrum"],
            operator["baseline_weights"],
            mode,
            operator["covariance"],
            operator["nuisance"],
        )
        for role, mode in modes.items()
    }


def evaluate_spectra(
    smiles_spectra: dict[tuple[float, float], object],
    alpha_wave: np.ndarray,
    alpha_spectra: dict[tuple[float, float], np.ndarray],
) -> dict[str, object]:
    smiles_wave, smiles_binned = bin_smiles(smiles_spectra)
    alpha_binned_wave, alpha_binned = bin_alpha_mc(alpha_wave, alpha_spectra)
    if not np.allclose(smiles_wave, alpha_binned_wave, rtol=0.0, atol=1e-12):
        raise InputError("model families do not share the frozen 10-Angstrom bins")
    smiles_matrix = P14.spectral_matrix(smiles_binned)
    alpha_matrix = P14.spectral_matrix(alpha_binned)
    smiles_operator = response_operator(smiles_matrix, smiles_wave)
    alpha_operator = response_operator(alpha_matrix, smiles_wave)

    transferred_modes = {
        "strongest": smiles_operator["strongest_mode"],
        "weakest": smiles_operator["weakest_mode"],
    }
    smiles_pairs = paired_results_for_modes(smiles_matrix, smiles_operator, transferred_modes)
    alpha_transferred_pairs = paired_results_for_modes(alpha_matrix, alpha_operator, transferred_modes)
    # Alpha-MC's own mode pair metrics use its separately fitted right modes.
    alpha_own_modes = {
        "strongest": alpha_operator["strongest_mode"],
        "weakest": alpha_operator["weakest_mode"],
    }
    alpha_own_pairs = paired_results_for_modes(alpha_matrix, alpha_operator, alpha_own_modes)
    mode_dot = float(abs(np.sum(smiles_operator["weakest_mode"] * alpha_operator["weakest_mode"])))
    transferred_strong = float(
        alpha_transferred_pairs["strongest"]["whitened_projected_spectral_distance"]
    )
    transferred_weak = float(
        alpha_transferred_pairs["weakest"]["whitened_projected_spectral_distance"]
    )
    return {
        "schema": "asap-smiles-alpha-mc-transfer/1",
        "mode": "model calculation",
        "scope": "P-0019 synthesis-family transfer diagnostic; no empirical recovery claim",
        "common_grid": {
            "vacuum_wavelength_interval_angstrom": [4000.0, 6800.0],
            "prebin_grid_angstrom": [COMMON_GRID_START_A, COMMON_GRID_END_A],
            "prebin_step_angstrom": COMMON_GRID_STEP_A,
            "n_10_angstrom_bins": int(smiles_wave.size),
            "target_fwhm_angstrom": TARGET_FWHM_A,
            "smoothing": "Gaussian native-LSF approximation; additional width in quadrature",
        },
        "noise_and_nuisance": {
            "snr_per_10_angstrom_bin": SNR_PER_BIN,
            "correlated_fractional_sigma": P14.CALIBRATION_SIGMA,
            "correlation_length_angstrom": P14.CALIBRATION_CORRELATION_LENGTH_A,
            "nuisance_templates": ["constant", "centered_scaled_wavelength", "centered_scaled_wavelength_squared"],
        },
        "resolution_approximations": {
            "smiles_native_fwhm_angstrom": 2.5,
            "alpha_mc_native_fwhm": "wavelength / 3000 in the usable optical range",
            "alpha_mc_metadata_note": "ssp_resolution is a two-pixel sampling floor, not a measured LSF",
            "kernel_note": "both native LSFs approximated as Gaussian per frozen P-0019",
            "air_to_vacuum_flux_density": "wavelengths are converted and flux density is linearly interpolated without a Jacobian; this small coordinate-density correction is an approximation",
        },
        "smiles_singular_values": np.asarray(smiles_operator["singular_values"]).tolist(),
        "alpha_mc_singular_values": np.asarray(alpha_operator["singular_values"]).tolist(),
        "sMILES_selected_modes_recomputed_after_resolution_matching": {
            role: np.asarray(mode).tolist() for role, mode in transferred_modes.items()
        },
        "transferred_mode_pairs": {
            "sMILES": smiles_pairs,
            "alpha_mc_fixed_sMILES_modes": alpha_transferred_pairs,
            "alpha_mc_own_modes": alpha_own_pairs,
        },
        "weakest_unit_mode_absolute_dot_product": mode_dot,
        "transfer_gate": {
            "weak_transferred_distance_below_1": transferred_weak < P14.MIXED_SENSITIVITY_WEAK_DISTANCE,
            "strong_transferred_distance_above_3": transferred_strong > P14.MIXED_SENSITIVITY_STRONG_DISTANCE,
            "weak_transferred_distance": transferred_weak,
            "strong_transferred_distance": transferred_strong,
            "passed": bool(
                transferred_weak < P14.MIXED_SENSITIVITY_WEAK_DISTANCE
                and transferred_strong > P14.MIXED_SENSITIVITY_STRONG_DISTANCE
            ),
        },
    }


def run_score(smiles_path: Path, alpha_path: Path) -> dict[str, object]:
    metadata = hdf5_metadata(alpha_path)
    smiles_spectra, selected = P14.read_grid_from_archive(smiles_path)
    alpha_wave, alpha_spectra = read_alpha_flux_grid(alpha_path, metadata)
    scored = evaluate_spectra(smiles_spectra, alpha_wave, alpha_spectra)
    selected_smi = []
    for node in P14.expected_nodes():
        ref = selected[node]
        selected_smi.append({
            "age_gyr": float(ref.age_gyr),
            "metallicity_mh_dex": float(ref.metallicity_mh_dex),
            "member": ref.archive_name,
            "sha256": smiles_spectra[node].sha256,
        })
    return {
        **scored,
        "inputs": {
            "sMILES_archive": archive_metadata(smiles_path),
            "sMILES_selected_members": selected_smi,
            "alpha_mc_metadata": metadata,
            "frozen_grid_pairing": grid_pair_metadata(),
        },
    }


def synthetic_spectrum(wave: np.ndarray, age_index: int, metal_index: int, family: str) -> np.ndarray:
    x = (wave - 5400.0) / 1400.0
    age = (age_index - 1.5) / 1.5
    metal = (metal_index - 1.5) / 1.5
    amp = 1.0 if family == "smiles" else 0.85
    line_a = np.exp(-0.5 * ((wave - 4861.0) / 12.0) ** 2)
    line_b = np.exp(-0.5 * ((wave - 5170.0) / 18.0) ** 2)
    line_c = np.exp(-0.5 * ((wave - 5890.0) / 25.0) ** 2)
    return amp * (
        1.0 + 0.01 * x + 0.004 * x**2 + 0.02 * age * line_a
        + 0.018 * metal * line_b + 0.04 * age * metal * line_c
    )


def run_self_test() -> dict[str, object]:
    checks = 0

    def check(condition: bool, label: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(f"synthetic check failed: {label}")

    air_wave = np.array([4000.0, 5000.0, 6800.0])
    vacuum_wave = air_to_vacuum_angstrom(air_wave)
    check(np.all(vacuum_wave > air_wave), "air-to-vacuum conversion increases optical wavelength")
    check(np.all(np.diff(vacuum_wave) > 0.0), "air-to-vacuum conversion preserves monotonicity")

    common_wave = np.arange(COMMON_GRID_START_A, COMMON_GRID_END_A + 1.0, 1.0)
    constant = np.full(common_wave.size, 2.5)
    sigma = np.full(common_wave.size, 1.7)
    smooth_constant = gaussian_smooth_variable(constant, sigma)
    check(np.allclose(smooth_constant, constant, rtol=0.0, atol=1e-12), "Gaussian matching preserves a flat spectrum")

    native_wave = np.arange(3900.0, 6901.0, 1.0)
    synthetic_alpha_lnu = native_wave**2 * (1.0 + 0.01 * np.sin(native_wave / 60.0))
    centers, bins = prepare_and_bin(native_wave, synthetic_alpha_lnu, "alpha_mc")
    check(centers.size == 280, "alpha-MC synthetic spectrum produces 280 common bins")
    check(np.all(np.isfinite(bins)) and np.all(bins > 0.0), "alpha-MC Lnu to Llambda and smoothing remain positive")

    synthetic_smi = {}
    synthetic_alpha = {}
    for age_index, age in enumerate(P14.AGES_GYR):
        for metal_index, metal in enumerate(P14.METALLICITIES_MH_DEX):
            flux = synthetic_spectrum(native_wave, age_index, metal_index, "smiles")
            synthetic_smi[(age, metal)] = PAIRING.Spectrum(native_wave, flux, f"synthetic-{age_index}-{metal_index}")
            alpha_flux = native_wave**2 * synthetic_spectrum(native_wave, age_index, metal_index, "alpha_mc")
            synthetic_alpha[(age, metal)] = alpha_flux
    synthetic_centers, synthetic_smi_binned = bin_smiles(synthetic_smi)
    synthetic_alpha_centers, synthetic_alpha_binned = bin_alpha_mc(native_wave, synthetic_alpha)
    check(np.allclose(synthetic_centers, synthetic_alpha_centers, rtol=0.0, atol=1e-12), "families share common bins")
    smi_operator = response_operator(P14.spectral_matrix(synthetic_smi_binned), synthetic_centers)
    alpha_operator = response_operator(P14.spectral_matrix(synthetic_alpha_binned), synthetic_centers)
    frozen_modes = {
        "strongest": smi_operator["strongest_mode"],
        "weakest": smi_operator["weakest_mode"],
    }
    smi_pairs = paired_results_for_modes(P14.spectral_matrix(synthetic_smi_binned), smi_operator, frozen_modes)
    alpha_pairs = paired_results_for_modes(P14.spectral_matrix(synthetic_alpha_binned), alpha_operator, frozen_modes)
    check(len(alpha_operator["singular_values"]) == 9, "alpha-MC synthetic operator has nine singular values")
    check(np.allclose(smi_operator["strongest_mode"], frozen_modes["strongest"], atol=0.0), "strong sMILES mode is frozen")
    check(np.allclose(smi_operator["weakest_mode"], frozen_modes["weakest"], atol=0.0), "weak sMILES mode is frozen")
    for role in ("strongest", "weakest"):
        check(
            abs(
                smi_pairs[role]["epsilon_largest_common_nonnegative_shift"]
                - alpha_pairs[role]["epsilon_largest_common_nonnegative_shift"]
            ) < 1e-14,
            f"{role} transferred pair uses unchanged mass perturbation scale",
        )
        check(alpha_pairs[role]["marginals_preserved_to_1e-12"], f"{role} transfer preserves marginals")
    check(0.0 <= abs(np.sum(smi_operator["weakest_mode"] * alpha_operator["weakest_mode"])) <= 1.0 + 1e-12,
          "weakest-mode overlap is a valid absolute unit-mode dot product")

    return {
        "schema": "asap-smiles-alpha-mc-transfer/1",
        "mode": "synthetic self-test only",
        "scope": "invented spectra; no downloaded model fluxes or HDF5 flux values opened",
        "checks_passed": checks,
    }


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--metadata-only", action="store_true", help="validate file/grid metadata without opening model fluxes")
    group.add_argument("--self-test", action="store_true", help="run synthetic checks only")
    group.add_argument("--score", action="store_true", help="evaluate the frozen model transfer calculation")
    parser.add_argument("--smiles-archive", type=Path, default=DEFAULT_SMILES_ARCHIVE)
    parser.add_argument("--alpha-mc-file", type=Path, default=DEFAULT_ALPHA_MC_FILE)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    try:
        if args.self_test:
            result = run_self_test()
        elif args.metadata_only:
            result = run_metadata_only(args.smiles_archive, args.alpha_mc_file)
        else:
            result = run_score(args.smiles_archive, args.alpha_mc_file)
    except (InputError, P14.InputError, AssertionError, OSError, ValueError, np.linalg.LinAlgError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
