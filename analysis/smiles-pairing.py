#!/usr/bin/env python3
"""P-0013 sMILES age–metallicity pairing control.

This program reads exactly four selected SSP FITS members from a documented
sMILES tar archive. It never extracts files into the working directory. The
--self-test mode builds and scores an entirely synthetic in-memory FITS/tar
fixture; it does not open the downloaded archive.

Run the empirical model calculation explicitly with:
    python analysis/smiles-pairing.py --archive PATH_TO_SMILES_TAR_GZ

Run only the synthetic checks with:
    python analysis/smiles-pairing.py --self-test
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import posixpath
import re
import sys
import tarfile
import tempfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Iterable, Sequence

import numpy as np
from astropy.io import fits


DATASET = {
    "title": "sMILES SSPs — Universal Kroupa IMF",
    "dataset_doi": "10.17030/uclan.data.00000388",
    "file_name": "sMILES_SSPs_UniversalKroupa.tar.gz",
    "readme_url": "https://data.lancashire.ac.uk/id/eprint/388/1/ATK_sMILES_SSP_Grid_README_UCLanData.pdf",
    "data_url": "https://data.lancashire.ac.uk/id/eprint/388/",
    "license": "Creative Commons Attribution-Noncommercial 4.0 (CC BY-NC 4.0)",
    "model_reference": "Knowles et al. 2023, MNRAS 523, 3450–3470, doi:10.1093/mnras/stad1647",
}

IMF_PATH = "Universal_Kroupa"
ALPHA_PATH = "aFep00"
TARGET_AGES_GYR = (3.0, 9.0)
TARGET_METALLICITIES_MH_DEX = (-0.45, 0.15)
WAVE_START_A = 4000.0
WAVE_END_A = 6800.0
BIN_WIDTH_A = 10.0
RMS_GATE = 0.005
MODEL_NAME_RE = re.compile(
    r"Z(?P<zsign>[mp])(?P<metal>\d+(?:\.\d+)?)T(?P<age>\d+(?:\.\d+)?)",
    re.IGNORECASE,
)


class InputError(RuntimeError):
    """Raised when input files cannot satisfy the frozen protocol."""


@dataclass(frozen=True)
class ModelRef:
    archive_name: str
    age_gyr: float
    metallicity_mh_dex: float
    member: tarfile.TarInfo | None = None


@dataclass(frozen=True)
class Spectrum:
    wave_angstrom: np.ndarray
    flux_per_formed_mass: np.ndarray
    sha256: str


def close(a: float, b: float, atol: float = 1e-9) -> bool:
    return abs(a - b) <= atol * max(1.0, abs(a), abs(b))


def canonical_member_name(name: str) -> str:
    """Normalize a tar member path without touching its content."""
    name = name.replace("\\", "/")
    normalized = posixpath.normpath(name)
    return normalized[2:] if normalized.startswith("./") else normalized


def parse_model_name(name: str) -> tuple[float, float] | None:
    """Return (age Gyr, total [M/H] dex) from an sMILES filename."""
    match = MODEL_NAME_RE.search(PurePosixPath(name).name)
    if match is None:
        return None
    magnitude = float(match.group("metal"))
    metallicity = -magnitude if match.group("zsign").lower() == "m" else magnitude
    age = float(match.group("age"))
    return age, metallicity


def closest_lower_tie(values: Iterable[float], target: float, axis: str) -> float:
    candidates = sorted(set(float(value) for value in values))
    if not candidates:
        raise InputError(f"no {axis} grid values found in the selected IMF/alpha slice")
    # Tuple ordering implements the protocol's lower-value tie break.
    return min(candidates, key=lambda value: (abs(value - target), value))


def select_models(members: Sequence[tarfile.TarInfo]) -> dict[str, ModelRef]:
    """Select the four exact grid corners from tar metadata only."""
    grid: list[ModelRef] = []
    for member in members:
        if not member.isfile():
            continue
        name = canonical_member_name(member.name)
        parts = PurePosixPath(name).parts
        if any(part.startswith("._") for part in parts):
            continue
        if not name.lower().endswith((".fits", ".fit")):
            continue
        if len(parts) < 3 or parts[0] != IMF_PATH or parts[1] != ALPHA_PATH:
            continue
        parsed = parse_model_name(name)
        if parsed is None:
            continue
        age, metallicity = parsed
        grid.append(ModelRef(name, age, metallicity, member))

    ages = [ref.age_gyr for ref in grid]
    metallicities = [ref.metallicity_mh_dex for ref in grid]
    selected_age_young = closest_lower_tie(ages, TARGET_AGES_GYR[0], "age")
    selected_age_old = closest_lower_tie(ages, TARGET_AGES_GYR[1], "age")
    selected_metal_poor = closest_lower_tie(
        metallicities, TARGET_METALLICITIES_MH_DEX[0], "total metallicity"
    )
    selected_metal_rich = closest_lower_tie(
        metallicities, TARGET_METALLICITIES_MH_DEX[1], "total metallicity"
    )

    wanted = {
        "young_rich": (selected_age_young, selected_metal_rich),
        "old_poor": (selected_age_old, selected_metal_poor),
        "young_poor": (selected_age_young, selected_metal_poor),
        "old_rich": (selected_age_old, selected_metal_rich),
    }
    result: dict[str, ModelRef] = {}
    for role, pair in wanted.items():
        matches = [
            ref
            for ref in grid
            if close(ref.age_gyr, pair[0]) and close(ref.metallicity_mh_dex, pair[1])
        ]
        if len(matches) != 1:
            raise InputError(
                f"expected one {role} file at age={pair[0]:g} Gyr, "
                f"[M/H]={pair[1]:g}; found {len(matches)}"
            )
        result[role] = matches[0]
    return result


def _column_name_lookup(data: np.ndarray) -> dict[str, str]:
    names = getattr(getattr(data, "dtype", None), "names", None) or ()
    return {re.sub(r"[^a-z0-9]", "", name.lower()): name for name in names}


def _wavelength_unit_scale(header: fits.Header, crval: float) -> float:
    unit = str(header.get("CUNIT1", "")).strip().lower().replace("å", "angstrom")
    if unit in {"angstrom", "angstroms", "ang", "a", "aa"}:
        return 1.0
    if unit in {"nm", "nanometer", "nanometers", "nanometre", "nanometres"}:
        return 10.0
    # The published release documents 3540.5–7409.6 Angstrom. Its FITS
    # primary headers commonly omit CUNIT1, so infer only this clear case.
    if 2000.0 <= abs(crval) <= 20000.0:
        return 1.0
    if 100.0 <= abs(crval) < 2000.0:
        return 10.0
    raise InputError(f"cannot infer wavelength units from CUNIT1={unit!r}, CRVAL1={crval}")


def read_spectrum_bytes(raw: bytes) -> Spectrum:
    """Read one selected FITS spectrum from bytes and hash its exact bytes."""
    digest = hashlib.sha256(raw).hexdigest()
    with fits.open(io.BytesIO(raw), memmap=False) as hdus:
        for hdu in hdus:
            data = hdu.data
            if data is None:
                continue
            columns = _column_name_lookup(data)
            if columns:
                wave_key = next(
                    (columns[key] for key in ("wavelength", "wave", "lambda", "lam") if key in columns),
                    None,
                )
                flux_key = next(
                    (columns[key] for key in ("flux", "spectrum", "spec", "flambda") if key in columns),
                    None,
                )
                if wave_key is not None and flux_key is not None:
                    wave = np.asarray(data[wave_key], dtype=float).squeeze()
                    flux = np.asarray(data[flux_key], dtype=float).squeeze()
                    if wave.ndim != 1 or flux.ndim != 1 or wave.size != flux.size:
                        raise InputError("FITS wavelength/flux table columns must be matching vectors")
                    unit_scale = _wavelength_unit_scale(hdu.header, float(wave[0]))
                    wave = wave * unit_scale
                    return _validated_spectrum(wave, flux, digest)

            flux = np.asarray(data, dtype=float).squeeze()
            if flux.ndim != 1:
                continue
            header = hdu.header
            try:
                crval = float(header["CRVAL1"])
                cdelt = float(header.get("CDELT1", header.get("CD1_1")))
            except (KeyError, TypeError, ValueError):
                continue
            crpix = float(header.get("CRPIX1", 1.0))
            scale = _wavelength_unit_scale(header, crval)
            pixel = np.arange(flux.size, dtype=float) + 1.0
            wave = (crval + (pixel - crpix) * cdelt) * scale
            return _validated_spectrum(wave, flux, digest)
    raise InputError("no supported one-dimensional spectrum and wavelength solution in FITS member")


def _validated_spectrum(wave: np.ndarray, flux: np.ndarray, digest: str) -> Spectrum:
    if wave.ndim != 1 or flux.ndim != 1 or wave.size != flux.size or wave.size < 3:
        raise InputError("spectrum wavelength and flux must be matching one-dimensional arrays")
    if not np.all(np.isfinite(wave)) or not np.all(np.isfinite(flux)):
        raise InputError("spectrum contains nonfinite wavelengths or fluxes")
    if not np.all(np.diff(wave) > 0):
        raise InputError("spectrum wavelengths must be strictly increasing")
    return Spectrum(wave, flux, digest)


def read_selected_from_archive(
    archive_path: Path,
) -> tuple[dict[str, Spectrum], dict[str, ModelRef]]:
    """Read selected members without extracting any files to disk."""
    try:
        with tarfile.open(archive_path, mode="r:*") as archive:
            selected = select_models(archive.getmembers())
            spectra: dict[str, Spectrum] = {}
            for role, ref in selected.items():
                assert ref.member is not None
                stream = archive.extractfile(ref.member)
                if stream is None:
                    raise InputError(f"cannot read selected member {ref.archive_name}")
                raw = stream.read()
                spectra[role] = read_spectrum_bytes(raw)
            return spectra, selected
    except (OSError, tarfile.TarError) as exc:
        raise InputError(f"could not read sMILES archive {archive_path}: {exc}") from exc


def assert_wavelength_alignment(spectra: dict[str, Spectrum]) -> np.ndarray:
    roles = tuple(spectra)
    reference = spectra[roles[0]].wave_angstrom
    for role in roles[1:]:
        current = spectra[role].wave_angstrom
        if current.shape != reference.shape or not np.allclose(
            current, reference, rtol=0.0, atol=1e-8
        ):
            raise InputError(f"wavelength grid for {role} does not align with {roles[0]}")
    return reference


def mix_equal_formed_mass(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """Mix two luminosity-per-formed-mass spectra at equal formed mass."""
    if first.shape != second.shape:
        raise InputError("cannot mix spectra with different shapes")
    return 0.5 * (first + second)


def fractional_difference(
    wave_angstrom: np.ndarray,
    mixture_1: np.ndarray,
    mixture_2: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    if wave_angstrom.shape != mixture_1.shape or mixture_1.shape != mixture_2.shape:
        raise InputError("fractional-difference inputs must be aligned vectors")
    valid = (
        (wave_angstrom >= WAVE_START_A)
        & (wave_angstrom <= WAVE_END_A)
        & np.isfinite(mixture_1)
        & np.isfinite(mixture_2)
        & (mixture_1 > 0)
        & (mixture_2 > 0)
    )
    denominator = 0.5 * (mixture_1[valid] + mixture_2[valid])
    fraction = (mixture_1[valid] - mixture_2[valid]) / denominator
    return wave_angstrom[valid], fraction


def project_smooth_nuisance(wave_angstrom: np.ndarray, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Unweighted least-squares projection onto 1, x, and x²."""
    if wave_angstrom.shape != values.shape or values.ndim != 1 or values.size < 3:
        raise InputError("projection requires at least three aligned samples")
    center = 0.5 * (float(wave_angstrom.min()) + float(wave_angstrom.max()))
    half_range = 0.5 * (float(wave_angstrom.max()) - float(wave_angstrom.min()))
    if half_range <= 0:
        raise InputError("wavelength range must be positive")
    scaled = (wave_angstrom - center) / half_range
    design = np.column_stack((np.ones(values.size), scaled, scaled**2))
    coefficients, _, rank, _ = np.linalg.lstsq(design, values, rcond=None)
    if rank != 3:
        raise InputError("smooth-nuisance polynomial design is rank deficient")
    residual = values - design @ coefficients
    return residual, coefficients


def contrast_metrics(wave_angstrom: np.ndarray, fraction: np.ndarray) -> dict[str, float | int | None]:
    residual, _ = project_smooth_nuisance(wave_angstrom, fraction)
    raw_energy = float(np.dot(fraction, fraction))
    residual_energy = float(np.dot(residual, residual))
    fraction_removed = None if raw_energy == 0.0 else 1.0 - residual_energy / raw_energy
    if fraction_removed is not None and -1e-12 <= fraction_removed < 0.0:
        fraction_removed = 0.0
    if fraction_removed is not None and 1.0 < fraction_removed <= 1.0 + 1e-12:
        fraction_removed = 1.0
    return {
        "n_pixels": int(fraction.size),
        "fractional_difference_rms": float(np.sqrt(np.mean(fraction**2))),
        "residual_rms": float(np.sqrt(np.mean(residual**2))),
        "residual_max_abs": float(np.max(np.abs(residual))),
        "raw_difference_energy": raw_energy,
        "residual_energy": residual_energy,
        "fraction_raw_energy_removed": fraction_removed,
    }


def overlap_bin_average(
    wave_angstrom: np.ndarray,
    flux: np.ndarray,
    start: float = WAVE_START_A,
    end: float = WAVE_END_A,
    bin_width: float = BIN_WIDTH_A,
) -> tuple[np.ndarray, np.ndarray]:
    """Average flux density in aligned bins using native-pixel overlap weights."""
    if wave_angstrom.shape != flux.shape or wave_angstrom.ndim != 1:
        raise InputError("binning requires aligned one-dimensional wavelength and flux arrays")
    if not np.all(np.diff(wave_angstrom) > 0):
        raise InputError("cannot bin a non-increasing wavelength grid")
    if bin_width <= 0 or end <= start:
        raise InputError("invalid binning interval")
    edges = np.empty(wave_angstrom.size + 1, dtype=float)
    edges[1:-1] = 0.5 * (wave_angstrom[:-1] + wave_angstrom[1:])
    edges[0] = wave_angstrom[0] - 0.5 * (wave_angstrom[1] - wave_angstrom[0])
    edges[-1] = wave_angstrom[-1] + 0.5 * (wave_angstrom[-1] - wave_angstrom[-2])

    n_candidate = int(math.floor((end - start) / bin_width + 1e-12))
    centers: list[float] = []
    means: list[float] = []
    tolerance = max(1e-10, bin_width * 1e-10)
    for index in range(n_candidate):
        low = start + index * bin_width
        high = low + bin_width
        overlap = np.maximum(0.0, np.minimum(edges[1:], high) - np.maximum(edges[:-1], low))
        coverage = float(overlap.sum())
        if coverage < bin_width - tolerance:
            # Drop incomplete bins at either wavelength boundary.
            continue
        centers.append(0.5 * (low + high))
        means.append(float(np.dot(overlap, flux) / bin_width))
    return np.asarray(centers, dtype=float), np.asarray(means, dtype=float)


def score_pairings(spectra: dict[str, Spectrum]) -> dict[str, object]:
    wave = assert_wavelength_alignment(spectra)
    young_rich = spectra["young_rich"].flux_per_formed_mass
    old_poor = spectra["old_poor"].flux_per_formed_mass
    young_poor = spectra["young_poor"].flux_per_formed_mass
    old_rich = spectra["old_rich"].flux_per_formed_mass

    paired = mix_equal_formed_mass(young_rich, old_poor)
    crossed = mix_equal_formed_mass(young_poor, old_rich)
    native_wave, native_fraction = fractional_difference(wave, paired, crossed)
    native = contrast_metrics(native_wave, native_fraction)

    binned_wave, paired_binned = overlap_bin_average(wave, paired)
    binned_wave_2, crossed_binned = overlap_bin_average(wave, crossed)
    if binned_wave.shape != binned_wave_2.shape or not np.allclose(
        binned_wave, binned_wave_2, rtol=0.0, atol=1e-12
    ):
        raise InputError("aligned 10-Angstrom output bins disagree")
    bin_wave, bin_fraction = fractional_difference(binned_wave, paired_binned, crossed_binned)
    binned = contrast_metrics(bin_wave, bin_fraction)

    return {
        "pairing_definition": {
            "young_rich": ["young", "metal-rich"],
            "old_poor": ["old", "metal-poor"],
            "crossed": [["young", "metal-poor"], ["old", "metal-rich"]],
            "formed_mass_weights": [0.5, 0.5],
            "component_renormalization": False,
        },
        "native_common_grid": native,
        "aligned_10_angstrom_grid": {
            **binned,
            "bin_width_angstrom": BIN_WIDTH_A,
            "aligned_interval_angstrom": [WAVE_START_A, WAVE_END_A],
            "illustrative_rms_gate": RMS_GATE,
            "illustrative_gate_passed": bool(binned["residual_rms"] > RMS_GATE),
            "gate_scope": "model contrast only; no telescope detectability or real-population inference",
        },
    }


def evaluate_archive(archive_path: Path) -> dict[str, object]:
    spectra, selected = read_selected_from_archive(archive_path)
    result = score_pairings(spectra)
    roles = ("young_rich", "old_poor", "young_poor", "old_rich")
    return {
        "schema": "asap-smiles-pairing/1",
        "mode": "sMILES model calculation",
        "scope": "P-0013 deterministic model contrast; not a telescope or population result",
        "dataset": DATASET,
        "archive": str(archive_path.resolve()),
        "selection": {
            "imf": "Universal Kroupa",
            "alpha_fe_dex": 0.0,
            "total_metallicity_coordinate": "[M/H]_SSP, not [Fe/H]",
            "target_ages_gyr": list(TARGET_AGES_GYR),
            "selected_ages_gyr": {
                "young": selected["young_rich"].age_gyr,
                "old": selected["old_poor"].age_gyr,
            },
            "target_metallicities_mh_dex": list(TARGET_METALLICITIES_MH_DEX),
            "selected_metallicities_mh_dex": {
                "metal_poor": selected["old_poor"].metallicity_mh_dex,
                "metal_rich": selected["young_rich"].metallicity_mh_dex,
            },
            "tie_rule": "closest value; lower value breaks equal-distance ties",
            "input_files": [
                {
                    "role": role,
                    "archive_member": selected[role].archive_name,
                    "age_gyr": selected[role].age_gyr,
                    "metallicity_mh_dex": selected[role].metallicity_mh_dex,
                    "sha256": spectra[role].sha256,
                }
                for role in roles
            ],
        },
        **result,
    }


def synthetic_flux(wave: np.ndarray, age: float, metallicity: float) -> np.ndarray:
    """Invented positive spectrum with a non-polynomial age×metal feature."""
    x = (wave - 5400.0) / 1400.0
    age_code = 0.0 if close(age, 3.0) else 1.0
    metal_code = 1.0 if metallicity > 0 else -1.0
    localized = np.exp(-0.5 * ((wave - 5170.0) / 38.0) ** 2) * np.sin(
        (wave - 5170.0) / 4.5
    )
    return (
        1.0
        + 0.03 * x
        + 0.02 * x**2
        + 0.02 * age_code * x
        + 0.01 * metal_code * x**2
        + 0.06 * age_code * metal_code * localized
    )


def make_synthetic_fits(wave: np.ndarray, flux: np.ndarray) -> bytes:
    hdu = fits.PrimaryHDU(np.asarray(flux, dtype=np.float64))
    hdu.header["CRPIX1"] = 1.0
    hdu.header["CRVAL1"] = float(wave[0])
    hdu.header["CDELT1"] = float(wave[1] - wave[0])
    hdu.header["CUNIT1"] = "Angstrom"
    hdu.header["BUNIT"] = "synthetic flux per formed mass"
    stream = io.BytesIO()
    hdu.writeto(stream)
    return stream.getvalue()


def add_tar_file(archive: tarfile.TarFile, name: str, raw: bytes) -> None:
    info = tarfile.TarInfo(name)
    info.size = len(raw)
    archive.addfile(info, io.BytesIO(raw))


def run_self_test() -> dict[str, object]:
    checks = 0

    def check(condition: bool, label: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(f"synthetic check failed: {label}")

    check(close(closest_lower_tie((2.0, 4.0), 3.0, "test"), 2.0), "lower tie break")
    check(close(closest_lower_tie((2.0, 4.0), 3.2, "test"), 4.0), "nearest grid value")
    check(parse_model_name("Mku1.30Zm0.35T03.0000_iTp0.00_ACFep00_aFep00.fits") == (3.0, -0.35), "filename axes")

    wave = np.arange(3998.5, 6801.0, 1.0, dtype=float)
    target_grid = (
        (3.0, -0.35),
        (9.0, -0.35),
        (3.0, 0.15),
        (9.0, 0.15),
    )
    with tempfile.TemporaryDirectory(prefix="asap-smiles-p0013-") as temp_dir:
        fixture_path = Path(temp_dir) / "synthetic-smiles-fixture.tar.gz"
        with tarfile.open(fixture_path, mode="w:gz") as fixture:
            for age, metallicity in target_grid:
                ztoken = f"Zm{abs(metallicity):.2f}" if metallicity < 0 else f"Zp{metallicity:.2f}"
                atoken = "aFep00"
                basename = (
                    f"Mku1.30{ztoken}T{age:07.4f}_iTp0.00_ACFep00_{atoken}.fits"
                )
                name = f"./{IMF_PATH}/{ALPHA_PATH}/{basename}"
                flux = synthetic_flux(wave, age, metallicity)
                add_tar_file(fixture, name, make_synthetic_fits(wave, flux))
                add_tar_file(fixture, f"./{IMF_PATH}/{ALPHA_PATH}/._{basename}", b"metadata only")

        spectra, selected = read_selected_from_archive(fixture_path)
        check(len(selected) == 4 and len(spectra) == 4, "select four synthetic FITS members")
        check(
            {ref.age_gyr for ref in selected.values()} == {3.0, 9.0},
            "synthetic age coordinates",
        )
        check(
            {ref.metallicity_mh_dex for ref in selected.values()} == {-0.35, 0.15},
            "synthetic total-metallicity coordinates",
        )
        aligned_wave = assert_wavelength_alignment(spectra)
        check(aligned_wave.size == wave.size, "FITS WCS wavelength parsing")
        check(np.allclose(aligned_wave, wave, rtol=0.0, atol=1e-8), "FITS WCS values")

        projection_wave = np.linspace(WAVE_START_A, WAVE_END_A, 301)
        projection_x = (projection_wave - 0.5 * (WAVE_START_A + WAVE_END_A)) / (
            0.5 * (WAVE_END_A - WAVE_START_A)
        )
        smooth_input = 0.4 + 0.2 * projection_x - 0.1 * projection_x**2
        smooth_residual, _ = project_smooth_nuisance(projection_wave, smooth_input)
        check(np.max(np.abs(smooth_residual)) < 1e-12, "quadratic nuisance is removed exactly")

        irregular_wave = np.array([4000.5, 4001.5, 4003.0, 4005.5, 4008.5, 4010.5])
        irregular_bins, constant_average = overlap_bin_average(
            irregular_wave, np.full(irregular_wave.size, 2.5), 4000.0, 4010.0, 10.0
        )
        check(
            irregular_bins.size == 1 and close(float(constant_average[0]), 2.5),
            "overlap weighting preserves a constant on irregular pixels",
        )

        scored = score_pairings(spectra)
        native_metrics = scored["native_common_grid"]
        bin_metrics = scored["aligned_10_angstrom_grid"]
        check(native_metrics["residual_rms"] > 0, "synthetic nonlinear pairing survives projection")
        check(bin_metrics["n_pixels"] == 280, "280 complete aligned 10-A bins")
        check(bin_metrics["residual_rms"] > 0, "synthetic binned contrast survives projection")

        mix_1 = mix_equal_formed_mass(
            spectra["young_rich"].flux_per_formed_mass,
            spectra["old_poor"].flux_per_formed_mass,
        )
        mix_2 = mix_equal_formed_mass(
            spectra["young_poor"].flux_per_formed_mass,
            spectra["old_rich"].flux_per_formed_mass,
        )
        same_wave, same_fraction = fractional_difference(aligned_wave, mix_1, mix_1)
        check(np.all(same_fraction == 0.0), "identical mixtures yield zero raw difference")
        same_metrics = contrast_metrics(same_wave, same_fraction)
        check(same_metrics["residual_rms"] == 0.0, "identical mixtures yield zero residual")

        forward_wave, forward_fraction = fractional_difference(aligned_wave, mix_1, mix_2)
        reverse_wave, reverse_fraction = fractional_difference(aligned_wave, mix_2, mix_1)
        forward_resid, _ = project_smooth_nuisance(forward_wave, forward_fraction)
        reverse_resid, _ = project_smooth_nuisance(reverse_wave, reverse_fraction)
        check(np.allclose(forward_wave, reverse_wave, rtol=0.0, atol=0.0), "reverse grid identity")
        check(np.allclose(forward_fraction, -reverse_fraction, rtol=0.0, atol=1e-14), "reverse raw sign")
        check(np.allclose(forward_resid, -reverse_resid, rtol=0.0, atol=1e-13), "reverse residual sign")

        # A controlled offset proves that wavelength misalignment is rejected.
        misaligned = dict(spectra)
        bad = spectra["old_rich"]
        misaligned["old_rich"] = Spectrum(bad.wave_angstrom + 0.01, bad.flux_per_formed_mass, bad.sha256)
        caught = False
        try:
            assert_wavelength_alignment(misaligned)
        except InputError:
            caught = True
        check(caught, "misaligned input wavelengths rejected")

        return {
            "schema": "asap-smiles-pairing/1",
            "mode": "synthetic self-test only",
            "scope": "invented spectra and temporary FITS/tar fixture; no downloaded model spectra opened",
            "fixture_member_hashes": {
                role: spectrum.sha256 for role, spectrum in spectra.items()
            },
            "synthetic_metrics": scored,
            "checks_passed": checks,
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
    except (InputError, AssertionError, OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
