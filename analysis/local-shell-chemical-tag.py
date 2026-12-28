#!/usr/bin/env python3
"""P-0099 local-shell prevalence comparison using matched GALAH/APOGEE spectra.

The score path reuses P-0069's pinned input manifest, exact ID join, quality
masks, dwarf definition, and broad chemical support. ``--self-test`` is fully
synthetic and does not open either catalog.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path
import time
from typing import Any

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[1]
P0069_PATH = ROOT / "analysis" / "solar-fingerprint-cross-survey.py"
GALAH_PATH = ROOT / ".git" / "asap-session-inputs" / "galah-dr4-allstar.fits"
APOGEE_PATH = ROOT / ".git" / "asap-session-inputs" / "apogee-dr17-allstarlite.fits"
MANIFEST_PATH = ROOT / "research" / "solar-fingerprint-cross-survey-hashes.json"
PROTOCOL = "P-0099"
NEAR_SHELL_PC = (250.0, 500.0)
FAR_SHELL_PC = (750.0, 1250.0)
TEFF_EDGES_K = (5000.0, 5500.0, 6000.0, 6300.0)
LOGG_EDGES = (4.0, 4.4, 4.8)
MIN_STRATUM_ROWS_PER_SHELL = 5
MIN_RETAINED_ROWS_PER_SHELL = 20
MIN_SUPPORTED_OCTANTS = 4
MIN_CONTRAST_MAGNITUDE = 0.04
MAX_INSTRUMENT_DISCREPANCY = 0.03
BOOTSTRAP_DRAWS = 20_000
BOOTSTRAP_SEED = 99031
CALIBRATION_ABUNDANCES = ("fe_h", "mg_fe", "si_fe", "ca_fe", "ni_fe")
MAIN_TAG_ABUNDANCES = CALIBRATION_ABUNDANCES

# ICRS Cartesian to IAU Galactic Cartesian rotation, J2000.
ICRS_TO_GALACTIC = np.array(
    [
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669],
    ],
    dtype=float,
)


def load_p0069_module():
    spec = importlib.util.spec_from_file_location("asap_p0069", P0069_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared P-0069 helpers from {P0069_PATH}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


P0069 = load_p0069_module()


def inspect_r_med_schema(path: Path) -> dict[str, Any]:
    """Check only FITS header metadata for the additional distance column."""
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
        if table_hdu is None:
            raise P0069.InputError("GALAH FITS has no binary table for r_med")
        names = tuple(table_hdu.columns.names or ())
        if "r_med" not in names or "gaiadr3_source_id" not in names:
            raise P0069.InputError("pinned GALAH table lacks r_med or gaiadr3_source_id")
        column = table_hdu.columns["r_med"]
        return {
            "hdu_name": table_hdu.name,
            "row_count_from_header": int(table_hdu.header["NAXIS2"]),
            "r_med_column": "r_med",
            "r_med_tform": column.format,
            "r_med_tunit": column.unit,
            "protocol_unit": "pc",
            "header_values_read": False,
        }


def read_r_med_aligned_to_galah(path: Path, retained_galah_ids: np.ndarray) -> tuple[np.ndarray, dict[str, int]]:
    """Read only Gaia ID and r_med, then align distances to P-0069 retained IDs."""
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
        if table_hdu is None:
            raise P0069.InputError("GALAH FITS has no binary table for r_med")
        data = table_hdu.data
        ids = P0069._read_column(data, "gaiadr3_source_id", np.int64, "GALAH")
        distances = P0069._read_column(data, "r_med", float, "GALAH")
    if ids.shape != distances.shape:
        raise P0069.InputError("GALAH r_med and Gaia ID columns have different lengths")
    unique, id_counts = P0069.duplicate_free_mask(ids)
    unique_ids = ids[unique]
    unique_distances = distances[unique]
    order = np.argsort(unique_ids)
    sorted_ids = unique_ids[order]
    sorted_distances = unique_distances[order]
    requested = np.asarray(retained_galah_ids, dtype=np.int64)
    positions = np.searchsorted(sorted_ids, requested)
    valid = positions < len(sorted_ids)
    valid_indices = np.flatnonzero(valid)
    valid[valid_indices] = sorted_ids[positions[valid_indices]] == requested[valid_indices]
    result = np.full(requested.shape, np.nan, dtype=float)
    result[valid] = sorted_distances[positions[valid]]
    return result, {
        "galah_allstar_rows_from_ids": int(len(ids)),
        "duplicate_or_invalid_ids_excluded_for_r_med": int(len(ids) - np.count_nonzero(unique)),
        "retained_galah_quality_ids": int(len(requested)),
        "retained_ids_with_r_med_rows": int(np.count_nonzero(valid)),
        "retained_ids_with_missing_r_med_rows": int(np.count_nonzero(~valid)),
        "duplicate_id_values_seen": int(id_counts["duplicate_id_values"]),
    }


def rmed_shell_index(distance_pc: np.ndarray | float) -> np.ndarray:
    """Return 0=near, 1=far, -1=outside or missing; upper edges are exclusive."""
    values = np.asarray(distance_pc, dtype=float)
    result = np.full(values.shape, -1, dtype=np.int8)
    result[np.isfinite(values) & (values >= NEAR_SHELL_PC[0]) & (values < NEAR_SHELL_PC[1])] = 0
    result[np.isfinite(values) & (values >= FAR_SHELL_PC[0]) & (values < FAR_SHELL_PC[1])] = 1
    return result


def galactic_cartesian_octants(ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Octants from APOGEE ICRS positions after the fixed Galactic rotation.

    Bit order is X positive (bit 2), Y positive (bit 1), Z positive (bit 0);
    exact zero components enter the nonnegative side.
    """
    ra = np.asarray(ra_deg, dtype=float)
    dec = np.asarray(dec_deg, dtype=float)
    if ra.shape != dec.shape:
        raise ValueError("RA and DEC vectors must have matching shapes")
    valid = np.isfinite(ra) & np.isfinite(dec) & (ra >= 0.0) & (ra < 360.0) & (dec >= -90.0) & (dec <= 90.0)
    octants = np.full(ra.shape, -1, dtype=np.int8)
    if np.any(valid):
        ra_rad = np.radians(ra[valid])
        dec_rad = np.radians(dec[valid])
        icrs = np.vstack(
            (np.cos(dec_rad) * np.cos(ra_rad), np.cos(dec_rad) * np.sin(ra_rad), np.sin(dec_rad))
        )
        galactic = ICRS_TO_GALACTIC @ icrs
        octants[valid] = (
            (galactic[0] >= 0.0).astype(np.int8) * 4
            + (galactic[1] >= 0.0).astype(np.int8) * 2
            + (galactic[2] >= 0.0).astype(np.int8)
        )
    return octants, valid


def joint_stratum_index(mean_teff: np.ndarray, mean_logg: np.ndarray) -> np.ndarray:
    """Six fixed Teff/logg strata; lower edges inclusive, internal ties higher."""
    teff = np.asarray(mean_teff, dtype=float)
    logg = np.asarray(mean_logg, dtype=float)
    if teff.shape != logg.shape:
        raise ValueError("mean Teff and logg arrays must have matching shapes")
    valid = (
        np.isfinite(teff)
        & np.isfinite(logg)
        & (teff >= TEFF_EDGES_K[0])
        & (teff <= TEFF_EDGES_K[-1])
        & (logg >= LOGG_EDGES[0])
        & (logg <= LOGG_EDGES[-1])
    )
    result = np.full(teff.shape, -1, dtype=np.int8)
    if np.any(valid):
        teff_bin = np.searchsorted(np.asarray(TEFF_EDGES_K[1:-1]), teff[valid], side="right")
        logg_bin = np.searchsorted(np.asarray(LOGG_EDGES[1:-1]), logg[valid], side="right")
        result[valid] = (2 * teff_bin + logg_bin).astype(np.int8)
    return result


def equal_host_or_stratum_prevalence(
    labels: np.ndarray,
    rows: np.ndarray,
    strata: np.ndarray,
    matched_strata: tuple[int, ...],
    stratum_weights: dict[int, int],
) -> float:
    denominator = float(sum(stratum_weights[index] for index in matched_strata))
    if denominator <= 0.0:
        raise ValueError("matched stratum weights have zero total")
    numerator = 0.0
    for stratum in matched_strata:
        in_stratum = rows[strata[rows] == stratum]
        if len(in_stratum) == 0:
            raise ValueError("matched stratum unexpectedly has no rows")
        numerator += stratum_weights[stratum] * float(np.mean(labels[in_stratum]))
    return numerator / denominator


def matched_octant_support(octants: np.ndarray, shell: np.ndarray, strata: np.ndarray) -> dict[int, dict[str, Any]]:
    support: dict[int, dict[str, Any]] = {}
    for octant in range(8):
        near = np.flatnonzero((octants == octant) & (shell == 0) & (strata >= 0))
        far = np.flatnonzero((octants == octant) & (shell == 1) & (strata >= 0))
        near_counts = np.bincount(strata[near].astype(int), minlength=6)
        far_counts = np.bincount(strata[far].astype(int), minlength=6)
        matched = tuple(
            index
            for index in range(6)
            if near_counts[index] >= MIN_STRATUM_ROWS_PER_SHELL
            and far_counts[index] >= MIN_STRATUM_ROWS_PER_SHELL
        )
        weights = {index: int(min(near_counts[index], far_counts[index])) for index in matched}
        kept_near = near[np.isin(strata[near], matched)] if matched else np.empty(0, dtype=int)
        kept_far = far[np.isin(strata[far], matched)] if matched else np.empty(0, dtype=int)
        include = len(kept_near) >= MIN_RETAINED_ROWS_PER_SHELL and len(kept_far) >= MIN_RETAINED_ROWS_PER_SHELL
        support[octant] = {
            "raw_near_count": int(np.count_nonzero((octants == octant) & (shell == 0))),
            "raw_far_count": int(np.count_nonzero((octants == octant) & (shell == 1))),
            "stratified_near_count": int(len(near)),
            "stratified_far_count": int(len(far)),
            "matched_strata": matched,
            "matched_stratum_weights": weights,
            "retained_near_indices": kept_near,
            "retained_far_indices": kept_far,
            "retained_near_count": int(len(kept_near)),
            "retained_far_count": int(len(kept_far)),
            "retained_weight_sum": int(sum(weights.values())),
            "included": bool(include),
        }
    return support


def calibration_offsets_for_octant(
    galah_values: np.ndarray,
    apogee_values: np.ndarray,
    octants: np.ndarray,
    shell: np.ndarray,
    heldout_octant: int,
) -> tuple[np.ndarray, int, int]:
    training = (octants != heldout_octant) & np.isin(shell, (0, 1))
    training_indices = np.flatnonzero(training)
    if len(training_indices) == 0:
        raise ValueError(f"no P-0099 calibration pairs outside octant {heldout_octant}")
    indexes = np.array([P0069.ABUNDANCES.index(name) for name in CALIBRATION_ABUNDANCES], dtype=int)
    differences = galah_values[training_indices][:, indexes] - apogee_values[training_indices][:, indexes]
    offsets = np.median(differences, axis=0)
    return offsets, int(len(training_indices)), int(len(set(octants[training_indices].tolist())))


def paired_octant_bootstrap(
    galah_contrasts: np.ndarray,
    apogee_contrasts: np.ndarray,
    raw_apogee_contrasts: np.ndarray,
    draws: int = BOOTSTRAP_DRAWS,
    seed: int = BOOTSTRAP_SEED,
) -> dict[str, list[float]]:
    galah = np.asarray(galah_contrasts, dtype=float)
    apogee = np.asarray(apogee_contrasts, dtype=float)
    raw = np.asarray(raw_apogee_contrasts, dtype=float)
    if galah.shape != apogee.shape or galah.shape != raw.shape or galah.ndim != 1 or len(galah) == 0:
        raise ValueError("paired octant bootstrap inputs must be nonempty equal-length vectors")
    rng = np.random.Generator(np.random.PCG64(seed))
    indexes = rng.integers(0, len(galah), size=(draws, len(galah)))
    means_g = np.mean(galah[indexes], axis=1)
    means_a = np.mean(apogee[indexes], axis=1)
    means_raw = np.mean(raw[indexes], axis=1)
    means_difference = np.mean((apogee - galah)[indexes], axis=1)
    return {
        "galah_contrast": [float(v) for v in np.quantile(means_g, [0.025, 0.975])],
        "aligned_apogee_contrast": [float(v) for v in np.quantile(means_a, [0.025, 0.975])],
            "aligned_apogee_minus_galah_contrast": [float(v) for v in np.quantile(means_difference, [0.025, 0.975])],
        "raw_apogee_descriptive_contrast": [float(v) for v in np.quantile(means_raw, [0.025, 0.975])],
    }


def _prevalence_pair(labels: np.ndarray, detail: dict[str, Any], strata: np.ndarray) -> tuple[float, float, float]:
    near = equal_host_or_stratum_prevalence(
        labels, detail["retained_near_indices"], strata,
        detail["matched_strata"], detail["matched_stratum_weights"],
    )
    far = equal_host_or_stratum_prevalence(
        labels, detail["retained_far_indices"], strata,
        detail["matched_strata"], detail["matched_stratum_weights"],
    )
    return near, far, near - far


def _discordance(left: np.ndarray, right: np.ndarray, rows: np.ndarray) -> dict[str, int]:
    left_positive_right_negative = int(np.count_nonzero(left[rows] & ~right[rows]))
    left_negative_right_positive = int(np.count_nonzero(~left[rows] & right[rows]))
    return {
        "galah_positive_apogee_negative": left_positive_right_negative,
        "galah_negative_apogee_positive": left_negative_right_positive,
        "net_apogee_positive_minus_galah_positive": left_negative_right_positive - left_positive_right_negative,
    }


def evaluate_local_shells(aligned: dict[str, Any], r_med: np.ndarray) -> dict[str, Any]:
    galah = aligned["galah"]
    apogee = aligned["apogee"]
    g_values = np.asarray(galah["abundances"], dtype=float)
    a_values = np.asarray(apogee["abundances"], dtype=float)
    count = int(len(aligned["source_id"]))
    if g_values.shape != a_values.shape or g_values.shape != (count, len(P0069.ABUNDANCES)):
        raise ValueError("P-0099 matched abundance arrays have wrong shape")
    r_med = np.asarray(r_med, dtype=float)
    if r_med.shape != (count,):
        raise ValueError("r_med must align one-to-one with the exact Gaia-ID join")

    dwarf = P0069.tracer_mask(aligned, "dwarfs")
    broad = P0069.broad_support(g_values, a_values, include_co=False)
    common = dwarf & broad
    shell = rmed_shell_index(r_med)
    octants, valid_sky = galactic_cartesian_octants(apogee["ra"], apogee["dec"])
    common &= valid_sky & (octants >= 0)
    mean_teff = 0.5 * (np.asarray(galah["teff"], dtype=float) + np.asarray(apogee["teff"], dtype=float))
    mean_logg = 0.5 * (np.asarray(galah["logg"], dtype=float) + np.asarray(apogee["logg"], dtype=float))
    strata = joint_stratum_index(mean_teff, mean_logg)
    common &= strata >= 0
    # Apply the common support before defining distance-shell and octant counts.
    selected_shell = np.where(common, shell, -2).astype(np.int8)
    selected_octants = np.where(common, octants, -1).astype(np.int8)
    support = matched_octant_support(selected_octants, selected_shell, strata)
    included_octants = [index for index, detail in support.items() if detail["included"]]
    if len(included_octants) < MIN_SUPPORTED_OCTANTS:
        return {
            "protocol": PROTOCOL,
            "status": "blocked_support",
            "matched_pairs": count,
            "dwarf_broad_common_support": int(np.count_nonzero(dwarf & broad)),
            "supported_octants": len(included_octants),
            "minimum_supported_octants": MIN_SUPPORTED_OCTANTS,
            "octant_support_counts": [
                {
                    "octant": octant,
                    "raw_near_count": detail["raw_near_count"],
                    "raw_far_count": detail["raw_far_count"],
                    "retained_near_count": detail["retained_near_count"],
                    "retained_far_count": detail["retained_far_count"],
                    "included": detail["included"],
                }
                for octant, detail in support.items()
            ],
        }

    # P-0069's coordinatewise median is learned from other octants and both
    # registered distance shells, on the same broad finite dwarf support.
    fold_offsets: dict[int, np.ndarray] = {}
    fold_metadata: dict[int, dict[str, int]] = {}
    for octant in included_octants:
        offsets, training_rows, training_octants = calibration_offsets_for_octant(
            g_values, a_values, selected_octants, selected_shell, octant
        )
        fold_offsets[octant] = offsets
        fold_metadata[octant] = {"training_pairs": training_rows, "training_octants": training_octants}

    g_main_labels = P0069._label(g_values, tuple(MAIN_TAG_ABUNDANCES))
    a_raw_main_labels = P0069._label(a_values, tuple(MAIN_TAG_ABUNDANCES))
    g_fe_labels = P0069._label(g_values, ("fe_h",))
    a_raw_fe_labels = P0069._label(a_values, ("fe_h",))

    per_model_octant: dict[str, list[dict[str, Any]]] = {
        name: [] for name in ("galah", "aligned_apogee", "raw_apogee")
    }
    fe_model_octant: dict[str, list[dict[str, Any]]] = {
        name: [] for name in ("galah", "aligned_apogee", "raw_apogee")
    }
    discordance_counts = {
        shell_name: {"aligned_apogee": {"galah_positive_apogee_negative": 0,
                                         "galah_negative_apogee_positive": 0,
                                         "net_apogee_positive_minus_galah_positive": 0},
                     "raw_apogee": {"galah_positive_apogee_negative": 0,
                                    "galah_negative_apogee_positive": 0,
                                    "net_apogee_positive_minus_galah_positive": 0}}
        for shell_name in ("near", "far")
    }
    retained_totals = {"near": 0, "far": 0}

    for octant in included_octants:
        detail = support[octant]
        near_rows = detail["retained_near_indices"]
        far_rows = detail["retained_far_indices"]
        all_rows = np.concatenate((near_rows, far_rows))
        aligned_values = a_values.copy()
        abundance_indexes = np.array([P0069.ABUNDANCES.index(name) for name in CALIBRATION_ABUNDANCES])
        aligned_values[np.ix_(all_rows, abundance_indexes)] += fold_offsets[octant]
        a_aligned_main_labels = P0069._label(aligned_values, tuple(MAIN_TAG_ABUNDANCES))
        a_aligned_fe_labels = P0069._label(aligned_values, ("fe_h",))
        model_labels = {
            "galah": g_main_labels,
            "aligned_apogee": a_aligned_main_labels,
            "raw_apogee": a_raw_main_labels,
        }
        fe_labels = {
            "galah": g_fe_labels,
            "aligned_apogee": a_aligned_fe_labels,
            "raw_apogee": a_raw_fe_labels,
        }
        for model_name, labels in model_labels.items():
            near_prev, far_prev, contrast = _prevalence_pair(labels, detail, strata)
            per_model_octant[model_name].append(
                {"octant": octant, "near": near_prev, "far": far_prev, "contrast": contrast}
            )
        for model_name, labels in fe_labels.items():
            near_prev, far_prev, contrast = _prevalence_pair(labels, detail, strata)
            fe_model_octant[model_name].append(
                {"octant": octant, "near": near_prev, "far": far_prev, "contrast": contrast}
            )
        retained_totals["near"] += int(len(near_rows))
        retained_totals["far"] += int(len(far_rows))
        for shell_name, rows in (("near", near_rows), ("far", far_rows)):
            aligned_pair = _discordance(g_main_labels, a_aligned_main_labels, rows)
            raw_pair = _discordance(g_main_labels, a_raw_main_labels, rows)
            for key, value in aligned_pair.items():
                discordance_counts[shell_name]["aligned_apogee"][key] += value
            for key, value in raw_pair.items():
                discordance_counts[shell_name]["raw_apogee"][key] += value

    contrasts = {
        model_name: np.array([row["contrast"] for row in values], dtype=float)
        for model_name, values in per_model_octant.items()
    }
    fe_contrasts = {
        model_name: np.array([row["contrast"] for row in values], dtype=float)
        for model_name, values in fe_model_octant.items()
    }
    mean_contrasts = {name: float(np.mean(values)) for name, values in contrasts.items()}
    mean_fe_contrasts = {name: float(np.mean(values)) for name, values in fe_contrasts.items()}
    gate = bool(
        len(included_octants) >= MIN_SUPPORTED_OCTANTS
        and mean_contrasts["galah"] * mean_contrasts["aligned_apogee"] > 0.0
        and abs(mean_contrasts["galah"]) >= MIN_CONTRAST_MAGNITUDE
        and abs(mean_contrasts["aligned_apogee"]) >= MIN_CONTRAST_MAGNITUDE
        and abs(mean_contrasts["galah"] - mean_contrasts["aligned_apogee"]) <= MAX_INSTRUMENT_DISCREPANCY
    )
    bootstrap = paired_octant_bootstrap(
        contrasts["galah"], contrasts["aligned_apogee"], contrasts["raw_apogee"]
    )
    raw_shell_count = {
        shell_name: int(np.count_nonzero(common & (shell == shell_value)))
        for shell_name, shell_value in (("near", 0), ("far", 1))
    }
    return {
        "protocol": PROTOCOL,
            "status": "scored",
        "scope": "same-star local shell prevalence of the frozen P-0069 five-element chemical box; no number-density or habitability inference",
        "distance": {
            "column": "GALAH DR4 r_med",
            "unit": "pc (protocol unit; FITS TUNIT is not recorded)",
            "same_distance_used_for_both_spectra": True,
            "near_shell_pc": list(NEAR_SHELL_PC),
            "far_shell_pc": list(FAR_SHELL_PC),
            "shell_edges": "lower inclusive, upper exclusive",
        },
        "sky_partition": {
            "coordinate_source": "APOGEE DR17 RA, DEC",
            "frame": "ICRS to Galactic Cartesian with fixed IAU J2000 rotation",
            "octant_bits": "X positive bit 2; Y positive bit 1; Z positive bit 0; exact zero enters nonnegative side",
            "supported_octant_count": len(included_octants),
            "octant_support_counts": [
                {
                    "octant": octant,
                    "raw_near_count": detail["raw_near_count"],
                    "raw_far_count": detail["raw_far_count"],
                    "retained_near_count": detail["retained_near_count"],
                    "retained_far_count": detail["retained_far_count"],
                    "matched_strata_count": len(detail["matched_strata"]),
                    "retained_weight_sum": detail["retained_weight_sum"],
                    "included": detail["included"],
                }
                for octant, detail in support.items()
            ],
        },
        "common_support": {
            "exact_matched_pairs": count,
            "dwarf_broad_finite_pairs": int(np.count_nonzero(dwarf & broad)),
            "r_med_in_near_shell_before_stratification": raw_shell_count["near"],
            "r_med_in_far_shell_before_stratification": raw_shell_count["far"],
            "retained_near_after_common_strata": retained_totals["near"],
            "retained_far_after_common_strata": retained_totals["far"],
            "near_retention_fraction": float(retained_totals["near"] / raw_shell_count["near"]) if raw_shell_count["near"] else None,
            "far_retention_fraction": float(retained_totals["far"] / raw_shell_count["far"]) if raw_shell_count["far"] else None,
        },
        "strata": {
            "mean_teff_edges_k": list(TEFF_EDGES_K),
            "mean_logg_edges": list(LOGG_EDGES),
            "edge_rule": "outer bounds inclusive; internal boundary ties enter the higher bin",
            "minimum_rows_per_shell_per_stratum": MIN_STRATUM_ROWS_PER_SHELL,
            "retained_shell_rows_per_included_octant": MIN_RETAINED_ROWS_PER_SHELL,
            "stratum_weight": "minimum of near and far count in each matched stratum, same for all pipelines",
        },
        "calibration": {
            "method": "P-0069 coordinatewise median GALAH minus APOGEE on other octants, both shells, broad finite dwarf support",
            "heldout_offsets_by_octant_dex": {
                str(octant): {name: float(value) for name, value in zip(CALIBRATION_ABUNDANCES, fold_offsets[octant], strict=True)}
                for octant in included_octants
            },
            "training_support_by_octant": {str(octant): fold_metadata[octant] for octant in included_octants},
            "galah_scale_changed": False,
            "raw_apogee_is_descriptive": True,
        },
        "primary_five_element_box": {
            "near_minus_far_prevalence_contrast": mean_contrasts,
            "bootstrap_95_percent_intervals": bootstrap,
            "per_octant_resampling": True,
            "bootstrap_draws": BOOTSTRAP_DRAWS,
            "rng": "PCG64",
            "seed": BOOTSTRAP_SEED,
            "net_survey_discordance_counts_by_shell": discordance_counts,
            "registered_gate": {
                "minimum_supported_octants": MIN_SUPPORTED_OCTANTS,
                "minimum_absolute_contrast_each_primary_instrument": MIN_CONTRAST_MAGNITUDE,
                "maximum_galah_aligned_apogee_discrepancy": MAX_INSTRUMENT_DISCREPANCY,
                "same_nonzero_sign": bool(mean_contrasts["galah"] * mean_contrasts["aligned_apogee"] > 0.0),
                "observed_absolute_difference": float(abs(mean_contrasts["galah"] - mean_contrasts["aligned_apogee"])),
                "passes": gate,
            },
        },
        "descriptive_iron_only_same_support": {
            "near_minus_far_prevalence_contrast": mean_fe_contrasts,
        },
        "interpretation_limits": [
            "This is conditional on matched spectral quality and the selected local shell sample.",
            "r_med uncertainty, extinction, survey targeting, and disk height can change the spatial contrasts.",
            "GALAH/APOGEE share possible calibration lineage; neither is physical ground truth.",
            "No Galactic number-density, formation-history, planet, or habitability conclusion follows.",
        ],
    }


def score(galah_path: Path, apogee_path: Path, manifest_path: Path) -> dict[str, Any]:
    start = time.perf_counter()
    manifest = P0069._read_manifest(manifest_path)
    galah_schema = P0069.inspect_schema(galah_path, "galah_dr4", manifest)
    apogee_schema = P0069.inspect_schema(apogee_path, "apogee_dr17", manifest)
    r_med_schema = inspect_r_med_schema(galah_path)
    galah, galah_selection = P0069._read_galah(galah_path)
    apogee, apogee_selection = P0069._read_apogee(apogee_path)
    r_med_for_galah, r_med_selection = read_r_med_aligned_to_galah(galah_path, galah["source_id"])
    distance_by_id = {int(source_id): float(distance) for source_id, distance in zip(galah["source_id"], r_med_for_galah, strict=True)}
    aligned, join = P0069.exact_join(galah, apogee)
    matched_r_med = np.array([distance_by_id[int(source_id)] for source_id in aligned["source_id"]], dtype=float)
    result = evaluate_local_shells(aligned, matched_r_med)
    result["input_metadata"] = {
        "galah_p0069_schema": galah_schema,
        "galah_r_med_schema": r_med_schema,
        "apogee_p0069_schema": apogee_schema,
        "p0069_source_manifest": manifest,
        "r_med_alignment_counts": r_med_selection,
        "selection_counts": {"galah": galah_selection, "apogee": apogee_selection, "join": join},
        "row_values_read_by_schema_check": False,
    }
    result["runtime_seconds"] = time.perf_counter() - start
    return result


def _icrs_from_galactic_xyz(galactic: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    icrs = ICRS_TO_GALACTIC.T @ np.asarray(galactic, dtype=float)
    ra = np.degrees(np.arctan2(icrs[1], icrs[0])) % 360.0
    dec = np.degrees(np.arcsin(np.clip(icrs[2], -1.0, 1.0)))
    return ra, dec


def synthetic_aligned_sample() -> tuple[dict[str, Any], np.ndarray, np.ndarray]:
    records_g = []
    records_a = []
    r_med = []
    ra_values = []
    dec_values = []
    octant_vectors = []
    offsets = np.array([0.02, -0.02, 0.03, -0.01, 0.04, 0.0, 0.0])
    for octant in range(8):
        signs = np.array(
            [1.0 if octant & 4 else -1.0, 1.0 if octant & 2 else -1.0, 1.0 if octant & 1 else -1.0]
        )
        galactic_vector = signs / np.sqrt(3.0)
        ra, dec = _icrs_from_galactic_xyz(galactic_vector)
        octant_vectors.append((float(ra), float(dec), octant))
        for shell_id, distance in ((0, 300.0), (1, 900.0)):
            for stratum in range(6):
                teff_bin, logg_bin = divmod(stratum, 2)
                teff = (5250.0, 5750.0, 6150.0)[teff_bin]
                logg = (4.2, 4.6)[logg_bin]
                for replicate in range(5):
                    positive_tag = replicate < (1 if shell_id == 0 else 4)
                    g = np.zeros(7, dtype=float)
                    if not positive_tag:
                        g[1] = 0.20
                    a = g + offsets
                    records_g.append({
                        "teff": teff + (0.4 if replicate % 2 else -0.4),
                        "logg": logg + (0.002 if replicate % 2 else -0.002),
                        "abundances": g,
                    })
                    records_a.append({
                        "teff": teff + (0.2 if replicate % 2 else -0.2),
                        "logg": logg + (0.001 if replicate % 2 else -0.001),
                        "abundances": a,
                    })
                    r_med.append(distance)
                    ra_values.append(float(ra))
                    dec_values.append(float(dec))
    aligned = {
        "source_id": np.arange(1, len(records_g) + 1, dtype=np.int64),
        "galah": {
            "teff": np.array([row["teff"] for row in records_g]),
            "logg": np.array([row["logg"] for row in records_g]),
            "abundances": np.stack([row["abundances"] for row in records_g]),
            "ra": np.array(ra_values),
            "dec": np.array(dec_values),
            "co_flags_zero": np.ones(len(records_g), dtype=bool),
        },
        "apogee": {
            "teff": np.array([row["teff"] for row in records_a]),
            "logg": np.array([row["logg"] for row in records_a]),
            "abundances": np.stack([row["abundances"] for row in records_a]),
            "ra": np.array(ra_values),
            "dec": np.array(dec_values),
            "co_flags_zero": np.ones(len(records_a), dtype=bool),
        },
    }
    return aligned, np.asarray(r_med), np.array(octant_vectors, dtype=float)


def self_test() -> dict[str, Any]:
    start = time.perf_counter()
    shell_test = rmed_shell_index(np.array([249.9, 250.0, 499.999, 500.0, 749.999, 750.0, 1249.999, 1250.0, np.nan]))
    assert shell_test.tolist() == [-1, 0, 0, -1, -1, 1, 1, -1, -1]

    signs = np.array([[x, y, z] for x in (-1.0, 1.0) for y in (-1.0, 1.0) for z in (-1.0, 1.0)]) / np.sqrt(3.0)
    ra, dec = _icrs_from_galactic_xyz(signs.T)
    octants, valid = galactic_cartesian_octants(ra, dec)
    assert valid.all() and set(octants.tolist()) == set(range(8))
    gc_ra, gc_dec = _icrs_from_galactic_xyz(np.array([1.0, 0.0, 0.0]))
    gc_octant, _ = galactic_cartesian_octants(np.array([gc_ra]), np.array([gc_dec]))
    assert gc_octant[0] & 4 == 4

    strata_test = joint_stratum_index(
        np.array([5000.0, 5500.0, 6000.0, 6300.0, 4999.9, 5500.0]),
        np.array([4.0, 4.4, 4.8, 4.8, 4.4, 4.0]),
    )
    assert strata_test.tolist() == [0, 3, 5, 5, -1, 2]

    aligned, r_med, expected_octants = synthetic_aligned_sample()
    observed_octants, _ = galactic_cartesian_octants(aligned["apogee"]["ra"], aligned["apogee"]["dec"])
    assert set(observed_octants.tolist()) == set(range(8))
    result = evaluate_local_shells(aligned, r_med)
    assert result["status"] == "scored"
    assert result["sky_partition"]["supported_octant_count"] == 8
    assert result["common_support"]["retained_near_after_common_strata"] == 240
    assert result["common_support"]["retained_far_after_common_strata"] == 240
    primary = result["primary_five_element_box"]
    contrast = primary["near_minus_far_prevalence_contrast"]
    assert math.isclose(contrast["galah"], -0.6, abs_tol=1e-12)
    assert math.isclose(contrast["aligned_apogee"], -0.6, abs_tol=1e-12)
    assert primary["registered_gate"]["passes"]
    assert np.allclose(
        [result["calibration"]["heldout_offsets_by_octant_dex"]["0"][name] for name in CALIBRATION_ABUNDANCES],
        -np.array([0.02, -0.02, 0.03, -0.01, 0.04]),
        atol=1e-12,
    )
    assert result["descriptive_iron_only_same_support"]["near_minus_far_prevalence_contrast"]["galah"] == 0.0
    bootstrap_again = paired_octant_bootstrap(
        np.array([-0.6, -0.5, -0.7, -0.4]),
        np.array([-0.55, -0.45, -0.65, -0.5]),
        np.array([-0.52, -0.43, -0.62, -0.49]),
    )
    assert bootstrap_again == paired_octant_bootstrap(
        np.array([-0.6, -0.5, -0.7, -0.4]),
        np.array([-0.55, -0.45, -0.65, -0.5]),
        np.array([-0.52, -0.43, -0.62, -0.49]),
    )

    # Fold calibration must not depend on any abundance in the held-out octant.
    octants = observed_octants
    shells = rmed_shell_index(r_med)
    base_offset, _, _ = calibration_offsets_for_octant(
        aligned["galah"]["abundances"], aligned["apogee"]["abundances"], octants, shells, 0
    )
    changed_galah = aligned["galah"]["abundances"].copy()
    changed_galah[octants == 0, 0] += 10.0
    changed_offset, _, _ = calibration_offsets_for_octant(
        changed_galah, aligned["apogee"]["abundances"], octants, shells, 0
    )
    assert np.array_equal(base_offset, changed_offset)

    return {
        "protocol": PROTOCOL,
        "mode": "synthetic-only self-test",
        "passed": True,
        "checks": {
            "P0069_shared_quality_support_helpers": True,
            "r_med_shell_edges_lower_inclusive_upper_exclusive": True,
            "APOGEE_ICRS_to_Galactic_octants": True,
            "mean_Teff_logg_edge_membership": True,
            "matched_stratum_minimum_and_shared_weights": True,
            "leave_one_octant_out_median_calibration": True,
            "heldout_octant_calibration_leakage_control": True,
            "paired_octant_bootstrap_determinism": True,
            "main_and_iron_tag_contrasts": True,
            "no_catalog_values_read": True,
            "real_score_run": False,
        },
        "synthetic_runtime_seconds": time.perf_counter() - start,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    modes.add_argument("--score", action="store_true", help="score P-0099 after parent code/data freeze")
    parser.add_argument("--galah", type=Path, default=GALAH_PATH)
    parser.add_argument("--apogee", type=Path, default=APOGEE_PATH)
    parser.add_argument("--manifest", type=Path, default=MANIFEST_PATH)
    args = parser.parse_args()
    result = self_test() if args.self_test else score(args.galah, args.apogee, args.manifest)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
