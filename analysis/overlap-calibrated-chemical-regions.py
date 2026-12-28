#!/usr/bin/env python3
"""P-0113 common-support chemical-tag regions from GALAH and APOGEE.

Each survey contributes its own quality-selected local sample. Exact matched
stars are used only as calibration donors, with held-out source identities
excluded from each leave-one-octant-out abundance transfer.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[1]
P0069_PATH = ROOT / "analysis" / "solar-fingerprint-cross-survey.py"
P0099_PATH = ROOT / "analysis" / "local-shell-chemical-tag.py"
GALAH_PATH = ROOT / ".git" / "asap-session-inputs" / "galah-dr4-allstar.fits"
APOGEE_PATH = ROOT / ".git" / "asap-session-inputs" / "apogee-dr17-allstarlite.fits"
MANIFEST_PATH = ROOT / "research" / "solar-fingerprint-cross-survey-hashes.json"

PROTOCOL = "P-0113"
PARALLAX_SNR_MIN = 15.0
NEAR_SHELL_PC = (250.0, 500.0)
FAR_SHELL_PC = (750.0, 1250.0)
TEFF_EDGES_K = (5000.0, 5500.0, 6000.0, 6300.0)
LOGG_EDGES = (4.0, 4.4, 4.8)
ABS_B_EDGES_DEG = (0.0, 20.0, 45.0, 90.0)
MIN_STRATUM_CELL_ROWS = 8
MIN_RETAINED_PER_CELL = 50
MIN_CALIBRATION_DONORS = 50
MIN_SUPPORTED_OCTANTS = 4
MIN_CONTRAST_MAGNITUDE = 0.04
MAX_CALIBRATED_DISCREPANCY = 0.03
BOOTSTRAP_DRAWS = 20_000
BOOTSTRAP_SEED = 11309
MAIN_ABUNDANCES = ("fe_h", "mg_fe", "si_fe", "ca_fe", "ni_fe")
FE_ONLY = ("fe_h",)
STRATUM_COUNT = 3 * 2 * 3


def load_neighbor(module_name: str, file_path: Path):
    spec = importlib.util.spec_from_file_location(module_name, file_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {file_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0099 = load_neighbor("asap_p0113_p0099_helpers", P0099_PATH)
P0069 = P0099.P0069


def inspect_parallax_schema(path: Path, source_name: str, manifest: dict[str, Any]) -> dict[str, Any]:
    """Verify the P-0069 pin and inspect the two additional Gaia parallax fields."""
    base = P0069.inspect_schema(path, source_name, manifest)
    if source_name == "galah_dr4":
        columns = ("parallax", "parallax_error")
    elif source_name == "apogee_dr17":
        columns = ("GAIAEDR3_PARALLAX", "GAIAEDR3_PARALLAX_ERROR")
    else:
        raise ValueError(f"unknown P-0069 source {source_name!r}")
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
        if table_hdu is None:
            raise P0069.InputError(f"{source_name} FITS has no binary table HDU")
        names = tuple(table_hdu.columns.names or ())
        missing = [name for name in columns if name not in names]
        if missing:
            raise P0069.InputError(f"{source_name} FITS lacks P-0113 parallax columns: {missing}")
        units = {name: table_hdu.columns[name].unit for name in columns}
        for name, unit in units.items():
            normalized = "" if unit is None else str(unit).strip().lower()
            if normalized and normalized not in ("mas", "milliarcsecond", "milliarcseconds"):
                raise P0069.InputError(f"{source_name} {name} has unexpected unit {unit!r}; P-0113 requires mas")
    return {
        **base,
        "p0113_parallax_columns": list(columns),
        "p0113_parallax_header_units": units,
        "p0113_protocol_unit": "mas",
        "row_values_read_by_schema_check": False,
    }


def read_parallax_aligned(path: Path, source_name: str,
                          retained_ids: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict[str, int]]:
    if source_name == "galah_dr4":
        id_name, parallax_name, error_name = "gaiadr3_source_id", "parallax", "parallax_error"
        label = "GALAH"
    elif source_name == "apogee_dr17":
        id_name, parallax_name, error_name = "GAIAEDR3_SOURCE_ID", "GAIAEDR3_PARALLAX", "GAIAEDR3_PARALLAX_ERROR"
        label = "APOGEE"
    else:
        raise ValueError(f"unknown P-0069 source {source_name!r}")
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
        if table_hdu is None:
            raise P0069.InputError(f"{label} FITS has no binary table HDU")
        data = table_hdu.data
        ids = P0069._read_column(data, id_name, np.int64, label)
        parallax = P0069._read_column(data, parallax_name, float, label)
        error = P0069._read_column(data, error_name, float, label)
    if ids.shape != parallax.shape or ids.shape != error.shape:
        raise P0069.InputError(f"{label} parallax columns are not aligned with Gaia IDs")
    unique, duplicate_info = P0069.duplicate_free_mask(ids)
    order = np.argsort(ids[unique])
    sorted_ids = ids[unique][order]
    sorted_parallax = parallax[unique][order]
    sorted_error = error[unique][order]
    requested = np.asarray(retained_ids, dtype=np.int64)
    locations = np.searchsorted(sorted_ids, requested)
    found = locations < len(sorted_ids)
    valid_locations = np.flatnonzero(found)
    found[valid_locations] = sorted_ids[locations[valid_locations]] == requested[valid_locations]
    if not np.all(found):
        raise P0069.InputError(f"{label} retained quality IDs did not align to pinned parallax columns")
    return sorted_parallax[locations], sorted_error[locations], {
        "all_rows_with_ids": int(len(ids)),
        "duplicate_or_invalid_id_rows_excluded": int(len(ids) - np.count_nonzero(unique)),
        "quality_retained_ids_aligned": int(len(requested)),
        "quality_retained_ids_missing_parallax": int(np.count_nonzero(~found)),
        "duplicate_id_values_seen": int(duplicate_info["duplicate_id_values"]),
    }


def native_broad_support(abundances: np.ndarray) -> np.ndarray:
    values = np.asarray(abundances, dtype=float)
    if values.ndim != 2 or values.shape[1] != len(P0069.ABUNDANCES):
        raise ValueError("native abundances must have seven P-0069 coordinates")
    # Passing one survey on both sides preserves the exact P-0069 broad-box rule.
    return P0069.broad_support(values, values, include_co=False)


def dwarf_box_mask(teff: np.ndarray, logg: np.ndarray) -> np.ndarray:
    t = np.asarray(teff, dtype=float)
    g = np.asarray(logg, dtype=float)
    if t.shape != g.shape:
        raise ValueError("native Teff and logg must align")
    return (np.isfinite(t) & np.isfinite(g) & (t >= 5000.0) & (t <= 6300.0)
            & (g >= 4.0) & (g <= 4.8))


def parallax_quality_distance(parallax_mas: np.ndarray,
                              error_mas: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    parallax = np.asarray(parallax_mas, dtype=float)
    error = np.asarray(error_mas, dtype=float)
    if parallax.shape != error.shape:
        raise ValueError("parallax and quoted error must align")
    positive = np.isfinite(parallax) & np.isfinite(error) & (parallax > 0.0) & (error > 0.0)
    ratio = np.full(parallax.shape, np.nan, dtype=float)
    np.divide(parallax, error, out=ratio, where=positive)
    valid = positive & (ratio >= PARALLAX_SNR_MIN - 1e-12)
    distance = np.full(parallax.shape, np.nan, dtype=float)
    distance[valid] = 1000.0 / parallax[valid]
    return valid, distance, ratio


def shell_index(distance_pc: np.ndarray | float) -> np.ndarray:
    values = np.asarray(distance_pc, dtype=float)
    result = np.full(values.shape, -1, dtype=np.int8)
    result[np.isfinite(values) & (values >= NEAR_SHELL_PC[0]) & (values < NEAR_SHELL_PC[1])] = 0
    result[np.isfinite(values) & (values >= FAR_SHELL_PC[0]) & (values < FAR_SHELL_PC[1])] = 1
    return result


def galactic_octant_and_abs_latitude(ra_deg: np.ndarray,
                                     dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ra = np.asarray(ra_deg, dtype=float)
    dec = np.asarray(dec_deg, dtype=float)
    octants, valid = P0099.galactic_cartesian_octants(ra, dec)
    abs_b = np.full(ra.shape, np.nan, dtype=float)
    if np.any(valid):
        ra_r = np.radians(ra[valid])
        dec_r = np.radians(dec[valid])
        icrs = np.vstack((np.cos(dec_r) * np.cos(ra_r),
                          np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)))
        galactic = P0099.ICRS_TO_GALACTIC @ icrs
        abs_b[valid] = np.abs(np.degrees(np.arcsin(np.clip(galactic[2], -1.0, 1.0))))
    return octants, abs_b


def _bin_edges(values: np.ndarray, edges: tuple[float, ...]) -> np.ndarray:
    data = np.asarray(values, dtype=float)
    valid = np.isfinite(data) & (data >= edges[0]) & (data <= edges[-1])
    out = np.full(data.shape, -1, dtype=np.int8)
    if np.any(valid):
        out[valid] = np.searchsorted(np.asarray(edges[1:-1]), data[valid], side="right").astype(np.int8)
    return out


def regional_stratum_index(teff: np.ndarray, logg: np.ndarray,
                           abs_b_deg: np.ndarray) -> np.ndarray:
    t = np.asarray(teff, dtype=float)
    g = np.asarray(logg, dtype=float)
    b = np.asarray(abs_b_deg, dtype=float)
    if t.shape != g.shape or t.shape != b.shape:
        raise ValueError("native Teff, logg and absolute Galactic latitude must align")
    tbin = _bin_edges(t, TEFF_EDGES_K)
    gbin = _bin_edges(g, LOGG_EDGES)
    bbin = _bin_edges(b, ABS_B_EDGES_DEG)
    valid = (tbin >= 0) & (gbin >= 0) & (bbin >= 0)
    strata = np.full(t.shape, -1, dtype=np.int8)
    strata[valid] = ((tbin[valid] * 2 + gbin[valid]) * 3 + bbin[valid]).astype(np.int8)
    return strata


def select_calibration_donors(
    donor_ids: np.ndarray,
    galah_octants: np.ndarray,
    apogee_octants: np.ndarray,
    heldout_octant: int,
    heldout_source_ids: set[int] | np.ndarray,
) -> np.ndarray:
    ids = np.asarray(donor_ids, dtype=np.int64)
    go = np.asarray(galah_octants, dtype=np.int8)
    ao = np.asarray(apogee_octants, dtype=np.int8)
    if ids.shape != go.shape or ids.shape != ao.shape:
        raise ValueError("donor IDs and both survey octants must align")
    excluded = np.asarray(list(heldout_source_ids), dtype=np.int64)
    return ((go >= 0) & (go == ao) & (go != int(heldout_octant))
            & ~np.isin(ids, excluded))


def four_cell_common_support(g_octants: np.ndarray, g_shells: np.ndarray, g_strata: np.ndarray,
                             a_octants: np.ndarray, a_shells: np.ndarray, a_strata: np.ndarray,
                             octant: int) -> dict[str, Any]:
    arrays = [np.asarray(value) for value in (g_octants, g_shells, g_strata,
                                               a_octants, a_shells, a_strata)]
    go, gs, gt, ao, ass, at = arrays
    if go.shape != gs.shape or go.shape != gt.shape or ao.shape != ass.shape or ao.shape != at.shape:
        raise ValueError("survey geometry, shell and stratum vectors must align")
    pool_indices: dict[str, np.ndarray] = {}
    counts_by_cell: dict[str, np.ndarray] = {}
    for survey, octants, shells, strata in (("galah", go, gs, gt), ("apogee", ao, ass, at)):
        for shell, label in ((0, "near"), (1, "far")):
            key = f"{survey}_{label}"
            rows = np.flatnonzero((octants == octant) & (shells == shell) & (strata >= 0))
            pool_indices[key] = rows
            counts_by_cell[key] = np.bincount(strata[rows].astype(int), minlength=STRATUM_COUNT)
    matched = tuple(
        index for index in range(STRATUM_COUNT)
        if all(int(counts_by_cell[key][index]) >= MIN_STRATUM_CELL_ROWS for key in pool_indices)
    )
    weights = {index: int(min(int(counts_by_cell[key][index]) for key in pool_indices)) for index in matched}
    retained: dict[str, np.ndarray] = {}
    for key, rows in pool_indices.items():
        strata = gt if key.startswith("galah") else at
        retained[key] = rows[np.isin(strata[rows], matched)] if matched else np.empty(0, dtype=int)
    pool_counts = {key: int(len(rows)) for key, rows in retained.items()}
    included = bool(len(matched) > 0 and all(count >= MIN_RETAINED_PER_CELL for count in pool_counts.values()))
    count_rows = {
        str(index): {key: int(counts_by_cell[key][index]) for key in pool_indices}
        for index in range(STRATUM_COUNT)
    }
    return {
        "octant": int(octant),
        "raw_stratified_pool_counts": {key: int(len(rows)) for key, rows in pool_indices.items()},
        "matched_strata": [int(index) for index in matched],
        "matched_stratum_minimum_weights": {str(index): int(weight) for index, weight in weights.items()},
        "stratum_cell_counts": count_rows,
        "retained_pool_counts": pool_counts,
        "retained_pool_indices": retained,
        "retained_stratum_weight_sum": int(sum(weights.values())),
        "included": included,
    }


def weighted_stratum_prevalence(labels: np.ndarray, rows: np.ndarray, strata: np.ndarray,
                                weights: dict[int, int]) -> float:
    y = np.asarray(labels, dtype=bool)
    row_indices = np.asarray(rows, dtype=int)
    s = np.asarray(strata, dtype=np.int8)
    if not weights or not len(row_indices):
        raise ValueError("prevalence requires retained rows and matched stratum weights")
    numerator = 0.0
    denominator = float(sum(weights.values()))
    for stratum, weight in weights.items():
        in_stratum = row_indices[s[row_indices] == int(stratum)]
        if len(in_stratum) == 0:
            raise ValueError("matched stratum unexpectedly has no retained rows")
        numerator += int(weight) * float(np.mean(y[in_stratum]))
    return numerator / denominator


def exact_labels(abundances: np.ndarray, names: tuple[str, ...]) -> np.ndarray:
    values = np.asarray(abundances, dtype=float)
    indexes = np.asarray([P0069.ABUNDANCES.index(name) for name in names], dtype=int)
    widths = np.asarray([P0069.MAIN_WIDTHS.get(name, P0069.CO_WIDTHS.get(name)) for name in names], dtype=float)
    return np.all(np.abs(values[:, indexes]) <= widths, axis=1)


def _contrast_for_scale(values: np.ndarray, strata: np.ndarray, near_rows: np.ndarray,
                        far_rows: np.ndarray, weights: dict[int, int],
                        names: tuple[str, ...]) -> dict[str, float]:
    labels = exact_labels(values, names)
    near = weighted_stratum_prevalence(labels, near_rows, strata, weights)
    far = weighted_stratum_prevalence(labels, far_rows, strata, weights)
    return {"near_prevalence": float(near), "far_prevalence": float(far),
            "near_minus_far": float(near - far)}


def overlap_counts(g_ids: np.ndarray, a_ids: np.ndarray, support: dict[str, Any]) -> dict[str, int]:
    pools = support["retained_pool_indices"]
    g_near = np.asarray(g_ids, dtype=np.int64)[pools["galah_near"]]
    g_far = np.asarray(g_ids, dtype=np.int64)[pools["galah_far"]]
    a_near = np.asarray(a_ids, dtype=np.int64)[pools["apogee_near"]]
    a_far = np.asarray(a_ids, dtype=np.int64)[pools["apogee_far"]]
    g_any = np.unique(np.concatenate((g_near, g_far)))
    a_any = np.unique(np.concatenate((a_near, a_far)))
    return {
        "heldout_galah_ids_any_shell": int(len(g_any)),
        "heldout_apogee_ids_any_shell": int(len(a_any)),
        "shared_source_ids_any_shell": int(np.intersect1d(g_any, a_any).size),
        "shared_source_ids_near_cell": int(np.intersect1d(g_near, a_near).size),
        "shared_source_ids_far_cell": int(np.intersect1d(g_far, a_far).size),
    }


def read_survey(path: Path, source_name: str, manifest: dict[str, Any]) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    schema = inspect_parallax_schema(path, source_name, manifest)
    if source_name == "galah_dr4":
        retained, p0069_selection = P0069._read_galah(path)
    elif source_name == "apogee_dr17":
        retained, p0069_selection = P0069._read_apogee(path)
    else:
        raise ValueError(f"unknown P-0069 source {source_name!r}")
    parallax, parallax_error, parallax_alignment = read_parallax_aligned(
        path, source_name, retained["source_id"]
    )
    broad = native_broad_support(retained["abundances"])
    dwarf = dwarf_box_mask(retained["teff"], retained["logg"])
    parallax_good, distance, snr = parallax_quality_distance(parallax, parallax_error)
    keep = broad & dwarf & parallax_good
    octants, abs_b = galactic_octant_and_abs_latitude(retained["ra"], retained["dec"])
    strata = regional_stratum_index(retained["teff"], retained["logg"], abs_b)
    shells = shell_index(distance)
    rows = {
        "source_id": np.asarray(retained["source_id"], dtype=np.int64)[keep],
        "ra": np.asarray(retained["ra"], dtype=float)[keep],
        "dec": np.asarray(retained["dec"], dtype=float)[keep],
        "teff": np.asarray(retained["teff"], dtype=float)[keep],
        "logg": np.asarray(retained["logg"], dtype=float)[keep],
        "abundances": np.asarray(retained["abundances"], dtype=float)[keep],
        "parallax_mas": parallax[keep],
        "parallax_error_mas": parallax_error[keep],
        "parallax_snr": snr[keep],
        "distance_proxy_pc": distance[keep],
        "parallax_quality": parallax_good[keep],
        "octant": octants[keep],
        "abs_b_deg": abs_b[keep],
        "stratum": strata[keep],
        "shell": shells[keep],
        "co_flags_zero": np.asarray(retained["co_flags_zero"], dtype=bool)[keep],
    }
    return rows, {
        "p0069_selection": p0069_selection,
        "parallax_alignment": parallax_alignment,
        "schema": schema,
        "after_p0069_quality": int(len(retained["source_id"])),
        "dwarf_rows": int(np.count_nonzero(dwarf)),
        "native_five_element_broad_support_rows": int(np.count_nonzero(broad)),
        "parallax_snr_at_least_15_rows": int(np.count_nonzero(parallax_good)),
        "joint_rows_after_quality_dwarf_broad_and_parallax": int(np.count_nonzero(keep)),
        "near_shell_rows": int(np.count_nonzero(keep & (shells == 0))),
        "far_shell_rows": int(np.count_nonzero(keep & (shells == 1))),
        "outside_shell_rows_available_for_calibration": int(np.count_nonzero(keep & (shells == -1))),
        "native_support_applied_before_cross_survey_calibration": True,
        "native_dwarf_box_applied_before_cross_survey_calibration": True,
    }


def donor_pairs(galah: dict[str, np.ndarray], apogee: dict[str, np.ndarray]) -> tuple[dict[str, Any], dict[str, int]]:
    for survey_name, sample in (("GALAH", galah), ("APOGEE", apogee)):
        n = len(sample["source_id"])
        if (len(np.unique(sample["source_id"])) != n or np.any(sample["source_id"] <= 0)
                or not np.all(sample["parallax_quality"])):
            raise ValueError(f"{survey_name} donor input does not preserve unique positive IDs and parallax quality")
        if not np.all(dwarf_box_mask(sample["teff"], sample["logg"])):
            raise ValueError(f"{survey_name} donor input includes stars outside the P-0069 dwarf box")
        if not np.all(native_broad_support(sample["abundances"])):
            raise ValueError(f"{survey_name} donor input includes stars outside native five-element support")
    aligned, join = P0069.exact_join(galah, apogee)
    g_octants, _ = galactic_octant_and_abs_latitude(aligned["galah"]["ra"], aligned["galah"]["dec"])
    a_octants, _ = galactic_octant_and_abs_latitude(aligned["apogee"]["ra"], aligned["apogee"]["dec"])
    return {
        "source_id": np.asarray(aligned["source_id"], dtype=np.int64),
        "galah_abundances": np.asarray(aligned["galah"]["abundances"], dtype=float),
        "apogee_abundances": np.asarray(aligned["apogee"]["abundances"], dtype=float),
        "galah_octant": np.asarray(g_octants, dtype=np.int8),
        "apogee_octant": np.asarray(a_octants, dtype=np.int8),
        "all_pairs_parallax_qualified": True,
        "both_native_support_filters_applied": True,
        "both_quality_and_dwarf_filters_applied": True,
    }, join


def _prevalence_contrast(values: np.ndarray, sample: dict[str, np.ndarray],
                         support: dict[str, Any], names: tuple[str, ...],
                         survey: str) -> dict[str, float]:
    rows = support["retained_pool_indices"]
    near = rows[f"{survey}_near"]
    far = rows[f"{survey}_far"]
    return _contrast_for_scale(values, sample["stratum"], near, far,
                               support["matched_stratum_minimum_weights"], names)


def evaluate_overlap_regions(galah: dict[str, np.ndarray], apogee: dict[str, np.ndarray]) -> dict[str, Any]:
    donors, join_report = donor_pairs(galah, apogee)
    octant_results: list[dict[str, Any]] = []
    supported: list[dict[str, Any]] = []
    for octant in range(8):
        support = four_cell_common_support(
            galah["octant"], galah["shell"], galah["stratum"],
            apogee["octant"], apogee["shell"], apogee["stratum"], octant,
        )
        # Exclude every identity present in the held-out sky octant, including
        # stars outside the analysis shells that are available as donors.
        g_target = galah["octant"] == octant
        a_target = apogee["octant"] == octant
        heldout_ids = set(np.asarray(galah["source_id"][g_target], dtype=np.int64).tolist())
        heldout_ids.update(np.asarray(apogee["source_id"][a_target], dtype=np.int64).tolist())
        donor_mask = select_calibration_donors(
            donors["source_id"], donors["galah_octant"], donors["apogee_octant"], octant, heldout_ids
        )
        training_ids = donors["source_id"][donor_mask]
        count_donors = int(np.count_nonzero(donor_mask))
        no_test_id_leakage = not bool(np.intersect1d(training_ids, np.fromiter(heldout_ids, dtype=np.int64)).size)
        same_octants_outside = bool(np.all(
            (donors["galah_octant"][donor_mask] == donors["apogee_octant"][donor_mask])
            & (donors["galah_octant"][donor_mask] != octant)
        ))
        result: dict[str, Any] = {
            "octant": octant,
            "calibration_donor_count": count_donors,
            "calibration_donor_minimum": MIN_CALIBRATION_DONORS,
            "heldout_source_id_union_count": int(len(heldout_ids)),
            "heldout_source_ids_explicitly_excluded_from_calibration": no_test_id_leakage,
            "all_donors_same_octant_outside_fold": same_octants_outside,
            "donors_require_both_parallax_qualities": True,
            "donors_may_be_outside_two_shells": True,
            "common_four_cell_support": {key: value for key, value in support.items()
                                          if key != "retained_pool_indices"},
            "heldout_source_overlap": overlap_counts(galah["source_id"], apogee["source_id"], support),
            "included": bool(support["included"] and count_donors >= MIN_CALIBRATION_DONORS
                             and no_test_id_leakage and same_octants_outside),
        }
        if not result["included"]:
            reasons = []
            if not support["included"]:
                reasons.append("four_cell_common_support_failed")
            if count_donors < MIN_CALIBRATION_DONORS:
                reasons.append("fewer_than_50_same_octant_calibration_donors")
            if not no_test_id_leakage:
                reasons.append("heldout_source_id_in_calibration")
            if not same_octants_outside:
                reasons.append("calibration_donor_octant_rule_failed")
            result["exclusion_reasons"] = reasons
            octant_results.append(result)
            continue

        indexes = np.asarray([P0069.ABUNDANCES.index(name) for name in MAIN_ABUNDANCES], dtype=int)
        offsets = np.median(
            donors["galah_abundances"][donor_mask][:, indexes]
            - donors["apogee_abundances"][donor_mask][:, indexes], axis=0
        )
        calibrated_apogee = np.asarray(apogee["abundances"], dtype=float).copy()
        apogee_heldout = np.flatnonzero(apogee["octant"] == octant)
        calibrated_apogee[np.ix_(apogee_heldout, indexes)] += offsets[None, :]
        weights = support["matched_stratum_minimum_weights"]
        pool = support["retained_pool_indices"]
        galah_main = _prevalence_contrast(galah["abundances"], galah, support, MAIN_ABUNDANCES, "galah")
        apogee_main_native = _prevalence_contrast(apogee["abundances"], apogee, support, MAIN_ABUNDANCES, "apogee")
        apogee_main_calibrated = _prevalence_contrast(calibrated_apogee, apogee, support,
                                                      MAIN_ABUNDANCES, "apogee")
        galah_fe = _prevalence_contrast(galah["abundances"], galah, support, FE_ONLY, "galah")
        apogee_fe_native = _prevalence_contrast(apogee["abundances"], apogee, support, FE_ONLY, "apogee")
        apogee_fe_calibrated = _prevalence_contrast(calibrated_apogee, apogee, support, FE_ONLY, "apogee")
        result.update({
            "training_pair_coordinate_offsets_galah_minus_apogee_dex": {
                name: float(offsets[int(index)]) for index, name in enumerate(MAIN_ABUNDANCES)
            },
            "main_five_element_box": {
                "galah_native": galah_main,
                "apogee_native": apogee_main_native,
                "apogee_calibrated_to_galah": apogee_main_calibrated,
                "calibrated_cross_survey_contrast_difference": float(
                    apogee_main_calibrated["near_minus_far"] - galah_main["near_minus_far"]
                ),
            },
            "iron_only_same_support": {
                "galah_native": galah_fe,
                "apogee_native": apogee_fe_native,
                "apogee_calibrated_to_galah": apogee_fe_calibrated,
            },
            "retained_denominators": {
                **support["retained_pool_counts"],
                "matched_stratum_weight_sum_each_shell_and_survey": int(sum(weights.values())),
            },
        })
        supported.append(result)
        octant_results.append(result)

    if len(supported) < MIN_SUPPORTED_OCTANTS:
        return {
            "protocol": PROTOCOL,
            "status": "failed_supported_octant_gate",
            "scope": "survey-specific, common-stratum chemical-tag prevalence contrast; not Galactic population prevalence",
            "supported_octant_count": len(supported),
            "minimum_supported_octants": MIN_SUPPORTED_OCTANTS,
            "octants": octant_results,
            "exact_positive_unique_join": join_report,
            "scores_computed": False,
        }

    def equal_octant_values(field: str, scale: str, tag: str = "main_five_element_box") -> np.ndarray:
        return np.asarray([row[tag][scale][field] for row in supported], dtype=float)

    g_main = equal_octant_values("near_minus_far", "galah_native")
    a_main_raw = equal_octant_values("near_minus_far", "apogee_native")
    a_main_cal = equal_octant_values("near_minus_far", "apogee_calibrated_to_galah")
    g_fe = equal_octant_values("near_minus_far", "galah_native", "iron_only_same_support")
    a_fe_raw = equal_octant_values("near_minus_far", "apogee_native", "iron_only_same_support")
    a_fe_cal = equal_octant_values("near_minus_far", "apogee_calibrated_to_galah", "iron_only_same_support")
    contrasts = {
        "galah_native": float(np.mean(g_main)),
        "apogee_native": float(np.mean(a_main_raw)),
        "apogee_calibrated_to_galah": float(np.mean(a_main_cal)),
        "iron_galah_native": float(np.mean(g_fe)),
        "iron_apogee_native": float(np.mean(a_fe_raw)),
        "iron_apogee_calibrated_to_galah": float(np.mean(a_fe_cal)),
    }
    discrepancy = contrasts["apogee_calibrated_to_galah"] - contrasts["galah_native"]
    same_sign = bool(np.sign(contrasts["galah_native"]) == np.sign(contrasts["apogee_calibrated_to_galah"])
                     and contrasts["galah_native"] != 0.0)
    gate = {
        "both_primary_contrasts_same_nonzero_sign": same_sign,
        "galah_absolute_contrast_at_least_0_04": bool(abs(contrasts["galah_native"]) >= MIN_CONTRAST_MAGNITUDE),
        "calibrated_apogee_absolute_contrast_at_least_0_04": bool(
            abs(contrasts["apogee_calibrated_to_galah"]) >= MIN_CONTRAST_MAGNITUDE
        ),
        "calibrated_cross_survey_contrast_discrepancy_at_most_0_03": bool(
            abs(discrepancy) <= MAX_CALIBRATED_DISCREPANCY
        ),
        "passed": bool(same_sign and abs(contrasts["galah_native"]) >= MIN_CONTRAST_MAGNITUDE
                        and abs(contrasts["apogee_calibrated_to_galah"]) >= MIN_CONTRAST_MAGNITUDE
                        and abs(discrepancy) <= MAX_CALIBRATED_DISCREPANCY),
    }
    primary_bootstrap = P0099.paired_octant_bootstrap(
        g_main, a_main_cal, a_main_raw, BOOTSTRAP_DRAWS, BOOTSTRAP_SEED
    )
    fe_bootstrap = P0099.paired_octant_bootstrap(
        g_fe, a_fe_cal, a_fe_raw, BOOTSTRAP_DRAWS, BOOTSTRAP_SEED
    )
    cell_totals = {
        key: int(sum(row["retained_denominators"][key] for row in supported))
        for key in ("galah_near", "galah_far", "apogee_near", "apogee_far")
    }
    return {
        "protocol": PROTOCOL,
        "status": "scored",
        "scope": "survey-specific, standardized local-shell chemical-tag prevalence contrast on common four-cell strata; not population prevalence or independent survey significance",
        "supported_octants": [int(row["octant"]) for row in supported],
        "supported_octant_count": int(len(supported)),
        "equal_octant_near_minus_far_contrasts": contrasts,
        "calibrated_cross_survey_contrast_difference": float(discrepancy),
        "registered_gate": gate,
        "octant_paired_bootstrap_95_percent_intervals": {
            "draws": BOOTSTRAP_DRAWS,
            "seed": BOOTSTRAP_SEED,
            "primary_five_element_box": primary_bootstrap,
            "iron_only_same_support": fe_bootstrap,
            "descriptive_only_with_few_octants": True,
        },
        "retained_denominators_across_supported_octants": cell_totals,
        "octants": octant_results,
        "exact_positive_unique_join": join_report,
        "native_GALAH_scale_preserved": True,
        "calibration_scope": "APOGEE-to-GALAH medians trained on exact paired donors, both parallax-qualified, native five-element support, same sky octant, outside held-out octant, and excluding all held-out IDs",
        "same_stratum_weights_used_for_all_predictions": True,
        "heldout_source_overlap_reported_descriptively": True,
        "overlap_is_not_independent_significance_or_underlying_population_prevalence": True,
        "no_population_law_or_radial_migration_fit": True,
    }


def score(galah_path: Path = GALAH_PATH, apogee_path: Path = APOGEE_PATH,
          manifest_path: Path = MANIFEST_PATH) -> dict[str, Any]:
    started = time.perf_counter()
    manifest = P0069._read_manifest(manifest_path)
    galah, galah_selection = read_survey(galah_path, "galah_dr4", manifest)
    apogee, apogee_selection = read_survey(apogee_path, "apogee_dr17", manifest)
    result = evaluate_overlap_regions(galah, apogee)
    result["input_metadata"] = {
        "p0069_source_manifest": manifest,
        "galah_selection": galah_selection,
        "apogee_selection": apogee_selection,
        "allowed_parallax_columns": {
            "galah": ["gaiadr3_source_id", "parallax", "parallax_error"],
            "apogee": ["GAIAEDR3_SOURCE_ID", "GAIAEDR3_PARALLAX", "GAIAEDR3_PARALLAX_ERROR"],
        },
        "row_values_read_by_schema_check": False,
        "only_outcome_columns_read_for_p0069_quality_and_original_box": True,
    }
    result["runtime_seconds"] = float(time.perf_counter() - started)
    return result


def _coordinate_for_octant_latitude(octant: int, abs_b_deg: float) -> tuple[float, float]:
    x_sign = 1.0 if octant & 4 else -1.0
    y_sign = 1.0 if octant & 2 else -1.0
    z_sign = 1.0 if octant & 1 else -1.0
    longitude = np.arctan2(y_sign, x_sign)
    latitude = np.radians(abs_b_deg) * z_sign
    horizontal = np.cos(latitude) / np.sqrt(2.0)
    galactic = np.array([x_sign * horizontal, y_sign * horizontal, np.sin(latitude)])
    ra, dec = P0099._icrs_from_galactic_xyz(galactic)
    return float(ra), float(dec)


def _sample_from_rows(rows: list[dict[str, Any]]) -> dict[str, np.ndarray]:
    return {
        "source_id": np.asarray([row["source_id"] for row in rows], dtype=np.int64),
        "ra": np.asarray([row["ra"] for row in rows], dtype=float),
        "dec": np.asarray([row["dec"] for row in rows], dtype=float),
        "teff": np.asarray([row["teff"] for row in rows], dtype=float),
        "logg": np.asarray([row["logg"] for row in rows], dtype=float),
        "abundances": np.stack([row["abundances"] for row in rows]),
        "parallax_mas": np.asarray([row["parallax_mas"] for row in rows], dtype=float),
        "parallax_error_mas": np.asarray([row["parallax_error_mas"] for row in rows], dtype=float),
        "parallax_snr": np.asarray([row["parallax_snr"] for row in rows], dtype=float),
        "distance_proxy_pc": np.asarray([row["distance_proxy_pc"] for row in rows], dtype=float),
        "parallax_quality": np.ones(len(rows), dtype=bool),
        "octant": np.asarray([row["octant"] for row in rows], dtype=np.int8),
        "abs_b_deg": np.asarray([row["abs_b_deg"] for row in rows], dtype=float),
        "stratum": np.asarray([row["stratum"] for row in rows], dtype=np.int8),
        "shell": np.asarray([row["shell"] for row in rows], dtype=np.int8),
        "co_flags_zero": np.ones(len(rows), dtype=bool),
    }


def synthetic_survey_pair() -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    galah_rows: list[dict[str, Any]] = []
    apogee_rows: list[dict[str, Any]] = []
    offsets = np.array([0.02, 0.15, -0.02, 0.04, 0.05, 0.0, 0.0])
    source_id = 100_000
    representative_teff = (5250.0, 5750.0, 6150.0)
    representative_logg = (4.2, 4.6)
    representative_abs_b = (10.0, 30.0, 60.0)
    for octant in range(8):
        for shell, distance in ((0, 300.0), (1, 900.0)):
            for stratum in range(STRATUM_COUNT):
                tbin, rem = divmod(stratum, 6)
                gbin, bbin = divmod(rem, 3)
                abs_b = representative_abs_b[bbin]
                ra, dec = _coordinate_for_octant_latitude(octant, abs_b)
                for replicate in range(8):
                    positive = replicate < (2 if shell == 0 else 6)
                    abundance = np.zeros(len(P0069.ABUNDANCES), dtype=float)
                    if not positive:
                        abundance[1] = 0.20
                    parallax = 1000.0 / distance
                    row_common = {
                        "source_id": source_id,
                        "ra": ra,
                        "dec": dec,
                        "teff": representative_teff[tbin],
                        "logg": representative_logg[gbin],
                        "distance_proxy_pc": distance,
                        "parallax_mas": parallax,
                        "parallax_error_mas": parallax / 20.0,
                        "parallax_snr": 20.0,
                        "octant": octant,
                        "abs_b_deg": abs_b,
                        "stratum": stratum,
                        "shell": shell,
                        "abundances": abundance,
                    }
                    galah_rows.append(row_common)
                    apogee_rows.append({**row_common, "abundances": abundance + offsets})
                    source_id += 1
        # Donor pairs use high-S/N distances outside the two analysis shells.
        ra, dec = _coordinate_for_octant_latitude(octant, 30.0)
        for _replicate in range(10):
            abundance = np.zeros(len(P0069.ABUNDANCES), dtype=float)
            galah_rows.append({
                "source_id": source_id, "ra": ra, "dec": dec,
                "teff": 5750.0, "logg": 4.2, "distance_proxy_pc": 600.0,
                "parallax_mas": 1000.0 / 600.0, "parallax_error_mas": 1000.0 / 600.0 / 20.0,
                "parallax_snr": 20.0, "octant": octant, "abs_b_deg": 30.0,
                "stratum": regional_stratum_index(np.array([5750.0]), np.array([4.2]), np.array([30.0]))[0],
                "shell": -1, "abundances": abundance,
            })
            apogee_rows.append({
                "source_id": source_id, "ra": ra, "dec": dec,
                "teff": 5750.0, "logg": 4.2, "distance_proxy_pc": 600.0,
                "parallax_mas": 1000.0 / 600.0, "parallax_error_mas": 1000.0 / 600.0 / 20.0,
                "parallax_snr": 20.0, "octant": octant, "abs_b_deg": 30.0,
                "stratum": regional_stratum_index(np.array([5750.0]), np.array([4.2]), np.array([30.0]))[0],
                "shell": -1, "abundances": abundance + offsets,
            })
            source_id += 1
    return _sample_from_rows(galah_rows), _sample_from_rows(apogee_rows)


def self_test() -> dict[str, Any]:
    checks: list[str] = []
    broad = np.zeros((3, len(P0069.ABUNDANCES)), dtype=float)
    broad[0, 0] = 0.7
    broad[0, 1] = 0.5
    broad[0, 5:] = np.nan
    broad[1, 0] = 0.70001
    broad[2, 1] = 0.50001
    assert native_broad_support(broad).tolist() == [True, False, False]
    checks.append("separate native broad five-element support preserves exact P0069 edges")

    teff = np.array([5000.0, 5500.0, 6000.0, 6300.0, 4999.9])
    logg = np.array([4.0, 4.4, 4.8, 4.8, 4.4])
    abs_b = np.array([0.0, 20.0, 45.0, 90.0, 20.0])
    assert regional_stratum_index(teff, logg, abs_b).tolist() == [0, 10, 17, 17, -1]
    checks.append("native Teff/logg/absolute-latitude bins put ties higher and include final edges")

    distances = np.array([250.0, 499.999, 500.0, 750.0, 1249.999, 1250.0])
    parallax = 1000.0 / distances
    error = parallax / 15.0
    good, derived, snr = parallax_quality_distance(parallax, error)
    assert good.all() and np.allclose(derived, distances) and np.allclose(snr, 15.0)
    assert shell_index(derived).tolist() == [0, 0, -1, 1, 1, -1]
    bad, _, _ = parallax_quality_distance(np.array([4.0, 0.0, -1.0, 4.0]),
                                          np.array([0.0, 0.1, 0.1, 0.3]))
    assert bad.tolist() == [False, False, False, False]
    checks.append("positive parallax and error, inclusive S/N 15, inverse-mas distance proxy, shell edges")

    signs = np.array([[x, y, z] for x in (-1.0, 1.0) for y in (-1.0, 1.0) for z in (-1.0, 1.0)])
    ra, dec = P0099._icrs_from_galactic_xyz((signs / np.sqrt(3.0)).T)
    octants, abs_lat = galactic_octant_and_abs_latitude(ra, dec)
    assert set(octants.tolist()) == set(range(8)) and np.allclose(abs_lat, np.degrees(np.arcsin(1 / np.sqrt(3))))
    checks.append("each survey gets its own P0099 ICRS-to-Galactic octant and latitude")

    donor_keep = select_calibration_donors(
        np.array([101, 102, 103, 104]), np.array([1, 1, 0, 2]), np.array([1, 2, 0, 2]),
        0, {101, 103},
    )
    assert donor_keep.tolist() == [False, False, False, True]
    checks.append("held-out IDs and mismatched or held-out octant donors are strictly excluded")

    # Four-cell matching uses the minimum of all four survey-by-shell counts.
    # The helper receives distinct vectors for four cells. Construct each survey's
    # own pool sizes so stratum 0 is retained at weight 8 and stratum 1 is rejected.
    g_o = np.zeros(32, dtype=np.int8)
    g_s = np.array([0] * 15 + [1] * 17, dtype=np.int8)
    g_t = np.array([0] * 8 + [1] * 7 + [0] * 9 + [1] * 8, dtype=np.int8)
    a_o = np.zeros(35, dtype=np.int8)
    a_s = np.array([0] * 18 + [1] * 17, dtype=np.int8)
    a_t = np.array([0] * 10 + [1] * 8 + [0] * 8 + [1] * 9, dtype=np.int8)
    four_support = four_cell_common_support(g_o, g_s, g_t, a_o, a_s, a_t, 0)
    assert four_support["matched_strata"] == [0]
    assert four_support["matched_stratum_minimum_weights"] == {"0": 8}
    assert four_support["retained_pool_counts"] == {
        "galah_near": 8, "galah_far": 9, "apogee_near": 10, "apogee_far": 8,
    }
    checks.append("common four-cell strata use minimum count and retain all rows in shared strata")

    galah, apogee = synthetic_survey_pair()
    outcome = evaluate_overlap_regions(galah, apogee)
    assert outcome["status"] == "scored" and outcome["supported_octant_count"] == 8
    contrasts = outcome["equal_octant_near_minus_far_contrasts"]
    assert math.isclose(contrasts["galah_native"], -0.5, abs_tol=1e-12)
    assert math.isclose(contrasts["apogee_native"], 0.0, abs_tol=1e-12)
    assert math.isclose(contrasts["apogee_calibrated_to_galah"], -0.5, abs_tol=1e-12)
    assert math.isclose(contrasts["iron_galah_native"], 0.0, abs_tol=1e-12)
    assert outcome["registered_gate"]["passed"]
    assert outcome["exact_positive_unique_join"]["exact_positive_unique_gaia_matches"] == len(galah["source_id"])
    assert all(row["calibration_donor_count"] == 2086 for row in outcome["octants"])
    assert all(row["heldout_source_ids_explicitly_excluded_from_calibration"] for row in outcome["octants"])
    assert all(row["all_donors_same_octant_outside_fold"] for row in outcome["octants"])
    assert all(row["retained_denominators"] == {
        "galah_near": 144, "galah_far": 144, "apogee_near": 144, "apogee_far": 144,
        "matched_stratum_weight_sum_each_shell_and_survey": 144,
    } for row in outcome["octants"])
    assert all(row["heldout_source_overlap"]["shared_source_ids_near_cell"] == 144 for row in outcome["octants"])
    checks.append("synthetic cross-instrument contrast, donor transfer, overlap reporting and four-cell weights")

    bootstrap_a = P0099.paired_octant_bootstrap(
        np.full(8, -0.5), np.full(8, -0.5), np.zeros(8), BOOTSTRAP_DRAWS, BOOTSTRAP_SEED
    )
    bootstrap_b = P0099.paired_octant_bootstrap(
        np.full(8, -0.5), np.full(8, -0.5), np.zeros(8), BOOTSTRAP_DRAWS, BOOTSTRAP_SEED
    )
    assert bootstrap_a == bootstrap_b
    checks.append("20,000-draw paired octant bootstrap is deterministic at frozen seed")

    return {
        "protocol": PROTOCOL,
        "status": "synthetic_checks_passed",
        "synthetic_assertions": len(checks),
        "checks": checks,
        "real_catalog_rows_opened": False,
        "real_outcome_values_read": False,
        "real_scores_computed": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    mode.add_argument("--score", action="store_true", help="score pinned P-0069 survey releases")
    parser.add_argument("--galah", type=Path, default=GALAH_PATH)
    parser.add_argument("--apogee", type=Path, default=APOGEE_PATH)
    parser.add_argument("--manifest", type=Path, default=MANIFEST_PATH)
    args = parser.parse_args()
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else score(args.galah, args.apogee, args.manifest)
    except Exception as error:
        result = {
            "protocol": PROTOCOL,
            "status": "synthetic_check_failed" if args.self_test else "blocked_before_score",
            "reason": str(error),
            "real_scores_computed": False,
        }
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
