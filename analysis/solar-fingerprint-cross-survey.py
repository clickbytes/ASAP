#!/usr/bin/env python3
"""Frozen P-0069 paired GALAH DR4 / APOGEE DR17 abundance fingerprint.

``--schema-check`` reads pinned file hashes and FITS metadata only.
``--self-test`` uses synthetic arrays only.  ``--score`` is the separate real
catalogue path and reads only the columns in the committed input manifest.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_GALAH = ROOT / ".git" / "asap-session-inputs" / "galah-dr4-allstar.fits"
DEFAULT_APOGEE = ROOT / ".git" / "asap-session-inputs" / "apogee-dr17-allstarlite.fits"
DEFAULT_MANIFEST = ROOT / "research" / "solar-fingerprint-cross-survey-hashes.json"

GALAH_URL = (
    "https://cloud.datacentral.org.au/teamdata/GALAH/public/GALAH_DR4/"
    "catalogs/galah_dr4_allstar_240705.fits"
)
APOGEE_URL = (
    "https://data.sdss.org/sas/dr17/apogee/spectro/aspcap/dr17/"
    "synspec_rev1/allStarLite-dr17-synspec_rev1.fits"
)

# These are the only source columns read on the real scoring path.  Order is
# fixed so the manifest is a reviewable, explicit allowlist.
GALAH_PERMITTED = (
    "gaiadr3_source_id", "ra", "dec", "snr_px_ccd3", "flag_red", "flag_sp",
    "flag_sp_fit", "teff", "logg", "fe_h", "flag_fe_h", "mg_fe",
    "flag_mg_fe", "si_fe", "flag_si_fe", "ca_fe", "flag_ca_fe", "ni_fe",
    "flag_ni_fe", "c_fe", "flag_c_fe", "o_fe", "flag_o_fe",
)
APOGEE_PERMITTED = (
    "GAIAEDR3_SOURCE_ID", "RA", "DEC", "SNR", "ASPCAPFLAG", "TEFF", "LOGG",
    "FE_H", "FE_H_FLAG", "MG_FE", "MG_FE_FLAG", "SI_FE", "SI_FE_FLAG",
    "CA_FE", "CA_FE_FLAG", "NI_FE", "NI_FE_FLAG", "C_FE", "C_FE_FLAG",
    "O_FE", "O_FE_FLAG",
)

ABUNDANCES = ("fe_h", "mg_fe", "si_fe", "ca_fe", "ni_fe", "c_fe", "o_fe")
MAIN_ABUNDANCES = ABUNDANCES[:5]
CO_ABUNDANCES = ABUNDANCES
MAIN_WIDTHS = {"fe_h": 0.15, "mg_fe": 0.10, "si_fe": 0.10, "ca_fe": 0.10, "ni_fe": 0.10}
CO_WIDTHS = {**MAIN_WIDTHS, "c_fe": 0.10, "o_fe": 0.10}
ASPCAP_STAR_BAD_BIT = 23
MIN_HELDOUT_ROWS = 50
MIN_UNION_POSITIVE = 10
MIN_CALIBRATION_GAIN = 0.05
MIN_CALIBRATED_JACCARD = 0.60
MIN_IMPROVED_FOLDS = 3


class InputError(RuntimeError):
    """Raised when a pinned source or the frozen input schema is unavailable."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _source_spec(source_name: str) -> tuple[Path, str, tuple[str, ...]]:
    if source_name == "galah_dr4":
        return DEFAULT_GALAH, GALAH_URL, GALAH_PERMITTED
    if source_name == "apogee_dr17":
        return DEFAULT_APOGEE, APOGEE_URL, APOGEE_PERMITTED
    raise InputError(f"unknown P-0069 source {source_name!r}")


def _read_manifest(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise InputError(f"P-0069 input manifest is missing: {path}")
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise InputError(f"cannot read P-0069 input manifest: {exc}") from exc
    if manifest.get("protocol") != "P-0069":
        raise InputError("input manifest protocol must be P-0069")
    sources = manifest.get("sources")
    if not isinstance(sources, dict):
        raise InputError("input manifest must contain a sources object")
    expected_names = {"galah_dr4", "apogee_dr17"}
    if set(sources) != expected_names:
        raise InputError(f"input manifest sources must be exactly {sorted(expected_names)}")
    return manifest


def inspect_schema(path: Path, source_name: str, manifest: dict[str, Any]) -> dict[str, Any]:
    """Validate file identity and FITS header/schema without accessing row values."""
    _, expected_url, permitted = _source_spec(source_name)
    entry = manifest["sources"][source_name]
    if not isinstance(entry, dict):
        raise InputError(f"manifest entry {source_name} must be an object")
    if entry.get("file") != path.name:
        raise InputError(f"manifest filename mismatch for {source_name}: {entry.get('file')!r}")
    if entry.get("source_url") != expected_url:
        raise InputError(f"manifest source URL mismatch for {source_name}")
    if entry.get("permitted_columns") != list(permitted):
        raise InputError(f"manifest permitted_columns mismatch for {source_name}")
    expected_hash = entry.get("sha256")
    if not isinstance(expected_hash, str) or len(expected_hash) != 64:
        raise InputError(f"manifest SHA-256 missing or malformed for {source_name}")
    if not path.is_file():
        raise InputError(f"{source_name} FITS input is missing: {path}")

    digest = sha256_file(path)
    if digest.lower() != expected_hash.lower():
        raise InputError(f"{source_name} FITS SHA-256 mismatch: expected {expected_hash}, got {digest}")
    try:
        with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
            table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
            if table_hdu is None:
                raise InputError(f"{source_name} FITS has no binary table HDU")
            names = tuple(table_hdu.columns.names or ())
            missing = [name for name in permitted if name not in names]
            if missing:
                raise InputError(f"{source_name} FITS schema is missing permitted columns: {missing}")
            return {
                "source": source_name,
                "path": str(path.resolve()),
                "sha256": digest,
                "source_url": expected_url,
                "hdu_name": table_hdu.name,
                "row_count_from_header": int(table_hdu.header["NAXIS2"]),
                "column_count_from_header": int(table_hdu.header["TFIELDS"]),
                "permitted_columns": list(permitted),
                "permitted_column_units_from_header": {
                    name: table_hdu.columns[name].unit for name in permitted
                },
                "row_values_read": False,
            }
    except InputError:
        raise
    except Exception as exc:
        raise InputError(f"cannot inspect {source_name} FITS metadata: {exc}") from exc


def _read_column(data: Any, name: str, dtype: Any, source_name: str) -> np.ndarray:
    try:
        return np.asarray(data[name], dtype=dtype)
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        raise InputError(f"cannot read permitted {source_name} column {name}: {exc}") from exc


def duplicate_free_mask(ids: np.ndarray) -> tuple[np.ndarray, dict[str, int]]:
    """Exclude invalid IDs and every row of each repeated ID before quality cuts."""
    ids = np.asarray(ids, dtype=np.int64)
    positive = ids > 0
    values, counts = np.unique(ids[positive], return_counts=True)
    duplicate_ids = values[counts > 1]
    repeated_row = positive & np.isin(ids, duplicate_ids)
    keep = positive & ~repeated_row
    return keep, {
        "positive_id_rows": int(np.count_nonzero(positive)),
        "duplicate_id_values": int(duplicate_ids.size),
        "rows_with_duplicate_ids": int(np.count_nonzero(repeated_row)),
        "invalid_or_nonpositive_id_rows": int(ids.size - np.count_nonzero(positive)),
    }


def galah_quality_mask(columns: dict[str, np.ndarray]) -> np.ndarray:
    n = int(columns["gaiadr3_source_id"].size)
    finite_sky = (
        np.isfinite(columns["ra"]) & (columns["ra"] >= 0.0) & (columns["ra"] < 360.0)
        & np.isfinite(columns["dec"]) & (columns["dec"] >= -90.0) & (columns["dec"] <= 90.0)
    )
    finite_class = np.isfinite(columns["teff"]) & np.isfinite(columns["logg"])
    flags_zero = np.ones(n, dtype=bool)
    for name in ("flag_red", "flag_sp", "flag_sp_fit", "flag_fe_h", "flag_mg_fe",
                 "flag_si_fe", "flag_ca_fe", "flag_ni_fe"):
        flags_zero &= columns[name] == 0
    return (
        finite_sky & finite_class & np.isfinite(columns["snr_px_ccd3"])
        & (columns["snr_px_ccd3"] > 30.0) & flags_zero
    )


def galah_co_flag_mask(columns: dict[str, np.ndarray]) -> np.ndarray:
    return (columns["flag_c_fe"] == 0) & (columns["flag_o_fe"] == 0)


def apogee_quality_mask(columns: dict[str, np.ndarray]) -> np.ndarray:
    n = int(columns["GAIAEDR3_SOURCE_ID"].size)
    finite_sky = (
        np.isfinite(columns["RA"]) & (columns["RA"] >= 0.0) & (columns["RA"] < 360.0)
        & np.isfinite(columns["DEC"]) & (columns["DEC"] >= -90.0) & (columns["DEC"] <= 90.0)
    )
    finite_class = np.isfinite(columns["TEFF"]) & np.isfinite(columns["LOGG"])
    flags_zero = np.ones(n, dtype=bool)
    for name in ("FE_H_FLAG", "MG_FE_FLAG", "SI_FE_FLAG", "CA_FE_FLAG", "NI_FE_FLAG"):
        flags_zero &= columns[name] == 0
    star_bad = (columns["ASPCAPFLAG"].astype(np.uint64) & np.uint64(1 << ASPCAP_STAR_BAD_BIT)) != 0
    return (
        finite_sky & finite_class & np.isfinite(columns["SNR"]) & (columns["SNR"] >= 70.0)
        & ~star_bad & flags_zero
    )


def apogee_co_flag_mask(columns: dict[str, np.ndarray]) -> np.ndarray:
    return (columns["C_FE_FLAG"] == 0) & (columns["O_FE_FLAG"] == 0)


def _read_galah(path: Path) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
        if table_hdu is None:
            raise InputError("GALAH FITS has no binary table HDU")
        data = table_hdu.data
        raw: dict[str, np.ndarray] = {
            "gaiadr3_source_id": _read_column(data, "gaiadr3_source_id", np.int64, "GALAH"),
            "ra": _read_column(data, "ra", float, "GALAH"),
            "dec": _read_column(data, "dec", float, "GALAH"),
            "snr_px_ccd3": _read_column(data, "snr_px_ccd3", float, "GALAH"),
            "teff": _read_column(data, "teff", float, "GALAH"),
            "logg": _read_column(data, "logg", float, "GALAH"),
        }
        for name in ABUNDANCES:
            raw[name] = _read_column(data, name, float, "GALAH")
        for name in ("flag_red", "flag_sp", "flag_sp_fit", "flag_fe_h", "flag_mg_fe",
                     "flag_si_fe", "flag_ca_fe", "flag_ni_fe", "flag_c_fe", "flag_o_fe"):
            raw[name] = _read_column(data, name, np.int64, "GALAH")
    lengths = {array.size for array in raw.values()}
    if len(lengths) != 1:
        raise InputError("GALAH permitted columns have inconsistent row counts")
    unique, duplicate_info = duplicate_free_mask(raw["gaiadr3_source_id"])
    quality = galah_quality_mask(raw)
    co_flags = galah_co_flag_mask(raw)
    keep = unique & quality
    retained = {
        "source_id": raw["gaiadr3_source_id"][keep],
        "ra": raw["ra"][keep],
        "dec": raw["dec"][keep],
        "teff": raw["teff"][keep],
        "logg": raw["logg"][keep],
        "abundances": np.column_stack([raw[name][keep] for name in ABUNDANCES]),
        "co_flags_zero": co_flags[keep],
    }
    return retained, {
        "input_rows": int(raw["gaiadr3_source_id"].size),
        **duplicate_info,
        "quality_rejected_after_id_gate": int(np.count_nonzero(unique & ~quality)),
        "retained_after_id_and_quality": int(np.count_nonzero(keep)),
        "co_flag_rejected_after_main_quality": int(np.count_nonzero(unique & quality & ~co_flags)),
        "galah_quality_definition": "SNR CCD3 > 30; flag_red, flag_sp, flag_sp_fit and Fe/Mg/Si/Ca/Ni flags equal zero; C/O flags gate only the secondary C/O support",
    }


def _read_apogee(path: Path) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
        if table_hdu is None:
            raise InputError("APOGEE FITS has no binary table HDU")
        data = table_hdu.data
        raw: dict[str, np.ndarray] = {
            "GAIAEDR3_SOURCE_ID": _read_column(data, "GAIAEDR3_SOURCE_ID", np.int64, "APOGEE"),
            "RA": _read_column(data, "RA", float, "APOGEE"),
            "DEC": _read_column(data, "DEC", float, "APOGEE"),
            "SNR": _read_column(data, "SNR", float, "APOGEE"),
            "ASPCAPFLAG": _read_column(data, "ASPCAPFLAG", np.uint64, "APOGEE"),
            "TEFF": _read_column(data, "TEFF", float, "APOGEE"),
            "LOGG": _read_column(data, "LOGG", float, "APOGEE"),
        }
        for name in ("FE_H", "MG_FE", "SI_FE", "CA_FE", "NI_FE", "C_FE", "O_FE"):
            raw[name] = _read_column(data, name, float, "APOGEE")
        for name in ("FE_H_FLAG", "MG_FE_FLAG", "SI_FE_FLAG", "CA_FE_FLAG", "NI_FE_FLAG",
                     "C_FE_FLAG", "O_FE_FLAG"):
            raw[name] = _read_column(data, name, np.int64, "APOGEE")
    lengths = {array.size for array in raw.values()}
    if len(lengths) != 1:
        raise InputError("APOGEE permitted columns have inconsistent row counts")
    unique, duplicate_info = duplicate_free_mask(raw["GAIAEDR3_SOURCE_ID"])
    quality = apogee_quality_mask(raw)
    co_flags = apogee_co_flag_mask(raw)
    keep = unique & quality
    retained = {
        "source_id": raw["GAIAEDR3_SOURCE_ID"][keep],
        "ra": raw["RA"][keep],
        "dec": raw["DEC"][keep],
        "teff": raw["TEFF"][keep],
        "logg": raw["LOGG"][keep],
        "abundances": np.column_stack([
            raw[name][keep] for name in ("FE_H", "MG_FE", "SI_FE", "CA_FE", "NI_FE", "C_FE", "O_FE")
        ]),
        "co_flags_zero": co_flags[keep],
    }
    return retained, {
        "input_rows": int(raw["GAIAEDR3_SOURCE_ID"].size),
        **duplicate_info,
        "quality_rejected_after_id_gate": int(np.count_nonzero(unique & ~quality)),
        "retained_after_id_and_quality": int(np.count_nonzero(keep)),
        "co_flag_rejected_after_main_quality": int(np.count_nonzero(unique & quality & ~co_flags)),
        "apogee_quality_definition": "SNR >= 70; ASPCAP STAR_BAD bit 23 clear; Fe/Mg/Si/Ca/Ni flags equal zero; C/O flags gate only the secondary C/O support; STARFLAG unused",
    }


def exact_join(galah: dict[str, np.ndarray], apogee: dict[str, np.ndarray]) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    ids, galah_idx, apogee_idx = np.intersect1d(
        galah["source_id"], apogee["source_id"], assume_unique=True, return_indices=True
    )
    aligned = {
        "source_id": ids.astype(np.int64, copy=False),
        "galah": {name: galah[name][galah_idx] for name in ("ra", "dec", "teff", "logg", "abundances", "co_flags_zero")},
        "apogee": {name: apogee[name][apogee_idx] for name in ("ra", "dec", "teff", "logg", "abundances", "co_flags_zero")},
    }
    return aligned, {
        "galah_quality_rows": int(galah["source_id"].size),
        "apogee_quality_rows": int(apogee["source_id"].size),
        "exact_positive_unique_gaia_matches": int(ids.size),
        "galah_unmatched_quality_rows": int(galah["source_id"].size - ids.size),
        "apogee_unmatched_quality_rows": int(apogee["source_id"].size - ids.size),
        "join_key": "exact signed 64-bit positive Gaia DR3 source ID",
    }


def broad_support(galah_values: np.ndarray, apogee_values: np.ndarray, include_co: bool) -> np.ndarray:
    count = galah_values.shape[0]
    columns = range(7) if include_co else range(5)
    indexes = np.asarray(list(columns), dtype=int)
    g = galah_values[:, indexes]
    a = apogee_values[:, indexes]
    finite = np.all(np.isfinite(g), axis=1) & np.all(np.isfinite(a), axis=1)
    fe = (np.abs(g[:, 0]) <= 0.7) & (np.abs(a[:, 0]) <= 0.7)
    other = (
        np.all(np.abs(g[:, 1:]) <= 0.5, axis=1)
        & np.all(np.abs(a[:, 1:]) <= 0.5, axis=1)
    )
    if finite.size != count:
        raise InputError("abundance support mask has inconsistent size")
    return finite & fe & other


def tracer_mask(aligned: dict[str, Any], tracer: str) -> np.ndarray:
    galah = aligned["galah"]
    apogee = aligned["apogee"]
    if tracer == "dwarfs":
        ranges = ((5000.0, 6300.0, 4.0, 4.8), (5000.0, 6300.0, 4.0, 4.8))
    elif tracer == "giants":
        ranges = ((4000.0, 5200.0, 1.5, 3.3), (4000.0, 5200.0, 1.5, 3.3))
    else:
        raise ValueError(f"unknown tracer class {tracer!r}")
    result = np.ones(aligned["source_id"].size, dtype=bool)
    for survey, (teff_min, teff_max, logg_min, logg_max) in zip((galah, apogee), ranges):
        result &= (
            np.isfinite(survey["teff"]) & np.isfinite(survey["logg"])
            & (survey["teff"] >= teff_min) & (survey["teff"] <= teff_max)
            & (survey["logg"] >= logg_min) & (survey["logg"] <= logg_max)
        )
    return result


def ra_quartile_cuts(ra: np.ndarray) -> np.ndarray:
    ra = np.asarray(ra, dtype=float)
    if ra.ndim != 1 or ra.size == 0 or not np.all(np.isfinite(ra)):
        raise ValueError("RA quartiles require a nonempty finite vector")
    return np.quantile(ra, (0.25, 0.50, 0.75), method="linear")


def assign_ra_quartiles(ra: np.ndarray, cuts: np.ndarray) -> np.ndarray:
    """Half-open intervals; every exact cut tie goes to the higher interval."""
    return np.searchsorted(np.asarray(cuts, dtype=float), np.asarray(ra, dtype=float), side="right").astype(np.int8)


def average_ranks(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(values.size, dtype=float)
    start = 0
    while start < values.size:
        stop = start + 1
        while stop < values.size and values[order[stop]] == values[order[start]]:
            stop += 1
        ranks[order[start:stop]] = ((start + 1) + stop) / 2.0
        start = stop
    return ranks


def spearman(left: np.ndarray, right: np.ndarray) -> float | None:
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    if left.ndim != 1 or right.ndim != 1 or left.size != right.size:
        raise ValueError("Spearman inputs must be equal-length vectors")
    if left.size < 2 or np.all(left == left[0]) or np.all(right == right[0]):
        return None
    return float(np.corrcoef(average_ranks(left), average_ranks(right))[0, 1])


def _label(values: np.ndarray, names: tuple[str, ...]) -> np.ndarray:
    indexes = np.asarray([ABUNDANCES.index(name) for name in names], dtype=int)
    widths = np.asarray([MAIN_WIDTHS.get(name, CO_WIDTHS.get(name)) for name in names], dtype=float)
    return np.all(np.abs(values[:, indexes]) <= widths, axis=1)


def _normalized_distance(values: np.ndarray, names: tuple[str, ...]) -> np.ndarray:
    indexes = np.asarray([ABUNDANCES.index(name) for name in names], dtype=int)
    widths = np.asarray([MAIN_WIDTHS.get(name, CO_WIDTHS.get(name)) for name in names], dtype=float)
    return np.sqrt(np.sum((values[:, indexes] / widths) ** 2, axis=1))


def _jaccard(left: np.ndarray, right: np.ndarray) -> float | None:
    union = int(np.count_nonzero(left | right))
    if union == 0:
        return None
    return float(np.count_nonzero(left & right) / union)


def _outcome_metrics(
    galah: np.ndarray,
    apogee_raw: np.ndarray,
    apogee_calibrated: np.ndarray,
    names: tuple[str, ...],
) -> dict[str, Any]:
    if galah.shape[0] == 0:
        return {
            "coordinates": list(names),
            "heldout_rows": 0,
            "status": "empty held-out quartile",
            "label_rates": None,
            "jaccard": {"raw": None, "calibrated": None},
            "disagreement_orientation": None,
            "union_positive_counts": {"raw": 0, "calibrated": 0},
            "per_element_residuals": None,
            "spearman_normalized_distance_to_solar_box_center": {"raw": None, "calibrated": None},
            "support_gate": {
                "minimum_heldout_rows": MIN_HELDOUT_ROWS,
                "minimum_union_positive_per_comparison": MIN_UNION_POSITIVE,
                "passes": False,
            },
        }
    galah_label = _label(galah, names)
    raw_label = _label(apogee_raw, names)
    calibrated_label = _label(apogee_calibrated, names)
    raw_union = int(np.count_nonzero(galah_label | raw_label))
    calibrated_union = int(np.count_nonzero(galah_label | calibrated_label))
    residuals: dict[str, Any] = {}
    for name in names:
        index = ABUNDANCES.index(name)
        raw_delta = apogee_raw[:, index] - galah[:, index]
        calibrated_delta = apogee_calibrated[:, index] - galah[:, index]
        residuals[name] = {
            "raw_mean_apogee_minus_galah_dex": float(np.mean(raw_delta)),
            "raw_median_apogee_minus_galah_dex": float(np.median(raw_delta)),
            "raw_rmse_dex": float(np.sqrt(np.mean(raw_delta * raw_delta))),
            "calibrated_mean_apogee_minus_galah_dex": float(np.mean(calibrated_delta)),
            "calibrated_median_apogee_minus_galah_dex": float(np.median(calibrated_delta)),
            "calibrated_rmse_dex": float(np.sqrt(np.mean(calibrated_delta * calibrated_delta))),
        }
    galah_distance = _normalized_distance(galah, names)
    raw_distance = _normalized_distance(apogee_raw, names)
    calibrated_distance = _normalized_distance(apogee_calibrated, names)
    return {
        "coordinates": list(names),
        "heldout_rows": int(galah.shape[0]),
        "label_rates": {
            "galah": float(np.mean(galah_label)),
            "apogee_raw": float(np.mean(raw_label)),
            "apogee_calibrated": float(np.mean(calibrated_label)),
        },
        "jaccard": {
            "raw": _jaccard(galah_label, raw_label),
            "calibrated": _jaccard(galah_label, calibrated_label),
        },
        "disagreement_orientation": {
            "galah_positive_apogee_negative_raw": int(np.count_nonzero(galah_label & ~raw_label)),
            "galah_negative_apogee_positive_raw": int(np.count_nonzero(~galah_label & raw_label)),
            "galah_positive_apogee_negative_calibrated": int(np.count_nonzero(galah_label & ~calibrated_label)),
            "galah_negative_apogee_positive_calibrated": int(np.count_nonzero(~galah_label & calibrated_label)),
        },
        "union_positive_counts": {"raw": raw_union, "calibrated": calibrated_union},
        "per_element_residuals": residuals,
        "spearman_normalized_distance_to_solar_box_center": {
            "raw": spearman(galah_distance, raw_distance),
            "calibrated": spearman(galah_distance, calibrated_distance),
        },
        "support_gate": {
            "minimum_heldout_rows": MIN_HELDOUT_ROWS,
            "minimum_union_positive_per_comparison": MIN_UNION_POSITIVE,
            "passes": bool(galah.shape[0] >= MIN_HELDOUT_ROWS and
                            raw_union >= MIN_UNION_POSITIVE and
                            calibrated_union >= MIN_UNION_POSITIVE),
        },
    }


def _median_offsets(
    galah: np.ndarray,
    apogee: np.ndarray,
    train: np.ndarray,
    calibration_names: tuple[str, ...],
) -> np.ndarray:
    if not np.any(train):
        return np.full(len(ABUNDANCES), np.nan, dtype=float)
    offsets = np.zeros(len(ABUNDANCES), dtype=float)
    for name in calibration_names:
        index = ABUNDANCES.index(name)
        offsets[index] = float(np.median(galah[train, index] - apogee[train, index]))
    return offsets


def evaluate_support(
    galah: np.ndarray,
    apogee: np.ndarray,
    apogee_ra: np.ndarray,
    outcomes: dict[str, tuple[str, ...]],
    calibration_names: tuple[str, ...] = ABUNDANCES,
) -> dict[str, Any]:
    """Fit each median offset on three RA folds and evaluate its held-out fold."""
    count = int(galah.shape[0])
    if galah.shape != apogee.shape or galah.ndim != 2 or galah.shape[1] != len(ABUNDANCES):
        raise ValueError("paired abundance matrices must have matching rows and seven columns")
    if apogee_ra.size != count:
        raise ValueError("APOGEE RA length does not match abundance rows")
    if count == 0:
        return {"eligible_pairs": 0, "status": "no complete common-support pairs", "outcomes": {}}

    cuts = ra_quartile_cuts(apogee_ra)
    folds = assign_ra_quartiles(apogee_ra, cuts)
    fold_results: list[dict[str, Any]] = []
    for fold_id in range(4):
        heldout = folds == fold_id
        train = ~heldout
        offsets = _median_offsets(galah, apogee, train, calibration_names)
        if not np.all(np.isfinite(offsets)):
            fold_results.append({
                "fold": fold_id,
                "heldout_rows": int(np.count_nonzero(heldout)),
                "training_rows": int(np.count_nonzero(train)),
                "status": "blocked: empty calibration training set",
            })
            continue
        calibrated = apogee[heldout] + offsets
        outcomes_this_fold: dict[str, Any] = {}
        for outcome_name, names in outcomes.items():
            outcomes_this_fold[outcome_name] = _outcome_metrics(
                galah[heldout], apogee[heldout], calibrated, names
            )
        fold_results.append({
            "fold": fold_id,
            "apogee_ra_interval_deg": {
                "lower_cut": None if fold_id == 0 else float(cuts[fold_id - 1]),
                "upper_cut": None if fold_id == 3 else float(cuts[fold_id]),
                "lower_inclusive": True,
                "cut_ties_assigned_to_higher_interval": True,
            },
            "heldout_rows": int(np.count_nonzero(heldout)),
            "training_rows": int(np.count_nonzero(train)),
            "training_pair_median_galah_minus_apogee_offsets_dex": {
                name: float(offsets[ABUNDANCES.index(name)]) for name in calibration_names
            },
            "outcomes": outcomes_this_fold,
        })

    outcome_summary: dict[str, Any] = {}
    for outcome_name in outcomes:
        raw_values: list[float] = []
        calibrated_values: list[float] = []
        gate_values: list[bool] = []
        improved = 0
        for fold in fold_results:
            metrics = fold.get("outcomes", {}).get(outcome_name)
            if metrics is None:
                gate_values.append(False)
                continue
            raw = metrics["jaccard"]["raw"]
            calibrated_value = metrics["jaccard"]["calibrated"]
            if raw is not None and calibrated_value is not None:
                raw_values.append(raw)
                calibrated_values.append(calibrated_value)
                improved += int(calibrated_value > raw)
            gate_values.append(bool(metrics["support_gate"]["passes"]))
        equal_raw = float(np.mean(raw_values)) if len(raw_values) == 4 else None
        equal_calibrated = float(np.mean(calibrated_values)) if len(calibrated_values) == 4 else None
        improvement = (
            equal_calibrated - equal_raw
            if equal_raw is not None and equal_calibrated is not None else None
        )
        outcome_summary[outcome_name] = {
            "equal_fold_jaccard_raw": equal_raw,
            "equal_fold_jaccard_calibrated": equal_calibrated,
            "equal_fold_jaccard_improvement": improvement,
            "calibrated_better_fold_count": int(improved),
            "all_four_fold_support_gates_pass": bool(len(gate_values) == 4 and all(gate_values)),
            "fold_values_complete": bool(len(raw_values) == 4),
        }
    return {
        "eligible_pairs": count,
        "ra_quartile_method": "linear quantiles at 0.25, 0.50, 0.75; exact ties enter higher interval",
        "apogee_ra_quartile_cuts_deg": [float(value) for value in cuts],
        "outcomes": outcome_summary,
        "folds": fold_results,
    }


def run_analysis(galah_path: Path, apogee_path: Path, manifest_path: Path) -> dict[str, Any]:
    manifest = _read_manifest(manifest_path)
    galah_schema = inspect_schema(galah_path, "galah_dr4", manifest)
    apogee_schema = inspect_schema(apogee_path, "apogee_dr17", manifest)
    galah, galah_selection = _read_galah(galah_path)
    apogee, apogee_selection = _read_apogee(apogee_path)
    aligned, join = exact_join(galah, apogee)

    results: dict[str, Any] = {}
    for tracer in ("dwarfs", "giants"):
        tracer_selected = tracer_mask(aligned, tracer)
        g_values = aligned["galah"]["abundances"]
        a_values = aligned["apogee"]["abundances"]
        main_support = tracer_selected & broad_support(g_values, a_values, include_co=False)
        co_flag_pass = aligned["galah"]["co_flags_zero"] & aligned["apogee"]["co_flags_zero"]
        co_support = tracer_selected & co_flag_pass & broad_support(g_values, a_values, include_co=True)
        main = evaluate_support(
            g_values[main_support], a_values[main_support], aligned["apogee"]["ra"][main_support],
            {"iron_only": ("fe_h",), "multi_element": tuple(MAIN_ABUNDANCES)},
            calibration_names=tuple(MAIN_ABUNDANCES),
        )
        secondary = evaluate_support(
            g_values[co_support], a_values[co_support], aligned["apogee"]["ra"][co_support],
            {"multi_element_plus_c_o": tuple(CO_ABUNDANCES)},
            calibration_names=tuple(CO_ABUNDANCES),
        )
        primary = main["outcomes"].get("multi_element", {})
        gain = primary.get("equal_fold_jaccard_improvement")
        calibrated_jaccard = primary.get("equal_fold_jaccard_calibrated")
        improvement_count = primary.get("calibrated_better_fold_count", 0)
        support_ok = primary.get("all_four_fold_support_gates_pass", False)
        material_gate = bool(
            support_ok and gain is not None and gain >= MIN_CALIBRATION_GAIN
            and calibrated_jaccard is not None and calibrated_jaccard >= MIN_CALIBRATED_JACCARD
            and improvement_count >= MIN_IMPROVED_FOLDS
        ) if tracer == "dwarfs" else None
        results[tracer] = {
            "tracer_definition": (
                "Both surveys: 5000 <= Teff <= 6300 K and 4.0 <= logg <= 4.8"
                if tracer == "dwarfs" else
                "Both surveys: 4000 <= Teff <= 5200 K and 1.5 <= logg <= 3.3"
            ),
            "common_main_support": {
                "pairs_before_support": int(np.count_nonzero(tracer_selected)),
                "pairs_after_raw_finite_broad_support": int(np.count_nonzero(main_support)),
                "support": "both surveys finite; |[Fe/H]| <= 0.7 and |[Mg,Si,Ca,Ni/Fe]| <= 0.5 dex on raw values",
                **main,
            },
            "carbon_oxygen_secondary_support": {
                "pairs_after_raw_finite_broad_support": int(np.count_nonzero(co_support)),
                "exclusions_relative_to_main_support": int(np.count_nonzero(main_support & ~co_support)),
                "support": "main support plus zero C/O abundance flags and finite raw [C/Fe] and [O/Fe] in [-0.5,+0.5] dex in both surveys",
                **secondary,
            },
            "material_calibration_gain_gate": material_gate,
        }

    return {
        "protocol": "P-0069",
        "scope": "paired chemical proxy agreement only; age, planet and physical-membership outcomes are not read",
        "input_metadata": {"galah_dr4": galah_schema, "apogee_dr17": apogee_schema},
        "selection_counts": {"galah": galah_selection, "apogee": apogee_selection, "join": join},
        "quality_masks": {
            "galah": "SNR CCD3 > 30, zero flag_red/flag_sp/flag_sp_fit and all selected abundance flags",
            "apogee": "SNR >= 70, ASPCAP STAR_BAD bit 23 clear, zero selected abundance flags; STARFLAG unused",
            "duplicates": "all copies of repeated or nonpositive Gaia IDs removed before quality selection",
        },
        "calibration": "Per coordinate, median training-pair GALAH minus APOGEE; apply once to held-out APOGEE values only",
        "solar_box_distance": "Euclidean norm of coordinates divided by each label's frozen Solar-box half-widths",
        "dwarf_material_gain_gate_definition": {
            "primary_outcome": "dwarf common-support four-element multi_element label",
            "minimum_equal_fold_jaccard_improvement": MIN_CALIBRATION_GAIN,
            "minimum_equal_fold_calibrated_jaccard": MIN_CALIBRATED_JACCARD,
            "minimum_folds_improved": MIN_IMPROVED_FOLDS,
            "support_gate_required_in_all_four_folds": True,
        },
        "tracers": results,
        "interpretation_limits": [
            "The result measures agreement on a measured multivariate chemical proxy, not age, formation history or a Solar-neighborhood membership probability.",
            "GALAH and APOGEE have different selections and share possible calibration lineage; neither is physical ground truth.",
            "Training-pair offsets remove coordinate medians only and do not establish an absolute Solar abundance scale.",
        ],
    }


def self_test() -> dict[str, Any]:
    checks: list[str] = []

    duplicate_mask, duplicate_counts = duplicate_free_mask(np.array([11, 12, 12, 0, -4, 13], dtype=np.int64))
    assert duplicate_mask.tolist() == [True, False, False, False, False, True]
    assert duplicate_counts["duplicate_id_values"] == 1 and duplicate_counts["rows_with_duplicate_ids"] == 2
    checks.append("all copies of duplicate IDs and invalid IDs removed before quality selection")

    galah_synthetic = {
        "gaiadr3_source_id": np.array([1, 2, 3, 4], dtype=np.int64),
        "ra": np.array([10.0, 20.0, 30.0, 40.0]),
        "dec": np.zeros(4),
        "snr_px_ccd3": np.array([30.0, 31.0, 40.0, 50.0]),
        "teff": np.full(4, 5600.0),
        "logg": np.full(4, 4.3),
    }
    for flag in ("flag_red", "flag_sp", "flag_sp_fit", "flag_fe_h", "flag_mg_fe", "flag_si_fe",
                 "flag_ca_fe", "flag_ni_fe", "flag_c_fe", "flag_o_fe"):
        galah_synthetic[flag] = np.zeros(4, dtype=np.int64)
    galah_synthetic["flag_o_fe"][3] = 1
    assert galah_quality_mask(galah_synthetic).tolist() == [False, True, True, True]
    assert galah_co_flag_mask(galah_synthetic).tolist() == [True, True, True, False]
    checks.append("GALAH strict CCD3 SNR and main-element zero flags; C/O flags gate secondary support only")

    apogee_synthetic = {
        "GAIAEDR3_SOURCE_ID": np.array([1, 2, 3, 4], dtype=np.int64),
        "RA": np.array([10.0, 20.0, 30.0, 40.0]),
        "DEC": np.zeros(4),
        "SNR": np.array([70.0, 69.9, 80.0, 90.0]),
        "TEFF": np.full(4, 5600.0),
        "LOGG": np.full(4, 4.3),
        "ASPCAPFLAG": np.array([0, 0, 1 << ASPCAP_STAR_BAD_BIT, 1 << 5], dtype=np.uint64),
    }
    for flag in ("FE_H_FLAG", "MG_FE_FLAG", "SI_FE_FLAG", "CA_FE_FLAG", "NI_FE_FLAG", "C_FE_FLAG", "O_FE_FLAG"):
        apogee_synthetic[flag] = np.zeros(4, dtype=np.int64)
    assert apogee_quality_mask(apogee_synthetic).tolist() == [True, False, False, True]
    assert apogee_co_flag_mask(apogee_synthetic).tolist() == [True, True, True, True]
    apogee_synthetic["O_FE_FLAG"][3] = 1
    assert apogee_quality_mask(apogee_synthetic)[3] and not apogee_co_flag_mask(apogee_synthetic)[3]
    checks.append("APOGEE SNR >= 70 and STAR_BAD bit 23 only; C/O flags secondary; unrelated ASPCAP bits and STARFLAG unused")

    assert assign_ra_quartiles(np.array([9.0, 10.0, 20.0, 30.0, 31.0]), np.array([10.0, 20.0, 30.0])).tolist() == [0, 1, 2, 3, 3]
    checks.append("exact RA cut ties enter the higher quartile")

    n = 240
    ra = np.linspace(0.0, 359.0, n)
    galah_values = np.zeros((n, len(ABUNDANCES)), dtype=float)
    galah_values[:, 0] = np.linspace(0.125, 0.145, n)
    galah_values[:, 1] = np.linspace(-0.02, 0.02, n)
    galah_values[:, 2] = np.linspace(0.01, 0.03, n)
    galah_values[:, 3] = np.linspace(-0.03, 0.01, n)
    galah_values[:, 4] = np.linspace(0.02, 0.04, n)
    galah_values[:, 5] = np.linspace(-0.01, 0.01, n)
    galah_values[:, 6] = np.linspace(0.0, 0.02, n)
    expected_raw_offsets = np.array([0.06, -0.02, 0.03, -0.01, 0.04, 0.05, -0.03])
    apogee_values = galah_values + expected_raw_offsets
    evaluated = evaluate_support(
        galah_values, apogee_values, ra,
        {"iron_only": ("fe_h",), "multi_element": tuple(MAIN_ABUNDANCES),
         "multi_element_plus_c_o": tuple(CO_ABUNDANCES)},
    )
    checks.append("240-pair synthetic four-fold evaluation with fixed coordinate offsets")
    assert len(evaluated["folds"]) == 4 and all(row["heldout_rows"] == 60 for row in evaluated["folds"])
    for row in evaluated["folds"]:
        offsets = row["training_pair_median_galah_minus_apogee_offsets_dex"]
        assert np.allclose([offsets[name] for name in ABUNDANCES], -expected_raw_offsets, atol=1e-12)
    assert evaluated["outcomes"]["multi_element"]["equal_fold_jaccard_improvement"] == 1.0
    assert evaluated["outcomes"]["multi_element"]["calibrated_better_fold_count"] == 4
    assert evaluated["outcomes"]["multi_element"]["all_four_fold_support_gates_pass"]
    checks.append("training-only medians recover known offsets and held-out labels improve without leakage")

    main_galah = galah_values.copy()
    main_apogee = apogee_values.copy()
    main_galah[:25, 5:] = np.nan
    main_apogee[:25, 5:] = np.nan
    assert np.all(broad_support(main_galah, main_apogee, include_co=False))
    assert np.count_nonzero(broad_support(main_galah, main_apogee, include_co=True)) == n - 25
    main_only_evaluation = evaluate_support(
        main_galah, main_apogee, ra,
        {"multi_element": tuple(MAIN_ABUNDANCES)},
        calibration_names=tuple(MAIN_ABUNDANCES),
    )
    assert main_only_evaluation["outcomes"]["multi_element"]["all_four_fold_support_gates_pass"]
    checks.append("primary support and calibration remain valid when secondary-only C/O values are missing")

    heldout_changed = galah_values.copy()
    cuts = ra_quartile_cuts(ra)
    folds = assign_ra_quartiles(ra, cuts)
    heldout_changed[folds == 0, 0] += 0.25
    original_offsets = _median_offsets(galah_values, apogee_values, folds != 0, tuple(ABUNDANCES))
    changed_offsets = _median_offsets(heldout_changed, apogee_values, folds != 0, tuple(ABUNDANCES))
    assert np.array_equal(original_offsets, changed_offsets)
    checks.append("held-out GALAH changes cannot influence its fold's calibration medians")

    tied_ra = np.zeros(n, dtype=float)
    tied_evaluation = evaluate_support(
        galah_values, apogee_values, tied_ra,
        {"multi_element": tuple(MAIN_ABUNDANCES)},
        calibration_names=tuple(MAIN_ABUNDANCES),
    )
    assert not tied_evaluation["outcomes"]["multi_element"]["all_four_fold_support_gates_pass"]
    checks.append("collapsed RA quartiles report failed support gates without emitting nonfinite JSON values")

    assert spearman(np.array([1.0, 1.0, 2.0]), np.array([2.0, 2.0, 4.0])) == 1.0
    assert spearman(np.ones(4), np.arange(4.0)) is None
    checks.append("Spearman uses average tie ranks and returns undefined for a constant distance")

    return {
        "protocol": "P-0069",
        "self_test": "passed",
        "synthetic_assertions": checks,
        "native_fits_headers_opened": False,
        "real_row_values_read": False,
        "real_score_run": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic checks only")
    modes.add_argument("--schema-check", action="store_true", help="check pinned hashes and FITS headers only")
    modes.add_argument("--score", action="store_true", help="run frozen aggregate-only paired catalogue comparison")
    parser.add_argument("--galah", type=Path, default=DEFAULT_GALAH)
    parser.add_argument("--apogee", type=Path, default=DEFAULT_APOGEE)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    args = parser.parse_args()
    if args.self_test:
        result = self_test()
    elif args.schema_check:
        manifest = _read_manifest(args.manifest)
        result = {
            "protocol": "P-0069",
            "scope": "input SHA-256 and FITS schema metadata only; no row values read",
            "sources": {
                "galah_dr4": inspect_schema(args.galah, "galah_dr4", manifest),
                "apogee_dr17": inspect_schema(args.apogee, "apogee_dr17", manifest),
            },
            "real_score_run": False,
        }
    else:
        result = run_analysis(args.galah, args.apogee, args.manifest)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
