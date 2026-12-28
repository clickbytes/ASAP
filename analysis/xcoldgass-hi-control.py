#!/usr/bin/env python3
"""Exploratory xGASS-low H I and xCOLD GASS CO/O3N2 join.

Default mode reads four local FITS catalogues and emits aggregate descriptions
only. ``--schema-check`` reads FITS headers only; ``--self-test`` uses an
in-memory synthetic fixture and never opens catalogue rows. This is a
one-epoch, sample-conditional diagnostic, not an evolution test.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
DEFAULT_PATHS = {
    "xgass_a1": INPUT_DIR / "xgass-tablea1.fits",
    "xgass_a2": INPUT_DIR / "xgass-tablea2.fits",
    "xgass_a3": INPUT_DIR / "xgass-tablea3.fits",
    "xcold": INPUT_DIR / "xcoldgass-vizier.fits",
}
EXPECTED_SHA256 = {
    "xgass_a1": "9cd8fbb00c8f894a317049fcb28dc8d5dcf9309b18052835be8aed6d01ca7a43",
    "xgass_a2": "79d25b556b97f701f1383db70bd7e089578c2192b8c52468f9856b2298092241",
    "xgass_a3": "8787f054f99e446b92244481bbe49b4d1d488bd28874458d9719546a3660b37b",
    "xcold": "1e5568be03f2a7244c4473d1e08bcc9c7c3dd4e27f443b308d3aaddb7c99c1ad",
}

XGASS_URL = "https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J%2FMNRAS%2F476%2F875"
XGASS_PAPER = "https://doi.org/10.1093/mnras/sty089"
XCOLD_URL = "https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/233/22"
XCOLD_PAPER = "https://doi.org/10.3847/1538-4365/aa97e0"

REQUIRED_COLUMNS = {
    "xgass_a1": ("GASS", "SDSS", "zSDSS", "_RA", "_DE"),
    "xgass_a2": ("GASS", "SDSS", "zSDSS", "logMHI", "q"),
    "xgass_a3": ("GASS", "SDSS", "zSDSS", "logMHIlim"),
    "xcold": (
        "GASS", "SDSS", "zSDSS", "RAJ2000", "DEJ2000", "logMstar", "logSFR-BEST", "ZPP04-O3N2",
        "AGNClass", "Flag-CO", "LCO-COR", "l_LCO-COR",
    ),
}

# These nine xCOLD GASS objects were exposed in discovery snippets and were
# excluded from I-0026. Preserve the same exclusion in this follow-up.
DEVELOPMENT_GASS_IDS = frozenset(
    {10019, 9483, 48521, 113122, 50550, 42025, 42174, 33039, 109122}
)

# Reuse the descriptive matching calipers from I-0026. All three are in dex.
CALIPERS_DEX = {
    "ZPP04_O3N2": 0.10,
    "logMstar": 0.10,
    "logSFR_BEST": 0.20,
}
IDENTITY_REDSHIFT_TOLERANCE = 1e-5
STAR_FORMING_CLASS = 1
CO_DETECTION_FLAG = 1
CO_UPPER_LIMIT_FLAG = 2
HI_GOOD_QUALITY = 1
MISSING_SENTINELS = frozenset({-99.0, -999.0, -9999.0})


class InputError(RuntimeError):
    """Raised when input provenance, schema, or cross-catalog identity fails."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def finite_not_sentinel(value: Any) -> bool:
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return False
    return bool(np.isfinite(number) and number not in MISSING_SENTINELS)


def text_value(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("ascii", errors="replace").strip()
    return str(value).strip()


def table_hdu(hdus: fits.HDUList) -> fits.BinTableHDU:
    table = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
    if table is None:
        raise InputError("input FITS file has no binary table HDU")
    return table


def inspect_one(name: str, path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise InputError(f"missing local input for {name}: {path.name}")
    digest = sha256_file(path)
    if digest.lower() != EXPECTED_SHA256[name]:
        raise InputError(f"SHA-256 mismatch for {name}: expected {EXPECTED_SHA256[name]}, got {digest}")
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table = table_hdu(hdus)
        names = tuple(table.columns.names or ())
        missing = [column for column in REQUIRED_COLUMNS[name] if column not in names]
        if missing:
            raise InputError(f"required schema columns missing from {name}: {missing}")
        return {
            "input": name,
            "file_name": path.name,
            "sha256": digest,
            "table_hdu": table.name,
            "row_count_from_header": int(table.header["NAXIS2"]),
            "column_count_from_header": int(table.header["TFIELDS"]),
            "required_columns": list(REQUIRED_COLUMNS[name]),
            "required_columns_present": True,
        }


def inspect_all(paths: dict[str, Path]) -> dict[str, Any]:
    return {
        "schema": "asap-xcoldgass-hi-control-schema/1",
        "metadata_only": True,
        "inputs": [inspect_one(name, paths[name]) for name in ("xgass_a1", "xgass_a2", "xgass_a3", "xcold")],
        "sources": {"xGASS": XGASS_URL, "xGASS_paper": XGASS_PAPER, "xCOLD_GASS": XCOLD_URL, "xCOLD_paper": XCOLD_PAPER},
        "reuse_terms": "No explicit catalogue reuse licence was verified; keep the local FITS files unredistributed and cite both catalogue papers.",
    }


def read_rows(name: str, path: Path) -> list[dict[str, Any]]:
    with fits.open(path, mode="readonly", memmap=True) as hdus:
        table = table_hdu(hdus)
        data = table.data
        if data is None:
            raise InputError(f"no binary table rows in {name}")
        return [
            {column: data[column][index] for column in REQUIRED_COLUMNS[name]}
            for index in range(len(data))
        ]


def normalize_row(name: str, row: dict[str, Any]) -> dict[str, Any]:
    try:
        normalized: dict[str, Any] = {
            "gass_id": int(row["GASS"]),
            "sdss": text_value(row["SDSS"]),
            "z": float(row["zSDSS"]),
        }
        if name == "xgass_a2":
            normalized["log_hi"] = float(row["logMHI"])
            normalized["quality"] = int(row["q"])
        elif name == "xgass_a3":
            normalized["log_hi_limit"] = float(row["logMHIlim"])
        elif name == "xgass_a1":
            normalized["position"] = (float(row["_RA"]), float(row["_DE"]))
        elif name == "xcold":
            normalized.update({
                "position": (float(row["RAJ2000"]), float(row["DEJ2000"])),
                "log_mstar": float(row["logMstar"]),
                "log_sfr": float(row["logSFR-BEST"]),
                "oxygen": float(row["ZPP04-O3N2"]),
                "agn_class": int(row["AGNClass"]),
                "co_flag": int(row["Flag-CO"]),
                "lco_corrected": float(row["LCO-COR"]),
                "lco_limit_marker": text_value(row["l_LCO-COR"]),
            })
        return normalized
    except (KeyError, TypeError, ValueError, OverflowError) as error:
        raise InputError(f"invalid required field in {name} row") from error


def unique_by_gass(name: str, rows: Iterable[dict[str, Any]]) -> dict[int, dict[str, Any]]:
    indexed: dict[int, dict[str, Any]] = {}
    for raw_row in rows:
        row = normalize_row(name, raw_row)
        gass_id = row["gass_id"]
        if gass_id in indexed:
            raise InputError(f"duplicate GASS key in {name}")
        indexed[gass_id] = row
    return indexed


def identity_check(left: dict[str, Any], right: dict[str, Any]) -> float:
    if not left["sdss"] or left["sdss"] != right["sdss"]:
        raise InputError("SDSS name mismatch for an exact GASS join")
    if not finite_not_sentinel(left["z"]) or not finite_not_sentinel(right["z"]):
        raise InputError("missing redshift in an exact GASS join")
    difference = abs(left["z"] - right["z"])
    if difference > IDENTITY_REDSHIFT_TOLERANCE:
        raise InputError("redshift mismatch for an exact GASS join")
    return difference


def co_state(record: dict[str, Any]) -> str:
    luminosity = record["lco_corrected"]
    if not finite_not_sentinel(luminosity) or luminosity <= 0.0:
        return "CO_unusable_or_unobserved"
    if record["co_flag"] == CO_UPPER_LIMIT_FLAG or record["lco_limit_marker"] == "<":
        return "CO_upper_limit"
    if record["co_flag"] == CO_DETECTION_FLAG:
        return "CO_detection"
    return "CO_unusable_or_unobserved"


def cross_catalogue_identity(left: dict[str, Any], right: dict[str, Any]) -> tuple[float, float]:
    ra1, dec1 = np.radians(left["position"])
    ra2, dec2 = np.radians(right["position"])
    haversine = np.sin((dec1 - dec2) / 2)**2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra1 - ra2) / 2)**2
    separation = float(7200 * np.degrees(np.arcsin(np.sqrt(np.clip(haversine, 0, 1)))))
    difference = abs(left["z"] - right["z"])
    if not np.isfinite(separation + difference) or separation > 1 or difference > 1e-4:
        raise InputError("Position or redshift mismatch after exact GASS join")
    return difference, separation


def hi_state(table_name: str, record: dict[str, Any]) -> tuple[str, float | None]:
    if table_name == "xgass_a2":
        if record["quality"] != HI_GOOD_QUALITY:
            return "HI_quality_excluded", None
        if finite_not_sentinel(record["log_hi"]):
            return "HI_detection", float(record["log_hi"])
        return "HI_invalid", None
    if table_name == "xgass_a3":
        if finite_not_sentinel(record["log_hi_limit"]):
            return "HI_upper_limit", float(record["log_hi_limit"])
        return "HI_invalid", None
    raise InputError("unsupported xGASS H I table")


def valid_covariates(record: dict[str, Any]) -> bool:
    values = (record["oxygen"], record["log_mstar"], record["log_sfr"])
    return (
        all(finite_not_sentinel(value) for value in values)
        and 0.0 < record["oxygen"] < 20.0
        and record["log_mstar"] > 0.0
    )


def within_calipers(left: dict[str, Any], right: dict[str, Any]) -> bool:
    return (
        abs(left["oxygen"] - right["oxygen"]) <= CALIPERS_DEX["ZPP04_O3N2"]
        and abs(left["log_mstar"] - right["log_mstar"]) <= CALIPERS_DEX["logMstar"]
        and abs(left["log_sfr"] - right["log_sfr"]) <= CALIPERS_DEX["logSFR_BEST"]
    )


def hi_difference_lower_bound(left: tuple[str, float | None], right: tuple[str, float | None]) -> float | None:
    left_kind, left_value = left
    right_kind, right_value = right
    valid = {"HI_detection", "HI_upper_limit"}
    if left_kind not in valid or right_kind not in valid:
        return None
    assert left_value is not None and right_value is not None
    if left_kind == "HI_detection" and right_kind == "HI_detection":
        return abs(left_value - right_value)
    if left_kind == "HI_upper_limit" and right_kind == "HI_upper_limit":
        return 0.0
    detection_value = left_value if left_kind == "HI_detection" else right_value
    upper_bound = left_value if left_kind == "HI_upper_limit" else right_value
    return max(0.0, detection_value - upper_bound)


def summarize(values: Iterable[float]) -> dict[str, Any]:
    array = np.asarray(list(values), dtype=float)
    if array.size == 0:
        return {"n": 0, "median": None, "p90": None, "minimum": None, "maximum": None}
    return {
        "n": int(array.size),
        "median": float(np.median(array)),
        "p90": float(np.quantile(array, 0.90)),
        "minimum": float(np.min(array)),
        "maximum": float(np.max(array)),
    }


def analyze_tables(
    a1_rows: Iterable[dict[str, Any]],
    a2_rows: Iterable[dict[str, Any]],
    a3_rows: Iterable[dict[str, Any]],
    cold_rows: Iterable[dict[str, Any]],
    *,
    input_hashes: dict[str, str] | None = None,
) -> dict[str, Any]:
    frame = unique_by_gass("xgass_a1", a1_rows)
    detections = unique_by_gass("xgass_a2", a2_rows)
    upper_limits = unique_by_gass("xgass_a3", a3_rows)
    cold = unique_by_gass("xcold", cold_rows)

    overlap = set(detections) & set(upper_limits)
    if overlap:
        raise InputError("GASS keys occur in both xGASS detection and upper-limit tables")
    if set(detections) | set(upper_limits) != set(frame):
        raise InputError("xGASS A2/A3 rows do not partition the A1 low-mass sample")

    max_z_difference = 0.0
    a2_quality_counts = Counter()
    hi_by_id: dict[int, tuple[str, float | None]] = {}
    for gass_id, row in detections.items():
        max_z_difference = max(max_z_difference, identity_check(frame[gass_id], row))
        a2_quality_counts[row["quality"]] += 1
        hi_by_id[gass_id] = hi_state("xgass_a2", row)
    for gass_id, row in upper_limits.items():
        max_z_difference = max(max_z_difference, identity_check(frame[gass_id], row))
        hi_by_id[gass_id] = hi_state("xgass_a3", row)

    counts = Counter()
    joined: list[dict[str, Any]] = []
    cross_dz = 0.0
    cross_separation = 0.0
    cross_name_disagreement = 0
    for gass_id, record in cold.items():
        if gass_id in DEVELOPMENT_GASS_IDS:
            counts["excluded_search_development_ids"] += 1
            continue
        if gass_id not in frame:
            counts["not_in_xgass_low_a1"] += 1
            continue
        reference = frame[gass_id]
        dz, angular_separation = cross_catalogue_identity(reference, record)
        cross_dz = max(cross_dz, dz)
        cross_separation = max(cross_separation, angular_separation)
        cross_name_disagreement += int(reference["sdss"] != record["sdss"])
        if record["agn_class"] != STAR_FORMING_CLASS:
            counts["not_star_forming_class"] += 1
            continue
        if not valid_covariates(record):
            counts["invalid_matching_covariates"] += 1
            continue
        state = hi_by_id[gass_id]
        joined.append({**record, "hi_state": state, "co_state": co_state(record)})

    candidate_pairs = 0
    pair_hi_states: Counter[str] = Counter()
    hi_lower_bounds: list[float] = []
    positive_hi_lower_bounds = 0
    co_detection_pairs = 0
    co_detection_pairs_both_hi_detected = 0
    co_detection_pairs_with_hi_limit = 0
    co_detection_pairs_with_hi_quality_excluded = 0
    known_hi_deltas: list[float] = []
    co_detection_pair_lco_deltas: list[float] = []

    for left_index in range(len(joined)):
        for right_index in range(left_index + 1, len(joined)):
            left = joined[left_index]
            right = joined[right_index]
            if not within_calipers(left, right):
                continue
            candidate_pairs += 1
            left_hi = left["hi_state"]
            right_hi = right["hi_state"]
            pair_hi_states["|".join(sorted((left_hi[0], right_hi[0])))] += 1

            lower_bound = hi_difference_lower_bound(left_hi, right_hi)
            if lower_bound is not None:
                hi_lower_bounds.append(lower_bound)
                positive_hi_lower_bounds += int(lower_bound > 0.0)

            both_co_detected = left["co_state"] == "CO_detection" and right["co_state"] == "CO_detection"
            if not both_co_detected:
                continue
            co_detection_pairs += 1
            left_hi_kind, left_hi_value = left_hi
            right_hi_kind, right_hi_value = right_hi
            left_lco = float(np.log10(left["lco_corrected"]))
            right_lco = float(np.log10(right["lco_corrected"]))
            if left_hi_kind == "HI_detection" and right_hi_kind == "HI_detection":
                assert left_hi_value is not None and right_hi_value is not None
                co_detection_pairs_both_hi_detected += 1
                known_hi_deltas.append(abs(left_hi_value - right_hi_value))
                co_detection_pair_lco_deltas.append(abs(left_lco - right_lco))
            if left_hi_kind == "HI_upper_limit" or right_hi_kind == "HI_upper_limit":
                co_detection_pairs_with_hi_limit += 1
            if left_hi_kind == "HI_quality_excluded" or right_hi_kind == "HI_quality_excluded":
                co_detection_pairs_with_hi_quality_excluded += 1

    hi_status_counts = Counter(state for state, _ in (item["hi_state"] for item in joined))
    result = {
        "schema": "asap-xcoldgass-hi-control/1",
        "scope": "exploratory one-epoch xGASS-low and xCOLD GASS matched-pair description",
        "sources": {
            "xGASS_low_tables": XGASS_URL,
            "xGASS_paper": XGASS_PAPER,
            "xCOLD_GASS_catalogue": XCOLD_URL,
            "xCOLD_GASS_paper": XCOLD_PAPER,
            "input_sha256": input_hashes or {},
        },
        "join_checks": {
            "key": "exact integer GASS identifier",
            "within_xgass_name_check": "trimmed SDSS identifiers match exactly",
            "within_xgass_redshift_check": "absolute zSDSS difference <= 1e-5",
            "max_absolute_zSDSS_difference": float(max_z_difference),
            "cross_catalogue_check": "Separation <= 1 arcsecond and absolute zSDSS difference <= 1e-4",
            "cross_catalogue_max_redshift_difference": cross_dz,
            "cross_catalogue_max_separation_arcsec": cross_separation,
            "cross_catalogue_sdss_name_disagreements_or_blanks": cross_name_disagreement,
            "xgass_a1_low_mass_rows": len(frame),
            "xgass_a2_detection_rows": len(detections),
            "xgass_a3_upper_limit_rows": len(upper_limits),
            "xgass_a2_quality_code_counts": {str(key): int(a2_quality_counts[key]) for key in sorted(a2_quality_counts)},
            "xgass_a2_quality_code_definitions": {
                "1": "good detection; included",
                "2": "marginal detection; excluded from H I values",
                "5": "confused detection; excluded from H I values",
                "other_non_1": "excluded from H I values",
            },
            "xcold_rows_exactly_joined_to_xgass_low": sum(1 for gass_id in cold if gass_id in frame),
        },
        "selection": {
            "excluded_search_development_ids": int(counts["excluded_search_development_ids"]),
            "xCold_rows_not_in_xgass_low_a1": int(counts["not_in_xgass_low_a1"]),
            "not_star_forming_class": int(counts["not_star_forming_class"]),
            "invalid_matching_covariates": int(counts["invalid_matching_covariates"]),
            "eligible_exact_join_rows": len(joined),
            "eligible_HI_state_counts": {key: int(hi_status_counts[key]) for key in sorted(hi_status_counts)},
        },
        "matching": {
            "calipers_dex_from_I0026": dict(CALIPERS_DEX),
            "algorithm": "all unique unordered eligible pairs satisfying each caliper; pair reuse is allowed",
            "candidate_pair_count": candidate_pairs,
            "H_I_pair_state_counts": {key: int(pair_hi_states[key]) for key in sorted(pair_hi_states)},
            "H_I_lower_bound_on_absolute_log_mass_difference_dex": summarize(hi_lower_bounds),
            "strictly_positive_H_I_lower_bound_pair_count": positive_hi_lower_bounds,
            "censoring_rule": "Q=1 table-A2 values are detections; table-A3 values are upper limits. For detection x and upper bound u, lower bound=max(0,x-u); two detections give exact |delta|; two upper limits give zero. Q!=1 detections are excluded, never recoded as limits.",
            "CO_detection_pairs": {
                "both_CO_detections_pair_count": co_detection_pairs,
                "both_CO_detections_and_both_HI_Q1_detections": co_detection_pairs_both_hi_detected,
                "both_CO_detections_and_at_least_one_HI_upper_limit": co_detection_pairs_with_hi_limit,
                "both_CO_detections_and_at_least_one_HI_quality_excluded": co_detection_pairs_with_hi_quality_excluded,
                "subset_counts_are_nonexclusive": True,
                "exact_absolute_log_HI_difference_for_CO_and_HI_detection_pairs_dex": summarize(known_hi_deltas),
                "absolute_log_LCO_COR_difference_for_same_pairs_dex": summarize(co_detection_pair_lco_deltas),
            },
        },
        "limits": [
            "The xGASS-low appendix has 208 rows and is not the representative 1179-object xGASS sample.",
            "This is a one-epoch cross-sectional comparison and cannot follow the same material through time.",
            "The O3N2 abundance proxy is central-fiber and restricted to star-forming xCOLD GASS objects; it is not a global oxygen inventory.",
            "Direct CO luminosity is reported without a CO-to-H2 conversion.",
            "Overlapping matched pairs are dependent; summaries are descriptive and have no p-values or independent-pair confidence intervals.",
            "No catalogue selection weights are applied to the overlapping-pair summaries.",
            "No source object rows or identifiers are written to the JSON report.",
        ],
    }
    return result


def load_and_analyze(paths: dict[str, Path]) -> dict[str, Any]:
    metadata = inspect_all(paths)
    inputs = {name: read_rows(name, paths[name]) for name in DEFAULT_PATHS}
    return analyze_tables(
        inputs["xgass_a1"], inputs["xgass_a2"], inputs["xgass_a3"], inputs["xcold"],
        input_hashes={item["input"]: item["sha256"] for item in metadata["inputs"]},
    )


def synthetic_row(name: str, gass_id: int, *, sdss: str, z: float, **fields: Any) -> dict[str, Any]:
    row: dict[str, Any] = {"GASS": gass_id, "SDSS": sdss, "zSDSS": z}
    if name == "xgass_a1":
        row.update({"_RA": 30.0, "_DE": 15.0})
    elif name == "xcold":
        row.update({"RAJ2000": 30.00001, "DEJ2000": 15.0})
    row.update(fields)
    return row


def self_test() -> dict[str, Any]:
    ids = (101, 102, 103, 104, 10019)
    names = {gass_id: f"J{gass_id:05d}+0000" for gass_id in ids}
    redshifts = {gass_id: 0.02 + index * 0.001 for index, gass_id in enumerate(ids)}
    a1 = [synthetic_row("xgass_a1", gass_id, sdss=names[gass_id], z=redshifts[gass_id]) for gass_id in ids]
    a2 = [
        synthetic_row("xgass_a2", 101, sdss=names[101], z=redshifts[101], logMHI=9.6, q=1),
        synthetic_row("xgass_a2", 102, sdss=names[102], z=redshifts[102], logMHI=9.2, q=1),
        synthetic_row("xgass_a2", 104, sdss=names[104], z=redshifts[104], logMHI=9.4, q=2),
        synthetic_row("xgass_a2", 10019, sdss=names[10019], z=redshifts[10019], logMHI=9.8, q=1),
    ]
    a3 = [
        synthetic_row("xgass_a3", 103, sdss=names[103], z=redshifts[103], logMHIlim=9.0),
    ]
    covariates = {
        101: (8.80, 10.50, 0.00),
        102: (8.82, 10.55, 0.10),
        103: (8.85, 10.59, 0.20),
        104: (8.81, 10.52, 0.05),
        10019: (8.80, 10.50, 0.00),
    }
    cold = []
    for gass_id in ids:
        oxygen, log_mstar, log_sfr = covariates[gass_id]
        cold.append(synthetic_row(
            "xcold", gass_id, sdss=names[gass_id], z=redshifts[gass_id],
            logMstar=log_mstar, **{"logSFR-BEST": log_sfr}, **{"ZPP04-O3N2": oxygen},
            AGNClass=1, **{"Flag-CO": 1}, **{"LCO-COR": float(100 * (gass_id % 4 + 1))}, **{"l_LCO-COR": ""},
        ))

    result = analyze_tables(a1, a2, a3, cold)
    assert result["join_checks"]["xgass_a1_low_mass_rows"] == 5
    assert result["join_checks"]["xgass_a2_quality_code_counts"] == {"1": 3, "2": 1}
    assert result["selection"]["excluded_search_development_ids"] == 1
    assert result["selection"]["eligible_exact_join_rows"] == 4
    assert result["matching"]["candidate_pair_count"] == 6
    assert result["matching"]["H_I_pair_state_counts"] == {
        "HI_detection|HI_detection": 1,
        "HI_detection|HI_quality_excluded": 2,
        "HI_detection|HI_upper_limit": 2,
        "HI_quality_excluded|HI_upper_limit": 1,
    }
    lower = result["matching"]["H_I_lower_bound_on_absolute_log_mass_difference_dex"]
    assert lower["n"] == 3 and abs(lower["median"] - 0.4) < 1e-12
    assert result["matching"]["strictly_positive_H_I_lower_bound_pair_count"] == 3
    co = result["matching"]["CO_detection_pairs"]
    assert co["both_CO_detections_pair_count"] == 6
    assert co["both_CO_detections_and_both_HI_Q1_detections"] == 1
    assert co["both_CO_detections_and_at_least_one_HI_upper_limit"] == 3
    assert co["both_CO_detections_and_at_least_one_HI_quality_excluded"] == 3
    assert abs(co["exact_absolute_log_HI_difference_for_CO_and_HI_detection_pairs_dex"]["median"] - 0.4) < 1e-12
    assert "10019" not in json.dumps(result)

    bad_a1 = [dict(row) for row in a1]
    bad_a1[0]["zSDSS"] += 0.001
    try:
        analyze_tables(bad_a1, a2, a3, cold)
    except InputError:
        identity_failure_detected = True
    else:
        identity_failure_detected = False
    assert identity_failure_detected

    return {
        "self_test": "passed",
        "synthetic_assertions": 15,
        "real_catalogue_rows_opened": False,
        "scope": "exact GASS join, SDSS/z guards, Q=1 detection and table-A3 censoring, pair lower bounds, CO-detection subset, and development-ID exclusion",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xgass-a1", type=Path, default=DEFAULT_PATHS["xgass_a1"])
    parser.add_argument("--xgass-a2", type=Path, default=DEFAULT_PATHS["xgass_a2"])
    parser.add_argument("--xgass-a3", type=Path, default=DEFAULT_PATHS["xgass_a3"])
    parser.add_argument("--xcold", type=Path, default=DEFAULT_PATHS["xcold"])
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--schema-check", action="store_true", help="verify FITS hashes and headers only")
    modes.add_argument("--self-test", action="store_true", help="run synthetic fixture assertions only")
    args = parser.parse_args()
    paths = {
        "xgass_a1": args.xgass_a1,
        "xgass_a2": args.xgass_a2,
        "xgass_a3": args.xgass_a3,
        "xcold": args.xcold,
    }

    if args.self_test:
        output = self_test()
    elif args.schema_check:
        output = inspect_all(paths)
    else:
        output = load_and_analyze(paths)
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
