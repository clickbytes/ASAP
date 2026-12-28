#!/usr/bin/env python3
"""Exploratory xCOLD GASS O3N2/CO descriptive control.

Default mode reads the local catalogue and emits aggregate matched-pair
descriptions only. ``--schema-check`` reads FITS headers only, and
``--self-test`` uses an in-memory synthetic fixture without opening the data.
This is a one-epoch, sample-conditional diagnostic, not an evolution test.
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
DEFAULT_INPUT = ROOT / ".git" / "asap-session-inputs" / "xcoldgass-vizier.fits"
VIZIER_URL = "https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/233/22"
PRIMARY_DATA_URL = "http://www.star.ucl.ac.uk/xCOLDGASS/data.html"
PAPER_DOI = "https://doi.org/10.3847/1538-4365/aa97e0"
EXPECTED_SHA256 = "1e5568be03f2a7244c4473d1e08bcc9c7c3dd4e27f443b308d3aaddb7c99c1ad"

REQUIRED_COLUMNS = (
    "GASS",
    "logMstar",
    "logSFR-BEST",
    "ZPP04-O3N2",
    "AGNClass",
    "Flag-CO",
    "LCO-COR",
    "l_LCO-COR",
    "Weight",
)

# Excluded because example outcomes from these objects appeared in search
# snippets during metadata discovery. This exclusion is fixed before scoring.
DEVELOPMENT_GASS_IDS = frozenset(
    {10019, 9483, 48521, 113122, 50550, 42025, 42174, 33039, 109122}
)

# Illustrative fixed calipers, all in dex. These define a descriptive overlap
# set, not a fitted model or a preregistered scientific threshold.
CALIPERS_DEX = {
    "ZPP04_O3N2": 0.10,
    "logMstar": 0.10,
    "logSFR_BEST": 0.20,
}

STAR_FORMING_CLASS = 1
CO_DETECTION_FLAG = 1
CO_UPPER_LIMIT_FLAG = 2
MISSING_SENTINELS = frozenset({-99.0, -999.0, -9999.0})


class InputError(RuntimeError):
    """Raised when the expected local catalogue is absent or incompatible."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def find_table_hdu(hdus: fits.HDUList) -> fits.BinTableHDU:
    table = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
    if table is None:
        raise InputError("xCOLD GASS FITS file has no binary table HDU")
    return table


def inspect_schema(path: Path) -> dict[str, Any]:
    """Verify provenance and required column metadata without reading rows."""
    if not path.is_file():
        raise InputError(f"xCOLD GASS FITS input is missing: {path}")
    digest = sha256_file(path)
    if digest.lower() != EXPECTED_SHA256:
        raise InputError(f"xCOLD GASS FITS SHA-256 mismatch: expected {EXPECTED_SHA256}, got {digest}")
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table = find_table_hdu(hdus)
        names = tuple(table.columns.names or ())
        missing = [name for name in REQUIRED_COLUMNS if name not in names]
        if missing:
            raise InputError(f"xCOLD GASS FITS schema is missing required columns: {missing}")
        return {
            "path_name": path.name,
            "sha256": digest,
            "hdu_name": table.name,
            "row_count_from_header": int(table.header["NAXIS2"]),
            "column_count_from_header": int(table.header["TFIELDS"]),
            "required_columns": list(REQUIRED_COLUMNS),
            "required_columns_present": True,
            "source": VIZIER_URL,
            "reuse_terms": "No explicit catalogue reuse licence was verified; keep the local FITS file unredistributed and cite the catalogue paper.",
        }


def finite_not_sentinel(value: Any) -> bool:
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return False
    return bool(np.isfinite(number) and number not in MISSING_SENTINELS)


def decode_marker(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("ascii", errors="replace").strip()
    return str(value).strip()


def to_record(row: dict[str, Any]) -> dict[str, Any]:
    """Normalize an in-memory row without retaining any unrelated source fields."""
    try:
        gass_id = int(row["GASS"])
    except (KeyError, TypeError, ValueError, OverflowError) as error:
        raise InputError("GASS identifier is missing or invalid") from error
    return {
        "gass_id": gass_id,
        "log_mstar": float(row["logMstar"]),
        "log_sfr": float(row["logSFR-BEST"]),
        "oxygen": float(row["ZPP04-O3N2"]),
        "agn_class": int(row["AGNClass"]),
        "co_flag": int(row["Flag-CO"]),
        "lco_corrected": float(row["LCO-COR"]),
        "lco_limit_marker": decode_marker(row["l_LCO-COR"]),
        "weight": float(row["Weight"]),
    }


def finite_covariates(record: dict[str, Any]) -> bool:
    values = (record["oxygen"], record["log_mstar"], record["log_sfr"])
    if not all(finite_not_sentinel(value) for value in values):
        return False
    # O/H is 12+log(O/H), and log stellar mass is positive for this survey.
    # Broad physical checks also keep placeholder values out of the calipers.
    return 0.0 < record["oxygen"] < 20.0 and record["log_mstar"] > 0.0


def co_state(record: dict[str, Any]) -> tuple[str, float | None]:
    """Return detection or censoring state and its log value/bound, if valid."""
    flag = record["co_flag"]
    luminosity = record["lco_corrected"]
    if flag == CO_UPPER_LIMIT_FLAG or record["lco_limit_marker"] == "<":
        if finite_not_sentinel(luminosity) and luminosity > 0.0:
            return "upper_limit", float(np.log10(luminosity))
        return "upper_limit_without_bound", None
    if flag == CO_DETECTION_FLAG and finite_not_sentinel(luminosity) and luminosity > 0.0:
        return "detection", float(np.log10(luminosity))
    return "missing", None


def within_calipers(left: dict[str, Any], right: dict[str, Any]) -> bool:
    return (
        abs(left["oxygen"] - right["oxygen"]) <= CALIPERS_DEX["ZPP04_O3N2"]
        and abs(left["log_mstar"] - right["log_mstar"]) <= CALIPERS_DEX["logMstar"]
        and abs(left["log_sfr"] - right["log_sfr"]) <= CALIPERS_DEX["logSFR_BEST"]
    )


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


def analyze_records(raw_rows: Iterable[dict[str, Any]]) -> dict[str, Any]:
    records = [to_record(row) for row in raw_rows]
    counts = Counter()
    eligible: list[dict[str, Any]] = []
    seen_ids: set[int] = set()

    for record in records:
        if record["gass_id"] in DEVELOPMENT_GASS_IDS:
            counts["excluded_search_development_ids"] += 1
            continue
        if record["gass_id"] in seen_ids:
            raise InputError("duplicate GASS identifier encountered in the catalogue")
        seen_ids.add(record["gass_id"])
        if record["agn_class"] != STAR_FORMING_CLASS:
            counts["not_star_forming_class"] += 1
            continue
        if not finite_covariates(record):
            counts["invalid_matching_covariates"] += 1
            continue
        eligible.append(record)

    state_by_index = [co_state(record) for record in eligible]
    status_counts = Counter(state for state, _ in state_by_index)
    candidate_pairs = 0
    pair_status_counts: Counter[str] = Counter()
    detected_pair_differences: list[float] = []
    matched_limit_records: set[int] = set()

    # All unordered pairs are considered. Pair reuse is allowed, so summaries
    # describe overlapping comparisons and do not support independent errors.
    for left_index in range(len(eligible)):
        for right_index in range(left_index + 1, len(eligible)):
            left = eligible[left_index]
            right = eligible[right_index]
            if not within_calipers(left, right):
                continue
            candidate_pairs += 1
            left_state, left_value = state_by_index[left_index]
            right_state, right_value = state_by_index[right_index]
            pair_key = "|".join(sorted((left_state, right_state)))
            pair_status_counts[pair_key] += 1
            if left_state == "detection" and right_state == "detection":
                assert left_value is not None and right_value is not None
                detected_pair_differences.append(abs(left_value - right_value))
            if left_state == "upper_limit":
                matched_limit_records.add(left_index)
            if right_state == "upper_limit":
                matched_limit_records.add(right_index)

    matched_upper_limits = [
        state_by_index[index][1]
        for index in sorted(matched_limit_records)
        if state_by_index[index][0] == "upper_limit" and state_by_index[index][1] is not None
    ]
    marker_counts = Counter(
        eligible[index]["lco_limit_marker"] or "(blank)"
        for index in sorted(matched_limit_records)
    )
    valid_weights = [
        record["weight"]
        for record in eligible
        if finite_not_sentinel(record["weight"]) and record["weight"] > 0.0
    ]

    return {
        "schema": "asap-xcoldgass-oxygen-control/1",
        "scope": "exploratory one-epoch descriptive comparison in the xCOLD GASS catalogue",
        "source": {
            "catalogue": "xCOLD GASS VizieR J/ApJS/233/22",
            "retrieval_url": VIZIER_URL,
            "primary_data_page": PRIMARY_DATA_URL,
            "paper": PAPER_DOI,
            "input_sha256": EXPECTED_SHA256,
            "reuse_terms": "No explicit catalogue reuse licence was verified; the source FITS remains local and is not redistributed.",
        },
        "selection": {
            "rows_read": len(records),
            "excluded_search_development_ids": int(counts["excluded_search_development_ids"]),
            "not_star_forming_class": int(counts["not_star_forming_class"]),
            "invalid_matching_covariates": int(counts["invalid_matching_covariates"]),
            "eligible_star_forming_rows": len(eligible),
            "co_status_counts_in_eligible_rows": {
                key: int(status_counts[key]) for key in sorted(status_counts)
            },
        },
        "matching": {
            "calipers_dex": dict(CALIPERS_DEX),
            "algorithm": "all unique unordered eligible pairs within every caliper; pair reuse is allowed",
            "candidate_pair_count": candidate_pairs,
            "pair_co_status_counts": {
                key: int(pair_status_counts[key]) for key in sorted(pair_status_counts)
            },
            "both_detection_absolute_delta_log10_LCO_COR": summarize(detected_pair_differences),
            "direct_lco_units": "K km s^-1 pc^2; detection-pair differences are in dex",
            "matched_upper_limits": {
                "unique_rows_with_valid_bound": len(matched_upper_limits),
                "reported_log10_upper_bound_summary": summarize(matched_upper_limits),
                "limit_marker_counts": {
                    key: int(marker_counts[key]) for key in sorted(marker_counts)
                },
                "handling": "Flag-CO=2 values are summarized only as reported upper bounds; never treated as detected luminosities.",
            },
            "catalogue_weight_summary_for_eligible_rows": summarize(valid_weights),
            "weighting": "The catalog Weight field is audited, but no pair weights are applied because overlapping pairs lack a frozen pair-inclusion estimator; this is a sample-conditional descriptive summary.",
        },
        "limits": [
            "O3N2 is a central-fiber emission-line abundance proxy and is restricted here to the catalogue star-forming class; it is not a global gas-phase oxygen inventory.",
            "The comparison uses direct CO luminosity and no CO-to-H2 conversion; it is not a gas-mass estimate.",
            "This single-epoch catalogue cannot track the same material through time or identify an evolutionary rate.",
            "Matched pairs can reuse galaxies, so the pair summaries are descriptive and have no independent-pair confidence interval or p-value.",
            "The xCOLD GASS catalogue selection and emission-line availability limit generalization; the output is not a population-wide relation.",
            "The JSON output contains aggregate counts and summaries only, with no source rows or object identifiers.",
        ],
    }


def load_rows(path: Path) -> list[dict[str, Any]]:
    # Reuse the metadata/hash check before reading any table values.
    inspect_schema(path)
    with fits.open(path, mode="readonly", memmap=True) as hdus:
        table = find_table_hdu(hdus)
        data = table.data
        if data is None:
            raise InputError("xCOLD GASS FITS binary table has no data")
        return [
            {name: data[name][index] for name in REQUIRED_COLUMNS}
            for index in range(len(data))
        ]


def synthetic_row(
    gass_id: int,
    *,
    oxygen: float = 8.8,
    log_mstar: float = 10.5,
    log_sfr: float = 0.0,
    agn_class: int = 1,
    co_flag: int = 1,
    lco_corrected: float = 100.0,
    limit_marker: str = "",
    weight: float = 1.0,
) -> dict[str, Any]:
    return {
        "GASS": gass_id,
        "logMstar": log_mstar,
        "logSFR-BEST": log_sfr,
        "ZPP04-O3N2": oxygen,
        "AGNClass": agn_class,
        "Flag-CO": co_flag,
        "LCO-COR": lco_corrected,
        "l_LCO-COR": limit_marker,
        "Weight": weight,
    }


def self_test() -> dict[str, Any]:
    rows = [
        synthetic_row(1, weight=2.0),
        synthetic_row(2, oxygen=8.9, log_mstar=10.6, log_sfr=0.2, lco_corrected=200.0),
        synthetic_row(3, oxygen=8.81, log_mstar=10.51, log_sfr=0.1, co_flag=2, lco_corrected=80.0, limit_marker="<"),
        synthetic_row(4, oxygen=9.5, log_mstar=11.0, log_sfr=1.0, lco_corrected=400.0),
        synthetic_row(10019, co_flag=1, lco_corrected=1000.0),
        synthetic_row(6, agn_class=3),
        synthetic_row(7, oxygen=-99.0),
    ]
    result = analyze_records(rows)
    assert result["selection"]["rows_read"] == 7
    assert result["selection"]["excluded_search_development_ids"] == 1
    assert result["selection"]["not_star_forming_class"] == 1
    assert result["selection"]["invalid_matching_covariates"] == 1
    assert result["matching"]["candidate_pair_count"] == 3
    assert result["matching"]["pair_co_status_counts"] == {
        "detection|detection": 1,
        "detection|upper_limit": 2,
    }
    spread = result["matching"]["both_detection_absolute_delta_log10_LCO_COR"]
    assert spread["n"] == 1 and abs(spread["median"] - np.log10(2.0)) < 1e-12
    limits = result["matching"]["matched_upper_limits"]
    assert limits["unique_rows_with_valid_bound"] == 1
    assert abs(limits["reported_log10_upper_bound_summary"]["median"] - np.log10(80.0)) < 1e-12
    assert "10019" not in json.dumps(result)
    return {
        "self_test": "passed",
        "synthetic_assertions": 10,
        "real_catalogue_rows_opened": False,
        "scope": "caliper matching, development-ID exclusion, class and sentinel filtering, detection spread, and censored-limit retention",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="local xCOLD GASS VizieR FITS file")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--schema-check", action="store_true", help="verify FITS metadata only; do not read catalogue rows")
    modes.add_argument("--self-test", action="store_true", help="run synthetic fixture assertions only")
    args = parser.parse_args()

    if args.self_test:
        result = self_test()
    elif args.schema_check:
        result = inspect_schema(args.input)
    else:
        result = analyze_records(load_rows(args.input))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
