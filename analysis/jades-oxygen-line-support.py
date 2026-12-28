#!/usr/bin/env python3
"""P-0097 metadata/line-support audit for the JADES DR4 combined catalogue.

``--self-test`` uses synthetic tables only. ``--schema-only`` verifies the
pinned FITS headers and column names without accessing table values. ``--score``
reads flux/error columns after the implementation has been frozen.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time
from collections import Counter
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
OUTPUT_PATH = INPUT_DIR / "jades-oxygen-line-support.json"
P0073_SCRIPT = ROOT / "analysis" / "jades-paired-oxygen-proxy.py"
P0073_PIN_JSON = ROOT / "research" / "jades-dr4-paired-oxygen-input.json"
P0073_SCRIPT_SHA256 = "80ce3dc507fd6ab2843180f78af2cee938ada76bc7af5f734b40905cf032572e"
P0073_PIN_SHA256 = "ee51bb00a37375d5b67bba6ab83b0625c5d9e7aaac98247fd2951d70f80bd114"

RELEVANT_EXTENSIONS = ("Obs_info", "R1000_3pix", "R1000_5pix")
APERTURES = ("R1000_3pix", "R1000_5pix")
FIELDS = ("GN", "GS")
REDSHIFT_BINS = {
    "low": (2.05, 3.5),
    "middle": (3.5, 5.25),
    "high": (5.4, 6.7),
}
STRONG_LINES = (
    "HBaB_4861", "HBaA_6563", "O3_5007", "N2_6584",
    "O2_3727", "S2_6718", "S2_6732",
)
WEAK_LINES = ("O3_4363", "Ne3_3869")
ALL_LINES = (*STRONG_LINES, *WEAK_LINES)
O3N2_LINES = ("HBaB_4861", "HBaA_6563", "O3_5007", "N2_6584")
HBETA_LINE = "HBaB_4861"
LOG_PRECISION_DEX = {**{line: 0.035 for line in STRONG_LINES},
                     "O3_4363": 0.10, "Ne3_3869": 0.06}
MIN_ELIGIBLE = 30
MIN_BOTH_APERTURE_FULL = 15
UNIFORM_SNR_MIN = 5.0
LN10 = math.log(10.0)
FITS_FILE = "jades-dr4-combined.fits"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_p0073_dependencies() -> None:
    for path, expected, label in (
        (P0073_SCRIPT, P0073_SCRIPT_SHA256, "P-0073 ID helper"),
        (P0073_PIN_JSON, P0073_PIN_SHA256, "P-0073 source pin"),
    ):
        if sha256_file(path) != expected:
            raise ValueError(f"{label} hash differs from frozen P-0097 dependency")


def load_neighbor(module_name: str, path: Path):
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


verify_p0073_dependencies()
P0073 = load_neighbor("asap_p0097_p0073_helpers", P0073_SCRIPT)


def load_pin(path: Path = P0073_PIN_JSON) -> dict[str, Any]:
    pin = json.loads(Path(path).read_text(encoding="utf-8"))
    if pin.get("file") != FITS_FILE or len(str(pin.get("sha256", ""))) != 64:
        raise ValueError("P-0073 JADES input pin has an unexpected file or digest")
    int(pin["sha256"], 16)
    return pin


def columns_from_header(header) -> list[str]:
    count = int(header.get("TFIELDS", 0))
    return [str(header.get(f"TTYPE{index}", "")).strip() for index in range(1, count + 1)]


def expected_columns() -> dict[str, tuple[str, ...]]:
    metadata = ("Unique_ID", "Field", "NIRCam_DR5_ID", "z_Spec", "z_Spec_flag")
    line_columns = tuple(
        column
        for line in ALL_LINES
        for column in (f"{line}_flux", f"{line}_flux_err")
    )
    identity = ("Unique_ID", "NIRCam_DR5_ID")
    return {
        "Obs_info": metadata,
        "R1000_3pix": (*identity, *line_columns),
        "R1000_5pix": (*identity, *line_columns),
    }


def schema_only(path: Path = INPUT_DIR / FITS_FILE) -> dict[str, Any]:
    """Inspect only FITS headers; never request an HDU's .data member."""
    pin = load_pin()
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(path)
    actual_sha = sha256_file(path)
    if actual_sha != pin["sha256"]:
        raise ValueError("JADES DR4 input digest differs from P-0073 pinned source")
    if int(path.stat().st_size) != int(pin["bytes"]):
        raise ValueError("JADES DR4 input byte count differs from P-0073 pinned source")
    from astropy.io import fits

    extensions = {}
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        for name, required in expected_columns().items():
            if name not in hdus:
                raise ValueError(f"JADES FITS lacks required extension {name}")
            header = hdus[name].header
            names = columns_from_header(header)
            missing = [column for column in required if column not in names]
            if missing:
                raise ValueError(f"{name} header misses required columns {missing}")
            extensions[name] = {
                "header_row_count": int(header.get("NAXIS2", -1)),
                "header_column_count": int(header.get("TFIELDS", 0)),
                "required_columns_present": True,
                "required_column_count": int(len(required)),
            }
    return {
        "status": "schema_valid",
        "source": {"file": pin["file"], "sha256": actual_sha, "bytes": int(path.stat().st_size)},
        "extensions": extensions,
        "table_values_accessed": False,
    }


def clean_text(value: Any) -> str:
    if isinstance(value, (bytes, np.bytes_)):
        return value.decode("utf-8", errors="replace").strip()
    return str(value).strip()


def redshift_bin(z: float) -> str | None:
    if not math.isfinite(z):
        return None
    for name, (lower, upper) in REDSHIFT_BINS.items():
        if lower <= z < upper:
            return name
    return None


def assemble_eligible_rows(tables: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    if set(tables) != set(RELEVANT_EXTENSIONS):
        raise ValueError("P-0097 requires Obs_info and exactly the two R1000 aperture tables")
    mappings = {}
    duplicates = set()
    for extension, table in tables.items():
        if "Unique_ID" not in table:
            raise ValueError(f"{extension} lacks Unique_ID")
        mappings[extension], repeated = P0073.unambiguous_index(table["Unique_ID"])
        duplicates |= repeated
    metadata = tables["Obs_info"]
    metadata_fields = np.asarray([clean_text(value) for value in metadata["Field"]], dtype=str)
    metadata_nircam = np.asarray(metadata["NIRCam_DR5_ID"], dtype=np.int64)
    counterpart_counts = Counter(
        (field, int(identifier)) for field, identifier in zip(metadata_fields, metadata_nircam)
        if int(identifier) > 0
    )
    common = set.intersection(*(set(index) for index in mappings.values())) - duplicates
    counts: dict[str, Any] = {
        "rows_per_extension": {name: int(len(table["Unique_ID"])) for name, table in tables.items()},
        "unique_ids_duplicated_in_any_relevant_extension": int(len(duplicates)),
        "unique_ids_common_to_all_relevant_extensions_after_duplicate_exclusion": int(len(common)),
        "counterpart_missing_or_nonpositive": 0,
        "counterpart_duplicated_within_field": 0,
        "counterpart_id_misalignment": 0,
        "quality_field_or_nonfinite_redshift_rejected": 0,
        "outside_declared_redshift_bins_including_gap": 0,
        "eligible_by_field_and_bin": {field: {bin_name: 0 for bin_name in REDSHIFT_BINS} for field in FIELDS},
    }
    rows = []
    for uid in sorted(common):
        metadata_row = mappings["Obs_info"][uid]
        field = clean_text(metadata_fields[metadata_row])
        identifier = int(metadata_nircam[metadata_row])
        if identifier <= 0:
            counts["counterpart_missing_or_nonpositive"] += 1
            continue
        if counterpart_counts[(field, identifier)] != 1:
            counts["counterpart_duplicated_within_field"] += 1
            continue
        z = float(metadata["z_Spec"][metadata_row])
        flag = clean_text(metadata["z_Spec_flag"][metadata_row])
        if field not in FIELDS or flag not in ("A", "B") or not math.isfinite(z):
            counts["quality_field_or_nonfinite_redshift_rejected"] += 1
            continue
        bin_name = redshift_bin(z)
        if bin_name is None:
            counts["outside_declared_redshift_bins_including_gap"] += 1
            continue
        apertures = {}
        aligned = True
        for aperture in APERTURES:
            table = tables[aperture]
            row_index = mappings[aperture][uid]
            if int(table["NIRCam_DR5_ID"][row_index]) != identifier:
                aligned = False
                break
            apertures[aperture] = {
                line: {
                    "flux": float(table[f"{line}_flux"][row_index]),
                    "error": float(table[f"{line}_flux_err"][row_index]),
                }
                for line in ALL_LINES
            }
        if not aligned:
            counts["counterpart_id_misalignment"] += 1
            raise ValueError(f"JADES table counterpart ID disagrees for eligible Unique_ID {uid}")
        counts["eligible_by_field_and_bin"][field][bin_name] += 1
        rows.append({"field": field, "bin": bin_name, "z": z, "apertures": apertures})
    counts["eligible_targets"] = int(len(rows))
    return rows, counts


def valid_flux_error(line: dict[str, float]) -> bool:
    flux, error = float(line["flux"]), float(line["error"])
    return math.isfinite(flux) and math.isfinite(error) and flux > 0.0 and error > 0.0


def valid_error_only(line: dict[str, float]) -> bool:
    error = float(line["error"])
    return math.isfinite(error) and error > 0.0


def sigma_log10(line: dict[str, float]) -> float | None:
    if not valid_flux_error(line):
        return None
    return float(float(line["error"]) / (float(line["flux"]) * LN10))


def line_has_precision(line: dict[str, float], name: str) -> bool:
    sigma = sigma_log10(line)
    return sigma is not None and sigma <= LOG_PRECISION_DEX[name]


def line_snr5(line: dict[str, float]) -> bool:
    return valid_flux_error(line) and float(line["flux"]) >= UNIFORM_SNR_MIN * float(line["error"])


def row_support(row: dict[str, Any], aperture: str) -> dict[str, bool]:
    lines = row["apertures"][aperture]
    return {
        "finite_positive_errors_all_nine": all(valid_error_only(lines[name]) for name in ALL_LINES),
        "o3n2_four_line_snr5": all(line_snr5(lines[name]) for name in O3N2_LINES),
        "seven_strong_precision": all(line_has_precision(lines[name], name) for name in STRONG_LINES),
        "nine_full_precision": all(line_has_precision(lines[name], name) for name in ALL_LINES),
        "uniform_snr5_nine_line": all(line_snr5(lines[name]) for name in ALL_LINES),
    }


SUPPORT_CATEGORIES = (
    "finite_positive_errors_all_nine",
    "o3n2_four_line_snr5",
    "seven_strong_precision",
    "nine_full_precision",
    "uniform_snr5_nine_line",
)


def support_counts(cell_rows: list[dict[str, Any]]) -> dict[str, Any]:
    n = len(cell_rows)
    result: dict[str, Any] = {"eligible_denominator": int(n), "apertures": {}, "both_apertures": {}}
    row_supports = {aperture: [row_support(row, aperture) for row in cell_rows] for aperture in APERTURES}
    for aperture in APERTURES:
        result["apertures"][aperture] = {
            category: {
                "count": int(sum(support[category] for support in row_supports[aperture])),
                "fraction_of_same_eligible_denominator": (
                    float(sum(support[category] for support in row_supports[aperture]) / n) if n else None
                ),
            }
            for category in SUPPORT_CATEGORIES
        }
    for category in SUPPORT_CATEGORIES:
        paired = sum(
            row_supports[APERTURES[0]][index][category]
            and row_supports[APERTURES[1]][index][category]
            for index in range(n)
        )
        result["both_apertures"][category] = {
            "count": int(paired),
            "fraction_of_same_eligible_denominator": float(paired / n) if n else None,
        }
    return result


def weak_line_stage_counts(cell_rows: list[dict[str, Any]]) -> dict[str, Any]:
    output: dict[str, Any] = {"per_aperture": {}, "both_apertures": {}}
    all_support = {aperture: [row_support(row, aperture) for row in cell_rows] for aperture in APERTURES}
    for aperture in APERTURES:
        base_indices = [i for i, support in enumerate(all_support[aperture]) if support["seven_strong_precision"]]
        per_line = {}
        for weak in WEAK_LINES:
            invalid = insufficient = supported = 0
            for index in base_indices:
                line = cell_rows[index]["apertures"][aperture][weak]
                if not valid_flux_error(line):
                    invalid += 1
                elif not line_has_precision(line, weak):
                    insufficient += 1
                else:
                    supported += 1
            per_line[weak] = {
                "starting_rows_with_all_seven_strong_lines": int(len(base_indices)),
                "lack_of_valid_positive_finite_flux_or_error": int(invalid),
                "valid_flux_error_but_precision_above_threshold": int(insufficient),
                "passes_precision_threshold": int(supported),
                "threshold_sigma_log10_flux_dex": float(LOG_PRECISION_DEX[weak]),
            }
        output["per_aperture"][aperture] = per_line

    both_base = [
        index for index in range(len(cell_rows))
        if all_support[APERTURES[0]][index]["seven_strong_precision"]
        and all_support[APERTURES[1]][index]["seven_strong_precision"]
    ]
    for weak in WEAK_LINES:
        invalid_any = insufficient_any = passes_both = 0
        for index in both_base:
            lines = [cell_rows[index]["apertures"][aperture][weak] for aperture in APERTURES]
            if any(not valid_flux_error(line) for line in lines):
                invalid_any += 1
            elif any(not line_has_precision(line, weak) for line in lines):
                insufficient_any += 1
            else:
                passes_both += 1
        output["both_apertures"][weak] = {
            "starting_rows_with_all_seven_strong_lines_in_both_apertures": int(len(both_base)),
            "lack_of_valid_positive_finite_flux_or_error_in_either_aperture": int(invalid_any),
            "valid_flux_error_but_precision_above_threshold_in_either_aperture": int(insufficient_any),
            "passes_precision_threshold_in_both_apertures": int(passes_both),
            "threshold_sigma_log10_flux_dex": float(LOG_PRECISION_DEX[weak]),
        }
    return output


def paired_ratio_change_summary(cell_rows: list[dict[str, Any]]) -> dict[str, Any]:
    paired = [
        row for row in cell_rows
        if all(row_support(row, aperture)["nine_full_precision"] for aperture in APERTURES)
    ]
    changes = {}
    for line in ALL_LINES:
        values = []
        for row in paired:
            ratios = []
            for aperture in APERTURES:
                lines = row["apertures"][aperture]
                ratios.append(math.log10(lines[line]["flux"] / lines[HBETA_LINE]["flux"]))
            values.append(abs(ratios[0] - ratios[1]))
        changes[f"{line}_over_{HBETA_LINE}"] = (
            {"paired_complete_targets": int(len(values)), "median_absolute_3pix_minus_5pix_dex": float(np.median(values))}
            if values else {"paired_complete_targets": 0, "median_absolute_3pix_minus_5pix_dex": None}
        )
    return {
        "paired_complete_nine_line_targets_both_apertures": int(len(paired)),
        "per_ratio_pooled_across_target_median_absolute_change": changes,
        "individual_target_values_reported": False,
        "apertures_share_exposures_no_independence_claim": True,
    }


def analyze_rows(rows: list[dict[str, Any]], join_counts: dict[str, Any]) -> dict[str, Any]:
    cells = []
    gate_cells = []
    for field in FIELDS:
        for bin_name in REDSHIFT_BINS:
            selected = [row for row in rows if row["field"] == field and row["bin"] == bin_name]
            supports = support_counts(selected)
            weak = weak_line_stage_counts(selected)
            ratio_change = paired_ratio_change_summary(selected)
            eligible = len(selected)
            both_full = supports["both_apertures"]["nine_full_precision"]["count"]
            gate_applies = bin_name in ("low", "middle")
            cell_gate = {
                "field": field,
                "redshift_bin": bin_name,
                "gate_applies": bool(gate_applies),
                "eligible_targets": int(eligible),
                "minimum_eligible_targets": MIN_ELIGIBLE,
                "both_aperture_nine_line_supported_targets": int(both_full),
                "minimum_both_aperture_nine_line_supported_targets": MIN_BOTH_APERTURE_FULL,
                "passed": bool(eligible >= MIN_ELIGIBLE and both_full >= MIN_BOTH_APERTURE_FULL) if gate_applies else None,
            }
            cells.append({
                "field": field,
                "redshift_bin": bin_name,
                "redshift_bounds_inclusive_exclusive": list(REDSHIFT_BINS[bin_name]),
                "eligible_targets": int(eligible),
                "support_counts_same_eligible_denominator": supports,
                "weak_line_attrition_after_strong_support": weak,
                "paired_ratio_change": ratio_change,
                "advance_gate": cell_gate,
            })
            if gate_applies:
                gate_cells.append(cell_gate)
    return {
        "protocol": "P-0097",
        "scope": "line support and propagated measurement precision; no oxygen abundance recovery or line covariance",
        "source_pin": load_pin(),
        "identity_join_counts": join_counts,
        "line_definition": {
            "strong_lines": list(STRONG_LINES),
            "weak_lines": list(WEAK_LINES),
            "strong_sigma_log10_flux_threshold_dex": 0.035,
            "weak_sigma_log10_flux_threshold_dex": {line: LOG_PRECISION_DEX[line] for line in WEAK_LINES},
            "error_propagation": "sigma_log10_flux = flux_error / (flux * ln(10)); no covariance assumed or recovered",
            "o2_3727_definition": "released blended doublet proxy; no external doublet fit",
            "four_line_detection": "Hbeta, Halpha, OIII5007, NII6584 each have finite positive flux/error and S/N >= 5",
            "uniform_snr5": "descriptive all-nine-line S/N >= 5 configuration only",
        },
        "cell_results": cells,
        "broad_comparison_support_gate": {
            "minimum_eligible_per_low_or_middle_field_cell": MIN_ELIGIBLE,
            "minimum_both_aperture_nine_line_targets_per_low_or_middle_field_cell": MIN_BOTH_APERTURE_FULL,
            "four_required_cells": gate_cells,
            "passed": bool(all(cell["passed"] for cell in gate_cells)),
            "high_bin_is_descriptive_only": True,
        },
        "interpretation_limit": (
            "Unavailable errors can reflect spectral coverage or fit failures. Positive flux/precision "
            "thresholds select the measured-line population and are not an unbiased census. Paired "
            "apertures share exposures."
        ),
    }


def load_and_score(path: Path = INPUT_DIR / FITS_FILE) -> dict[str, Any]:
    # Header-only check and exact source pin occur before any table .data access.
    schema = schema_only(path)
    from astropy.io import fits

    with fits.open(path, mode="readonly", memmap=True) as hdus:
        tables = {
            name: {column: hdus[name].data[column] for column in columns}
            for name, columns in expected_columns().items()
        }
        rows, counts = assemble_eligible_rows(tables)
    result = analyze_rows(rows, counts)
    result["source_schema_header_only_preflight"] = schema
    result["status"] = "scored"
    return result


def synthetic_table_rows(
    uid: str,
    field: str,
    z: float,
    nircam: int,
    flux_scale: float = 1.0,
) -> dict[str, dict[str, Any]]:
    metadata = {"Unique_ID": uid, "Field": field, "z_Spec": z, "z_Spec_flag": "A", "NIRCam_DR5_ID": nircam}
    tables = {"Obs_info": metadata}
    for aperture in APERTURES:
        table = {"Unique_ID": uid, "NIRCam_DR5_ID": nircam}
        for index, line in enumerate(ALL_LINES):
            flux = flux_scale * (10.0 + index)
            error = flux * LN10 * LOG_PRECISION_DEX[line] * 0.8
            table[f"{line}_flux"] = flux
            table[f"{line}_flux_err"] = error
        tables[aperture] = table
    return tables


def make_synthetic_tables() -> dict[str, dict[str, np.ndarray]]:
    records = [synthetic_table_rows("a", "GN", 2.5, 11),
               synthetic_table_rows("b", "GN", 4.0, 12),
               synthetic_table_rows("c", "GS", 5.8, 13)]
    return {
        extension: {column: np.asarray([record[extension][column] for record in records])
                    for column in records[0][extension]}
        for extension in RELEVANT_EXTENSIONS
    }


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    check(P0073.unambiguous_index(["A", "B", "A", " C "]) == ({"B": 1, "C": 3}, {"A"}),
          "P-0073 exact Unique_ID duplicate semantics changed")
    tables = make_synthetic_tables()
    rows, counts = assemble_eligible_rows(tables)
    check(len(rows) == 3 and counts["eligible_targets"] == 3,
          "synthetic metadata/Unique_ID denominator is wrong")
    check(counts["eligible_by_field_and_bin"] == {"GN": {"low": 1, "middle": 1, "high": 0},
                                                    "GS": {"low": 0, "middle": 0, "high": 1}},
          "field/redshift edges or field labels were misclassified")
    check([redshift_bin(z) for z in (2.05, 3.5, 5.25, 5.4, 6.7)]
          == ["low", "middle", None, "high", None],
          "declared redshift boundaries or deliberate gap changed")

    # One duplicate Unique_ID in any required table removes that UID, while
    # repeated NIRCam IDs within GN remove every corresponding parent row.
    denominator_tables = make_synthetic_tables()
    extra_record = synthetic_table_rows("d", "GN", 2.7, 12)
    for extension in RELEVANT_EXTENSIONS:
        for column, values in denominator_tables[extension].items():
            denominator_tables[extension][column] = np.concatenate(
                [values, np.asarray([extra_record[extension][column]])]
            )
    duplicate_aperture = denominator_tables["R1000_5pix"]
    for column, values in list(duplicate_aperture.items()):
        duplicate_aperture[column] = np.concatenate([values, values[:1]])
    denominator_rows, denominator_counts = assemble_eligible_rows(denominator_tables)
    check(len(denominator_rows) == 1 and denominator_counts["eligible_targets"] == 1
          and denominator_counts["unique_ids_duplicated_in_any_relevant_extension"] == 1
          and denominator_counts["counterpart_duplicated_within_field"] == 2,
          "eligible denominator did not exclude duplicate Unique_ID and all duplicate counterparts")

    misaligned_tables = make_synthetic_tables()
    misaligned_tables["R1000_5pix"]["NIRCam_DR5_ID"][0] = 999
    try:
        assemble_eligible_rows(misaligned_tables)
        aligned = False
    except ValueError as error:
        aligned = "counterpart ID disagrees" in str(error)
    check(aligned, "eligible counterpart mismatch did not fail closed")

    summary = analyze_rows(rows, counts)
    low_gn = next(cell for cell in summary["cell_results"] if cell["field"] == "GN" and cell["redshift_bin"] == "low")
    check(low_gn["support_counts_same_eligible_denominator"]["apertures"]["R1000_3pix"][
        "nine_full_precision"]["count"] == 1,
        "linearly propagated precision threshold did not support boundary fixture")

    # Distinguish invalid weak-line data from valid data with insufficient precision.
    row_invalid = rows[0]
    row_invalid["apertures"]["R1000_3pix"]["O3_4363"]["flux"] = float("nan")
    row_poor = rows[1]
    row_poor["apertures"]["R1000_3pix"]["Ne3_3869"]["error"] = (
        row_poor["apertures"]["R1000_3pix"]["Ne3_3869"]["flux"] * LN10 * 0.20
    )
    attrition = weak_line_stage_counts([row_invalid, row_poor])
    check(attrition["per_aperture"]["R1000_3pix"]["O3_4363"][
        "lack_of_valid_positive_finite_flux_or_error"] == 1,
        "invalid flux was conflated with a precision failure")
    check(attrition["per_aperture"]["R1000_3pix"]["Ne3_3869"][
        "valid_flux_error_but_precision_above_threshold"] == 1,
        "valid but imprecise weak line was conflated with missing coverage")

    # A mode-specific failure must reduce within-target intersection, not its denominator.
    row_invalid["apertures"]["R1000_5pix"]["O3_4363"]["error"] = float("nan")
    support = support_counts([row_invalid, row_poor])
    check(support["eligible_denominator"] == 2
          and support["both_apertures"]["nine_full_precision"]["count"] == 0,
          "paired support intersection changed its eligible denominator")

    # S/N detection and error-only coverage are separate concepts.
    snr_row = synthetic_table_rows("snr", "GS", 3.0, 99)
    snr_tables = {extension: {key: np.asarray([value]) for key, value in table.items()}
                  for extension, table in snr_row.items()}
    snr_eligible, _ = assemble_eligible_rows(snr_tables)
    snr_eligible[0]["apertures"]["R1000_3pix"]["HBaA_6563"]["error"] = 0.3 * snr_eligible[0]["apertures"]["R1000_3pix"]["HBaA_6563"]["flux"]
    snr_support = row_support(snr_eligible[0], "R1000_3pix")
    check(snr_support["finite_positive_errors_all_nine"] and not snr_support["o3n2_four_line_snr5"],
          "finite error coverage was conflated with four-line S/N detection")

    # Paired ratio summaries expose only aggregate medians and treat shared Hbeta exactly.
    ratio_row = assemble_eligible_rows(snr_tables)[0][0]
    ratio = paired_ratio_change_summary([ratio_row])
    check(ratio["paired_complete_nine_line_targets_both_apertures"] == 1
          and ratio["per_ratio_pooled_across_target_median_absolute_change"][
              f"{HBETA_LINE}_over_{HBETA_LINE}"]["median_absolute_3pix_minus_5pix_dex"] == 0.0
          and not ratio["individual_target_values_reported"],
          "paired ratio summary leaked row values or mishandled Hbeta")
    check(summary["broad_comparison_support_gate"]["passed"] is False,
          "small synthetic fixture unexpectedly passed the broad support gate")
    return {
        "protocol": "P-0097",
        "status": "synthetic_checks_passed",
        "synthetic_assertions": checks,
        "real_values_accessed": False,
        "real_score_computed": False,
        "categories_checked": [
            "unique ID/counterpart joins", "field and redshift bins", "error coverage", "S/N detection",
            "strong/full propagated precision", "weak-line invalid versus imprecise attrition",
            "within-target aperture intersection", "paired aggregate ratio change", "support gate",
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only controls")
    modes.add_argument("--schema-only", action="store_true", help="read pinned FITS headers only")
    modes.add_argument("--score", action="store_true", help="read flux/error values after code freeze")
    parser.add_argument("--data", type=Path, default=INPUT_DIR / FITS_FILE)
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    args = parser.parse_args()
    started = time.perf_counter()
    try:
        if args.self_test:
            result = self_test()
        elif args.schema_only:
            result = {"protocol": "P-0097", **schema_only(args.data)}
        else:
            result = load_and_score(args.data)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except Exception as error:
        result = {"protocol": "P-0097", "status": "blocked_before_score", "reason": str(error)}
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
