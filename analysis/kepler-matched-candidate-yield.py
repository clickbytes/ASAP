"""P-0082 outcome-blind matched roster and pinned DR25 candidate yield.

``--roster-only`` reads the PAST-II chemistry/kinematics allowlist plus the
P-0048 DR25 stellar design file, then writes an ordered local KIC pair roster.
It never opens a KOI file. ``--score`` requires a manifest pinning that roster
and a complete official DR25 KOI extract before it reads candidate outcomes.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / ".git" / "asap-session-inputs"
DEFAULT_DESIGN = INPUTS / "kepler-dr25-design-stellar.csv"
DEFAULT_PAST = INPUTS / "past2-kepler-table3.tsv"
DEFAULT_P0048_MANIFEST = ROOT / "research" / "kepler-visibility-input-hashes.json"
DEFAULT_MANIFEST = ROOT / "research" / "kepler-matched-candidate-yield-hashes.json"
DEFAULT_KOI = INPUTS / "kepler-dr25-koi.csv"
DEFAULT_ROSTER = INPUTS / "kepler-matched-candidate-yield-roster.json"
DEFAULT_OUTPUT = ROOT / "results" / "kepler-matched-candidate-yield.json"

PAST_COLUMNS = ("KIC", "Fe/H", "a/Fe", "TD/D", "kmag")
DESIGN_COLUMNS = (
    "kepid", "teff", "mass", "radius", "dutycycle", "dataspan",
    "rrmscdpp01p5", "rrmscdpp03p0", "rrmscdpp06p0", "rrmscdpp09p0",
    "rrmscdpp12p0", "rrmscdpp15p0",
)
KOI_COLUMNS = (
    "kepid", "kepoi_name", "koi_pdisposition", "koi_score", "koi_period", "koi_prad",
)
COVARIATES = (
    "teff_k", "mass_msun", "radius_rsun", "kmag", "dutycycle",
    "ln_dataspan_days", "ln_cdpp3_ppm", "ln_cdpp6_ppm",
)
CALIPERS = np.asarray((150.0, 0.10, 0.08, 0.6, 0.07, 0.10, 0.30, 0.30), dtype=float)
BOOTSTRAP_DRAWS = 20_000
BOOTSTRAP_SEED = 82_008_2026
MAIN_SCORE_MIN = 0.90
SENSITIVITY_SCORE_MIN = 0.80


def fail(message: str) -> None:
    raise ValueError(message)


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        fail(f"cannot load shared helper module: {path.name}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


P0066 = load_module("asap_kepler_native_visibility_for_p0082", ROOT / "analysis" / "kepler-native-visibility.py")
P0048 = P0066.p48


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_json(value: dict) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                        allow_nan=False) + "\n").encode("ascii")


def _read_past(path: Path) -> tuple[list[dict[str, str]], dict]:
    header, wanted = P0048._header_tsv(path, "PAST-II", PAST_COLUMNS)
    records: list[dict[str, str]] = []
    with path.open("rb") as stream:
        passed_header = False
        for raw in stream:
            if not passed_header:
                if raw.strip() and not raw.lstrip().startswith(b"#"):
                    passed_header = True
                continue
            if not raw.strip() or raw.lstrip().startswith(b"#"):
                continue
            if raw.rstrip(b"\r\n").count(b"\t") + 1 != len(header):
                fail("PAST-II row field count differs from header")
            selected = P0048._selected_tsv_fields(raw, wanted)
            if selected:
                records.append(selected)
    return records, {
        "header_columns": len(header),
        "selected_fields": list(PAST_COLUMNS),
        "selected_rows": len(records),
        "Np_value_read": False,
        "other_unselected_values_decoded": False,
    }


def _json_object(path: Path, label: str) -> dict:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        fail(f"{label} is unavailable or invalid JSON")
    if not isinstance(value, dict):
        fail(f"{label} must be a JSON object")
    return value


def _manifest_source(manifest: dict, key: str, path: Path, expected_columns: tuple[str, ...],
                     *, require_url: bool = True) -> dict:
    source = manifest.get("sources", {}).get(key)
    if not isinstance(source, dict):
        fail(f"manifest source is missing: {key}")
    if source.get("file") != path.name:
        fail(f"manifest filename mismatch for {key}")
    digest = source.get("sha256")
    if not isinstance(digest, str) or len(digest) != 64:
        fail(f"manifest SHA-256 missing for {key}")
    if source.get("permitted_columns") != list(expected_columns):
        fail(f"manifest permitted-column list mismatch for {key}")
    if require_url and not isinstance(source.get("source_url"), str):
        fail(f"manifest source URL missing for {key}")
    if not path.is_file():
        fail(f"input file missing for {key}")
    actual = sha256_file(path)
    if actual != digest:
        fail(f"input SHA-256 mismatch for {key}")
    return source


def verify_base_sources(past_path: Path, design_path: Path, manifest_path: Path) -> dict:
    manifest = _json_object(manifest_path, "P-0048 source manifest")
    if manifest.get("protocol") != "P-0048":
        fail("P-0048 source manifest protocol mismatch")
    # P-0048's original manifest predates the P-0082 kmag allowlist. It pins
    # bytes and source identity; this script's parser enforces the five fields.
    for key, path in (("past_ii", past_path), ("kepler_dr25_stellar", design_path)):
        source = manifest.get("sources", {}).get(key)
        if not isinstance(source, dict) or source.get("file") != path.name:
            fail(f"P-0048 manifest source mismatch for {key}")
        digest = source.get("sha256")
        if not isinstance(digest, str) or len(digest) != 64 or not path.is_file():
            fail(f"P-0048 source unavailable for {key}")
        if sha256_file(path) != digest:
            fail(f"P-0048 source SHA-256 mismatch for {key}")
    return manifest


def population_from_sources(past_path: Path, design_path: Path) -> tuple[list[dict], dict]:
    past_rows, past_read = _read_past(past_path)
    design_rows, design_read = P0048.read_design(design_path)

    # Reuse the P-0066 join and P-0048 exact eligibility. The extra PAST-II
    # field is separately joined after the same unique-key rule is applied.
    population, p0066_counts = P0066.keyed_p0048_population(past_rows, design_rows)
    past_by_kic, past_key_counts = P0048._unique_by_kic(past_rows, "KIC", "PAST-II P-0082")
    kept = []
    invalid_kmag = 0
    for row in population:
        kmag = P0048._float_or_none(past_by_kic[row["KIC"]].get("kmag"))
        if kmag is None or not 0.0 <= kmag <= 30.0:
            invalid_kmag += 1
            continue
        design_values = row
        kept.append({
            **row,
            "kmag": kmag,
            "ln_dataspan_days": math.log(float(design_values["dataspan_days"])),
            "ln_cdpp3_ppm": math.log(float(design_values["cdpp_ppm"][1])),
            "ln_cdpp6_ppm": math.log(float(design_values["cdpp_ppm"][2])),
        })
    counts = {
        **p0066_counts,
        "past_parser": past_read,
        "stellar_parser": design_read,
        "past_unique_keys_reused_for_kmag": past_key_counts,
        "eligible_joined_before_kmag_check": len(population),
        "eligible_joined_after_kmag_check": len(kept),
        "invalid_or_out_of_range_kmag_removed": invalid_kmag,
        "outcome_fields_read": False,
        "PAST_II_Np_read": False,
    }
    return kept, counts


def covariate_vector(row: dict) -> np.ndarray:
    return np.asarray([float(row[name]) for name in COVARIATES], dtype=float)


def _finite_range(values: Iterable[float]) -> dict:
    array = np.asarray(list(values), dtype=float)
    if array.size == 0:
        return {"min": None, "median": None, "max": None}
    return {"min": float(np.min(array)), "median": float(np.median(array)),
            "max": float(np.max(array))}


def match_pairs(population: list[dict]) -> tuple[list[tuple[int, int]], dict]:
    solar = [row for row in population if row["proxy_class"] == "solar_like"]
    controls = [row for row in population if row["proxy_class"] == "remainder"]
    solar_vectors = np.vstack([covariate_vector(row) for row in solar]) if solar else np.empty((0, len(COVARIATES)))
    control_vectors = np.vstack([covariate_vector(row) for row in controls]) if controls else np.empty((0, len(COVARIATES)))
    control_kics = np.asarray([int(row["KIC"]) for row in controls], dtype=np.int64)
    candidate_order: dict[int, np.ndarray] = {}
    candidate_counts: dict[int, int] = {}
    for index, target in enumerate(solar):
        delta = control_vectors - solar_vectors[index]
        inside = np.all(np.abs(delta) <= CALIPERS, axis=1)
        indices = np.flatnonzero(inside)
        distances = np.linalg.norm(delta[indices] / CALIPERS, axis=1)
        order = np.lexsort((control_kics[indices], distances))
        target_kic = int(target["KIC"])
        candidate_order[target_kic] = indices[order]
        candidate_counts[target_kic] = int(indices.size)

    ordered_targets = sorted(solar, key=lambda row: (candidate_counts[int(row["KIC"])], int(row["KIC"])))
    used_controls: set[int] = set()
    pairs: list[tuple[int, int]] = []
    for target in ordered_targets:
        target_kic = int(target["KIC"])
        control_kic = next((int(control_kics[index]) for index in candidate_order[target_kic]
                            if int(control_kics[index]) not in used_controls), None)
        if control_kic is None:
            continue
        used_controls.add(control_kic)
        pairs.append((target_kic, control_kic))

    support_counts = [candidate_counts[int(row["KIC"])] for row in solar]
    return pairs, {
        "solar_proxy_targets": len(solar),
        "remainder_control_pool": len(controls),
        "solar_targets_with_any_in_caliper_control": sum(count > 0 for count in support_counts),
        "candidate_count_min_median_max": _finite_range(support_counts),
        "matched_pairs": len(pairs),
        "unmatched_solar_targets": len(solar) - len(pairs),
        "at_least_1000_pair_gate": len(pairs) >= 1000,
        "matching_rule": "ascending original in-caliper candidate count, target KIC tie; nearest unused control by caliper-scaled Euclidean distance, control KIC tie",
    }


def balance_summary(population: list[dict], pairs: list[tuple[int, int]]) -> dict:
    keyed = {int(row["KIC"]): row for row in population}
    result = {}
    for index, name in enumerate(COVARIATES):
        diffs = np.asarray([covariate_vector(keyed[target])[index] - covariate_vector(keyed[control])[index]
                            for target, control in pairs], dtype=float)
        proxy_values = np.asarray([covariate_vector(keyed[target])[index] for target, _ in pairs], dtype=float)
        control_values = np.asarray([covariate_vector(keyed[control])[index] for _, control in pairs], dtype=float)
        abs_range = _finite_range(np.abs(diffs))
        result[name] = {
            "proxy_minus_control_range": _finite_range(diffs),
            "absolute_imbalance_min_median_max": abs_range,
            "maximum_absolute_imbalance": abs_range["max"],
            "median_absolute_imbalance": abs_range["median"],
            "matched_proxy_value_range": _finite_range(proxy_values),
            "matched_control_value_range": _finite_range(control_values),
            "inclusive_caliper": float(CALIPERS[index]),
        }
    return {"covariates": result, "all_pairs_within_inclusive_calipers": all(
        abs(result[name]["proxy_minus_control_range"][key]) <= float(CALIPERS[index])
        for index, name in enumerate(COVARIATES) for key in ("min", "max")
        if result[name]["proxy_minus_control_range"][key] is not None)}


def _roster_base(pairs: list[tuple[int, int]]) -> dict:
    return {"protocol": "P-0082", "pairs": [[int(a), int(b)] for a, b in pairs]}


def roster_digest(pairs: list[tuple[int, int]]) -> str:
    return hashlib.sha256(canonical_json(_roster_base(pairs))).hexdigest()


def validate_pairs(pairs: list[tuple[int, int]]) -> None:
    targets = [a for a, _ in pairs]
    controls = [b for _, b in pairs]
    if any(a <= 0 or b <= 0 or a == b for a, b in pairs):
        fail("roster contains invalid KIC pair")
    if len(set(targets)) != len(targets) or len(set(controls)) != len(controls):
        fail("roster is not one-to-one")


def roster_only(past_path: Path, design_path: Path, p0048_manifest_path: Path,
                roster_path: Path) -> dict:
    verify_base_sources(past_path, design_path, p0048_manifest_path)
    population, input_counts = population_from_sources(past_path, design_path)
    pairs, support = match_pairs(population)
    validate_pairs(pairs)
    balance = balance_summary(population, pairs)
    if not balance["all_pairs_within_inclusive_calipers"]:
        fail("internal matching error: a pair exceeds an inclusive caliper")
    base = _roster_base(pairs)
    digest = hashlib.sha256(canonical_json(base)).hexdigest()
    envelope = {**base, "sha256": digest, "sha256_definition": "SHA-256 of canonical JSON with sha256 fields omitted"}
    roster_path.parent.mkdir(parents=True, exist_ok=True)
    roster_path.write_bytes(canonical_json(envelope))
    return {
        "protocol": "P-0082",
        "mode": "roster_only",
        "roster_file": str(roster_path),
        "roster_sha256": digest,
        "roster_file_sha256": sha256_file(roster_path),
        "input_sha256": {"past_ii": sha256_file(past_path), "kepler_dr25_stellar": sha256_file(design_path)},
        "input_counts": input_counts,
        "support": support,
        "balance": balance,
        "kic_values_printed": False,
        "KOI_file_opened": False,
        "candidate_outcomes_read": False,
    }


def read_roster(path: Path, expected_sha: str, expected_pairs: int | None = None) -> tuple[list[tuple[int, int]], dict]:
    payload = _json_object(path, "local P-0082 roster")
    if payload.get("protocol") != "P-0082" or not isinstance(payload.get("pairs"), list):
        fail("local roster protocol or pair list is invalid")
    pairs = []
    for pair in payload["pairs"]:
        if not isinstance(pair, list) or len(pair) != 2 or any(type(value) is not int for value in pair):
            fail("local roster pair encoding is invalid")
        pairs.append((pair[0], pair[1]))
    validate_pairs(pairs)
    actual = roster_digest(pairs)
    if payload.get("sha256") != actual or actual != expected_sha:
        fail("roster digest does not match the manifest pin")
    if expected_pairs is not None and len(pairs) != expected_pairs:
        fail("roster pair count does not match manifest pin")
    return pairs, {"pair_count": len(pairs), "roster_sha256": actual, "roster_file_sha256": sha256_file(path)}


def _header_csv(path: Path, expected: tuple[str, ...], label: str) -> tuple[list[str], dict[str, int]]:
    with path.open("r", encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        try:
            names = next(reader)
        except StopIteration:
            fail(f"{label} CSV has no header")
    if tuple(names) != expected:
        fail(f"{label} CSV header differs from the frozen exact allowlist")
    return names, {name: index for index, name in enumerate(names)}


def read_koi(path: Path, expected_rows: int) -> tuple[list[dict[str, str]], dict]:
    header, wanted = _header_csv(path, KOI_COLUMNS, "DR25 KOI")
    rows = []
    with path.open("r", encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader, None) != header:
            fail("DR25 KOI header changed between schema and row pass")
        for values in reader:
            if not values:
                continue
            if len(values) != len(header):
                fail("DR25 KOI row field count differs from header")
            rows.append({name: values[wanted[name]].strip() for name in KOI_COLUMNS})
    if len(rows) != expected_rows:
        fail("DR25 KOI data row count does not match the pinned complete extract")
    return rows, {"header_columns": len(header), "selected_fields": list(KOI_COLUMNS),
                  "data_rows": len(rows), "row_count_pin_verified": True}


def _positive_int(value: str | None) -> int | None:
    number = P0048._int_or_none(value)
    return number if number is not None and number > 0 else None


def candidate_systems(rows: list[dict[str, str]]) -> tuple[set[int], set[int], dict]:
    candidate_ids: set[str] = set()
    systems_main: set[int] = set()
    systems_sens: set[int] = set()
    invalid_numeric_candidate_rows = 0
    candidate_disposition_rows = 0
    for row in rows:
        candidate_id = row.get("kepoi_name", "").strip()
        if not candidate_id or candidate_id in candidate_ids:
            fail("DR25 KOI candidate identifiers are missing or duplicated")
        candidate_ids.add(candidate_id)
        kic = _positive_int(row.get("kepid"))
        if kic is None:
            fail("DR25 KOI row has an invalid KIC key")
        disposition = row.get("koi_pdisposition", "").strip().upper()
        if disposition != "CANDIDATE":
            # Outcome numbers on other dispositions are deliberately ignored.
            continue
        candidate_disposition_rows += 1
        score = P0048._float_or_none(row.get("koi_score"))
        period = P0048._float_or_none(row.get("koi_period"))
        radius = P0048._float_or_none(row.get("koi_prad"))
        if score is None or period is None or radius is None:
            invalid_numeric_candidate_rows += 1
            continue
        base_bounds = 5.0 <= period <= 30.0 and 2.0 <= radius <= 4.0
        if base_bounds and MAIN_SCORE_MIN <= score <= 1.0:
            systems_main.add(kic)
        if base_bounds and SENSITIVITY_SCORE_MIN <= score <= 1.0:
            systems_sens.add(kic)
    return systems_main, systems_sens, {
        "unique_candidate_ids": len(candidate_ids),
        "candidate_disposition_rows": candidate_disposition_rows,
        "candidate_disposition_rows_with_nonfinite_or_missing_numeric_fields": invalid_numeric_candidate_rows,
        "main_eligible_candidate_rows": None,
        "outcome_rows_for_non_candidate_dispositions_numeric_fields_parsed": False,
    }


def _yield_summary(pairs: list[tuple[int, int]], proxy_positive: set[int], control_positive: set[int]) -> dict:
    proxy = np.asarray([int(target in proxy_positive) for target, _ in pairs], dtype=float)
    control = np.asarray([int(control_kic in control_positive) for _, control_kic in pairs], dtype=float)
    n = len(pairs)
    if n == 0:
        fail("cannot score an empty paired roster")
    difference = float(np.mean(proxy - control))
    proxy_rate = float(np.mean(proxy))
    control_rate = float(np.mean(control))
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = np.empty(BOOTSTRAP_DRAWS, dtype=float)
    offset = 0
    while offset < BOOTSTRAP_DRAWS:
        size = min(512, BOOTSTRAP_DRAWS - offset)
        index = rng.integers(0, n, size=(size, n))
        draws[offset:offset + size] = np.mean(proxy[index] - control[index], axis=1)
        offset += size
    low, high = (float(x) for x in np.quantile(draws, (0.025, 0.975), method="linear"))
    both = int(np.sum((proxy == 1) & (control == 1)))
    proxy_only = int(np.sum((proxy == 1) & (control == 0)))
    control_only = int(np.sum((proxy == 0) & (control == 1)))
    neither = int(np.sum((proxy == 0) & (control == 0)))
    discordant = proxy_only + control_only
    return {
        "pair_count": n,
        "four_matched_binary_cells": {
            "both_positive": both, "proxy_only_positive": proxy_only,
            "control_only_positive": control_only, "neither_positive": neither,
        },
        "proxy_positive_systems": int(np.sum(proxy)),
        "control_positive_systems": int(np.sum(control)),
        "proxy_yield": proxy_rate,
        "control_yield": control_rate,
        "proxy_minus_control_yield": difference,
        "proxy_over_control_yield_ratio": (proxy_rate / control_rate if control_rate > 0.0 else None),
        "paired_bootstrap_95_percentile_interval": [low, high],
        "paired_bootstrap_draws": BOOTSTRAP_DRAWS,
        "paired_bootstrap_seed": BOOTSTRAP_SEED,
        "discordant_pairs": discordant,
        "at_least_20_discordant_pairs": discordant >= 20,
        "interval_excludes_zero": low > 0.0 or high < 0.0,
        "absolute_difference_at_least_0_005": abs(difference) >= 0.005,
        "detected_yield_association_gate": discordant >= 20 and (low > 0.0 or high < 0.0) and abs(difference) >= 0.005,
    }


def score(past_path: Path, design_path: Path, koi_path: Path, roster_path: Path,
          manifest_path: Path) -> dict:
    manifest = _json_object(manifest_path, "P-0082 score manifest")
    if manifest.get("protocol") != "P-0082":
        fail("P-0082 score manifest protocol mismatch")
    sources = manifest.get("sources")
    if not isinstance(sources, dict):
        fail("P-0082 source manifest section missing")
    _manifest_source(manifest, "past_ii", past_path, PAST_COLUMNS)
    _manifest_source(manifest, "kepler_dr25_stellar", design_path, DESIGN_COLUMNS)
    koi_source = _manifest_source(manifest, "kepler_dr25_koi", koi_path, KOI_COLUMNS)
    roster_pin = manifest.get("roster")
    if not isinstance(roster_pin, dict) or roster_pin.get("file") != roster_path.name:
        fail("P-0082 roster pin missing or filename mismatched")
    pinned_roster_sha = roster_pin.get("sha256")
    pair_count = roster_pin.get("pair_count")
    if not isinstance(pinned_roster_sha, str) or type(pair_count) is not int:
        fail("P-0082 roster digest or pair-count pin missing")
    pairs, roster_metadata = read_roster(roster_path, pinned_roster_sha, pair_count)

    count_pin = koi_source.get("row_count", koi_source.get("published_row_count"))
    if type(count_pin) is not int or count_pin < 0:
        fail("KOI manifest requires an authoritative row_count or published_row_count")
    koi_rows, koi_read = read_koi(koi_path, count_pin)
    main_positive, sensitivity_positive, koi_summary = candidate_systems(koi_rows)
    roster_keys = {key for pair in pairs for key in pair}
    main_positive &= roster_keys
    sensitivity_positive &= roster_keys
    proxy_kics = {target for target, _ in pairs}
    control_kics = {control for _, control in pairs}
    main = _yield_summary(pairs, main_positive & proxy_kics, main_positive & control_kics)
    sensitivity = _yield_summary(pairs, sensitivity_positive & proxy_kics, sensitivity_positive & control_kics)
    return {
        "protocol": "P-0082",
        "mode": "score",
        "source_sha256": {key: sources[key]["sha256"] for key in ("past_ii", "kepler_dr25_stellar", "kepler_dr25_koi")},
        "roster": roster_metadata,
        "koi_reader": koi_read,
        "candidate_validation": koi_summary,
        "main_predicate": {"disposition": "CANDIDATE", "score_inclusive": [MAIN_SCORE_MIN, 1.0],
                           "period_days_inclusive": [5.0, 30.0], "radius_earth_inclusive": [2.0, 4.0]},
        "main": main,
        "sensitivity_score_ge_0_80_same_roster": sensitivity,
        "interpretation_limit": "descriptive detected-candidate yield in the chemically selected compact-planet sample; not occurrence, completeness, causation, or intrinsic planet absence",
        "candidate_ids_written": False,
        "KIC_values_written": False,
    }


def _synthetic_population() -> list[dict]:
    def row(kic: int, proxy: str, offset: float = 0.0) -> dict:
        return {
            "KIC": kic, "proxy_class": proxy,
            "teff_k": 5772.0 + offset * 10.0,
            "mass_msun": 1.0 + offset * 0.001,
            "radius_rsun": 1.0 + offset * 0.001,
            "kmag": 12.0 + offset * 0.01,
            "dutycycle": 0.9 + offset * 0.001,
            "ln_dataspan_days": math.log(1400.0) + offset * 0.001,
            "ln_cdpp3_ppm": math.log(20.0) + offset * 0.001,
            "ln_cdpp6_ppm": math.log(22.0) + offset * 0.001,
        }
    return [row(100, "solar_like", 0), row(101, "solar_like", 1),
            row(200, "remainder", 0.1), row(201, "remainder", 1.1)]


def self_test() -> dict:
    population = _synthetic_population()
    pairs, support = match_pairs(population)
    assert pairs == [(100, 200), (101, 201)]
    assert support["matched_pairs"] == 2
    validate_pairs(pairs)
    balance = balance_summary(population, pairs)
    assert balance["all_pairs_within_inclusive_calipers"]
    assert balance["covariates"]["teff_k"]["maximum_absolute_imbalance"] == 1.0

    # A true nearest-neighbor tie resolves by the smaller control KIC.
    tie_population = [
        {**_synthetic_population()[0], "KIC": 10},
        {**_synthetic_population()[1], "KIC": 20},
        {**_synthetic_population()[0], "KIC": 30, "proxy_class": "remainder", "kmag": 12.0},
        {**_synthetic_population()[0], "KIC": 29, "proxy_class": "remainder", "kmag": 12.0},
    ]
    tie_pairs, _ = match_pairs(tie_population)
    assert tie_pairs[0] == (10, 29)

    # Test score/period/radius inclusive endpoints, one positive per system,
    # candidate-ID uniqueness, and ignoring numeric outcomes on non-candidates.
    rows = [
        {"kepid": "10", "kepoi_name": "K001", "koi_pdisposition": "CANDIDATE", "koi_score": "0.90", "koi_period": "5", "koi_prad": "4"},
        {"kepid": "10", "kepoi_name": "K002", "koi_pdisposition": "CANDIDATE", "koi_score": "1", "koi_period": "30", "koi_prad": "2"},
        {"kepid": "20", "kepoi_name": "K003", "koi_pdisposition": "CANDIDATE", "koi_score": "0.80", "koi_period": "10", "koi_prad": "3"},
        {"kepid": "30", "kepoi_name": "K004", "koi_pdisposition": "FALSE POSITIVE", "koi_score": "NaN", "koi_period": "bad", "koi_prad": ""},
    ]
    main, sensitivity, candidate_meta = candidate_systems(rows)
    assert main == {10} and sensitivity == {10, 20}
    assert candidate_meta["unique_candidate_ids"] == 4
    assert not candidate_meta["outcome_rows_for_non_candidate_dispositions_numeric_fields_parsed"]

    summary = _yield_summary([(10, 30), (20, 40), (50, 60)], {10, 50}, {40, 60})
    assert summary["four_matched_binary_cells"] == {
        "both_positive": 1, "proxy_only_positive": 1, "control_only_positive": 1, "neither_positive": 0}
    assert summary["proxy_minus_control_yield"] == 0.0
    assert summary["discordant_pairs"] == 2

    with_duplicate = rows + [{**rows[0], "kepid": "11"}]
    try:
        candidate_systems(with_duplicate)
    except ValueError as error:
        assert "duplicated" in str(error)
    else:
        raise AssertionError("duplicate candidate IDs must be rejected")
    try:
        validate_pairs([(1, 2), (3, 2)])
    except ValueError as error:
        assert "one-to-one" in str(error)
    else:
        raise AssertionError("control reuse must be rejected")

    return {
        "synthetic_assertions": 15,
        "real_roster_rows_read": False,
        "KOI_file_opened": False,
        "candidate_outcomes_read": False,
        "KIC_values_printed": False,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    modes.add_argument("--roster-only", action="store_true", help="freeze local outcome-blind matched KIC pairs")
    modes.add_argument("--score", action="store_true", help="score only after source and roster digest pins exist")
    parser.add_argument("--past", type=Path, default=DEFAULT_PAST)
    parser.add_argument("--design", type=Path, default=DEFAULT_DESIGN)
    parser.add_argument("--p0048-manifest", type=Path, default=DEFAULT_P0048_MANIFEST)
    parser.add_argument("--koi", type=Path, default=DEFAULT_KOI)
    parser.add_argument("--roster", type=Path, default=DEFAULT_ROSTER)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    if args.self_test:
        result = self_test()
    elif args.roster_only:
        result = roster_only(args.past, args.design, args.p0048_manifest, args.roster)
    else:
        result = score(args.past, args.design, args.koi, args.roster, args.manifest)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        result["output_file"] = str(args.output)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
