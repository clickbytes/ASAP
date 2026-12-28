#!/usr/bin/env python3
"""P-0089 outcome-blind roster injection-recovery audit.

``--self-test`` is synthetic-only. ``--score`` uses only the fixed P-0082
matched roster, DR25 stellar radii and P-0034 INJ1 recovery bits. It has no
input path for P-0082 KOI or candidate-yield outcomes.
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
import tempfile
from typing import Any, Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / ".git" / "asap-session-inputs"
DEFAULT_INJECTION = INPUTS / "kepler-dr25-inj1-plti.txt"
DEFAULT_STELLAR = INPUTS / "kepler-dr25-design-stellar.csv"
DEFAULT_ROSTER = INPUTS / "kepler-matched-candidate-yield-roster.json"
DEFAULT_ROSTER_PIN = ROOT / "research" / "kepler-matched-candidate-yield-roster-pin.json"
DEFAULT_P0034_MANIFEST = ROOT / "research" / "kepler-selection-input-hashes.json"
DEFAULT_P0048_MANIFEST = ROOT / "research" / "kepler-visibility-input-hashes.json"
DEFAULT_MANIFEST = ROOT / "research" / "kepler-matched-injection-audit-hashes.json"
DEFAULT_OUTPUT = ROOT / "results" / "kepler-matched-injection-audit.json"

INJECTION_COLUMNS = (
    "KIC_ID", "Sky_Group", "i_period", "N_Transit", "i_depth", "i_dur",
    "EB_injection", "Offset_from_source", "Expected_MES", "Recovered",
)
STELLAR_COLUMNS = (
    "kepid", "teff", "mass", "radius", "dutycycle", "dataspan",
    "rrmscdpp01p5", "rrmscdpp03p0", "rrmscdpp06p0", "rrmscdpp09p0",
    "rrmscdpp12p0", "rrmscdpp15p0",
)
PERIOD_EDGES = (5.0, 10.0, 20.0, 30.0)
RADIUS_EDGES = (2.0, 3.0, 4.0)
MES_EDGES = (0.0, 10.0, 20.0, math.inf)
MIN_PER_GROUP_PER_STRATUM = 10
MIN_COMMON_STRATA = 4
MIN_COMMON_COVERAGE = 0.60
SMALL_DIFFERENCE_LIMIT = 0.05
BOOTSTRAP_DRAWS = 20_000
BOOTSTRAP_SEED = 8_900_826


def load_neighbor(module_name: str, file_path: Path):
    spec = importlib.util.spec_from_file_location(module_name, file_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper {file_path.name}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0034 = load_neighbor("asap_kepler_injection_selection_for_p0089", ROOT / "analysis" / "kepler-injection-selection.py")
P0048 = load_neighbor("asap_kepler_p0048_for_p0089", ROOT / "analysis" / "kepler-hypothetical-visibility.py")
EARTH_RADII_PER_SOLAR_RADIUS = float(P0048.EARTH_RADII_PER_SOLAR_RADIUS)


def fail(message: str) -> None:
    raise ValueError(message)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_json(value: dict) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                        allow_nan=False) + "\n").encode("ascii")


def _read_json(path: Path, label: str) -> dict:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        fail(f"{label} is unavailable or invalid JSON")
        raise error
    if not isinstance(payload, dict):
        fail(f"{label} must be a JSON object")
    return payload


def _positive_int(value: Any) -> int | None:
    number = P0034._int_or_none(value)
    return number if number is not None and number > 0 else None


def load_fixed_roster(roster_path: Path, pin_path: Path) -> tuple[list[tuple[int, int]], dict[int, str], dict]:
    pin = _read_json(pin_path, "P-0082 roster pin")
    if pin.get("protocol") != "P-0082" or pin.get("file") != roster_path.name:
        fail("P-0082 roster pin protocol or filename mismatch")
    if not roster_path.is_file():
        fail("fixed P-0082 roster file is missing")
    envelope_sha = sha256_file(roster_path)
    if envelope_sha != pin.get("envelope_sha256"):
        fail("P-0082 roster envelope digest mismatch")
    envelope = _read_json(roster_path, "local P-0082 roster")
    pairs_raw = envelope.get("pairs")
    if envelope.get("protocol") != "P-0082" or not isinstance(pairs_raw, list):
        fail("local P-0082 roster schema mismatch")
    pairs: list[tuple[int, int]] = []
    for pair in pairs_raw:
        if (not isinstance(pair, list) or len(pair) != 2
                or any(type(value) is not int or value <= 0 for value in pair)):
            fail("local P-0082 roster contains an invalid pair")
        pairs.append((pair[0], pair[1]))
    if len(pairs) != pin.get("pair_count"):
        fail("P-0082 roster pair-count mismatch")
    base = {"protocol": "P-0082", "pairs": [[a, b] for a, b in pairs]}
    canonical_sha = hashlib.sha256(canonical_json(base)).hexdigest()
    if canonical_sha != pin.get("canonical_sha256") or envelope.get("sha256") != canonical_sha:
        fail("P-0082 canonical roster digest mismatch")
    proxies = [a for a, _ in pairs]
    controls = [b for _, b in pairs]
    if (len(set(proxies)) != len(proxies) or len(set(controls)) != len(controls)
            or set(proxies) & set(controls)):
        fail("P-0082 roster violates one-to-one group assignment")
    membership = {kic: "solar_proxy" for kic in proxies}
    membership.update({kic: "control" for kic in controls})
    return pairs, membership, {
        "pair_count": len(pairs),
        "unique_roster_targets": len(membership),
        "canonical_sha256": canonical_sha,
        "envelope_sha256": envelope_sha,
        "pinned_pair_count_verified": True,
        "KIC_values_printed": False,
    }


def read_stellar_radii(path: Path) -> tuple[dict[int, float], dict]:
    if not path.is_file():
        fail("P-0048 DR25 stellar file is missing")
    with path.open("r", encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader, None)
        if tuple(header or ()) != STELLAR_COLUMNS:
            fail("P-0048 DR25 stellar header differs from the frozen schema")
        key_index = STELLAR_COLUMNS.index("kepid")
        radius_index = STELLAR_COLUMNS.index("radius")
        key_counts: dict[int, int] = {}
        values: dict[int, float] = {}
        invalid_key_rows = 0
        invalid_radius_rows = 0
        data_rows = 0
        for fields in reader:
            if not fields:
                continue
            data_rows += 1
            if len(fields) != len(STELLAR_COLUMNS):
                fail("P-0048 DR25 stellar row field count differs from header")
            kic = _positive_int(fields[key_index])
            if kic is None:
                invalid_key_rows += 1
                continue
            key_counts[kic] = key_counts.get(kic, 0) + 1
            try:
                radius = float(fields[radius_index].strip())
            except (TypeError, ValueError, OverflowError):
                invalid_radius_rows += 1
                continue
            if not math.isfinite(radius) or radius <= 0.0:
                invalid_radius_rows += 1
                continue
            values[kic] = radius
        duplicate_keys = {key for key, count in key_counts.items() if count > 1}
        for key in duplicate_keys:
            values.pop(key, None)
    return values, {
        "header_columns": len(header or ()),
        "selected_fields": ["kepid", "radius"],
        "data_rows": data_rows,
        "invalid_kic_rows": invalid_key_rows,
        "invalid_or_nonpositive_radius_rows": invalid_radius_rows,
        "duplicate_kic_keys_removed": len(duplicate_keys),
        "unique_positive_radius_keys": len(values),
    }


def parse_injection(raw: dict[str, str]) -> dict | None:
    kic = _positive_int(raw.get("KIC_ID"))
    if kic is None:
        return None
    return {
        "KIC_ID": kic,
        "Sky_Group": P0034._int_or_none(raw.get("Sky_Group")),
        "i_period": P0034._float_or_none(raw.get("i_period")),
        "N_Transit": P0034._float_or_none(raw.get("N_Transit")),
        "i_depth": P0034._float_or_none(raw.get("i_depth")),
        "i_dur": P0034._float_or_none(raw.get("i_dur")),
        "EB_injection": P0034._int_or_none(raw.get("EB_injection")),
        "Offset_from_source": P0034._int_or_none(raw.get("Offset_from_source")),
        "Expected_MES": P0034._float_or_none(raw.get("Expected_MES")),
        "Recovered": P0034._binary_or_none(raw.get("Recovered")),
    }


def structural_valid(row: dict) -> bool:
    return bool(
        row["Sky_Group"] is not None
        and row["EB_injection"] == 0
        and row["Offset_from_source"] == 0
        and row["i_period"] is not None and row["i_period"] > 0.0
        and row["N_Transit"] is not None and row["N_Transit"] >= 1.0
        and row["i_depth"] is not None and row["i_depth"] > 0.0
        and row["i_dur"] is not None and 0.0 < row["i_dur"] < 15.0
        and row["Expected_MES"] is not None and row["Expected_MES"] >= 0.0
    )


def injected_radius_earth(depth_ppm: float, stellar_radius_solar: float) -> float:
    if (not math.isfinite(depth_ppm) or depth_ppm <= 0.0
            or not math.isfinite(stellar_radius_solar) or stellar_radius_solar <= 0.0):
        raise ValueError("depth and stellar radius must be positive finite values")
    geometric_ratio = math.sqrt(depth_ppm * 1.0e-6)
    radius = geometric_ratio * stellar_radius_solar / EARTH_RADII_PER_SOLAR_RADIUS
    # Keep mathematically exact protocol boundaries inclusive after floating
    # point evaluation of the square root and conversion.
    for boundary in RADIUS_EDGES:
        if abs(radius - boundary) <= 1e-12:
            return boundary
    return radius


def period_bin(value: float) -> int:
    if value < PERIOD_EDGES[0] or value > PERIOD_EDGES[-1]:
        raise ValueError("period lies outside inclusive [5,30] day support")
    if value < PERIOD_EDGES[1]:
        return 0
    if value < PERIOD_EDGES[2]:
        return 1
    return 2


def radius_bin(value: float) -> int:
    if value < RADIUS_EDGES[0] or value > RADIUS_EDGES[-1]:
        raise ValueError("radius lies outside inclusive [2,4] Earth-radius support")
    return 0 if value < RADIUS_EDGES[1] else 1


def mes_bin(value: float) -> int:
    if not math.isfinite(value) or value < 0.0:
        raise ValueError("expected MES must be finite and nonnegative")
    if value < MES_EDGES[1]:
        return 0
    if value < MES_EDGES[2]:
        return 1
    return 2


def stratum_key(row: dict) -> tuple[int, int, int]:
    return (period_bin(float(row["i_period"])), radius_bin(float(row["radius_earth"])),
            mes_bin(float(row["Expected_MES"])))


def stratum_label(key: tuple[int, int, int]) -> str:
    period_labels = ("[5,10)", "[10,20)", "[20,30]")
    radius_labels = ("[2,3)", "[3,4]")
    mes_labels = ("[0,10)", "[10,20)", "[20,infinity)")
    return f"period_days={period_labels[key[0]]};radius_earth={radius_labels[key[1]]};expected_mes={mes_labels[key[2]]}"


def prepare_injections(raw_rows: Iterable[dict[str, str]], membership: dict[int, str],
                       stellar_radii: dict[int, float]) -> tuple[list[dict], dict]:
    raw_rows = list(raw_rows)
    parsed_rows = []
    invalid_kic = 0
    roster_rows = 0
    invalid_structural = 0
    missing_radius = 0
    for raw in raw_rows:
        row = parse_injection(raw)
        if row is None:
            invalid_kic += 1
            continue
        group = membership.get(row["KIC_ID"])
        if group is None:
            continue
        roster_rows += 1
        if not structural_valid(row):
            invalid_structural += 1
            continue
        stellar_radius = stellar_radii.get(row["KIC_ID"])
        if stellar_radius is None:
            missing_radius += 1
            continue
        row["group"] = group
        row["stellar_radius_solar"] = stellar_radius
        row["radius_earth"] = injected_radius_earth(row["i_depth"], stellar_radius)
        parsed_rows.append(row)

    target_counts: dict[int, int] = {}
    for row in parsed_rows:
        kic = int(row["KIC_ID"])
        target_counts[kic] = target_counts.get(kic, 0) + 1
    duplicate_kics = {kic for kic, count in target_counts.items() if count > 1}
    unique_structural = [row for row in parsed_rows if int(row["KIC_ID"]) not in duplicate_kics]

    outside_range = 0
    invalid_recovery = 0
    eligible = []
    for row in unique_structural:
        period = float(row["i_period"])
        radius = float(row["radius_earth"])
        if not (5.0 <= period <= 30.0 and 2.0 <= radius <= 4.0):
            outside_range += 1
            continue
        if row["Recovered"] not in (0, 1):
            invalid_recovery += 1
            continue
        row["recovery"] = int(row["Recovered"])
        eligible.append(row)
    sensitivity = [row for row in eligible if float(row["N_Transit"]) >= 3.0]
    if len({int(row["KIC_ID"]) for row in eligible}) != len(eligible):
        fail("duplicate KIC remains after P-0089 all-copy exclusion")
    return eligible, {
        "input_injection_rows": len(raw_rows),
        "invalid_kic_rows": invalid_kic,
        "roster_member_injection_rows": roster_rows,
        "invalid_flag_or_metadata_rows": invalid_structural,
        "roster_member_rows_without_unique_positive_stellar_radius": missing_radius,
        "structurally_valid_roster_rows_before_period_radius_restriction": len(parsed_rows),
        "duplicate_kics_excluded_all_copies": len(duplicate_kics),
        "duplicate_injection_rows_excluded": sum(target_counts[kic] for kic in duplicate_kics),
        "unique_structural_rows_before_period_radius_restriction": len(unique_structural),
        "outside_inclusive_period_or_radius_ranges": outside_range,
        "invalid_or_missing_recovery_bits": invalid_recovery,
        "eligible_injections_after_primary_filter": len(eligible),
        "eligible_injections_with_at_least_three_transit_opportunities": len(sensitivity),
        "eligible_group_counts": {
            group: sum(row["group"] == group for row in eligible)
            for group in ("solar_proxy", "control")
        },
        "distinct_roster_targets_reused": 0,
        "candidate_yield_or_KOI_inputs_read": False,
    }


def _mean(values: Iterable[float]) -> float | None:
    values = list(values)
    return float(np.mean(values)) if values else None


def _ratio(numerator: float | None, denominator: float | None) -> float | None:
    if numerator is None or denominator is None or denominator == 0.0:
        return None
    return float(numerator / denominator)


def _group_rates(rows: list[dict]) -> dict:
    output = {}
    for group in ("solar_proxy", "control"):
        selected = [row for row in rows if row["group"] == group]
        output[group] = {
            "injections": len(selected),
            "recovered": sum(int(row["recovery"]) for row in selected),
            "recovery_fraction": _mean(row["recovery"] for row in selected),
            "expected_mes_median": _mean([]) if not selected else float(np.median([row["Expected_MES"] for row in selected])),
            "nominal_duration_hours_median": _mean([]) if not selected else float(np.median([row["i_dur"] for row in selected])),
        }
    proxy = output["solar_proxy"]["recovery_fraction"]
    control = output["control"]["recovery_fraction"]
    return {
        "groups": output,
        "proxy_minus_control_recovery_fraction": None if proxy is None or control is None else float(proxy - control),
        "proxy_over_control_recovery_ratio": _ratio(proxy, control),
    }


def _bootstrap_group_stratum_means(values: np.ndarray, rng: np.random.Generator,
                                   draws: int) -> np.ndarray:
    if values.size == 0:
        fail("cannot bootstrap an empty group-stratum")
    output = np.empty(draws, dtype=float)
    chunk = 256
    offset = 0
    while offset < draws:
        size = min(chunk, draws - offset)
        indices = rng.integers(0, values.size, size=(size, values.size))
        output[offset:offset + size] = np.mean(values[indices], axis=1)
        offset += size
    return output


def analyze_sample(rows: list[dict], *, draws: int = BOOTSTRAP_DRAWS,
                   seed: int = BOOTSTRAP_SEED) -> dict:
    group_rows = {group: [row for row in rows if row["group"] == group]
                  for group in ("solar_proxy", "control")}
    raw_rates = _group_rates(rows)
    strata: dict[tuple[int, int, int], dict[str, list[dict]]] = {}
    for row in rows:
        key = stratum_key(row)
        strata.setdefault(key, {"solar_proxy": [], "control": []})[row["group"]].append(row)
    common = [key for key, values in strata.items()
              if len(values["solar_proxy"]) >= MIN_PER_GROUP_PER_STRATUM
              and len(values["control"]) >= MIN_PER_GROUP_PER_STRATUM]
    common.sort()
    counts = {group: len(group_rows[group]) for group in group_rows}
    common_counts = {
        group: sum(len(strata[key][group]) for key in common)
        for group in ("solar_proxy", "control")
    }
    coverage = {
        group: (common_counts[group] / counts[group] if counts[group] else 0.0)
        for group in ("solar_proxy", "control")
    }
    support_ok = (len(common) >= MIN_COMMON_STRATA
                  and all(coverage[group] >= MIN_COMMON_COVERAGE for group in coverage))
    pooled_total = sum(len(strata[key]["solar_proxy"]) + len(strata[key]["control"])
                       for key in common)
    stratum_weights = {
        key: ((len(strata[key]["solar_proxy"]) + len(strata[key]["control"])) / pooled_total)
        for key in common
    } if pooled_total else {}

    std_rates = {"solar_proxy": None, "control": None}
    interval = None
    per_strata = []
    small_difference = False
    if common:
        for group in ("solar_proxy", "control"):
            std_rates[group] = float(sum(
                stratum_weights[key] * _mean(row["recovery"] for row in strata[key][group])
                for key in common
            ))
        rng = np.random.Generator(np.random.PCG64(seed))
        proxy_draws = np.zeros(draws, dtype=float)
        control_draws = np.zeros(draws, dtype=float)
        for key in common:
            weight = stratum_weights[key]
            proxy_values = np.asarray([row["recovery"] for row in strata[key]["solar_proxy"]], dtype=float)
            control_values = np.asarray([row["recovery"] for row in strata[key]["control"]], dtype=float)
            proxy_draws += weight * _bootstrap_group_stratum_means(proxy_values, rng, draws)
            control_draws += weight * _bootstrap_group_stratum_means(control_values, rng, draws)
        diff_draws = proxy_draws - control_draws
        interval = [float(value) for value in np.quantile(diff_draws, (0.025, 0.975), method="linear")]
        std_difference = float(std_rates["solar_proxy"] - std_rates["control"])
        std_ratio = _ratio(std_rates["solar_proxy"], std_rates["control"])
        small_difference = bool(support_ok and interval[0] >= -SMALL_DIFFERENCE_LIMIT
                                and interval[1] <= SMALL_DIFFERENCE_LIMIT)
    else:
        std_difference = None
        std_ratio = None

    for key in sorted(strata):
        groups = strata[key]
        n_proxy = len(groups["solar_proxy"])
        n_control = len(groups["control"])
        retained = key in stratum_weights
        per_strata.append({
            "stratum": stratum_label(key),
            "solar_proxy_count": n_proxy,
            "control_count": n_control,
            "retained_common_stratum": retained,
            "pooled_standardization_weight": stratum_weights.get(key),
            "solar_proxy_recovery_fraction": _mean(row["recovery"] for row in groups["solar_proxy"]),
            "control_recovery_fraction": _mean(row["recovery"] for row in groups["control"]),
            "solar_proxy_expected_mes_median": (float(np.median([row["Expected_MES"] for row in groups["solar_proxy"]])) if n_proxy else None),
            "control_expected_mes_median": (float(np.median([row["Expected_MES"] for row in groups["control"]])) if n_control else None),
            "solar_proxy_nominal_duration_hours_median": (float(np.median([row["i_dur"] for row in groups["solar_proxy"]])) if n_proxy else None),
            "control_nominal_duration_hours_median": (float(np.median([row["i_dur"] for row in groups["control"]])) if n_control else None),
        })

    return {
        "eligible_group_counts": counts,
        "common_strata_count": len(common),
        "common_injections_by_group": common_counts,
        "common_coverage_by_group": coverage,
        "support_gate": {
            "minimum_injections_each_group_each_stratum": MIN_PER_GROUP_PER_STRATUM,
            "minimum_common_strata": MIN_COMMON_STRATA,
            "minimum_each_group_common_coverage": MIN_COMMON_COVERAGE,
            "passed": support_ok,
        },
        "raw": raw_rates,
        "standardized": {
            "solar_proxy_recovery_fraction": std_rates["solar_proxy"],
            "control_recovery_fraction": std_rates["control"],
            "proxy_minus_control_recovery_fraction": std_difference,
            "proxy_over_control_recovery_ratio": std_ratio,
            "conditional_95_percentile_interval": interval,
            "bootstrap_draws": draws if common else 0,
            "bootstrap_bit_generator": "PCG64",
            "bootstrap_seed": seed,
            "small_difference_within_plus_minus_0_05_after_support_gate": small_difference,
            "weights_defined_without_recovery_values": True,
        },
        "strata": per_strata,
    }


def sky_scatter(rows: list[dict], min_per_group: int = 10) -> dict:
    by_sky: dict[int, dict[str, list[dict]]] = {}
    for row in rows:
        by_sky.setdefault(int(row["Sky_Group"]), {"solar_proxy": [], "control": []})[row["group"]].append(row)
    supported = []
    for sky_group in sorted(by_sky):
        values = by_sky[sky_group]
        if len(values["solar_proxy"]) >= min_per_group and len(values["control"]) >= min_per_group:
            supported.append({
                "Sky_Group": sky_group,
                "solar_proxy_count": len(values["solar_proxy"]),
                "control_count": len(values["control"]),
                "solar_proxy_recovery_fraction": _mean(row["recovery"] for row in values["solar_proxy"]),
                "control_recovery_fraction": _mean(row["recovery"] for row in values["control"]),
                "proxy_minus_control": float(_mean(row["recovery"] for row in values["solar_proxy"])
                                              - _mean(row["recovery"] for row in values["control"])),
            })
    return {
        "minimum_injections_each_group_per_sky_group": min_per_group,
        "supported_sky_groups": supported,
        "supported_sky_group_count": len(supported),
        "descriptive_only": True,
    }


def _source_entry(manifest: dict, key: str, path: Path) -> dict:
    source = manifest.get("sources", {}).get(key)
    if not isinstance(source, dict) or source.get("file") != path.name:
        fail(f"P-0089 manifest source mismatch: {key}")
    digest = source.get("sha256")
    if not isinstance(digest, str) or not path.is_file() or sha256_file(path) != digest:
        fail(f"P-0089 source SHA-256 mismatch or file missing: {key}")
    return source


def verify_manifests(injection_path: Path, stellar_path: Path, roster_path: Path,
                     roster_pin_path: Path, manifest_path: Path) -> dict:
    roster_pin = _read_json(roster_pin_path, "P-0082 roster pin")
    manifest = _read_json(manifest_path, "P-0089 source manifest")
    if manifest.get("protocol") != "P-0089":
        fail("P-0089 source manifest protocol mismatch")
    roster_entry = manifest.get("roster")
    if not isinstance(roster_entry, dict):
        fail("P-0089 manifest roster pin missing")
    for key in ("file", "canonical_sha256", "envelope_sha256", "pair_count"):
        if roster_entry.get(key) != roster_pin.get(key):
            fail(f"P-0089 manifest disagrees with committed P-0082 roster pin: {key}")
    if roster_entry.get("file") != roster_path.name:
        fail("P-0089 manifest roster filename mismatch")

    sources = manifest.get("sources")
    if not isinstance(sources, dict):
        fail("P-0089 manifest source list missing")
    inj_source = _source_entry(manifest, "injection", injection_path)
    stellar_source = _source_entry(manifest, "kepler_dr25_stellar", stellar_path)

    p0034 = _read_json(DEFAULT_P0034_MANIFEST, "P-0034 source manifest")
    if p0034.get(injection_path.name) != inj_source.get("sha256"):
        fail("INJ1 hash differs from existing P-0034 manifest")
    p0048 = _read_json(DEFAULT_P0048_MANIFEST, "P-0048 source manifest")
    p0048_stellar = p0048.get("sources", {}).get("kepler_dr25_stellar", {})
    if p0048_stellar.get("file") != stellar_path.name or p0048_stellar.get("sha256") != stellar_source.get("sha256"):
        fail("stellar hash differs from existing P-0048 manifest")

    implementation = manifest.get("implementation")
    if (not isinstance(implementation, dict)
            or implementation.get("file") != Path(__file__).name
            or implementation.get("sha256") != sha256_file(Path(__file__).resolve())):
        fail("P-0089 implementation hash is not pinned")
    return {
        "injection_sha256": inj_source["sha256"],
        "stellar_sha256": stellar_source["sha256"],
        "roster_canonical_sha256": roster_entry["canonical_sha256"],
        "roster_envelope_sha256": roster_entry["envelope_sha256"],
        "implementation_sha256": implementation["sha256"],
        "all_source_and_implementation_pins_verified": True,
    }


def run_score(injection_path: Path, stellar_path: Path, roster_path: Path,
              roster_pin_path: Path, manifest_path: Path) -> dict:
    pins = verify_manifests(injection_path, stellar_path, roster_path, roster_pin_path, manifest_path)
    _pairs, membership, roster_meta = load_fixed_roster(roster_path, roster_pin_path)
    stellar_radii, stellar_meta = read_stellar_radii(stellar_path)
    injection_raw, injection_meta = P0034.read_injections(injection_path)
    eligible, sample_meta = prepare_injections(injection_raw, membership, stellar_radii)
    sensitivity = [row for row in eligible if float(row["N_Transit"]) >= 3.0]
    primary = analyze_sample(eligible)
    sensitivity_result = analyze_sample(sensitivity)
    return {
        "protocol": "P-0089",
        "status": "scored",
        "units": "injection recovery fraction; radius in Earth radii; duration hours; period days",
        "scope": "detector recovery audit on the fixed matched P-0082 targets; not occurrence or a candidate-yield correction",
        "input_pins": pins,
        "roster": roster_meta,
        "stellar_reader": stellar_meta,
        "injection_reader": {
            "format": "P-0034 INJ1 IPAC ASCII",
            "selected_fields": list(INJECTION_COLUMNS),
            **injection_meta,
            "candidate_yield_or_KOI_inputs_read": False,
        },
        "sample_construction": sample_meta,
        "radius_conversion": {
            "geometric_radius_ratio": "sqrt(i_depth_ppm * 1e-6)",
            "earth_radius": "radius_ratio * DR25_radius_Rsun / EARTH_RADII_PER_SOLAR_RADIUS",
            "EARTH_RADII_PER_SOLAR_RADIUS": EARTH_RADII_PER_SOLAR_RADIUS,
            "omits_limb_darkening_and_dilution": True,
        },
        "primary_one_or_more_transit_opportunities": primary,
        "sensitivity_at_least_three_transit_opportunities": sensitivity_result,
        "sky_scatter_descriptive": sky_scatter(eligible),
        "interpretation_limit": "injected recovery does not reproduce true planet size, inclination, false positives, crowding, vetting rank or multi-planet distributions; do not divide observed candidate yield by this recovery fraction",
        "P0082_candidate_yield_outcomes_read": False,
    }


def synthetic_rows() -> list[dict]:
    cells = ((7.0, 2.5, 5.0), (10.0, 3.0, 10.0),
             (20.0, 4.0, 20.0), (30.0, 2.0, 0.0))
    rows = []
    for group_index, group in enumerate(("solar_proxy", "control")):
        for cell_index, (period, radius, mes) in enumerate(cells):
            count = 14 if group == "control" and cell_index == 0 else 12
            for replicate in range(count):
                recovery = int((replicate + cell_index + group_index) % 4 != 0)
                rows.append({
                    "KIC_ID": 1000 + group_index * 1000 + cell_index * 20 + replicate,
                    "Sky_Group": cell_index % 2,
                    "group": group,
                    "i_period": period,
                    "N_Transit": 3.0 + (replicate % 2),
                    "i_depth": 100.0,
                    "i_dur": 3.0 + 0.01 * replicate,
                    "Expected_MES": mes,
                    "recovery": recovery,
                    "radius_earth": radius,
                })
    return rows


def self_test() -> dict:
    # Verify both roster digests, exact pair count and duplicate-use guard on
    # synthetic files without opening the real local P-0082 roster.
    with tempfile.TemporaryDirectory(prefix="asap-p0089-roster-test-") as temp_dir:
        temp = Path(temp_dir)
        roster_path = temp / "roster.json"
        pin_path = temp / "pin.json"
        synthetic_pairs = [(101, 201), (102, 202)]
        base = {"protocol": "P-0082", "pairs": [[a, b] for a, b in synthetic_pairs]}
        canonical_sha = hashlib.sha256(canonical_json(base)).hexdigest()
        envelope = {**base, "sha256": canonical_sha}
        roster_path.write_bytes(canonical_json(envelope))
        pin = {"protocol": "P-0082", "file": roster_path.name,
               "canonical_sha256": canonical_sha, "envelope_sha256": sha256_file(roster_path),
               "pair_count": len(synthetic_pairs)}
        pin_path.write_text(json.dumps(pin), encoding="utf-8")
        loaded_pairs, membership, roster_meta = load_fixed_roster(roster_path, pin_path)
        assert loaded_pairs == synthetic_pairs
        assert membership == {101: "solar_proxy", 102: "solar_proxy", 201: "control", 202: "control"}
        assert roster_meta["canonical_sha256"] == canonical_sha
        bad_pin = {**pin, "pair_count": 3}
        pin_path.write_text(json.dumps(bad_pin), encoding="utf-8")
        try:
            load_fixed_roster(roster_path, pin_path)
        except ValueError as error:
            assert "pair-count" in str(error)
        else:
            raise AssertionError("roster pair-count mismatch must be rejected")
        duplicate_pairs = [(101, 201), (101, 202)]
        duplicate_base = {"protocol": "P-0082", "pairs": [[a, b] for a, b in duplicate_pairs]}
        duplicate_sha = hashlib.sha256(canonical_json(duplicate_base)).hexdigest()
        roster_path.write_bytes(canonical_json({**duplicate_base, "sha256": duplicate_sha}))
        duplicate_pin = {"protocol": "P-0082", "file": roster_path.name,
                         "canonical_sha256": duplicate_sha, "envelope_sha256": sha256_file(roster_path),
                         "pair_count": len(duplicate_pairs)}
        pin_path.write_text(json.dumps(duplicate_pin), encoding="utf-8")
        try:
            load_fixed_roster(roster_path, pin_path)
        except ValueError as error:
            assert "one-to-one" in str(error)
        else:
            raise AssertionError("roster target reuse must be rejected")

    conversion = P0048.EARTH_RADII_PER_SOLAR_RADIUS
    depth_2earth = (2.0 * conversion) ** 2 * 1.0e6
    assert abs(injected_radius_earth(depth_2earth, 1.0) - 2.0) < 1e-12
    assert period_bin(10.0) == 1 and period_bin(20.0) == 2 and period_bin(30.0) == 2
    assert radius_bin(3.0) == 1 and radius_bin(4.0) == 1
    assert mes_bin(10.0) == 1 and mes_bin(20.0) == 2 and mes_bin(0.0) == 0

    # All-copy exclusion is performed before range restriction: one target has
    # a duplicate outside the final period window, so neither copy survives.
    roster = {1: "solar_proxy", 2: "control"}
    radius_by_kic = {1: 1.0, 2: 1.0}
    def raw(kic: int, period: float, recovered: str = "1") -> dict[str, str]:
        return {"KIC_ID": str(kic), "Sky_Group": "1", "i_period": str(period),
                "N_Transit": "1.5", "i_depth": str(depth_2earth), "i_dur": "3",
                "EB_injection": "0", "Offset_from_source": "0", "Expected_MES": "10",
                "Recovered": recovered}
    prepared, counts = prepare_injections([raw(1, 7), raw(1, 35), raw(2, 10)], roster, radius_by_kic)
    assert [row["KIC_ID"] for row in prepared] == [2]
    assert counts["duplicate_kics_excluded_all_copies"] == 1
    assert counts["duplicate_injection_rows_excluded"] == 2
    depth_4earth = (4.0 * conversion) ** 2 * 1.0e6
    upper_radius = raw(2, 30)
    upper_radius["i_depth"] = str(depth_4earth)
    boundaries, _boundary_counts = prepare_injections([raw(1, 5), upper_radius], roster, radius_by_kic)
    assert len(boundaries) == 2
    assert {row["radius_earth"] for row in boundaries} == {2.0, 4.0}

    rows = synthetic_rows()
    primary = analyze_sample(rows, draws=2048)
    assert primary["support_gate"]["passed"]
    assert primary["common_strata_count"] == 4
    assert primary["common_coverage_by_group"] == {"solar_proxy": 1.0, "control": 1.0}
    assert abs(sum(item["pooled_standardization_weight"] for item in primary["strata"]) - 1.0) < 1e-12
    assert abs(primary["strata"][0]["pooled_standardization_weight"] - (26.0 / 98.0)) < 1e-12
    assert primary["standardized"]["bootstrap_bit_generator"] == "PCG64"
    assert primary["standardized"]["bootstrap_draws"] == 2048

    # Support fails closed when there are fewer than four common strata.
    limited = analyze_sample(rows[:24] + rows[48:72], draws=128)
    assert not limited["support_gate"]["passed"]
    assert limited["common_strata_count"] < MIN_COMMON_STRATA

    # Recovery is binary and the P-0082 score inputs have no parser or path here.
    assert {row["recovery"] for row in rows} <= {0, 1}
    radius_boundary_rows = [row for row in rows if row["radius_earth"] in (2.0, 4.0)]
    assert radius_boundary_rows
    return {
        "synthetic_assertions": 23,
        "fixed_roster_file_opened": False,
        "injection_archive_opened": False,
        "stellar_catalogue_opened": False,
        "P0082_candidate_yield_or_KOI_inputs_read": False,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    modes.add_argument("--score", action="store_true", help="score the pinned P-0089 injection sample")
    parser.add_argument("--injection", type=Path, default=DEFAULT_INJECTION)
    parser.add_argument("--stellar", type=Path, default=DEFAULT_STELLAR)
    parser.add_argument("--roster", type=Path, default=DEFAULT_ROSTER)
    parser.add_argument("--roster-pin", type=Path, default=DEFAULT_ROSTER_PIN)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    if args.self_test:
        result = self_test()
    else:
        result = run_score(args.injection, args.stellar, args.roster, args.roster_pin, args.manifest)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        result["output_file"] = str(args.output)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
