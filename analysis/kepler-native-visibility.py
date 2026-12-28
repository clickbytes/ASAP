"""P-0066 comparison of native DR25 windows with independent duty thinning.

Default invocation runs synthetic-only controls.  ``--score`` is the explicit
real-data path and requires the frozen 64-target roster, its download manifest,
the P-0048 inputs, and the 128 pinned native FITS files.  It reads only the
P-0048 stellar/chemistry fields and each target's native period, duration,
window, and one-sigma-depth tables.  Planet outcome catalogs and counts are
never opened.

The DR25 window function is the fraction of unique ephemeris epochs with at
least three observable transits; the one-sigma depth is in ppm.  These products
are inputs to a design comparison, not planet recovery labels or occurrence
measurements.  A native hard-threshold index below applies a strict
depth/ONESIGDEP > 7.1 step to the phase-averaged window function and is not the
Kepler pipeline's full completeness calculation.

Product documentation: https://exoplanetarchive.ipac.caltech.edu/docs/KSCI-19101-002.pdf
P-0048 helpers: analysis/kepler-hypothetical-visibility.py
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
import importlib.util
import json
import math
from pathlib import Path
from typing import Iterable
from urllib.parse import urlsplit

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / ".git" / "asap-session-inputs"
NATIVE_DIR = INPUTS / "kepler-dr25-native"
DEFAULT_ROSTER = NATIVE_DIR / "roster.json"
DEFAULT_NATIVE_MANIFEST = NATIVE_DIR / "manifest.json"
DEFAULT_DESIGN = INPUTS / "kepler-dr25-design-stellar.csv"
DEFAULT_PAST = INPUTS / "past2-kepler-table3.tsv"
DEFAULT_P0048_MANIFEST = ROOT / "research" / "kepler-visibility-input-hashes.json"
DEFAULT_OUTPUT = ROOT / "results" / "kepler-native-visibility.json"
PINNED_ROSTER_SHA256 = "9cf50ee72ed3e77405091d82d86a701908d7b86a1a4be960f7ee157fd5364d97"
EXAMPLE_KIC = 3429335
ROSTER_PER_CLASS = 32
EXPECTED_NATIVE_DURATIONS = (1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0,
                             7.5, 9.0, 10.5, 12.0, 12.5, 15.0)
EXTNAME_BY_DURATION = {
    1.5: "DURATION01_5",
    2.0: "DURATION02_0",
    2.5: "DURATION02_5",
    3.0: "DURATION03_0",
    3.5: "DURATION03_5",
    4.5: "DURATION04_5",
    5.0: "DURATION05_0",
    6.0: "DURATION06_0",
    7.5: "DURATION07_5",
    9.0: "DURATION09_0",
    10.5: "DURATION10_5",
    12.0: "DURATION12_0",
    12.5: "DURATION12_5",
    15.0: "DURATION15_0",
}
ORBIT_NAMES = ("earth_equivalent_insolation", "period_30_days")
PROXY_CLASSES = ("solar_like", "remainder")
PRODUCTS = {
    "window": {"column": "WINFUNC", "unit": "fraction"},
    "onesigdepth": {"column": "ONESIGDEP", "unit": "ppm"},
}


def load_p0048_module():
    path = ROOT / "analysis" / "kepler-hypothetical-visibility.py"
    spec = importlib.util.spec_from_file_location("kepler_hypothetical_visibility", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load P-0048 helpers: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


p48 = load_p0048_module()


@dataclass(frozen=True)
class DurationCurve:
    duration_hours: float
    periods_days: np.ndarray
    values: np.ndarray


@dataclass(frozen=True)
class NativeProduct:
    kic: int
    product: str
    curves: dict[float, DurationCurve]
    sha256: str | None = None


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def target_digest(kic: int) -> str:
    return hashlib.sha256(f"P-0066:{int(kic)}".encode("ascii")).hexdigest()


def deterministic_roster(population: Iterable[dict]) -> list[dict[str, int | str]]:
    """Apply the frozen P-0066 hash ranking to P-0048 eligible rows."""
    grouped = {name: [] for name in PROXY_CLASSES}
    for row in population:
        kic = int(row["KIC"])
        proxy_class = str(row["proxy_class"])
        if kic == EXAMPLE_KIC:
            continue
        if proxy_class not in grouped:
            raise ValueError(f"unexpected proxy class in P-0048 population: {proxy_class}")
        grouped[proxy_class].append((target_digest(kic), kic))
    roster = []
    for proxy_class in PROXY_CLASSES:
        ranked = sorted(grouped[proxy_class], key=lambda item: (item[0], item[1]))
        if len(ranked) < ROSTER_PER_CLASS:
            raise ValueError(f"fewer than {ROSTER_PER_CLASS} eligible {proxy_class} rows")
        roster.extend({"kic": kic, "proxy_class": proxy_class}
                      for _, kic in ranked[:ROSTER_PER_CLASS])
    return roster


def validate_roster_document(document: dict, raw: bytes,
                             population: Iterable[dict]) -> tuple[list[dict], str]:
    digest = sha256_bytes(raw)
    if digest != PINNED_ROSTER_SHA256:
        raise ValueError("frozen_roster_sha256_mismatch")
    if document.get("protocol") != "P-0066":
        raise ValueError("roster_protocol_mismatch")
    targets = document.get("targets")
    if not isinstance(targets, list):
        raise ValueError("roster_targets_missing")
    expected = deterministic_roster(population)
    if len(targets) != 64:
        raise ValueError("roster_target_count_mismatch")
    observed: dict[str, list[int]] = {name: [] for name in PROXY_CLASSES}
    for item in targets:
        if not isinstance(item, dict):
            raise ValueError("roster_target_not_object")
        try:
            kic = int(item["kic"])
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError("roster_kic_invalid") from error
        proxy_class = item.get("proxy_class")
        if proxy_class not in observed or kic == EXAMPLE_KIC:
            raise ValueError("roster_class_or_excluded_example_invalid")
        observed[proxy_class].append(kic)
    for proxy_class in PROXY_CLASSES:
        if len(observed[proxy_class]) != ROSTER_PER_CLASS:
            raise ValueError(f"roster_class_size_mismatch:{proxy_class}")
        if len(set(observed[proxy_class])) != ROSTER_PER_CLASS:
            raise ValueError(f"roster_duplicate_kic:{proxy_class}")
        expected_keys = {int(row["kic"]) for row in expected
                         if row["proxy_class"] == proxy_class}
        if set(observed[proxy_class]) != expected_keys:
            raise ValueError(f"roster_rank_mismatch:{proxy_class}")
    normalized = [
        {"kic": int(item["kic"]), "proxy_class": str(item["proxy_class"])}
        for item in targets
    ]
    return normalized, digest


def _unit_is(actual: object, expected: str) -> bool:
    return str(actual or "").strip().casefold() == expected.casefold()


def curves_from_tables(tables: list[dict], kic: int, product: str,
                       sha256: str | None = None) -> NativeProduct:
    """Validate the documented FITS table schema and build duration curves."""
    if product not in PRODUCTS:
        raise ValueError("unknown_native_product")
    metric_name = PRODUCTS[product]["column"]
    expected_unit = PRODUCTS[product]["unit"]
    expected_durations = set(EXPECTED_NATIVE_DURATIONS)
    curves: dict[float, DurationCurve] = {}
    for table in tables:
        names = tuple(str(name).strip().upper() for name in table.get("column_names", ()))
        if names != ("PERIOD", metric_name):
            raise ValueError(f"native_columns_invalid:{product}")
        units = {str(key).strip().upper(): value for key, value in table.get("units", {}).items()}
        if not _unit_is(units.get("PERIOD"), "days"):
            raise ValueError("native_period_unit_invalid")
        if not _unit_is(units.get(metric_name), expected_unit):
            raise ValueError(f"native_metric_unit_invalid:{product}")
        try:
            duration = float(table["tdur"])
            extname = str(table["extname"]).strip().upper()
            periods = np.asarray(table["periods_days"], dtype=float)
            values = np.asarray(table["values"], dtype=float)
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError("native_table_metadata_invalid") from error
        if not math.isfinite(duration):
            raise ValueError("native_tdur_or_extname_invalid")
        nearest = min(EXPECTED_NATIVE_DURATIONS, key=lambda value: abs(value - duration))
        if abs(nearest - duration) > 1e-8 or extname != EXTNAME_BY_DURATION[nearest]:
            raise ValueError("native_tdur_or_extname_invalid")
        if nearest in curves or nearest not in expected_durations:
            raise ValueError("native_duration_duplicate_or_unknown")
        if periods.ndim != 1 or values.ndim != 1 or len(periods) != len(values) or len(periods) < 2:
            raise ValueError("native_period_grid_shape_invalid")
        if not np.all(np.isfinite(periods)) or np.any(periods <= 0.0):
            raise ValueError("native_period_grid_not_positive_finite")
        if np.any(np.diff(periods) <= 0.0):
            raise ValueError("native_period_grid_not_strictly_increasing")
        curves[nearest] = DurationCurve(nearest, periods, values)
    if set(curves) != expected_durations:
        raise ValueError("native_duration_extension_set_incomplete")
    return NativeProduct(kic=int(kic), product=product, curves=curves, sha256=sha256)


def read_native_fits(path: Path, expected_kic: int, product: str,
                     sha256: str | None = None) -> NativeProduct:
    """Read only the documented native observation metrics from one FITS file."""
    if product not in PRODUCTS:
        raise ValueError("unknown_native_product")
    suffix = "window" if product == "window" else "onesigdepth"
    expected_name = f"kplr{int(expected_kic):09d}_dr25_{suffix}.fits"
    if path.name != expected_name:
        raise ValueError("native_filename_identity_mismatch")
    try:
        from astropy.io import fits
    except ImportError as error:
        raise RuntimeError("astropy is required to read Kepler native FITS products") from error
    tables = []
    metric_name = PRODUCTS[product]["column"]
    with fits.open(path, mode="readonly", memmap=False) as hdus:
        validate_primary_identity(hdus[0].header, expected_kic)
        for hdu in hdus[1:]:
            if getattr(hdu, "data", None) is None:
                continue
            names = tuple(str(name).strip().upper() for name in (hdu.columns.names or ()))
            if names != ("PERIOD", metric_name):
                raise ValueError(f"native_columns_invalid:{product}")
            units = {}
            for index, name in enumerate(names, start=1):
                units[name] = hdu.header.get(f"TUNIT{index}")
            tables.append({
                "extname": hdu.header.get("EXTNAME", ""),
                "tdur": hdu.header.get("TDUR"),
                "column_names": names,
                "units": units,
                "periods_days": np.asarray(hdu.data["PERIOD"], dtype=float),
                "values": np.asarray(hdu.data[metric_name], dtype=float),
            })
    return curves_from_tables(tables, expected_kic, product, sha256)


def validate_primary_identity(header: object, expected_kic: int) -> None:
    """Require both release FITS primary-header identity cards to agree."""
    try:
        header_kic = int(header["KEPLERID"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("native_primary_kic_missing_or_invalid") from error
    if header_kic != int(expected_kic):
        raise ValueError("native_primary_kic_mismatch")
    if str(header.get("OBJECT", "")).strip() != f"KIC {int(expected_kic):09d}":
        raise ValueError("native_primary_object_mismatch")


def _valid_value(value: float, product: str) -> bool:
    if not math.isfinite(value):
        return False
    if product == "window":
        return 0.0 <= value <= 1.0
    if product == "onesigdepth":
        return value > 0.0
    raise ValueError("unknown_native_product")


def interpolate_period(curve: DurationCurve, period_days: float,
                       product: str) -> float | None:
    """Interpolate one duration curve without extrapolation or invalid fills."""
    periods = curve.periods_days
    values = curve.values
    if not math.isfinite(period_days) or period_days <= 0.0:
        return None
    if period_days < periods[0] or period_days > periods[-1]:
        return None
    right = int(np.searchsorted(periods, period_days, side="left"))
    if right < len(periods) and float(periods[right]) == period_days:
        value = float(values[right])
        return value if _valid_value(value, product) else None
    if right == 0 or right >= len(periods):
        return None
    left = right - 1
    lower = float(values[left])
    upper = float(values[right])
    if not (_valid_value(lower, product) and _valid_value(upper, product)):
        return None
    weight = (period_days - float(periods[left])) / (float(periods[right]) - float(periods[left]))
    result = lower + weight * (upper - lower)
    return result if _valid_value(result, product) else None


def interpolate_native(product_data: NativeProduct | None, period_days: float,
                       duration_hours: float, product: str) -> float | None:
    """Interpolate period first at both duration bounds, then in duration."""
    if product_data is None:
        return None
    if product_data.product != product:
        raise ValueError("native_product_kind_mismatch")
    durations = sorted(product_data.curves)
    if not math.isfinite(duration_hours) or duration_hours <= 0.0:
        return None
    if duration_hours < durations[0] or duration_hours > durations[-1]:
        return None
    exact = next((duration for duration in durations if abs(duration - duration_hours) <= 1e-10), None)
    if exact is not None:
        return interpolate_period(product_data.curves[exact], period_days, product)
    right = next((index for index, duration in enumerate(durations)
                  if duration > duration_hours), len(durations))
    if right == 0 or right >= len(durations):
        return None
    lower_duration = durations[right - 1]
    upper_duration = durations[right]
    lower_value = interpolate_period(product_data.curves[lower_duration], period_days, product)
    upper_value = interpolate_period(product_data.curves[upper_duration], period_days, product)
    if lower_value is None or upper_value is None:
        return None
    weight = (duration_hours - lower_duration) / (upper_duration - lower_duration)
    result = lower_value + weight * (upper_value - lower_value)
    return result if _valid_value(result, product) else None


def _interpolated_cuts(star: dict, radius_earth: int, orbit: str) -> tuple[float, float, float, float, float]:
    if orbit == "earth_equivalent_insolation":
        axis = p48.earth_equivalent_axis_au(star["radius_rsun"], star["teff_k"])
        period = p48.kepler_period_days(axis, star["mass_msun"])
    elif orbit == "period_30_days":
        period = 30.0
        axis = p48.axis_for_period_au(period, star["mass_msun"])
    else:
        raise ValueError(f"unknown orbit scenario: {orbit}")
    geometric_probability = star["radius_rsun"] * p48.AU_PER_SOLAR_RADIUS / axis
    depth_ppm = (radius_earth * p48.EARTH_RADII_PER_SOLAR_RADIUS / star["radius_rsun"]) ** 2 * 1.0e6
    p_at_least_three = p48.phase_probability_at_least(
        star["dataspan_days"], period, star["dutycycle"], 3)
    return axis, period, geometric_probability, depth_ppm, p_at_least_three


def native_hard_threshold_value(window: float, depth_ppm: float,
                                osd_ppm: float) -> float:
    """Apply the frozen strict phase-averaged OSD step to one valid window."""
    if not (math.isfinite(window) and 0.0 <= window <= 1.0):
        raise ValueError("window must be finite and in [0,1]")
    if not (math.isfinite(depth_ppm) and depth_ppm > 0.0
            and math.isfinite(osd_ppm) and osd_ppm > 0.0):
        raise ValueError("depth and OSD must be positive finite ppm")
    return window if depth_ppm / osd_ppm > p48.SNR_THRESHOLD else 0.0


def target_scenario(star: dict, radius_earth: int, orbit: str,
                    window_data: NativeProduct | None,
                    osd_data: NativeProduct | None) -> dict:
    axis, period, geometry, depth_ppm, p_at_least_three = _interpolated_cuts(
        star, radius_earth, orbit)
    native_windows: list[float] = []
    duty_windows: list[float] = []
    native_threshold_nodes: list[float] = []
    duty_threshold_nodes: list[float] = []
    window_nodes = 0
    combined_nodes = 0
    for index in range(p48.IMPACT_NODES):
        impact = (index + 0.5) / p48.IMPACT_NODES
        radius_ratio = star["radius_rsun"] * p48.AU_PER_SOLAR_RADIUS / axis
        duration = p48.transit_duration_hours(period, radius_ratio, impact)
        duty_windows.append(p_at_least_three)
        window = interpolate_native(window_data, period, duration, "window")
        if window is None:
            continue
        native_windows.append(window)
        window_nodes += 1
        osd = interpolate_native(osd_data, period, duration, "onesigdepth")
        cdpp = p48.interpolate_cdpp_ppm(duration, star["cdpp_ppm"])
        if osd is None or cdpp is None:
            continue
        combined_nodes += 1
        native_threshold_nodes.append(native_hard_threshold_value(window, depth_ppm, osd))
        minimum_count = p48.required_observed_count(depth_ppm, cdpp, p48.SNR_THRESHOLD)
        duty_threshold_nodes.append(p48.phase_probability_at_least(
            star["dataspan_days"], period, star["dutycycle"], minimum_count))
    window_mean = float(math.fsum(native_windows) / len(native_windows)) if native_windows else None
    duty_window_mean = float(math.fsum(duty_windows[:window_nodes]) / window_nodes) if window_nodes else None
    native_conditional_threshold = (
        float(math.fsum(native_threshold_nodes) / combined_nodes) if combined_nodes else None)
    duty_conditional_threshold = (
        float(math.fsum(duty_threshold_nodes) / combined_nodes) if combined_nodes else None)
    window_diff = (window_mean - duty_window_mean
                   if window_mean is not None and duty_window_mean is not None else None)
    window_ratio = (window_mean / duty_window_mean
                    if window_mean is not None and duty_window_mean is not None and duty_window_mean > 0.0
                    else None)
    native_window_index = geometry * window_mean if window_mean is not None else None
    count_limited_index = geometry * p_at_least_three
    window_index_delta = (native_window_index - count_limited_index
                          if native_window_index is not None else None)
    native_threshold_index = (geometry * native_conditional_threshold
                              if native_conditional_threshold is not None else None)
    duty_threshold_index = (geometry * duty_conditional_threshold
                            if duty_conditional_threshold is not None else None)
    threshold_delta = (native_threshold_index - duty_threshold_index
                       if native_threshold_index is not None and duty_threshold_index is not None else None)
    return {
        "orbit_scenario": orbit,
        "planet_radius_earth": radius_earth,
        "semi_major_axis_au": axis,
        "period_days": period,
        "geometric_probability": geometry,
        "transit_depth_ppm": depth_ppm,
        "independent_duty_probability_at_least_three": p_at_least_three,
        "count_limited_detection_index": count_limited_index,
        "window_supported_nodes": window_nodes,
        "window_excluded_node_fraction": 1.0 - window_nodes / p48.IMPACT_NODES,
        "combined_supported_nodes": combined_nodes,
        "combined_excluded_node_fraction": 1.0 - combined_nodes / p48.IMPACT_NODES,
        "native_window_probability_mean": window_mean,
        "independent_duty_probability_mean_on_window_support": duty_window_mean,
        "window_signed_difference_native_minus_duty": window_diff,
        "window_absolute_difference": abs(window_diff) if window_diff is not None else None,
        "window_ratio_native_over_duty": window_ratio,
        "native_window_detection_index": native_window_index,
        "window_index_signed_difference_native_minus_duty_count": window_index_delta,
        "window_index_absolute_difference": abs(window_index_delta) if window_index_delta is not None else None,
        "native_hard_threshold_conditional_probability_mean": native_conditional_threshold,
        "independent_duty_cdpp_conditional_probability_mean": duty_conditional_threshold,
        "native_hard_threshold_detection_index": native_threshold_index,
        "independent_duty_cdpp_threshold_detection_index": duty_threshold_index,
        "threshold_index_signed_difference_native_minus_duty": threshold_delta,
        "threshold_index_absolute_difference": abs(threshold_delta) if threshold_delta is not None else None,
        "window_comparison_usable": window_nodes >= p48.IMPACT_NODES // 2,
        "combined_comparison_usable": combined_nodes >= p48.IMPACT_NODES // 2,
    }


def _finite_values(values: Iterable[float | None]) -> list[float]:
    return [float(value) for value in values if value is not None and math.isfinite(float(value))]


def _describe(values: Iterable[float | None]) -> dict:
    kept = _finite_values(values)
    return {
        "n_targets": len(kept),
        "mean": float(np.mean(kept)) if kept else None,
        "median": float(np.median(kept)) if kept else None,
    }


def keyed_p0048_population(past_rows: list[dict[str, str]],
                           design_rows: list[dict[str, str]]) -> tuple[list[dict], dict]:
    """Keep P-0048 eligibility while preserving its dropped join key for P-0066."""
    past, past_counts = p48._unique_by_kic(past_rows, "KIC", "PAST-II")
    design, design_counts = p48._unique_by_kic(design_rows, "kepid", "Kepler DR25 Stellar")
    overlap_keys = sorted(set(past) & set(design))
    population = []
    for kic in overlap_keys:
        eligible = p48._eligible(past[kic], design[kic])
        if eligible is not None:
            population.append({"KIC": int(kic), **eligible})
    counts = {
        "past": past_counts,
        "kepler_stellar": design_counts,
        "unique_kic_overlap": len(overlap_keys),
        "eligible_joined_stars": len(population),
        "solar_like_proxy_stars": sum(row["proxy_class"] == "solar_like" for row in population),
        "remainder_stars": sum(row["proxy_class"] == "remainder" for row in population),
        "planet_outcome_or_count_values_read": False,
    }
    return population, counts


def summarize_scenario(target_results: list[dict], roster_count: int) -> dict:
    window_members = [row for row in target_results if row["window_comparison_usable"]]
    combined_members = [row for row in target_results if row["combined_comparison_usable"]]
    return {
        "roster_targets": roster_count,
        "window_comparison_usable_targets": len(window_members),
        "combined_comparison_usable_targets": len(combined_members),
        "window_comparison": {
            "signed_difference_native_minus_duty": _describe(
                row["window_signed_difference_native_minus_duty"] for row in window_members),
            "absolute_difference": _describe(row["window_absolute_difference"] for row in window_members),
            "native_over_duty_ratio": _describe(row["window_ratio_native_over_duty"] for row in window_members),
            "native_probability": _describe(row["native_window_probability_mean"] for row in window_members),
            "duty_probability": _describe(row["independent_duty_probability_mean_on_window_support"]
                                           for row in window_members),
            "native_window_index_minus_duty_count_index": _describe(
                row["window_index_signed_difference_native_minus_duty_count"] for row in window_members),
            "absolute_window_index_difference": _describe(
                row["window_index_absolute_difference"] for row in window_members),
            "mean_excluded_node_fraction": _describe(
                row["window_excluded_node_fraction"] for row in target_results),
        },
        "threshold_comparison": {
            "signed_index_difference_native_minus_duty": _describe(
                row["threshold_index_signed_difference_native_minus_duty"] for row in combined_members),
            "absolute_index_difference": _describe(
                row["threshold_index_absolute_difference"] for row in combined_members),
            "native_hard_threshold_index": _describe(
                row["native_hard_threshold_detection_index"] for row in combined_members),
            "independent_duty_cdpp_index": _describe(
                row["independent_duty_cdpp_threshold_detection_index"] for row in combined_members),
            "mean_excluded_node_fraction": _describe(
                row["combined_excluded_node_fraction"] for row in target_results),
        },
        "count_limited_index": _describe(
            row["count_limited_detection_index"] for row in window_members),
        "at_least_24_window_pairs": len(window_members) >= 24,
        "at_least_24_combined_pairs": len(combined_members) >= 24,
    }


def _verify_p0048_inputs(design_path: Path, past_path: Path,
                         manifest_path: Path) -> tuple[list[dict], dict, dict]:
    sources = p48._manifest_sources(manifest_path)
    input_hashes = {}
    metadata = {}
    for key, path, permitted in (
        ("past_ii", past_path, p48.PAST_COLUMNS),
        ("kepler_dr25_stellar", design_path, p48.DESIGN_COLUMNS),
    ):
        record = sources[key]
        if record.get("file") != path.name:
            raise ValueError(f"P-0048 manifest filename mismatch: {key}")
        if set(record.get("permitted_columns", ())) != set(permitted):
            raise ValueError(f"P-0048 manifest column mismatch: {key}")
        actual = sha256_file(path)
        if actual != record.get("sha256"):
            raise ValueError(f"P-0048 input SHA-256 mismatch: {path.name}")
        input_hashes[path.name] = actual
        metadata[key] = {"file": path.name, "source_url": record.get("source_url"),
                         "selected_fields": list(permitted)}
    past_rows, past_schema = p48.read_past(past_path)
    design_rows, design_schema = p48.read_design(design_path)
    # P-0048's public population records intentionally omit KIC after joining;
    # this keyed adapter preserves its exact uniqueness and eligibility rules.
    population, counts = keyed_p0048_population(past_rows, design_rows)
    return population, {
        "hashes": input_hashes,
        "source_metadata": metadata,
        "selected_schema": {"past_ii": past_schema, "kepler_dr25_stellar": design_schema},
    }, counts


def _product_filename(kic: int, product: str) -> str:
    suffix = "window" if product == "window" else "onesigdepth"
    return f"kplr{int(kic):09d}_dr25_{suffix}.fits"


def _url_basename(url: object) -> str:
    value = str(url or "").split("?", 1)[0].rstrip("/")
    return value.rsplit("/", 1)[-1]


def _official_archive_url(url: object) -> bool:
    parsed = urlsplit(str(url or ""))
    return (parsed.scheme == "https"
            and parsed.netloc.casefold() == "exoplanetarchive.ipac.caltech.edu"
            and parsed.path.startswith("/data/KeplerData/")
            and _url_basename(url) != "")


def _load_native_products(roster: list[dict], manifest: dict,
                          native_dir: Path) -> tuple[dict[tuple[int, str], NativeProduct | None], dict, list[dict]]:
    product_records = manifest.get("products")
    if not isinstance(product_records, dict):
        raise ValueError("native_manifest_products_missing")
    expected_names = {_product_filename(int(row["kic"]), product)
                      for row in roster for product in PRODUCTS}
    if set(product_records) != expected_names:
        raise ValueError("native_manifest_product_set_mismatch")
    loaded: dict[tuple[int, str], NativeProduct | None] = {}
    hashes = {}
    failures = []
    counts = {product: {"verified": 0, "failed": 0, "missing_file": 0,
                        "hash_mismatch": 0, "schema_failure": 0}
              for product in PRODUCTS}
    for item in roster:
        kic = int(item["kic"])
        for product in PRODUCTS:
            filename = _product_filename(kic, product)
            record = product_records[filename]
            path = native_dir / filename
            status = record.get("status")
            if status != "verified":
                counts[product]["failed"] += 1
                failures.append({"kic": kic, "product": product,
                                 "status": status or "missing_status",
                                 "error": "manifest_not_verified"})
                loaded[(kic, product)] = None
                continue
            if not _official_archive_url(record.get("url")) or _url_basename(record.get("url")) != filename:
                counts[product]["failed"] += 1
                counts[product]["schema_failure"] += 1
                failures.append({"kic": kic, "product": product, "status": status,
                                 "error": "manifest_url_filename_mismatch"})
                loaded[(kic, product)] = None
                continue
            if not path.is_file():
                counts[product]["failed"] += 1
                counts[product]["missing_file"] += 1
                failures.append({"kic": kic, "product": product, "status": status,
                                 "error": "verified_file_missing"})
                loaded[(kic, product)] = None
                continue
            actual_hash = sha256_file(path)
            if actual_hash != record.get("sha256") or path.stat().st_size != record.get("size_bytes"):
                counts[product]["failed"] += 1
                counts[product]["hash_mismatch"] += 1
                failures.append({"kic": kic, "product": product, "status": status,
                                 "error": "native_file_integrity_mismatch"})
                loaded[(kic, product)] = None
                continue
            try:
                loaded[(kic, product)] = read_native_fits(path, kic, product, actual_hash)
            except Exception as error:
                counts[product]["failed"] += 1
                counts[product]["schema_failure"] += 1
                failures.append({"kic": kic, "product": product, "status": status,
                                 "error": f"{type(error).__name__}:{error}"})
                loaded[(kic, product)] = None
                continue
            counts[product]["verified"] += 1
            hashes[filename] = actual_hash
    return loaded, {"by_product": counts, "manifest_products": len(product_records)}, failures


def run_score(roster_path: Path = DEFAULT_ROSTER,
              native_manifest_path: Path = DEFAULT_NATIVE_MANIFEST,
              native_dir: Path = NATIVE_DIR,
              design_path: Path = DEFAULT_DESIGN,
              past_path: Path = DEFAULT_PAST,
              p0048_manifest_path: Path = DEFAULT_P0048_MANIFEST) -> dict:
    roster_raw = roster_path.read_bytes()
    roster_doc = json.loads(roster_raw.decode("utf-8"))
    population, p0048_inputs, population_counts = _verify_p0048_inputs(
        design_path, past_path, p0048_manifest_path)
    roster, roster_digest = validate_roster_document(roster_doc, roster_raw, population)
    star_by_kic = {int(row["KIC"]): row for row in population}
    native_manifest_raw = native_manifest_path.read_bytes()
    native_manifest = json.loads(native_manifest_raw.decode("utf-8"))
    if native_manifest.get("protocol") != "P-0066":
        raise ValueError("native_manifest_protocol_mismatch")
    if native_manifest.get("roster_sha256") != roster_digest:
        raise ValueError("native_manifest_roster_hash_mismatch")
    native, product_summary, failures = _load_native_products(roster, native_manifest, native_dir)
    targets_by_class = {name: [row for row in roster if row["proxy_class"] == name]
                        for name in PROXY_CLASSES}
    target_results = []
    for roster_item in roster:
        kic = int(roster_item["kic"])
        star = star_by_kic[kic]
        for orbit in ORBIT_NAMES:
            for radius_earth in (1, 2):
                scenario = target_scenario(
                    star, radius_earth, orbit,
                    native.get((kic, "window")), native.get((kic, "onesigdepth")))
                target_results.append({"kic": kic, "proxy_class": roster_item["proxy_class"], **scenario})
    groups = {}
    for orbit in ORBIT_NAMES:
        for radius_earth in (1, 2):
            key = f"{orbit}_rp{radius_earth}"
            groups[key] = {}
            for proxy_class in PROXY_CLASSES:
                selected_kics = {int(row["kic"]) for row in targets_by_class[proxy_class]}
                subset = [row for row in target_results
                          if row["orbit_scenario"] == orbit
                          and row["planet_radius_earth"] == radius_earth
                          and row["kic"] in selected_kics]
                groups[key][proxy_class] = summarize_scenario(subset, ROSTER_PER_CLASS)
    earth_gate = {}
    for radius_earth in (1, 2):
        key = f"earth_equivalent_insolation_rp{radius_earth}"
        earth_gate[str(radius_earth)] = {}
        class_gate_values = []
        for proxy_class in PROXY_CLASSES:
            summary = groups[key][proxy_class]
            eligible = summary["window_comparison_usable_targets"] >= 24
            median_abs = summary["window_comparison"]["absolute_difference"]["median"]
            class_gate = {
                "at_least_24_usable_target_pairs": eligible,
                "median_target_absolute_window_change": median_abs,
                "material_discrepancy_gate": (
                    "not_evaluable" if not eligible or median_abs is None
                    else bool(median_abs >= 0.05)),
            }
            earth_gate[str(radius_earth)][proxy_class] = class_gate
            class_gate_values.append(class_gate["material_discrepancy_gate"])
        if "not_evaluable" in class_gate_values:
            overall = "not_evaluable"
        else:
            overall = any(class_gate_values)
        earth_gate[str(radius_earth)]["overall"] = {
            "material_discrepancy_gate": overall,
            "gate_definition": "both proxy classes have at least 24 usable target pairs and either class median absolute conditional-window change is >= 0.05",
        }
    loaded_hashes = {
        _product_filename(kic, product): product_data.sha256
        for (kic, product), product_data in native.items()
        if product_data is not None and product_data.sha256 is not None
    }
    return {
        "protocol": "P-0066",
        "scope": "native DR25 observing-window design comparison; no planet outcomes",
        "roster_sha256": roster_digest,
        "native_manifest_sha256": sha256_bytes(native_manifest_raw),
        "p0048_input_sha256": p0048_inputs["hashes"],
        "native_product_sha256": loaded_hashes,
        "p0048_source_metadata": p0048_inputs["source_metadata"],
        "p0048_selected_schema": p0048_inputs["selected_schema"],
        "p0048_population_counts": population_counts,
        "roster_counts": {name: len(targets_by_class[name]) for name in PROXY_CLASSES},
        "native_product_status": product_summary,
        "native_product_failures": failures,
        "scenario_constants": {
            "roster_per_proxy_class": ROSTER_PER_CLASS,
            "example_kic_excluded": EXAMPLE_KIC,
            "impact_parameter_midpoint_nodes": p48.IMPACT_NODES,
            "native_durations_hours": list(EXPECTED_NATIVE_DURATIONS),
            "threshold": p48.SNR_THRESHOLD,
            "threshold_rule": "transit depth ppm / interpolated ONESIGDEP ppm strictly greater than 7.1",
            "native_window_rule": "linearly interpolate period at both duration bounds, then linearly in duration",
            "support_rule": "no extrapolation; both interpolation endpoints must be valid; no OSD fill for NaN",
        },
        "group_summaries": groups,
        "earth_equivalent_material_discrepancy_gate": earth_gate,
        "target_scenarios": target_results,
        "limitations": [
            "The native window is a phase-averaged DR25 pipeline metric, whereas P-0048 thins idealized transit centers independently.",
            "The native hard-threshold index multiplies window probability by an OSD step and is not TPS completeness or a recovery reconstruction.",
            "The 64-target roster is fixed with no replacement; failed or unsupported products reduce usable support.",
            "This target-observation design comparison is not a planet occurrence or habitability result.",
        ],
    }


def _synthetic_product(product: str, values_by_duration: dict[float, list[float]]) -> NativeProduct:
    curves = {}
    for duration, values in values_by_duration.items():
        curves[duration] = DurationCurve(
            float(duration), np.asarray((10.0, 20.0, 30.0), dtype=float),
            np.asarray(values, dtype=float))
    return NativeProduct(1, product, curves)


def self_test() -> dict:
    import tempfile

    win = _synthetic_product("window", {1.5: [0.0, 0.5, 1.0], 3.0: [0.2, 0.6, 1.0]})
    osd = _synthetic_product("onesigdepth", {1.5: [100.0, 200.0, 300.0],
                                               3.0: [200.0, 300.0, 400.0]})
    assert interpolate_native(win, 15.0, 1.5, "window") == 0.25
    assert abs(interpolate_native(win, 15.0, 2.25, "window") - 0.325) < 1e-12
    assert abs(interpolate_native(osd, 15.0, 2.25, "onesigdepth") - 200.0) < 1e-12
    assert interpolate_native(win, 9.99, 2.25, "window") is None
    assert interpolate_native(win, 30.01, 2.25, "window") is None

    bad_osd = _synthetic_product("onesigdepth", {1.5: [100.0, float("nan"), 300.0],
                                                   3.0: [200.0, 300.0, 400.0]})
    assert interpolate_native(bad_osd, 15.0, 1.5, "onesigdepth") is None
    assert interpolate_native(bad_osd, 10.0, 1.5, "onesigdepth") == 100.0
    invalid_win = _synthetic_product("window", {1.5: [0.0, 1.2, 1.0],
                                                 3.0: [0.2, 0.6, 1.0]})
    assert interpolate_native(invalid_win, 15.0, 1.5, "window") is None
    zero_win = _synthetic_product("window", {1.5: [0.0, 0.0, 0.0],
                                              3.0: [0.0, 0.0, 0.0]})
    assert interpolate_native(zero_win, 15.0, 2.25, "window") == 0.0

    tables = []
    for duration in EXPECTED_NATIVE_DURATIONS:
        tables.append({
            "extname": EXTNAME_BY_DURATION[duration],
            "tdur": duration,
            "column_names": ("PERIOD", "WINFUNC"),
            "units": {"PERIOD": "Days", "WINFUNC": "Fraction"},
            "periods_days": (10.0, 20.0, 30.0),
            "values": (0.0, 0.5, 1.0),
        })
    validated = curves_from_tables(tables, 1, "window")
    assert len(validated.curves) == 14
    validate_primary_identity({"KEPLERID": 123, "OBJECT": "KIC 000000123"}, 123)
    try:
        validate_primary_identity({"KEPLERID": 124, "OBJECT": "KIC 000000124"}, 123)
    except ValueError as error:
        assert str(error) == "native_primary_kic_mismatch"
    else:
        raise AssertionError("mismatched FITS identity must be rejected")
    try:
        from astropy.io import fits
    except ImportError as error:
        raise AssertionError("synthetic FITS parser check requires astropy") from error
    with tempfile.TemporaryDirectory() as temporary:
        folder = Path(temporary)
        primary_hdu = fits.PrimaryHDU()
        primary_hdu.header["KEPLERID"] = 123
        primary_hdu.header["OBJECT"] = "KIC 000000123"
        hdus = [primary_hdu]
        for duration in EXPECTED_NATIVE_DURATIONS:
            table_hdu = fits.BinTableHDU.from_columns([
                fits.Column(name="PERIOD", format="D", unit="Days",
                            array=np.asarray((10.0, 20.0, 30.0))),
                fits.Column(name="WINFUNC", format="D", unit="Fraction",
                            array=np.asarray((0.0, 0.5, 1.0))),
            ], name=EXTNAME_BY_DURATION[duration])
            table_hdu.header["TDUR"] = duration
            hdus.append(table_hdu)
        synthetic_path = folder / "kplr000000123_dr25_window.fits"
        fits.HDUList(hdus).writeto(synthetic_path)
        parsed_fits = read_native_fits(synthetic_path, 123, "window")
        assert len(parsed_fits.curves) == 14
        assert interpolate_native(parsed_fits, 15.0, 1.5, "window") == 0.25
    wrong_unit = [dict(table) for table in tables]
    wrong_unit[0] = {**wrong_unit[0], "units": {"PERIOD": "Hours", "WINFUNC": "Fraction"}}
    try:
        curves_from_tables(wrong_unit, 1, "window")
    except ValueError as error:
        assert str(error) == "native_period_unit_invalid"
    else:
        raise AssertionError("wrong native period unit must be rejected")
    wrong_duration = [dict(table) for table in tables]
    wrong_duration[0] = {**wrong_duration[0], "tdur": 2.0}
    try:
        curves_from_tables(wrong_duration, 1, "window")
    except ValueError as error:
        assert str(error) == "native_tdur_or_extname_invalid"
    else:
        raise AssertionError("mismatched TDUR and EXTNAME must be rejected")

    assert target_digest(123) == hashlib.sha256(b"P-0066:123").hexdigest()
    assert _official_archive_url(
        "https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/000/000000/000000123/tps/kplr000000123_dr25_window.fits")
    assert not _official_archive_url(
        "https://example.invalid/data/KeplerData/kplr000000123_dr25_window.fits")
    p0048_past_fixture = [{"KIC": "11", "Fe/H": "0", "a/Fe": "0", "TD/D": "0.01"}]
    p0048_design_fixture = [{
        "kepid": "11", "teff": "5772", "mass": "1", "radius": "1",
        "dutycycle": "0.9", "dataspan": "1460",
        **{name: "20" for name in p48.CDPP_COLUMNS},
    }]
    keyed_population, keyed_counts = keyed_p0048_population(
        p0048_past_fixture, p0048_design_fixture)
    assert len(keyed_population) == 1 and keyed_population[0]["KIC"] == 11
    assert keyed_counts["eligible_joined_stars"] == 1
    fake_population = [
        {"KIC": 1, "proxy_class": "solar_like"},
        {"KIC": 2, "proxy_class": "solar_like"},
        {"KIC": 3, "proxy_class": "remainder"},
        {"KIC": EXAMPLE_KIC, "proxy_class": "remainder"},
    ]
    ranked = deterministic_roster_for_test(fake_population)
    expected = sorted((target_digest(row["KIC"]), row["KIC"]) for row in fake_population
                      if row["proxy_class"] == "solar_like")
    assert [row["kic"] for row in ranked if row["proxy_class"] == "solar_like"] == [k for _, k in expected]
    assert EXAMPLE_KIC not in {row["kic"] for row in ranked}
    assert native_hard_threshold_value(0.75, 71.0, 10.0) == 0.0
    assert native_hard_threshold_value(0.75, 71.001, 10.0) == 0.75

    star = {
        "radius_rsun": 1.0, "teff_k": 5772.0, "mass_msun": 1.0,
        "dataspan_days": 1460.0, "dutycycle": 0.9,
        "cdpp_ppm": np.asarray((20, 18, 16, 17, 20, 25), dtype=float),
    }
    wide_win = _synthetic_product("window", {
        duration: [0.2, 0.5, 0.8] for duration in EXPECTED_NATIVE_DURATIONS})
    wide_osd = _synthetic_product("onesigdepth", {
        duration: [100.0, 200.0, 300.0] for duration in EXPECTED_NATIVE_DURATIONS})
    scenario = target_scenario(star, 1, "period_30_days", wide_win, wide_osd)
    assert 0 < scenario["window_supported_nodes"] < 128
    assert scenario["combined_supported_nodes"] <= 128
    assert scenario["window_ratio_native_over_duty"] is not None
    assert scenario["count_limited_detection_index"] > 0.0
    assert scenario["threshold_index_absolute_difference"] is not None
    p0048_synthetic = p48.self_test()
    assert p0048_synthetic["real_design_rows_read"] is False
    assert p0048_synthetic["planet_fields_read"] is False
    return {
        "synthetic_assertions": 29,
        "actual_native_products_opened": False,
        "real_roster_rows_scored": False,
        "planet_outcome_fields_read": False,
    }


def deterministic_roster_for_test(population: Iterable[dict]) -> list[dict[str, int | str]]:
    """Rank small fixtures without enforcing the real 32-per-class roster size."""
    grouped = {name: [] for name in PROXY_CLASSES}
    for row in population:
        if int(row["KIC"]) == EXAMPLE_KIC:
            continue
        grouped[str(row["proxy_class"])].append((target_digest(int(row["KIC"])), int(row["KIC"])))
    result = []
    for proxy_class in PROXY_CLASSES:
        result.extend({"kic": kic, "proxy_class": proxy_class}
                      for _, kic in sorted(grouped[proxy_class]))
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--self-test", action="store_true", help="run synthetic-only checks (default)")
    actions.add_argument("--score", action="store_true", help="run the frozen real-data P-0066 comparison")
    parser.add_argument("--roster", type=Path, default=DEFAULT_ROSTER)
    parser.add_argument("--native-manifest", type=Path, default=DEFAULT_NATIVE_MANIFEST)
    parser.add_argument("--native-dir", type=Path, default=NATIVE_DIR)
    parser.add_argument("--design", type=Path, default=DEFAULT_DESIGN)
    parser.add_argument("--past", type=Path, default=DEFAULT_PAST)
    parser.add_argument("--p0048-manifest", type=Path, default=DEFAULT_P0048_MANIFEST)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    if args.score:
        result = run_score(args.roster, args.native_manifest, args.native_dir,
                           args.design, args.past, args.p0048_manifest)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(json.dumps({
            "status": "scored",
            "output": str(args.output),
            "roster_sha256": result["roster_sha256"],
            "native_product_status": result["native_product_status"],
            "group_summaries": result["group_summaries"],
            "earth_equivalent_material_discrepancy_gate": result["earth_equivalent_material_discrepancy_gate"],
        }, indent=2, allow_nan=False))
        return 0
    result = self_test()
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
