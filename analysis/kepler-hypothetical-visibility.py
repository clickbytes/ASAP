"""P-0048 analytic visibility indices for named hypothetical Kepler planets.

Default mode inspects only the two input headers. ``--score`` explicitly opts
into selected stellar-property rows; no planet table or planet-count field is
loaded by this implementation.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DESIGN = ROOT / ".git/asap-session-inputs/kepler-dr25-design-stellar.csv"
DEFAULT_PAST = ROOT / ".git/asap-session-inputs/past2-kepler-table3.tsv"
DEFAULT_MANIFEST = ROOT / "research/kepler-visibility-input-hashes.json"

PAST_COLUMNS = ("KIC", "Fe/H", "a/Fe", "TD/D")
DESIGN_COLUMNS = (
    "kepid", "teff", "mass", "radius", "dutycycle", "dataspan",
    "rrmscdpp01p5", "rrmscdpp03p0", "rrmscdpp06p0", "rrmscdpp09p0",
    "rrmscdpp12p0", "rrmscdpp15p0",
)
CDPP_HOURS = np.asarray((1.5, 3.0, 6.0, 9.0, 12.0, 15.0), dtype=float)
CDPP_COLUMNS = DESIGN_COLUMNS[6:]
RADIUS_SOLAR_LIMITS = (0.7, 1.3)
MASS_SOLAR_LIMITS = (0.7, 1.3)
TEFF_LIMITS_K = (4800.0, 6500.0)
FEH_LIMITS = (-1.0, 0.6)
ALPHA_LIMITS = (-0.2, 0.4)
PROXY_FEH = 0.15
PROXY_ALPHA = 0.08
PROXY_TDD_MAX_EXCLUSIVE = 0.1
SOLAR_TEMPERATURE_K = 5772.0
AU_PER_SOLAR_RADIUS = 0.004650467260962157
EARTH_RADII_PER_SOLAR_RADIUS = 0.0091577
DAY_PER_YEAR = 365.25
IMPACT_NODES = 128
SNR_THRESHOLD = 7.1


def fail(message: str) -> None:
    raise ValueError(message)


def _decode(raw: bytes, where: str) -> str:
    try:
        return raw.decode("ascii").strip()
    except UnicodeDecodeError as exc:
        fail(f"non-ASCII value in {where}")
        raise exc


def _header_tsv(path: Path, label: str, required: tuple[str, ...]) -> tuple[list[str], dict[str, int]]:
    with path.open("rb") as stream:
        for raw in stream:
            if not raw.strip() or raw.lstrip().startswith(b"#"):
                continue
            names = [_decode(field, f"{label} header") for field in raw.rstrip(b"\r\n").split(b"\t")]
            if len(names) != len(set(names)):
                fail(f"{label} TSV header has duplicate names")
            missing = [name for name in required if name not in names]
            if missing:
                fail(f"{label} TSV is missing required columns: {', '.join(missing)}")
            return names, {name: names.index(name) for name in required}
    fail(f"{label} TSV has no non-comment header")


def _header_csv(path: Path) -> tuple[list[str], dict[str, int]]:
    with path.open("r", encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        try:
            names = next(reader)
        except StopIteration:
            fail("Kepler Stellar CSV has no header")
    if len(names) != len(set(names)):
        fail("Kepler Stellar CSV header has duplicate names")
    missing = [name for name in DESIGN_COLUMNS if name not in names]
    extra = [name for name in names if name not in DESIGN_COLUMNS]
    if missing:
        fail(f"Kepler Stellar CSV is missing required columns: {', '.join(missing)}")
    if extra:
        fail(f"Kepler Stellar CSV contains fields outside the frozen stellar schema: {extra}")
    return names, {name: names.index(name) for name in DESIGN_COLUMNS}


def _selected_tsv_fields(raw: bytes, wanted: dict[str, int]) -> dict[str, str]:
    """Extract only selected byte slices; excluded TSV values are not decoded."""
    index_to_name = {index: name for name, index in wanted.items()}
    values: dict[str, str] = {}
    start = 0
    index = 0
    line = raw.rstrip(b"\r\n")
    for pos, byte in enumerate(line):
        if byte == 9:
            name = index_to_name.get(index)
            if name is not None:
                values[name] = _decode(line[start:pos], name)
            index += 1
            start = pos + 1
    name = index_to_name.get(index)
    if name is not None:
        values[name] = _decode(line[start:], name)
    return values if len(values) == len(wanted) else {}


def read_past(path: Path) -> tuple[list[dict[str, str]], dict]:
    header, wanted = _header_tsv(path, "PAST-II", PAST_COLUMNS)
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
                fail("PAST-II row field count differs from the header")
            selected = _selected_tsv_fields(raw, wanted)
            if selected:
                records.append(selected)
    return records, {
        "header_columns": len(header),
        "selected_fields": list(PAST_COLUMNS),
        "selected_rows": len(records),
        "Np_value_read": False,
        "other_unselected_values_decoded": False,
    }


def read_design(path: Path) -> tuple[list[dict[str, str]], dict]:
    header, wanted = _header_csv(path)
    records: list[dict[str, str]] = []
    with path.open("r", encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        actual = next(reader)
        if actual != header:
            fail("Kepler Stellar CSV header changed between schema and row pass")
        for values in reader:
            if not values:
                continue
            if len(values) != len(header):
                fail("Kepler Stellar CSV row field count differs from its header")
            records.append({name: values[wanted[name]].strip() for name in DESIGN_COLUMNS})
    return records, {
        "header_columns": len(header),
        "selected_fields": list(DESIGN_COLUMNS),
        "selected_rows": len(records),
        "planet_fields_present_or_read": False,
    }


def check_headers(design_path: Path, past_path: Path) -> dict:
    design_header, _ = _header_csv(design_path)
    past_header, _ = _header_tsv(past_path, "PAST-II", PAST_COLUMNS)
    return {
        "protocol": "P-0048",
        "mode": "header_only",
        "design_header_columns": len(design_header),
        "design_selected_fields": list(DESIGN_COLUMNS),
        "past_header_columns": len(past_header),
        "past_selected_fields": list(PAST_COLUMNS),
        "past_Np_is_header_only_and_not_selected": "Np" in past_header,
        "planet_columns_read": False,
        "real_data_rows_read": False,
    }


def _float_or_none(value: str | float | int | None) -> float | None:
    try:
        number = float(str(value).strip())
        return number if math.isfinite(number) else None
    except (TypeError, ValueError, OverflowError):
        return None


def _int_or_none(value: str | float | int | None) -> int | None:
    number = _float_or_none(value)
    if number is None or not number.is_integer():
        return None
    return int(number)


def _unique_by_kic(records: Iterable[dict[str, str]], key_name: str, label: str) -> tuple[dict[int, dict[str, str]], dict]:
    counts: dict[int, int] = {}
    keyed: list[tuple[int, dict[str, str]]] = []
    invalid = 0
    for record in records:
        key = _int_or_none(record.get(key_name))
        if key is None:
            invalid += 1
            continue
        counts[key] = counts.get(key, 0) + 1
        keyed.append((key, record))
    duplicate_keys = {key for key, count in counts.items() if count > 1}
    unique = {key: record for key, record in keyed if key not in duplicate_keys}
    return unique, {
        "source": label,
        "input_rows": len(keyed) + invalid,
        "invalid_kic_rows": invalid,
        "duplicate_kic_keys": len(duplicate_keys),
        "rows_removed_for_duplicate_kic": sum(counts[key] for key in duplicate_keys),
        "unique_kic_rows": len(unique),
    }


def _within(value: float | None, bounds: tuple[float, float]) -> bool:
    return value is not None and bounds[0] <= value <= bounds[1]


def _eligible(past: dict[str, str], design: dict[str, str]) -> dict | None:
    feh = _float_or_none(past.get("Fe/H"))
    alpha = _float_or_none(past.get("a/Fe"))
    td_d = _float_or_none(past.get("TD/D"))
    teff = _float_or_none(design.get("teff"))
    mass = _float_or_none(design.get("mass"))
    radius = _float_or_none(design.get("radius"))
    duty = _float_or_none(design.get("dutycycle"))
    span = _float_or_none(design.get("dataspan"))
    cdpp = [_float_or_none(design.get(name)) for name in CDPP_COLUMNS]
    if not (
        _within(feh, FEH_LIMITS)
        and _within(alpha, ALPHA_LIMITS)
        and td_d is not None and td_d >= 0.0
        and _within(mass, MASS_SOLAR_LIMITS)
        and _within(radius, RADIUS_SOLAR_LIMITS)
        and _within(teff, TEFF_LIMITS_K)
        and duty is not None and 0.0 < duty <= 1.0
        and span is not None and span > 0.0
        and all(value is not None and value > 0.0 for value in cdpp)
    ):
        return None
    solar_like = abs(feh) <= PROXY_FEH and abs(alpha) <= PROXY_ALPHA and td_d < PROXY_TDD_MAX_EXCLUSIVE
    return {
        "feh": feh,
        "alpha": alpha,
        "td_d": td_d,
        "proxy_class": "solar_like" if solar_like else "remainder",
        "teff_k": teff,
        "mass_msun": mass,
        "radius_rsun": radius,
        "dutycycle": duty,
        "dataspan_days": span,
        "cdpp_ppm": np.asarray(cdpp, dtype=float),
    }


def prepare_population(past_records: list[dict[str, str]], design_records: list[dict[str, str]]) -> tuple[list[dict], dict]:
    past, past_counts = _unique_by_kic(past_records, "KIC", "PAST-II")
    design, design_counts = _unique_by_kic(design_records, "kepid", "Kepler DR25 Stellar")
    overlap_keys = sorted(set(past) & set(design))
    eligible = []
    for key in overlap_keys:
        row = _eligible(past[key], design[key])
        if row is not None:
            eligible.append(row)
    return eligible, {
        "past": past_counts,
        "kepler_stellar": design_counts,
        "unique_kic_overlap": len(overlap_keys),
        "eligible_joined_stars": len(eligible),
        "solar_like_proxy_stars": sum(row["proxy_class"] == "solar_like" for row in eligible),
        "remainder_stars": sum(row["proxy_class"] == "remainder" for row in eligible),
        "planet_outcome_or_count_values_read": False,
    }


def earth_equivalent_axis_au(radius_rsun: float, teff_k: float) -> float:
    return radius_rsun * (teff_k / SOLAR_TEMPERATURE_K) ** 2


def kepler_period_days(axis_au: float, mass_msun: float) -> float:
    return DAY_PER_YEAR * math.sqrt(axis_au ** 3 / mass_msun)


def axis_for_period_au(period_days: float, mass_msun: float) -> float:
    return (mass_msun * (period_days / DAY_PER_YEAR) ** 2) ** (1.0 / 3.0)


def phase_count_mixture(dataspan_days: float, period_days: float) -> tuple[tuple[int, float], ...]:
    if not math.isfinite(dataspan_days) or dataspan_days <= 0.0:
        raise ValueError("data span must be positive finite days")
    if not math.isfinite(period_days) or period_days <= 0.0:
        raise ValueError("period must be positive finite days")
    quotient = dataspan_days / period_days
    lower = math.floor(quotient)
    fraction = quotient - lower
    if fraction <= 0.0:
        return ((lower, 1.0),)
    return ((lower, 1.0 - fraction), (lower + 1, fraction))


def binomial_tail_at_least(n: int, duty: float, minimum: int) -> float:
    if n < 0 or not 0.0 <= duty <= 1.0 or minimum < 0:
        raise ValueError("invalid binomial arguments")
    if minimum <= 0:
        return 1.0
    if minimum > n or duty == 0.0:
        return 0.0
    if duty == 1.0:
        return 1.0
    terms = [math.comb(n, k) * duty ** k * (1.0 - duty) ** (n - k)
             for k in range(minimum, n + 1)]
    return min(1.0, max(0.0, math.fsum(terms)))


def phase_probability_at_least(dataspan_days: float, period_days: float, duty: float, minimum: int) -> float:
    return math.fsum(weight * binomial_tail_at_least(n, duty, minimum)
                     for n, weight in phase_count_mixture(dataspan_days, period_days))


def transit_duration_hours(period_days: float, radius_ratio: float, impact_parameter: float) -> float:
    if period_days <= 0.0 or not 0.0 < radius_ratio < 1.0 or not 0.0 <= impact_parameter <= 1.0:
        raise ValueError("invalid circular transit geometry")
    numerator = radius_ratio * math.sqrt(max(0.0, 1.0 - impact_parameter ** 2))
    denominator = math.sqrt(max(0.0, 1.0 - impact_parameter ** 2 * radius_ratio ** 2))
    angle = math.asin(min(1.0, numerator / denominator))
    return period_days * 24.0 * angle / math.pi


def interpolate_cdpp_ppm(duration_hours: float, cdpp_ppm: np.ndarray) -> float | None:
    if not math.isfinite(duration_hours) or duration_hours <= 0.0:
        raise ValueError("transit duration must be positive finite hours")
    if duration_hours < CDPP_HOURS[0] or duration_hours > CDPP_HOURS[-1]:
        return None
    values = np.asarray(cdpp_ppm, dtype=float)
    if values.shape != CDPP_HOURS.shape or not np.all(np.isfinite(values)) or np.any(values <= 0.0):
        raise ValueError("CDPP must provide six positive finite values")
    return float(np.exp(np.interp(np.log(duration_hours), np.log(CDPP_HOURS), np.log(values))))


def required_observed_count(depth_ppm: float, cdpp_ppm: float, threshold: float = SNR_THRESHOLD) -> int:
    if not all(math.isfinite(value) and value > 0.0 for value in (depth_ppm, cdpp_ppm, threshold)):
        raise ValueError("depth, CDPP, and SNR threshold must be positive finite")
    squared_ratio = (threshold * cdpp_ppm / depth_ppm) ** 2
    minimum = max(3, math.floor(squared_ratio))
    while depth_ppm * math.sqrt(minimum) / cdpp_ppm <= threshold:
        minimum += 1
    while minimum > 3 and depth_ppm * math.sqrt(minimum - 1) / cdpp_ppm > threshold:
        minimum -= 1
    return minimum


def one_scenario(star: dict, planet_radius_earth: float, orbit_name: str) -> dict:
    if planet_radius_earth not in (1, 2):
        raise ValueError("frozen planet radius must be one or two Earth radii")
    if orbit_name == "earth_equivalent_insolation":
        axis = earth_equivalent_axis_au(star["radius_rsun"], star["teff_k"])
        period = kepler_period_days(axis, star["mass_msun"])
    elif orbit_name == "period_30_days":
        period = 30.0
        axis = axis_for_period_au(period, star["mass_msun"])
    else:
        raise ValueError(f"unknown orbit scenario: {orbit_name}")
    radius_ratio = star["radius_rsun"] * AU_PER_SOLAR_RADIUS / axis
    if not 0.0 < radius_ratio < 1.0:
        raise ValueError("scenario orbit intersects the stellar photosphere")
    depth_ppm = (planet_radius_earth * EARTH_RADII_PER_SOLAR_RADIUS / star["radius_rsun"]) ** 2 * 1.0e6
    phase_mixture = phase_count_mixture(star["dataspan_days"], period)
    at_least_three = math.fsum(
        weight * binomial_tail_at_least(n, star["dutycycle"], 3)
        for n, weight in phase_mixture
    )
    success_supported = 0.0
    short_count = 0
    long_count = 0
    for node in range(IMPACT_NODES):
        impact = (node + 0.5) / IMPACT_NODES
        duration = transit_duration_hours(period, radius_ratio, impact)
        cdpp = interpolate_cdpp_ppm(duration, star["cdpp_ppm"])
        if cdpp is None:
            if duration < CDPP_HOURS[0]:
                short_count += 1
            else:
                long_count += 1
            continue
        minimum_count = required_observed_count(depth_ppm, cdpp)
        success_supported += math.fsum(
            weight * binomial_tail_at_least(n, star["dutycycle"], minimum_count)
            for n, weight in phase_mixture
        )
    unsupported = short_count + long_count
    conditional_lower = success_supported / IMPACT_NODES
    conditional_upper = (success_supported + unsupported) / IMPACT_NODES
    return {
        "planet_radius_earth": planet_radius_earth,
        "orbit_scenario": orbit_name,
        "semi_major_axis_au": axis,
        "period_days": period,
        "transit_depth_ppm": depth_ppm,
        "geometric_probability": radius_ratio,
        "probability_at_least_three_observed_centers": at_least_three,
        "count_limited_detection_index": radius_ratio * at_least_three,
        "threshold_limited_detection_index_lower": radius_ratio * conditional_lower,
        "threshold_limited_detection_index_upper": radius_ratio * conditional_upper,
        "unsupported_short_duration_fraction": short_count / IMPACT_NODES,
        "unsupported_long_duration_fraction": long_count / IMPACT_NODES,
        "supported_impact_fraction": (IMPACT_NODES - unsupported) / IMPACT_NODES,
        "impact_parameter_nodes": IMPACT_NODES,
        "phase_count_mixture": [[int(n), float(weight)] for n, weight in phase_mixture],
    }


def _mean(values: list[float]) -> float | None:
    return float(np.mean(values)) if values else None


def summarize_groups(rows: list[dict]) -> dict:
    scenarios = [
        (orbit, radius)
        for orbit in ("earth_equivalent_insolation", "period_30_days")
        for radius in (1, 2)
    ]
    grouped = {name: [row for row in rows if row["proxy_class"] == name]
               for name in ("solar_like", "remainder")}
    output = {}
    for name, members in grouped.items():
        scenario_summary = {}
        for orbit, radius in scenarios:
            key = f"{orbit}_rp{radius}"
            analyses = [one_scenario(star, radius, orbit) for star in members]
            fields = (
                "geometric_probability", "probability_at_least_three_observed_centers",
                "count_limited_detection_index", "threshold_limited_detection_index_lower",
                "threshold_limited_detection_index_upper", "unsupported_short_duration_fraction",
                "unsupported_long_duration_fraction", "supported_impact_fraction",
            )
            means = {field: _mean([analysis[field] for analysis in analyses]) for field in fields}
            means["expected_detections_if_one_planet_per_star"] = {
                field: (None if means[field] is None else float(len(members) * means[field]))
                for field in ("geometric_probability", "count_limited_detection_index",
                              "threshold_limited_detection_index_lower", "threshold_limited_detection_index_upper")
            }
            scenario_summary[key] = means
        output[name] = {"eligible_stars": len(members), "equal_star_average_indices": scenario_summary}
    return output


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _manifest_sources(path: Path) -> dict:
    manifest = json.loads(path.read_text(encoding="utf-8"))
    sources = manifest.get("sources")
    required = {"past_ii", "kepler_dr25_stellar"}
    if not isinstance(sources, dict) or not required.issubset(sources):
        fail("visibility manifest must have past_ii and kepler_dr25_stellar source records")
    return sources


def run_score(design_path: Path, past_path: Path, manifest_path: Path) -> dict:
    sources = _manifest_sources(manifest_path)
    paths = {"past_ii": past_path, "kepler_dr25_stellar": design_path}
    hashes = {}
    source_metadata = {}
    for key, path in paths.items():
        record = sources[key]
        if record.get("file") != path.name:
            fail(f"manifest filename does not match input path for {key}")
        required_fields = PAST_COLUMNS if key == "past_ii" else DESIGN_COLUMNS
        if set(record.get("permitted_columns", ())) != set(required_fields):
            fail(f"manifest permitted columns do not match frozen selection for {key}")
        actual = _sha256(path)
        if actual != record.get("sha256"):
            fail(f"SHA-256 mismatch for {path.name}")
        hashes[path.name] = actual
        source_metadata[key] = {
            "file": path.name,
            "source_url": record.get("source_url"),
            "permitted_columns": list(required_fields),
        }
    past_records, past_schema = read_past(past_path)
    design_records, design_schema = read_design(design_path)
    rows, counts = prepare_population(past_records, design_records)
    return {
        "protocol": "P-0048",
        "scope": "analytic visibility for named hypothetical planets under an explicit simplified operator",
        "input_sha256": hashes,
        "source_metadata": source_metadata,
        "selected_schema": {"past_ii": past_schema, "kepler_dr25_stellar": design_schema},
        "sample_counts": counts,
        "scenario_constants": {
            "earth_equivalent_temperature_k": SOLAR_TEMPERATURE_K,
            "earth_radii_per_solar_radius": EARTH_RADII_PER_SOLAR_RADIUS,
            "sun_radii_per_au": AU_PER_SOLAR_RADIUS,
            "impact_parameter_midpoint_nodes": IMPACT_NODES,
            "signal_to_noise_threshold": SNR_THRESHOLD,
            "CDPP_hours": CDPP_HOURS.tolist(),
            "CDPP_unit": "ppm",
            "unsupported_duration_rule": "lower assigns zero, upper assigns one conditional success",
        },
        "proxy_groups": summarize_groups(rows),
        "limitations": [
            "This is an analytic index, not pipeline completeness or an occurrence estimate.",
            "It assumes one planet per eligible star in each named hypothetical scenario.",
            "The operator omits dilution, eccentricity, transit-search details, evolving gaps, and target-selection transport.",
            "The proxy describes chemistry and kinematics, not age, birth location, or habitability.",
        ],
    }


def _synthetic_star(radius: float = 1.0, teff: float = 5772.0, mass: float = 1.0) -> dict:
    return {
        "feh": 0.0,
        "alpha": 0.0,
        "td_d": 0.05,
        "proxy_class": "solar_like",
        "teff_k": teff,
        "mass_msun": mass,
        "radius_rsun": radius,
        "dutycycle": 0.9,
        "dataspan_days": 1460.0,
        "cdpp_ppm": np.asarray((20, 18, 16, 17, 20, 25), dtype=float),
    }


def self_test() -> dict:
    # Synthetic parsing fixture contains a conspicuous forbidden planet count.
    import tempfile

    with tempfile.TemporaryDirectory() as temporary:
        folder = Path(temporary)
        past_path = folder / "past.tsv"
        design_path = folder / "design.csv"
        past_path.write_text(
            "# synthetic\nKIC\tFe/H\ta/Fe\tTD/D\tNp\n"
            "4\t0.02\t0.01\t0.05\tPLANET_SECRET\n", encoding="ascii",
        )
        design_path.write_text(
            ",".join(DESIGN_COLUMNS) + "\n"
            "4,5772,1.0,1.0,0.9,1460,20,18,16,17,20,25\n", encoding="ascii",
        )
        past_rows, past_meta = read_past(past_path)
        design_rows, design_meta = read_design(design_path)
        assert set(past_rows[0]) == set(PAST_COLUMNS) and "PLANET_SECRET" not in str(past_rows)
        assert past_meta["Np_value_read"] is False and len(design_rows) == 1
        assert design_meta["planet_fields_present_or_read"] is False

    # Duplicate identifiers are removed from both inputs before joining.
    base_past = {"KIC": "1", "Fe/H": "0", "a/Fe": "0", "TD/D": "0.01"}
    base_design = {"kepid": "1", "teff": "5772", "mass": "1", "radius": "1", "dutycycle": "0.9",
                   "dataspan": "1460", **{name: "20" for name in CDPP_COLUMNS}}
    eligible, counts = prepare_population([base_past, dict(base_past)], [base_design])
    assert not eligible and counts["past"]["rows_removed_for_duplicate_kic"] == 2
    eligible, counts = prepare_population([base_past], [base_design, dict(base_design)])
    assert not eligible and counts["kepler_stellar"]["rows_removed_for_duplicate_kic"] == 2

    # Orbital inversions and phase mixture have exact expected controls.
    earth_axis = earth_equivalent_axis_au(1.0, SOLAR_TEMPERATURE_K)
    assert abs(earth_axis - 1.0) < 1e-14
    assert abs(kepler_period_days(earth_axis, 1.0) - DAY_PER_YEAR) < 1e-12
    axis_30 = axis_for_period_au(30.0, 1.0)
    assert abs(kepler_period_days(axis_30, 1.0) - 30.0) < 1e-12
    mixture = phase_count_mixture(10.5, 3.0)
    assert mixture == ((3, 0.5), (4, 0.5))
    assert abs(binomial_tail_at_least(3, 0.5, 3) - 0.125) < 1e-15
    assert abs(phase_probability_at_least(10.5, 3.0, 0.5, 3) - 0.21875) < 1e-15

    # Duration and log-CDPP interpolation are monotone and endpoint exact.
    ratio = AU_PER_SOLAR_RADIUS / earth_axis
    duration_center = transit_duration_hours(365.25, ratio, 0.0)
    duration_edge = transit_duration_hours(365.25, ratio, 0.9)
    assert duration_center > duration_edge > 0.0
    assert abs(interpolate_cdpp_ppm(1.5, np.asarray((10, 40, 50, 60, 70, 80))) - 10.0) < 1e-12
    assert abs(interpolate_cdpp_ppm(math.sqrt(1.5 * 3.0), np.asarray((10, 40, 50, 60, 70, 80))) - 20.0) < 1e-12
    assert required_observed_count(7.1 / math.sqrt(3), 1.0) == 4

    # More radius cannot lower the threshold-limited index for one fixed star.
    star = _synthetic_star()
    small = one_scenario(star, 1, "earth_equivalent_insolation")
    large = one_scenario(star, 2, "earth_equivalent_insolation")
    assert small["geometric_probability"] == large["geometric_probability"]
    assert small["probability_at_least_three_observed_centers"] == large["probability_at_least_three_observed_centers"]
    assert large["threshold_limited_detection_index_lower"] >= small["threshold_limited_detection_index_lower"]
    assert small["threshold_limited_detection_index_lower"] <= small["threshold_limited_detection_index_upper"]
    assert small["unsupported_short_duration_fraction"] + small["unsupported_long_duration_fraction"] <= 1.0
    return {
        "synthetic_assertions": 13,
        "real_design_rows_read": False,
        "planet_fields_read": False,
        "real_design_score_computed": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design", type=Path, default=DEFAULT_DESIGN)
    parser.add_argument("--past", type=Path, default=DEFAULT_PAST)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    parser.add_argument("--score", action="store_true", help="explicitly compute the real-data design score")
    args = parser.parse_args()
    result = (self_test() if args.self_test else
              run_score(args.design, args.past, args.manifest) if args.score else
              check_headers(args.design, args.past))
    print(json.dumps(result, indent=2, allow_nan=False))
