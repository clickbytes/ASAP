"""P-0024: fixed-width nuclear reference and stellar-clock precision audit.

Source formats are documented in the headers of the pinned AMDC files:

* NUBASE2026: ``nubase_1.mas26.txt``.  A is columns 1:3; ``ZZZi`` is
  columns 5:8 (the first three digits are Z and the last digit is the state,
  with 0 denoting the ground state); A/element is columns 12:16; half-life,
  unit, and uncertainty are columns 70:78, 79:80, and 82:88.
* AME2026: ``mass_1.mas26.txt``.  Fortran format from the file header is
  ``a1,i3,i5,i5,i5,1x,a3,a4,1x,f14.6,f12.6,f13.5,1x,f10.5,1x,a2,f13.5,``
  ``f11.5,1x,i3,1x,f13.6,f12.6``.  This script reads N, Z, A, element,
  mass excess and uncertainty, beta type, and beta-decay energy and
  uncertainty.  A ``#`` replaces the decimal point in an estimated value;
  ``*`` marks a quantity that is not calculable.

Use ``--self-test`` for synthetic fixed-width fixtures.  The default mode
verifies pinned local inputs and emits only the P-0024 target rows and pairs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any


INPUT_DIR = Path(__file__).resolve().parents[1] / ".git" / "asap-session-inputs"
NUBASE_PATH = INPUT_DIR / "nubase_1.mas26.txt"
AME_PATH = INPUT_DIR / "mass_1.mas26.txt"
NUBASE_SHA256 = "ba2a259fac030247542495f1c76b5c69f78e998e9a8ada517d66afb5f6a0ece5"
AME_SHA256 = "475e2b8e092ccb12855a2e0f56e51bbc72af797aaa385f173ad5afb4ec0ebe45"

YEAR_SECONDS = 365.25 * 24.0 * 60.0 * 60.0
SUPPORTED_UNITS_TO_GYR = {
    "y": 1e-9,
    "ky": 1e-6,
    "My": 1e-3,
    "Gy": 1.0,
    "s": 1.0 / YEAR_SECONDS / 1e9,
    "ms": 1e-3 / YEAR_SECONDS / 1e9,
    "us": 1e-6 / YEAR_SECONDS / 1e9,
    "µs": 1e-6 / YEAR_SECONDS / 1e9,
    "ns": 1e-9 / YEAR_SECONDS / 1e9,
    "ps": 1e-12 / YEAR_SECONDS / 1e9,
    "m": 60.0 / YEAR_SECONDS / 1e9,
    "h": 3600.0 / YEAR_SECONDS / 1e9,
    "d": 86400.0 / YEAR_SECONDS / 1e9,
}

NUBASE_TARGETS = {
    "U-238": {"a": 238, "z": 92, "element": "U"},
    "Th-232": {"a": 232, "z": 90, "element": "Th"},
    "Re-187": {"a": 187, "z": 75, "element": "Re"},
}

AME_PAIRS = (
    {
        "label": "H-3 to He-3",
        "parent": {"n": 2, "z": 1, "a": 3, "element": "H"},
        "daughter": {"n": 1, "z": 2, "a": 3, "element": "He"},
    },
    {
        "label": "C-14 to N-14",
        "parent": {"n": 8, "z": 6, "a": 14, "element": "C"},
        "daughter": {"n": 7, "z": 7, "a": 14, "element": "N"},
    },
    {
        "label": "Re-187 to Os-187",
        "parent": {"n": 112, "z": 75, "a": 187, "element": "Re"},
        "daughter": {"n": 111, "z": 76, "a": 187, "element": "Os"},
    },
)

REFERENCES = [
    {
        "title": "The NUBASE2026 Evaluation of Fundamental Nuclear Physics Properties",
        "citation": "Chin. Phys. C 50(12), 120001 (2026)",
        "doi": "10.1088/1674-1137/aebced",
        "url": "https://doi.org/10.1088/1674-1137/aebced",
    },
    {
        "title": "The AME2026 Atomic Mass Evaluation (I). Evaluation of input data and adjustment procedures",
        "citation": "Chin. Phys. C 50(12), 120002 (2026)",
        "doi": "10.1088/1674-1137/aebcec",
        "url": "https://doi.org/10.1088/1674-1137/aebcec",
    },
    {
        "title": "The AME2026 Atomic Mass Evaluation (II). Tables, graphs, and references",
        "citation": "Chin. Phys. C 50(12), 120003 (2026)",
        "doi": "10.1088/1674-1137/aebceb",
        "url": "https://doi.org/10.1088/1674-1137/aebceb",
    },
]


def _float_from_source_field(raw: str) -> tuple[float | None, bool, str]:
    """Parse a positive/negative decimal while retaining source estimate flag."""
    token = raw.strip()
    if not token:
        return None, False, "missing"
    if "*" in token:
        return None, False, "not_calculable"
    estimated = "#" in token
    # AME documents # as a decimal point in estimated values.  Accept a
    # trailing # marker too, since NUBASE may use it as a systematic marker.
    if token.count("#") == 1 and "." not in token:
        index = token.index("#")
        if 0 < index < len(token) - 1 and token[index - 1].isdigit() and token[index + 1].isdigit():
            token = token[:index] + "." + token[index + 1 :]
        else:
            token = token.replace("#", "")
    else:
        token = token.replace("#", "")
    # Some uncertainty notations put the last digits in parentheses.  The
    # separate uncertainty column, when present, remains authoritative.
    token = re.sub(r"\([^()]*\)$", "", token)
    try:
        value = float(token)
    except ValueError:
        return None, estimated, "unparsed"
    if not math.isfinite(value):
        return None, estimated, "unparsed"
    return value, estimated, "numeric"


def parse_nubase_half_life(raw_t: str, raw_unit: str, raw_uncertainty: str) -> dict[str, Any]:
    """Preserve half-life state and convert supported positive numeric values."""
    t_text = raw_t.strip()
    unit = raw_unit.strip()
    uncertainty_text = raw_uncertainty.strip()
    lower = t_text.lower()

    if not t_text:
        status = "missing"
        value = None
        estimated = False
    elif "stbl" in lower or lower == "stable":
        status = "stable"
        value = None
        estimated = False
    elif ">" in t_text:
        status = "lower_bound"
        value, estimated, _ = _float_from_source_field(t_text.replace(">", "", 1))
    elif "<" in t_text:
        status = "upper_bound"
        value, estimated, _ = _float_from_source_field(t_text.replace("<", "", 1))
    else:
        value, estimated, parse_status = _float_from_source_field(t_text)
        status = "numeric" if parse_status == "numeric" else parse_status

    uncertainty, unc_estimated, unc_status = _float_from_source_field(uncertainty_text)
    if uncertainty is not None and uncertainty < 0:
        raise ValueError(f"Negative half-life uncertainty in field {raw_uncertainty!r}")
    if value is not None and value <= 0 and status == "numeric":
        raise ValueError(f"Nonpositive numeric half-life in field {raw_t!r}")
    if status in {"lower_bound", "upper_bound"}:
        uncertainty = None
        unc_status = "not_applicable_to_bound"

    result: dict[str, Any] = {
        "raw_half_life": raw_t,
        "raw_unit": raw_unit,
        "raw_uncertainty": raw_uncertainty,
        "status": status,
        "value": value,
        "uncertainty": uncertainty,
        "unit": unit or None,
        "uncertainty_status": unc_status,
        "estimated_or_systematic_marker": bool(
            estimated or unc_estimated or "#" in raw_t or "#" in raw_uncertainty
        ),
        "supported_unit": unit in SUPPORTED_UNITS_TO_GYR,
        "value_gyr": None,
        "uncertainty_gyr": None,
    }
    if status == "numeric" and value is not None and unit in SUPPORTED_UNITS_TO_GYR:
        factor = SUPPORTED_UNITS_TO_GYR[unit]
        result["value_gyr"] = value * factor
        result["uncertainty_gyr"] = uncertainty * factor if uncertainty is not None else None
    return result


def parse_nubase_line(line: str) -> dict[str, Any]:
    if len(line.rstrip("\r\n")) < 88:
        raise ValueError("NUBASE data row is shorter than the documented half-life fields")
    line = line.rstrip("\r\n")
    a_text = line[0:3].strip()
    z_state = line[4:8]
    if not a_text.isdigit() or not z_state[:3].strip().isdigit() or not z_state[3:4].isdigit():
        raise ValueError("Malformed NUBASE A or ZZZi field")
    a = int(a_text)
    z = int(z_state[:3])
    state = int(z_state[3])
    designation = line[11:16].strip()
    if not designation.startswith(str(a)):
        raise ValueError(f"NUBASE A/element designation disagrees with mass number: {designation!r}")
    element = designation[len(str(a)):].strip()
    half_life = parse_nubase_half_life(line[69:78], line[78:80], line[81:88])
    return {"a": a, "z": z, "state": state, "element": element, "half_life": half_life}


def extract_nubase_targets(path: Path) -> dict[str, dict[str, Any]]:
    found: dict[str, dict[str, Any]] = {}
    reverse = {(item["a"], item["z"]): (label, item) for label, item in NUBASE_TARGETS.items()}
    with path.open("r", encoding="ascii", errors="replace") as stream:
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if len(line) < 8 or not line[0:3].strip().isdigit() or not line[4:7].strip().isdigit():
                continue
            key = (int(line[0:3]), int(line[4:7]))
            if key not in reverse or not line[7:8].isdigit() or int(line[7]) != 0:
                continue
            label, expected = reverse[key]
            record = parse_nubase_line(line)
            if record["element"] != expected["element"]:
                raise ValueError(f"Element mismatch for {label}: {record['element']!r}")
            if label in found:
                raise ValueError(f"Duplicate NUBASE ground-state row for {label}")
            found[label] = record
    missing = sorted(set(NUBASE_TARGETS) - set(found))
    if missing:
        raise ValueError(f"Missing NUBASE ground-state rows: {', '.join(missing)}")
    return found


def parse_ame_number(raw: str) -> dict[str, Any]:
    value, estimated, status = _float_from_source_field(raw)
    return {"raw": raw, "value": value, "estimated": estimated, "status": status}


def parse_ame_line(line: str) -> dict[str, Any]:
    if len(line.rstrip("\r\n")) < 105:
        raise ValueError("AME data row is shorter than the documented fixed-width fields")
    line = line.rstrip("\r\n")
    try:
        n = int(line[4:9])
        z = int(line[9:14])
        a = int(line[14:19])
    except ValueError as exc:
        raise ValueError("Malformed AME N, Z, or A field") from exc
    return {
        "n": n,
        "z": z,
        "a": a,
        "element": line[20:23].strip(),
        "origin_status": line[23:27].strip(),
        "mass_excess_keV": parse_ame_number(line[28:42]),
        "mass_excess_uncertainty_keV": parse_ame_number(line[42:54]),
        "beta_type": line[79:81].strip(),
        "beta_energy_keV": parse_ame_number(line[81:94]),
        "beta_energy_uncertainty_keV": parse_ame_number(line[94:105]),
    }


def extract_ame_targets(path: Path) -> dict[tuple[int, int, int, str], dict[str, Any]]:
    targets = [pair[side] for pair in AME_PAIRS for side in ("parent", "daughter")]
    target_keys = {(x["n"], x["z"], x["a"], x["element"]) for x in targets}
    found: dict[tuple[int, int, int, str], dict[str, Any]] = {}
    with path.open("r", encoding="ascii", errors="replace") as stream:
        for line in stream:
            if len(line) < 19 or not line[4:9].strip().isdigit() or not line[9:14].strip().isdigit() or not line[14:19].strip().isdigit():
                continue
            key_prefix = (int(line[4:9]), int(line[9:14]), int(line[14:19]))
            if not any(key[:3] == key_prefix for key in target_keys):
                continue
            record = parse_ame_line(line)
            key = (record["n"], record["z"], record["a"], record["element"])
            if key not in target_keys:
                continue
            if key in found:
                raise ValueError(f"Duplicate AME ground-state row for {key}")
            found[key] = record
    missing = sorted(target_keys - set(found))
    if missing:
        raise ValueError(f"Missing AME target ground-state rows: {missing}")
    return found


def _numeric_value(entry: dict[str, Any], label: str) -> float:
    value = entry["value"]
    if value is None:
        raise ValueError(f"{label} is {entry['status']} rather than numeric")
    return float(value)


def audit_ame_pairs(records: dict[tuple[int, int, int, str], dict[str, Any]]) -> list[dict[str, Any]]:
    results = []
    for pair in AME_PAIRS:
        p = pair["parent"]
        d = pair["daughter"]
        parent = records[(p["n"], p["z"], p["a"], p["element"])]
        daughter = records[(d["n"], d["z"], d["a"], d["element"])]
        if parent["beta_type"] != "B-":
            raise ValueError(f"{pair['label']} parent beta type is {parent['beta_type']!r}, expected B-")
        parent_mass = _numeric_value(parent["mass_excess_keV"], pair["label"] + " parent mass excess")
        daughter_mass = _numeric_value(daughter["mass_excess_keV"], pair["label"] + " daughter mass excess")
        q_beta = _numeric_value(parent["beta_energy_keV"], pair["label"] + " tabulated beta energy")
        delta = parent_mass - daughter_mass
        residual = delta - q_beta
        if abs(residual) > 0.001:
            raise ValueError(f"{pair['label']} AME beta-energy residual {residual:.9g} keV exceeds 0.001 keV")

        p_sigma = parent["mass_excess_uncertainty_keV"]["value"]
        d_sigma = daughter["mass_excess_uncertainty_keV"]["value"]
        q_sigma = parent["beta_energy_uncertainty_keV"]["value"]
        delta_sigma_quad = None
        delta_sigma_sum = None
        if p_sigma is not None and d_sigma is not None:
            delta_sigma_quad = math.hypot(float(p_sigma), float(d_sigma))
            delta_sigma_sum = abs(float(p_sigma)) + abs(float(d_sigma))

        results.append(
            {
                "pair": pair["label"],
                "parent": {
                    "nuclide": f"{p['element']}-{p['a']}",
                    "mass_excess_keV": parent["mass_excess_keV"],
                    "mass_excess_uncertainty_keV": parent["mass_excess_uncertainty_keV"],
                    "tabulated_beta_type": parent["beta_type"],
                    "tabulated_beta_energy_keV": parent["beta_energy_keV"],
                    "tabulated_beta_energy_uncertainty_keV": parent["beta_energy_uncertainty_keV"],
                },
                "daughter": {
                    "nuclide": f"{d['element']}-{d['a']}",
                    "mass_excess_keV": daughter["mass_excess_keV"],
                    "mass_excess_uncertainty_keV": daughter["mass_excess_uncertainty_keV"],
                },
                "mass_excess_difference_keV": delta,
                "tabulated_parent_beta_energy_keV": q_beta,
                "residual_keV": residual,
                "absolute_tolerance_keV": 0.001,
                "mass_difference_uncertainty_diagonal_only_keV": delta_sigma_quad,
                "mass_difference_uncertainty_conservative_sum_keV": delta_sigma_sum,
                "covariance": "not supplied; diagonal-only quadrature and conservative absolute sum are both shown",
            }
        )
    return results


def clock_precision(uranium: dict[str, Any], thorium: dict[str, Any], elapsed_gyr: float = 8.0) -> dict[str, Any]:
    for label, record in (("U-238", uranium), ("Th-232", thorium)):
        if record["status"] != "numeric" or not record["supported_unit"] or record["value_gyr"] is None:
            return {"status": "not_computable", "reason": f"{label} half-life is not an unbounded numeric value with a supported explicit unit"}
        if record["value_gyr"] <= 0:
            return {"status": "not_computable", "reason": f"{label} half-life is nonpositive"}

    h_u = float(uranium["value_gyr"])
    h_th = float(thorium["value_gyr"])
    ln2 = math.log(2.0)
    ln10 = math.log(10.0)
    lambda_u = ln2 / h_u
    lambda_th = ln2 / h_th
    slope = (lambda_th - lambda_u) / ln10
    delta = elapsed_gyr * slope

    sigma_u = uranium["uncertainty_gyr"]
    sigma_th = thorium["uncertainty_gyr"]
    u_contribution = None
    th_contribution = None
    quadrature = None
    conservative = None
    age_u = None
    age_th = None
    age_quad = None
    age_sum = None
    if sigma_u is not None:
        derivative_u = elapsed_gyr * ln2 / (ln10 * h_u**2)
        u_contribution = abs(derivative_u * float(sigma_u))
    if sigma_th is not None:
        derivative_th = -elapsed_gyr * ln2 / (ln10 * h_th**2)
        th_contribution = abs(derivative_th * float(sigma_th))
    if u_contribution is not None and th_contribution is not None:
        quadrature = math.hypot(u_contribution, th_contribution)
        conservative = u_contribution + th_contribution
        age_u = u_contribution / abs(slope) if slope else None
        age_th = th_contribution / abs(slope) if slope else None
        age_quad = quadrature / abs(slope) if slope else None
        age_sum = conservative / abs(slope) if slope else None

    measurement_dex = 0.09
    production_dex_hypothetical = 0.10
    return {
        "status": "computed",
        "elapsed_proper_time_gyr": elapsed_gyr,
        "half_life_inputs_gyr": {"U-238": h_u, "Th-232": h_th},
        "decay_constants_per_gyr": {"U-238": lambda_u, "Th-232": lambda_th},
        "log10_U238_over_Th232_slope_dex_per_gyr": slope,
        "fixed_rate_log10_U238_over_Th232_change_dex": delta,
        "linearized_half_life_error": {
            "U238_half_life_term_dex": u_contribution,
            "Th232_half_life_term_dex": th_contribution,
            "diagonal_only_quadrature_dex": quadrature,
            "conservative_absolute_sum_dex": conservative,
            "covariance": "unspecified",
        },
        "ratio_derived_age_uncertainty_gyr": {
            "U238_half_life_term": age_u,
            "Th232_half_life_term": age_th,
            "half_life_terms_diagonal_only_quadrature": age_quad,
            "half_life_terms_conservative_absolute_sum": age_sum,
            "abundance_ratio_measurement_0.09_dex": measurement_dex / abs(slope) if slope else None,
            "hypothetical_production_ratio_0.10_dex": production_dex_hypothetical / abs(slope) if slope else None,
            "measurement_plus_hypothetical_production_diagonal_only": math.hypot(measurement_dex, production_dex_hypothetical) / abs(slope) if slope else None,
            "measurement_plus_hypothetical_production_conservative_sum": (measurement_dex + production_dex_hypothetical) / abs(slope) if slope else None,
        },
        "uncertainty_labels": {
            "abundance_ratio_measurement": "0.09 dex, published CS 31082-001 example",
            "production_ratio": "0.10 dex, hypothetical sensitivity input; not measured",
        },
    }


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def check_pinned_file(path: Path, expected: str) -> str:
    if not path.is_file():
        raise FileNotFoundError(f"Required pinned input is missing: {path}")
    observed = sha256_file(path)
    if observed != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}: expected {expected}, got {observed}")
    return observed


def run_audit() -> dict[str, Any]:
    hashes = {
        "nubase_1.mas26.txt": check_pinned_file(NUBASE_PATH, NUBASE_SHA256),
        "mass_1.mas26.txt": check_pinned_file(AME_PATH, AME_SHA256),
    }
    nubase = extract_nubase_targets(NUBASE_PATH)
    ame_records = extract_ame_targets(AME_PATH)
    ame_pairs = audit_ame_pairs(ame_records)
    return {
        "protocol": "P-0024",
        "status": "evaluated-input audit; no temporal-variation test",
        "input_sha256": hashes,
        "references": REFERENCES,
        "nubase_ground_states": nubase,
        "ame_beta_minus_ground_state_pairs": ame_pairs,
        "uranium_thorium_clock": clock_precision(nubase["U-238"]["half_life"], nubase["Th-232"]["half_life"]),
        "interpretation_limits": [
            "A mass-difference check validates the neutral-atom table convention; it does not establish a decay width, selection rule, or ionized rate.",
            "The U/Th calculation assumes fixed evaluated rates over the stated proper-time interval and is a precision budget, not evidence for rate variation.",
            "Mass and half-life covariance is not reconstructed from the marginal uncertainties; the conservative absolute-sum bounds are shown where applicable.",
            "The 0.10 dex production-ratio term is hypothetical and is not a measured uncertainty.",
        ],
    }


def _put(line: list[str], start: int, end: int, value: str, right: bool = False) -> None:
    width = end - start
    text = value.rjust(width) if right else value.ljust(width)
    if len(text) != width:
        raise AssertionError(f"Fixture field {value!r} does not fit {width} columns")
    line[start:end] = text


def synthetic_nubase_line(a: int, z: int, state: int, symbol: str, t: str, unit: str, uncertainty: str) -> str:
    line = [" "] * 209
    _put(line, 0, 3, str(a), right=True)
    _put(line, 4, 8, f"{z:03d}{state}")
    _put(line, 11, 16, f"{a}{symbol}")
    _put(line, 69, 78, t, right=True)
    _put(line, 78, 80, unit)
    _put(line, 81, 88, uncertainty, right=True)
    return "".join(line)


def synthetic_ame_line(
    n: int, z: int, a: int, symbol: str, mass: str, mass_unc: str,
    beta_type: str, q: str, q_unc: str,
) -> str:
    line = [" "] * 135
    _put(line, 1, 4, str(n - z), right=True)
    _put(line, 4, 9, str(n), right=True)
    _put(line, 9, 14, str(z), right=True)
    _put(line, 14, 19, str(a), right=True)
    _put(line, 20, 23, symbol)
    _put(line, 28, 42, mass, right=True)
    _put(line, 42, 54, mass_unc, right=True)
    _put(line, 79, 81, beta_type)
    _put(line, 81, 94, q, right=True)
    _put(line, 94, 105, q_unc, right=True)
    return "".join(line)


def run_self_test() -> dict[str, Any]:
    checks = 0

    gs = parse_nubase_line(synthetic_nubase_line(238, 92, 0, "U", "4.5000", "Gy", "0.0100"))
    assert gs["a"] == 238 and gs["z"] == 92 and gs["state"] == 0 and gs["element"] == "U"
    assert gs["half_life"]["status"] == "numeric" and gs["half_life"]["value_gyr"] == 4.5
    checks += 1
    isomer = parse_nubase_line(synthetic_nubase_line(238, 92, 1, "U", "1.0000", "y", "0.0001"))
    assert isomer["state"] == 1
    checks += 1

    stable = parse_nubase_half_life("stbl", "", "")
    lower = parse_nubase_half_life(">1.2", "Gy", "")
    upper = parse_nubase_half_life("<0.4", "Gy", "")
    missing = parse_nubase_half_life("", "", "")
    estimated = parse_nubase_half_life("1#2500", "Gy", "0#0100")
    assert stable["status"] == "stable" and lower["status"] == "lower_bound"
    assert upper["status"] == "upper_bound" and missing["status"] == "missing"
    assert (
        estimated["status"] == "numeric"
        and estimated["estimated_or_systematic_marker"]
        and abs(estimated["value_gyr"] - 1.25) < 1e-12
    )
    checks += 1

    fixtures = [
        synthetic_ame_line(2, 1, 3, "H", "10.000000", "0.000100", "B-", "10.00000", "0.00020"),
        synthetic_ame_line(1, 2, 3, "He", "0.000000", "0.000100", "B-", "*", ""),
        synthetic_ame_line(8, 6, 14, "C", "20.000000", "0.000200", "B-", "20.00000", "0.00030"),
        synthetic_ame_line(7, 7, 14, "N", "0.000000", "0.000200", "B-", "*", ""),
        synthetic_ame_line(112, 75, 187, "Re", "30.000000", "0.000300", "B-", "30.00000", "0.00040"),
        synthetic_ame_line(111, 76, 187, "Os", "0.000000", "0.000300", "B-", "*", ""),
    ]
    parsed = [parse_ame_line(row) for row in fixtures]
    assert parsed[0]["n"] == 2 and parsed[0]["z"] == 1 and parsed[0]["element"] == "H"
    assert parsed[0]["beta_type"] == "B-" and parsed[0]["beta_energy_keV"]["value"] == 10.0
    assert parsed[1]["beta_energy_keV"]["status"] == "not_calculable"
    checks += 1

    keys = {(r["n"], r["z"], r["a"], r["element"]): r for r in parsed}
    pair_results = audit_ame_pairs(keys)
    assert len(pair_results) == 3
    assert all(abs(result["residual_keV"]) <= 0.001 for result in pair_results)
    assert pair_results[0]["mass_difference_uncertainty_diagonal_only_keV"] > 0
    checks += 1

    clock = clock_precision(
        parse_nubase_half_life("4.0000", "Gy", "0.1000"),
        parse_nubase_half_life("12.0000", "Gy", "0.2000"),
        elapsed_gyr=8.0,
    )
    expected_slope = (math.log(2.0) / 12.0 - math.log(2.0) / 4.0) / math.log(10.0)
    assert clock["status"] == "computed"
    assert abs(clock["log10_U238_over_Th232_slope_dex_per_gyr"] - expected_slope) < 1e-14
    assert abs(clock["fixed_rate_log10_U238_over_Th232_change_dex"] - 8.0 * expected_slope) < 1e-14
    assert clock["ratio_derived_age_uncertainty_gyr"]["abundance_ratio_measurement_0.09_dex"] > 0
    assert clock["ratio_derived_age_uncertainty_gyr"]["hypothetical_production_ratio_0.10_dex"] > 0
    checks += 1

    # Central finite differences verify both half-life sensitivity signs/magnitudes.
    h_u, h_th, eps, elapsed = 4.0, 12.0, 1e-5, 8.0
    f = lambda hu, ht: elapsed * (math.log(2.0) / ht - math.log(2.0) / hu) / math.log(10.0)
    numeric_u = (f(h_u + eps, h_th) - f(h_u - eps, h_th)) / (2.0 * eps)
    numeric_th = (f(h_u, h_th + eps) - f(h_u, h_th - eps)) / (2.0 * eps)
    analytic_u = elapsed * math.log(2.0) / (math.log(10.0) * h_u**2)
    analytic_th = -elapsed * math.log(2.0) / (math.log(10.0) * h_th**2)
    assert abs(numeric_u - analytic_u) < 1e-9 and abs(numeric_th - analytic_th) < 1e-9
    checks += 1

    return {"status": "synthetic_self_test_passed", "assertions": checks, "real_inputs_opened": False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only fixed-width and analytic checks")
    args = parser.parse_args()
    result = run_self_test() if args.self_test else run_audit()
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
