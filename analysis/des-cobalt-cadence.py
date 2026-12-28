"""P-0078 Fisher design for a hypothetical late radioactive transient."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path

from astropy.io import fits
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / ".git/asap-session-inputs"
PINS = ROOT / "research/des-sn5yr-width-input-hashes.json"
spec = importlib.util.spec_from_file_location("des_width", Path(__file__).with_name("des-observer-time-width.py"))
width = importlib.util.module_from_spec(spec)
spec.loader.exec_module(width)
FIELDS = {"C1", "C2", "C3", "E1", "E2", "S1", "S2", "X1", "X2", "X3"}
LIFETIME = 111.3
GAMMA_ESCAPE = 40.0
POSITRON = 0.035
MODES = ("pure_decay", "pure_decay_with_tilt", "deposition_fixed",
         "deposition_free_escape", "deposition_free_escape_and_tilt")
PHOT_COLUMNS = ("MJD", "FLUXCALERR", "FIELD", "BAND")


def build_schedule(head, photometry):
    seen = Counter(head["SNID"])
    events, exclusions = [], Counter()
    for row in head:
        if row["FAKE"] != 0 or row["SNTYPE"] != 1 or seen[row["SNID"]] != 1:
            exclusions["event_type_or_duplicate"] += 1
            continue
        z, zerr, peak = map(float, (row["REDSHIFT_HELIO"], row["REDSHIFT_HELIO_ERR"], row["PEAKMJD"]))
        if not (0.1 <= z <= 0.9 and 0 < zerr <= 0.005 and np.isfinite(peak)):
            exclusions["event_metadata"] += 1
            continue
        chart = width.chart_slice(photometry, row["PTROBS_MIN"], row["PTROBS_MAX"])
        times = np.asarray(chart["MJD"], dtype=float) - peak
        errors = np.asarray(chart["FLUXCALERR"], dtype=float)
        finite = (np.isfinite(times) & (times >= 60) & (times <= 220) & np.isfinite(errors) & (errors > 0))
        observed_fields = set(np.char.strip(np.asarray(chart["FIELD"], dtype=str))[finite])
        if len(observed_fields) != 1 or not observed_fields <= FIELDS:
            exclusions["no_unique_recognized_field_in_window"] += 1
            continue
        labels = np.char.replace(np.char.strip(np.asarray(chart["BAND"], dtype=str)), "DES-", "")
        candidates = []
        for band, center in width.BANDS.items():
            select = finite & (labels == band)
            num = int(select.sum())
            if not 3800 <= center / (1 + z) <= 5700 or num < 5:
                continue
            span = float(np.ptp(times[select]))
            if span >= 35:
                candidates.append((-span, -num, band, select))
        if not candidates:
            exclusions["no_band_meets_visit_span_and_wavelength_gate"] += 1
            continue
        neg_span, neg_num, band, select = sorted(candidates, key=lambda x: x[:3])[0]
        order = np.argsort(times[select], kind="stable")
        events.append({"redshift": z, "field": next(iter(observed_fields)), "band": band,
                       "phase": times[select][order], "error": errors[select][order],
                       "visit_count": -neg_num, "span_days": -neg_span})
    return events, dict(exclusions)


def profile(phase, z, beta=1., escape=GAMMA_ESCAPE, tilt=0., deposition=True):
    elapsed = phase / (1 + z) ** beta
    age = 18.0 + elapsed
    q = (escape / age) ** 2
    gamma = np.exp(-q)
    retention = POSITRON - np.expm1(-q) if deposition else np.ones_like(age)
    light = np.exp(-age / LIFETIME) * retention * (age / 100) ** tilt
    age_derivative = -1 / LIFETIME + tilt / age
    if deposition:
        age_derivative = age_derivative - 2 * q * gamma / (age * retention)
    beta_derivative = -light * age_derivative * elapsed * np.log1p(z)
    escape_derivative = light * 2 * q * gamma / retention if deposition else np.zeros_like(age)
    return light, beta_derivative, escape_derivative, light * np.log(age / 100)


def projected_information(score, nuisance):
    basis, singular, _ = np.linalg.svd(nuisance, full_matrices=False)
    keep = singular > 1e-10 * singular[0]
    basis = basis[:, keep]
    residual = score - basis @ (basis.T @ score)
    return float(residual @ residual), int(keep.sum())


def event_information(event, snr=10):
    result = {}
    for deposition, modes in ((False, MODES[:2]), (True, MODES[2:])):
        shape, beta, escape, tilt = profile(event["phase"], event["redshift"], deposition=deposition)
        error = event["error"]
        fixed_amplitude = snr * error[0] / shape[0]
        response = fixed_amplitude * beta / error
        base_columns = [shape / error, 1 / error]
        if deposition:
            additions = [[], [escape], [escape, tilt]]
        else:
            additions = [[], [tilt]]
        for name, additions_to_base in zip(modes, additions, strict=True):
            nuisance = np.column_stack(base_columns + [fixed_amplitude * column / error for column in additions_to_base])
            information, rank = projected_information(response, nuisance)
            result[name] = (information, rank)
    return result


def metrics(events):
    field_counts = Counter(e["field"] for e in events)
    band_counts = Counter(e["band"] for e in events)
    support = len(events) >= 60 and len(field_counts) >= 6 and np.ptp([r["redshift"] for r in events]) >= 0.25
    per_mode = {name: [] for name in MODES}
    for row in events:
        info = event_information(row)
        for name, (amount, rank) in info.items():
            per_mode[name].append((row["field"], amount, rank))
    out = {}
    for name, information in per_mode.items():
        strengths = [entry[1] for entry in information]
        norm = float(np.sqrt(np.sum(strengths)))
        out[name] = {"joint_norm_at_snr_10": norm, "joint_norm_at_snr_5": norm / 2,
                     "median_event_norm_at_snr_10": float(np.median(np.sqrt(strengths))) if strengths else None,
                     "nuisance_rank_counts": dict(sorted(Counter(entry[2] for entry in information).items())),
                     "field_norms_at_snr_10": {field: float(np.sqrt(sum(e[1] for e in information if e[0] == field)))
                                               for field in sorted(field_counts)}}
    full, fixed = (out[k]["joint_norm_at_snr_10"] for k in ("deposition_free_escape_and_tilt", "deposition_fixed"))
    fraction = full / fixed if fixed else None
    return {"events": len(events), "fields": dict(sorted(field_counts.items())), "bands": dict(sorted(band_counts.items())),
            "redshift_range": [min(e["redshift"] for e in events), max(e["redshift"] for e in events)] if events else None,
            "visit_span_observer_days": [min(e["span_days"] for e in events), max(e["span_days"] for e in events)] if events else None,
            "modes": out, "full_to_fixed_deposition_norm_fraction": fraction,
            "gate": {"support": bool(support), "design_viability": bool(full >= 3 and fraction is not None and fraction >= 0.20)
                     if support else None}}


def self_test():
    phase = np.linspace(60, 200, 8)
    z, h = 0.55, 1e-5
    shape, beta, escape, tilt = profile(phase, z)
    np.testing.assert_allclose(beta, (profile(phase, z, beta=1+h)[0] - profile(phase, z, beta=1-h)[0])/(2*h),
                               rtol=1e-8, atol=1e-11)
    np.testing.assert_allclose(escape, (profile(phase, z, escape=40*np.exp(h))[0] -
                                        profile(phase, z, escape=40*np.exp(-h))[0])/(2*h), rtol=1e-8, atol=1e-11)
    assert np.allclose(tilt, shape * np.log((18 + phase / (1 + z)) / 100))
    nuisance = np.column_stack((shape, phase))
    assert projected_information(nuisance @ np.array([4.1, -3.2]), nuisance)[0] < 1e-20
    event = {"phase": phase, "redshift": z, "error": np.ones(8)}
    info = event_information(event)
    for name in MODES:
        assert np.isclose(info[name][0], 4 * event_information(event, snr=5)[name][0])
    assert info["deposition_fixed"][0] > info["deposition_free_escape_and_tilt"][0]
    assert all(column != "FLUXCAL" for column in PHOT_COLUMNS)
    head = np.array([("S", 0, 1, z, 0.001, 59000., 1, 8)], dtype=[
        ("SNID", "U8"), ("FAKE", "i4"), ("SNTYPE", "i4"), ("REDSHIFT_HELIO", "f8"),
        ("REDSHIFT_HELIO_ERR", "f8"), ("PEAKMJD", "f8"), ("PTROBS_MIN", "i4"), ("PTROBS_MAX", "i4")])
    phot = np.zeros(9, dtype=[("MJD", "f8"), ("FLUXCALERR", "f8"), ("FIELD", "U6"), ("BAND", "U6")])
    phot["MJD"] = np.r_[59000 + phase, -777]
    phot["FLUXCALERR"], phot["FIELD"], phot["BAND"] = 1, "C1", "DES-r"
    events, _ = build_schedule(head, phot)
    np.testing.assert_allclose(events[0]["phase"], phase, atol=1e-10)
    assert not metrics(events)["gate"]["support"]
    print("P-0078: derivative, nuisance, signal normalization and flux-blind schedule tests pass")


def score():
    pins = json.loads(PINS.read_text())
    head_path, phot_path = (DATA / f"des-sn5yr-{table}.fits.gz" for table in ("HEAD", "PHOT"))
    for path in (head_path, phot_path):
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != pins[path.name]:
            raise ValueError(f"{path.name}: source digest mismatch")
    with fits.open(head_path, memmap=False) as head, fits.open(phot_path, memmap=False) as phot:
        # Restrict column access before exposing the PHOT view to selection code.
        bounded_phot = np.rec.fromarrays([phot[1].data[name] for name in PHOT_COLUMNS], names=PHOT_COLUMNS)
        events, exclusions = build_schedule(head[1].data, bounded_phot)
    return {"protocol": "P-0078", "source_sha256": pins, "photometry_columns_read": PHOT_COLUMNS,
            "observer_phase_window_days": [60, 220], "exclusions": exclusions, **metrics(events)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "des-cobalt-cadence.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(score(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
