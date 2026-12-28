"""P-0046 observer-frame width and held-field wavelength control for DES."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from astropy.io import fits
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t as student_t


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / ".git/asap-session-inputs"
BANDS = {"g": 4730, "r": 6420, "i": 7840, "z": 9260}


def chart_slice(photometry, first, last):
    if not 1 <= first <= last < len(photometry):
        raise ValueError("Invalid one-based inclusive photometry pointers")
    if photometry["MJD"][last] != -777:
        raise ValueError("Missing terminator at the end of the included event")
    bounded = photometry[first - 1:last]
    if np.any(bounded["MJD"] == -777):
        raise ValueError("A photometry pointer range crosses an event terminator")
    return bounded


def profile(times, baseline, amplitude, peak, rising, falling):
    offset = times - peak
    width = np.where(offset < 0, rising, falling)
    return baseline + amplitude * np.exp(-0.5 * (offset / width)**2)


def fit_width(times, flux, error, *, components=False):
    if len(times) < 7 or np.max(flux / error, initial=0) < 10:
        return None, "low_observed_support"
    maximum = float(np.max(flux))
    minimum = float(np.median(flux))
    y = flux / maximum
    sd = error / maximum
    peak_guess = np.clip(times[np.argmax(flux)], -11.9, 11.9)
    fit = least_squares(
        lambda values: (profile(times, *values) - y) / sd,
        [minimum / maximum, max(1e-6, 1 - minimum / maximum), peak_guess, 12, 21],
        bounds=([-np.inf, 0, -12, 2, 2], [np.inf, np.inf, 12, 45, 45]),
        loss="soft_l1",
    )
    if not fit.success or np.any(fit.active_mask):
        return None, "invalid_fit_or_bound"
    _, _, peak, rising, falling = fit.x
    relative = times - peak
    if np.count_nonzero(relative < 0) < 3 or np.count_nonzero(relative > 0) < 3 or min(abs(relative)) > 5:
        return None, "insufficient_peak_bracketing"
    if components:
        return (float(rising), float(falling)), None
    return float(np.sqrt(rising * falling)), None


def prepare(head, photometry, *, components=False):
    common = Counter(row["SNID"] for row in head)
    exclusions = Counter()
    events = []
    for row in head:
        z, zerr = float(row["REDSHIFT_HELIO"]), float(row["REDSHIFT_HELIO_ERR"])
        if row["FAKE"] != 0 or row["SNTYPE"] != 1 or common[row["SNID"]] != 1:
            exclusions["event_type_or_duplicate"] += 1
            continue
        if not (0.1 <= z <= 0.9 and 0 < zerr <= 0.005 and np.isfinite(row["PEAKMJD"])):
            exclusions["redshift_or_peak_metadata"] += 1
            continue
        chart = chart_slice(photometry, row["PTROBS_MIN"], row["PTROBS_MAX"])
        times = chart["MJD"] - row["PEAKMJD"]
        finite = (np.isfinite(times) & (times >= -45) & (times <= 65) & np.isfinite(chart["FLUXCAL"])
                  & np.isfinite(chart["FLUXCALERR"]) & (chart["FLUXCALERR"] > 0))
        fields = {str(field).strip() for field in chart["FIELD"][finite]}
        if len(fields) != 1 or not next(iter(fields)):
            exclusions["event_multiple_or_empty_fields"] += 1
            continue
        widths = []
        for band, center in BANDS.items():
            rest = center / (1 + z)
            if not 3800 <= rest <= 5700:
                exclusions["band_outside_rest_window"] += 1
                continue
            band_labels = np.char.replace(np.char.strip(chart["BAND"].astype(str)), "DES-", "")
            selected = finite & (band_labels == band)
            width, failure = fit_width(
                times[selected], chart["FLUXCAL"][selected], chart["FLUXCALERR"][selected],
                components=components,
            )
            if failure:
                exclusions[f"band_{failure}"] += 1
            else:
                log_wavelength = np.log(rest / 5000)
                if components:
                    rise, fall = width
                    widths.append((log_wavelength, np.log(rise), np.log(fall)))
                else:
                    widths.append((log_wavelength, np.log(width)))
        if widths:
            events.append({"z": z, "field": next(iter(fields)), "widths": np.array(widths)})
        else:
            exclusions["event_no_supported_bands"] += 1
    return events, dict(exclusions)


def corrected_event_widths(events):
    fields = sorted({event["field"] for event in events})
    slopes = {}
    counts = {}
    for field in fields:
        training = [event["widths"] for event in events if event["field"] != field and len(event["widths"]) >= 2]
        counts[field] = len(training)
        numerator, denominator = 0.0, 0.0
        for points in training:
            x, y = (points - points.mean(axis=0)).T
            numerator += float(np.mean(x * y))
            denominator += float(np.mean(x * x))
        if denominator <= 0 or len(training) < 30:
            return None, counts, slopes
        slopes[field] = numerator / denominator
    corrected = [float(np.mean(event["widths"][:, 1] - slopes[event["field"]] * event["widths"][:, 0]))
                 for event in events]
    return corrected, counts, slopes


def redshift_slope(events, corrected):
    z_per_field = {}
    for event, y in zip(events, corrected):
        z_per_field.setdefault(event["field"], []).append((np.log1p(event["z"]), y))
    numerator, denominator = 0.0, 0.0
    for values in z_per_field.values():
        pairs = np.asarray(values)
        x, y = (pairs - pairs.mean(axis=0)).T
        numerator += float(x @ y)
        denominator += float(x @ x)
    if denominator <= 0:
        raise ValueError("No within-field redshift variation after selection")
    return numerator / denominator


def measure(events, include_jackknife=True):
    fields = Counter(event["field"] for event in events)
    redshifts = [event["z"] for event in events]
    corrected, training_counts, slopes = corrected_event_widths(events)
    support = (len(events) >= 60 and len(fields) >= 6 and
               max(redshifts, default=0) - min(redshifts, default=0) >= 0.25 and corrected is not None)
    result = {"events": len(events), "field_counts": dict(fields), "training_multiband_events_by_held_field": training_counts,
              "field_wavelength_slopes": slopes, "support_met": support}
    if not support:
        return result
    result["observed_redshift_range"] = [min(redshifts), max(redshifts)]
    result["slope_raw"] = redshift_slope(events, [event["widths"][:, 1].mean() for event in events])
    slope = redshift_slope(events, corrected)
    if not include_jackknife:
        return result | {"slope_wavelength_corrected": slope}
    loo = {}
    for field in fields:
        subset = [event for event in events if event["field"] != field]
        values, _, _ = corrected_event_widths(subset)
        if values is None:
            return result | {"slope_wavelength_corrected": slope, "jackknife_blocked": field}
        loo[field] = redshift_slope(subset, values)
    all_loo = np.asarray(list(loo.values()))
    se = float(np.sqrt((len(loo) - 1) * np.mean((all_loo - all_loo.mean()) ** 2)))
    pad = float(student_t.ppf(0.975, df=len(loo) - 1) * se)
    interval = [slope - pad, slope + pad]
    return result | {"slope_wavelength_corrected": slope, "recalibrated_leave_one_field_out": loo,
                     "jackknife_95_interval": interval, "positive_width_trend": interval[0] > 0,
                     "interval_contains_one": interval[0] <= 1 <= interval[1]}


def run(head_path, phot_path, manifest_path):
    expected = json.loads(manifest_path.read_text(encoding="utf-8"))
    hashes = {}
    for path in (head_path, phot_path):
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if expected.get(path.name) != digest:
            raise ValueError(f"{path.name} did not match the pinned digest")
        hashes[path.name] = digest
    with fits.open(head_path) as head, fits.open(phot_path) as phot:
        events, counts = prepare(head[1].data, phot[1].data)
    return {"protocol": "P-0046", "source_hashes": hashes, "exclusions": counts, "result": measure(events)}


def self_test():
    chart = np.array([(1.,), (2.,), (-777.,), (3.,), (4.,), (-777.,)], dtype=[("MJD", "f8")])
    assert chart_slice(chart, 4, 5)["MJD"].tolist() == [3, 4]
    times = np.arange(-35., 54., 3.)
    flux = profile(times, 0.5, 50, 1.25, 10, 22)
    width, issue = fit_width(times, flux, np.full(len(times), 1.0))
    assert issue is None and abs(width - np.sqrt(220)) < 1e-6
    for b in (0, 1):
        events = []
        for group in range(6):
            for n in range(16):
                z = 0.11 + 0.024 * n + 0.004 * group
                wavelengths = np.array([4730, 6420]) / (1 + z)
                u = np.log(wavelengths / 5000)
                log_width = 2.8 + group * 0.005 + b * np.log1p(z) + 0.7 * u
                events.append({"z": z, "field": f"test-{group}", "widths": np.column_stack((u, log_width))})
        report = measure(events)
        assert report["support_met"] and abs(report["slope_wavelength_corrected"] - b) < 1e-12
    return {"synthetic_checks": 4, "real_photometry_opened": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--head", type=Path, default=INPUT / "des-sn5yr-HEAD.fits.gz")
    parser.add_argument("--phot", type=Path, default=INPUT / "des-sn5yr-PHOT.fits.gz")
    parser.add_argument("--manifest", type=Path, default=ROOT / "research/des-sn5yr-width-input-hashes.json")
    args = parser.parse_args()
    print(json.dumps(self_test() if args.self_test else run(args.head, args.phot, args.manifest), indent=2, allow_nan=False))
