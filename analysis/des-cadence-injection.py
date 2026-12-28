"""Replay the frozen width pipeline on P-0047 synthetic fluxes and observed cadence."""

import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

from astropy.io import fits
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / ".git/asap-session-inputs"
path = Path(__file__).with_name("des-observer-time-width.py")
spec = importlib.util.spec_from_file_location(path.stem, path)
width = importlib.util.module_from_spec(spec)
spec.loader.exec_module(width)
SEEDS = range(47000, 47032)


def build_schedule(head, photometry):
    seen = Counter(head["SNID"])
    schedule = []
    for row in head:
        if row["FAKE"] != 0 or row["SNTYPE"] != 1 or seen[row["SNID"]] != 1:
            continue
        z, zerr, peak = float(row["REDSHIFT_HELIO"]), float(row["REDSHIFT_HELIO_ERR"]), float(row["PEAKMJD"])
        if not (0.1 <= z <= 0.9 and 0 < zerr <= 0.005 and np.isfinite(peak)):
            continue
        chart = width.chart_slice(photometry, row["PTROBS_MIN"], row["PTROBS_MAX"])
        times = chart["MJD"] - peak
        errors = chart["FLUXCALERR"]
        finite = (np.isfinite(times) & (times >= -45) & (times <= 65) & np.isfinite(errors) & (errors > 0))
        fields = {str(field).strip() for field in chart["FIELD"][finite]}
        if len(fields) != 1 or not next(iter(fields)):
            continue
        labels = np.char.replace(np.char.strip(chart["BAND"].astype(str)), "DES-", "")
        bands = []
        for band, center in width.BANDS.items():
            rest = center / (1 + z)
            mask = finite & (labels == band)
            if not 3800 <= rest <= 5700 or not mask.any():
                continue
            bands.append((np.log(rest / 5000), times[mask].copy(), errors[mask].copy()))
        if bands:
            schedule.append((z, next(iter(fields)), bands))
    return schedule


def inject_pair(schedule, rng):
    output = ([], [])
    failures = (Counter(), Counter())
    for z, field, bands in schedule:
        intrinsic = rng.normal(0, 0.12)
        peak = rng.uniform(-2, 2)
        recovered = ([], [])
        for log_rest, times, errors in bands:
            near = np.abs(times) <= 7
            inferred_error = np.median(errors[near] if near.any() else errors)
            amp = inferred_error * np.exp(rng.uniform(np.log(8), np.log(50)))
            shared_noise = errors * rng.normal(size=len(times))
            rest_scale = np.exp(intrinsic + 0.7 * log_rest)
            for exponent in (0, 1):
                factor = rest_scale * (1 + z)**exponent
                synthetic = width.profile(times, 0, amp, peak, 10 * factor, 18 * factor) + shared_noise
                recovered_width, failure = width.fit_width(times, synthetic, errors)
                if failure:
                    failures[exponent][failure] += 1
                else:
                    recovered[exponent].append((log_rest, np.log(recovered_width)))
        for exponent in (0, 1):
            if recovered[exponent]:
                output[exponent].append({"z": z, "field": field, "widths": np.array(recovered[exponent])})
            else:
                failures[exponent]["no_supported_band"] += 1
    return output, failures


def run(head_path, phot_path, manifest):
    hashes = json.loads(manifest.read_text())
    for file in (head_path, phot_path):
        with file.open("rb") as stream:
            if hashes[file.name] != hashlib.file_digest(stream, "sha256").hexdigest():
                raise ValueError(f"{file.name} does not match the pinned digest")
    with fits.open(head_path) as head, fits.open(phot_path) as phot:
        schedule = build_schedule(head[1].data, phot[1].data)
    reports = []
    pairs = []
    for seed in SEEDS:
        simulated, failures = inject_pair(schedule, np.random.default_rng(seed))
        rows = [width.measure(objects, include_jackknife=False) for objects in simulated]
        estimates = [row.get("slope_wavelength_corrected") for row in rows]
        if all(value is not None for value in estimates):
            pairs.append(estimates)
        reports.append({
            "seed": seed,
            "coefficient_estimates_by_input_0_1": estimates,
            "detected_events_by_input_0_1": [row["events"] for row in rows],
            "failure_counts_by_input_0_1": [dict(count) for count in failures],
        })
        if (seed + 1 - SEEDS.start) % 8 == 0:
            print(f"Completed {seed + 1 - SEEDS.start} paired trials", file=sys.stderr, flush=True)
    report = {"protocol": "P-0047", "scheduled_events": len(schedule), "source_hashes": hashes,
              "selected_real_flux_values_read": False, "supported_pairs": len(pairs), "pairs": reports}
    if pairs:
        estimates = np.asarray(pairs)
        medians = np.median(estimates, axis=0)
        median_difference = float(np.median(np.diff(estimates, axis=1)))
        report.update({
            "median_estimates_by_input_0_1": medians.tolist(),
            "quartiles_by_input_0_1": np.quantile(estimates, (0.25, 0.75), axis=0).T.tolist(),
            "median_paired_difference": median_difference,
            "gate_met": bool(len(pairs) >= 28 and np.all(abs(medians - [0, 1]) < 0.15)
                             and 0.8 <= median_difference <= 1.2),
        })
    return report


def self_test():
    times = np.arange(-35., 54., 3.)
    schedule = [(0.5, "test", [(0.0, times, np.full(len(times), 0.01))])]
    a, f = inject_pair(schedule, np.random.default_rng(47000))
    b, g = inject_pair(schedule, np.random.default_rng(47000))
    assert f == g
    assert all(len(left) == len(right) for left, right in zip(a, b))
    assert np.array_equal(a[0][0]["widths"], b[0][0]["widths"])
    assert not np.array_equal(a[0][0]["widths"], a[1][0]["widths"])
    assert a[1][0]["widths"][0, 1] > a[0][0]["widths"][0, 1]
    return {"synthetic_checks": 5, "real_inputs_opened": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--head", type=Path, default=INPUT / "des-sn5yr-HEAD.fits.gz")
    parser.add_argument("--phot", type=Path, default=INPUT / "des-sn5yr-PHOT.fits.gz")
    parser.add_argument("--manifest", type=Path, default=ROOT / "research/des-sn5yr-width-input-hashes.json")
    args = parser.parse_args()
    print(json.dumps(self_test() if args.self_test else run(args.head, args.phot, args.manifest), indent=2, allow_nan=False))
