"""P-0108 fixed observer bands and near-fixed rest wavelength."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

from astropy.io import fits
import numpy as np
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/des-shape-band-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
spec = importlib.util.spec_from_file_location("p0108_width", ROOT / "analysis/des-observer-time-width.py")
width = importlib.util.module_from_spec(spec)
spec.loader.exec_module(width)


def observer_band(log_rest, z):
    observed = 5000 * np.exp(log_rest) * (1 + z)
    band = min(width.BANDS, key=lambda x: abs(width.BANDS[x] - observed))
    if abs(width.BANDS[band] - observed) > .1:
        raise ValueError("observer band inconsistent with stored rest wavelength")
    return band


def nearest_points(points):
    suitable = [point for point in points if np.log(.9) - 1e-14 <= point[0] <= np.log(1.1) + 1e-14]
    return [min(suitable, key=lambda point: (abs(point[0]), point[0]))] if suitable else []


def fit_fixed_groups(rows, corrected):
    groups = {}
    counts = Counter(row["event"] for row in rows)
    for row in rows:
        groups.setdefault(row["group"], []).append(row)
    num, den = 0., 0.
    for group in groups.values():
        z = np.array([row["log1pz"] for row in group])
        y = np.array([row["adjusted" if corrected else "raw"] for row in group])
        w = np.array([1 / counts[row["event"]] for row in group])
        z -= np.average(z, weights=w)
        y -= np.average(y, weights=w)
        num += (w * y) @ z
        den += (w * z) @ z
    if den <= 0:
        raise ValueError("no within-cell redshift variation")
    return float(num / den)


def subset_design(events, mode):
    corrected, training, lambdas = width.corrected_event_widths(events)
    if corrected is None or min(training.values(), default=0) < 30:
        return {"support_met": False, "training_counts": training}
    points = {}
    for i, event in enumerate(events):
        selected = nearest_points(event["widths"]) if mode == "near_rest_wavelength" else event["widths"]
        field, z = event["field"], event["z"]
        for wave, shape in selected:
            group = field if mode == "near_rest_wavelength" else (field, observer_band(wave, z))
            points.setdefault(group, []).append({
                "event": i, "group": group, "log1pz": np.log1p(z), "redshift": z,
                "raw": shape, "adjusted": shape - lambdas[field] * wave,
            })
    if mode == "observer_band_fixed_effects":
        points = {key: values for key, values in points.items() if len(values) >= 4}
    rows = [row for cell in points.values() for row in cell]
    kept_events = {row["event"] for row in rows}
    kept_fields = {events[i]["field"] for i in kept_events}
    cells = {str(key): {"fit_rows": len(values), "log1pz_span": float(np.ptp([row["log1pz"] for row in values]))}
             for key, values in points.items()}
    spans = [cell["log1pz_span"] for cell in cells.values()]
    zspan = float(np.ptp([row["redshift"] for row in rows])) if rows else 0
    support = len(kept_events) >= 60 and len(kept_fields) >= 6 and zspan >= .25
    if mode == "observer_band_fixed_effects":
        support = support and len(cells) >= 12 and float(np.median(spans)) >= .06
    return {"support_met": support, "events": len(kept_events), "fields": len(kept_fields),
            "band_rows": len(rows), "redshift_span": zspan, "training_counts": training, "cells": cells,
            **({"corrected": fit_fixed_groups(rows, True), "uncorrected": fit_fixed_groups(rows, False)}
               if support else {})}


def compare(events, mode):
    main = subset_design(events, mode)
    if not main["support_met"]:
        return main
    fields = sorted({event["field"] for event in events})
    jackknife = {}
    for omit in fields:
        report = subset_design([event for event in events if event["field"] != omit], mode)
        jackknife[omit] = report.get("corrected")
    if any(value is None for value in jackknife.values()):
        return {**main, "jackknife": jackknife, "interval_supported": False}
    values = np.asarray(list(jackknife.values()))
    se = np.sqrt((len(values) - 1) * np.mean((values - values.mean()) ** 2))
    t_pad = student_t.ppf(.975, len(values) - 1) * se
    lower, upper = [float(main["corrected"] + sign * t_pad) for sign in (-1, 1)]
    return {**main, "jackknife": jackknife, "interval_supported": True, "jackknife_95": [lower, upper],
            "negative_shape_trend_passes": main["corrected"] <= -.20 and upper < 0}


def self_test():
    assert observer_band(np.log(6420 / 1.4 / 5000), .4) == "r"
    points = [(np.log(.8), 0), (np.log(1.02), 1), (-np.log(1.02), 2)]
    assert nearest_points(points) == [points[2]]
    assert nearest_points([points[0]]) == []
    rows = [{"event": i, "group": group, "log1pz": z, "raw": 10 * group + 3 * z, "adjusted": 2 * z}
            for group in (0, 1) for i, z in enumerate([.1, .2, .4])]
    assert abs(fit_fixed_groups(rows, False) - 3) < 1e-12
    assert abs(fit_fixed_groups(rows, True) - 2) < 1e-12
    rows.extend([row.copy() for row in rows if row["event"] == 2])
    assert abs(fit_fixed_groups(rows, True) - 2) < 1e-12
    assert abs((np.log(22 * 5) - np.log(10 * 5)) - (np.log(22) - np.log(10))) < 1e-14
    return 7


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    checks = self_test()
    if not args.score:
        print(f"{checks} synthetic assertions passed")
        return
    start = perf_counter()
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    with fits.open(DATA / "des-sn5yr-HEAD.fits.gz") as head, fits.open(DATA / "des-sn5yr-PHOT.fits.gz") as phot:
        events, counts = width.prepare(head[1].data, phot[1].data, components=True)
    for item in events:
        wave, rise, fall = item["widths"].T
        item["widths"] = np.column_stack((wave, fall - rise))
    design = {mode: compare(events, mode) for mode in ("near_rest_wavelength", "observer_band_fixed_effects")}
    result = {"protocol": "P-0108", "pins": pins, "exclusions": counts, "same_data_as_p0107": True,
              "designs": design, "both_robustness_gates_pass": all(
                  report.get("negative_shape_trend_passes", False) for report in design.values()),
              "synthetic_assertions": checks, "runtime_seconds": perf_counter() - start}
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
