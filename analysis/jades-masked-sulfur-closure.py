"""P-0119 hold out both observed red sulfur components."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-masked-sulfur-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
spec = importlib.util.spec_from_file_location("p0119_oxygen", ROOT / "analysis/jades-masked-line-closure.py")
oxygen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(oxygen)
USED = np.arange(5)
SULFUR = np.array([5, 6])


def predict(flux, error, models):
    model = models[:, USED] / error[USED]
    target = flux[USED] / error[USED]
    norm2 = np.sum(model ** 2, axis=1)
    dot = np.maximum(0, model @ target)
    best = int(np.argmax(dot ** 2 / norm2))
    return float(dot[best] / norm2[best] * models[best, SULFUR].sum())


def collect(rows, models, jades):
    cells = {(field, zbin): [] for field in jades.FIELDS for zbin in ("low", "middle")}
    names = tuple(column.removesuffix("_flux_err") for column in oxygen.prior.FLUX_ERROR_COLUMNS)
    for row in rows:
        cell = row["field"], row["bin"]
        if cell not in cells:
            continue
        band = row["apertures"][jades.APERTURES[0]]
        flux = np.array([band[name]["flux"] for name in names])
        error = np.array([band[name]["error"] for name in names])
        if oxygen.available(flux, error) is None:
            continue
        if not np.all(np.isfinite(flux[SULFUR]) & np.isfinite(error[SULFUR]) & (error[SULFUR] > 0)):
            continue
        scale = flux[0]
        cells[cell].append((flux[SULFUR].sum() / scale, predict(flux, error, models) / scale,
                            np.linalg.norm(error[SULFUR]) / scale, scale / error[0],
                            int(np.count_nonzero(flux[SULFUR] < 0))))
    return cells


def assess(cells):
    rng = np.random.Generator(np.random.PCG64(11901))
    reports = []
    gains = []
    for (field, zbin), rows in sorted(cells.items()):
        other = "GS" if field == "GN" else "GN"
        donor = cells[(other, zbin)]
        cell = {"field": field, "redshift_bin": zbin, "rows": len(rows), "donor_rows": len(donor),
                "support_met": len(rows) >= 20 and len(donor) >= 20}
        reports.append(cell)
        if not cell["support_met"]:
            continue
        value, simulated, error, snr, negative = np.asarray(rows).T
        other_median = float(np.median(np.asarray(donor)[:, 0]))
        differences = {"profile": simulated - value, "opposite_field": other_median - value}
        outcome = {}
        for label, difference in differences.items():
            absolute = np.abs(difference)
            lo, hi = np.quantile(absolute, [.025, .975])
            outcome[label] = {"mae_in_hbeta_units": float(np.mean(absolute)),
                              "signed_median_in_hbeta_units": float(np.median(difference)),
                              "absolute_residual_trimmed_central_95_mean": float(
                                  np.mean(absolute[(absolute >= lo) & (absolute <= hi)])),
                              "median_absolute_residual_in_sulfur_error_units": float(np.median(absolute / error))}
        gain = np.abs(differences["opposite_field"]) - np.abs(differences["profile"])
        gains.append(float(np.mean(gain)))
        boot = rng.integers(0, len(rows), size=(20_000, len(rows)))
        cell.update({"observed_ratio_median_and_p95": np.quantile(value, [.5, .95]).tolist(),
                     "negative_component_count": int(np.sum(negative)), "median_hbeta_snr": float(np.median(snr)),
                     "models": outcome, "mae_gain_of_profile": gains[-1],
                     "bootstrap_95_mae_gain": np.quantile(gain[boot].mean(axis=1), [.025, .975]).tolist()})
    return {"cells": reports, "common_support": len(gains) == 4,
            "equal_cell_mean_mae_gain": float(np.mean(gains)) if len(gains) == 4 else None,
            "cells_improved": int(sum(gain > 0 for gain in gains)),
            "registered_gate_met": bool(len(gains) == 4 and np.mean(gains) > .10 and
                                        sum(gain > 0 for gain in gains) >= 3)}


def run(pins):
    jades = oxygen.prior.load_helper("jades-oxygen-line-support.py")
    operator = oxygen.prior.load_helper("nebular-oxygen-observation-operator.py")
    grid = operator.read_native_grid(operator.GRID_PATH)
    candidates = operator.candidate_models(operator.build_training_fit_grid(grid))
    m = candidates["log_flux"]
    models = np.power(10, m - m[:, :1])
    rows, audit = oxygen.read_tables(DATA / oxygen.prior.FITS_FILE, jades)
    cells = collect(rows, models, jades)
    return {"protocol": "P-0119", "status": "scored", "pins": pins, "observed_flux_read": True,
            "two_sulfur_components_excluded_from_fit": True, "metadata_exclusions": audit,
            "result": assess(cells)}


def self_test():
    models = np.array([[1., 1., 1., 1., 1., 1., 1.], [1., 2., 3., 4., 5., 6., 7.]])
    flux = np.array([2., 4., 6., 8., 10., -12., 14.])
    assert abs(predict(flux, np.ones(7), models) - 26) < 1e-12
    flux[SULFUR] = [-10_000, 10_000]
    assert abs(predict(flux, np.ones(7), models) - 26) < 1e-12
    cell = assess({(f, b): [(v, v, .1, 6, 1)] * 21 for f, v in (("GN", 1.), ("GS", 2.))
                   for b in ("low", "middle")})
    assert cell["registered_gate_met"] and cell["equal_cell_mean_mae_gain"] == 1
    assert all(row["negative_component_count"] == 21 for row in cell["cells"])
    return 4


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
    result = run(pins)
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
