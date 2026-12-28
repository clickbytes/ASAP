"""P-0118 predict one actually observed JADES line with its value masked."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

from astropy.io import fits
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-masked-line-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
spec = importlib.util.spec_from_file_location("p0118_signed", ROOT / "analysis/jades-shaped-photoionization.py")
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)
MASKED = 4
REQUIRED = np.array([0, 1, 2, 3])
OPTIONAL = (5, 6)
MINIMUM = 20


def read_tables(path, jades):
    jades.schema_only(path)
    tables = {}
    with fits.open(path, mode="readonly", memmap=True) as hdus:
        for ext, columns in jades.expected_columns().items():
            data = hdus[ext].data
            weak = tuple(jades.WEAK_LINES)
            tables[ext] = {
                name: (np.full(len(data), np.nan) if name.endswith(("_flux", "_flux_err")) and
                      (ext != jades.APERTURES[0] or name.startswith(weak)) else data[name])
                for name in columns
            }
        rows, audit = jades.assemble_eligible_rows(tables)
    return rows, audit


def available(values, errors):
    valid = np.isfinite(values) & np.isfinite(errors) & (errors > 0)
    if not valid[MASKED] or not np.all(valid[REQUIRED] & (values[REQUIRED] >= 5 * errors[REQUIRED])):
        return None
    return np.array([*REQUIRED, *(i for i in OPTIONAL if valid[i])])


def predict(values, errors, models, used):
    if MASKED in used:
        raise ValueError("the held-out line entered the fit")
    reduced = models[:, used] / errors[used]
    target = values[used] / errors[used]
    norm2 = np.sum(reduced ** 2, axis=1)
    dot = np.maximum(0, reduced @ target)
    best = int(np.argmax(dot ** 2 / norm2))
    scaled = dot[best] / norm2[best]
    return float(scaled * models[best, MASKED])


def collect(rows, models, aperture, names, fields):
    cells = {(field, zbin): [] for field in fields for zbin in ("low", "middle")}
    for row in rows:
        key = row["field"], row["bin"]
        if key not in cells:
            continue
        band = row["apertures"][aperture]
        flux = np.array([band[name]["flux"] for name in names])
        error = np.array([band[name]["error"] for name in names])
        used = available(flux, error)
        if used is None:
            continue
        prediction = predict(flux, error, models, used)
        scale = flux[0]
        cells[key].append((flux[MASKED] / scale, prediction / scale,
                           error[MASKED] / scale, scale / error[0], len(used) - 4))
    return cells


def assess(cells, rng):
    reports = []
    means = []
    for (field, zbin), rows in sorted(cells.items()):
        other_field = "GS" if field == "GN" else "GN"
        donor = cells[(other_field, zbin)]
        cell = {"field": field, "redshift_bin": zbin, "rows": len(rows), "opposite_field_donor_rows": len(donor),
                "support_met": len(rows) >= MINIMUM and len(donor) >= MINIMUM}
        reports.append(cell)
        if not cell["support_met"]:
            continue
        value, predicted, error, snr, optional = np.asarray(rows).T
        reference = float(np.median(np.asarray(donor)[:, 0]))
        model_error = predicted - value
        median_error = reference - value
        gains = np.abs(median_error) - np.abs(model_error)
        chosen = rng.integers(0, len(rows), size=(20_000, len(rows)))
        mae_gain = float(np.mean(gains))
        means.append(mae_gain)
        cell.update({
            "donor_median_oii_over_hbeta": reference,
            "model_mae_in_hbeta_units": float(np.mean(np.abs(model_error))),
            "donor_mae_in_hbeta_units": float(np.mean(np.abs(median_error))),
            "model_median_signed_error_hbeta_units": float(np.median(model_error)),
            "donor_median_signed_error_hbeta_units": float(np.median(median_error)),
            "model_median_absolute_error_per_reported_oii_error": float(np.median(np.abs(model_error / error))),
            "donor_median_absolute_error_per_reported_oii_error": float(np.median(np.abs(median_error / error))),
            "mae_gain_of_model": mae_gain,
            "bootstrap_95_gain_in_hbeta_units": np.quantile(gains[chosen].mean(axis=1), [.025, .975]).tolist(),
            "median_hbeta_snr": float(np.median(snr)),
            "heldout_negative_flux_rows": int(np.count_nonzero(value < 0)),
            "optional_lines_per_target_counts": np.bincount(optional.astype(int), minlength=3).tolist(),
        })
    support = len(means) == 4
    return {"cells": reports, "common_support": support,
            "equal_cell_mean_mae_gain": float(np.mean(means)) if support else None,
            "cells_improved": int(sum(gain > 0 for gain in means)),
            "registered_gate_met": bool(support and np.mean(means) > .10 and sum(gain > 0 for gain in means) >= 3)}


def run(pins):
    jades = prior.load_helper("jades-oxygen-line-support.py")
    operator = prior.load_helper("nebular-oxygen-observation-operator.py")
    grid = operator.read_native_grid(operator.GRID_PATH)
    candidates = operator.candidate_models(operator.build_training_fit_grid(grid))
    m = candidates["log_flux"]
    models = np.power(10, m - m[:, :1])
    rows, audit = read_tables(DATA / prior.FITS_FILE, jades)
    names = tuple(column.removesuffix("_flux_err") for column in prior.FLUX_ERROR_COLUMNS)
    cells = collect(rows, models, jades.APERTURES[0], names, jades.FIELDS)
    results = assess(cells, np.random.Generator(np.random.PCG64(11801)))
    return {"protocol": "P-0118", "status": "scored", "pins": pins, "observed_flux_read": True,
            "metadata_exclusions": audit, "masked_line_in_fit": False, "result": results}


def self_test():
    models = np.array([[1., 1., 1., 1., 1., 1.], [1., 2., 3., 4., 5., 6.]])
    values = np.array([2., 4., 6., 8., -81., 12., np.nan])
    errors = np.full(7, .1)
    used = available(values, errors)
    assert np.array_equal(used, [0, 1, 2, 3, 5])
    assert abs(predict(values, errors, models, used) - 10) < 1e-12
    values[4] = 900
    assert abs(predict(values, errors, models, used) - 10) < 1e-12
    values[2] = .2
    assert available(values, errors) is None
    cell = assess({(f, b): [(v, v, .1, 6, 1)] * 21 for f, v in (("GN", 1.), ("GS", 2.))
                   for b in ("low", "middle")}, np.random.default_rng(1))
    assert cell["registered_gate_met"] and cell["equal_cell_mean_mae_gain"] == 1
    return 5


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
