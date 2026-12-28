"""P-0120 affine field transfer of predictions made with masked spectral lines."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-masked-line-calibration-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
SLOPES = np.arange(41) * .05


def helper(filename):
    spec = importlib.util.spec_from_file_location(filename.removesuffix(".py"), ROOT / "analysis" / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fit_donor(measured, predicted):
    differences = measured[:, None] - predicted[:, None] * SLOPES
    offsets = np.median(differences, axis=0)
    losses = np.abs(differences - offsets).mean(axis=0)
    index = int(np.argmin(losses))
    return float(offsets[index]), float(SLOPES[index])


def assess(name, cells, reference, rng):
    reports, gains = [], []
    expected = {(m["field"], m["redshift_bin"]): m for m in reference}
    for (field, zbin), rows in sorted(cells.items()):
        other_field = "GS" if field == "GN" else "GN"
        donor = np.asarray(cells[other_field, zbin])
        sample = np.asarray(rows)
        report = {"field": field, "redshift_bin": zbin, "targets": len(sample), "donor_rows": len(donor),
                  "support_met": len(sample) >= 20 and len(donor) >= 20}
        reports.append(report)
        if not report["support_met"]:
            continue
        observed, predicted = sample[:, :2].T
        a, b = fit_donor(donor[:, 0], donor[:, 1])
        constant = float(np.median(donor[:, 0]))
        calibrated = np.maximum(0, a + b * predicted)
        error_raw = np.abs(observed - predicted)
        error_constant = np.abs(observed - constant)
        error_calibrated = np.abs(observed - calibrated)
        old = expected[field, zbin]
        if name == "oxygen":
            old_values = [old["model_mae_in_hbeta_units"], old["donor_mae_in_hbeta_units"]]
        else:
            old_values = [old["models"]["profile"]["mae_in_hbeta_units"],
                          old["models"]["opposite_field"]["mae_in_hbeta_units"]]
        if old["rows"] != len(sample) or not np.allclose(old_values, [error_raw.mean(), error_constant.mean()],
                                                        atol=1e-10, rtol=0):
            raise ValueError(f"{name} masked-line scores or support changed")
        improvement = error_constant - error_calibrated
        sampled = rng.integers(0, len(sample), size=(20_000, len(sample)))
        gains.append(float(np.mean(improvement)))
        rho = spearmanr(observed, predicted).statistic if np.ptp(predicted) > 0 and np.ptp(observed) > 0 else None
        report.update({"calibration_intercept": a, "calibration_nonnegative_slope": b, "donor_median": constant,
                       "heldout_rank_correlation": None if rho is None else float(rho),
                       "original_model_mae": float(np.mean(error_raw)),
                       "opposite_field_median_mae": float(np.mean(error_constant)),
                       "affine_corrected_model_mae": float(np.mean(error_calibrated)),
                       "gain_over_opposite_field_median": gains[-1],
                       "gain_over_raw_model": float(np.mean(error_raw - error_calibrated)),
                       "bootstrap_gain_over_median_95": np.quantile(improvement[sampled].mean(axis=1),
                                                                    [.025, .975]).tolist()})
    return {"cells": reports, "common_support": len(gains) == 4,
            "equal_cell_gain_over_baseline": float(np.mean(gains)) if len(gains) == 4 else None,
            "cells_improved": int(sum(gain > 0 for gain in gains)),
            "tracer_gate_passes": bool(len(gains) == 4 and np.mean(gains) >= .05 and
                                       sum(gain > 0 for gain in gains) >= 3)}


def run(pins):
    oxygen = helper("jades-masked-line-closure.py")
    sulfur = helper("jades-masked-sulfur-closure.py")
    prior = oxygen.prior
    jades = prior.load_helper("jades-oxygen-line-support.py")
    op = prior.load_helper("nebular-oxygen-observation-operator.py")
    grid = op.read_native_grid(op.GRID_PATH)
    candidate = op.candidate_models(op.build_training_fit_grid(grid))
    m = candidate["log_flux"]
    models = 10 ** (m - m[:, :1])
    rows, _ = oxygen.read_tables(DATA / prior.FITS_FILE, jades)
    names = tuple(column.removesuffix("_flux_err") for column in prior.FLUX_ERROR_COLUMNS)
    spectra = {
        "oxygen": (oxygen.collect(rows, models, jades.APERTURES[0], names, jades.FIELDS), "jades-masked-line-closure"),
        "sulfur": (sulfur.collect(rows, models, jades), "jades-masked-sulfur-closure"),
    }
    rng = np.random.Generator(np.random.PCG64(12037))
    results = {name: assess(name, data, json.loads((ROOT / "results" / (source + ".json")).read_text())["result"]["cells"], rng)
               for name, (data, source) in spectra.items()}
    return {"protocol": "P-0120", "status": "scored", "pins": pins, "same_observations_as_prior": True,
            "results": results, "joint_gate_passes": all(v["tracer_gate_passes"] for v in results.values())}


def self_test():
    x = np.arange(9.)
    a, b = fit_donor(.5 + .4 * x, x)
    assert np.isclose(a, .5) and np.isclose(b, .4)
    a, b = fit_donor(8 - x, x)
    assert b == 0
    assert np.array_equal(np.maximum(0, np.array([-1., 2.])), [0., 2.])
    return 3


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
