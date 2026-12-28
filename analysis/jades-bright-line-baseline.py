"""P-0121 compares JADES masked-line closure with a bright-line ratio."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-bright-line-baseline-input-hashes.json"
spec = importlib.util.spec_from_file_location("p0120", ROOT / "analysis/jades-masked-line-calibration.py")
calibration = importlib.util.module_from_spec(spec)
spec.loader.exec_module(calibration)


def bright_ratio(flux):
    return flux[2] / flux[0]


def predict_empirical(target, donor_ratio, query):
    q25, median, q75 = np.quantile(donor_ratio, [.25, .5, .75])
    iqr = q75 - q25
    if iqr == 0:
        return np.full(len(query), max(0, np.median(target)))
    intercept, slope = calibration.fit_donor(target, (donor_ratio - median) / iqr)
    return np.maximum(0, intercept + slope * (query - median) / iqr)


def collect(rows, models, jades, oxygen, sulfur):
    shape = {(f, b): [] for f in jades.FIELDS for b in ("low", "middle")}
    tracers = {name: {cell: [] for cell in shape} for name in ("oxygen", "sulfur")}
    names = [name.removesuffix("_flux_err") for name in oxygen.prior.FLUX_ERROR_COLUMNS]
    for row in rows:
        cell = row["field"], row["bin"]
        if cell not in shape:
            continue
        band = row["apertures"][jades.APERTURES[0]]
        flux = np.array([band[name]["flux"] for name in names])
        error = np.array([band[name]["error"] for name in names])
        used = oxygen.available(flux, error)
        if used is None:
            continue
        ratio = bright_ratio(flux)
        masked = oxygen.MASKED
        tracers["oxygen"][cell].append(
            (flux[masked] / flux[0], oxygen.predict(flux, error, models, used) / flux[0], ratio))
        red = sulfur.SULFUR
        if np.all(np.isfinite(flux[red]) & np.isfinite(error[red]) & (error[red] > 0)):
            tracers["sulfur"][cell].append(
                (flux[red].sum() / flux[0], sulfur.predict(flux, error, models) / flux[0], ratio))
    return tracers


def assess(cells, reference, rng):
    reports = []
    expected_cells = {(r["field"], r["redshift_bin"]): r for r in reference}
    for (field, zbin), rows in sorted(cells.items()):
        donor = "GS" if field == "GN" else "GN"
        target, model, ratio = np.asarray(rows).T
        donor_target, donor_model, donor_ratio = np.asarray(cells[donor, zbin]).T
        intercept, slope = calibration.fit_donor(donor_target, donor_model)
        physical_loss = np.abs(target - np.maximum(0, intercept + slope * model))
        median_loss = np.abs(target - np.median(donor_target))
        old = expected_cells[field, zbin]
        if (len(rows) != old["targets"] or len(donor_target) != old["donor_rows"]
                or not np.allclose([physical_loss.mean(), median_loss.mean()],
                                   [old["affine_corrected_model_mae"], old["opposite_field_median_mae"]],
                                   atol=1e-10, rtol=0)):
            raise ValueError(f"{field} {zbin} replay differs from P-0120")
        empirical_loss = np.abs(target - predict_empirical(donor_target, donor_ratio, ratio))
        improvement = empirical_loss - physical_loss
        boot = rng.integers(0, len(rows), size=(20_000, len(rows)))
        reports.append({"field": field, "redshift_bin": zbin, "targets": len(rows),
                        "donor_rows": len(donor_target), "raw_median_mae": float(median_loss.mean()),
                        "calibrated_physical_mae": float(physical_loss.mean()),
                        "calibrated_bright_ratio_mae": float(empirical_loss.mean()),
                        "physical_gain_over_bright_ratio": float(improvement.mean()),
                        "paired_bootstrap_95": np.quantile(improvement[boot].mean(axis=1), [.025, .975]).tolist()})
    gains = [r["physical_gain_over_bright_ratio"] for r in reports]
    wins = sum(gain > 0 for gain in gains)
    return {"cells": reports, "mean_physical_gain": float(np.mean(gains)), "physical_wins": wins,
            "gate_met": bool(len(gains) == 4 and np.mean(gains) >= .05 and wins >= 3)}


def self_test():
    flux = np.array([2., 4., 8., 7., 13., 15., 17.])
    x = bright_ratio(flux)
    flux[[4, 5, 6]] = [-50, 900, 0]
    assert bright_ratio(flux) == x == 4
    grid = np.arange(9.)
    assert np.array_equal(predict_empirical(grid, np.ones(9), np.arange(3.)), np.full(3, 4))
    assert np.allclose(predict_empirical(3 + grid / 4, grid, grid), 3 + grid / 4)
    return 3


def run(pins):
    oxygen = calibration.helper("jades-masked-line-closure.py")
    sulfur = calibration.helper("jades-masked-sulfur-closure.py")
    jades = oxygen.prior.load_helper("jades-oxygen-line-support.py")
    op = oxygen.prior.load_helper("nebular-oxygen-observation-operator.py")
    grid = op.read_native_grid(op.GRID_PATH)
    model_log = op.candidate_models(op.build_training_fit_grid(grid))["log_flux"]
    models = 10 ** (model_log - model_log[:, :1])
    rows, _ = oxygen.read_tables(calibration.DATA / oxygen.prior.FITS_FILE, jades)
    cells = collect(rows, models, jades, oxygen, sulfur)
    prior = json.loads((ROOT / "results/jades-masked-line-calibration.json").read_text())["results"]
    rng = np.random.Generator(np.random.PCG64(12107))
    return {"protocol": "P-0121", "status": "scored", "same_observations_as_p0120": True, "pins": pins,
            "results": {tracer: assess(data, prior[tracer]["cells"], rng) for tracer, data in cells.items()}}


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
