"""P-0122 compares physical closure with an empirical spectral neighborhood."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-spectrum-neighbors-input-hashes.json"
spec = importlib.util.spec_from_file_location("p0120", ROOT / "analysis/jades-masked-line-calibration.py")
calibration = importlib.util.module_from_spec(spec)
spec.loader.exec_module(calibration)
FEATURES = {"oxygen": [1, 2, 3, 5, 6], "sulfur": [1, 2, 3, 4]}


def ratios(flux, tracer):
    return flux[FEATURES[tracer]] / flux[0]


def neighbors(target, donor, query):
    q25, q75 = np.quantile(donor, [.25, .75], axis=0)
    iqr = q75 - q25
    active = iqr > 0
    if not np.any(active):
        return np.full(len(query), max(0, np.median(target)))
    diff = (query[:, None, active] - donor[None, :, active]) / iqr[active]
    distance = np.sum(diff ** 2, axis=2)
    index = np.argsort(distance, axis=1, kind="stable")[:, :11]
    return np.maximum(0, np.median(target[index], axis=1))


def collect(rows, models, jades, oxygen, sulfur):
    cells = [(f, b) for f in jades.FIELDS for b in ("low", "middle")]
    tracers = {name: {cell: [] for cell in cells} for name in FEATURES}
    names = [name.removesuffix("_flux_err") for name in oxygen.prior.FLUX_ERROR_COLUMNS]
    for row in rows:
        cell = row["field"], row["bin"]
        if cell not in cells:
            continue
        band = row["apertures"][jades.APERTURES[0]]
        flux = np.array([band[name]["flux"] for name in names])
        error = np.array([band[name]["error"] for name in names])
        used = oxygen.available(flux, error)
        if used is None:
            continue
        if not set(FEATURES["oxygen"]).issubset(used):
            raise ValueError(f"{cell} oxygen has a missing visible feature")
        tracers["oxygen"][cell].append(
            (flux[oxygen.MASKED] / flux[0], oxygen.predict(flux, error, models, used) / flux[0],
             *ratios(flux, "oxygen")))
        red = sulfur.SULFUR
        if np.all(np.isfinite(flux[red]) & np.isfinite(error[red]) & (error[red] > 0)):
            tracers["sulfur"][cell].append(
                (flux[red].sum() / flux[0], sulfur.predict(flux, error, models) / flux[0],
                 *ratios(flux, "sulfur")))
    return tracers


def assess(cells, reference, rng):
    reports = []
    expected_cells = {(r["field"], r["redshift_bin"]): r for r in reference}
    for (field, zbin), rows in sorted(cells.items()):
        donor = "GS" if field == "GN" else "GN"
        sample = np.asarray(rows)
        training = np.asarray(cells[donor, zbin])
        target, model = sample[:, :2].T
        donor_target, donor_model = training[:, :2].T
        intercept, slope = calibration.fit_donor(donor_target, donor_model)
        physical = np.maximum(0, intercept + slope * model)
        physical_loss = np.abs(target - physical)
        old = expected_cells[field, zbin]
        if (len(rows) != old["targets"] or len(training) != old["donor_rows"]
                or not np.isclose(physical_loss.mean(), old["affine_corrected_model_mae"], atol=1e-10, rtol=0)):
            raise ValueError(f"{field} {zbin} replay differs from P-0120")
        empirical = neighbors(donor_target, training[:, 2:], sample[:, 2:])
        empirical_loss = np.abs(target - empirical)
        blend_loss = np.abs(target - (physical + empirical) / 2)
        gain = empirical_loss - physical_loss
        boot = rng.integers(0, len(rows), size=(20_000, len(rows)))
        reports.append({"field": field, "redshift_bin": zbin, "targets": len(rows),
                        "donor_rows": len(training), "physical_mae": float(physical_loss.mean()),
                        "neighbor_mae": float(empirical_loss.mean()), "blend_mae": float(blend_loss.mean()),
                        "physical_gain": float(gain.mean()),
                        "paired_bootstrap_95": np.quantile(gain[boot].mean(axis=1), [.025, .975]).tolist()})
    gains = [r["physical_gain"] for r in reports]
    wins = sum(gain > 0 for gain in gains)
    return {"cells": reports, "mean_physical_gain": float(np.mean(gains)), "physical_wins": wins,
            "gate_met": bool(len(gains) == 4 and np.mean(gains) >= .05 and wins >= 3)}


def self_test():
    flux = np.arange(1., 8.)
    assert np.array_equal(ratios(flux, "oxygen"), [2, 3, 4, 6, 7])
    assert np.array_equal(ratios(flux, "sulfur"), [2, 3, 4, 5])
    x = np.arange(30.)
    assert np.array_equal(neighbors(x, x[:, None], np.array([[0.], [29.]])), [5., 24.])
    assert np.array_equal(neighbors(x, np.ones((30, 2)), np.zeros((2, 2))), [14.5, 14.5])
    return 4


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
    rng = np.random.Generator(np.random.PCG64(12207))
    return {"protocol": "P-0122", "status": "scored", "same_observations_as_p0120": True, "pins": pins,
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
    try:
        result = run(pins)
    except ValueError as exc:
        result = {"protocol": "P-0122", "status": "blocked_before_score", "details": str(exc)}
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
