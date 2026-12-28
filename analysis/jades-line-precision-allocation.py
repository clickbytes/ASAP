"""P-0112 compare matched notional spectral precision budgets."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-line-precision-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
spec = importlib.util.spec_from_file_location("p0112_error_design", ROOT / "analysis/jades-shaped-photoionization.py")
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)

EXPOSURE = {
    "baseline": np.ones(9),
    "blue_excitation": np.array([1, 1, 1, 1, 4, 1, 1, 4, 4]),
    "red_lines": np.array([1, 1, 1, 4, 1, 4, 4, 1, 1]),
    "anchors": np.array([4, 4, 4, 1, 1, 1, 1, 1, 1]),
    "even_all": np.full(9, 2),
}
TARGETED = ("blue_excitation", "red_lines", "anchors")


def flux_case(ideal, ratios, noise, exposure):
    errors = ratios / np.sqrt(exposure)
    return ideal + noise * errors, errors


def measure(suite, ratios, noise, candidates, model_flux, snr):
    ideal = snr * np.power(10, suite["noiseless"] - suite["noiseless"][:, :1])
    target = suite["true_oh"]
    by_arm = {}
    for arm, exposure in EXPOSURE.items():
        values, errors = flux_case(ideal, ratios, noise, exposure)
        fitted = []
        for flux, sigma in zip(values, errors):
            keep = np.flatnonzero(np.isfinite(sigma) & (sigma > 0))
            fitted.append(prior.profile_fit(flux, sigma, model_flux, candidates["oh_index"],
                                            candidates["fit_oh"], keep))
        prediction, span = np.asarray(fitted).T
        residual = prediction - target
        by_arm[arm] = {
            "mae_dex": float(np.mean(np.abs(residual))),
            "median_signed_bias_dex": float(np.median(residual)),
            "median_profile_span_dex": float(np.median(span)),
            "mean_effective_extra_line_units": float(np.mean(np.isfinite(errors) @ (exposure - 1))),
        }
    for arm, values in by_arm.items():
        values["gain_over_baseline_mae_dex"] = by_arm["baseline"]["mae_dex"] - values["mae_dex"]
        values["gain_over_even_all_mae_dex"] = by_arm["even_all"]["mae_dex"] - values["mae_dex"]
    return by_arm


def score(pins):
    jades = prior.load_helper("jades-oxygen-line-support.py")
    op = prior.load_helper("nebular-oxygen-observation-operator.py")
    ratios, coverage = prior.noise_design(prior.build_roster(prior.load_error_tables(DATA / prior.FITS_FILE, jades), jades))
    if any(cell["selected"] < 48 for cell in coverage):
        return {"protocol": "P-0112", "status": "blocked_by_noise_design", "support": coverage}
    grid = op.read_native_grid(op.GRID_PATH)
    prepared = op.build_training_fit_grid(grid)
    candidate = op.candidate_models(prepared)
    model_flux = 10 ** (candidate["log_flux"] - candidate["log_flux"][:, :1])
    rng = np.random.Generator(np.random.PCG64(10109))
    suites = {"single_zone": op.pick_single_cases(grid, prepared, rng),
              "mixture": op.pick_mixture_cases(grid, prepared, rng)}
    noise = rng.normal(size=ratios.shape)
    baseline = json.loads((ROOT / "results/jades-shaped-photoionization.json").read_text())["synthetic_design"]
    result = {family: {str(snr): measure(suite, ratios, noise, candidate, model_flux, snr) for snr in (10, 30)}
              for family, suite in suites.items()}
    for family, results in result.items():
        for snr, values in results.items():
            previous = baseline[family]["snr"][snr]["all_available_likelihood"]["nine"]["mae_dex"]
            if abs(values["baseline"]["mae_dex"] - previous) > 1e-10:
                raise ValueError(f"{family} at S/N {snr} does not reproduce P-0101 baseline")
    gates = {arm: all(values["30"][arm]["gain_over_baseline_mae_dex"] >= .02 and
                      values["30"][arm]["gain_over_even_all_mae_dex"] > 0 for values in result.values())
             for arm in TARGETED}
    return {"protocol": "P-0112", "status": "scored", "pins": pins, "observed_flux_read": False,
            "restored_p0101_mae_within_1e_10": True, "extra_units_nominal": 9,
            "designs": result, "primary_targeted_depth_gates": gates}


def self_test():
    assert all(np.sum(exposure - 1) == 9 for name, exposure in EXPOSURE.items() if name != "baseline")
    truth = np.arange(9, dtype=float)
    ratios = np.ones(9)
    ratios[5] = np.nan
    noise = -np.ones(9)
    measured, error = flux_case(truth, ratios, noise, EXPOSURE["anchors"])
    assert error[0] == .5 and error[3] == 1
    assert np.isnan(measured[5])
    assert measured[0] == -.5
    assert np.allclose((measured - truth)[np.isfinite(error)] / error[np.isfinite(error)], -1)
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
    result = score(pins)
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
