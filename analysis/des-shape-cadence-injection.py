"""P-0116 observer-frame shape-fit bias with paired DES synthetic schedules."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

from astropy.io import fits
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/des-shape-injection-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
spec = importlib.util.spec_from_file_location("p0116_cadence", ROOT / "analysis/des-cadence-injection.py")
cadence = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cadence)
WIDTH = cadence.width
SEEDS = range(11600, 11616)
OBSERVED = -0.5181172248069267


def source_widths(intrinsic, shape, wave, z, heterogeneous):
    scale = np.exp(intrinsic) * (1 + z)
    alpha_rise, alpha_fall = (.55, .85) if heterogeneous else (.7, .7)
    scatter = shape / 2 if heterogeneous else 0
    return 10 * scale * np.exp(alpha_rise * wave - scatter), 18 * scale * np.exp(alpha_fall * wave + scatter)


def inject(schedule, rng):
    studies = [([], [], Counter()), ([], [], Counter())]
    for z, field, bands in schedule:
        intrinsic = rng.normal(0, .12)
        shape = rng.normal(0, .18)
        peak = rng.uniform(-2, 2)
        recovered = [[], []]
        selected_truth = [[], []]
        for wave, times, errors in bands:
            near = np.abs(times) <= 7
            scale = np.median(errors[near] if np.any(near) else errors)
            amp = scale * np.exp(rng.uniform(np.log(8), np.log(50)))
            noise = errors * rng.normal(size=len(times))
            for arm, (_, _, counts) in enumerate(studies):
                rise, fall = source_widths(intrinsic, shape, wave, z, arm == 1)
                flux = WIDTH.profile(times, 0, amp, peak, rise, fall) + noise
                fit, failure = WIDTH.fit_width(times, flux, errors, components=True)
                if failure:
                    counts[failure] += 1
                    continue
                recovered[arm].append((wave, np.log(fit[1] / fit[0])))
                selected_truth[arm].append((wave, np.log(fall / rise)))
        for arm, (measured, truth, counts) in enumerate(studies):
            if recovered[arm]:
                event = {"z": z, "field": field}
                measured.append({**event, "widths": np.array(recovered[arm])})
                truth.append({**event, "widths": np.array(selected_truth[arm])})
            else:
                counts["no_supported_band"] += 1
    return studies


def report(studies):
    output = {}
    for name, (fit, true, failures) in zip(("common_fixed_shape", "common_heterogeneous"), studies):
        recovered = WIDTH.measure(fit, include_jackknife=False)
        intrinsic = WIDTH.measure(true, include_jackknife=False)
        estimate = recovered.get("slope_wavelength_corrected")
        selected = intrinsic.get("slope_wavelength_corrected")
        output[name] = {
            "events": recovered["events"],
            "band_fits": sum(len(event["widths"]) for event in fit),
            "recovered_shape_slope": estimate,
            "true_on_retained_shape_slope": selected,
            "fitting_component_slope": estimate - selected if estimate is not None and selected is not None else None,
            "failed_fit_counts": dict(failures),
        }
    return output


def synthetic_summary(reports):
    paired = [r for r in reports if all(r[a]["recovered_shape_slope"] is not None for a in
                                       ("common_fixed_shape", "common_heterogeneous"))]
    metrics = {}
    for label in ("common_fixed_shape", "common_heterogeneous"):
        element = {}
        for key in ("recovered_shape_slope", "true_on_retained_shape_slope", "fitting_component_slope"):
            v = np.array([r[label][key] for r in paired])
            if len(v):
                element[key] = {"median": float(np.median(v)), "p05_p95": np.quantile(v, [.05, .95]).tolist()}
        element["trials_reaching_observed_point"] = int(sum(r[label]["recovered_shape_slope"] <= OBSERVED for r in paired))
        metrics[label] = element
    enough = len(paired) >= 14
    large = (enough and metrics["common_heterogeneous"]["recovered_shape_slope"]["median"] <= -.20
             and metrics["common_heterogeneous"]["recovered_shape_slope"]["median"]
             < metrics["common_fixed_shape"]["recovered_shape_slope"]["median"])
    return {"paired_trials_supported": len(paired), "summary": metrics, "registered_large_mechanism_gate_passed": bool(large)}


def self_test():
    assert abs(source_widths(.1, -.4, .2, .5, False)[1] / source_widths(.1, .4, .2, .1, False)[0] - 1.8 * 1.5 / 1.1) < 1e-12
    a, b = source_widths(.1, .2, 0, .4, True)
    assert np.isclose(np.log(b / a), np.log(1.8) + .2)
    sample = [(.5, "test", [(0., np.arange(-35., 54., 3.), np.full(30, .01))])]
    first = report(inject(sample, np.random.default_rng(11600)))
    assert report(inject(sample, np.random.default_rng(11600))) == first
    assert np.isclose(np.log(source_widths(0., .4 * np.log1p(.5), 0., .5, True)[1] /
                             source_widths(0., .4 * np.log1p(.5), 0., .5, True)[0]) - np.log(1.8),
                      .4 * np.log1p(.5))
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
    with fits.open(DATA / "des-sn5yr-HEAD.fits.gz") as head, fits.open(DATA / "des-sn5yr-PHOT.fits.gz") as phot:
        schedule = cadence.build_schedule(head[1].data, phot[1].data)
    trials = [{**report(inject(schedule, np.random.Generator(np.random.PCG64(seed)))), "seed": seed} for seed in SEEDS]
    result = {"protocol": "P-0116", "pins": pins, "scheduled_events": len(schedule), "trials": trials,
              "populations_have_common_time_dilation": True, "actual_flux_values_read": False,
              "I0107_reference_point_shape_slope": OBSERVED, "synthetic_assertions": checks,
              "runtime_seconds": perf_counter() - start, **synthetic_summary(trials)}
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
