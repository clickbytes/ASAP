"""P-0107 common observer time dilation and the paired rise-minus-decline diagnostic."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

from astropy.io import fits
import numpy as np
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / ".git/asap-session-inputs"
PRIOR = ROOT / "results/des-observer-time-width.json"
PIN = ROOT / "research/des-rise-decline-input-hashes.json"
spec = importlib.util.spec_from_file_location("p0107_width", ROOT / "analysis/des-observer-time-width.py")
width = importlib.util.module_from_spec(spec)
spec.loader.exec_module(width)


def separate_arms(events):
    output = {"rise": [], "fall": [], "geometric": [], "shape": []}
    for event in events:
        wave, rise, fall = event["widths"].T
        for arm, values in (("rise", rise), ("fall", fall), ("geometric", (rise + fall) / 2),
                            ("shape", fall - rise)):
            output[arm].append({**event, "widths": np.column_stack((wave, values))})
    return output


def compare(events):
    arms = separate_arms(events)
    outputs = {key: width.measure(values) for key, values in arms.items()}
    if not all(report["support_met"] and "jackknife_95_interval" in report for report in outputs.values()):
        return {"support_met": False, "arms": outputs}
    rise, fall = (outputs[key]["slope_wavelength_corrected"] for key in ("rise", "fall"))
    omit = outputs["rise"]["recalibrated_leave_one_field_out"]
    jack = np.array([[outputs[key]["recalibrated_leave_one_field_out"][field] for field in omit]
                     for key in ("rise", "fall")])
    centered = jack - jack.mean(axis=1, keepdims=True)
    cov = (len(omit) - 1) / len(omit) * centered @ centered.T
    paired_difference = fall - rise
    shape = outputs["shape"]
    if not np.isclose(shape["slope_wavelength_corrected"], paired_difference, atol=1e-10, rtol=0):
        raise ValueError("component- and shape-fit contrasts disagree")
    if not np.isclose(outputs["geometric"]["slope_wavelength_corrected"], (rise + fall) / 2, atol=1e-10, rtol=0):
        raise ValueError("average component slope disagrees with geometric mean")
    contrast = np.array([-1., 1.])
    pad = student_t.ppf(.975, len(omit) - 1) * np.sqrt(contrast @ cov @ contrast)
    paired_interval = [float(paired_difference - pad), float(paired_difference + pad)]
    if not np.allclose(paired_interval, shape["jackknife_95_interval"], atol=1e-10, rtol=0):
        raise ValueError("paired covariance interval disagrees with direct shape fit")
    return {"support_met": True, "arms": outputs, "rise_fall_covariance": cov.tolist(),
            "fall_minus_rise": paired_difference, "paired_95_interval": paired_interval,
            "substantial_shape_trend": bool(abs(paired_difference) >= .2 and np.prod(paired_interval) > 0)}


def self_test():
    for planted in (0., .4):
        events = []
        for field in range(6):
            for i in range(16):
                z = .11 + .024 * i + .004 * field
                x = np.log(np.array([4730, 6420]) / (1 + z) / 5000)
                rise = 2.8 + np.log1p(z) + x
                fall = 3.2 + (1 + planted) * np.log1p(z) + .5 * x
                events.append({"z": z, "field": f"test-{field}", "widths": np.column_stack((x, rise, fall))})
        result = compare(events)
        assert np.isclose(result["fall_minus_rise"], planted, atol=1e-10, rtol=0)
        assert result["substantial_shape_trend"] == bool(planted)
    time = np.arange(-35., 54., 3.)
    flux = width.profile(time, 0.5, 50, 1.25, 10, 22)
    v, fail = width.fit_width(time, flux, np.ones(len(time)), components=True)
    assert fail is None and np.allclose(v, [10, 22], atol=1e-6)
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
    pins = json.loads(PIN.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    with fits.open(DATA / "des-sn5yr-HEAD.fits.gz") as head, fits.open(DATA / "des-sn5yr-PHOT.fits.gz") as phot:
        events, counts = width.prepare(head[1].data, phot[1].data, components=True)
    result = compare(events)
    reference = json.loads(PRIOR.read_text())["result"]
    simulated = result["arms"]["geometric"]
    for key in ("events", "field_counts", "training_multiband_events_by_held_field"):
        if simulated[key] != reference[key]:
            raise ValueError(f"P-0046 support changed for {key}")
    delta = abs(simulated["slope_wavelength_corrected"] - reference["slope_wavelength_corrected"])
    if delta > 1e-10:
        raise ValueError("P-0046 geometric estimate changed")
    result.update(protocol="P-0107", input_pins=pins, synthetic_assertions=checks, exclusions=counts,
                  p0046_geometric_replay_absolute_delta=delta, runtime_seconds=perf_counter() - start)
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
