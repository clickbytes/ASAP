"""Regression test for the existing DES routines on noiseless synthetic profiles only."""
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

import numpy as np


def load(name):
    spec = spec_from_file_location(name, Path(__file__).resolve().parents[1] / name)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


injection = load("des-shape-cadence-injection.py")
components = load("des-rise-decline.py")
width = injection.WIDTH


def check(difference):
    times = np.arange(-50., 85., 3.)
    events = []
    for field in range(6):
        for z in np.linspace(.11, .71, 10):
            bands = []
            for wavelength in (4730, 6420):
                wave = np.log(wavelength / (1 + z) / 5000)
                rise, fall = injection.source_widths(
                    0., difference * np.log1p(z), wave, z, difference != 0
                )
                flux = width.profile(times, .2, 20., .75, rise, fall)
                fitted, failure = width.fit_width(times, flux, np.ones_like(times), components=True)
                if failure:
                    raise AssertionError((field, z, wave, failure))
                np.testing.assert_allclose(fitted, [rise, fall], atol=1e-6, rtol=0)
                bands.append([wave, *np.log(fitted)])
            events.append({"z": z, "field": str(field), "widths": np.array(bands)})

    # P-0116 uses the shape arm without jackknife. Verify each component too.
    arms = components.separate_arms(events)
    expected = {"rise": 1 - difference / 2, "fall": 1 + difference / 2,
                "geometric": 1., "shape": difference}
    slopes = {}
    for key, arm in arms.items():
        result = width.measure(arm, include_jackknife=False)
        if not result["support_met"]:
            raise AssertionError((key, result))
        value = result["slope_wavelength_corrected"]
        np.testing.assert_allclose(value, expected[key], atol=1e-6, rtol=0)
        slopes[key] = value
    return {"injected_difference": difference, "fits": len(events) * 2, "slopes": slopes}


if __name__ == "__main__":
    print(json.dumps([check(d) for d in (0., -.4, .4)], allow_nan=False, indent=2))
