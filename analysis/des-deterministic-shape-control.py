"""Verify the frozen P-0116 width estimator on deterministic light curves."""
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np

source = Path(__file__).with_name("des-shape-cadence-injection.py")
spec = importlib.util.spec_from_file_location("p0116", source)
study = importlib.util.module_from_spec(spec)
spec.loader.exec_module(study)


def assess(planted_slope):
    events = []
    times = np.arange(-65., 91., 3.)
    errors = np.full(times.shape, .05)
    for field in range(6):
        for sample in range(12):
            z = .10 + .035 * sample + .004 * field
            widths = []
            for wave in np.log(np.array([4730., 6420.]) / ((1 + z) * 5000)):
                rise, fall = study.source_widths(0., planted_slope * np.log1p(z), wave, z, bool(planted_slope))
                flux = study.WIDTH.profile(times, 0., 4., 1., rise, fall)
                fit, failure = study.WIDTH.fit_width(times, flux, errors, components=True)
                assert failure is None, (field, sample, failure)
                widths.append((wave, np.log(fit[1] / fit[0])))
            events.append({"z": z, "field": f"synthetic-{field}", "widths": np.array(widths)})
    result = study.WIDTH.measure(events, include_jackknife=False)
    slope = result["slope_wavelength_corrected"]
    assert result["support_met"] and abs(slope - planted_slope) < 1e-6
    return {"events": len(events), "bands": len(events) * 2, "fitted_slope": slope, "planted_slope": planted_slope}


if __name__ == "__main__":
    start = perf_counter()
    result = {"protocol": "P-0116", "synthetic_only": True, "real_data_read": False,
              "fixed": assess(0.), "planted": assess(.4)}
    result["runtime_seconds"] = perf_counter() - start
    print(json.dumps(result, indent=2, allow_nan=False))
