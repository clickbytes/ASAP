"""Deterministic identities and synthetic selection counterexamples, no survey rows.

This is an analytic design audit, not a new preregistered empirical prediction.
The 3800--5700 Angstrom window is prior information from historical P-0046.
"""
import json
import math
from pathlib import Path
import time


def interval(low, high, domain=(0.015, 0.3)):
    a, b = max(low, domain[0]), min(high, domain[1])
    return [a, b] if a <= b else None


def support(band, window=(3800., 5700.)):
    p = band["metadata"]
    eff, lo, hi = (float(p[k]) for k in
                   ("WavelengthEff", "WavelengthMin", "WavelengthMax"))
    # lambda_obs/(1+z) in [L,U]. Entire 1%-response interval is a stricter
    # proxy: hi/(1+z)<=U AND lo/(1+z)>=L. Tails below 1% are not included.
    center = (eff / window[1] - 1, eff / window[0] - 1)
    full = (hi / window[1] - 1, lo / window[0] - 1)
    return {"effective_wavelength_redshift_interval": interval(*center),
            "one_percent_response_containment_interval": interval(*full),
            "unclipped_center_interval": list(center),
            "unclipped_containment_interval": list(full)}


def slope(points):
    mx = sum(x for x, _ in points) / len(points)
    my = sum(y for _, y in points) / len(points)
    return sum((x-mx)*(y-my) for x, y in points) / sum((x-mx)**2 for x, _ in points)


def counters():
    # Exact wavelength counterexample, single synthetic narrow observer band.
    # Falling/rising exponents .85/.55 are historical P-0116 assumptions.
    samples = []
    for z in [0.02 + i*.005 for i in range(45)]:
        x = math.log1p(z)
        wave = math.log(4750. / (1+z) / 5000.)
        rise = math.log(10.) + x + .55*wave
        fall = math.log(18.) + x + .85*wave
        samples.append((x, wave, rise, fall))
    raw = slope([(x, f-r) for x, w, r, f in samples])
    corrected = slope([(x, f-r-.3*w) for x, w, r, f in samples])
    assert math.isclose(raw, -.3, abs_tol=1e-12)
    assert abs(corrected) < 1e-12
    # The artificial band's central rest wavelength always passes the old
    # historical window; a window alone does not remove within-window drift.
    assert all(3800. <= 4750./(1+z) <= 5700. for z in
               [0.02+i*.005 for i in range(45)])
    # Deterministic two-stratum cadence counterexample: equal shapes +-0.2
    # at each z, correlated with +-2 observer-day errors in nominal peak.
    # Two schedules have seven visits and identical two-day gaps. They are
    # shifted by two observer days relative to the nominal peak. The old
    # minimum-three-visits on each side of the TRUE peak retains opposite
    # shapes. This exercises the support predicate, not a noisy peak fitter.
    endpoints = [.02, .25]
    all_pairs = [(math.log1p(z), shape) for z in endpoints for shape in [-.2, .2]]
    schedules = [[-5, -3, -1, 1, 3, 5, 7], [-7, -5, -3, -1, 1, 3, 5]]
    retained, support_rows = [], []
    for z, visits in zip(endpoints, schedules):
        for shape in [-.2, .2]:
            peak = 10*shape
            before = sum(t < peak for t in visits)
            after = sum(t > peak for t in visits)
            eligible = before >= 3 and after >= 3 and min(abs(t-peak) for t in visits) <= 5
            support_rows.append({"synthetic_z": z, "true_shape_offset": shape,
                                 "true_peak_offset_observer_days": peak,
                                 "visits_before_true_peak": before,
                                 "visits_after_true_peak": after,
                                 "eligible": eligible})
            if eligible:
                retained.append((math.log1p(z), shape))
    assert len(retained) == 2
    population_slope = slope(all_pairs)
    selected_slope = slope(retained)
    exact = -.4/(math.log1p(.25)-math.log1p(.02))
    assert abs(population_slope) < 1e-12
    assert math.isclose(selected_slope, exact, abs_tol=1e-12)
    # Observer-time cadence 4 days improves in nominal source-phase units
    # with z under the null. This is a declared model mapping, not a fit.
    gaps = {str(z): 4/(1+z) for z in [.02, .25]}
    assert gaps["0.25"] < gaps["0.02"]
    # Common factors cancel shape exactly and add to geometric log width.
    r, f, factor = 10., 18., 1.25
    assert math.isclose(math.log((f*factor)/(r*factor)), math.log(f/r), abs_tol=1e-12)
    assert math.isclose(math.log(math.sqrt(r*f)*factor)-math.log(math.sqrt(r*f)),
                        math.log(factor), abs_tol=1e-12)
    return {"synthetic_single_band_wavelength_shape_slope": raw,
            "oracle_wavelength_corrected_shape_slope": corrected,
            "synthetic_selection_population_shape_slope": population_slope,
            "synthetic_selection_retained_shape_slope": selected_slope,
            "selection_population_events": 4, "selection_retained_events": 2,
            "cadence_support_rows": support_rows,
            "synthetic_observer_day_schedules": schedules,
            "cadence_model_limits": "Peak-error/shape correlation is stipulated; no survey measurement",
            "null_mapped_four_observer_day_gaps_source_days": gaps,
            "scope": "Exact counterexamples; no bias estimate for any real survey"}


def main():
    started = time.perf_counter()
    audit = json.loads(Path(__file__).with_name("metadata-audit.json").read_text(encoding="utf-8-sig"))
    supports = {band: support(value) for band, value in audit["filters"].items()}
    g, r = (supports[b]["effective_wavelength_redshift_interval"] for b in "gr")
    overlap = interval(max(g[0], r[0]), min(g[1], r[1]))
    result = {"kind": "analytic_metadata_support_and_synthetic_identities",
              "historical_rest_wavelength_window_angstrom": [3800, 5700],
              "illustrative_redshift_domain": [.015, .3],
              "domain_source": "ZTF DR2 overview bounds; no event values used",
              "filter_support": supports,
              "g_r_center_overlap_redshift_interval": overlap,
              "counterexamples": counters(), "assertions": 9,
              "limits": ["Effective wavelengths are source-spectrum dependent",
                         "1% filter boundaries do not bound all detected photons",
                         "Intervals do not measure cadence, counts or completeness",
                         "Null phase mapping is not used to fit a time-dilation exponent"]}
    result["runtime_seconds"] = time.perf_counter()-started
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
