"""P-0029 fixed-rate comparison of emission and preparation time scales."""

import json
from math import asinh, sqrt
from pathlib import Path

from scipy.integrate import quad


ROOT = Path(__file__).resolve().parents[1]
SPEED_OF_LIGHT_KM_S = 299792.458
HUBBLE_SCALE_GYR = 3.0856775814913673e19 / (365.25 * 86400 * 1e9)


def lookback(z_observed, velocity, hubble, matter):
    beta = velocity / SPEED_OF_LIGHT_KM_S
    z = (1 + z_observed) / sqrt((1 + beta) / (1 - beta)) - 1
    hubble_time = HUBBLE_SCALE_GYR / hubble
    numerical = hubble_time * quad(
        lambda value: 1 / ((1 + value) * sqrt(matter * (1 + value)**3 + 1 - matter)), 0, z
    )[0]
    ratio = sqrt((1 - matter) / matter)
    analytic = 2 * hubble_time / (3 * sqrt(1 - matter)) * (
        asinh(ratio) - asinh(ratio / (1 + z)**1.5)
    )
    return numerical, abs(numerical - analytic)


def scenario_summary(times, slope):
    ratio = [slope * time for time in times]
    return {"lookback_range_Gyr": [min(times), max(times)],
            "ratio_change_range_dex": [min(ratio), max(ratio)],
            "ratio_span_dex": max(ratio) - min(ratio)}


def run():
    clock = json.loads((ROOT / "results" / "atomic-reference-audit.json").read_text(encoding="utf-8"))
    slope = clock["uranium_thorium_clock"]["log10_U238_over_Th232_slope_dex_per_gyr"]
    assert lookback(0, 0, 70, 0.3) == (0.0, 0.0)
    redshifts = (0.01, 0.1, 0.21, 0.54, 1.5)
    velocities = (-300, 0, 300)
    rows = []
    errors = []
    for z in redshifts:
        central, error = lookback(z, 0, 70, 0.3)
        errors.append(error)
        cases = {
            "velocity_only": [(v, 70, 0.3) for v in velocities],
            "cosmology_only": [(0, h, m) for h in (67, 73) for m in (0.27, 0.33)],
            "joint": [(v, h, m) for v in velocities for h in (67, 73) for m in (0.27, 0.33)],
        }
        summaries = {}
        for name, grid in cases.items():
            values = [lookback(z, v, h, m) for v, h, m in grid]
            summaries[name] = scenario_summary([t for t, _ in values], slope)
            errors.extend(error for _, error in values)
        rows.append({"observed_redshift": z, "central_lookback_Gyr": central,
                     "central_ratio_change_dex": slope * central, "scenarios": summaries})
    assert max(errors) < 1e-6
    return {"scope": "Conditional closed cohort in a standard flat FLRW clock",
            "clock_source": "results/atomic-reference-audit.json",
            "differential_slope_dex_per_Gyr": slope,
            "comparison_abundance_error_dex": 0.09,
            "comparison_hypothetical_production_error_dex": 0.10,
            "maximum_quadrature_analytic_discrepancy_Gyr": max(errors),
            "redshifts": rows}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
