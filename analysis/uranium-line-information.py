"""P-0087 weak-line contrast in unresolved stellar light."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import ndtr


ROOT = Path(__file__).resolve().parents[1]
C_KM_S = 299792.458
U_WAVELENGTH = 3859.57
U_EW = 0.002
FE_OFFSET = 0.33
EW_RATIO_CHANGE = 1 - 10 ** -0.42493
FWHM_PER_SIGMA = 2 * math.sqrt(2 * math.log(2))
OUTPUT = ROOT / ".git/asap-session-inputs/uranium-line-information.json"


def line_profile(edges, center, sigma):
    cumulative = ndtr((edges - center) / sigma)
    return np.diff(cumulative) / np.diff(edges)


def template_design(resolution, stellar_km_s, sampling_phase, *, wavelength=U_WAVELENGTH,
                    fe_offset=FE_OFFSET, intrins_km_s=3):
    delta = wavelength / resolution
    intrinsic_sigma = wavelength / C_KM_S * math.hypot(stellar_km_s, intrins_km_s)
    sigma = math.hypot(intrinsic_sigma, delta / FWHM_PER_SIGMA)
    extent = math.ceil(6 * sigma / delta) + 1
    edges = delta * (np.arange(-extent, extent + 1) + sampling_phase - 0.5)
    centers = 0.5 * (edges[1:] + edges[:-1])
    uranium = line_profile(edges, 0, sigma)
    blend = line_profile(edges, fe_offset, sigma)
    continuum = np.column_stack((np.ones(len(centers)), centers / sigma))
    return {"sigma": sigma, "delta": delta, "edges": edges, "uranium": uranium, "blend": blend,
            "continuum": continuum}


def residual_norm(template, nuisance):
    basis, singular, _ = np.linalg.svd(nuisance, full_matrices=False)
    keep = singular > 1e-10 * singular[0]
    q = basis[:, keep]
    return float(np.linalg.norm(template - q @ (q.T @ template)))


def required_snr(norm):
    return 5 / norm if norm > 1e-20 else None


def row(resolution, sigma_v, phase, luminosity_fraction):
    model = template_design(resolution, sigma_v, phase)
    raw_flux = U_EW * luminosity_fraction * model["uranium"]
    options = {
        "continuum_only": model["continuum"],
        "continuum_and_free_Fe": np.column_stack((model["continuum"], model["blend"])),
    }
    no_nuisance_norm = float(np.linalg.norm(raw_flux))
    projections = {}
    for label, nuisance in options.items():
        remaining = residual_norm(raw_flux, nuisance)
        change = remaining * EW_RATIO_CHANGE
        projections[label] = {"dimensionless_line_norm": remaining, "dimensionless_relative_proxy_change_norm": change,
                              "fraction_raw_norm_retained": remaining / no_nuisance_norm,
                              "continuum_SNR_for_5sigma_line": required_snr(remaining),
                              "continuum_SNR_for_5sigma_relative_proxy_change": required_snr(change)}
    return {"resolving_power": resolution, "sigma_stellar_km_s": sigma_v, "bin_phase": phase,
            "continuum_stellar_light_fraction": luminosity_fraction, "effective_sigma_angstrom": model["sigma"],
            "resolution_element_angstrom": model["delta"], "profile_elements": int(len(raw_flux)),
            "peak_dimensionless_line_depth": float(raw_flux.max()), "projections": projections}


def self_test():
    m = template_design(2700, 150, 0.5)
    assert abs(np.sum(m["uranium"] * np.diff(m["edges"])) - 1) < 1e-9
    assert np.isclose(required_snr(0.001), 10 * required_snr(0.01))
    coincident = template_design(2700, 150, 0, fe_offset=0)
    nuisance = np.column_stack((coincident["continuum"], coincident["blend"]))
    assert residual_norm(coincident["uranium"], nuisance) < 1e-12
    shifted = template_design(2700, 150, 0.5, wavelength=2.8 * U_WAVELENGTH, fe_offset=2.8 * FE_OFFSET)
    np.testing.assert_allclose(U_EW * m["uranium"], 2.8 * U_EW * shifted["uranium"], atol=1e-14)
    assert row(2700, 150, 0, 1)["peak_dimensionless_line_depth"] < row(2700, 5, 0, 1)["peak_dimensionless_line_depth"]
    print("P-0087: five synthetic assertions pass")


def score():
    scenarios = [row(r, velocity, phase, light) for r in (2700, 60000) for velocity in (5, 60, 150, 300)
                 for phase in (0., 0.5) for light in (1., 0.1, 0.01)]
    gates = {}
    for resolution in (2700, 60000):
        compared = [t["projections"]["continuum_and_free_Fe"] for t in scenarios
                    if t["resolving_power"] == resolution and t["sigma_stellar_km_s"] == 150
                    and t["continuum_stellar_light_fraction"] == 0.1]
        gates[resolution] = {key: all(t[key] is not None and t[key] <= 1000 for t in compared)
                             for key in ("continuum_SNR_for_5sigma_line", "continuum_SNR_for_5sigma_relative_proxy_change")}
    return {"protocol": "P-0087", "scope": "synthetic weak line with a free blend, no survey signal",
            "rest_uranium_wavelength_angstrom": U_WAVELENGTH, "reference_rest_EW_angstrom": U_EW,
            "reference_blend_rest_separation_angstrom": FE_OFFSET,
            "relative_proxy_contrast_undiluted_EW_angstrom": U_EW * EW_RATIO_CHANGE,
            "relative_proxy_shift_dex": -0.42493, "relative_proxy_elapsed_gyr": 9.266,
            "scenarios": scenarios, "nominal_1000_SNR_viability": gates}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(score(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
