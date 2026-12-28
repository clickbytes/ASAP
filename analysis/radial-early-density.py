"""Reproduce the synchronous-slice comparison in P-0035."""

import importlib.util
import json
import math
from pathlib import Path


path = Path(__file__).with_name("radial-redshift-drift.py")
spec = importlib.util.spec_from_file_location(path.stem, path)
drift = importlib.util.module_from_spec(spec)
spec.loader.exec_module(drift)

SCALES = (0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1)
RADII = (0, 0.1, 0.5, 1, 2)


def curvature_density(time, radius):
    areal, radial, *_ = drift.CURVED.shell_state(time, radius, True)
    scale = areal / radius if radius else drift.CENTRAL.scale_factor_and_derivatives(time, drift.OMEGA_M)[0]
    return 3 * drift.OMEGA_M / (scale**2 * radial)


def leading_curvature_contrast(scale, radius):
    decay = math.exp(-radius**2)
    curvature = 0.12 * radius**2 * decay
    curvature_prime = 0.24 * radius * (1 - radius**2) * decay
    return -scale * (3 * curvature + radius * curvature_prime) / (5 * drift.OMEGA_M)


def run():
    rows = []
    for scale in SCALES:
        time = drift.CURVED.age_integral(scale, 0.0)
        reference = 3 * drift.OMEGA_M / scale**3
        shells = []
        for radius in RADII:
            homogeneous = drift.CENTRAL.radial_state(radius, time, drift.OMEGA_M, False)
            bang = drift.CENTRAL.radial_state(radius, time, drift.OMEGA_M, True)
            contrasts = {
                "homogeneous": homogeneous["scaled_density_8piG"] / reference - 1,
                "bang_time": bang["scaled_density_8piG"] / reference - 1,
                "curvature": curvature_density(time, radius) / reference - 1,
            }
            assert abs(contrasts["homogeneous"]) < 1e-8
            if radius == 0:
                assert max(abs(value) for value in contrasts.values()) < 1e-8
                assert bang["proper_age"] == time
            leading = leading_curvature_contrast(scale, radius)
            relative_error = None
            if scale <= 0.02 and radius in (0.5, 1):
                relative_error = abs(contrasts["curvature"] / leading - 1)
                assert relative_error < 0.05
            shells.append({
                "r_c_over_H0": radius,
                "density_contrasts": contrasts,
                "bang_fixture_proper_age_over_central": bang["proper_age"] / time,
                "simultaneous_fixture_proper_age_over_central": 1.0,
                "leading_curvature_density_contrast": leading,
                "declared_leading_term_relative_error": relative_error,
            })
        rows.append({"reference_scale_factor": scale, "slice_time_H0_inverse": time, "shells": shells})

    monotonicity = {}
    for index, radius in enumerate(RADII[1:], 1):
        magnitudes = [abs(row["shells"][index]["density_contrasts"]["curvature"]) for row in rows]
        monotonicity[str(radius)] = all(newer >= earlier for earlier, newer in zip(magnitudes, magnitudes[1:]))
    earliest_max = {
        model: max(abs(shell["density_contrasts"][model]) for shell in rows[0]["shells"])
        for model in ("homogeneous", "bang_time", "curvature")
    }
    return {
        "protocol": "P-0035",
        "scope": "Formal dust comparison on a prescribed common synchronous slice",
        "first_slice_max_abs_density_contrast": earliest_max,
        "first_slice_one_percent_gate": {model: bool(maximum < 0.01) for model, maximum in earliest_max.items()},
        "curvature_magnitude_monotonic_with_scale_by_radius": monotonicity,
        "slices": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
