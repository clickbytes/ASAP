#!/usr/bin/env python3
"""P-0110 isolate metallicity and excitation contrasts in synthetic H II mixes.

``--self-test`` uses an expanded in-memory analytic grid only. The explicit
``--score`` path uses the P-0088 pinned MAPPINGS grid and fit bank.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = "P-0110"
GRID_PATH = ROOT / ".git/asap-session-inputs/nebula-bayes-hii-grid.fits.gz"
GRID_MANIFEST = ROOT / "research/nebula-bayes-hii-input-hashes.json"
RNG_SEED = 11019
REQUESTED_CASES = 128
MIN_CASES = 64
MIN_OH_SEPARATION_DEX = 0.40
MIN_LOGU_SPAN_DEX = 0.60
SYMMETRY_TOLERANCE = 1e-6
OH_MATERIAL_GAIN_DEX = 0.06
ISOLATED_CONTRAST_GAIN_DEX = 0.03
ARMS = ("none", "oh_only", "excitation_only", "joint", "joint_reversed")
PRIMARY_ARMS = ("none", "oh_only", "excitation_only", "joint")
METHODS = ("B", "C")


def load_neighbor(module_name: str, file_name: str):
    source = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared P-0088 helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0088 = load_neighbor("asap_p0110_p0088_helpers", "nebular-oxygen-observation-operator.py")


def native_log_flux(grid: dict[str, Any], oh_index: int, u_index: int, p_index: int) -> np.ndarray:
    flux = np.asarray(grid["flux"], dtype=float)[int(oh_index), int(u_index), int(p_index)]
    if flux.shape != (len(P0088.LINE_COLUMNS),) or np.any(~np.isfinite(flux)) or np.any(flux <= 0.0):
        raise ValueError("required native corner spectrum is not positive and finite in all nine lines")
    return np.log10(flux)


def symmetric_u_triples(log_u: np.ndarray) -> list[tuple[int, int, int]]:
    axis = np.asarray(log_u, dtype=float)
    triples: list[tuple[int, int, int]] = []
    for low in range(len(axis)):
        for middle in range(low + 1, len(axis)):
            for high in range(middle + 1, len(axis)):
                if (float(axis[high] - axis[low]) >= MIN_LOGU_SPAN_DEX - 1e-12
                        and abs(float((axis[low] + axis[high]) / 2.0 - axis[middle])) <= SYMMETRY_TOLERANCE):
                    triples.append((low, middle, high))
    return triples


def valid_native_fixture(
    grid: dict[str, Any], low_oh: int, high_oh: int, pressure: int, u_triple: tuple[int, int, int]
) -> bool:
    flux = np.asarray(grid["flux"], dtype=float)
    for oh_index in (low_oh, high_oh):
        for u_index in u_triple:
            corner = flux[int(oh_index), int(u_index), int(pressure)]
            if corner.shape != (len(P0088.LINE_COLUMNS),) or np.any(~np.isfinite(corner)) or np.any(corner <= 0.0):
                return False
    return True


def eligible_fixtures(grid: dict[str, Any]) -> list[dict[str, int]]:
    heldout, _training = P0088.heldout_and_training_oh_indices(len(grid["oh"]))
    heldout = np.asarray(heldout, dtype=int)
    triples = symmetric_u_triples(np.asarray(grid["log_u"], dtype=float))
    fixtures: list[dict[str, int]] = []
    for left_position in range(len(heldout)):
        for right_position in range(left_position + 1, len(heldout)):
            low_oh, high_oh = int(heldout[left_position]), int(heldout[right_position])
            separation = float(grid["oh"][high_oh] - grid["oh"][low_oh])
            if separation < MIN_OH_SEPARATION_DEX - 1e-12:
                continue
            for pressure in range(len(grid["log_pk"])):
                for low_u, middle_u, high_u in triples:
                    triple = (low_u, middle_u, high_u)
                    if valid_native_fixture(grid, low_oh, high_oh, pressure, triple):
                        fixtures.append({
                            "low_oh_index": low_oh,
                            "high_oh_index": high_oh,
                            "pressure_index": int(pressure),
                            "low_u_index": int(low_u),
                            "middle_u_index": int(middle_u),
                            "high_u_index": int(high_u),
                        })
    return fixtures


def fixture_key(fixture: dict[str, int]) -> tuple[int, ...]:
    return tuple(int(fixture[key]) for key in (
        "low_oh_index", "high_oh_index", "pressure_index",
        "low_u_index", "middle_u_index", "high_u_index",
    ))


def interpolate_heldout_log_flux(
    grid: dict[str, Any], fixture: dict[str, int], u_index: int, target_oh: float
) -> np.ndarray:
    low_index = int(fixture["low_oh_index"])
    high_index = int(fixture["high_oh_index"])
    pressure = int(fixture["pressure_index"])
    low_oh, high_oh = float(grid["oh"][low_index]), float(grid["oh"][high_index])
    target = float(target_oh)
    if target < low_oh - 1e-12 or target > high_oh + 1e-12:
        raise ValueError("zero-contrast O/H interpolation would extrapolate beyond fixture endpoints")
    fraction = (target - low_oh) / (high_oh - low_oh)
    first = native_log_flux(grid, low_index, u_index, pressure)
    second = native_log_flux(grid, high_index, u_index, pressure)
    return (1.0 - fraction) * first + fraction * second


def fixture_component_spectra(grid: dict[str, Any], fixture: dict[str, int]) -> dict[str, Any]:
    low_oh_index = int(fixture["low_oh_index"])
    high_oh_index = int(fixture["high_oh_index"])
    middle_u = int(fixture["middle_u_index"])
    low_u = int(fixture["low_u_index"])
    high_u = int(fixture["high_u_index"])
    pressure = int(fixture["pressure_index"])
    oh_low = float(grid["oh"][low_oh_index])
    oh_high = float(grid["oh"][high_oh_index])
    target = P0088.mix_linear_oxygen(oh_low, oh_high, (0.5, 0.5))

    x_at_low_u = interpolate_heldout_log_flux(grid, fixture, low_u, target)
    x_at_mid_u = interpolate_heldout_log_flux(grid, fixture, middle_u, target)
    x_at_high_u = interpolate_heldout_log_flux(grid, fixture, high_u, target)
    low_native_mid_u = native_log_flux(grid, low_oh_index, middle_u, pressure)
    high_native_mid_u = native_log_flux(grid, high_oh_index, middle_u, pressure)
    low_native_low_u = native_log_flux(grid, low_oh_index, low_u, pressure)
    high_native_high_u = native_log_flux(grid, high_oh_index, high_u, pressure)
    low_native_high_u = native_log_flux(grid, low_oh_index, high_u, pressure)
    high_native_low_u = native_log_flux(grid, high_oh_index, low_u, pressure)

    components = {
        "none": (x_at_mid_u, x_at_mid_u),
        "oh_only": (low_native_mid_u, high_native_mid_u),
        "excitation_only": (x_at_low_u, x_at_high_u),
        "joint": (low_native_low_u, high_native_high_u),
        "joint_reversed": (low_native_high_u, high_native_low_u),
    }
    return {
        "target_oh": float(target),
        "component_log_flux": components,
        "zero_contrast_x_at_low_u": x_at_low_u,
        "zero_contrast_x_at_middle_u": x_at_mid_u,
        "zero_contrast_x_at_high_u": x_at_high_u,
        "native_component_oh": [oh_low, oh_high],
    }


def generate_cases(grid: dict[str, Any]) -> dict[str, Any]:
    fixtures = eligible_fixtures(grid)
    if len(fixtures) < MIN_CASES:
        return {
            "supported": False,
            "reason": "fewer_than_64_eligible_base_fixtures",
            "eligible_fixture_count": int(len(fixtures)),
            "selected_fixture_count": 0,
        }
    rng = np.random.Generator(np.random.PCG64(RNG_SEED))
    order = rng.permutation(len(fixtures))
    selected = [fixtures[int(index)] for index in order[:min(REQUESTED_CASES, len(fixtures))]]
    if len({fixture_key(fixture) for fixture in selected}) != len(selected):
        raise AssertionError("selection with replacement repeated an eligible base fixture")
    cases = []
    for fixture in selected:
        components = fixture_component_spectra(grid, fixture)
        ebv = float(P0088.EBV_VALUES[int(rng.integers(len(P0088.EBV_VALUES)))])
        nii_shift = float(P0088.NII_SHIFTS_DEX[int(rng.integers(len(P0088.NII_SHIFTS_DEX)))])
        noise = rng.normal(0.0, P0088.NOISE_SIGMA_DEX, size=len(P0088.LINE_COLUMNS))
        observations = {}
        noiseless = {}
        for arm in ARMS:
            first, second = components["component_log_flux"][arm]
            intrinsic_mix = P0088.mix_hbeta_normalized(first, second, (0.5, 0.5))
            attenuated = P0088.forward_attenuation(intrinsic_mix, ebv, nii_shift)
            noiseless[arm] = attenuated
            observations[arm] = attenuated + noise
        cases.append({
            "fixture": fixture,
            "target_oh": components["target_oh"],
            "components": components,
            "ebv": ebv,
            "nii_shift_dex": nii_shift,
            "noise": noise,
            "noiseless": noiseless,
            "observed": observations,
        })
    return {
        "supported": True,
        "eligible_fixture_count": int(len(fixtures)),
        "selected_fixture_count": int(len(cases)),
        "cases": cases,
        "selected_fixture_keys": [fixture_key(case["fixture"]) for case in cases],
    }


def fit_case_arm(observed: np.ndarray, candidates: dict[str, Any]) -> dict[str, float]:
    values = np.asarray(observed, dtype=float)
    if values.shape != (len(P0088.LINE_COLUMNS),) or np.any(~np.isfinite(values)):
        raise ValueError("arm requires one finite nine-line log-flux observation")
    return {
        "B": float(P0088.profiled_fit_one(values, candidates, "B")["point_oh"]),
        "C": float(P0088.profiled_fit_one(values, candidates, "C")["point_oh"]),
    }


def summarize_cases(cases: list[dict[str, Any]], candidates: dict[str, Any]) -> dict[str, Any]:
    if not cases:
        raise ValueError("no generated cases to fit")
    estimates = {arm: {method: [] for method in METHODS} for arm in ARMS}
    truths = np.asarray([float(case["target_oh"]) for case in cases], dtype=float)
    for case in cases:
        for arm in ARMS:
            fitted = fit_case_arm(case["observed"][arm], candidates)
            for method in METHODS:
                estimates[arm][method].append(fitted[method])
    result: dict[str, Any] = {"fixture_cases": int(len(cases)), "arms": {}}
    errors: dict[str, dict[str, np.ndarray]] = {arm: {} for arm in ARMS}
    for arm in ARMS:
        result["arms"][arm] = {}
        for method in METHODS:
            prediction = np.asarray(estimates[arm][method], dtype=float)
            err = prediction - truths
            errors[arm][method] = err
            result["arms"][arm][method] = {
                "median_signed_bias_dex": float(np.median(err)),
                "mae_dex": float(np.mean(np.abs(err))),
                "mean_signed_bias_dex": float(np.mean(err)),
            }
    contrasts = {}
    for method in METHODS:
        arm_mae = {arm: result["arms"][arm][method]["mae_dex"] for arm in ARMS}
        none_gain = arm_mae["joint"] - arm_mae["none"]
        oh_gain = arm_mae["oh_only"] - arm_mae["none"]
        excitation_gain = arm_mae["excitation_only"] - arm_mae["none"]
        interaction_absolute = (
            np.abs(errors["joint"][method]) - np.abs(errors["oh_only"][method])
            - np.abs(errors["excitation_only"][method]) + np.abs(errors["none"][method])
        )
        interaction_signed = (
            errors["joint"][method] - errors["oh_only"][method]
            - errors["excitation_only"][method] + errors["none"][method]
        )
        contrasts[method] = {
            "oh_only_minus_none_mae_dex": float(oh_gain),
            "excitation_only_minus_none_mae_dex": float(excitation_gain),
            "joint_minus_none_mae_dex": float(none_gain),
            "joint_minus_oh_only_minus_excitation_only_plus_none_mae_dex": float(
                arm_mae["joint"] - arm_mae["oh_only"] - arm_mae["excitation_only"] + arm_mae["none"]
            ),
            "mean_casewise_absolute_error_interaction_dex": float(np.mean(interaction_absolute)),
            "median_casewise_absolute_error_interaction_dex": float(np.median(interaction_absolute)),
            "mean_casewise_signed_error_interaction_dex": float(np.mean(interaction_signed)),
            "reversed_joint_minus_joint_mae_dex": float(arm_mae["joint_reversed"] - arm_mae["joint"]),
            "reversed_joint_median_bias_minus_joint_median_bias_dex": float(
                result["arms"]["joint_reversed"][method]["median_signed_bias_dex"]
                - result["arms"]["joint"][method]["median_signed_bias_dex"]
            ),
        }
    result["contrasts"] = contrasts
    b = contrasts["B"]
    isolated_contribution = max(
        b["oh_only_minus_none_mae_dex"], b["excitation_only_minus_none_mae_dex"]
    )
    result["seven_line_material_mechanism_gate"] = {
        "joint_mae_increase_dex": b["joint_minus_none_mae_dex"],
        "minimum_joint_mae_increase_dex": OH_MATERIAL_GAIN_DEX,
        "largest_isolated_contrast_mae_increase_dex": isolated_contribution,
        "minimum_isolated_contrast_mae_increase_dex": ISOLATED_CONTRAST_GAIN_DEX,
        "passed": bool(
            b["joint_minus_none_mae_dex"] >= OH_MATERIAL_GAIN_DEX
            and isolated_contribution >= ISOLATED_CONTRAST_GAIN_DEX
        ),
    }
    return result


def realized_ranges(grid: dict[str, Any], cases: list[dict[str, Any]]) -> dict[str, Any]:
    oh_gaps = np.asarray([
        float(grid["oh"][case["fixture"]["high_oh_index"]]
              - grid["oh"][case["fixture"]["low_oh_index"]]) for case in cases
    ])
    u_gaps = np.asarray([
        float(grid["log_u"][case["fixture"]["high_u_index"]]
              - grid["log_u"][case["fixture"]["low_u_index"]]) for case in cases
    ])
    pressures = sorted({int(case["fixture"]["pressure_index"]) for case in cases})
    oh_pairs = {
        (int(case["fixture"]["low_oh_index"]), int(case["fixture"]["high_oh_index"]))
        for case in cases
    }
    native_corners = {
        (oh_index, u_index, int(case["fixture"]["pressure_index"]))
        for case in cases
        for oh_index in (int(case["fixture"]["low_oh_index"]), int(case["fixture"]["high_oh_index"]))
        for u_index in (
            int(case["fixture"]["low_u_index"]), int(case["fixture"]["middle_u_index"]),
            int(case["fixture"]["high_u_index"]),
        )
    }

    def summary(values: np.ndarray) -> dict[str, float]:
        return {"min": float(np.min(values)), "median": float(np.median(values)), "max": float(np.max(values))}

    return {
        "distinct_heldout_oh_pairs": int(len(oh_pairs)),
        "distinct_native_corner_spectra_used": int(len(native_corners)),
        "pressure_node_count": int(len(pressures)),
        "heldout_oh_pair_separation_dex": summary(oh_gaps),
        "symmetric_logu_low_high_span_dex": summary(u_gaps),
    }


def run_on_grid(grid: dict[str, Any]) -> dict[str, Any]:
    generated = generate_cases(grid)
    if not generated["supported"]:
        return {
            "protocol": PROTOCOL,
            "status": "failed_fixture_support_gate",
            "eligibility": {key: value for key, value in generated.items() if key != "cases"},
            "minimum_fixture_count": MIN_CASES,
            "scores_computed": False,
        }
    prepared = P0088.build_training_fit_grid(grid)
    candidates = P0088.candidate_models(prepared)
    summarized = summarize_cases(generated["cases"], candidates)
    selected_keys = generated["selected_fixture_keys"]
    if len(set(selected_keys)) != len(selected_keys):
        raise AssertionError("duplicate fixture survived the P-0110 no-replacement selector")
    return {
        "protocol": PROTOCOL,
        "status": "scored",
        "scope": "within-family synthetic MAPPINGS contrast; not an aperture or population prediction",
        "grid_sha256": P0088.GRID_SHA256 if grid.get("rows") is not None else "synthetic-only fixture",
        "selection": {
            "seed": RNG_SEED,
            "generator": "NumPy PCG64; one permutation of eligible base fixtures, no replacement",
            "eligible_base_fixtures": int(generated["eligible_fixture_count"]),
            "selected_fixtures": int(generated["selected_fixture_count"]),
            "requested_fixtures": REQUESTED_CASES,
            "minimum_fixtures": MIN_CASES,
            "no_fixture_repeated": True,
            "independent_fixture_unit_note": "fixture-level descriptive counts only; native model components may recur",
        },
        "construction": {
            "fit_bank": "P-0088 odd-interior-O/H holdout, native U/P fit axes, and 0.025-dex interpolation",
            "heldout_endpoints_only": True,
            "weighted_target": "12+log10 of equal linear-O/H mixture of the two held-out native endpoints",
            "zero_metallicity_contrast": "both components at target x by linear interpolation of raw native log flux between held-out endpoint spectra at each component U",
            "high_metallicity_contrast": "original low/high held-out O/H endpoint spectra",
            "no_excitation_contrast": "both components at symmetric midpoint logU",
            "excitation_contrast": "low/high logU at fixed common native pressure; low O/H is paired with low U in joint arm",
            "reversed_sensitivity": "low O/H paired with high U and high O/H paired with low U only in joint_reversed arm",
            "equal_hbeta_weights": [0.5, 0.5],
            "shared_across_all_five_arms": ["E(B-V)", "[NII]6583 shift", "nine-dimensional Gaussian noise vector"],
            "noise": "P-0088 independent Gaussian log-flux scales; each arm B and C fits the same observed vector",
            "single_radiation_model_family": True,
            "all_required_native_corners_positive_finite_in_all_nine_lines": True,
        },
        "realized_contrast_ranges": realized_ranges(grid, generated["cases"]),
        "fit_bank": {
            "training_native_oh_indices": prepared["training_indices"].astype(int).tolist(),
            "heldout_native_oh_indices": prepared["heldout_indices"].astype(int).tolist(),
            "heldout_flux_values_accessible_to_candidate_bank": False,
            "candidate_model_count": int(len(candidates["log_flux"])),
        },
        "results": summarized,
        "no_observed_galaxy_transfer_claim": True,
    }


def synthetic_grid() -> dict[str, Any]:
    oh = np.asarray([8.00 + 0.10 * index for index in range(13)], dtype=float)
    log_u = np.asarray([-4.0, -3.5, -3.0, -2.5, -2.0, -1.5, -1.0], dtype=float)
    log_pk = np.asarray([4.5, 5.0, 5.5, 6.0, 6.5], dtype=float)
    flux = np.empty((len(oh), len(log_u), len(log_pk), len(P0088.LINE_COLUMNS)), dtype=float)
    for oi, abundance in enumerate(oh):
        z = abundance - 8.5
        for ui, ionization in enumerate(log_u):
            u = ionization + 2.5
            for pi, pressure in enumerate(log_pk):
                p = pressure - 5.5
                logs = np.asarray([
                    0.0,
                    0.455 + 0.012 * z + 0.004 * p,
                    -0.35 + 0.70 * z + 0.31 * u + 0.10 * z * u - 0.025 * p,
                    -0.70 + 1.08 * z - 0.13 * u + 0.06 * z * u + 0.018 * p,
                    0.15 + 0.11 * z + 0.39 * u - 0.04 * z * u - 0.02 * p,
                    -0.15 + 0.09 * z + 0.05 * u - 0.03 * z * u - 0.02 * p,
                    -0.30 + 0.12 * z + 0.04 * u + 0.08 * p,
                    -1.10 + 0.51 * z + 0.24 * u + 0.03 * z * u - 0.01 * p,
                    -0.60 + 0.29 * z + 0.34 * u + 0.02 * z * u - 0.02 * p,
                ], dtype=float)
                flux[oi, ui, pi] = 10.0 ** logs
    return {
        "oh": oh,
        "log_u": log_u,
        "log_pk": log_pk,
        "flux": flux,
        "rows": int(np.prod(flux.shape[:3])),
    }


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    grid = synthetic_grid()
    heldout, training = P0088.heldout_and_training_oh_indices(len(grid["oh"]))
    check(set(heldout.tolist()).isdisjoint(training.tolist()), "native O/H holdout and training indices overlap")
    prepared = P0088.build_training_fit_grid(grid)
    candidates = P0088.candidate_models(prepared)
    check(set(prepared["heldout_indices"].tolist()) == set(heldout.tolist()),
          "P-0088 held-out O/H rule was not reused")
    check(len(symmetric_u_triples(grid["log_u"])) >= 3,
          "expanded fixture lacks symmetric U triples above the minimum gap")

    fixtures = eligible_fixtures(grid)
    check(len(fixtures) >= MIN_CASES, "synthetic fixtures do not satisfy the 64-case minimum")
    check(all(
        fixture["low_oh_index"] in set(heldout.tolist())
        and fixture["high_oh_index"] in set(heldout.tolist())
        and grid["oh"][fixture["high_oh_index"]] - grid["oh"][fixture["low_oh_index"]] >= MIN_OH_SEPARATION_DEX - 1e-12
        for fixture in fixtures
    ), "eligible fixture includes a non-heldout endpoint or insufficient O/H separation")
    check(all(valid_native_fixture(
        grid, fixture["low_oh_index"], fixture["high_oh_index"], fixture["pressure_index"],
        (fixture["low_u_index"], fixture["middle_u_index"], fixture["high_u_index"])
    ) for fixture in fixtures), "invalid nine-line native corner entered fixture pool")

    first_generated = generate_cases(grid)
    second_generated = generate_cases(grid)
    check(first_generated["supported"] and first_generated["selected_fixture_count"] == REQUESTED_CASES,
          "synthetic selector did not produce the frozen fixture count")
    check(first_generated["selected_fixture_keys"] == second_generated["selected_fixture_keys"],
          "single-seed PCG64 fixture order is not reproducible")
    check(len(set(first_generated["selected_fixture_keys"])) == REQUESTED_CASES,
          "fixture selector reused a base fixture")

    case = first_generated["cases"][0]
    components = case["components"]
    target = float(case["target_oh"])
    fixture = case["fixture"]
    low_idx, high_idx = fixture["low_oh_index"], fixture["high_oh_index"]
    native_oh_low, native_oh_high = float(grid["oh"][low_idx]), float(grid["oh"][high_idx])
    arm_oh = {
        "none": (target, target),
        "oh_only": (native_oh_low, native_oh_high),
        "excitation_only": (target, target),
        "joint": (native_oh_low, native_oh_high),
        "joint_reversed": (native_oh_low, native_oh_high),
    }
    check(all(math.isclose(P0088.mix_linear_oxygen(first_oh, second_oh, (0.5, 0.5)), target,
                           rel_tol=0.0, abs_tol=1e-12)
              for first_oh, second_oh in arm_oh.values()),
          "one contrast arm changed the common equal-weight linear-O/H target")
    f = (target - float(grid["oh"][low_idx])) / float(grid["oh"][high_idx] - grid["oh"][low_idx])
    manual = ((1.0 - f) * np.log10(grid["flux"][low_idx, fixture["middle_u_index"], fixture["pressure_index"]])
              + f * np.log10(grid["flux"][high_idx, fixture["middle_u_index"], fixture["pressure_index"]]))
    check(np.allclose(components["zero_contrast_x_at_middle_u"], manual, rtol=0.0, atol=1e-12),
          "zero-contrast spectrum did not use linear interpolation of endpoint native log flux")
    check(np.array_equal(case["noise"], case["noise"].copy())
          and all(np.allclose(case["observed"][arm] - case["noiseless"][arm], case["noise"], rtol=0.0, atol=1e-15)
                  for arm in ARMS),
          "the same nine-dimensional noise draw was not applied to each contrast arm")
    check(case["ebv"] in P0088.EBV_VALUES and case["nii_shift_dex"] in P0088.NII_SHIFTS_DEX
          and all(np.allclose(
              case["noiseless"][arm],
              P0088.forward_attenuation(
                  P0088.mix_hbeta_normalized(*components["component_log_flux"][arm], (0.5, 0.5)),
                  case["ebv"], case["nii_shift_dex"],
              ),
              rtol=0.0, atol=1e-15,
          ) for arm in ARMS),
          "shared foreground dust or N-line nuisance was not applied consistently to all arms")
    for arm in ARMS:
        mixed = P0088.mix_hbeta_normalized(*components["component_log_flux"][arm], (0.5, 0.5))
        check(math.isclose(float(mixed[0]), 0.0, abs_tol=1e-12),
              "Hbeta-normalized mix changed its equal-weight normalization")

    changed = {key: value.copy() if isinstance(value, np.ndarray) else value for key, value in grid.items()}
    changed["flux"][heldout] *= 2.4
    prepared_changed = P0088.build_training_fit_grid(changed)
    check(np.allclose(prepared["fit_log_flux"], prepared_changed["fit_log_flux"], equal_nan=True),
          "candidate fit bank accessed raw held-out O/H flux values")
    check(np.all(np.isfinite(candidates["log_flux"])) and np.all(np.isfinite(candidates["oh"])),
          "P-0088 shared candidate bank contains invalid fit support")

    small_summary = summarize_cases(first_generated["cases"][:2], candidates)
    check(set(small_summary["arms"]) == set(ARMS)
          and all(set(small_summary["arms"][arm]) == set(METHODS) for arm in ARMS),
          "B/C fit did not use all five shared contrast arms")
    check(np.isfinite([
        small_summary["arms"][arm][method]["mae_dex"] for arm in ARMS for method in METHODS
    ]).all(), "synthetic B/C arm metrics are nonfinite")
    check(small_summary["seven_line_material_mechanism_gate"]["minimum_joint_mae_increase_dex"] == OH_MATERIAL_GAIN_DEX,
          "seven-line material mechanism threshold changed")

    return {
        "protocol": PROTOCOL,
        "status": "synthetic_checks_passed",
        "synthetic_assertions": checks,
        "real_grid_rows_or_outcomes_read": False,
        "synthetic_eligible_fixtures": int(len(fixtures)),
        "synthetic_selected_fixtures": int(first_generated["selected_fixture_count"]),
        "synthetic_fit_cases_exercised": 2,
    }


def score(grid_path: Path = GRID_PATH, manifest_path: Path = GRID_MANIFEST) -> dict[str, Any]:
    P0088.verify_grid_pin(grid_path, manifest_path)
    grid = P0088.read_native_grid(grid_path)
    result = run_on_grid(grid)
    if result.get("status") == "scored":
        result["grid_sha256"] = P0088.GRID_SHA256
        result["source_release"] = "P-0088 pinned NebulaBayes 0.9.9 MAPPINGS 5.1 H II-region grid"
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only checks")
    modes.add_argument("--score", action="store_true", help="run the pinned real-grid synthetic contrast study")
    parser.add_argument("--grid", type=Path, default=GRID_PATH)
    parser.add_argument("--manifest", type=Path, default=GRID_MANIFEST)
    args = parser.parse_args()
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else score(args.grid, args.manifest)
    except Exception as error:
        result = {
            "protocol": PROTOCOL,
            "status": "synthetic_check_failed" if args.self_test else "blocked_before_score",
            "reason": str(error),
            "real_scores_computed": False,
        }
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
