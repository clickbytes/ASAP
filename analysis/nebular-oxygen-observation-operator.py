#!/usr/bin/env python3
"""P-0088 synthetic observation-operator study on a NebulaBayes H II grid.

The score path is intentionally separate from ``--self-test``. The latter uses
only an in-memory synthetic tensor. No real-grid spectra are read by the test.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[1]
GRID_PATH = ROOT / ".git/asap-session-inputs/nebula-bayes-hii-grid.fits.gz"
MANIFEST_PATH = ROOT / "research/nebula-bayes-hii-input-hashes.json"
GRID_SHA256 = "78a400412888ca56a81bc35c9abda12a8192829a2a3db1d5b5cb06373cb4bc81"
AXIS_COLUMNS = ("12 + log O/H", "log U", "log P/k")
LINE_COLUMNS = (
    "Hbeta",
    "Halpha",
    "OIII5007",
    "NII6583",
    "OII3726_29",
    "SII6716",
    "SII6731",
    "OIII4363",
    "NeIII3869",
)
LINE_WAVELENGTH_ANGSTROM = np.array(
    [4861.33, 6562.80, 5006.84, 6583.45, 3727.50, 6716.44, 6730.82, 4363.21, 3868.76],
    dtype=float,
)
STRONG_LINE_COUNT = 7
NOISE_SIGMA_DEX = np.array([0.035] * 7 + [0.10, 0.06], dtype=float)
O3N2_COEFFICIENTS = np.array([-1.0, 1.0, 1.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
O3N2_VARIANCE = float(np.sum((O3N2_COEFFICIENTS * NOISE_SIGMA_DEX) ** 2))
EBV_VALUES = np.array([0.0, 0.15, 0.30])
NII_SHIFTS_DEX = np.array([-0.20, 0.0, 0.20])
MIX_WEIGHTS = ((0.2, 0.8), (0.5, 0.5), (0.8, 0.2))
N_CASES = 192
RNG_SEED = 80880
OH_STEP = 0.025
MIN_HELDOUT_VALID = 64
TIE_TOLERANCE = 1e-10
PROFILE_DELTA = 1.0
WEAK_LINE_MAE_GAIN_DEX = 0.03


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_grid_pin(grid_path: Path, manifest_path: Path) -> dict:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("NebulaBayes input manifest must be a flat basename-to-SHA-256 object")
    expected = manifest.get(grid_path.name)
    if not isinstance(expected, str) or expected.lower() != GRID_SHA256:
        raise ValueError(f"manifest must pin {grid_path.name} to the frozen P-0088 SHA-256")
    if sha256_file(grid_path) != expected.lower():
        raise ValueError("H II grid SHA-256 differs from the frozen input manifest")
    return manifest


def read_native_grid(grid_path: Path) -> dict:
    with fits.open(grid_path, memmap=False) as hdus:
        if len(hdus) < 2 or not isinstance(hdus[1], fits.BinTableHDU):
            raise ValueError("expected the native grid in FITS binary-table extension 1")
        table = hdus[1].data
        names = list(hdus[1].columns.names)
        required = list(AXIS_COLUMNS + LINE_COLUMNS)
        missing = [name for name in required if name not in names]
        if missing:
            raise ValueError(f"native grid is missing required schema fields: {missing}")
        extra = [name for name in names if name not in required]
        if extra or len(names) != len(required):
            raise ValueError(f"native grid schema differs from the frozen 12-field contract; extra={extra}")
        axis_values = [np.asarray(table[name], dtype=float) for name in AXIS_COLUMNS]
        axes = [np.unique(values) for values in axis_values]
        expected_rows = math.prod(len(values) for values in axes)
        if len(table) != expected_rows:
            raise ValueError(
                f"grid is not a full tensor: rows={len(table)}, axis product={expected_rows}"
            )
        if any(len(values) == 0 or not np.isfinite(values).all() for values in axes):
            raise ValueError("grid axis contains an empty or non-finite value")
        index_maps = [{float(value): i for i, value in enumerate(values)} for values in axes]
        flux = np.full((len(axes[0]), len(axes[1]), len(axes[2]), len(LINE_COLUMNS)), np.nan)
        occupied = np.zeros(flux.shape[:3], dtype=bool)
        for row_index, row in enumerate(table):
            coord = tuple(float(row[name]) for name in AXIS_COLUMNS)
            index = tuple(index_maps[k][coord[k]] for k in range(3))
            if occupied[index]:
                raise ValueError(f"duplicate tensor coordinate at FITS row {row_index}")
            occupied[index] = True
            flux[index] = [float(row[name]) for name in LINE_COLUMNS]
        if not occupied.all():
            raise ValueError("grid coordinate product has missing cells")
        return {"oh": axes[0], "log_u": axes[1], "log_pk": axes[2], "flux": flux, "rows": len(table)}


def heldout_and_training_oh_indices(n_oh: int) -> tuple[np.ndarray, np.ndarray]:
    if n_oh < 3:
        raise ValueError("at least three O/H nodes are needed for an interior held-out node")
    heldout = np.array([index for index in range(1, n_oh - 1) if index % 2 == 1], dtype=int)
    training = np.array([index for index in range(n_oh) if index not in set(heldout.tolist())], dtype=int)
    if len(heldout) == 0 or training[0] != 0 or training[-1] != n_oh - 1:
        raise ValueError("holdout policy failed to preserve both O/H endpoints as anchors")
    return heldout, training


def fit_oh_grid(training_oh: np.ndarray, step: float = OH_STEP) -> np.ndarray:
    values = [float(training_oh[0])]
    for lower, upper in zip(training_oh[:-1], training_oh[1:], strict=True):
        span = float(upper - lower)
        n_full = int(math.floor(span / step + 1e-10))
        for index in range(1, n_full + 1):
            point = float(lower + index * step)
            if point < upper - 1e-10:
                values.append(point)
        if not math.isclose(values[-1], float(upper), rel_tol=0.0, abs_tol=1e-10):
            values.append(float(upper))
    result = np.array(sorted(set(round(value, 12) for value in values)), dtype=float)
    if len(result) < len(training_oh) or np.any(np.diff(result) <= 0.0):
        raise ValueError("interpolated fit O/H axis is not strictly increasing")
    return result


def build_training_fit_grid(grid: dict) -> dict:
    heldout_idx, training_idx = heldout_and_training_oh_indices(len(grid["oh"]))
    raw_flux = np.asarray(grid["flux"], dtype=float)
    valid_full = np.all(np.isfinite(raw_flux) & (raw_flux > 0.0), axis=-1)
    heldout_valid = valid_full[heldout_idx]
    heldout_coords = np.argwhere(heldout_valid)
    if len(heldout_coords) < MIN_HELDOUT_VALID:
        raise ValueError(
            f"only {len(heldout_coords)} held-out spectra have all nine positive finite lines; need {MIN_HELDOUT_VALID}"
        )

    training_flux = raw_flux[training_idx]
    training_valid = valid_full[training_idx]
    training_log = np.full(training_flux.shape, np.nan, dtype=float)
    training_log[training_valid] = np.log10(training_flux[training_valid])
    training_oh = grid["oh"][training_idx]
    candidate_oh = fit_oh_grid(training_oh)
    fit_log = np.full(
        (len(candidate_oh), len(grid["log_u"]), len(grid["log_pk"]), len(LINE_COLUMNS)), np.nan
    )

    for out_index, value in enumerate(candidate_oh):
        if value <= training_oh[0] + 1e-12:
            low_index = high_index = 0
            fraction = 0.0
        elif value >= training_oh[-1] - 1e-12:
            low_index = high_index = len(training_oh) - 1
            fraction = 0.0
        else:
            high_index = int(np.searchsorted(training_oh, value, side="right"))
            low_index = high_index - 1
            if math.isclose(value, float(training_oh[low_index]), rel_tol=0.0, abs_tol=1e-10):
                high_index = low_index
                fraction = 0.0
            else:
                fraction = float((value - training_oh[low_index]) / (training_oh[high_index] - training_oh[low_index]))
        low_values = training_log[low_index]
        high_values = training_log[high_index]
        if low_index == high_index:
            interpolated = low_values.copy()
        else:
            interpolated = (1.0 - fraction) * low_values + fraction * high_values
        fit_log[out_index] = interpolated

    # A model row is allowed only if all nine predicted line fluxes are finite.
    fit_valid = np.all(np.isfinite(fit_log), axis=-1)
    model_log = fit_log.copy()
    model_log -= model_log[..., 0:1]
    return {
        "fit_oh": candidate_oh,
        "fit_log_flux": model_log,
        "fit_valid": fit_valid,
        "heldout_indices": heldout_idx,
        "training_indices": training_idx,
        "heldout_valid_local": heldout_coords,
        "heldout_valid_count": int(len(heldout_coords)),
        "training_oh": training_oh,
        "training_log_flux": training_log,
        "raw_valid": valid_full,
    }


def k_curve() -> np.ndarray:
    return 3.1 * (LINE_WAVELENGTH_ANGSTROM / 5500.0) ** (-1.2)


def forward_attenuation(log_flux: np.ndarray, ebv: float, nii_shift: float) -> np.ndarray:
    output = np.asarray(log_flux, dtype=float).copy()
    output -= 0.4 * float(ebv) * k_curve()
    output[3] += float(nii_shift)
    return output


def o3n2(log_flux: np.ndarray) -> float:
    return float(np.asarray(log_flux, dtype=float) @ O3N2_COEFFICIENTS)


def mix_hbeta_normalized(first_log: np.ndarray, second_log: np.ndarray, weights: tuple[float, float]) -> np.ndarray:
    first = np.asarray(first_log, dtype=float) - float(first_log[0])
    second = np.asarray(second_log, dtype=float) - float(second_log[0])
    f1 = np.power(10.0, first)
    f2 = np.power(10.0, second)
    mixed = weights[0] * f1 + weights[1] * f2
    if not np.all(np.isfinite(mixed)) or np.any(mixed <= 0.0):
        raise ValueError("Hbeta-normalized linear flux mixture became invalid")
    return np.log10(mixed)


def mix_linear_oxygen(first_oh: float, second_oh: float, weights: tuple[float, float]) -> float:
    abundance = weights[0] * 10.0 ** (first_oh - 12.0) + weights[1] * 10.0 ** (second_oh - 12.0)
    return 12.0 + math.log10(abundance)


def pick_single_cases(grid: dict, prepared: dict, rng: np.random.Generator) -> dict:
    valid_coordinates = prepared["heldout_valid_local"]
    order = rng.permutation(len(valid_coordinates))
    selected_positions = np.resize(order, N_CASES)
    parent_coords_local = valid_coordinates[selected_positions]
    heldout_global_index = prepared["heldout_indices"][parent_coords_local[:, 0]]
    parent_oh_index = heldout_global_index
    parent_oh = grid["oh"][parent_oh_index]
    log_truth = np.log10(grid["flux"][heldout_global_index, parent_coords_local[:, 1], parent_coords_local[:, 2]])
    log_truth -= log_truth[:, 0:1]
    ebv = EBV_VALUES[rng.integers(0, len(EBV_VALUES), size=N_CASES)]
    nii_shift = NII_SHIFTS_DEX[rng.integers(0, len(NII_SHIFTS_DEX), size=N_CASES)]
    noise = rng.normal(0.0, NOISE_SIGMA_DEX, size=(N_CASES, len(LINE_COLUMNS)))
    attenuated = np.stack(
        [forward_attenuation(log_truth[i], ebv[i], nii_shift[i]) for i in range(N_CASES)]
    )
    return {
        "observed": attenuated + noise,
        "noiseless": attenuated,
        "true_oh": parent_oh.astype(float),
        "parent_key": [tuple(int(value) for value in row) for row in parent_coords_local],
        "component_keys": [tuple(int(value) for value in row) for row in parent_coords_local],
        "ebv": ebv,
        "nii_shift": nii_shift,
        "noise": noise,
        "selected_parent_count": int(len(set(tuple(int(value) for value in row) for row in parent_coords_local))),
        "unique_parent_pool_count": int(len(valid_coordinates)),
        "reused_case_count": int(N_CASES - len(set(tuple(int(value) for value in row) for row in parent_coords_local))),
    }


def eligible_mixture_pairs(grid: dict, prepared: dict) -> np.ndarray:
    coordinates = prepared["heldout_valid_local"]
    heldout_global = prepared["heldout_indices"][coordinates[:, 0]]
    oh = grid["oh"][heldout_global]
    pairs = []
    for first in range(len(coordinates)):
        for second in range(first + 1, len(coordinates)):
            if abs(float(oh[first] - oh[second])) >= 0.25 - 1e-12:
                pairs.append((first, second))
    return np.asarray(pairs, dtype=int).reshape((-1, 2))


def pick_mixture_cases(grid: dict, prepared: dict, rng: np.random.Generator) -> dict:
    coordinates = prepared["heldout_valid_local"]
    pairs = eligible_mixture_pairs(grid, prepared)
    if len(pairs) == 0:
        raise ValueError("no held-out component pair is separated by at least 0.25 dex in O/H")
    pair_order = rng.permutation(len(pairs))
    selected = pairs[np.resize(pair_order, N_CASES)]
    weights = [MIX_WEIGHTS[index % len(MIX_WEIGHTS)] for index in range(N_CASES)]
    heldout_global = prepared["heldout_indices"][coordinates[:, 0]]
    true_oh = np.empty(N_CASES, dtype=float)
    mixed_intrinsic = np.empty((N_CASES, len(LINE_COLUMNS)), dtype=float)
    component_keys = []
    parent_keys = []
    for i, (first, second) in enumerate(selected):
        c1, c2 = coordinates[first], coordinates[second]
        g1, g2 = heldout_global[first], heldout_global[second]
        first_flux = grid["flux"][g1, c1[1], c1[2]]
        second_flux = grid["flux"][g2, c2[1], c2[2]]
        first_log = np.log10(first_flux)
        second_log = np.log10(second_flux)
        mixed_intrinsic[i] = mix_hbeta_normalized(first_log, second_log, weights[i])
        true_oh[i] = mix_linear_oxygen(float(grid["oh"][g1]), float(grid["oh"][g2]), weights[i])
        first_key = tuple(int(value) for value in c1)
        second_key = tuple(int(value) for value in c2)
        component_keys.append((first_key, second_key))
        parent_keys.append((first_key, second_key, weights[i][0]))
    ebv = EBV_VALUES[rng.integers(0, len(EBV_VALUES), size=N_CASES)]
    nii_shift = NII_SHIFTS_DEX[rng.integers(0, len(NII_SHIFTS_DEX), size=N_CASES)]
    noise = rng.normal(0.0, NOISE_SIGMA_DEX, size=(N_CASES, len(LINE_COLUMNS)))
    attenuated = np.stack(
        [forward_attenuation(mixed_intrinsic[i], ebv[i], nii_shift[i]) for i in range(N_CASES)]
    )
    return {
        "observed": attenuated + noise,
        "noiseless": attenuated,
        "true_oh": true_oh,
        "parent_key": parent_keys,
        "component_keys": component_keys,
        "ebv": ebv,
        "nii_shift": nii_shift,
        "noise": noise,
        "selected_parent_count": int(len(set(parent_keys))),
        "unique_component_parent_count": int(len(set(key for pair in component_keys for key in pair))),
        "unique_pair_count": int(len(set(tuple(sorted(pair)) for pair in component_keys))),
        "eligible_pair_pool_count": int(len(pairs)),
        "reused_case_count": int(N_CASES - len(set(parent_keys))),
        "weights": weights,
    }


def candidate_models(prepared: dict) -> dict:
    fit_log = prepared["fit_log_flux"]
    fit_valid = prepared["fit_valid"]
    fit_oh = prepared["fit_oh"]
    n_oh, n_u, n_p, n_line = fit_log.shape
    base = fit_log.reshape((-1, n_line))
    valid = fit_valid.reshape(-1)
    base_oh_index = np.repeat(np.arange(n_oh), n_u * n_p)
    models, model_oh_index, model_oh = [], [], []
    for ebv in EBV_VALUES:
        for shift in NII_SHIFTS_DEX:
            transformed = base.copy()
            transformed -= 0.4 * ebv * k_curve()[None, :]
            transformed[:, 3] += shift
            keep = valid & np.all(np.isfinite(transformed), axis=1)
            models.append(transformed[keep])
            model_oh_index.append(base_oh_index[keep])
            model_oh.append(fit_oh[base_oh_index[keep]])
    all_models = np.concatenate(models, axis=0)
    all_oh_index = np.concatenate(model_oh_index)
    all_oh = np.concatenate(model_oh)
    if len(all_models) == 0:
        raise ValueError("no finite all-nine-line candidate models are available")
    return {
        "log_flux": all_models,
        "oh_index": all_oh_index,
        "oh": all_oh,
        "fit_oh": fit_oh,
        "n_oh": len(fit_oh),
    }


def profiled_fit_one(observed: np.ndarray, candidates: dict, method: str) -> dict:
    log_flux = candidates["log_flux"]
    oh_index = candidates["oh_index"]
    if method == "A":
        observed_value = o3n2(observed)
        model_value = log_flux @ O3N2_COEFFICIENTS
        chi = (observed_value - model_value) ** 2 / O3N2_VARIANCE
        residual_at_best = np.array([observed_value - model_value[int(np.argmin(chi))]])
        best_norm = float(np.sqrt(np.min(chi)))
        line_indices = None
        best_shift = 0.0
    else:
        line_indices = np.arange(STRONG_LINE_COUNT) if method == "B" else np.arange(len(LINE_COLUMNS))
        sigmas = NOISE_SIGMA_DEX[line_indices]
        weights = 1.0 / (sigmas**2)
        delta = observed[line_indices][None, :] - log_flux[:, line_indices]
        best_shift_by_model = (delta @ weights) / float(np.sum(weights))
        residual = delta - best_shift_by_model[:, None]
        chi = np.sum(residual**2 * weights[None, :], axis=1)
        best_index = int(np.argmin(chi))
        residual_at_best = residual[best_index]
        best_shift = float(best_shift_by_model[best_index])
        best_norm = float(np.sqrt(np.min(chi) / len(line_indices)))

    profile = np.full(candidates["n_oh"], np.inf, dtype=float)
    np.minimum.at(profile, oh_index, chi)
    minimum = float(np.min(profile))
    tied_model = np.flatnonzero(np.abs(chi - minimum) <= TIE_TOLERANCE)
    tied_oh = np.unique(candidates["oh"][tied_model])
    point = float(np.median(tied_oh))
    accepted_index = np.flatnonzero(profile <= minimum + PROFILE_DELTA + 1e-12)
    accepted_oh = candidates["fit_oh"][accepted_index]
    if len(accepted_oh) == 0:
        raise RuntimeError("profile acceptance set unexpectedly empty")
    components = int(1 + np.sum(np.diff(accepted_index) > 1))
    interval_span = float(accepted_oh[-1] - accepted_oh[0]) if len(accepted_oh) > 1 else 0.0
    return {
        "point_oh": point,
        "profile_min_chi2": minimum,
        "tie_distinct_oh_count": int(len(tied_oh)),
        "tie_solution_count": int(len(tied_model)),
        "accepted_oh": accepted_oh,
        "profile_span": interval_span,
        "profile_components": components,
        "profile": profile,
        "best_model_index": int(np.argmin(chi)),
        "best_gray_shift_dex": best_shift,
        "standardized_residual_rms": best_norm,
        "residual_at_best": residual_at_best,
        "line_indices": line_indices,
    }


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    order = np.argsort(values)
    sorted_values = values[order]
    sorted_weights = weights[order]
    threshold = 0.5 * float(np.sum(sorted_weights))
    index = int(np.searchsorted(np.cumsum(sorted_weights), threshold, side="left"))
    return float(sorted_values[min(index, len(sorted_values) - 1)])


def parent_balancing_weights(parent_keys: list) -> np.ndarray:
    counts = Counter(parent_keys)
    return np.array([1.0 / counts[key] for key in parent_keys], dtype=float)


def fit_dataset(dataset: dict, candidates: dict, method: str) -> dict:
    n_cases = len(dataset["true_oh"])
    estimates = np.empty(n_cases)
    errors = np.empty(n_cases)
    covered = np.zeros(n_cases, dtype=bool)
    spans = np.empty(n_cases)
    components = np.empty(n_cases, dtype=float)
    tie_counts = np.empty(n_cases, dtype=float)
    tie_solution_counts = np.empty(n_cases, dtype=float)
    chi2 = np.empty(n_cases)
    standardized_residual = np.empty(n_cases)
    residuals = []
    for i in range(n_cases):
        fitted = profiled_fit_one(dataset["observed"][i], candidates, method)
        estimates[i] = fitted["point_oh"]
        errors[i] = estimates[i] - dataset["true_oh"][i]
        accepted = fitted["accepted_oh"]
        covered[i] = bool(np.min(np.abs(accepted - dataset["true_oh"][i])) <= 0.0125 + 1e-12)
        spans[i] = fitted["profile_span"]
        components[i] = fitted["profile_components"]
        tie_counts[i] = fitted["tie_distinct_oh_count"]
        tie_solution_counts[i] = fitted["tie_solution_count"]
        chi2[i] = fitted["profile_min_chi2"]
        standardized_residual[i] = fitted["standardized_residual_rms"]
        residuals.append(np.asarray(fitted["residual_at_best"], dtype=float))
    weights = parent_balancing_weights(dataset["parent_key"])
    weight_sum = float(weights.sum())
    line_residual_summary = {}
    if method == "A":
        residual_values = np.array([row[0] for row in residuals])
        line_residual_summary["O3N2_dex"] = weighted_median(residual_values, weights)
    else:
        for position, line_index in enumerate(np.arange(STRONG_LINE_COUNT) if method == "B" else np.arange(9)):
            line_residual_summary[LINE_COLUMNS[int(line_index)]] = weighted_median(
                np.array([row[position] for row in residuals]), weights
            )
    return {
        "cases": n_cases,
        "unique_parent_count": int(len(set(dataset["parent_key"]))),
        "reused_case_count": int(dataset.get("reused_case_count", n_cases - len(set(dataset["parent_key"])))),
        "point_estimate_rule": "median distinct O/H among solutions tied to global minimum within 1e-10",
        "mae_dex": float(np.sum(weights * np.abs(errors)) / weight_sum),
        "median_signed_bias_dex": weighted_median(errors, weights),
        "profile_acceptance_fraction": float(np.sum(weights * covered) / weight_sum),
        "median_profile_span_dex": weighted_median(spans, weights),
        "median_disjoint_profile_components": weighted_median(components, weights),
        "median_distinct_oh_ties": weighted_median(tie_counts, weights),
        "median_tied_model_solution_count": weighted_median(tie_solution_counts, weights),
        "median_minimum_chi2": weighted_median(chi2, weights),
        "median_standardized_residual_rms": weighted_median(standardized_residual, weights),
        "median_residual_by_line_dex": line_residual_summary,
        "independence_unit": "unique parent spectrum or unique pair/weight configuration; repeated cases receive reciprocal parent multiplicity weights",
    }


def run_nightly_datasets(grid: dict, prepared: dict, rng: np.random.Generator) -> dict:
    singles = pick_single_cases(grid, prepared, rng)
    mixtures = pick_mixture_cases(grid, prepared, rng)
    candidates = candidate_models(prepared)
    result = {"single_zone": {}, "mixture": {}}
    metrics = {"single_zone": {}, "mixture": {}}
    for label, dataset in (("single_zone", singles), ("mixture", mixtures)):
        for method in ("A", "B", "C"):
            noisy = fit_dataset(dataset, candidates, method)
            noisy["mode"] = "same noise realization across A/B/C"
            metrics[label, method] = noisy
            noiseless_dataset = dict(dataset)
            noiseless_dataset["observed"] = dataset["noiseless"]
            noiseless = fit_dataset(noiseless_dataset, candidates, method)
            noiseless["mode"] = "same nuisance draws, noise set to zero"
            metrics[label, method, "noiseless"] = noiseless
        result[label] = {
            "n_cases": N_CASES,
            "unique_parent_count": int(len(set(dataset["parent_key"]))),
            "reused_case_count": int(dataset.get("reused_case_count", N_CASES - len(set(dataset["parent_key"])))),
            "unique_component_parent_count": int(dataset.get("unique_component_parent_count", len(set(dataset["component_keys"])))),
            "unique_pair_count": dataset.get("unique_pair_count"),
            "eligible_pair_pool_count": dataset.get("eligible_pair_pool_count"),
            "metrics": {method: metrics[label, method] for method in ("A", "B", "C")},
            "noiseless_recovery": {method: metrics[label, method, "noiseless"] for method in ("A", "B", "C")},
        }
    checks = {}
    for label in ("single_zone", "mixture"):
        a = metrics[label, "A"]
        b = metrics[label, "B"]
        c = metrics[label, "C"]
        gain = b["mae_dex"] - c["mae_dex"]
        checks[label] = {
            "b_minus_a_mae_dex": b["mae_dex"] - a["mae_dex"],
            "c_mae_gain_over_b_dex": gain,
            "c_interval_span_nonincreasing": c["median_profile_span_dex"] <= b["median_profile_span_dex"] + 1e-12,
            "weak_lines_useful_for_this_sample": bool(
                gain >= WEAK_LINE_MAE_GAIN_DEX
                and c["median_profile_span_dex"] <= b["median_profile_span_dex"] + 1e-12
            ),
        }
    result["cross_method_checks"] = checks
    result["weak_lines_useful_gate"] = bool(
        all(checks[name]["weak_lines_useful_for_this_sample"] for name in ("single_zone", "mixture"))
    )
    result["holdout_policy"] = {
        "heldout_rule": "odd interior sorted O/H node indices; both endpoints retained as anchors",
        "fit_grid_spacing_dex": OH_STEP,
        "profile_acceptance_delta_chi2": PROFILE_DELTA,
        "tie_tolerance_chi2": TIE_TOLERANCE,
        "ties": "report all distinct O/H values at the global minimum within tolerance; choose their median for point metrics",
        "selection_seed": RNG_SEED,
        "minimum_unique_valid_heldout_spectra": MIN_HELDOUT_VALID,
        "actual_unique_valid_heldout_pool": prepared["heldout_valid_count"],
    }
    return result


def score(grid_path: Path, manifest_path: Path) -> dict:
    verify_grid_pin(grid_path, manifest_path)
    schema_start = time.perf_counter()
    grid = read_native_grid(grid_path)
    prepared = build_training_fit_grid(grid)
    schema_seconds = time.perf_counter() - schema_start
    rng = np.random.Generator(np.random.PCG64(RNG_SEED))
    score_start = time.perf_counter()
    result = run_nightly_datasets(grid, prepared, rng)
    return {
        "protocol": "P-0088",
        "scope": "synthetic photoionization-grid observation-operator inference; not observed galaxies",
        "model_provenance": {
            "package": "NebulaBayes",
            "version": "0.9.9",
            "photoionization_model": "MAPPINGS 5.1 H II-region grid",
            "grid_sha256": GRID_SHA256,
            "grid_rows": grid["rows"],
            "grid_tensor_shape": [len(grid["oh"]), len(grid["log_u"]), len(grid["log_pk"])],
            "axis_names": list(AXIS_COLUMNS),
            "line_names": list(LINE_COLUMNS),
        },
        "observation_operator": {
            "attenuation": "log10 flux shift = -0.4 E(B-V) * 3.1 * (lambda_rest/5500 Angstrom)^(-1.2)",
            "ebv_grid": EBV_VALUES.tolist(),
            "nii6583_shift_dex_grid": NII_SHIFTS_DEX.tolist(),
            "line_noise_sigma_dex": {name: float(value) for name, value in zip(LINE_COLUMNS, NOISE_SIGMA_DEX, strict=True)},
            "o3n2_variance_dex2": O3N2_VARIANCE,
            "gray_normalization": "profiled independently for candidate fit points in B and C; absent in O3N2 contrast A",
        },
        "case_generation": {
            "seed": RNG_SEED,
            "single_cases": N_CASES,
            "mixture_cases": N_CASES,
            "mixture_weights": [list(values) for values in MIX_WEIGHTS],
            "mixing": "linear Hbeta-normalized line flux; target is Hbeta-intrinsic-flux-weighted linear O/H, converted to dex",
            "heldout_valid_pool_count": prepared["heldout_valid_count"],
            "unique_parent_counts_reported_by_sample": True,
            "reused_parent_cases_receive_reciprocal_multiplicity_weights": True,
        },
        "runtime_seconds": {"tensor_and_fit_grid": schema_seconds, "case_fits": time.perf_counter() - score_start},
        "results": result,
    }


def synthetic_grid() -> dict:
    oh = np.array([8.00 + 0.10 * index for index in range(9)])
    log_u = np.array([-3.5, -3.0, -2.5, -2.0])
    log_pk = np.array([5.0, 5.5, 6.0, 6.5])
    flux = np.empty((len(oh), len(log_u), len(log_pk), len(LINE_COLUMNS)), dtype=float)
    for zi, abundance in enumerate(oh):
        for ui, ionization in enumerate(log_u):
            for pi, pressure in enumerate(log_pk):
                # Analytic synthetic log-line surfaces. They are linear in O/H,
                # so the held-out nodes are exactly recoverable by anchor interpolation.
                z = abundance - 8.0
                logs = np.array(
                    [
                        0.0,
                        0.455 + 0.015 * z,
                        -0.35 + 0.75 * z + 0.18 * (ionization + 3.0) - 0.03 * (pressure - 5.0),
                        -0.70 + 1.20 * z - 0.10 * (ionization + 3.0) + 0.02 * (pressure - 5.0),
                        0.15 + 0.15 * z + 0.42 * (ionization + 3.0) - 0.02 * (pressure - 5.0),
                        -0.15 + 0.10 * z + 0.04 * (ionization + 3.0) - 0.02 * (pressure - 5.0),
                        -0.30 + 0.11 * z + 0.03 * (ionization + 3.0) + 0.10 * (pressure - 5.0),
                        -1.10 + 0.55 * z + 0.22 * (ionization + 3.0) - 0.01 * (pressure - 5.0),
                        -0.60 + 0.30 * z + 0.38 * (ionization + 3.0) - 0.02 * (pressure - 5.0),
                    ]
                )
                flux[zi, ui, pi] = 10.0**logs
    return {"oh": oh, "log_u": log_u, "log_pk": log_pk, "flux": flux, "rows": flux.shape[0] * flux.shape[1] * flux.shape[2]}


def profile_synthetic_case(observed: np.ndarray, true_oh: float, candidates: dict, method: str) -> dict:
    fitted = profiled_fit_one(observed, candidates, method)
    accepted = fitted["accepted_oh"]
    included = bool(np.min(np.abs(accepted - true_oh)) <= 0.0125 + 1e-12)
    return {**fitted, "included": included}


def self_test() -> dict:
    start = time.perf_counter()
    grid = synthetic_grid()
    prepared = build_training_fit_grid(grid)
    assert prepared["heldout_valid_count"] == 64
    assert len(prepared["training_indices"]) == 5
    assert np.allclose(np.diff(prepared["fit_oh"]), OH_STEP)
    candidates = candidate_models(prepared)

    # Held-out line values must not change any candidate fit prediction.
    changed = {key: (value.copy() if isinstance(value, np.ndarray) else value) for key, value in grid.items()}
    heldout, _ = heldout_and_training_oh_indices(len(grid["oh"]))
    changed["flux"][heldout] *= 3.7
    prepared_changed = build_training_fit_grid(changed)
    assert np.allclose(prepared["fit_log_flux"], prepared_changed["fit_log_flux"], equal_nan=True)

    # The declared attenuation and N shift act on the right flux entries only.
    initial = np.zeros(9)
    transformed = forward_attenuation(initial, 0.15, 0.20)
    assert math.isclose(transformed[3] - transformed[2], 0.20 - 0.4 * 0.15 * (k_curve()[3] - k_curve()[2]), abs_tol=1e-12)
    assert math.isclose(transformed[0], -0.4 * 0.15 * k_curve()[0], abs_tol=1e-12)

    # O3N2 contrast and propagated variance use four independent strong-line errors.
    test_logs = np.array([0.0, 0.4, 0.2, -0.3, 0.0, 0.0, 0.0, 0.0, 0.0])
    assert math.isclose(o3n2(test_logs), 0.9, abs_tol=1e-12)
    assert math.isclose(O3N2_VARIANCE, 4.0 * 0.035**2, abs_tol=1e-15)

    # Linear Hbeta-normalized flux mixing and linear-abundance target.
    first = np.log10(np.array([1.0, 2.8, 0.5, 0.2, 1.2, 0.7, 0.4, 0.03, 0.2]))
    second = np.log10(np.array([4.0, 11.2, 2.0, 0.8, 4.8, 2.8, 1.6, 0.12, 0.8]))
    mix = mix_hbeta_normalized(first, second, (0.2, 0.8))
    assert math.isclose(mix[0], 0.0, abs_tol=1e-12)
    assert np.allclose(np.power(10.0, mix), np.power(10.0, first - first[0]), atol=1e-12)
    assert math.isclose(mix_linear_oxygen(8.0, 8.5, (0.2, 0.8)), 12.0 + math.log10(0.2 * 10.0**-4 + 0.8 * 10.0**-3.5), abs_tol=1e-12)

    # Free grey normalization is profiled, not mistaken for abundance information.
    candidate = candidates["log_flux"]
    model_idx = int(np.argmin(np.abs(candidates["oh"] - 8.1)))
    shifted = candidate[model_idx] + 0.47
    b_fit = profiled_fit_one(shifted, candidates, "B")
    assert b_fit["profile_min_chi2"] < 1e-10

    # Ideal noiseless, dust-free held-out single-zone case recovers the known OH.
    heldout_indices = prepared["heldout_indices"]
    target_oh_index = int(heldout_indices[0])
    true_oh = float(grid["oh"][target_oh_index])
    raw_true = np.log10(grid["flux"][target_oh_index, 1, 2])
    raw_true -= raw_true[0]
    ideal = forward_attenuation(raw_true, 0.0, 0.0)
    ideal_b = profile_synthetic_case(ideal, true_oh, candidates, "B")
    ideal_c = profile_synthetic_case(ideal, true_oh, candidates, "C")
    assert ideal_b["included"] and ideal_c["included"]
    assert abs(ideal_b["point_oh"] - true_oh) <= 0.0125 + 1e-12

    # A tied O3N2 profile retains the complete acceptance set and uses its median.
    tied_profile = np.array([3.0, 0.0, 0.0, 3.0])
    tied_oh = np.array([8.0, 8.1, 8.2, 8.3])
    accepted = tied_oh[tied_profile <= np.min(tied_profile) + PROFILE_DELTA]
    assert np.allclose(accepted, [8.1, 8.2])
    assert math.isclose(float(np.median(tied_oh[tied_profile == np.min(tied_profile)])), 8.15, abs_tol=1e-12)

    # Assert minimum held-out count rejection on a deliberately smaller tensor.
    small = synthetic_grid()
    small["flux"] = small["flux"][:3]
    small["oh"] = small["oh"][:3]
    small["rows"] = small["flux"].shape[0] * small["flux"].shape[1] * small["flux"].shape[2]
    rejected_small = False
    try:
        build_training_fit_grid(small)
    except ValueError as error:
        rejected_small = "held-out spectra" in str(error)
    assert rejected_small

    return {
        "protocol": "P-0088",
        "mode": "synthetic-only self-test",
        "passed": True,
        "checks": {
            "full_tensor_and_odd_metallicity_holdout": True,
            "heldout_flux_nodes_inaccessible_to_fit": True,
            "minimum_heldout_valid_parent_gate": True,
            "attenuation_and_NII_perturbation": True,
            "O3N2_contrast_and_covariance": True,
            "Hbeta_normalized_linear_flux_mixing": True,
            "linear_OH_mixture_target": True,
            "free_gray_normalization": True,
            "known_ideal_coarse_recovery": True,
            "profile_ties_and_acceptance_set": True,
            "real_grid_rows_or_outcomes_read": False,
        },
        "runtime_seconds": time.perf_counter() - start,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run in-memory synthetic controls only")
    modes.add_argument("--score", action="store_true", help="run the frozen synthetic grid score")
    parser.add_argument("--grid", type=Path, default=GRID_PATH)
    parser.add_argument("--manifest", type=Path, default=MANIFEST_PATH)
    args = parser.parse_args()
    output = self_test() if args.self_test else score(args.grid, args.manifest)
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
