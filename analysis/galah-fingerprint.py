#!/usr/bin/env python3
"""Frozen P-0021 GALAH label-distribution comparison.

Default mode scores the local GALAH DR4 allstar release. ``--schema-check``
reads only FITS headers and column names; ``--self-test`` uses synthetic rows
only and never opens the release file.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / ".git" / "asap-session-inputs" / "galah-dr4-allstar.fits"
SOURCE_URL = "https://cloud.datacentral.org.au/teamdata/GALAH/public/GALAH_DR4/catalogs/galah_dr4_allstar_240705.fits"
CATALOGUE_DOCS = "https://www.galah-survey.org/dr4/the_catalogues/"
SCHEMA_DOCS = "https://www.galah-survey.org/dr4/table_schema/"
EXPECTED_SHA256 = "97911d4436a42c77eb6d8c2116eecfb28fa927be83302aa66bbeb58d95889693"

REQUIRED_COLUMNS = (
    "gaiadr3_source_id", "ra", "dec", "r_med", "snr_px_ccd3", "flag_sp",
    "flag_sp_fit", "flag_red", "flag_fe_h", "flag_mg_fe", "teff", "logg",
    "age", "fe_h", "mg_fe",
)

SHELL_NEAR = 0
SHELL_FAR = 1
SHELL_NAMES = {SHELL_NEAR: "near", SHELL_FAR: "far"}
AGE_BIN_COUNT = 4
FE_BIN_COUNT = 5
MG_BIN_COUNT = 5
JOINT_CELL_COUNT = AGE_BIN_COUNT * FE_BIN_COUNT * MG_BIN_COUNT
JOINT_ALPHA = 0.5
MARGINAL_ALPHA = {
    "age": JOINT_ALPHA * FE_BIN_COUNT * MG_BIN_COUNT,
    "fe": JOINT_ALPHA * AGE_BIN_COUNT * MG_BIN_COUNT,
    "mg": JOINT_ALPHA * AGE_BIN_COUNT * FE_BIN_COUNT,
}
MIN_TRAIN_PER_SHELL_PER_STRATUM = 20
MIN_TEST_PER_SHELL_PER_OCTANT = 50
MIN_WORKABLE_OCTANTS = 4
MIN_POSITIVE_OCTANT_SHARE = 0.75
PRIMARY_GAIN_GATE = 0.01


class InputError(RuntimeError):
    """Raised when the frozen source or its required schema is unavailable."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def inspect_schema(path: Path, require_pinned_hash: bool = True) -> dict[str, Any]:
    """Read FITS metadata and column names, never row values."""
    if not path.is_file():
        raise InputError(f"GALAH FITS input is missing: {path}")
    digest = sha256_file(path)
    if require_pinned_hash and digest.lower() != EXPECTED_SHA256:
        raise InputError(f"GALAH FITS SHA-256 mismatch: expected {EXPECTED_SHA256}, got {digest}")
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next((hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU)), None)
        if table_hdu is None:
            raise InputError("GALAH FITS file has no binary table HDU")
        names = tuple(table_hdu.columns.names or ())
        missing = [name for name in REQUIRED_COLUMNS if name not in names]
        if missing:
            raise InputError(f"GALAH FITS schema is missing required columns: {missing}")
        result = {
            "path": str(path.resolve()),
            "sha256": digest,
            "hdu_name": table_hdu.name,
            "row_count_from_header": int(table_hdu.header["NAXIS2"]),
            "column_count_from_header": int(table_hdu.header["TFIELDS"]),
            "required_columns": list(REQUIRED_COLUMNS),
            "required_column_units_from_header": {
                name: table_hdu.columns[name].unit for name in REQUIRED_COLUMNS
            },
            "required_columns_present": True,
            "distribution_terms": "Public download and citation guidance are documented; no explicit catalogue licence was found on the inspected release pages. Keep the local source file unredistributed.",
        }
    return result


def bin_values(values: np.ndarray, interior_edges: tuple[float, ...]) -> np.ndarray:
    """Half-open bins, with exact internal-edge values assigned upward."""
    return np.searchsorted(np.asarray(interior_edges, dtype=float), values, side="right").astype(np.int16)


def assign_strata(teff: np.ndarray, logg: np.ndarray, snr: np.ndarray) -> np.ndarray:
    teff_bin = bin_values(teff, (5500.0, 5800.0, 6100.0))
    logg_bin = bin_values(logg, (4.0, 4.2, 4.4))
    snr_bin = bin_values(snr, (50.0, 80.0))
    return ((teff_bin * 4 + logg_bin) * 3 + snr_bin).astype(np.int16)


def assign_octants(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Assign Galactic Cartesian direction signs; zero components map positive."""
    coordinates = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs").galactic
    longitude = coordinates.l.to_value(u.rad)
    latitude = coordinates.b.to_value(u.rad)
    cos_latitude = np.cos(latitude)
    x = cos_latitude * np.cos(longitude)
    y = cos_latitude * np.sin(longitude)
    z = np.sin(latitude)
    return ((x < 0.0).astype(np.int8) * 4 +
            (y < 0.0).astype(np.int8) * 2 +
            (z < 0.0).astype(np.int8)).astype(np.int8)


def _column(data, name: str, dtype: Any) -> np.ndarray:
    try:
        return np.asarray(data[name], dtype=dtype)
    except (KeyError, TypeError, ValueError) as exc:
        raise InputError(f"cannot read required GALAH column {name}: {exc}") from exc


def prepare_catalogue(data: Any, ignore_flag_fe_h: bool = False) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Apply P-0021 filters and construct only the features needed for scoring."""
    ids = _column(data, "gaiadr3_source_id", np.int64)
    ra = _column(data, "ra", float)
    dec = _column(data, "dec", float)
    distance = _column(data, "r_med", float)
    snr = _column(data, "snr_px_ccd3", float)
    teff = _column(data, "teff", float)
    logg = _column(data, "logg", float)
    age = _column(data, "age", float)
    fe_h = _column(data, "fe_h", float)
    mg_fe = _column(data, "mg_fe", float)
    flag_names = ("flag_sp", "flag_sp_fit", "flag_red", "flag_fe_h", "flag_mg_fe")
    flags = {name: _column(data, name, np.int64) for name in flag_names}

    count = int(distance.size)
    arrays = (ids, ra, dec, snr, teff, logg, age, fe_h, mg_fe, *flags.values())
    if any(array.size != count for array in arrays):
        raise InputError("required GALAH columns have inconsistent row counts")

    positive_ids = ids > 0
    id_values, id_counts = np.unique(ids[positive_ids], return_counts=True)
    duplicate_ids = id_values[id_counts > 1]
    globally_unique_id = positive_ids & ~np.isin(ids, duplicate_ids)

    mask = np.ones(count, dtype=bool)
    exclusions: dict[str, int] = {"input_rows": count}

    def apply(name: str, condition: np.ndarray) -> None:
        before = int(np.count_nonzero(mask))
        mask[:] &= condition
        exclusions[name] = before - int(np.count_nonzero(mask))

    apply("distance_not_finite_positive", np.isfinite(distance) & (distance > 0.0))
    apply("gaia_id_not_positive_unique", globally_unique_id)
    valid_sky = np.isfinite(ra) & np.isfinite(dec) & (dec >= -90.0) & (dec <= 90.0)
    apply("invalid_icrs_position", valid_sky)
    apply("ccd3_snr_not_above_30", snr > 30.0)
    flags_zero = np.ones(count, dtype=bool)
    for name, values in flags.items():
        if name == "flag_fe_h" and ignore_flag_fe_h:
            continue
        flags_zero &= values == 0
    apply("nonzero_quality_flag", flags_zero)
    apply("teff_outside_5200_6500", np.isfinite(teff) & (teff >= 5200.0) & (teff < 6500.0))
    apply("logg_outside_3p8_4p6", np.isfinite(logg) & (logg >= 3.8) & (logg < 4.6))
    apply("invalid_on_the_fly_age", np.isfinite(age) & (age > 0.0) & (age <= 14.0))
    apply("nonfinite_fe_or_mg", np.isfinite(fe_h) & np.isfinite(mg_fe))
    shell_near = (distance >= 250.0) & (distance < 500.0)
    shell_far = (distance >= 750.0) & (distance < 1250.0)
    in_shell = shell_near | shell_far

    # Counterfactual flag counts use all other gates, independent of whether
    # the current branch applies flag_fe_h. The first count is before shell
    # membership; the second is the number of otherwise eligible rows inside
    # the frozen near/far distance domains that the flag would remove.
    other_flag_names = tuple(name for name in flags if name != "flag_fe_h")
    other_flags_zero = np.ones(count, dtype=bool)
    for name in other_flag_names:
        other_flags_zero &= flags[name] == 0
    otherwise_eligible_before_shell = (
        np.isfinite(distance) & (distance > 0.0) & globally_unique_id & valid_sky &
        (snr > 30.0) & other_flags_zero & np.isfinite(teff) & (teff >= 5200.0) &
        (teff < 6500.0) & np.isfinite(logg) & (logg >= 3.8) & (logg < 4.6) &
        np.isfinite(age) & (age > 0.0) & (age <= 14.0) & np.isfinite(fe_h) & np.isfinite(mg_fe)
    )
    flag_fe_h_nonzero = flags["flag_fe_h"] != 0
    flag_fe_h_counterfactual = {
        "nonzero_rows_in_full_catalogue": int(np.count_nonzero(flag_fe_h_nonzero)),
        "nonzero_rows_passing_other_filters_before_distance_shells": int(
            np.count_nonzero(otherwise_eligible_before_shell & flag_fe_h_nonzero)
        ),
        "nonzero_rows_passing_other_filters_inside_defined_shells": int(
            np.count_nonzero(otherwise_eligible_before_shell & in_shell & flag_fe_h_nonzero)
        ),
        "rows_excluded_by_flag_in_this_branch": 0 if ignore_flag_fe_h else int(
            np.count_nonzero(otherwise_eligible_before_shell & in_shell & flag_fe_h_nonzero)
        ),
        "flag_applied": not ignore_flag_fe_h,
    }
    apply("outside_defined_distance_shells", in_shell)

    selected = np.flatnonzero(mask)
    shell = np.where(shell_near[selected], SHELL_NEAR, SHELL_FAR).astype(np.int8)
    stratum = assign_strata(teff[selected], logg[selected], snr[selected])
    age_bin = bin_values(age[selected], (3.0, 6.0, 9.0)).astype(np.int8)
    fe_bin = bin_values(fe_h[selected], (-0.5, -0.2, 0.1, 0.3)).astype(np.int8)
    mg_bin = bin_values(mg_fe[selected], (0.0, 0.1, 0.2, 0.3)).astype(np.int8)
    octant = assign_octants(ra[selected], dec[selected])
    rows = {
        "shell": shell,
        "stratum": stratum,
        "octant": octant,
        "age": age_bin,
        "fe": fe_bin,
        "mg": mg_bin,
    }
    exclusions["retained_rows"] = int(selected.size)
    exclusions["duplicate_gaia_ids_in_full_catalogue"] = int(duplicate_ids.size)
    exclusions["rows_with_duplicate_gaia_ids_in_full_catalogue"] = int(np.count_nonzero(np.isin(ids, duplicate_ids)))
    exclusions["near_shell_rows"] = int(np.count_nonzero(shell == SHELL_NEAR))
    exclusions["far_shell_rows"] = int(np.count_nonzero(shell == SHELL_FAR))
    exclusions["flag_fe_h_counterfactual"] = flag_fe_h_counterfactual
    exclusions["filter_order"] = [
        "distance_not_finite_positive", "gaia_id_not_positive_unique", "invalid_icrs_position",
        "ccd3_snr_not_above_30", "nonzero_quality_flag", "teff_outside_5200_6500",
        "logg_outside_3p8_4p6", "invalid_on_the_fly_age", "nonfinite_fe_or_mg",
        "outside_defined_distance_shells",
    ]
    return rows, exclusions


def joint_cell_index(rows: dict[str, np.ndarray]) -> np.ndarray:
    return (rows["age"].astype(np.int64) * FE_BIN_COUNT * MG_BIN_COUNT +
            rows["fe"].astype(np.int64) * MG_BIN_COUNT + rows["mg"].astype(np.int64))


def _class_fit(rows: dict[str, np.ndarray], selector: np.ndarray, shell: int, mode: str) -> dict[str, Any]:
    class_mask = selector & (rows["shell"] == shell)
    n = int(np.count_nonzero(class_mask))
    if n == 0:
        raise InputError(f"cannot fit {SHELL_NAMES[shell]} model with zero training rows")
    fit: dict[str, Any] = {"training_rows": n}
    if mode == "joint":
        counts = np.bincount(joint_cell_index(rows)[class_mask], minlength=JOINT_CELL_COUNT)
        probabilities = (counts.astype(float) + JOINT_ALPHA) / (n + JOINT_ALPHA * JOINT_CELL_COUNT)
        fit["log_joint"] = np.log(probabilities)
        fit["occupied_joint_cells"] = int(np.count_nonzero(counts))
    else:
        bin_counts = {
            "age": (AGE_BIN_COUNT, MARGINAL_ALPHA["age"]),
            "fe": (FE_BIN_COUNT, MARGINAL_ALPHA["fe"]),
            "mg": (MG_BIN_COUNT, MARGINAL_ALPHA["mg"]),
        }
        for feature, (bin_count, alpha) in bin_counts.items():
            counts = np.bincount(rows[feature][class_mask], minlength=bin_count)
            probabilities = (counts.astype(float) + alpha) / (n + alpha * bin_count)
            fit[f"log_{feature}"] = np.log(probabilities)
            fit[f"occupied_{feature}_bins"] = int(np.count_nonzero(counts))
    return fit


def fit_model(rows: dict[str, np.ndarray], selector: np.ndarray, mode: str) -> dict[str, Any]:
    if mode not in ("joint", "marginal"):
        raise ValueError(f"unknown model mode {mode}")
    return {
        "mode": mode,
        "near": _class_fit(rows, selector, SHELL_NEAR, mode),
        "far": _class_fit(rows, selector, SHELL_FAR, mode),
    }


def _model_log_likelihood(model: dict[str, Any], rows: dict[str, np.ndarray], selector: np.ndarray, shell: int) -> np.ndarray:
    fitted = model["near" if shell == SHELL_NEAR else "far"]
    if model["mode"] == "joint":
        return fitted["log_joint"][joint_cell_index(rows)[selector]]
    return (
        fitted["log_age"][rows["age"][selector]] +
        fitted["log_fe"][rows["fe"][selector]] +
        fitted["log_mg"][rows["mg"][selector]]
    )


def predictive_log_losses(model: dict[str, Any], rows: dict[str, np.ndarray], selector: np.ndarray) -> np.ndarray:
    selected_shells = rows["shell"][selector]
    near_log_likelihood = _model_log_likelihood(model, rows, selector, SHELL_NEAR)
    far_log_likelihood = _model_log_likelihood(model, rows, selector, SHELL_FAR)
    log_normalizer = np.logaddexp(near_log_likelihood, far_log_likelihood)
    true_log_likelihood = np.where(selected_shells == SHELL_NEAR, near_log_likelihood, far_log_likelihood)
    # Equal class priors cancel from the normalized posterior odds.
    return log_normalizer - true_log_likelihood


def class_balanced_loss(losses: np.ndarray, shell: np.ndarray) -> dict[str, float]:
    near_mask = shell == SHELL_NEAR
    far_mask = shell == SHELL_FAR
    if not np.any(near_mask) or not np.any(far_mask):
        raise InputError("class-balanced test loss requires both distance shells")
    near_loss = float(np.mean(losses[near_mask]))
    far_loss = float(np.mean(losses[far_mask]))
    return {"near_mean_log_loss": near_loss, "far_mean_log_loss": far_loss,
            "equal_class_log_loss": 0.5 * (near_loss + far_loss)}


def _stratum_shell_count(rows: dict[str, np.ndarray], selector: np.ndarray, stratum: int, shell: int) -> int:
    return int(np.count_nonzero(selector & (rows["stratum"] == stratum) & (rows["shell"] == shell)))


def score_octant(rows: dict[str, np.ndarray], held_out_octant: int) -> dict[str, Any]:
    train_selector = rows["octant"] != held_out_octant
    test_selector = rows["octant"] == held_out_octant
    support: list[dict[str, int]] = []
    supported_strata: list[int] = []
    train_supported_strata: list[int] = []
    train_supported_missing_test_shell: list[int] = []
    for stratum in range(48):
        train_near = _stratum_shell_count(rows, train_selector, stratum, SHELL_NEAR)
        train_far = _stratum_shell_count(rows, train_selector, stratum, SHELL_FAR)
        test_near = _stratum_shell_count(rows, test_selector, stratum, SHELL_NEAR)
        test_far = _stratum_shell_count(rows, test_selector, stratum, SHELL_FAR)
        if train_near >= MIN_TRAIN_PER_SHELL_PER_STRATUM and train_far >= MIN_TRAIN_PER_SHELL_PER_STRATUM:
            train_supported_strata.append(stratum)
            if test_near > 0 and test_far > 0:
                supported_strata.append(stratum)
                support.append({
                    "stratum": stratum,
                    "train_near": train_near,
                    "train_far": train_far,
                    "test_near": test_near,
                    "test_far": test_far,
                    "minimum_test_shell_count_weight": min(test_near, test_far),
                })
            else:
                train_supported_missing_test_shell.append(stratum)

    evaluation_selector = test_selector & np.isin(rows["stratum"], supported_strata)
    test_near = int(np.count_nonzero(evaluation_selector & (rows["shell"] == SHELL_NEAR)))
    test_far = int(np.count_nonzero(evaluation_selector & (rows["shell"] == SHELL_FAR)))
    stratum_results = []
    weighted_losses = {"marginal": 0.0, "joint": 0.0}
    total_weight = 0
    baseline_summary = []
    for detail in support:
        stratum = detail["stratum"]
        train_in_stratum = train_selector & (rows["stratum"] == stratum)
        test_in_stratum = test_selector & (rows["stratum"] == stratum)
        weight = detail["minimum_test_shell_count_weight"]
        fitted = {
            mode: fit_model(rows, train_in_stratum, mode)
            for mode in ("marginal", "joint")
        }
        stratum_loss = {}
        for mode, model in fitted.items():
            losses = predictive_log_losses(model, rows, test_in_stratum)
            balanced = class_balanced_loss(losses, rows["shell"][test_in_stratum])
            stratum_loss[mode] = balanced
            weighted_losses[mode] += weight * balanced["equal_class_log_loss"]
        total_weight += weight
        stratum_results.append({
            **detail,
            "marginal_log_loss": stratum_loss["marginal"],
            "joint_log_loss": stratum_loss["joint"],
            "marginal_minus_joint": (
                stratum_loss["marginal"]["equal_class_log_loss"] -
                stratum_loss["joint"]["equal_class_log_loss"]
            ),
        })
        baseline_summary.append({
            "stratum": stratum,
            "train_near_rows": fitted["marginal"]["near"]["training_rows"],
            "train_far_rows": fitted["marginal"]["far"]["training_rows"],
            "marginal_occupied_bins": {
                "near": {feature: fitted["marginal"]["near"][f"occupied_{feature}_bins"]
                         for feature in ("age", "fe", "mg")},
                "far": {feature: fitted["marginal"]["far"][f"occupied_{feature}_bins"]
                        for feature in ("age", "fe", "mg")},
            },
            "joint_occupied_cells": {
                "near": fitted["joint"]["near"]["occupied_joint_cells"],
                "far": fitted["joint"]["far"]["occupied_joint_cells"],
            },
            "marginal_pseudocount_per_age_bin": MARGINAL_ALPHA["age"],
            "marginal_pseudocount_per_fe_bin": MARGINAL_ALPHA["fe"],
            "marginal_pseudocount_per_mg_bin": MARGINAL_ALPHA["mg"],
            "joint_pseudocount_per_cell": JOINT_ALPHA,
            "joint_cells": JOINT_CELL_COUNT,
        })

    if total_weight:
        primary_marginal = weighted_losses["marginal"] / total_weight
        primary_joint = weighted_losses["joint"] / total_weight
        primary_difference = primary_marginal - primary_joint
    else:
        primary_marginal = primary_joint = primary_difference = None

    unstratified = None
    unstratified_near = int(np.count_nonzero(test_selector & (rows["shell"] == SHELL_NEAR)))
    unstratified_far = int(np.count_nonzero(test_selector & (rows["shell"] == SHELL_FAR)))
    if unstratified_near and unstratified_far and np.count_nonzero(train_selector):
        unstratified_scores = {}
        unstratified_baselines = {}
        for mode in ("marginal", "joint"):
            model = fit_model(rows, train_selector, mode)
            losses = predictive_log_losses(model, rows, test_selector)
            unstratified_scores[mode] = class_balanced_loss(losses, rows["shell"][test_selector])
            unstratified_baselines[mode] = {
                "near_training_rows": model["near"]["training_rows"],
                "far_training_rows": model["far"]["training_rows"],
                "occupied_feature_bins_or_joint_cells": {
                    shell_name: {
                        key: value for key, value in model[shell_name].items()
                        if key.startswith("occupied_")
                    }
                    for shell_name in ("near", "far")
                },
            }
        unstratified_marginal = unstratified_scores["marginal"]["equal_class_log_loss"]
        unstratified_joint = unstratified_scores["joint"]["equal_class_log_loss"]
        unstratified = {
            "test_near_rows": unstratified_near,
            "test_far_rows": unstratified_far,
            "marginal_log_loss": unstratified_scores["marginal"],
            "joint_log_loss": unstratified_scores["joint"],
            "marginal_minus_joint": unstratified_marginal - unstratified_joint,
            "fitted_baseline_summary": unstratified_baselines,
        }

    workable = test_near >= MIN_TEST_PER_SHELL_PER_OCTANT and test_far >= MIN_TEST_PER_SHELL_PER_OCTANT
    return {
        "held_out_octant": int(held_out_octant),
        "workable": bool(workable),
        "workability_requirement_per_shell": MIN_TEST_PER_SHELL_PER_OCTANT,
        "training_minimum_per_shell_per_stratum": MIN_TRAIN_PER_SHELL_PER_STRATUM,
        "supported_strata": supported_strata,
        "support_summary": {
            "total_candidate_strata": 48,
            "training_supported_strata": len(train_supported_strata),
            "training_supported_but_missing_test_shell": len(train_supported_missing_test_shell),
            "primary_contributing_strata": len(supported_strata),
            "strata_below_training_minimum": 48 - len(train_supported_strata),
        },
        "support_details": support,
        "test_rows_retained_in_primary": {"near": test_near, "far": test_far},
        "test_rows_excluded_for_no_common_support": {
            "near": int(np.count_nonzero(test_selector & (rows["shell"] == SHELL_NEAR))) - test_near,
            "far": int(np.count_nonzero(test_selector & (rows["shell"] == SHELL_FAR))) - test_far,
        },
        "primary_stratified": {
            "minimum_test_shell_count_weight_sum": total_weight,
            "marginal_equal_class_log_loss": primary_marginal,
            "joint_equal_class_log_loss": primary_joint,
            "marginal_minus_joint": primary_difference,
            "per_stratum": stratum_results,
        },
        "unstratified": unstratified,
        "fitted_baseline_summary": baseline_summary,
    }


def mean_if_present(values: list[float]) -> float | None:
    return float(np.mean(values)) if values else None


def run_analysis(path: Path, ignore_flag_fe_h: bool = False) -> dict[str, Any]:
    schema = inspect_schema(path, require_pinned_hash=True)
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=True) as hdus:
        table_hdu = next(hdu for hdu in hdus if isinstance(hdu, fits.BinTableHDU))
        rows, exclusions = prepare_catalogue(table_hdu.data, ignore_flag_fe_h=ignore_flag_fe_h)

    folds = [score_octant(rows, octant) for octant in range(8)]
    workable = [fold for fold in folds if fold["workable"]]
    primary_marginal = mean_if_present([
        fold["primary_stratified"]["marginal_equal_class_log_loss"] for fold in workable
        if fold["primary_stratified"]["marginal_equal_class_log_loss"] is not None
    ])
    primary_joint = mean_if_present([
        fold["primary_stratified"]["joint_equal_class_log_loss"] for fold in workable
        if fold["primary_stratified"]["joint_equal_class_log_loss"] is not None
    ])
    primary_difference = None if primary_marginal is None or primary_joint is None else primary_marginal - primary_joint
    positive_folds = sum(
        fold["primary_stratified"]["marginal_minus_joint"] > 0.0
        for fold in workable
        if fold["primary_stratified"]["marginal_minus_joint"] is not None
    )
    positive_share = positive_folds / len(workable) if workable else 0.0
    unstratified_folds = [fold["unstratified"] for fold in folds if fold["unstratified"] is not None]
    unstratified_marginal = mean_if_present([
        fold["marginal_log_loss"]["equal_class_log_loss"] for fold in unstratified_folds
    ])
    unstratified_joint = mean_if_present([
        fold["joint_log_loss"]["equal_class_log_loss"] for fold in unstratified_folds
    ])
    unstratified_difference = (
        None if unstratified_marginal is None or unstratified_joint is None
        else unstratified_marginal - unstratified_joint
    )
    enough_octants = len(workable) >= MIN_WORKABLE_OCTANTS
    gain_gate = primary_difference is not None and primary_difference > PRIMARY_GAIN_GATE
    positive_octant_gate = positive_share >= MIN_POSITIVE_OCTANT_SHARE
    protocol_gate = bool(enough_octants and gain_gate and positive_octant_gate)

    shell_octant_support = []
    for octant in range(8):
        shell_octant_support.append({
            "octant": octant,
            "near_rows": int(np.count_nonzero((rows["octant"] == octant) & (rows["shell"] == SHELL_NEAR))),
            "far_rows": int(np.count_nonzero((rows["octant"] == octant) & (rows["shell"] == SHELL_FAR))),
        })
    return {
        "schema": "asap-galah-fingerprint/1",
        "protocol": "P-0021",
        "analysis_variant": "exploratory_ignore_flag_fe_h" if ignore_flag_fe_h else "frozen_protocol",
        "status": (
            "exploratory sensitivity variant; omit flag_fe_h only, do not replace the frozen P-0021 result"
            if ignore_flag_fe_h else
            "survey-conditional label-distribution pilot; not an underlying Galactic mass or formation-site inference"
        ),
        "input": schema,
        "selection": {
            "distance_column": "r_med",
            "shells_pc": {"near": [250.0, 500.0], "far": [750.0, 1250.0]},
            "all_duplicate_positive_gaia_source_ids_excluded_across_full_catalogue": True,
            "teff_range_k": [5200.0, 6500.0],
            "logg_range": [3.8, 4.6],
            "snr_column": "snr_px_ccd3",
            "snr_strictly_greater_than": 30.0,
            "required_zero_flags": [
                "flag_sp", "flag_sp_fit", "flag_red", "flag_mg_fe"
            ] + ([] if ignore_flag_fe_h else ["flag_fe_h"]),
            "flag_fe_h_filter": "ignored in explicitly exploratory variant" if ignore_flag_fe_h else "applied as frozen by P-0021",
            "age_column_and_range_gyr": {"column": "age", "range": "(0,14]"},
            "octants": "signs of unit direction transformed from ICRS to Galactic Cartesian coordinates; exact zero maps positive",
            "feature_bins": {
                "age_gyr": [0, 3, 6, 9, 14],
                "fe_h_dex": ["-inf", -0.5, -0.2, 0.1, 0.3, "+inf"],
                "mg_fe_dex": ["-inf", 0.0, 0.1, 0.2, 0.3, "+inf"],
                "boundary_rule": "left-inclusive, right-exclusive; age=14 included in final age bin",
            },
            "common_support_strata": {
                "teff_k": [5200, 5500, 5800, 6100, 6500],
                "logg": [3.8, 4.0, 4.2, 4.4, 4.6],
                "snr_px_ccd3": [30, 50, 80, "+inf"],
                "training_minimum_per_shell_per_stratum": MIN_TRAIN_PER_SHELL_PER_STRATUM,
                "test_requires_both_shells_per_stratum": True,
                "stratum_weight": "min(test near count, test far count); each shell's mean loss contributes equally within stratum",
            },
        },
        "models": {
            "class_prior": "equal near/far probabilities",
            "marginal": "product of separate age, [Fe/H] and [Mg/Fe] mass functions",
            "joint": "one full age×[Fe/H]×[Mg/Fe] mass function",
            "joint_cells": JOINT_CELL_COUNT,
            "joint_dirichlet_pseudocount_per_cell": JOINT_ALPHA,
            "marginal_implied_pseudocounts_per_bin": MARGINAL_ALPHA,
            "marginal_pseudocount_total_per_feature": JOINT_ALPHA * JOINT_CELL_COUNT,
        },
        "source_notes": [
            "The GALAH DR4 best-practices page says flag_fe_h is not a meaningful reliability indicator because of a DR4 calculation error. The frozen default applies flag_fe_h==0 as P-0021 specifies; the optional ignore variant is exploratory and does not replace the frozen result.",
            "The local FITS TUNIT fields are blank; shell distances are interpreted in parsecs as specified by P-0021.",
            "The inspected release documentation gives public download and citation guidance but no explicit catalogue licence; the source archive remains local and is not included in output.",
        ],
        "exclusions": exclusions,
        "pre_fold_shell_octant_support": shell_octant_support,
        "folds": folds,
        "primary_summary_equally_octant_weighted": {
            "workable_octants": len(workable),
            "mean_marginal_log_loss_nats": primary_marginal,
            "mean_joint_log_loss_nats": primary_joint,
            "mean_paired_marginal_minus_joint_nats": primary_difference,
            "positive_octants": positive_folds,
            "positive_octant_share": positive_share,
            "minimum_workable_octants": MIN_WORKABLE_OCTANTS,
            "gain_gate_above_nats": PRIMARY_GAIN_GATE,
            "positive_share_gate": MIN_POSITIVE_OCTANT_SHARE,
            "gate_passed": protocol_gate,
        },
        "unstratified_summary_equally_octant_weighted": {
            "folds_with_both_shells": len(unstratified_folds),
            "mean_marginal_log_loss_nats": unstratified_marginal,
            "mean_joint_log_loss_nats": unstratified_joint,
            "mean_paired_marginal_minus_joint_nats": unstratified_difference,
        },
        "interpretation_limits": [
            "Ages are GALAH pipeline-derived and share input lineage with fitted labels; they are not independent age validation.",
            "Loss comparisons describe shell discrimination in this selected survey sample only.",
            "Distance, volume, targeting, abundance calibration and pipeline effects may explain label discrimination.",
            "Cross-survey calibration and explicit selection-model validation are required for an underlying population map.",
        ],
    }


def _synthetic_rows() -> dict[str, np.ndarray]:
    shell_values = []
    strata = []
    octants = []
    ages = []
    iron = []
    magnesium = []
    for octant in range(8):
        for stratum, counts in ((0, (60, 60)), (1, (55, 70))):
            for shell, count in ((SHELL_NEAR, counts[0]), (SHELL_FAR, counts[1])):
                for index in range(count):
                    age_bin = index % 4
                    if shell == SHELL_NEAR:
                        fe_bin, mg_bin = age_bin, age_bin
                    else:
                        fe_bin, mg_bin = (age_bin + 1) % 4, (age_bin + 2) % 4
                    shell_values.append(shell)
                    strata.append(stratum)
                    octants.append(octant)
                    ages.append(age_bin)
                    iron.append(fe_bin)
                    magnesium.append(mg_bin)
    return {
        "shell": np.asarray(shell_values, dtype=np.int8),
        "stratum": np.asarray(strata, dtype=np.int16),
        "octant": np.asarray(octants, dtype=np.int8),
        "age": np.asarray(ages, dtype=np.int8),
        "fe": np.asarray(iron, dtype=np.int8),
        "mg": np.asarray(magnesium, dtype=np.int8),
    }


def _synthetic_catalogue_columns() -> dict[str, np.ndarray]:
    galactic_l = np.array([45, 135, 225, 315, 45, 135, 225, 315, 45, 135, 225], dtype=float)
    galactic_b = np.array([30, 30, 30, 30, -30, -30, -30, -30, 30, -30, 30], dtype=float)
    icrs = SkyCoord(l=galactic_l * u.deg, b=galactic_b * u.deg, frame="galactic").icrs
    columns = {
        "gaiadr3_source_id": np.array([1, 2, 99, 3, 3, 4, 5, 6, 7, 8, 9], dtype=np.int64),
        "ra": icrs.ra.to_value(u.deg),
        "dec": icrs.dec.to_value(u.deg),
        "r_med": np.array([300, 800, 600, 300, 800, 300, 800, 300, 300, 250, 500], dtype=float),
        "snr_px_ccd3": np.full(11, 40.0),
        "teff": np.full(11, 5800.0),
        "logg": np.full(11, 4.1),
        "age": np.full(11, 5.0),
        "fe_h": np.full(11, -0.3),
        "mg_fe": np.full(11, 0.15),
    }
    columns["age"][6] = 14.0
    columns["age"][7] = 0.0
    columns["dec"][8] = 91.0
    for name in ("flag_sp", "flag_sp_fit", "flag_red", "flag_fe_h", "flag_mg_fe"):
        columns[name] = np.zeros(11, dtype=np.int16)
    columns["flag_sp"][5] = 1
    columns["flag_fe_h"][0] = 1
    return columns


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, label: str) -> None:
        nonlocal checks
        if not condition:
            raise AssertionError(f"synthetic check failed: {label}")
        checks += 1

    check(np.array_equal(bin_values(np.array([3, 6, 9, 14]), (3, 6, 9)), np.array([1, 2, 3, 3])),
          "age bin boundaries and included top edge")
    check(np.array_equal(bin_values(np.array([-0.5, -0.2, 0.1, 0.3]), (-0.5, -0.2, 0.1, 0.3)),
                              np.array([1, 2, 3, 4])), "metallicity edge tie handling")
    check(np.array_equal(assign_strata(np.array([5200, 5500, 5800, 6100]),
                                       np.array([3.8, 4.0, 4.2, 4.4]),
                                       np.array([31, 50, 80, np.inf])),
                              np.array([0, 16, 32, 47])), "common-support stratum boundaries")

    galactic_l = np.array([45, 135, 225, 315, 45, 135, 225, 315], dtype=float)
    galactic_b = np.array([30, 30, 30, 30, -30, -30, -30, -30], dtype=float)
    icrs = SkyCoord(l=galactic_l * u.deg, b=galactic_b * u.deg, frame="galactic").icrs
    octants = assign_octants(icrs.ra.to_value(u.deg), icrs.dec.to_value(u.deg))
    check(set(octants.tolist()) == set(range(8)), "all eight Galactic direction octants")

    synthetic_catalogue = _synthetic_catalogue_columns()
    prepared, exclusions = prepare_catalogue(synthetic_catalogue)
    ignored_flag_rows, ignored_flag_exclusions = prepare_catalogue(
        synthetic_catalogue, ignore_flag_fe_h=True
    )
    check(prepared["shell"].size == 3, "frozen selection and all-duplicate-ID exclusion")
    check(ignored_flag_rows["shell"].size == 4, "exploratory branch restores otherwise eligible flag_fe_h row")
    check(exclusions["duplicate_gaia_ids_in_full_catalogue"] == 1 and
          exclusions["rows_with_duplicate_gaia_ids_in_full_catalogue"] == 2,
          "both rows for a duplicate Gaia ID are excluded")
    check(exclusions["near_shell_rows"] == 1 and exclusions["far_shell_rows"] == 2,
          "near and far shell boundary behavior")
    check(3 in prepared["age"], "age top edge 14 Gyr is included")
    check(exclusions["flag_fe_h_counterfactual"]["nonzero_rows_passing_other_filters_before_distance_shells"] == 1 and
          exclusions["flag_fe_h_counterfactual"]["nonzero_rows_passing_other_filters_inside_defined_shells"] == 1,
          "counterfactual flag count is recorded before final shell scoring")
    check(exclusions["flag_fe_h_counterfactual"]["rows_excluded_by_flag_in_this_branch"] == 1 and
          ignored_flag_exclusions["flag_fe_h_counterfactual"]["rows_excluded_by_flag_in_this_branch"] == 0,
          "flag exclusion applies only in frozen branch")

    rows = _synthetic_rows()
    fold = score_octant(rows, 0)
    check(fold["workable"], "synthetic octant meets per-shell denominator gate")
    check(fold["test_rows_retained_in_primary"] == {"near": 115, "far": 130},
          "synthetic test-row denominator")
    check([item["minimum_test_shell_count_weight"] for item in fold["support_details"]] == [60, 55],
          "min-shell-count test weights")
    check(abs(fold["primary_stratified"]["per_stratum"][0]["marginal_log_loss"]["equal_class_log_loss"] - np.log(2)) < 1e-12,
          "marginal model preserves the correlation null")
    check(fold["primary_stratified"]["marginal_minus_joint"] > 0,
          "joint model identifies synthetic dependence")
    check(fold["primary_stratified"]["marginal_equal_class_log_loss"] >=
          fold["primary_stratified"]["joint_equal_class_log_loss"], "paired loss ordering")

    prior_counts = {"age": 4 * MARGINAL_ALPHA["age"],
                    "fe": 5 * MARGINAL_ALPHA["fe"],
                    "mg": 5 * MARGINAL_ALPHA["mg"]}
    check(all(value == JOINT_ALPHA * JOINT_CELL_COUNT for value in prior_counts.values()),
          "marginal implied pseudocount totals match joint total strength")
    check(np.all(np.isfinite(predictive_log_losses(
        fit_model(rows, rows["octant"] != 0, "joint"), rows, rows["octant"] == 0))),
        "smoothed joint predictive losses are finite")

    return {
        "self_test": "passed",
        "synthetic_assertions": checks,
        "scope": "synthetic edge, octant, common-support, smoothing and paired-loss checks only",
        "real_catalogue_opened": False,
        "real_score_run": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--self-test", action="store_true", help="run synthetic checks only; do not open the real FITS")
    modes.add_argument("--schema-check", action="store_true", help="inspect pinned source hash and FITS schema only")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="local GALAH DR4 allstar FITS path")
    parser.add_argument("--ignore-flag-fe-h", action="store_true",
                        help="exploratory sensitivity variant; omit flag_fe_h==0 without changing frozen default")
    args = parser.parse_args()
    if args.self_test:
        output = self_test()
    elif args.schema_check:
        output = {"schema": "asap-galah-fingerprint-input/1", **inspect_schema(args.input)}
    else:
        output = run_analysis(args.input, ignore_flag_fe_h=args.ignore_flag_fe_h)
    print(json.dumps(output, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
