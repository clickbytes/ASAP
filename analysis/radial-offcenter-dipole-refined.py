#!/usr/bin/env python3
"""Frozen P-0074/P-0086 refinement of the off-center remote-dipole interpolation.

``--self-test`` is synthetic-only. ``--check-anchors`` validates and counts
the frozen P-0061 result grid without solving any new rays. ``--score`` adds
the selected offset's direct cells and withheld controls to a separate result
file; it never overwrites the P-0061 result or the other offset's result.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import tempfile
import time
from typing import Any

import numpy as np
from scipy.interpolate import PchipInterpolator


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ANCHORS = ROOT / ".git" / "asap-session-inputs" / "radial-offcenter-dipole-data.json"
DEFAULT_OUTPUTS = {
    0.1: ROOT / "results" / "radial-offcenter-dipole-refined-d01.json",
    0.5: ROOT / "results" / "radial-offcenter-dipole-refined.json",
}
DEFAULT_ANCHOR_SHA256 = "63464061b0287360fbc5b538d57f38cdd522a2020da1bebe905b541ce8f9c451"

OBSERVER_OFFSET = 0.5
GRID_ANGLES_DEGREES = (2.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0,
                       105.0, 120.0, 135.0, 150.0, 165.0, 178.0)
GRID_REDSHIFTS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.625, 0.75, 0.875, 1.0)
SEED_SCALES = (0.01, 0.02)
HELDOUT_POSITIONS = (
    (22.5, 0.25), (67.5, 0.35), (112.5, 0.55),
    (142.5, 0.45), (172.0, 0.8), (175.0, 0.2),
)
MAX_PRIMARY_ERROR_KM_S = 30.0
MAX_WORKERS = 4
SUPPORTED_OFFSETS = (0.1, 0.5)


def protocol_for_offset(observer_offset: float) -> str:
    if observer_offset == 0.1:
        return "P-0086"
    if observer_offset == 0.5:
        return "P-0074"
    raise ValueError("observer offset must be exactly 0.1 or 0.5 c/H0")


def load_neighbor(module_name: str, file_path: Path):
    spec = importlib.util.spec_from_file_location(module_name, file_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared helper {file_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0061 = load_neighbor("asap_p0074_p0061", ROOT / "analysis" / "radial-offcenter-dipole.py")


class InputError(RuntimeError):
    """Raised when exact P-0061 anchors are missing, changed or incomplete."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _anchor_rows(path: Path, expected_sha256: str | None) -> tuple[dict[str, Any], str]:
    if not path.is_file():
        raise InputError(f"P-0061 anchor file is missing: {path}")
    actual_sha256 = sha256_file(path)
    if expected_sha256 is not None and actual_sha256.lower() != expected_sha256.lower():
        raise InputError(
            f"P-0061 anchor SHA-256 mismatch: expected {expected_sha256}, got {actual_sha256}"
        )
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise InputError(f"cannot parse P-0061 anchor file: {exc}") from exc
    if payload.get("protocol") != "P-0061":
        raise InputError("anchor source must be a saved P-0061 result")
    if tuple(float(x) for x in payload.get("observer_angles_degrees_from_outward", ())) != tuple(P0061.ANGLES_DEGREES):
        raise InputError("P-0061 source angle coordinates differ from the frozen source grid")
    if tuple(float(x) for x in payload.get("target_redshifts", ())) != tuple(P0061.TARGET_REDSHIFTS):
        raise InputError("P-0061 source redshift coordinates differ from the frozen source grid")
    if tuple(float(x) for x in payload.get("seed_scale_factors", ())) != tuple(P0061.SEEDING_SCALES):
        raise InputError("P-0061 source seed slices differ from the frozen source grid")
    conventions = payload.get("conventions", {})
    if conventions.get("P0053_primary_nodes") != 24:
        raise InputError("P-0061 anchors were not computed with 24 P-0053 angular nodes")
    if conventions.get("P0053_primary_tolerances") != P0061.P0053.STRICT_TOLERANCE:
        raise InputError("P-0061 anchor radiation tolerances differ from the frozen strict settings")
    rows = payload.get("projected_grid")
    if not isinstance(rows, list):
        raise InputError("P-0061 result is missing its projected_grid list")
    return payload, actual_sha256


def exact_anchor_map(payload: dict[str, Any], observer_offset: float = OBSERVER_OFFSET) -> dict[tuple[float, float, float], dict[str, Any]]:
    """Return the requested exact P-0061 nodes, keyed by (seed, alpha, z)."""
    protocol_for_offset(observer_offset)
    expected_angles = {float(x) for x in P0061.ANGLES_DEGREES}
    expected_redshifts = {float(x) for x in P0061.TARGET_REDSHIFTS}
    expected_seeds = {float(x) for x in SEED_SCALES}
    anchors: dict[tuple[float, float, float], dict[str, Any]] = {}
    for row in payload["projected_grid"]:
        if float(row["observer_offset_c_over_H0"]) != observer_offset:
            continue
        seed = float(row["seed_scale_factor"])
        angle = float(row["observer_alpha_degrees"])
        redshift = float(row["scatterer_redshift"])
        key = (seed, angle, redshift)
        if seed not in expected_seeds or angle not in expected_angles or redshift not in expected_redshifts:
            continue
        if key in anchors:
            raise InputError(f"duplicate P-0061 exact-coordinate anchor {key}")
        value = row.get("projected_c_a1_mu_km_s")
        if value is None or not math.isfinite(float(value)):
            raise InputError(f"nonfinite P-0061 anchor at {key}")
        anchors[key] = row
    expected = {
        (seed, angle, redshift)
        for seed in expected_seeds
        for angle in expected_angles
        for redshift in expected_redshifts
    }
    missing = expected - set(anchors)
    if missing:
        raise InputError(f"P-0061 source is missing {len(missing)} exact d={observer_offset:g} grid coordinates")
    if len(anchors) != 70:
        raise InputError(f"expected 70 exact d={observer_offset:g} P-0061 anchors, found {len(anchors)}")
    return anchors


def check_anchor_source(path: Path, expected_sha256: str | None,
                        observer_offset: float = OBSERVER_OFFSET) -> dict[str, Any]:
    payload, actual_sha256 = _anchor_rows(path, expected_sha256)
    anchors = exact_anchor_map(payload, observer_offset)
    return {
        "protocol": protocol_for_offset(observer_offset),
        "mode": "anchor-source check only; no new model integration",
        "anchor_source": {
            "protocol": "P-0061",
            "file_name": path.name,
            "sha256": actual_sha256,
            "reused_exact_p0061_rows": len(anchors),
        },
        "old_grid_coordinates": {
            "observer_offset_c_over_H0": observer_offset,
            "angles_degrees": list(P0061.ANGLES_DEGREES),
            "redshifts": list(P0061.TARGET_REDSHIFTS),
            "seed_scale_factors": list(SEED_SCALES),
        },
        "anchor_grid_complete": True,
    }


def _bracket(axis: np.ndarray, point: float) -> tuple[int, int]:
    axis = np.asarray(axis, dtype=float)
    tolerance = 2e-14
    if point < axis[0] - tolerance or point > axis[-1] + tolerance:
        raise ValueError(f"query {point} lies outside interpolation support [{axis[0]}, {axis[-1]}]")
    point = min(max(point, float(axis[0])), float(axis[-1]))
    right = int(np.searchsorted(axis, point, side="right"))
    if right <= 0:
        return 0, 0
    if right >= axis.size:
        return axis.size - 1, axis.size - 1
    return right - 1, right


def _grid_axes(grid: dict[tuple[float, float], float]) -> tuple[np.ndarray, np.ndarray, dict[tuple[float, float], float]]:
    angles = np.asarray(sorted({float(key[0]) for key in grid}), dtype=float)
    redshifts = np.asarray(sorted({float(key[1]) for key in grid}), dtype=float)
    expected_count = int(angles.size * redshifts.size)
    if len(grid) != expected_count or angles.size < 2 or redshifts.size < 2:
        raise ValueError("interpolation grid must be a complete tensor product with at least two points per axis")
    if any(not math.isfinite(float(value)) for value in grid.values()):
        raise ValueError("interpolation grid contains a nonfinite value")
    return angles, redshifts, grid


def bilinear_interpolate(grid: dict[tuple[float, float], float], angle: float, z: float) -> float:
    """Bilinear interpolation on (z, cos(alpha)); out-of-support queries fail."""
    angles, redshifts, grid = _grid_axes(grid)
    cosines = np.cos(np.radians(angles))[::-1]
    cos_angle = math.cos(math.radians(float(angle)))
    i0, i1 = _bracket(cosines, cos_angle)
    z0, z1 = _bracket(redshifts, float(z))
    cos_angle = min(max(cos_angle, float(cosines[0])), float(cosines[-1]))
    z_value = min(max(float(z), float(redshifts[0])), float(redshifts[-1]))
    reversed_angles = angles[::-1]
    c0, c1 = float(cosines[i0]), float(cosines[i1])
    a0, a1 = float(reversed_angles[i0]), float(reversed_angles[i1])
    wz = 0.0 if z0 == z1 else (z_value - float(redshifts[z0])) / (float(redshifts[z1]) - float(redshifts[z0]))
    wc = 0.0 if i0 == i1 else (cos_angle - c0) / (c1 - c0)
    low_z = ((1.0 - wc) * float(grid[(a0, float(redshifts[z0]))])
             + wc * float(grid[(a1, float(redshifts[z0]))]))
    if z0 == z1:
        return float(low_z)
    high_z = ((1.0 - wc) * float(grid[(a0, float(redshifts[z1]))])
              + wc * float(grid[(a1, float(redshifts[z1]))]))
    return float((1.0 - wz) * low_z + wz * high_z)


def shape_preserving_cubic_interpolate(
    grid: dict[tuple[float, float], float], angle: float, z: float
) -> float:
    """PCHIP in cos(alpha) at each z, then PCHIP in z; never extrapolate."""
    angles, redshifts, grid = _grid_axes(grid)
    cosines = np.cos(np.radians(angles))[::-1]
    reversed_angles = angles[::-1]
    cos_angle = math.cos(math.radians(float(angle)))
    _bracket(cosines, cos_angle)
    _bracket(redshifts, float(z))
    cos_angle = min(max(cos_angle, float(cosines[0])), float(cosines[-1]))
    z_value = min(max(float(z), float(redshifts[0])), float(redshifts[-1]))
    by_redshift = np.asarray([
        float(PchipInterpolator(
            cosines,
            np.asarray([grid[(float(a), float(zi))] for a in reversed_angles], dtype=float),
            extrapolate=False,
        )(cos_angle))
        for zi in redshifts
    ], dtype=float)
    return float(PchipInterpolator(redshifts, by_redshift, extrapolate=False)(z_value))


def _compute_angle_group(task: tuple[str, float, float, tuple[float, ...]]) -> tuple[str, float, list[dict[str, Any]], dict[str, Any]]:
    task_name, observer_offset, angle, redshifts = task
    events, diagnostics = P0061.trace_events(
        observer_offset, angle, redshifts, nonuniform=True
    )
    rows: list[dict[str, Any]] = []
    for z in redshifts:
        event = events[float(z)]
        for seed in SEED_SCALES:
            projected = P0061.project_event(
                event, seed, nonuniform=True, node_count=24
            )
            rows.append({
                "observer_offset_c_over_H0": observer_offset,
                "seed_scale_factor": float(seed),
                "observer_alpha_degrees": float(angle),
                "scatterer_redshift": float(z),
                "projected_c_a1_mu_km_s": float(projected["projected_c_a1_mu_km_s"]),
                "source": f"{protocol_for_offset(observer_offset)} direct",
                "normalized_null_residual": float(event["normalized_null_residual"]),
                "max_angular_momentum_relative_error": float(projected["max_angular_momentum_relative_error"]),
                "a1": float(projected["a1"]),
                "mu": float(projected["mu"]),
                "scatterer_radius_c_over_H0": float(event["radius"]),
                "node_count": int(projected["node_count"]),
                "rtol": float(projected["rtol"]),
                "atol": float(projected["atol"]),
            })
    return task_name, float(angle), rows, diagnostics


def _run_angle_groups(
    task_name: str,
    groups: dict[float, set[float]],
    workers: int,
    progress: bool,
    observer_offset: float = OBSERVER_OFFSET,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    protocol = protocol_for_offset(observer_offset)
    tasks = [
        (task_name, observer_offset, angle, tuple(sorted(redshifts)))
        for angle, redshifts in sorted(groups.items())
    ]
    rows: list[dict[str, Any]] = []
    diagnostics: dict[str, Any] = {}
    if workers < 1 or workers > MAX_WORKERS:
        raise ValueError(f"workers must be between 1 and {MAX_WORKERS}")
    if workers == 1:
        finished = [_compute_angle_group(task) for task in tasks]
    else:
        finished = []
        with ThreadPoolExecutor(max_workers=workers, thread_name_prefix=f"{protocol.lower()}-ray") as pool:
            future_map = {pool.submit(_compute_angle_group, task): task for task in tasks}
            for done_count, future in enumerate(as_completed(future_map), start=1):
                finished.append(future.result())
                if progress:
                    _name, angle, _rows, _diag = finished[-1]
                    print(f"{protocol} {task_name}: alpha={angle:g} complete ({done_count}/{len(tasks)})",
                          file=sys.stderr, flush=True)
    if workers == 1 and progress:
        for done_count, item in enumerate(finished, start=1):
            _name, angle, _rows, _diag = item
            print(f"{protocol} {task_name}: alpha={angle:g} complete ({done_count}/{len(tasks)})",
                  file=sys.stderr, flush=True)
    finished.sort(key=lambda result: result[1])
    for _name, angle, angle_rows, diag in finished:
        rows.extend(angle_rows)
        diagnostics[f"alpha={angle:g}"] = {
            "max_normalized_null_constraint_residual": float(diag["max_normalized_null_constraint_residual"]),
            "minimum_A": float(diag["minimum_A"]),
            "minimum_proper_age": float(diag["minimum_proper_age"]),
        }
    rows.sort(key=lambda row: (
        row["seed_scale_factor"], row["observer_alpha_degrees"], row["scatterer_redshift"]
    ))
    return rows, diagnostics


def _aggregate_errors(checks: list[dict[str, Any]], method: str) -> dict[str, Any]:
    err_key = f"{method}_absolute_error_km_s"
    truth_key = "direct_projected_km_s"
    errors = np.asarray([row[err_key] for row in checks], dtype=float)
    truths = np.asarray([row[truth_key] for row in checks], dtype=float)
    max_index = int(np.argmax(errors))
    relative_norm = None if float(np.linalg.norm(truths)) == 0.0 else float(
        np.linalg.norm(errors) / np.linalg.norm(truths)
    )
    by_seed = {}
    for seed in SEED_SCALES:
        selected = [row for row in checks if row["seed_scale_factor"] == seed]
        seed_errors = np.asarray([row[err_key] for row in selected], dtype=float)
        seed_truths = np.asarray([row[truth_key] for row in selected], dtype=float)
        seed_norm = float(np.linalg.norm(seed_truths))
        by_seed[f"{seed:g}"] = {
            "maximum_absolute_error_km_s": float(np.max(seed_errors)),
            "relative_l2_error_norm": None if seed_norm == 0.0 else float(np.linalg.norm(seed_errors) / seed_norm),
        }
    return {
        "maximum_absolute_error_km_s": float(errors[max_index]),
        "maximum_error_position": {
            "observer_alpha_degrees": float(checks[max_index]["observer_alpha_degrees"]),
            "scatterer_redshift": float(checks[max_index]["scatterer_redshift"]),
            "seed_scale_factor": float(checks[max_index]["seed_scale_factor"]),
        },
        "relative_l2_error_norm": relative_norm,
        "by_seed": by_seed,
    }


def _heldout_diagnostics(checks: list[dict[str, Any]]) -> dict[str, Any]:
    windows = []
    for angle, z in HELDOUT_POSITIONS:
        subset = [row for row in checks
                  if row["observer_alpha_degrees"] == angle and row["scatterer_redshift"] == z]
        windows.append({
            "observer_alpha_degrees": float(angle),
            "scatterer_redshift": float(z),
            "seed_count": int(len(subset)),
            "direct_seed_window_km_s": [
                float(min(row["direct_projected_km_s"] for row in subset)),
                float(max(row["direct_projected_km_s"] for row in subset)),
            ],
            "bilinear_seed_window_km_s": [
                float(min(row["bilinear_interpolated_km_s"] for row in subset)),
                float(max(row["bilinear_interpolated_km_s"] for row in subset)),
            ],
            "shape_preserving_cubic_seed_window_km_s": [
                float(min(row["shape_preserving_cubic_interpolated_km_s"] for row in subset)),
                float(max(row["shape_preserving_cubic_interpolated_km_s"] for row in subset)),
            ],
            "bilinear_max_error_across_seed_slices_km_s": float(
                max(row["bilinear_absolute_error_km_s"] for row in subset)
            ),
            "cubic_max_error_across_seed_slices_km_s": float(
                max(row["shape_preserving_cubic_absolute_error_km_s"] for row in subset)
            ),
        })
    return {"two_seed_joint_windows": windows}


def score(anchor_path: Path, expected_anchor_sha256: str | None, workers: int, progress: bool,
          observer_offset: float = OBSERVER_OFFSET) -> dict[str, Any]:
    started = time.perf_counter()
    protocol = protocol_for_offset(observer_offset)
    payload, anchor_sha256 = _anchor_rows(anchor_path, expected_anchor_sha256)
    old_anchors = exact_anchor_map(payload, observer_offset)

    full_keys = {
        (float(seed), float(angle), float(z))
        for seed in SEED_SCALES
        for angle in GRID_ANGLES_DEGREES
        for z in GRID_REDSHIFTS
    }
    new_grid_keys = sorted(full_keys - set(old_anchors))
    expected_new_count = (len(GRID_ANGLES_DEGREES) * len(GRID_REDSHIFTS) -
                          len(P0061.ANGLES_DEGREES) * len(P0061.TARGET_REDSHIFTS)) * len(SEED_SCALES)
    if len(new_grid_keys) != expected_new_count:
        raise InputError(f"expected {expected_new_count} new direct grid cells, got {len(new_grid_keys)}")

    grid_angle_groups: dict[float, set[float]] = {}
    for _seed, angle, z in new_grid_keys:
        grid_angle_groups.setdefault(float(angle), set()).add(float(z))
    new_grid_rows, grid_diagnostics = _run_angle_groups(
        "dense-grid", grid_angle_groups, workers, progress, observer_offset
    )
    new_grid_map = {
        (float(row["seed_scale_factor"]), float(row["observer_alpha_degrees"]), float(row["scatterer_redshift"])): row
        for row in new_grid_rows
    }
    if set(new_grid_map) != set(new_grid_keys):
        raise InputError("direct dense-grid computation did not return every preregistered new coordinate")

    heldout_groups: dict[float, set[float]] = {}
    for angle, z in HELDOUT_POSITIONS:
        heldout_groups.setdefault(float(angle), set()).add(float(z))
    heldout_direct_rows, heldout_diagnostics = _run_angle_groups(
        "heldout-controls", heldout_groups, workers, progress, observer_offset
    )
    heldout_map = {
        (float(row["seed_scale_factor"]), float(row["observer_alpha_degrees"]), float(row["scatterer_redshift"])): row
        for row in heldout_direct_rows
    }
    expected_heldout_keys = {
        (float(seed), float(angle), float(z))
        for seed in SEED_SCALES for angle, z in HELDOUT_POSITIONS
    }
    if set(heldout_map) != expected_heldout_keys:
        raise InputError("held-out direct controls differ from the frozen P-0074 positions")

    full_grid: list[dict[str, Any]] = []
    for key in sorted(full_keys):
        seed, angle, z = key
        if key in old_anchors:
            old = old_anchors[key]
            row = {
                "observer_offset_c_over_H0": observer_offset,
                "seed_scale_factor": seed,
                "observer_alpha_degrees": angle,
                "scatterer_redshift": z,
                "projected_c_a1_mu_km_s": float(old["projected_c_a1_mu_km_s"]),
                "source": "P-0061 exact-coordinate frozen",
                "normalized_null_residual": float(old["normalized_null_residual"]),
                "max_angular_momentum_relative_error": float(old["max_angular_momentum_relative_error"]),
                "a1": float(old["a1"]),
                "mu": float(old["mu"]),
                "scatterer_radius_c_over_H0": float(old["scatterer_radius_c_over_H0"]),
                "node_count": int(old["node_count"]),
                "rtol": float(old["rtol"]),
                "atol": float(old["atol"]),
            }
        else:
            row = dict(new_grid_map[key])
        full_grid.append(row)

    # The frozen anchor values are copied unchanged; exact equality is the
    # old-node reproduction check, not a new interpolation or model solve.
    reused_rows = [row for row in full_grid if row["source"] == "P-0061 exact-coordinate frozen"]
    old_node_max_difference = max(
        abs(float(row["projected_c_a1_mu_km_s"])
            - float(old_anchors[(row["seed_scale_factor"], row["observer_alpha_degrees"], row["scatterer_redshift"])]
                    ["projected_c_a1_mu_km_s"]))
        for row in reused_rows
    )
    if old_node_max_difference != 0.0:
        raise InputError("P-0061 exact-coordinate anchors changed while building the P-0074 grid")

    value_grids: dict[float, dict[tuple[float, float], float]] = {
        seed: {
            (row["observer_alpha_degrees"], row["scatterer_redshift"]): row["projected_c_a1_mu_km_s"]
            for row in full_grid if row["seed_scale_factor"] == seed
        }
        for seed in SEED_SCALES
    }
    heldout_checks: list[dict[str, Any]] = []
    for key in sorted(expected_heldout_keys):
        seed, angle, z = key
        direct = float(heldout_map[key]["projected_c_a1_mu_km_s"])
        bilinear = bilinear_interpolate(value_grids[seed], angle, z)
        cubic = shape_preserving_cubic_interpolate(value_grids[seed], angle, z)
        bilinear_error = abs(direct - bilinear)
        cubic_error = abs(direct - cubic)
        relative = None if direct == 0.0 else bilinear_error / abs(direct)
        heldout_checks.append({
            "observer_alpha_degrees": angle,
            "scatterer_redshift": z,
            "seed_scale_factor": seed,
            "direct_projected_km_s": direct,
            "bilinear_interpolated_km_s": float(bilinear),
            "bilinear_absolute_error_km_s": float(bilinear_error),
            "bilinear_error_relative_to_local_amplitude": None if relative is None else float(relative),
            "shape_preserving_cubic_interpolated_km_s": float(cubic),
            "shape_preserving_cubic_absolute_error_km_s": float(cubic_error),
            "shape_preserving_cubic_error_relative_to_local_amplitude": (
                None if direct == 0.0 else float(cubic_error / abs(direct))
            ),
        })

    bilinear_summary = _aggregate_errors(heldout_checks, "bilinear")
    cubic_summary = _aggregate_errors(heldout_checks, "shape_preserving_cubic")
    primary_passed = all(row["bilinear_absolute_error_km_s"] <= MAX_PRIMARY_ERROR_KM_S
                         for row in heldout_checks)
    all_grid_node_recovery_error = 0.0
    support_boundary_recovery_error = 0.0
    for seed, grid in value_grids.items():
        for (angle, z), exact_value in grid.items():
            node_error = max(
                abs(bilinear_interpolate(grid, angle, z) - exact_value),
                abs(shape_preserving_cubic_interpolate(grid, angle, z) - exact_value),
            )
            all_grid_node_recovery_error = max(all_grid_node_recovery_error, node_error)
            if angle in (min(GRID_ANGLES_DEGREES), max(GRID_ANGLES_DEGREES)) or z in (
                min(GRID_REDSHIFTS), max(GRID_REDSHIFTS)
            ):
                support_boundary_recovery_error = max(support_boundary_recovery_error, node_error)
    if all_grid_node_recovery_error > 1e-8:
        raise RuntimeError(f"interpolators do not recover exact nodes: error={all_grid_node_recovery_error}")

    max_null = max(
        [float(row["normalized_null_residual"]) for row in full_grid]
        + [float(row["normalized_null_residual"]) for row in heldout_direct_rows]
    )
    max_angular_momentum = max(
        [float(row["max_angular_momentum_relative_error"]) for row in full_grid]
        + [float(row["max_angular_momentum_relative_error"]) for row in heldout_direct_rows]
    )
    require_solver_gates(max_null, max_angular_momentum)
    total_direct_grid_count = len(new_grid_rows)
    total_holdout_count = len(heldout_direct_rows)
    prior_elapsed = float(payload.get("runtime_seconds", 0.0))
    prior_equivalent_24_node_projections = 140.0 + 0.5 * 24.0 + 3.0 + 8.0 + 4.0
    estimated_serial_seconds = (
        prior_elapsed * (total_direct_grid_count + total_holdout_count)
        / prior_equivalent_24_node_projections
        if prior_elapsed > 0.0 else None
    )

    return {
        "protocol": protocol,
        "status": "passed" if primary_passed else "failed_primary_interpolation_gate",
        "scope": f"d={observer_offset:g} off-center synthetic projection only; no ACT scatterer inference, center fit, observed temperatures or inferred physical radius",
        "units": "projected c*a1*mu in km/s; coordinates in c/H0 units",
        "anchor_source": {
            "protocol": "P-0061",
            "file_name": anchor_path.name,
            "sha256": anchor_sha256,
            "reused_exact_p0061_rows": len(reused_rows),
            "old_node_reproduction_max_absolute_difference_km_s": float(old_node_max_difference),
        },
        "code_sources": {
            "p0074_script_sha256": sha256_file(Path(__file__).resolve()),
            "p0061_solver_file": "analysis/radial-offcenter-dipole.py",
            "p0061_solver_sha256": sha256_file(ROOT / "analysis" / "radial-offcenter-dipole.py"),
        },
        "grid_spec": {
            "observer_offset_c_over_H0": observer_offset,
            "observer_angles_degrees_from_outward": list(GRID_ANGLES_DEGREES),
            "target_redshifts": list(GRID_REDSHIFTS),
            "seed_scale_factors": list(SEED_SCALES),
            "shape": [len(SEED_SCALES), len(GRID_ANGLES_DEGREES), len(GRID_REDSHIFTS)],
            "value_field": "projected_c_a1_mu_km_s",
            "primary_interpolation": "bilinear in z and cos(observer alpha)",
            "descriptive_comparator": "PCHIP in cos(observer alpha), then PCHIP in z; no extrapolation",
            "direct_new_grid_cells": total_direct_grid_count,
        },
        "solver_metrics": {
            "maximum_normalized_null_residual": float(max_null),
            "maximum_angular_momentum_relative_error": float(max_angular_momentum),
            "null_limit": P0061.MAX_NULL_RESIDUAL,
            "angular_momentum_limit": P0061.MAX_ANGULAR_MOMENTUM_ERROR,
            "trajectory_checks_by_new_grid_angle": grid_diagnostics,
            "trajectory_checks_by_heldout_angle": heldout_diagnostics,
        },
        "full_anchor_grid": full_grid,
        "interpolation_validation": {
            "primary_method": "bilinear in (z, cos alpha)",
            "primary_gate": {
                "maximum_absolute_error_limit_km_s": MAX_PRIMARY_ERROR_KM_S,
                "passed": bool(primary_passed),
                "maximum_absolute_error_km_s": bilinear_summary["maximum_absolute_error_km_s"],
                "maximum_error_position": bilinear_summary["maximum_error_position"],
                "relative_l2_error_norm": bilinear_summary["relative_l2_error_norm"],
                "by_seed": bilinear_summary["by_seed"],
            },
            "shape_preserving_cubic_descriptive_comparator": cubic_summary,
            "withheld_nodes_used_as_interpolation_input": False,
            "heldout_checks": heldout_checks,
            **_heldout_diagnostics(heldout_checks),
            "support_boundary_exact_node_recovery": {
                "max_absolute_difference_km_s": float(support_boundary_recovery_error),
                "passed": bool(support_boundary_recovery_error <= 1e-8),
                "boundaries_checked": "both alpha edges and both redshift edges, for both seed slices",
            },
            "joint_fixture_diagnostics_are_not_certified_interpolation_error_bounds": True,
        },
        "reproducibility_checks": {
            "exact_node_recovery_max_absolute_difference_km_s": float(all_grid_node_recovery_error),
            "support_boundary_exact_node_recovery_max_absolute_difference_km_s": float(
                support_boundary_recovery_error
            ),
            "old_p0061_nodes_reused_without_recomputation": len(reused_rows),
            "new_cells_directly_integrated": total_direct_grid_count,
            "heldout_direct_controls": total_holdout_count,
            "interpolation_support": {
                "observer_alpha_degrees": [min(GRID_ANGLES_DEGREES), max(GRID_ANGLES_DEGREES)],
                "redshift": [min(GRID_REDSHIFTS), max(GRID_REDSHIFTS)],
                "extrapolation_allowed": False,
            },
            "max_null_and_angular_momentum_metrics_pass": True,
        },
        "runtime_estimate": {
            "basis_p0061_runtime_seconds": prior_elapsed,
            "basis_equivalent_24_node_projection_count": prior_equivalent_24_node_projections,
            "p0074_direct_24_node_projection_count": total_direct_grid_count + total_holdout_count,
            "estimated_serial_seconds": None if estimated_serial_seconds is None else float(estimated_serial_seconds),
            "estimated_serial_minutes": None if estimated_serial_seconds is None else float(estimated_serial_seconds / 60.0),
            "requested_workers": int(workers),
            "worker_cap": MAX_WORKERS,
            "parallel_speedup_guaranteed": False,
        },
        "elapsed_runtime_seconds": float(time.perf_counter() - started),
    }


def require_solver_gates(max_null: float, max_angular_momentum: float) -> None:
    if max_null > P0061.MAX_NULL_RESIDUAL:
        raise RuntimeError(f"null residual {max_null} exceeds {P0061.MAX_NULL_RESIDUAL}")
    if max_angular_momentum > P0061.MAX_ANGULAR_MOMENTUM_ERROR:
        raise RuntimeError(
            f"angular-momentum error {max_angular_momentum} exceeds {P0061.MAX_ANGULAR_MOMENTUM_ERROR}"
        )


def _synthetic_grid(angles: tuple[float, ...], redshifts: tuple[float, ...], function) -> dict[tuple[float, float], float]:
    return {
        (float(angle), float(z)): float(function(float(angle), float(z)))
        for angle in angles for z in redshifts
    }


def _expect_value_error(function, *args) -> bool:
    try:
        function(*args)
    except ValueError:
        return True
    return False


def self_test() -> dict[str, Any]:
    started = time.perf_counter()
    checks: list[str] = []

    linear = _synthetic_grid(
        GRID_ANGLES_DEGREES,
        GRID_REDSHIFTS,
        lambda angle, z: 17.0 + 31.0 * z - 8.0 * math.cos(math.radians(angle)),
    )
    constant = _synthetic_grid(GRID_ANGLES_DEGREES, GRID_REDSHIFTS, lambda _angle, _z: -3.25)
    exact_recovery_error = 0.0
    for angle in GRID_ANGLES_DEGREES:
        for z in GRID_REDSHIFTS:
            exact = linear[(float(angle), float(z))]
            exact_recovery_error = max(
                exact_recovery_error,
                abs(bilinear_interpolate(linear, angle, z) - exact),
                abs(shape_preserving_cubic_interpolate(linear, angle, z) - exact),
            )
    assert exact_recovery_error <= 1e-10
    checks.append("both interpolation methods recover every exact synthetic node")

    for angle, z in HELDOUT_POSITIONS:
        exact_affine = 17.0 + 31.0 * z - 8.0 * math.cos(math.radians(angle))
        assert abs(bilinear_interpolate(linear, angle, z) - exact_affine) <= 1e-10
        assert abs(shape_preserving_cubic_interpolate(linear, angle, z) - exact_affine) <= 1e-9
        assert abs(bilinear_interpolate(constant, angle, z) + 3.25) <= 1e-12
        assert abs(shape_preserving_cubic_interpolate(constant, angle, z) + 3.25) <= 1e-12
    checks.append("constant and affine surfaces reproduce under bilinear and sequential PCHIP")

    boundary_positions = (
        (GRID_ANGLES_DEGREES[0], GRID_REDSHIFTS[0]),
        (GRID_ANGLES_DEGREES[0], GRID_REDSHIFTS[-1]),
        (GRID_ANGLES_DEGREES[-1], GRID_REDSHIFTS[0]),
        (GRID_ANGLES_DEGREES[-1], GRID_REDSHIFTS[-1]),
    )
    for angle, z in boundary_positions:
        value = linear[(float(angle), float(z))]
        assert bilinear_interpolate(linear, angle, z) == value
        assert shape_preserving_cubic_interpolate(linear, angle, z) == value
    assert _expect_value_error(bilinear_interpolate, linear, 1.0, 0.5)
    assert _expect_value_error(shape_preserving_cubic_interpolate, linear, 1.0, 0.5)
    assert _expect_value_error(bilinear_interpolate, linear, 90.0, 0.09)
    assert _expect_value_error(shape_preserving_cubic_interpolate, linear, 90.0, 1.01)
    checks.append("both support boundaries are included and every extrapolation direction is rejected")

    def affine_fixture(angle: float, z: float, seed: float) -> float:
        return 17.0 + 31.0 * z - 8.0 * math.cos(math.radians(angle)) + 5.0 * seed

    synthetic_payload = {
        "protocol": "P-0061",
        "observer_angles_degrees_from_outward": list(P0061.ANGLES_DEGREES),
        "target_redshifts": list(P0061.TARGET_REDSHIFTS),
        "seed_scale_factors": list(SEED_SCALES),
        "conventions": {
            "P0053_primary_nodes": 24,
            "P0053_primary_tolerances": dict(P0061.P0053.STRICT_TOLERANCE),
        },
        "runtime_seconds": 929.5622877000133,
        "projected_grid": [
            {
                "observer_offset_c_over_H0": observer_offset,
                "seed_scale_factor": seed,
                "observer_alpha_degrees": angle,
                "scatterer_redshift": z,
                "projected_c_a1_mu_km_s": affine_fixture(angle, z, seed),
                "normalized_null_residual": 1e-12,
                "max_angular_momentum_relative_error": 1e-8,
                "a1": 0.001,
                "mu": math.cos(math.radians(angle)),
                "scatterer_radius_c_over_H0": 0.2,
                "node_count": 24,
                "rtol": P0061.P0053.STRICT_TOLERANCE["rtol"],
                "atol": P0061.P0053.STRICT_TOLERANCE["atol"],
            }
            for observer_offset in SUPPORTED_OFFSETS
            for seed in SEED_SCALES
            for angle in P0061.ANGLES_DEGREES
            for z in P0061.TARGET_REDSHIFTS
        ],
    }

    def synthetic_trace_events(displacement, angle_degrees, redshifts, *, nonuniform):
        events = {
            float(z): {
                "alpha": float(angle_degrees), "z": float(z), "mu": math.cos(math.radians(float(angle_degrees))),
                "radius": 0.2, "normalized_null_residual": 1e-12,
            }
            for z in redshifts
        }
        diagnostics = {
            "max_normalized_null_constraint_residual": 1e-12,
            "minimum_A": 0.4,
            "minimum_proper_age": 0.3,
        }
        return events, diagnostics

    def synthetic_project_event(event, seed_scale, *, nonuniform, node_count=24, rtol=None, atol=None,
                                expected_scatter_redshift=None):
        standard = P0061.P0053.STRICT_TOLERANCE
        return {
            "projected_c_a1_mu_km_s": affine_fixture(event["alpha"], event["z"], seed_scale),
            "max_angular_momentum_relative_error": 1e-8,
            "a1": 0.001,
            "mu": event["mu"],
            "node_count": int(node_count),
            "rtol": float(standard["rtol"] if rtol is None else rtol),
            "atol": float(standard["atol"] if atol is None else atol),
        }

    original_trace = P0061.trace_events
    original_project = P0061.project_event
    try:
        with tempfile.TemporaryDirectory(prefix="asap-p0074-synthetic-") as temp_dir:
            synthetic_path = Path(temp_dir) / "p0061-synthetic.json"
            synthetic_path.write_text(json.dumps(synthetic_payload), encoding="utf-8")
            synthetic_hash = sha256_file(synthetic_path)
            P0061.trace_events = synthetic_trace_events
            P0061.project_event = synthetic_project_event
            serial = score(synthetic_path, synthetic_hash, workers=1, progress=False)
            parallel = score(synthetic_path, synthetic_hash, workers=2, progress=False)
            d01_serial = score(synthetic_path, synthetic_hash, workers=1, progress=False,
                               observer_offset=0.1)
    finally:
        P0061.trace_events = original_trace
        P0061.project_event = original_project
    assert serial["status"] == "passed" and parallel["status"] == "passed"
    assert len(serial["full_anchor_grid"]) == 234
    assert serial["anchor_source"]["reused_exact_p0061_rows"] == 70
    assert serial["grid_spec"]["direct_new_grid_cells"] == 164
    assert len(serial["interpolation_validation"]["heldout_checks"]) == 12
    assert serial["full_anchor_grid"] == parallel["full_anchor_grid"]
    assert serial["interpolation_validation"]["heldout_checks"] == parallel["interpolation_validation"]["heldout_checks"]
    assert d01_serial["protocol"] == "P-0086"
    assert d01_serial["grid_spec"]["observer_offset_c_over_H0"] == 0.1
    assert d01_serial["anchor_source"]["reused_exact_p0061_rows"] == 70
    assert d01_serial["grid_spec"]["direct_new_grid_cells"] == 164
    assert [row["projected_c_a1_mu_km_s"] for row in d01_serial["full_anchor_grid"]] == [
        row["projected_c_a1_mu_km_s"] for row in serial["full_anchor_grid"]
    ]
    checks.append("synthetic full-path coverage at both offsets, exact-node reuse, holdout separation and worker determinism")

    p0061_check = P0061.self_test()
    near_axis = p0061_check["near_axis_positive_radius_control"]
    assert near_axis["minimum_radius"] > 0.0
    assert near_axis["max_angular_momentum_relative_error"] <= P0061.MAX_ANGULAR_MOMENTUM_ERROR
    assert near_axis["trajectory_max_null_residual"] <= P0061.MAX_NULL_RESIDUAL
    checks.append("P-0061 synthetic null, homogeneous, near-axis, and legacy-equivalence controls")

    return {
        "protocol": "P-0074",
        "self_test": "passed",
        "synthetic_assertions": checks,
        "synthetic_exact_node_recovery_max_error": float(exact_recovery_error),
        "p0061_near_axis_minimum_radius": float(near_axis["minimum_radius"]),
        "p0061_near_axis_angular_momentum_error": float(near_axis["max_angular_momentum_relative_error"]),
        "p0061_near_axis_null_residual": float(near_axis["trajectory_max_null_residual"]),
        "p0061_grid_scored": False,
        "p0074_new_grid_scored": False,
        "act_data_read": False,
        "runtime_seconds": float(time.perf_counter() - started),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic interpolation and P-0061 diagnostics only")
    modes.add_argument("--check-anchors", action="store_true", help="validate/count P-0061 nodes only; no new integrations")
    modes.add_argument("--score", action="store_true", help="compute the selected offset's grid and held-out controls")
    parser.add_argument("--observer-offset", type=float, choices=SUPPORTED_OFFSETS, default=OBSERVER_OFFSET,
                        help="observer distance in c/H0 units (default 0.5; 0.1 selects frozen P-0086)")
    parser.add_argument("--anchors", type=Path, default=DEFAULT_ANCHORS,
                        help="frozen P-0061 result JSON")
    parser.add_argument("--anchor-sha256", type=str, default=None,
                        help="required when --anchors differs from the pinned local P-0061 source")
    parser.add_argument("--workers", type=int, default=1,
                        help=f"optional worker threads (1 through {MAX_WORKERS})")
    parser.add_argument("--progress", action="store_true", help="report completed alpha groups to stderr")
    parser.add_argument("--output", type=Path, default=None,
                        help="new result path; defaults to a separate file for each observer offset")
    args = parser.parse_args()
    if args.workers < 1 or args.workers > MAX_WORKERS:
        parser.error(f"--workers must be in [1,{MAX_WORKERS}]")
    if args.anchors.resolve() == DEFAULT_ANCHORS.resolve():
        expected_sha256 = args.anchor_sha256 or DEFAULT_ANCHOR_SHA256
    else:
        if not args.anchor_sha256:
            parser.error("--anchor-sha256 is required for a non-default P-0061 anchor file")
        expected_sha256 = args.anchor_sha256
    try:
        if args.self_test:
            result = self_test()
        elif args.check_anchors:
            result = check_anchor_source(args.anchors, expected_sha256, args.observer_offset)
        else:
            result = score(args.anchors, expected_sha256, args.workers, args.progress,
                           args.observer_offset)
            output_path = args.output or DEFAULT_OUTPUTS[args.observer_offset]
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except Exception as error:
        result = {
            "protocol": protocol_for_offset(args.observer_offset),
            "status": "failed_before_completion",
            "detail": str(error),
            "new_grid_scored": bool(args.score),
            "act_data_read": False,
        }
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
