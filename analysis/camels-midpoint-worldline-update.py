#!/usr/bin/env python3
"""P-0085 synthetic/held-out test of an observed midpoint on CAMELS worldlines.

The score path first hashes and schema-checks the pinned TNG and Astrid trees,
then constructs exact early-to-middle-to-final main lineages. ``--self-test``
uses only synthetic trees and arrays; do not run ``--score`` before the P-0085
implementation/input freeze.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys
import time
from collections import Counter
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_DIR = ROOT / ".git" / "asap-session-inputs"
TNG_MANIFEST = ROOT / "research" / "camels-cv-input-hashes.json"
ASTRID_CAL_MANIFEST = ROOT / "research" / "camels-astrid-early-hashes.json"
ASTRID_EVAL_MANIFEST = ROOT / "research" / "camels-astrid-calibration-hashes.json"

TNG_TRAIN_BOXES = (0, 1, 2)
ASTRID_CAL_BOXES = (6, 7, 8)
ASTRID_EVAL_BOXES = (9, 10, 11)
EARLY_SNAPSHOT = {"IllustrisTNG": 18, "Astrid": 60}
MIDDLE_SNAPSHOT = {"IllustrisTNG": 24, "Astrid": 72}
FINAL_SNAPSHOT = {"IllustrisTNG": 33, "Astrid": 90}
SNAPSHOT_COUNT = {"IllustrisTNG": 34, "Astrid": 91}
SCALE_FACTOR = {"early": 0.489, "middle": 0.650, "final": 1.0}
MIN_COMPLETE_PER_BOX = 30
MIN_GAIN_NATS = 0.01

ARM_NAMES = (
    "direct_early_to_final",
    "two_stage_no_midpoint_update",
    "midpoint_oxygen_only",
    "midpoint_mass_sfr_only",
    "midpoint_oxygen_and_mass_sfr",
)
UPDATE_ARMS = (
    "midpoint_oxygen_only",
    "midpoint_mass_sfr_only",
    "midpoint_oxygen_and_mass_sfr",
)


def load_neighbor(module_name: str, file_name: str):
    source = Path(__file__).with_name(file_name)
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load shared helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


# P-0058 provides the validated OLS, linear oxygen relaxation and Student-t5
# scoring primitives. Its P-0043 dependency supplies the common CAMELS loader,
# P-0036 availability accounting, main-progenitor traversal and calibration.
P0058 = load_neighbor("asap_p0085_p0058_helpers", "camels-depletion-relaxation.py")
CAMELS = P0058.CAMELS
AVAILABILITY = P0058.AVAILABILITY
P0043 = P0058.P0043


def file_name(family: str, box: int) -> str:
    return f"camels-{family.lower()}-cv{int(box)}-tree.hdf5"


def read_hash_manifest(path: Path) -> dict[str, str]:
    value = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{Path(path).name} must be a basename-to-SHA256 object")
    result: dict[str, str] = {}
    for name, digest in value.items():
        if not isinstance(name, str) or not isinstance(digest, str) or len(digest) != 64:
            raise ValueError(f"{Path(path).name} has a malformed basename/SHA-256 entry")
        int(digest, 16)
        result[name] = digest.lower()
    return result


def input_specs(
    data_dir: Path,
    tng_manifest_path: Path,
    astrid_cal_manifest_path: Path,
    astrid_eval_manifest_path: Path,
) -> list[dict[str, Any]]:
    tng_hashes = read_hash_manifest(tng_manifest_path)
    astrid_cal_hashes = read_hash_manifest(astrid_cal_manifest_path)
    astrid_eval_hashes = read_hash_manifest(astrid_eval_manifest_path)
    specs: list[dict[str, Any]] = []
    for box in TNG_TRAIN_BOXES:
        name = file_name("tng", box)
        if name not in tng_hashes:
            raise ValueError(f"TNG training manifest lacks {name}")
        specs.append({"family": "IllustrisTNG", "box": box, "role": "training", "name": name,
                      "path": Path(data_dir) / name, "sha256": tng_hashes[name]})
    for box in ASTRID_CAL_BOXES:
        name = file_name("astrid", box)
        if name not in astrid_cal_hashes:
            raise ValueError(f"Astrid calibration manifest lacks {name}")
        specs.append({"family": "Astrid", "box": box, "role": "calibration", "name": name,
                      "path": Path(data_dir) / name, "sha256": astrid_cal_hashes[name]})
    for box in ASTRID_EVAL_BOXES:
        name = file_name("astrid", box)
        if name not in astrid_eval_hashes:
            raise ValueError(f"Astrid evaluation manifest lacks {name}")
        specs.append({"family": "Astrid", "box": box, "role": "evaluation", "name": name,
                      "path": Path(data_dir) / name, "sha256": astrid_eval_hashes[name]})
    return specs


def preflight_inputs(specs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Hash and schema check every archive before reading any outcome arrays."""
    checked = []
    for item in specs:
        actual = P0058.sha256_file(item["path"])
        if actual != item["sha256"]:
            raise ValueError(f"{item['name']} input SHA-256 mismatch")
        schema = P0058.inspect_schema(
            item["path"], item["family"], SNAPSHOT_COUNT[item["family"]]
        )
        checked.append({**item, "sha256": actual, "schema": schema})
    return checked


def feature_for_row(arrays: tuple[np.ndarray, ...], row: int) -> np.ndarray | None:
    """Apply the same P-0043 source mass/SFR/OH eligibility and feature layer."""
    _ids, _progenitors, _snapshots, masses, sfr, elements = arrays
    gas, stellar = masses[row, [0, 4]]
    hydrogen, oxygen = elements[row, [0, 4]]
    if stellar < 0.1 or not CAMELS.finite_positive(gas, stellar, sfr[row], hydrogen, oxygen):
        return None
    return np.asarray([
        np.log10(float(stellar)),
        np.log10(float(sfr[row])),
        CAMELS.oxygen_number_proxy(hydrogen, oxygen),
        np.log10(float(gas) / float(stellar)),
    ], dtype=float)


def target_oxygen_for_row(arrays: tuple[np.ndarray, ...], row: int) -> float | None:
    """P-0043 native target availability: positive SFR and H/O at the target."""
    _ids, _progenitors, _snapshots, _masses, sfr, elements = arrays
    hydrogen, oxygen = elements[row, [0, 4]]
    if not CAMELS.finite_positive(sfr[row], hydrogen, oxygen):
        return None
    return float(CAMELS.oxygen_number_proxy(hydrogen, oxygen))


def forward_to_snapshot(
    start_row: int,
    target_snapshot: int,
    ids: np.ndarray,
    first_progenitors: np.ndarray,
    snapshots: np.ndarray,
    descendants: np.ndarray,
    id_to_row: dict[int, int],
) -> tuple[int | None, str]:
    """Follow DescendantID and mark a branch secondary if links disagree."""
    row = int(start_row)
    if int(snapshots[row]) >= int(target_snapshot):
        return None, "start_not_before_target"
    secondary = False
    while int(snapshots[row]) < int(target_snapshot):
        descendant_id = int(descendants[row])
        if descendant_id == -1:
            return None, "terminated"
        following = id_to_row.get(descendant_id)
        if following is None:
            return None, "missing_id"
        current_snapshot = int(snapshots[row])
        next_snapshot = int(snapshots[following])
        if next_snapshot <= current_snapshot:
            return None, "nonincreasing_snapshot"
        if next_snapshot > target_snapshot:
            return None, "overshot_target"
        secondary |= int(first_progenitors[following]) != int(ids[row])
        row = int(following)
    if int(snapshots[row]) != int(target_snapshot):
        return None, "skipped_target_snapshot"
    return row, "secondary" if secondary else "main"


def reverse_main_row(
    target_row: int,
    departure_snapshot: int,
    id_to_row: dict[int, int],
    first_progenitors: np.ndarray,
    snapshots: np.ndarray,
) -> tuple[int | None, str | None]:
    row, reason = CAMELS.main_progenitor(
        int(target_row), int(departure_snapshot), id_to_row, first_progenitors, snapshots
    )
    return (None if row is None else int(row), reason)


def pair_is_one_to_one(pairs: list[tuple[int, int]]) -> set[tuple[int, int]]:
    source_counts = Counter(source for source, _target in pairs)
    target_counts = Counter(target for _source, target in pairs)
    return {
        pair for pair in pairs
        if source_counts[pair[0]] == 1 and target_counts[pair[1]] == 1
    }


def extract_worldlines(
    arrays: tuple[np.ndarray, ...],
    descendants: np.ndarray,
    family: str,
    box: int,
    role: str,
    source_sha256: str = "synthetic",
) -> dict[str, Any]:
    """Join direct and triplet ancestry, retaining only an exact common triplet."""
    if family not in EARLY_SNAPSHOT:
        raise ValueError(f"unsupported family {family}")
    ids, first_progenitors, snapshots, masses, sfr, elements = arrays
    if descendants.shape != ids.shape:
        raise ValueError("DescendantID and tree identity arrays are not aligned")
    if any(len(part) != len(ids) for part in (first_progenitors, snapshots, masses, sfr, elements)):
        raise ValueError("tree fields have inconsistent row counts")
    id_to_row = {int(identifier): row for row, identifier in enumerate(ids)}
    if len(id_to_row) != len(ids):
        raise ValueError("duplicate SubhaloID in archive")

    early = EARLY_SNAPSHOT[family]
    middle = MIDDLE_SNAPSHOT[family]
    final = FINAL_SNAPSHOT[family]
    raw_early_rows = np.flatnonzero(snapshots == early)
    raw_middle_rows = np.flatnonzero(snapshots == middle)
    raw_final_rows = np.flatnonzero(snapshots == final)
    early_features = {
        int(row): feature for row in raw_early_rows
        if (feature := feature_for_row(arrays, int(row))) is not None
    }
    middle_features = {
        int(row): feature for row in raw_middle_rows
        if (feature := feature_for_row(arrays, int(row))) is not None
    }

    # Cross-check eligible source counts and target semantics against the
    # shared P-0036/P-0043 availability implementation at all three links.
    availability_counts = {}
    for label, departure, target in (
        ("early_to_middle", early, middle),
        ("middle_to_final", middle, final),
        ("early_to_final", early, final),
    ):
        prepared = AVAILABILITY.prepare(
            arrays, descendants, departure, target_snapshot=target, include_oxygen=True
        )
        source_features = early_features if departure == early else middle_features
        expected_x = np.asarray(list(source_features.values()), dtype=float).reshape(-1, 4)
        if prepared[0].shape != expected_x.shape or not np.allclose(
            prepared[0], expected_x, rtol=0.0, atol=1e-13
        ):
            raise ValueError(f"P-0043 feature eligibility mismatch in {label}")
        availability_counts[label] = dict(prepared[2])

    counts: Counter[str] = Counter()
    direct_pairs: list[tuple[int, int]] = []
    early_middle_pairs: list[tuple[int, int]] = []
    middle_final_pairs: list[tuple[int, int]] = []
    direct_available: dict[tuple[int, int], float] = {}
    middle_final_available: dict[tuple[int, int], float] = {}

    for early_row in early_features:
        final_row, direct_status = forward_to_snapshot(
            early_row, final, ids, first_progenitors, snapshots, descendants, id_to_row
        )
        if final_row is not None and direct_status == "main":
            reverse_row, reason = reverse_main_row(
                final_row, early, id_to_row, first_progenitors, snapshots
            )
            if reason is None and reverse_row == early_row:
                direct_pairs.append((early_row, final_row))
                counts["direct_early_final_forward_reverse_concordant"] += 1
                target_y = target_oxygen_for_row(arrays, final_row)
                if target_y is not None:
                    direct_available[(early_row, final_row)] = target_y
                    counts["direct_early_final_available"] += 1
            else:
                counts["direct_early_final_reverse_mismatch"] += 1
        else:
            counts[f"direct_early_final_{direct_status}"] += 1

        middle_row, middle_status = forward_to_snapshot(
            early_row, middle, ids, first_progenitors, snapshots, descendants, id_to_row
        )
        if middle_row is not None and middle_status == "main":
            reverse_row, reason = reverse_main_row(
                middle_row, early, id_to_row, first_progenitors, snapshots
            )
            if reason is None and reverse_row == early_row and middle_row in middle_features:
                early_middle_pairs.append((early_row, middle_row))
                counts["early_middle_forward_reverse_concordant_and_predictable"] += 1
            else:
                counts["early_middle_reverse_or_predictor_mismatch"] += 1
        else:
            counts[f"early_middle_{middle_status}"] += 1

    for middle_row in middle_features:
        final_row, status = forward_to_snapshot(
            middle_row, final, ids, first_progenitors, snapshots, descendants, id_to_row
        )
        if final_row is None or status != "main":
            counts[f"middle_final_{status}"] += 1
            continue
        reverse_row, reason = reverse_main_row(
            final_row, middle, id_to_row, first_progenitors, snapshots
        )
        if reason is not None or reverse_row != middle_row:
            counts["middle_final_reverse_mismatch"] += 1
            continue
        middle_final_pairs.append((middle_row, final_row))
        target_y = target_oxygen_for_row(arrays, final_row)
        if target_y is not None:
            middle_final_available[(middle_row, final_row)] = target_y

    direct_unique = pair_is_one_to_one(direct_pairs)
    early_middle_unique = pair_is_one_to_one(early_middle_pairs)
    middle_final_unique = pair_is_one_to_one(middle_final_pairs)
    counts["direct_pair_duplicate_or_nonunique"] = len(direct_pairs) - len(direct_unique)
    counts["early_middle_pair_duplicate_or_nonunique"] = len(early_middle_pairs) - len(early_middle_unique)
    counts["middle_final_pair_duplicate_or_nonunique"] = len(middle_final_pairs) - len(middle_final_unique)

    direct_by_early = {source: target for source, target in direct_unique}
    middle_final_by_middle = {source: target for source, target in middle_final_unique}
    common_rows = []
    for early_row, middle_row in early_middle_unique:
        if early_row not in direct_by_early:
            counts["common_missing_unique_direct_pair"] += 1
            continue
        final_direct = direct_by_early[early_row]
        final_via_middle = middle_final_by_middle.get(middle_row)
        if final_via_middle is None:
            counts["common_missing_unique_middle_final_pair"] += 1
            continue
        if final_direct != final_via_middle:
            counts["common_direct_triplet_final_row_mismatch"] += 1
            continue
        direct_key = (early_row, final_direct)
        middle_final_key = (middle_row, final_via_middle)
        if direct_key not in direct_available or middle_final_key not in middle_final_available:
            counts["common_final_label_unavailable"] += 1
            continue
        # Both endpoints were selected by P-0043 feature rules, and every
        # forward link has matching FirstProgenitorID on the target row.
        common_rows.append({
            "early_row": int(early_row),
            "middle_row": int(middle_row),
            "final_row": int(final_direct),
            "early_features": early_features[early_row],
            "middle_features": middle_features[middle_row],
            "middle_oxygen": float(middle_features[middle_row][2]),
            "final_oxygen": float(direct_available[direct_key]),
        })

    # Shared sample invariant: all arms receive exactly these lineage rows and
    # one untouched native final label. The prediction code never filters rows.
    if len({(r["early_row"], r["middle_row"], r["final_row"]) for r in common_rows}) != len(common_rows):
        raise ValueError("duplicate common triplet identity survived uniqueness filters")
    counts["complete_common_triplets"] = len(common_rows)
    counts["complete_triplet_lineage_mismatches"] = 0
    all_early = len(early_features)
    all_middle = len(middle_features)
    if common_rows:
        x_early = np.asarray([row["early_features"] for row in common_rows], dtype=float)
        x_middle = np.asarray([row["middle_features"] for row in common_rows], dtype=float)
        y_middle = np.asarray([row["middle_oxygen"] for row in common_rows], dtype=float)
        y_final = np.asarray([row["final_oxygen"] for row in common_rows], dtype=float)
        lineage_rows = np.asarray([
            (row["early_row"], row["middle_row"], row["final_row"]) for row in common_rows
        ], dtype=np.int64)
    else:
        x_early = np.empty((0, 4), dtype=float)
        x_middle = np.empty((0, 4), dtype=float)
        y_middle = np.empty(0, dtype=float)
        y_final = np.empty(0, dtype=float)
        lineage_rows = np.empty((0, 3), dtype=np.int64)

    return {
        "family": family,
        "box": int(box),
        "role": role,
        "source_sha256": source_sha256,
        "x_early": x_early,
        "x_middle": x_middle,
        "y_middle": y_middle,
        "y_final": y_final,
        "lineage_rows": lineage_rows,
        "prospective_counts": {
            "early_snapshot_native_rows": int(len(raw_early_rows)),
            "middle_snapshot_native_rows": int(len(raw_middle_rows)),
            "final_snapshot_native_rows": int(len(raw_final_rows)),
            "early_p0043_eligible": int(all_early),
            "middle_p0043_eligible": int(all_middle),
            "direct_early_final_main_pairs": int(len(direct_pairs)),
            "direct_early_final_unique_pairs": int(len(direct_unique)),
            "direct_early_final_available_labels": int(len(direct_available)),
            "early_middle_predictable_main_pairs": int(len(early_middle_pairs)),
            "early_middle_unique_predictable_pairs": int(len(early_middle_unique)),
            "middle_final_main_pairs": int(len(middle_final_pairs)),
            "middle_final_unique_pairs": int(len(middle_final_unique)),
            "middle_final_available_labels": int(len(middle_final_available)),
            "complete_common_triplets": int(len(common_rows)),
            "final_available_fraction_among_direct_unique_pairs": (
                float(len(direct_available) / len(direct_unique)) if direct_unique else None
            ),
            "complete_triplet_fraction_among_early_eligible": (
                float(len(common_rows) / all_early) if all_early else None
            ),
            "p0043_availability_accounting": availability_counts,
            "path_and_duplicate_exclusions": {key: int(value) for key, value in counts.items()},
            "complete_triplet_lineage_mismatches": 0,
        },
    }


def equal_box_weighted_median(values_by_box: list[np.ndarray]) -> float:
    if len(values_by_box) != 3:
        raise ValueError("common TNG timescales require exactly three boxes")
    values = []
    weights = []
    for values_in_box in values_by_box:
        values_in_box = np.asarray(values_in_box, dtype=float)
        if values_in_box.ndim != 1 or values_in_box.size == 0 or np.any(~np.isfinite(values_in_box)):
            raise ValueError("each TNG box must contribute finite positive source timescales")
        if np.any(values_in_box <= 0.0):
            raise ValueError("source depletion times must be positive")
        values.append(values_in_box)
        weights.append(np.full(values_in_box.size, 1.0 / (3.0 * values_in_box.size)))
    return float(P0043.DISTRIBUTION.weighted_left_inverse_quantile(
        np.concatenate(values), np.concatenate(weights), 0.5
    ))


def fit_tng_endpoints(training_items: list[dict[str, Any]]) -> tuple[dict[str, Any], dict[str, float]]:
    if tuple(int(item["box"]) for item in training_items) != TNG_TRAIN_BOXES:
        raise ValueError("TNG endpoint training boxes must remain CV0-2 in order")
    if any(len(item["y_final"]) < MIN_COMPLETE_PER_BOX for item in training_items):
        raise ValueError("TNG common-triplet training support is below the frozen per-box minimum")
    early = np.concatenate([item["x_early"] for item in training_items], axis=0)
    middle = np.concatenate([item["x_middle"] for item in training_items], axis=0)
    y_middle = np.concatenate([item["y_middle"] for item in training_items])
    y_final = np.concatenate([item["y_final"] for item in training_items])
    fits = {
        "direct_early_final": CAMELS.fit_predictor(early, y_final, (0, 1)),
        "early_middle": CAMELS.fit_predictor(early, y_middle, (0, 1)),
        "middle_final": CAMELS.fit_predictor(middle, y_final, (0, 1)),
    }
    early_tdep = [P0058.depletion_times_from_features(item["x_early"]) for item in training_items]
    middle_tdep = [P0058.depletion_times_from_features(item["x_middle"]) for item in training_items]
    common = {
        "early_to_middle_and_direct_early_to_final_gyr": equal_box_weighted_median(early_tdep),
        "middle_to_final_gyr": equal_box_weighted_median(middle_tdep),
    }
    return fits, common


def elapsed_calendar() -> dict[str, float]:
    lookback = {
        name: (0.0 if scale == 1.0 else P0058.lookback_to_today_gyr(scale))
        for name, scale in SCALE_FACTOR.items()
    }
    return {
        "early_to_middle_gyr": float(lookback["early"] - lookback["middle"]),
        "middle_to_final_gyr": float(lookback["middle"] - lookback["final"]),
        "early_to_final_gyr": float(lookback["early"] - lookback["final"]),
        "lookback_at_scale_factor_gyr": lookback,
        "scale_factors": dict(SCALE_FACTOR),
    }


def predictor_locations(
    item: dict[str, Any],
    fits: dict[str, Any],
    common_tdep: dict[str, float],
    calendar: dict[str, float],
) -> dict[str, np.ndarray]:
    x_early = np.asarray(item["x_early"], dtype=float)
    x_middle = np.asarray(item["x_middle"], dtype=float)
    y_middle_actual = np.asarray(item["y_middle"], dtype=float)
    if x_early.shape != x_middle.shape or x_early.ndim != 2 or x_early.shape[1] != 4:
        raise ValueError("common-triplet early and middle predictor rows are not aligned")
    if y_middle_actual.shape != (len(x_early),) or np.asarray(item["y_final"]).shape != (len(x_early),):
        raise ValueError("midpoint and final oxygen values do not align with common lineages")

    direct_endpoint = P0058.predict_ols(x_early, fits["direct_early_final"], (0, 1))
    direct = P0058.relaxation_mix(
        x_early[:, 2], direct_endpoint, calendar["early_to_final_gyr"],
        common_tdep["early_to_middle_and_direct_early_to_final_gyr"],
    )
    predicted_middle_endpoint = P0058.predict_ols(x_early, fits["early_middle"], (0, 1))
    predicted_middle = P0058.relaxation_mix(
        x_early[:, 2], predicted_middle_endpoint, calendar["early_to_middle_gyr"],
        common_tdep["early_to_middle_and_direct_early_to_final_gyr"],
    )

    # No-update control carries predicted midpoint O/H and the original early
    # mass/SFR into the frozen middle-to-final OLS and relaxation step.
    endpoint_no_update = P0058.predict_ols(x_early, fits["middle_final"], (0, 1))
    no_update = P0058.relaxation_mix(
        predicted_middle, endpoint_no_update, calendar["middle_to_final_gyr"],
        common_tdep["middle_to_final_gyr"],
    )
    midpoint_oxygen_only = P0058.relaxation_mix(
        y_middle_actual, endpoint_no_update, calendar["middle_to_final_gyr"],
        common_tdep["middle_to_final_gyr"],
    )
    endpoint_actual_midpoint_ms = P0058.predict_ols(x_middle, fits["middle_final"], (0, 1))
    midpoint_mass_sfr_only = P0058.relaxation_mix(
        predicted_middle, endpoint_actual_midpoint_ms, calendar["middle_to_final_gyr"],
        common_tdep["middle_to_final_gyr"],
    )
    midpoint_both = P0058.relaxation_mix(
        y_middle_actual, endpoint_actual_midpoint_ms, calendar["middle_to_final_gyr"],
        common_tdep["middle_to_final_gyr"],
    )
    output = {
        "direct_early_to_final": direct,
        "two_stage_no_midpoint_update": no_update,
        "midpoint_oxygen_only": midpoint_oxygen_only,
        "midpoint_mass_sfr_only": midpoint_mass_sfr_only,
        "midpoint_oxygen_and_mass_sfr": midpoint_both,
    }
    if any(values.shape != (len(item["y_final"]),) or np.any(~np.isfinite(values))
           for values in output.values()):
        raise ValueError("forecast arms do not have one finite prediction per shared lineage")
    return output


def fit_residual_calibrations(
    calibration_items: list[dict[str, Any]],
    fits: dict[str, Any],
    common_tdep: dict[str, float],
    calendar: dict[str, float],
) -> dict[str, tuple[float, float]]:
    residuals: dict[str, list[np.ndarray]] = {name: [] for name in ARM_NAMES}
    for item in calibration_items:
        locations = predictor_locations(item, fits, common_tdep, calendar)
        actual = np.asarray(item["y_final"], dtype=float)
        for name in ARM_NAMES:
            residuals[name].append(actual - locations[name])
    return {name: P0043.fit_t_model(residuals[name]) for name in ARM_NAMES}


def support_report(
    training_items: list[dict[str, Any]],
    calibration_items: list[dict[str, Any]],
    evaluation_items: list[dict[str, Any]],
) -> dict[str, Any]:
    passed = True
    groups = {"training": training_items, "calibration": calibration_items, "evaluation": evaluation_items}
    expected_boxes = {"training": TNG_TRAIN_BOXES, "calibration": ASTRID_CAL_BOXES,
                      "evaluation": ASTRID_EVAL_BOXES}
    report = {}
    for role, items in groups.items():
        rows = []
        if tuple(int(item["box"]) for item in items) != expected_boxes[role]:
            passed = False
        for item in items:
            n = len(item["y_final"])
            shapes_ok = (
                item["x_early"].shape == (n, 4)
                and item["x_middle"].shape == (n, 4)
                and item["y_middle"].shape == (n,)
                and item["lineage_rows"].shape == (n, 3)
                and np.isfinite(item["y_final"]).all()
                and np.isfinite(item["y_middle"]).all()
            )
            identities_ok = len({tuple(row) for row in item["lineage_rows"].tolist()}) == n
            mismatches = int(item["prospective_counts"]["complete_triplet_lineage_mismatches"])
            valid = n >= MIN_COMPLETE_PER_BOX and shapes_ok and identities_ok and mismatches == 0
            passed = passed and valid
            rows.append({
                "cv": int(item["box"]),
                "complete_lineages": int(n),
                "minimum_complete_lineages": MIN_COMPLETE_PER_BOX,
                "aligned_prediction_and_label_shapes": bool(shapes_ok),
                "unique_early_middle_final_identity": bool(identities_ok),
                "lineage_mismatches_on_shared_rows": mismatches,
                "passed": bool(valid),
                "prospective_counts": item["prospective_counts"],
            })
        report[role] = rows
    return {"passed": bool(passed), "roles": report}


def gain_summary(per_box: list[dict[str, Any]], candidate: str, reference: str) -> dict[str, Any]:
    gains = [
        float(row["scores"][reference]["conditional_density_loss_nats_per_available_label"]
              - row["scores"][candidate]["conditional_density_loss_nats_per_available_label"])
        for row in per_box
    ]
    signs = ["positive" if value > 0 else "negative" if value < 0 else "tie" for value in gains]
    wins = int(sum(value > 0.0 for value in gains))
    mean = float(np.mean(gains)) if gains else float("nan")
    return {
        "candidate": candidate,
        "reference": reference,
        "per_box_gain_nats_per_available_label": gains,
        "per_box_signs": signs,
        "equal_box_mean_gain_nats_per_available_label": mean,
        "box_wins": wins,
        "minimum_gain_nats_per_available_label": MIN_GAIN_NATS,
        "minimum_winning_boxes": 2,
        "passed": bool(mean >= MIN_GAIN_NATS and wins >= 2),
    }


def score_triplet(
    training_items: list[dict[str, Any]],
    calibration_items: list[dict[str, Any]],
    evaluation_items: list[dict[str, Any]],
) -> dict[str, Any]:
    support = support_report(training_items, calibration_items, evaluation_items)
    if not support["passed"]:
        return {"status": "blocked_support", "support": support, "scores_computed": False}
    try:
        fits, common_tdep = fit_tng_endpoints(training_items)
    except Exception as error:
        return {"status": "blocked_tng_endpoint_fit", "reason": str(error),
                "support": support, "scores_computed": False}
    calendar = elapsed_calendar()
    try:
        calibrations = fit_residual_calibrations(calibration_items, fits, common_tdep, calendar)
    except Exception as error:
        return {"status": "blocked_calibration", "reason": str(error),
                "support": support, "scores_computed": False}

    per_box = []
    for item in evaluation_items:
        locations = predictor_locations(item, fits, common_tdep, calendar)
        actual = np.asarray(item["y_final"], dtype=float)
        scores = {
            name: P0058.conditional_metrics(actual, locations[name], calibrations[name])
            for name in ARM_NAMES
        }
        per_box.append({
            "cv": int(item["box"]),
            "complete_lineages": int(len(actual)),
            "prospective_counts": item["prospective_counts"],
            "scores": scores,
        })
    metric_names = (
        "conditional_density_loss_nats_per_available_label", "mae_dex", "coverage_80", "width_80_dex"
    )
    equal_box = {
        metric: {arm: float(np.mean([row["scores"][arm][metric] for row in per_box])) for arm in ARM_NAMES}
        for metric in metric_names
    }
    update_gates = {
        arm: gain_summary(per_box, arm, "two_stage_no_midpoint_update") for arm in UPDATE_ARMS
    }
    direct_comparison = gain_summary(per_box, "direct_early_to_final", "two_stage_no_midpoint_update")
    direct_comparison.pop("minimum_gain_nats_per_available_label")
    direct_comparison.pop("minimum_winning_boxes")
    direct_comparison.pop("passed")
    direct_comparison["registered_decision_gate"] = False
    delta_metrics = {}
    for arm in (*UPDATE_ARMS, "direct_early_to_final"):
        delta_metrics[arm] = [
            {
                "cv": int(row["cv"]),
                "conditional_density_loss_gain_nats_per_available_label": float(
                    row["scores"]["two_stage_no_midpoint_update"][
                        "conditional_density_loss_nats_per_available_label"
                    ] - row["scores"][arm]["conditional_density_loss_nats_per_available_label"]
                ),
                "mae_candidate_minus_no_update_dex": float(
                    row["scores"][arm]["mae_dex"]
                    - row["scores"]["two_stage_no_midpoint_update"]["mae_dex"]
                ),
                "coverage_candidate_minus_no_update": float(
                    row["scores"][arm]["coverage_80"]
                    - row["scores"]["two_stage_no_midpoint_update"]["coverage_80"]
                ),
                "width_candidate_minus_no_update_dex": float(
                    row["scores"][arm]["width_80_dex"]
                    - row["scores"]["two_stage_no_midpoint_update"]["width_80_dex"]
                ),
            }
            for row in per_box
        ]
    return {
        "status": "scored",
        "forecast_scored": True,
        "epoch_triplet": {
            "tng_training_snapshots": {"early": 18, "middle": 24, "final": 33},
            "astrid_calibration_evaluation_snapshots": {"early": 60, "middle": 72, "final": 90},
            "scale_factors": dict(SCALE_FACTOR),
            "elapsed_calendar_gyr": calendar,
        },
        "training_endpoint_sample": {
            "common_triplet_rows_by_box": [int(len(item["y_final"])) for item in training_items],
            "endpoint_fit_columns": ["early_or_midpoint_log_stellar_mass", "early_or_midpoint_log_global_sfr"],
            "three_tng_only_ols_fits": ["early_to_final", "early_to_middle", "middle_to_final"],
        },
        "equal_box_tng_common_depletion_times_gyr": common_tdep,
        "calibration_equal_box_student_t5": {
            name: {"location_offset_dex": float(value[0]), "scale_dex": float(value[1])}
            for name, value in calibrations.items()
        },
        "support": support,
        "evaluation_per_box": per_box,
        "equal_box_mean_metrics": equal_box,
        "registered_midpoint_update_gates_vs_two_stage_no_update": update_gates,
        "direct_early_vs_two_stage_no_update_fair_comparison": direct_comparison,
        "per_box_incremental_metrics_vs_two_stage_no_update": delta_metrics,
        "all_arms_share_same_complete_lineage_rows_and_final_labels": True,
        "midpoint_updates_use_actual_middle_state_only": True,
        "final_targets_used_only_for_lineage_availability_and_scoring": True,
        "retrospective_selection_limitation": (
            "Common triplet membership conditions on later simulation states and final-label availability; "
            "the midpoint arm is not a deployable forecast of target availability."
        ),
    }


def load_archive(item: dict[str, Any]) -> dict[str, Any]:
    family = item["family"]
    arrays, digest, _schema = CAMELS.load_checked_tree(
        item["path"], item["sha256"], family, SNAPSHOT_COUNT[family]
    )
    with CAMELS.h5py.File(item["path"], "r") as source:
        descendants = np.asarray(source["DescendantID"][:])
    worldlines = extract_worldlines(
        arrays, descendants, family, int(item["box"]), item["role"], digest
    )
    return worldlines


def run(
    data_dir: Path,
    tng_manifest_path: Path,
    astrid_cal_manifest_path: Path,
    astrid_eval_manifest_path: Path,
) -> dict[str, Any]:
    specs = input_specs(
        data_dir, tng_manifest_path, astrid_cal_manifest_path, astrid_eval_manifest_path
    )
    # This entire pass inspects hashes and schema only. No abundance outcome
    # arrays are read until every input passes the pinned archive preflight.
    checked = preflight_inputs(specs)
    grouped = {"training": [], "calibration": [], "evaluation": []}
    for item in checked:
        grouped[item["role"]].append(load_archive(item))
    for values in grouped.values():
        values.sort(key=lambda item: int(item["box"]))
    result = score_triplet(grouped["training"], grouped["calibration"], grouped["evaluation"])
    return {
        "protocol": "P-0085",
        "status": result["status"],
        "training_boxes": list(TNG_TRAIN_BOXES),
        "calibration_boxes": list(ASTRID_CAL_BOXES),
        "evaluation_boxes": list(ASTRID_EVAL_BOXES),
        "evaluation_overlap_note": "Astrid CV9-11 also appeared in earlier late-departure forecasts.",
        "pinned_inputs_metadata": [
            {"family": item["family"], "cv": int(item["box"]), "role": item["role"],
             "file": item["name"], "sha256": item["sha256"], "schema": item["schema"]}
            for item in checked
        ],
        "result": result,
    }


def synthetic_arrays(
    n_worldlines: int,
    seed: int,
    first_id: int,
    family: str = "IllustrisTNG",
    include_secondary: bool = False,
    invalidate_middle_index: int | None = None,
    invalidate_final_index: int | None = None,
) -> tuple[tuple[np.ndarray, ...], np.ndarray]:
    """Create a three-snapshot tree using only synthetic feature/outcome values."""
    rng = np.random.default_rng(seed)
    n = n_worldlines
    n_extra = 1 if include_secondary else 0
    total = 3 * n + n_extra
    ids = np.arange(first_id, first_id + total, dtype=np.int64)
    snapshots = np.concatenate((
        np.full(n + n_extra, EARLY_SNAPSHOT[family]),
        np.full(n, MIDDLE_SNAPSHOT[family]),
        np.full(n, FINAL_SNAPSHOT[family]),
    )).astype(np.int64)
    early_count = n + n_extra
    mid_start = early_count
    final_start = mid_start + n
    first_progenitors = np.full(total, -1, dtype=np.int64)
    descendants = np.full(total, -1, dtype=np.int64)
    masses = np.ones((total, 6), dtype=float)
    sfr = np.ones(total, dtype=float)
    elements = np.ones((total, 9), dtype=float)

    def set_source(row: int, log_mass: float, log_sfr: float, log_gas_ratio: float, oxygen: float) -> None:
        stellar = 10.0 ** log_mass
        masses[row, 4] = stellar
        masses[row, 0] = stellar * 10.0 ** log_gas_ratio
        sfr[row] = 10.0 ** log_sfr
        elements[row, 0] = 1.0
        elements[row, 4] = 16.0 * 10.0 ** (oxygen - 12.0)

    early_x = []
    middle_x = []
    for index in range(n):
        log_mass = 0.15 + 0.8 * (index / max(1, n - 1)) + rng.normal(0.0, 0.03)
        log_sfr = -0.55 + 0.9 * ((index * 17) % n) / max(1, n - 1) + rng.normal(0.0, 0.03)
        early_oxygen = 8.18 + 0.08 * log_mass + 0.04 * log_sfr + rng.normal(0.0, 0.02)
        mid_mass = log_mass + 0.04 + rng.normal(0.0, 0.015)
        mid_sfr = log_sfr + 0.03 + rng.normal(0.0, 0.02)
        middle_oxygen = early_oxygen + 0.10 + 0.03 * log_mass + rng.normal(0.0, 0.02)
        final_oxygen = middle_oxygen + 0.08 + 0.02 * mid_mass + rng.normal(0.0, 0.02)
        early_row = index
        middle_row = mid_start + index
        final_row = final_start + index
        set_source(early_row, log_mass, log_sfr, -0.25 + 0.15 * np.sin(index), early_oxygen)
        set_source(middle_row, mid_mass, mid_sfr, -0.20 + 0.15 * np.cos(index), middle_oxygen)
        set_source(final_row, mid_mass + 0.05, mid_sfr + 0.02, -0.15, final_oxygen)
        first_progenitors[middle_row] = ids[early_row]
        first_progenitors[final_row] = ids[middle_row]
        descendants[early_row] = ids[middle_row]
        descendants[middle_row] = ids[final_row]
        early_x.append((log_mass, log_sfr, early_oxygen))
        middle_x.append((mid_mass, mid_sfr, middle_oxygen))

    if include_secondary:
        secondary_row = n
        # Its descendant points into the same main branch, but the target's
        # FirstProgenitorID names the primary early row, so this is not main.
        descendants[secondary_row] = ids[mid_start]
        source = early_x[0]
        set_source(secondary_row, source[0] + 0.1, source[1] - 0.1, -0.2, source[2] + 0.03)
    if invalidate_middle_index is not None:
        masses[mid_start + invalidate_middle_index, 0] = 0.0
    if invalidate_final_index is not None:
        sfr[final_start + invalidate_final_index] = 0.0
    arrays = (ids, first_progenitors, snapshots, masses, sfr, elements)
    return arrays, descendants


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    check(TNG_TRAIN_BOXES == (0, 1, 2) and ASTRID_CAL_BOXES == (6, 7, 8)
          and ASTRID_EVAL_BOXES == (9, 10, 11), "frozen role assignments changed")
    check(set(TNG_TRAIN_BOXES).isdisjoint(ASTRID_CAL_BOXES)
          and set(ASTRID_CAL_BOXES).isdisjoint(ASTRID_EVAL_BOXES)
          and set(TNG_TRAIN_BOXES).isdisjoint(ASTRID_EVAL_BOXES),
          "training/calibration/evaluation boxes overlap")
    check(EARLY_SNAPSHOT == {"IllustrisTNG": 18, "Astrid": 60}
          and MIDDLE_SNAPSHOT == {"IllustrisTNG": 24, "Astrid": 72}
          and FINAL_SNAPSHOT == {"IllustrisTNG": 33, "Astrid": 90},
          "P-0085 epoch triplet changed")
    calendar = elapsed_calendar()
    check(calendar["early_to_middle_gyr"] > 0 and calendar["middle_to_final_gyr"] > 0
          and abs(calendar["early_to_middle_gyr"] + calendar["middle_to_final_gyr"]
                  - calendar["early_to_final_gyr"]) < 1e-10,
          "P-0067 elapsed-time calendar is not additive")

    arrays, descendants = synthetic_arrays(8, 85001, 1000, include_secondary=True,
                                           invalidate_middle_index=6, invalidate_final_index=7)
    lineages = extract_worldlines(arrays, descendants, "IllustrisTNG", 0, "synthetic")
    check(lineages["prospective_counts"]["early_p0043_eligible"] == 9,
          "synthetic early P-0043 denominator is wrong")
    check(lineages["prospective_counts"]["complete_common_triplets"] == 6,
          "secondary/missing-midpoint/unavailable-final rows entered the common triplet")
    check(lineages["lineage_rows"].shape == (6, 3)
          and len(set(lineages["lineage_rows"][:, 0].tolist())) == 6,
          "synthetic common triplet identity is duplicated or malformed")
    ids, first_progenitors, _snapshots, _masses, _sfr, _elements = arrays
    check(all(
        int(descendants[early_row]) == int(ids[middle_row])
        and int(descendants[middle_row]) == int(ids[final_row])
        and int(first_progenitors[middle_row]) == int(ids[early_row])
        and int(first_progenitors[final_row]) == int(ids[middle_row])
        for early_row, middle_row, final_row in lineages["lineage_rows"]
    ), "retained synthetic lineages fail forward/reverse path equality")
    check(lineages["prospective_counts"]["path_and_duplicate_exclusions"].get(
        "direct_early_final_secondary", 0) == 1,
        "secondary branch was not identified by first-progenitor concordance")
    broken_arrays, broken_descendants = synthetic_arrays(8, 85002, 2000)
    broken_descendants[0] = broken_arrays[0][8 + 1]
    broken = extract_worldlines(broken_arrays, broken_descendants, "IllustrisTNG", 1, "synthetic")
    check(len(broken["y_final"]) == 7,
          "forward/reverse disagreement did not remove the mismatched synthetic worldline")

    # Full synthetic fit/calibrate/evaluate run, with disjoint box identities.
    training, calibration, evaluation = [], [], []
    for role, boxes, seed_offset, destination in (
        ("training", TNG_TRAIN_BOXES, 100, training),
        ("calibration", ASTRID_CAL_BOXES, 200, calibration),
        ("evaluation", ASTRID_EVAL_BOXES, 300, evaluation),
    ):
        family = "IllustrisTNG" if role == "training" else "Astrid"
        for box in boxes:
            syn_arrays, syn_descendants = synthetic_arrays(
                72, 85000 + seed_offset + box, 100000 * (seed_offset + box), family=family
            )
            destination.append(extract_worldlines(
                syn_arrays, syn_descendants, family, box, role, "synthetic-sha256"
            ))
    report = score_triplet(training, calibration, evaluation)
    check(report["status"] == "scored", "synthetic triplet forecast did not score")
    check(report["support"]["passed"] and len(report["evaluation_per_box"]) == 3,
          "synthetic per-box support failed")
    check(set(report["registered_midpoint_update_gates_vs_two_stage_no_update"]) == set(UPDATE_ARMS),
          "synthetic midpoint update contrasts changed")
    check(report["all_arms_share_same_complete_lineage_rows_and_final_labels"],
          "forecast arms do not use identical common triplet rows")

    fits, common_tdep = fit_tng_endpoints(training)
    calendar = elapsed_calendar()
    first_eval = evaluation[0]
    original_final_labels = first_eval["y_final"].copy()
    original_predictions = predictor_locations(first_eval, fits, common_tdep, calendar)
    shifted_eval = dict(first_eval)
    shifted_eval["y_final"] = first_eval["y_final"] + 100.0
    shifted_predictions = predictor_locations(shifted_eval, fits, common_tdep, calendar)
    check(all(np.array_equal(original_predictions[name], shifted_predictions[name]) for name in ARM_NAMES),
          "held-out final target leaked into forecast covariates or endpoint fits")
    check(np.array_equal(first_eval["y_final"], original_final_labels)
          and np.allclose(shifted_eval["y_final"], original_final_labels + 100.0),
          "prediction perturbation changed the saved actual final label")
    shifted_middle_oxygen = dict(first_eval)
    shifted_middle_oxygen["y_middle"] = first_eval["y_middle"] + 0.6
    oxygen_update_predictions = predictor_locations(shifted_middle_oxygen, fits, common_tdep, calendar)
    check(
        np.array_equal(original_predictions["direct_early_to_final"],
                       oxygen_update_predictions["direct_early_to_final"])
        and np.array_equal(original_predictions["two_stage_no_midpoint_update"],
                           oxygen_update_predictions["two_stage_no_midpoint_update"])
        and not np.array_equal(original_predictions["midpoint_oxygen_only"],
                               oxygen_update_predictions["midpoint_oxygen_only"])
        and not np.array_equal(original_predictions["midpoint_oxygen_and_mass_sfr"],
                               oxygen_update_predictions["midpoint_oxygen_and_mass_sfr"]),
        "actual midpoint oxygen leaked into arms that do not request it or failed to update registered arms",
    )
    shifted_middle_ms = dict(first_eval)
    shifted_middle_ms["x_middle"] = first_eval["x_middle"].copy()
    shifted_middle_ms["x_middle"][:, 0] += 0.4
    ms_update_predictions = predictor_locations(shifted_middle_ms, fits, common_tdep, calendar)
    check(
        np.array_equal(original_predictions["direct_early_to_final"],
                       ms_update_predictions["direct_early_to_final"])
        and np.array_equal(original_predictions["two_stage_no_midpoint_update"],
                           ms_update_predictions["two_stage_no_midpoint_update"])
        and not np.array_equal(original_predictions["midpoint_mass_sfr_only"],
                               ms_update_predictions["midpoint_mass_sfr_only"])
        and not np.array_equal(original_predictions["midpoint_oxygen_and_mass_sfr"],
                               ms_update_predictions["midpoint_oxygen_and_mass_sfr"]),
        "actual midpoint mass/SFR leaked into no-update arms or failed to update registered arms",
    )
    check(all(prediction.shape == first_eval["y_final"].shape for prediction in original_predictions.values()),
          "prediction arm shapes do not match exact common support")
    check(np.isfinite(np.asarray(list(common_tdep.values()))).all()
          and all(value > 0 for value in common_tdep.values()),
          "equal-box synthetic common depletion scales are invalid")

    return {
        "protocol": "P-0085",
        "synthetic_assertions": checks,
        "real_inputs_opened": False,
        "real_outcomes_read": False,
        "real_scores_computed": False,
        "synthetic_scored_lineages_per_evaluation_box": [
            int(len(item["y_final"])) for item in evaluation
        ],
        "elapsed_calendar_gyr": calendar,
        "simulated_fit_calibrate_score_runtime_only_seconds": None,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    parser.add_argument("--score", action="store_true", help="run the frozen real archive analysis")
    parser.add_argument("--data-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--tng-manifest", type=Path, default=TNG_MANIFEST)
    parser.add_argument("--astrid-cal-manifest", type=Path, default=ASTRID_CAL_MANIFEST)
    parser.add_argument("--astrid-eval-manifest", type=Path, default=ASTRID_EVAL_MANIFEST)
    args = parser.parse_args()
    if args.self_test == args.score:
        parser.error("choose exactly one of --self-test or --score")
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else run(
            args.data_dir, args.tng_manifest, args.astrid_cal_manifest, args.astrid_eval_manifest
        )
    except Exception as error:
        result = {"protocol": "P-0085", "status": "blocked_before_score", "reason": str(error),
                  "runtime_seconds": float(time.perf_counter() - started)}
        print(json.dumps(result, indent=2, allow_nan=False))
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
