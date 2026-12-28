"""P-0071 residual scale extrapolation for a fixed descendant oxygen model."""
import argparse
import importlib.util
import json
import math
from pathlib import Path

import numpy as np


spec = importlib.util.spec_from_file_location(
    "early_relaxation", Path(__file__).with_name("camels-early-relaxation.py"))
early = importlib.util.module_from_spec(spec)
spec.loader.exec_module(early)
prior = early.prior
TEST = (12, 13, 14)
ASTRID_PINS = early.ROOT / "research/camels-astrid-availability-hashes.json"
SCALES = {82: 0.827, 72: 0.650, 60: 0.489, 52: 0.403}
LOSS = "conditional_density_loss_nats_per_available_label"


def extrapolate(short, reference, short_time, reference_time, target_time):
    slope = max(0.0, (reference[1] ** 2 - short[1] ** 2) / (reference_time - short_time))
    return (reference[0], math.sqrt(reference[1] ** 2 + slope * (target_time - reference_time))), slope


def load_cases(family, boxes, snapshots, manifest_path):
    manifest = json.loads(manifest_path.read_text())
    prefix, count = ("tng", 34) if family == "IllustrisTNG" else ("astrid", 91)
    all_cases = {step: [] for step in snapshots}
    sources = {}
    for box in boxes:
        name = f"camels-{prefix}-cv{box}-tree.hdf5"
        path, digest = early.DATA / name, manifest[name]
        if prior.sha256_file(path) != digest:
            raise ValueError(f"{name}: digest mismatch")
        metadata = prior.inspect_schema(path, family, count)
        arrays, _, _ = prior.CAMELS.load_checked_tree(path, digest, family, count)
        with prior.CAMELS.h5py.File(path) as file:
            descendant_ids = file["DescendantID"][:]
        for step in snapshots:
            all_cases[step].append(prior.AVAILABILITY.prepare(
                arrays, descendant_ids, step, target_snapshot=count - 1, include_oxygen=True))
        sources[name] = {"sha256": digest, "schema": metadata}
        del arrays, descendant_ids
    return all_cases, sources


def evaluate(train, cal, test):
    for phase, cases, boxes in (("calibration", cal, early.CAL), ("evaluation", test, TEST)):
        if not all(early.cohorts_ok(cohort, boxes, f"{phase} snapshot {step}")
                   for step, cohort in cases.items()):
            raise ValueError(f"{phase} ancestry or label support gate failed")
    context = early.context_from_training(train[24])
    times = {step: prior.lookback_to_today_gyr(scale) for step, scale in SCALES.items()}
    corrections = {step: early.calibration(cases, context, times[step])[1]
                   for step, cases in cal.items()}
    results = {}
    for step, cohort in test.items():
        scaled, slope = extrapolate(corrections[82], corrections[72], times[82], times[72], times[step])
        calibrations = {"unchanged": corrections[72], "extrapolated": scaled, "direct": corrections[step]}
        boxes = []
        for box, case in zip(TEST, cohort, strict=True):
            x, y = early.selected(case)
            raw = early.relax(x, context, times[step])
            scores = {name: prior.conditional_metrics(y, raw, parameters)
                      for name, parameters in calibrations.items()}
            if scores["unchanged"]["mae_dex"] != scores["extrapolated"]["mae_dex"]:
                raise ValueError("scale extrapolation changed the point estimate")
            boxes.append({"cv": box, "counts": case[2], "scores": scores})
        mean = {name: {metric: float(np.mean([row["scores"][name][metric] for row in boxes]))
                       for metric in boxes[0]["scores"][name]} for name in calibrations}
        gain = prior.gain_gate(boxes, "extrapolated", "unchanged")
        improvement = abs(mean["unchanged"]["coverage_80"] - 0.8) - abs(mean["extrapolated"]["coverage_80"] - 0.8)
        results[step] = {
            "elapsed_gyr": times[step], "scale_slope_dex2_per_gyr": slope,
            "offset_and_scale_dex": calibrations,
            "calibration_counts": {snapshot: dict(zip(early.CAL, [case[2] for case in cases]))
                                   for snapshot, cases in cal.items()},
            "evaluation": boxes, "equal_box_scores": mean, "density_gate": gain,
            "coverage_error_reduction": improvement, "useful": gain["passed"] and improvement >= 0.05,
            "coverage_adequate": {name: all(abs(row["scores"][name]["coverage_80"] - 0.8) <= 0.10
                                            for row in boxes) for name in calibrations},
        }
    return {"calibration_offsets_and_scales_dex": corrections, "elapsed_gyr": times,
            "fixed_common_depletion_gyr": context[1], "early_departures": results}


def self_test():
    assert extrapolate((8, 1), (2, 2), 3, 6, 11) == ((2, 3), 1)
    assert extrapolate((8, 2), (2, 1), 3, 6, 11) == ((2, 1), 0)
    assert extrapolate((8, 1), (2, 2), 3, 6, 6) == ((2, 2), 1)
    x, prediction = np.array([4.1, 4.9]), np.array([4., 5.])
    fixed = prior.conditional_metrics(x, prediction, (0.03, 0.2))
    varied = prior.conditional_metrics(x, prediction, (0.03, 0.3))
    assert fixed["mae_dex"] == varied["mae_dex"] and fixed[LOSS] != varied[LOSS]
    assert set(TEST).isdisjoint(early.TEST) and set(TEST).isdisjoint(early.CAL)
    print("P-0071: five synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=early.DATA / "camels-early-uncertainty-report.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        train, tng_sources = load_cases("IllustrisTNG", early.TRAIN, (24,), prior.TNG_MANIFEST)
        cal, cal_sources = load_cases("Astrid", early.CAL, SCALES, ASTRID_PINS)
        test, test_sources = load_cases("Astrid", TEST, (60, 52), ASTRID_PINS)
        result = {"protocol": "P-0071", "sources": tng_sources | cal_sources | test_sources,
                  "train_boxes": early.TRAIN, "calibration_boxes": early.CAL, "test_boxes": TEST,
                  **evaluate(train, cal, test)}
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
