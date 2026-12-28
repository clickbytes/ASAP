"""P-0075 forecast bias extrapolation from two late CAMELS epochs."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np


spec = importlib.util.spec_from_file_location(
    "early_uncertainty", Path(__file__).with_name("camels-early-uncertainty.py"))
uncertainty = importlib.util.module_from_spec(spec)
spec.loader.exec_module(uncertainty)
early = uncertainty.early
prior = early.prior
TEST = (3, 4, 5)
ASTRID_PINS = early.ROOT / "research/camels-astrid-observation-noise-hashes.json"


def extrapolate_bias(short, reference, short_time, reference_time, target_time):
    slope = (reference[0] - short[0]) / (reference_time - short_time)
    return reference[0] + slope * (target_time - reference_time), slope


def forecast_corrections(short, reference, short_time, reference_time, target_time):
    only_scale, scale_slope = uncertainty.extrapolate(short, reference, short_time, reference_time, target_time)
    bias, bias_slope = extrapolate_bias(short, reference, short_time, reference_time, target_time)
    return {"unchanged": reference, "scale_only": only_scale, "bias_and_scale": (bias, only_scale[1])}, bias_slope, scale_slope


def evaluate(cases, box_ids, context, elapsed, corrections):
    boxes = []
    for box, case in zip(box_ids, cases, strict=True):
        x, y = early.selected(case)
        raw = early.relax(x, context, elapsed)
        scores = {name: {
            **prior.conditional_metrics(y, raw, parameters),
            "absolute_median_signed_error_dex": float(abs(np.median(y - raw - parameters[0]))),
        } for name, parameters in corrections.items()}
        boxes.append({"cv": box, "counts": case[2], "scores": scores})
    means = {name: {metric: float(np.mean([row["scores"][name][metric] for row in boxes]))
                    for metric in boxes[0]["scores"][name]} for name in corrections}
    gain = prior.gain_gate(boxes, "bias_and_scale", "scale_only")
    coverage_gain = abs(means["scale_only"]["coverage_80"] - 0.8) - abs(means["bias_and_scale"]["coverage_80"] - 0.8)
    return {"per_box": boxes, "equal_box_scores": means, "density_gate": gain,
            "coverage_error_reduction": coverage_gain, "useful": gain["passed"] and coverage_gain >= 0.05,
            "coverage_adequate": {name: all(abs(row["scores"][name]["coverage_80"] - 0.8) <= 0.10
                                            for row in boxes) for name in corrections}}


def self_test():
    assert extrapolate_bias((0.2, 1), (0.2, 2), 3, 6, 12) == (0.2, 0)
    assert extrapolate_bias((0.125, 1), (0.5, 2), 3, 6, 12) == (1.25, 0.125)
    assert extrapolate_bias((0.125, 1), (0.5, 2), 3, 6, 6) == (0.5, 0.125)
    corrections, b_slope, s_slope = forecast_corrections((0.125, 1), (0.5, 2), 3, 6, 11)
    assert corrections["bias_and_scale"][1] == corrections["scale_only"][1] == 3 and b_slope > 0 and s_slope > 0
    direct_trial = corrections | {"direct": (0.94, 1.7)}
    assert direct_trial["bias_and_scale"] == corrections["bias_and_scale"]
    assert set(TEST).isdisjoint(early.CAL + early.TRAIN + early.TEST + uncertainty.TEST)
    print("P-0075: six synthetic assertions pass")


def score():
    train, tng_sources = uncertainty.load_cases("IllustrisTNG", early.TRAIN, (24,), prior.TNG_MANIFEST)
    cal, cal_sources = uncertainty.load_cases("Astrid", early.CAL, uncertainty.SCALES, ASTRID_PINS)
    test, test_sources = uncertainty.load_cases("Astrid", TEST, (60, 52), ASTRID_PINS)
    for role, cases, boxes in (("calibration", cal, early.CAL), ("evaluation", test, TEST)):
        if not all(early.cohorts_ok(cohort, boxes, f"{role} snapshot {step}")
                   for step, cohort in cases.items()):
            raise ValueError(f"{role} ancestry or label support gate failed")
    context = early.context_from_training(train[24])
    times = {step: prior.lookback_to_today_gyr(scale) for step, scale in uncertainty.SCALES.items()}
    late = {step: early.calibration(cal[step], context, times[step])[1] for step in (82, 72)}
    results = {}
    for step, cases in test.items():
        corrections, bias_slope, scale_slope = forecast_corrections(
            late[82], late[72], times[82], times[72], times[step])
        corrections["direct"] = early.calibration(cal[step], context, times[step])[1]
        results[step] = {"elapsed_gyr": times[step], "bias_slope_dex_per_gyr": bias_slope,
                         "scale_slope_dex2_per_gyr": scale_slope, "offset_and_scale_dex": corrections,
                         "calibration_counts": {i: {b: case[2] for b, case in zip(early.CAL, group, strict=True)}
                                                for i, group in cal.items()},
                         **evaluate(cases, TEST, context, times[step], corrections)}
    return {"protocol": "P-0075", "sources": tng_sources | cal_sources | test_sources,
            "train_boxes": early.TRAIN, "calibration_boxes": early.CAL, "test_boxes": TEST,
            "fixed_common_depletion_gyr": context[1], "early_departures": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=early.DATA / "camels-early-bias-report.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(score(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
