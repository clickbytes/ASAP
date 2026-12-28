"""P-0079 empirical residual intervals for noisy CAMELS descendant forecasts."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "observation_noise", Path(__file__).with_name("camels-observation-noise.py"))
noise = importlib.util.module_from_spec(spec)
spec.loader.exec_module(noise)
dist = noise.load_neighbor("descendant_distribution", "camels-descendant-distribution.py")
MANIFEST = ROOT / "research/camels-astrid-relaxation-hashes.json"
OUTPUT = noise.INPUT_DIR / "camels-noisy-empirical-interval-report.json"
EVAL = (18, 19, 20)
T_HALF_WIDTH = float(noise.P0058.student_t.ppf(0.9, noise.P0058.STUDENT_T_DF))
INTERVALS = ("object_mean_student_t", "draw_level_student_t", "empirical")


def residual_draws(items, state, phase, horizon):
    results = []
    for item in items:
        x, labels, counts, _strata, oxygen = item["case"]
        mask = labels.astype(bool)
        actual = oxygen[mask]
        box = item["box"]
        standardized, stream = noise.draw_standardized_noise(len(x), phase, box, horizon)
        errors = noise.measurement_error_draws(standardized, noise.MODERATE_SIGMAS_DEX)
        by_model = {name: [] for name in noise.MODEL_NAMES}
        for repetition in range(noise.REPETITIONS):
            xs, gas, sfr = noise.perturb_predictor_inputs(item, errors[:, repetition, :])
            locations = noise.select_locations(item, xs, gas, sfr, state)
            for name in noise.MODEL_NAMES:
                by_model[name].append(actual - locations[name][mask])
        results.append({"box": box, "seed": stream["seed"],
                        "counts": counts, "residuals": {name: np.asarray(values) for name, values in by_model.items()}})
    return results


def empirical_distribution(box_residuals):
    values = np.concatenate([box.ravel() for box in box_residuals])
    weights = np.concatenate([np.full(box.size, 1 / (len(box_residuals) * box.size)) for box in box_residuals])
    order = np.argsort(values, kind="stable")
    values, weights = values[order], weights[order] / weights.sum()
    cumulative = np.r_[0.0, np.cumsum(weights)]
    moment = np.r_[0.0, np.cumsum(values * weights)]
    # Each sorted pair contributes only for the larger member here.
    half_spread = float(np.sum(weights * (values * cumulative[:-1] - moment[:-1])))
    quantiles = tuple(dist.weighted_left_inverse_quantile(values, weights, p) for p in (0.1, 0.9))
    return values, cumulative, moment, half_spread, quantiles


def empirical_crps(residual, distribution):
    values, cumulative, moment, spread, _ = distribution
    index = np.searchsorted(values, residual, side="left")
    return (2 * (residual * cumulative[index] - moment[index]) +
            moment[-1] - residual * cumulative[-1] - spread)


def student_interval(residuals):
    center, scale = noise.P0043.fit_t_model(residuals)
    return center - T_HALF_WIDTH * scale, center + T_HALF_WIDTH * scale


def mean_by_object(array):
    return float(np.mean(np.mean(array, axis=0)))


def interval_metrics(residual, bounds):
    lower, upper = bounds
    miss_low, miss_high = residual < lower, residual > upper
    length = upper - lower
    penalty = 10 * np.maximum.reduce((lower - residual, residual - upper, np.zeros_like(residual)))
    return {"width_dex": length, "coverage_80": mean_by_object(~(miss_low | miss_high)),
            "lower_exclusion_fraction": mean_by_object(miss_low), "upper_exclusion_fraction": mean_by_object(miss_high),
            "interval_score_dex": length + mean_by_object(penalty)}


def evaluate(cases, horizon):
    support = noise.validate_split_items(cases, evaluation_boxes=EVAL)
    fitted_point_models = noise.fit_training_state(horizon, cases["training"])
    cal = residual_draws(cases["calibration"], fitted_point_models, "calibration", horizon)
    test = residual_draws(cases["evaluation"], fitted_point_models, "evaluation", horizon)
    models = {}
    for name in noise.MODEL_NAMES:
        cal_residuals = [row["residuals"][name] for row in cal]
        empirical = empirical_distribution(cal_residuals)
        bounds = dict(zip(INTERVALS, (
            student_interval([np.mean(row, axis=0) for row in cal_residuals]),
            student_interval([row.ravel() for row in cal_residuals]), empirical[-1]), strict=True))
        scores = []
        for row in test:
            residual = row["residuals"][name]
            scores.append({"box": row["box"], "counts": row["counts"],
                           "empirical_crps_dex": mean_by_object(empirical_crps(residual, empirical)),
                           "interval_scores": {arm: interval_metrics(residual, lim) for arm, lim in bounds.items()}})
        mean = {arm: {metric: float(np.mean([row["interval_scores"][arm][metric] for row in scores]))
                      for metric in scores[0]["interval_scores"][arm]} for arm in INTERVALS}
        models[name] = {"calibration_bounds_dex_relative_to_raw_prediction": bounds,
                        "equal_box_interval_metrics": mean, "per_box": scores,
                        "equal_box_empirical_crps_dex": float(np.mean([row["empirical_crps_dex"] for row in scores]))}
    aperture = models[noise.APERTURE_MODEL]
    means = aperture["equal_box_interval_metrics"]
    before, after = means["object_mean_student_t"], means["empirical"]
    coverage_reduction = abs(before["coverage_80"] - 0.8) - abs(after["coverage_80"] - 0.8)
    interval_change = after["interval_score_dex"] - before["interval_score_dex"]
    by_box = [row["interval_scores"] for row in aperture["per_box"]]
    better_boxes = int(sum(abs(row["empirical"]["coverage_80"] - 0.8) <
                           abs(row["object_mean_student_t"]["coverage_80"] - 0.8) for row in by_box))
    crps_contrasts = {}
    for ref in noise.GATE_REFERENCES:
        gains = [a["empirical_crps_dex"] - b["empirical_crps_dex"]
                 for a, b in zip(models[ref]["per_box"], aperture["per_box"], strict=True)]
        mean_gain, wins = float(np.mean(gains)), int(sum(value > 0 for value in gains))
        crps_contrasts[ref] = {"per_box_gain_dex": gains, "mean_gain_dex": mean_gain,
                              "box_wins": wins, "passed": mean_gain >= 0.005 and wins >= 2}
    return {"support_counts": support, "calibration_seeds": {r["box"]: r["seed"] for r in cal},
            "evaluation_seeds": {r["box"]: r["seed"] for r in test}, "forecast_models": models,
            "aperture_interval_gate": {"absolute_coverage_error_reduction": coverage_reduction,
                                       "interval_score_increase_dex": interval_change, "better_coverage_boxes": better_boxes,
                                       "useful": coverage_reduction >= 0.08 and interval_change <= 0.005 and better_boxes >= 2,
                                       "coverage_adequate": all(0.70 <= row["empirical"]["coverage_80"] <= 0.90
                                                                for row in by_box)},
            "aperture_crps_gate": {"comparisons": crps_contrasts,
                                   "passed": all(item["passed"] for item in crps_contrasts.values())}}


def self_test():
    first, second = np.array([[0, 0], [1, 1]]), np.array([[3, 5, 6], [3, 5, 6]])
    distribution = empirical_distribution((first, second))
    residuals = np.r_[first.ravel(), second.ravel()]
    weights = np.r_[np.full(4, 1 / 8), np.full(6, 1 / 12)]
    for residual in [-1, 0, 1.5, 3, 8]:
        np.testing.assert_allclose(empirical_crps(residual, distribution),
                                   dist.empirical_crps(0., residual, residuals, weights), atol=1e-12)
    np.testing.assert_allclose(distribution[-1], [0, 6])
    score = interval_metrics(np.array([[-1, 0, 1, 2]]), (0, 1))
    assert score == {"width_dex": 1, "coverage_80": 0.5, "lower_exclusion_fraction": 0.25,
                     "upper_exclusion_fraction": 0.25, "interval_score_dex": 6.0}
    assert set(EVAL).isdisjoint(noise.CALIBRATION_BOXES + noise.EVALUATION_BOXES + noise.TNG_BOXES)
    fixture = {
        "training": [noise._synthetic_item(b, "IllustrisTNG", 10 + b, 0) for b in noise.TNG_BOXES],
        "calibration": [noise._synthetic_item(b, "Astrid", 100 + b, 0) for b in noise.CALIBRATION_BOXES],
        "evaluation": [noise._synthetic_item(b, "Astrid", 200 + b, 0.1) for b in EVAL],
    }
    initial = evaluate(fixture, 24)
    fixture["evaluation"] = [noise._synthetic_item(b, "Astrid", 200 + b, 3) for b in EVAL]
    changed = evaluate(fixture, 24)
    for model in noise.MODEL_NAMES:
        primary = initial["forecast_models"][model]
        alternate = changed["forecast_models"][model]
        assert primary["calibration_bounds_dex_relative_to_raw_prediction"] == alternate["calibration_bounds_dex_relative_to_raw_prediction"]
        assert np.isfinite(primary["equal_box_empirical_crps_dex"])
        assert primary["equal_box_empirical_crps_dex"] != alternate["equal_box_empirical_crps_dex"]
    print("P-0079: weighted CRPS, interval endpoints, box split and full synthetic leakage controls pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    self_test()
    if args.score:
        grouped, provenance = noise.load_cases(noise.INPUT_DIR, noise.TNG_MANIFEST, MANIFEST, evaluation_boxes=EVAL)
        result = {"protocol": "P-0079", "input_provenance": provenance,
                  "moderate_measurement_errors_dex": noise.MODERATE_SIGMAS_DEX, "replicates_per_object": noise.REPETITIONS,
                  "horizons": {h: evaluate(cases, h) for h, cases in grouped.items()}}
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
