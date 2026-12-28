"""P-0067 lower-redshift O/H extrapolation on earlier CAMELS departures."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / ".git/asap-session-inputs"
MANIFEST = ROOT / "research/camels-astrid-early-hashes.json"
TRAIN = (0, 1, 2)
CAL = (6, 7, 8)
TEST = (24, 25, 26)
EPOCH = {24: (72, 0.650), 18: (60, 0.489), 14: (52, 0.403)}
MODELS = ("lower_persistence", "lower_fixed_time", "lower_scaled_time",
          "matched_time", "matched_persistence")

spec = importlib.util.spec_from_file_location(
    "depletion_relaxation", Path(__file__).with_name("camels-depletion-relaxation.py"))
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)


def context_from_training(training_cases):
    fitted, training_x, _training_y, median_depletion = prior.fit_tng_models(training_cases)
    return fitted["endpoint"], median_depletion, span(training_x)


def span(features):
    features = np.asarray(features, dtype=float)
    return {"minimum": features.min(axis=0).tolist(), "maximum": features.max(axis=0).tolist()}


def relax(features, context, elapsed):
    endpoint = prior.predict_ols(features, context[0], (0, 1))
    return prior.relaxation_mix(features[:, 2], endpoint, elapsed, context[1])


def forecast_locations(x, lower, matched, lower_time, early_time):
    return {
        "lower_persistence": x[:, 2],
        "lower_fixed_time": relax(x, lower, lower_time),
        "lower_scaled_time": relax(x, lower, early_time),
        "matched_time": relax(x, matched, early_time),
        "matched_persistence": x[:, 2],
    }


def selected(case):
    x, valid, _counts, _strata, oxygen = case
    mask = valid.astype(bool)
    return x[mask], oxygen[mask]


def calibration(cal_cases, context, time_gyr):
    persistence_error, relaxation_error = [], []
    for case in cal_cases:
        x, y = selected(case)
        persistence_error.append(y - x[:, 2])
        relaxation_error.append(y - relax(x, context, time_gyr))
    return prior.P0043.fit_t_model(persistence_error), prior.P0043.fit_t_model(relaxation_error)


def cohorts_ok(cases, boxes, phase):
    for case, box in zip(cases, boxes):
        prior.validate_case_alignment(case, f"{phase} CV{box}")
        if int(case[1].sum()) < 30:
            return False
    return True


def evaluate(lower, matched, early):
    lower_time = prior.lookback_to_today_gyr(EPOCH[24][1])
    early_time = prior.lookback_to_today_gyr(EPOCH[early][1])
    low_cal, high_cal, high_test = lower["cal"], matched["cal"], matched["test"]
    support = (cohorts_ok(low_cal, CAL, "low calibration")
               and cohorts_ok(high_cal, CAL, "early calibration")
               and cohorts_ok(high_test, TEST, "early evaluation"))
    result = {
        "scale_factor": EPOCH[early][1], "elapsed_gyr": early_time,
        "reference_low_elapsed_gyr": lower_time,
        "calibration_counts": {str(box): case[2] for box, case in zip(CAL, high_cal)},
        "reference_calibration_counts": {str(box): case[2] for box, case in zip(CAL, low_cal)},
        "evaluation_counts": {str(box): case[2] for box, case in zip(TEST, high_test)},
        "support_met": support,
    }
    if not support:
        return result

    low_model = context_from_training(lower["train"])
    early_model = context_from_training(matched["train"])
    p_low, r_low = calibration(low_cal, low_model, lower_time)
    p_early, r_early = calibration(high_cal, early_model, early_time)
    corrections = dict(zip(MODELS, (p_low, r_low, r_low, r_early, p_early)))
    per_box = []
    for box, case in zip(TEST, high_test):
        x, y = selected(case)
        forecasts = forecast_locations(x, low_model, early_model, lower_time, early_time)
        per_box.append({"cv": box, "source_feature_ranges": span(x),
                        "scores": {name: prior.conditional_metrics(y, forecasts[name], corrections[name])
                                   for name in MODELS}})
    equal_box = {
        name: {key: float(np.mean([row["scores"][name][key] for row in per_box]))
               for key in per_box[0]["scores"][name]}
        for name in MODELS
    }
    elapsed_gates = {
        label: prior.gain_gate(per_box, "lower_scaled_time", label)
        for label in ("lower_persistence", "lower_fixed_time")
    }
    return {
        **result,
        "source_features_min_max_order": ["log_stellar_mass_code", "log_sfr_msun_yr",
                                          "initial_oxygen_proxy", "log_gas_mass_to_stellar"],
        "train_feature_span_reference": low_model[2], "train_feature_span_early": early_model[2],
        "reference_training_common_depletion_gyr": low_model[1],
        "matched_training_common_depletion_gyr": early_model[1],
        "calibrations_location_dex_and_student_t_scale_dex": corrections,
        "per_box": per_box, "equal_box_mean_scores": equal_box,
        "elapsed_scaling_gates": elapsed_gates,
        "elapsed_scaling_pass": all(item["passed"] for item in elapsed_gates.values()),
        "matched_relaxation_gate": prior.gain_gate(per_box, "matched_time", "matched_persistence"),
    }


def load_inputs():
    manifest = json.loads(MANIFEST.read_text())
    tng = json.loads(prior.TNG_MANIFEST.read_text())
    specs = [("train", i, f"camels-tng-cv{i}-tree.hdf5", tng) for i in TRAIN] + [
        (role, i, f"camels-astrid-cv{i}-tree.hdf5", manifest)
        for role, boxes in (("cal", CAL), ("test", TEST)) for i in boxes
    ]
    metadata = {}
    for role, _i, name, pins in specs:
        path = DATA / name
        if prior.sha256_file(path) != pins[name]:
            raise ValueError(f"{name}: digest mismatch")
        family = "IllustrisTNG" if role == "train" else "Astrid"
        metadata[name] = prior.inspect_schema(path, family, 34 if role == "train" else 91)
    cases = {epoch: {role: [] for role in ("train", "cal", "test")} for epoch in EPOCH}
    for role, _i, name, pins in specs:
        family = "IllustrisTNG" if role == "train" else "Astrid"
        count = 34 if role == "train" else 91
        path = DATA / name
        arrays, _digest, _schema = prior.CAMELS.load_checked_tree(path, pins[name], family, count)
        with prior.CAMELS.h5py.File(path) as file:
            descendant_ids = file["DescendantID"][:]
        for epoch, (astrid, _scale) in EPOCH.items():
            if role == "test" and epoch == 24:
                continue
            departure = epoch if role == "train" else astrid
            data = prior.AVAILABILITY.prepare(arrays, descendant_ids, departure,
                                              target_snapshot=count - 1, include_oxygen=True)
            cases[epoch][role].append(data)
        del arrays, descendant_ids
    return cases, {name: {"sha256": pins[name], "schema": metadata[name]} for _, _, name, pins in specs}


def self_test():
    x = np.array([[0, -0.5, 8.7, 0.3], [0.2, 0.2, 8.9, 0.4]])
    coeff = (np.array([9.2, 0.5, 0.1]), np.zeros(2), np.ones(2), 3)
    low = (coeff, 20, {})
    early = (coeff, 3, {})
    tl = prior.lookback_to_today_gyr(EPOCH[24][1])
    th = prior.lookback_to_today_gyr(EPOCH[14][1])
    assert th > tl
    at_reference = forecast_locations(x, low, early, tl, tl)
    np.testing.assert_array_equal(at_reference["lower_fixed_time"], at_reference["lower_scaled_time"])
    earlier = forecast_locations(x, low, early, tl, th)
    assert np.all(earlier["lower_scaled_time"] > earlier["lower_fixed_time"])
    assert np.all(earlier["matched_time"] > earlier["lower_scaled_time"])
    np.testing.assert_array_equal(earlier["lower_persistence"], x[:, 2])
    sample = (x, np.array([1., 0.]), {}, [], np.array([8.9, np.nan]))
    prior.validate_case_alignment(sample, "synthetic")
    assert len(selected(sample)[0]) == 1
    assert not cohorts_ok([sample], [0], "synthetic")
    assert not (set(TRAIN) & set(CAL) or set(CAL) & set(TEST) or set(TRAIN) & set(TEST))
    print("P-0067: eight synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "camels-early-relaxation-report.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        cases, provenance = load_inputs()
        result = {"protocol": "P-0067", "sources": provenance,
                  "train_boxes": TRAIN, "calibration_boxes": CAL, "test_boxes": TEST,
                  "early_departures": {str(e): evaluate(cases[24], cases[e], e) for e in (18, 14)}}
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
