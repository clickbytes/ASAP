"""P-0043 predictive probability for a marked future composition value."""

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.special import logit
from scipy.stats import t as student_t


ROOT = Path(__file__).resolve().parents[1]


def load_neighbor(filename):
    source = Path(__file__).with_name(filename)
    spec = importlib.util.spec_from_file_location(source.stem, source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


TRANSFER = load_neighbor("camels-astrid-availability.py")
DISTRIBUTION = load_neighbor("camels-descendant-distribution.py")
CAMELS = TRANSFER.CAMELS
TRAIN = TRANSFER.TNG_TRAINING
CALIBRATION = TRANSFER.ASTRID_CALIBRATION
TEST = (15, 16, 17)
EVENT_COLUMNS = TRANSFER.MODEL_COLUMNS["mass_sfr_gas"]
OXYGEN_COLUMNS = CAMELS.MODELS["mass_sfr_oxygen"]
DF = 5


def fit_t_model(residuals_by_box):
    residuals = np.concatenate(residuals_by_box)
    weights = np.concatenate([np.full(len(part), 1.0 / len(part)) for part in residuals_by_box])
    quantile = DISTRIBUTION.weighted_left_inverse_quantile
    center = quantile(residuals, weights, 0.5)
    mad = quantile(np.abs(residuals - center), weights, 0.5)
    scale = mad / student_t.ppf(0.75, DF)
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("Frozen t calibration has zero or invalid scale")
    return float(center), float(scale)


def oxygen_locations(x, fitted):
    return {"persistence": x[:, 2], "joint": TRANSFER.model_logits(x, fitted[:3], OXYGEN_COLUMNS)}


def scoring(labels_raw, oxygen, event_logits, oxygen_locations_by_model, calibrations):
    available = labels_raw.astype(bool)
    labels = labels_raw.astype(float)
    if not np.array_equal(np.isfinite(oxygen), available):
        raise ValueError("Availability labels and conditional values do not align")
    events = {name: np.logaddexp(0, values) - labels * values for name, values in event_logits.items()}
    conditional = {}
    coverage = {}
    for model, locations in oxygen_locations_by_model.items():
        offset, scale = calibrations[model]
        center = locations[available] + offset
        y = oxygen[available]
        conditional[model] = -student_t.logpdf(y, DF, loc=center, scale=scale)
        half = student_t.ppf(0.9, DF) * scale
        coverage[model] = {
            "width_80_dex": float(2 * half),
            "coverage_80": float(np.mean((y >= center - half) & (y <= center + half))),
            "mae_dex": float(np.mean(np.abs(y - center))),
        }
    mean_event = {name: float(values.mean()) for name, values in events.items()}
    mean_conditional = {name: float(values.mean()) for name, values in conditional.items()}
    total = {}
    for event_name, event in events.items():
        for val_name, values in conditional.items():
            record = event.copy()
            record[available] += values
            direct = float(np.mean(record))
            assert abs(direct - (mean_event[event_name] + available.mean() * mean_conditional[val_name])) < 1e-12
            total[f"{event_name}:{val_name}"] = direct
    return {"event_loss_nats": mean_event, "conditional_loss_nats_per_available_label": mean_conditional,
            "combined_loss_nats_per_eligible_source": total, "conditional_intervals": coverage}


def validate_case(case):
    _, labels, counts, _, _ = case
    return (
        len(labels) >= 30 and sum(labels) >= 30 and len(np.unique(labels)) == 2
        and not counts["main_forward_only"] and not counts["main_reverse_only"]
        and not counts["reverse_duplicate_sources"]
    )


def evaluate(cases, tng_conditional):
    train_cases = [cases[box] for box in TRAIN]
    available_training = np.concatenate([case[1] for case in tng_conditional])
    known_training = np.concatenate([case[0] for case in tng_conditional])
    event_x = np.concatenate([case[0] for case in train_cases])
    event_y = np.concatenate([case[1] for case in train_cases])
    if not all(validate_case(cases[box]) for box in (*CALIBRATION, *TEST)):
        return {"support_met": False, "counts": {str(box): cases[box][2] for box in (*CALIBRATION, *TEST)}}
    fit_event = TRANSFER.AVAILABILITY.logistic(event_x[:, EVENT_COLUMNS], event_y)
    try:
        fit_val = CAMELS.fit_predictor(known_training, available_training, OXYGEN_COLUMNS)
    except CAMELS.RankError as error:
        return {"support_met": False, "reason": str(error), "training_rank": error.rank,
                "training_design_columns": error.columns,
                "counts": {str(box): cases[box][2] for box in (*CALIBRATION, *TEST)}}
    observational = [cases[box] for box in CALIBRATION]
    # The common logits helper can use the original OLS scale because a rank-deficient feature is blocked.
    event_offset, prevalence, _ = TRANSFER.calibrate_intercept(
        [TRANSFER.model_logits(case[0], fit_event, EVENT_COLUMNS) for case in observational],
        [case[1] for case in observational],
    )
    residuals = {"persistence": [], "joint": []}
    for x, label, _, _, oxygen in observational:
        valid = label.astype(bool)
        for name, location in oxygen_locations(x[valid], fit_val).items():
            residuals[name].append(oxygen[valid] - location)
    try:
        calibrations = {name: fit_t_model(residual) for name, residual in residuals.items()}
    except ValueError as error:
        return {"support_met": False, "reason": str(error),
                "counts": {str(box): cases[box][2] for box in (*CALIBRATION, *TEST)}}
    reports = {}
    for box in TEST:
        x, label, counts, _, oxygen = cases[box]
        event_logits = {"marginal": np.full(len(label), logit(prevalence)),
                        "gas": TRANSFER.model_logits(x, fit_event, EVENT_COLUMNS) + event_offset}
        reports[str(box)] = {"counts": counts, **scoring(label, oxygen, event_logits, oxygen_locations(x, fit_val), calibrations)}

    gains = {
        "event": [row["event_loss_nats"]["marginal"] - row["event_loss_nats"]["gas"] for row in reports.values()],
        "conditional": [
            row["conditional_loss_nats_per_available_label"]["persistence"]
            - row["conditional_loss_nats_per_available_label"]["joint"] for row in reports.values()
        ],
    }

    def gate(values):
        mean = float(np.mean(values))
        wins = sum(value > 0 for value in values)
        return {"per_box_gain_nats": values, "equal_box_gain_nats": mean, "box_wins": wins,
                "passed": bool(mean >= 0.01 and wins >= 2)}

    return {"support_met": True, "event_intercept_offset": event_offset, "calibration_prevalence": prevalence,
            "conditional_residual_calibrations": {
                name: {"median_dex": location, "scale_dex": scale} for name, (location, scale) in calibrations.items()
            }, "evaluation": reports, "gates": {name: gate(values) for name, values in gains.items()}}


def run(data_dir, fresh_manifest):
    tng_names = {box: f"camels-tng-cv{box}-tree.hdf5" for box in TRAIN}
    astrid_names = {box: f"camels-astrid-cv{box}-tree.hdf5" for box in (*CALIBRATION, *TEST)}
    tng_hashes = CAMELS.read_required_hashes(ROOT / "research/camels-cv-input-hashes.json", list(tng_names.values()))
    astrid_hashes = CAMELS.read_required_hashes(fresh_manifest, list(astrid_names.values()))
    cases = {departure: {} for departure in CAMELS.DEPARTURES}
    conditional = {departure: [] for departure in CAMELS.DEPARTURES}
    schema = []
    for family, names, hashes, n_snapshots in (
        ("IllustrisTNG", tng_names, tng_hashes, 34), ("Astrid", astrid_names, astrid_hashes, 91)
    ):
        for box, name in names.items():
            path = data_dir / name
            arrays, digest, metadata = CAMELS.load_checked_tree(path, hashes[name], family, n_snapshots)
            schema.append(metadata | {"sha256": digest})
            with CAMELS.h5py.File(path) as source:
                if source["DescendantID"].shape != arrays[0].shape:
                    raise ValueError(f"{name} has unexpected DescendantID shape")
                descendants = source["DescendantID"][:]
            for departure in CAMELS.DEPARTURES:
                local_departure = departure if family == "IllustrisTNG" else CAMELS.ASTRID_DEPARTURES[departure]
                cases[departure][box] = TRANSFER.AVAILABILITY.prepare(
                    arrays, descendants, local_departure, target_snapshot=n_snapshots - 1, include_oxygen=True,
                )
                if family == "IllustrisTNG":
                    conditional[departure].append(CAMELS.prepare_horizon(arrays, departure))
    return {"protocol": "P-0043", "student_t_df": DF, "training_boxes": TRAIN, "calibration_boxes": CALIBRATION,
            "test_boxes": TEST, "verified_inputs": schema, "horizons": {
                str(departure): evaluate(cases[departure], conditional[departure]) for departure in CAMELS.DEPARTURES
            }}


def self_test():
    labels = np.array([1.0, 0.0, 1.0, 0.0])
    oxygen = np.array([8.3, np.nan, 8.5, np.nan])
    events = {"marginal": np.zeros(len(labels)), "gas": np.array([2.0, -2.0, 2.0, -2.0])}
    predictions = {"persistence": np.full(len(labels), 8.25), "joint": np.full(len(labels), 8.4)}
    score = scoring(labels, oxygen, events, predictions, {"persistence": (0.0, 0.1), "joint": (0.0, 0.1)})
    assert abs(score["event_loss_nats"]["marginal"] - np.log(2)) < 1e-12
    assert score["event_loss_nats"]["gas"] < score["event_loss_nats"]["marginal"]
    assert score["conditional_loss_nats_per_available_label"]["joint"] < score["conditional_loss_nats_per_available_label"]["persistence"]
    residuals = [np.array([0, 1, 2.0]), np.array([2, 3.0]), np.array([4.0, 5, 6])]
    center, scale = fit_t_model(residuals)
    shifted, same_scale = fit_t_model([part + 4 for part in residuals])
    assert center == 2 and shifted == center + 4 and scale == same_scale
    assert abs(student_t.cdf(np.inf, DF, loc=center, scale=scale) - student_t.cdf(-np.inf, DF, loc=center, scale=scale) - 1) < 1e-12
    rng = np.random.default_rng(43043)
    cases = {}
    training = []
    for box in (*TRAIN, *CALIBRATION, *TEST):
        x = rng.normal(size=(64, 4))
        y = 8.5 + 0.1 * x[:, 0] + 0.2 * x[:, 2] + rng.normal(scale=0.1, size=len(x))
        selected = np.arange(len(x)) < 45
        counts = {"main_forward_only": 0, "main_reverse_only": 0, "reverse_duplicate_sources": 0}
        cases[box] = (x, selected.astype(float), counts, {}, np.where(selected, y, np.nan))
        if box in TRAIN:
            training.append((x[selected], y[selected], {}))
    result = evaluate(cases, training)
    assert result["support_met"] and len(result["evaluation"]) == 3
    return {"synthetic_checks": 6, "combined_score_decomposition_checks": 16, "real_inputs_opened": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=ROOT / ".git/asap-session-inputs")
    parser.add_argument("--manifest", type=Path, default=ROOT / "research/camels-astrid-two-part-hashes.json")
    args = parser.parse_args()
    print(json.dumps(self_test() if args.self_test else run(args.data_dir, args.manifest), indent=2, allow_nan=False))
