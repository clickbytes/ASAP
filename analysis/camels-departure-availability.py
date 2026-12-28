"""P-0036 forecast of an observable main descendant from each archived departure."""

import argparse
from collections import Counter
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("camels_forecast", Path(__file__).with_name("camels-descendant-oxygen.py"))
CAMELS = importlib.util.module_from_spec(spec)
spec.loader.exec_module(CAMELS)
TRAINING = (0, 1, 2)
TEST = (12, 13, 14)
STATES = ("main_available", "main_unavailable", "secondary", "unresolved")
MASS_CUTS = (0.1, 10**-0.5, 1.0, np.inf)


def forward(start, ids, first_progenitors, snapshots, descendant_ids, index,
            target_snapshot=CAMELS.TARGET):
    row, secondary = start, False
    skipped = False
    while snapshots[row] < target_snapshot:
        descendant = int(descendant_ids[row])
        if descendant == -1:
            return None, "terminated", skipped
        following = index.get(descendant)
        if following is None:
            return None, "missing_id", skipped
        current_snapshot, next_snapshot = snapshots[row], snapshots[following]
        if next_snapshot <= current_snapshot:
            return None, "nonincreasing_snapshot", skipped
        if next_snapshot > target_snapshot:
            return None, "overshot_target", skipped
        skipped |= bool(next_snapshot > current_snapshot + 1)
        secondary |= bool(first_progenitors[following] != ids[row])
        row = following
    return row, "secondary" if secondary else "main", skipped


def prepare(arrays, descendant_ids, departure, target_snapshot=CAMELS.TARGET, include_oxygen=False):
    ids, progenitors, snapshots, masses, sfr, elements = arrays
    index = {int(identifier): row for row, identifier in enumerate(ids)}
    if len(index) != len(ids):
        raise ValueError("duplicate SubhaloID in archive")
    counts = Counter({state: 0 for state in STATES})
    forward_main = set()
    features, labels = [], []
    oxygen_targets = []
    strata = [Counter({state: 0 for state in STATES}) for _ in range(3)]
    for row in np.flatnonzero(snapshots == departure):
        gas, stellar = masses[row, [0, 4]]
        h, o = elements[row, [0, 4]]
        if stellar < MASS_CUTS[0] or not CAMELS.finite_positive(gas, stellar, sfr[row], h, o):
            counts["ineligible_departures"] += 1
            continue
        target, status, skipped = forward(
            row, ids, progenitors, snapshots, descendant_ids, index, target_snapshot
        )
        counts["with_intermediate_skip"] += int(skipped)
        if target is None:
            counts[status] += 1
            state = "unresolved"
        elif status == "secondary":
            state = "secondary"
        else:
            forward_main.add((int(row), int(target)))
            if CAMELS.finite_positive(sfr[target], *elements[target, [0, 4]]):
                state = "main_available"
            else:
                state = "main_unavailable"
                counts["target_sfr_zero" if sfr[target] == 0 else "target_other_invalid"] += 1
        counts[state] += 1
        group = int(np.searchsorted(MASS_CUTS[1:], stellar, side="right"))
        strata[group][state] += 1
        features.append([
            np.log10(float(stellar)), np.log10(float(sfr[row])),
            CAMELS.oxygen_number_proxy(h, o), np.log10(float(gas) / float(stellar)),
        ])
        labels.append(state == "main_available")
        if include_oxygen:
            oxygen_targets.append(
                CAMELS.oxygen_number_proxy(*elements[target, [0, 4]])
                if state == "main_available" else np.nan
            )

    reverse = set()
    for target in np.flatnonzero(snapshots == target_snapshot):
        source, reason = CAMELS.main_progenitor(target, departure, index, progenitors, snapshots)
        if reason is None:
            gas, stellar = masses[source, [0, 4]]
            if stellar >= MASS_CUTS[0] and CAMELS.finite_positive(gas, stellar, sfr[source], *elements[source, [0, 4]]):
                reverse.add((source, int(target)))
    reverse_source_counts = Counter(source for source, _ in reverse)
    counts["reverse_duplicate_sources"] = sum(count > 1 for count in reverse_source_counts.values())
    counts["main_forward_only"] = len(forward_main - reverse)
    counts["main_reverse_only"] = len(reverse - forward_main)
    counts["eligible"] = len(labels)
    if sum(counts[state] for state in STATES) != len(labels):
        raise ValueError("departure state counts do not close")
    result = np.asarray(features, dtype=float).reshape(-1, 4), np.asarray(labels, dtype=float), dict(counts), strata
    return (*result, np.asarray(oxygen_targets)) if include_oxygen else result


def logistic(x, y):
    center, scale = x.mean(axis=0), x.std(axis=0)
    scale[scale == 0] = 1
    design = np.column_stack((np.ones(len(x)), (x - center) / scale))

    def objective(coefficients):
        logits = design @ coefficients
        shrinkage = coefficients.copy()
        shrinkage[0] = 0
        loss = np.sum(np.logaddexp(0, logits) - y * logits) + 0.5 * (shrinkage @ shrinkage)
        gradient = design.T @ (expit(logits) - y) + shrinkage
        return loss, gradient

    fit = minimize(objective, np.zeros(design.shape[1]), jac=True, method="L-BFGS-B")
    if not fit.success:
        raise ValueError(f"logistic fit did not converge: {fit.message}")
    return fit.x, center, scale


def score(y, logits):
    probability = expit(logits)
    return {
        "log_loss_nats": float(np.mean(np.logaddexp(0, logits) - y * logits)),
        "brier": float(np.mean((probability - y) ** 2)),
        "mean_predicted_fraction": float(np.mean(probability)),
    }


def evaluate(cases):
    training = [cases[box] for box in TRAINING]
    x = np.concatenate([case[0] for case in training])
    y = np.concatenate([case[1] for case in training])
    if len(np.unique(y)) != 2:
        raise ValueError("training requires both availability classes")
    marginal = y.mean()
    coefficients = {"mass_sfr": logistic(x[:, :2], y), "joint": logistic(x, y)}
    rows = []
    for box in TEST:
        x, y, counts, strata = cases[box]
        if not len(y):
            rows.append({"box": box, "counts": counts, "support": False, "scores": None})
            continue
        scores = {"marginal": score(y, np.full(len(y), np.log(marginal / (1 - marginal))))}
        for name, (fit, center, scale) in coefficients.items():
            design = np.column_stack((np.ones(len(x)), (x[:, :len(center)] - center) / scale))
            scores[name] = score(y, design @ fit)
        mass_strata = []
        for group in strata:
            total = sum(group.values())
            mass_strata.append({
                "counts": dict(group),
                "fractions": {state: group[state] / total if total else None for state in STATES},
            })
        rows.append({
            "box": box,
            "counts": counts,
            "support": len(y) >= 30 and len(np.unique(y)) == 2,
            "actual_available_fraction": float(y.mean()),
            "states_by_departure_mass_bin": mass_strata,
            "scores": scores,
        })
    supported = all(row["support"] for row in rows)
    gains = {
        baseline: [
            row["scores"][baseline]["log_loss_nats"] - row["scores"]["joint"]["log_loss_nats"]
            for row in rows if row["scores"] is not None
        ]
        for baseline in ("marginal", "mass_sfr")
    }
    mean = {name: float(np.mean(values)) if len(values) == len(TEST) else None for name, values in gains.items()}
    return {
        "training_counts": {str(box): cases[box][2] for box in TRAINING},
        "test_boxes": rows,
        "joint_gain_nats_by_box": gains,
        "joint_equal_box_gain_nats": mean,
        "primary_gate_passed": bool(supported and mean["marginal"] >= 0.01 and sum(g > 0 for g in gains["marginal"]) >= 2),
    }


def run(data_dir, fresh_manifest):
    names = {box: f"camels-tng-cv{box}-tree.hdf5" for box in (*TRAINING, *TEST)}
    old = CAMELS.read_required_hashes(ROOT / "research" / "camels-cv-input-hashes.json", [names[box] for box in TRAINING])
    fresh = CAMELS.read_required_hashes(fresh_manifest, [names[box] for box in TEST])
    hashes = old | fresh
    cases = {departure: {} for departure in CAMELS.DEPARTURES}
    for box, name in names.items():
        path = data_dir / name
        arrays, _, _ = CAMELS.load_checked_tree(path, hashes[name], "IllustrisTNG", 34)
        with CAMELS.h5py.File(path) as source:
            if source["DescendantID"].shape != arrays[0].shape:
                raise ValueError(f"{name} has unexpected DescendantID shape")
            descendants = source["DescendantID"][:]
        for departure in CAMELS.DEPARTURES:
            cases[departure][box] = prepare(arrays, descendants, departure)
    return {
        "protocol": "P-0036",
        "mass_bins_solar_mass_over_h": [1e9, 10**9.5, 1e10, "unbounded"],
        "source_sha256": hashes,
        "horizons": {str(departure): evaluate(cases[departure]) for departure in CAMELS.DEPARTURES},
    }


def self_test():
    ids = np.array([4, 5, 6, 7, 8, 9, 10])
    descendants = np.array([8, 8, 404, 9, -1, 10, -1])
    parents = np.array([-1, -1, -1, -1, 4, 7, 9])
    snapshots = np.array([29, 29, 29, 29, 33, 31, 33])
    masses = np.ones((len(ids), 6))
    sfr = np.ones(len(ids))
    elements = np.ones((len(ids), 10))
    sfr[-1] = 0
    _, y, counts, _ = prepare((ids, parents, snapshots, masses, sfr, elements), descendants, 29)
    assert y.tolist() == [1, 0, 0, 0]
    assert counts["main_available"] == counts["main_unavailable"] == counts["secondary"] == counts["unresolved"] == 1
    assert counts["with_intermediate_skip"] == 3 and counts["missing_id"] == 1
    assert counts["main_forward_only"] == counts["main_reverse_only"] == 0
    assert counts["target_sfr_zero"] == 1
    x = np.arange(60, dtype=float).reshape(-1, 1)
    labels = (x[:, 0] >= 30).astype(float)
    beta, center, scale = logistic(x, labels)
    logits = beta[0] + beta[1] * (x[:, 0] - center[0]) / scale[0]
    assert score(labels, logits)["log_loss_nats"] < score(labels, np.zeros(len(labels)))["log_loss_nats"]
    return {"synthetic_assertions": 6, "real_inputs_opened": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=ROOT / ".git" / "asap-session-inputs")
    parser.add_argument("--fresh-manifest", type=Path, default=ROOT / "research" / "camels-tng-departure-hashes.json")
    args = parser.parse_args()
    print(json.dumps(self_test() if args.self_test else run(args.data_dir, args.fresh_manifest), indent=2, allow_nan=False))
