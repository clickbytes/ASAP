"""P-0115 calibrated density blending on paired synthetic spectral draws."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.special import stdtr
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/camels-midpoint-density-blend-input-hashes.json"
spec = importlib.util.spec_from_file_location("p0115_policy", ROOT / "analysis/camels-selective-midpoint.py")
policy = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = policy
spec.loader.exec_module(policy)
WEIGHTS = np.linspace(0, 1, 11)
DF = 5


def mixture_log_density(log_direct, log_update, weight):
    with np.errstate(divide="ignore"):
        return np.logaddexp(np.log1p(-weight) + log_direct, np.log(weight) + log_update)


def component_tensors(record, fits, common, calendar, direct, always):
    item = record["item"]
    y = np.asarray(item["y_final"])
    update_residual, accepted = policy.residual_tensor(record, fits, common, calendar)
    baseline = policy.P0085.predictor_locations(item, fits, common, calendar)[policy.ARM_DIRECT]
    direct_mean = np.broadcast_to((baseline + direct[0])[:, None, None], accepted.shape)
    update_mean = np.broadcast_to(y[:, None, None], accepted.shape) - update_residual + always[0]
    value = y[:, None, None]
    d = student_t.logpdf(value, DF, loc=direct_mean, scale=direct[1])
    u = student_t.logpdf(value, DF, loc=update_mean, scale=always[1])
    return {"cv": int(item["box"]), "accepted": accepted, "value": value,
            "direct_mean": direct_mean, "update_mean": update_mean, "log_direct": d, "log_update": u}


def calibrate(records, mask_key, cutoff=30):
    inputs = []
    counts = []
    for record in records:
        a = record["accepted"]
        mask = a if mask_key == "accepted" else ~a if mask_key == "rejected" else np.ones_like(a)
        draws = np.sum(mask, axis=(1, 2))
        n = int(np.count_nonzero(draws))
        counts.append({"cv": record["cv"], "lineages": n, "selected_draws": int(mask.sum())})
        unit_weights = np.zeros(len(draws))
        unit_weights[draws > 0] = 1 / (draws[draws > 0] * n)
        inputs.append((record["log_direct"][mask], record["log_update"][mask],
                       np.broadcast_to(unit_weights[:, None, None], mask.shape)[mask]))
    if any(row["lineages"] < cutoff for row in counts):
        return {"support_met": False, "box_counts": counts}
    objective = [float(-np.mean([w @ mixture_log_density(d, u, weight) for d, u, w in inputs]))
                 for weight in WEIGHTS]
    best = int(np.argmin(objective))
    return {"support_met": True, "box_counts": counts, "selected_weight": float(WEIGHTS[best]),
            "calibration_objective": objective}


def quantile(prob, direct_mean, update_mean, direct_scale, update_scale, weight):
    q = student_t.ppf(prob, DF)
    candidate_d = direct_mean + direct_scale * q
    candidate_u = update_mean + update_scale * q
    lo = np.minimum(candidate_d, candidate_u)
    hi = np.maximum(candidate_d, candidate_u)
    for _ in range(32):
        midpoint = (lo + hi) / 2
        cdf = (1 - weight) * stdtr(DF, (midpoint - direct_mean) / direct_scale)
        cdf += weight * stdtr(DF, (midpoint - update_mean) / update_scale)
        lo, hi = np.where(cdf < prob, midpoint, lo), np.where(cdf < prob, hi, midpoint)
    return (lo + hi) / 2


def evaluate(records, weight_specs, direct_scale, update_scale):
    reports = []
    for record in records:
        arm_result = {}
        for arm, weights in weight_specs.items():
            w = np.where(record["accepted"], weights[0], weights[1])
            means = record["direct_mean"], record["update_mean"]
            low, high = (quantile(p, *means, direct_scale, update_scale, w) for p in (.1, .9))
            y = record["value"]
            loss = -mixture_log_density(record["log_direct"], record["log_update"], w)
            inside = (low <= y) & (y <= high)
            arm_result[arm] = {
                family: {"log_loss_nats_per_label": float(np.mean(loss[:, i])),
                         "coverage_80": float(np.mean(inside[:, i])),
                         "width_80_dex": float(np.mean((high - low)[:, i]))}
                for i, family in enumerate(policy.FAMILY_KEYS)
            }
        reports.append({"cv": record["cv"], "lineages": len(record["value"]), "metrics": arm_result})
    return reports


def score(pins):
    grid_path, manifest = policy.GRID_PATH, policy.GRID_MANIFEST
    reference = policy.P0091.check_reference_output(policy.P0085_REFERENCE_PATH)
    grouped = policy.P0091.load_p0085_cohort(policy.INPUT_DIR, reference)
    fits, common = policy.P0085.fit_tng_endpoints(grouped["training"])
    calendar = policy.P0085.elapsed_calendar()
    policy.P0088.verify_grid_pin(grid_path, manifest)
    grid = policy.P0088.read_native_grid(grid_path)
    candidates = policy.P0088.candidate_models(policy.P0088.build_training_fit_grid(grid))
    cal, eva = [policy.simulate_role(grouped[role], grid, candidates) for role in ("calibration", "evaluation")]
    if any(len(record["item"]["y_final"]) < 30 for record in cal + eva):
        return {"protocol": "P-0115", "status": "blocked_by_common_support"}
    direct = policy.direct_calibration(cal, fits, common, calendar)
    always, _ = policy.calibrate_update_arm(cal, fits, common, calendar, False)
    update, _ = policy.calibrate_update_arm(cal, fits, common, calendar, True)
    hard = policy.evaluate_arm_metrics(eva, fits, common, calendar, direct, always, update)
    cal_tensors = [component_tensors(item, fits, common, calendar, direct, always) for item in cal]
    eva_tensors = [component_tensors(item, fits, common, calendar, direct, always) for item in eva]
    weights = {stratum: calibrate(cal_tensors, stratum) for stratum in ("any", "accepted", "rejected")}
    result = {"protocol": "P-0115", "pins": pins, "weight_grid": WEIGHTS.tolist(), "calibration": weights}
    if not all(report["support_met"] for report in weights.values()):
        return {**result, "status": "blocked_by_calibration_strata_support"}
    weight_specs = {"direct": [0, 0], "always": [1, 1], "global": [weights["any"]["selected_weight"]] * 2,
                    "stratified": [weights[key]["selected_weight"] for key in ("accepted", "rejected")]}
    scored = evaluate(eva_tensors, weight_specs, direct[1], always[1])
    by_box = {arm: [float(np.mean([r["log_loss_nats_per_label"] for r in box["metrics"][arm].values()]))
                    for box in scored] for arm in weight_specs}
    means = {arm: float(np.mean(losses)) for arm, losses in by_box.items()}
    for arm, reference_name in (("direct", "direct"), ("always", "always_nine_line")):
        expected = hard["equal_case_then_equal_box_aggregate_scores"][reference_name]
        if abs(means[arm] - expected["conditional_density_loss_nats_per_available_label"]) > 1e-10:
            raise ValueError(f"{arm} density does not match P-0105 implementation")
    hard_loss = hard["equal_case_then_equal_box_aggregate_scores"]["selective_policy"][
        "conditional_density_loss_nats_per_available_label"]
    deltas = {key: means[key] - means["stratified"] for key in ("direct", "global", "always")}
    deltas["hard"] = hard_loss - means["stratified"]
    wins = sum(d > s for d, s in zip(by_box["direct"], by_box["stratified"]))
    return {**result, "status": "scored", "support_retained": [row["retention"] for row in eva],
            "metrics_by_box_and_case_family": scored, "pooled_mean_losses_nats_per_label": means,
            "hard_policy_pooled_density_loss": hard_loss, "stratified_gains_nats_per_label": deltas,
            "boxes_won_vs_direct": wins,
            "registered_gate_passed": deltas["direct"] >= .01 and wins >= 2 and
                                      deltas["global"] > 0 and deltas["hard"] > 0}


def self_test():
    d, u = np.log([.3, .7]), np.log([.8, .2])
    assert np.allclose(mixture_log_density(d, u, 0), d)
    assert np.allclose(mixture_log_density(d, u, 1), u)
    assert np.allclose(np.exp(mixture_log_density(d, u, .4)), [.5, .5])
    assert abs(np.sum(np.exp(mixture_log_density(d, u, .4))) - 1) < 1e-12
    got = quantile(.9, np.array([3.]), np.array([4.]), 1., 2., np.array([0.]))
    assert np.allclose(got, 3 + student_t.ppf(.9, DF), atol=1e-9, rtol=0)
    fake = {"cv": 6, "accepted": np.array([[[True, False]], [[True, True]]]),
            "log_direct": np.full((2, 1, 2), -4.), "log_update": np.full((2, 1, 2), -1.)}
    assert calibrate([fake], "accepted", cutoff=2)["selected_weight"] == 1
    assert not calibrate([fake], "accepted", cutoff=3)["support_met"]
    return 7


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    checks = self_test()
    if not args.score:
        print(f"{checks} synthetic assertions passed")
        return
    start = perf_counter()
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    result = score(pins)
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
