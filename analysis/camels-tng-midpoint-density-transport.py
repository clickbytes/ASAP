"""P-0117 test fixed Astrid forecast-mixture weight on disjoint TNG phases."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/camels-tng-midpoint-density-transport-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
ROLES = {"training": (0, 1, 2), "calibration": (3, 4, 5), "evaluation": (9, 10, 11)}
FIXED_WEIGHT = .4
spec = importlib.util.spec_from_file_location("p0117_blend", ROOT / "analysis/camels-midpoint-density-blend.py")
blend = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = blend
spec.loader.exec_module(blend)
policy = blend.policy


def load_worldlines(pins):
    specs = []
    for role, boxes in ROLES.items():
        for box in boxes:
            name = policy.P0085.file_name("tng", box)
            specs.append({"family": "IllustrisTNG", "box": box, "role": role, "name": name,
                          "path": DATA / name, "sha256": pins["tree_files"][name]})
    checked = policy.P0085.preflight_inputs(specs)
    output = {role: [] for role in ROLES}
    for record in checked:
        output[record["role"]].append(policy.P0085.load_archive(record))
    return output


def metrics(results):
    names = ("direct", "always", "fixed_blend")
    groups = {}
    boxes = []
    for box in results:
        pooled = {name: float(np.mean([m["log_loss_nats_per_label"] for m in box["metrics"][name].values()]))
                  for name in names}
        boxes.append({"cv": box["cv"], "density_losses": pooled,
                      "gain_vs_direct": pooled["direct"] - pooled["fixed_blend"],
                      "gain_vs_always": pooled["always"] - pooled["fixed_blend"]})
    for name in names:
        groups[name] = {family: {
            metric: float(np.mean([box["metrics"][name][family][metric] for box in results]))
            for metric in ("log_loss_nats_per_label", "coverage_80", "width_80_dex")}
            for family in policy.FAMILY_KEYS}
    gain = {key: float(np.mean([box["gain_vs_" + key] for box in boxes])) for key in ("direct", "always")}
    wins = {key: sum(box["gain_vs_" + key] > 0 for box in boxes) for key in gain}
    return {"by_box": boxes, "equal_box_mean_by_family": groups, "pooled_gain_nats_per_label": gain,
            "wins_across_boxes": wins,
            "registered_gate_passed": bool(all(gain[k] >= .01 and wins[k] >= 2 for k in gain))}


def score(pins):
    items = load_worldlines(pins)
    fits, depletion = policy.P0085.fit_tng_endpoints(items["training"])
    calendar = policy.P0085.elapsed_calendar()
    policy.P0088.verify_grid_pin(policy.GRID_PATH, policy.GRID_MANIFEST)
    grid = policy.P0088.read_native_grid(policy.GRID_PATH)
    candidates = policy.P0088.candidate_models(policy.P0088.build_training_fit_grid(grid))
    cal, eva = [policy.simulate_role(items[role], grid, candidates) for role in ("calibration", "evaluation")]
    retention = {"calibration": [item["retention"] for item in cal], "evaluation": [item["retention"] for item in eva]}
    result = {"protocol": "P-0117", "pins": pins, "fixed_nine_line_mixture_weight": FIXED_WEIGHT,
              "supported_input_roles": ROLES, "common_retention": retention}
    if any(len(item["item"]["y_final"]) < 30 for item in cal + eva):
        return {**result, "status": "blocked_by_common_support"}
    direct_cal = policy.direct_calibration(cal, fits, depletion, calendar)
    pieces = []
    for record in cal:
        residual, accepted = policy.residual_tensor(record, fits, depletion, calendar)
        draws, weights, participating, _ = policy.lineage_weighted_residual_draws(
            residual, accepted, accepted_only=False)
        pieces.append((draws, weights, int(np.sum(participating))))
    always_cal, weights_check = policy.fit_weighted_equal_box_calibration(pieces, ROLES["calibration"])
    evaluation = [blend.component_tensors(record, fits, depletion, calendar, direct_cal, always_cal)
                  for record in eva]
    weights = {"direct": [0., 0.], "always": [1., 1.], "fixed_blend": [FIXED_WEIGHT] * 2}
    scored = blend.evaluate(evaluation, weights, direct_cal[1], always_cal[1])
    return {**result, "status": "scored", "results": metrics(scored), "calibration_weights": weights_check,
            "per_box_by_family": scored, "direct_t5": direct_cal, "update_t5": always_cal}


def self_test():
    assert len(set.union(*(set(volumes) for volumes in ROLES.values()))) == 9
    d, u = np.log([.2, .8]), np.log([.8, .2])
    assert np.allclose(blend.mixture_log_density(d, u, 0), d)
    assert np.allclose(blend.mixture_log_density(d, u, 1), u)
    assert np.allclose(np.exp(blend.mixture_log_density(d, u, FIXED_WEIGHT)), [.44, .56])
    def box(cv, benefit):
        return {"cv": cv, "metrics": {name: {family: {"log_loss_nats_per_label": v,
                 "coverage_80": .8, "width_80_dex": .2} for family in policy.FAMILY_KEYS}
                 for name, v in (("direct", .2), ("always", .3), ("fixed_blend", .2 - benefit))}}
    assert metrics([box(9, .02), box(10, .02), box(11, .0)])["registered_gate_passed"]
    assert not metrics([box(9, .04), box(10, .0), box(11, .0)])["registered_gate_passed"]
    return 6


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
    for name, sha in pins["code_and_manifest_inputs"].items():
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
