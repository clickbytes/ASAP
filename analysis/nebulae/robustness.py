"""Exploratory host-level uncertainty and finite replay checks for optical targeting."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from catalog import DATA
from run import save_json


def load_errors(folder):
    hosts = json.loads((folder / "legacy.json").read_bytes())["hosts"]
    with np.load(folder / "legacy-traces.npz") as archive:
        return {
            host: {
                arm: archive[f"{host}__{arm}_error"][:, 1]
                for arm in ("r_light", "area", "stratified", "shuffled_r")
            }
            for host in sorted(hosts)
        }


def chosen_episode(host, count):
    digest = hashlib.sha256(("ASAP/interval/v1/" + host).encode("ascii")).digest()
    return int.from_bytes(digest[:8], "big") % count


def independent_draws(hosts, arm):
    return np.array([v[arm][chosen_episode(h, len(v[arm]))] for h, v in hosts.items()])


def calibration(development, validation, arm):
    train = np.abs(independent_draws(development, arm))
    train = np.sort(train[np.isfinite(train)])
    rank = math.ceil(0.90 * (len(train) + 1))
    radius = train[rank - 1]
    test = np.abs(independent_draws(validation, arm))
    valid = np.isfinite(test)
    covered = int(np.sum(test <= radius))
    interval = binomtest(covered, int(valid.sum())).proportion_ci(method="wilson")
    all_episodes = [
        np.nanmean(np.where(np.isfinite(v[arm]), np.abs(v[arm]) <= radius, np.nan))
        for v in validation.values()
    ]
    return dict(
        calibration_valid=len(train),
        rank=rank,
        radius_dex=float(radius),
        test_hosts=len(test),
        test_valid=int(valid.sum()),
        test_covered=covered,
        coverage_given_valid=float(covered / valid.sum()),
        coverage_counting_invalid_as_miss=float(covered / len(test)),
        wilson95_given_valid=[float(interval.low), float(interval.high)],
        host_mean_coverage_over_valid_orders=float(np.mean(all_episodes)),
    )


def paired_check(hosts, comparator):
    deltas, variances, counts = [], [], []
    for v in hosts.values():
        delta = np.abs(v[comparator]) - np.abs(v["r_light"])
        delta = delta[np.isfinite(delta)]
        if len(delta) < 2:
            raise ValueError("Too few paired valid episodes in a host")
        deltas.append(delta.mean())
        variances.append(delta.var(ddof=1) / len(delta))
        counts.append(len(delta))
    leave_out = (np.sum(deltas) - deltas) / (len(deltas) - 1)
    return dict(
        hosts=len(deltas),
        complete_pairs=sum(counts),
        paired_mean_gain_dex=float(np.mean(deltas)),
        conditional_monte_carlo_se_dex=float(np.sqrt(np.sum(variances)) / len(deltas)),
        leave_one_host_out_range_dex=[float(leave_out.min()), float(leave_out.max())],
    )


def main(source, out):
    dev, test = load_errors(source / "calibration"), load_errors(source / "holdout")
    if set(dev).intersection(test):
        raise ValueError("Interval calibration and test host IDs overlap")
    out.mkdir(parents=True, exist_ok=True)
    report = dict(
        interval_level=0.90,
        budget_fraction=0.50,
        design="Exploratory after P-0010. One deterministic order per host for interval assessment.",
        coverage={a: calibration(dev, test, a) for a in next(iter(dev.values()))},
        paired_valid={a: paired_check(test, a) for a in ("area", "stratified", "shuffled_r")},
    )
    save_json(out / "robustness.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=DATA)
    args = parser.parse_args()
    main(args.source_dir, args.out)
