"""P-0009 evaluation of a frozen field policy on new MaNGA host IDs."""

import argparse
import json
from pathlib import Path

import numpy as np

from catalog import DATA
from imaging import estimate_sequence, extract_radii, read_manga
from policy import BUDGETS, REPEATS, bootstrap_hosts, replay
from run import save_json
from transfer import collect_manga
from transfer_sources import CACHE


def fixed_scatter(x, strata):
    sizes = np.bincount(strata, minlength=3)
    ss = np.array([np.sum((x[strata == h] - np.mean(x[strata == h])) ** 2) for h in range(3)])
    pooled = ss.sum() / max((sizes - 1).sum(), 1)
    if pooled == 0:
        pooled = 1.0
    return (ss + 2 * pooled) / (sizes + 1)


def run(source, out, model_path):
    pilot = json.loads((DATA / "transfer-sources.json").read_bytes())
    new = json.loads((source / "transfer-sources.json").read_bytes())
    for k in ("plateifu", "mangaid"):
        assert not {t[k] for t in pilot["targets"]} & {t[k] for t in new["targets"]}
    assert len(new["targets"]) == 160
    order = json.loads(model_path.read_bytes())
    b = np.asarray(order["transfer_beta"])
    gamma = order["transfer_power"]
    if gamma != 1.0:
        raise ValueError("P-0009 requires the frozen gamma=1 P-0008 fit")
    hosts, excluded = read_manga(source, source / "manga-radius.npz")
    for row in new["files"]:
        if "status" in row:
            h = row["file"].split("-MAPS-")[0].removeprefix("manga-")
            excluded[h] = dict(status=row["status"])
    assert len(hosts) + len(excluded) == len(new["targets"])
    report, trace = {}, {}
    arms = ("uniform", "stratified", "imaging_only", "adaptive")
    for h, g in hosts.items():
        report[h] = dict(
            n_fields=len(g.proxy),
            n_eligible=int(g.fields.eligible.sum()),
            D=g.d,
            budgets=g.costs.tolist(),
            metrics={},
        )
        model = g.proxy[:, None] * b
        scatter = fixed_scatter(g.proxy, g.fields.strata)
        for mode in arms:
            seq, p, _ = replay(
                g.fields,
                g.perm,
                g.draws,
                mode,
                gamma,
                predictions=model if mode == "adaptive" else None,
                known_variances=scatter if mode == "imaging_only" else None,
            )
            ordinary, _, _ = estimate_sequence(g, seq, model, uniform=mode == "uniform")
            error = ordinary[:, g.costs - 1] - g.d
            trace[h + "__" + mode + "_sequence"] = seq.astype(np.int16)
            trace[h + "__" + mode + "_conditional_p"] = p
            trace[h + "__" + mode + "_error"] = error
            report[h]["metrics"][mode] = dict(
                mae=np.nanmean(abs(error), axis=0).tolist(),
                signed_error=np.nanmean(error, axis=0).tolist(),
                valid=np.isfinite(error).sum(axis=0).tolist(),
            )
    draws = bootstrap_hosts(len(hosts), seed=27091)
    budgets = {}
    for i, budget in enumerate(BUDGETS):
        losses = {a: np.array([v["metrics"][a]["mae"][i] for v in report.values()]) for a in arms}
        comparisons = {}
        for base in ("imaging_only", "stratified"):
            diff = losses[base] - losses["adaptive"]
            ci = np.quantile(diff[draws].mean(axis=1), [0.025, 0.975])
            valid = min(
                np.mean([v["metrics"][a]["valid"][i] / REPEATS for v in report.values()])
                for a in (base, "adaptive")
            )
            comparisons[base + "_minus_adaptive"] = dict(
                difference=float(diff.mean()),
                ci95=ci.tolist(),
                relative_reduction=float(diff.mean() / losses[base].mean()),
                wins=int((diff > 0).sum()),
                valid_fraction=float(valid),
                gate=(
                    "insufficient"
                    if len(hosts) < 30 or valid < 0.95
                    else "gain"
                    if ci[0] > 0
                    else "loss"
                    if ci[1] < 0
                    else "unresolved"
                ),
            )
        budgets[str(budget)] = dict(
            mean_mae={a: float(x.mean()) for a, x in losses.items()},
            mean_signed_error={
                a: float(np.mean([v["metrics"][a]["signed_error"][i] for v in report.values()]))
                for a in arms
            },
            comparisons=comparisons,
        )
    save_json(
        out / "holdout.json",
        dict(
            n_selected=len(new["targets"]),
            n_eligible=len(hosts),
            training_beta=b.tolist(),
            gamma=gamma,
            performance=budgets,
            hosts=report,
            excluded=excluded,
        ),
    )
    np.savez_compressed(out / "traces.npz", **trace)
    print(len(hosts), "qualified;", json.dumps(budgets["0.5"], indent=1))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, default=DATA / "holdout")
    p.add_argument("--out", type=Path, default=DATA / "holdout")
    p.add_argument("--model", type=Path, default=DATA / "imaging.json")
    p.add_argument("--cache", type=Path, default=CACHE)
    p.add_argument("--extract", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.extract:
        manifest = json.loads((args.source_dir / "transfer-sources.json").read_bytes())
        save_json(
            args.source_dir / "manga-quality.json",
            collect_manga(args.cache, manifest, args.source_dir / "manga-spaxels.npz"),
        )
        extract_radii(args.cache, args.source_dir, args.source_dir / "manga-radius.npz")
    run(args.source_dir, args.out, args.model)
