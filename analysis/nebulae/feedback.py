"""Fit the P-0011 feedback weight and test its value on a disjoint galaxy cohort."""

import argparse
import json
from pathlib import Path

import numpy as np

from catalog import DATA, Fields
from holdout import fixed_scatter
from policy import BUDGETS, REPEATS, bootstrap_hosts, random_stream, replay
from run import save_json


def read(path):
    return json.loads(path.read_bytes())


def measure(host, row, weight, *, area=False):
    fields = Fields(
        *[
            np.asarray(row[k])
            for k in ("field_xy", "radius", "stratum", "area", "eligible", "statistics")
        ]
    )
    perm, draws = random_stream("MaNGA-" + host, 8, len(fields.xy))
    scatter = fixed_scatter(np.asarray(row["area" if area else "r_light"]), fields.strata)
    mode = "image_feedback" if weight else "imaging_only"
    seq, prob, est = replay(fields, perm, draws, mode, weight, known_variances=scatter)
    np.testing.assert_allclose(est[:, -1], row["D"], atol=1e-10)
    costs = np.maximum(3, np.ceil(len(fields.xy) * np.asarray(BUDGETS)).astype(int))
    return seq, prob, est[:, costs - 1] - row["D"]


def fit(source, out):
    weights = [0.0, 0.25, 0.5, 1.0]
    loss = {}
    for folder in ("calibration", "holdout"):
        previous = read(source / folder / "legacy.json")
        for host, row in read(source / folder / "legacy-fields.json")["hosts"].items():
            if host in loss:
                raise ValueError(f"Duplicated development galaxy {host}")
            loss[host] = [float(np.nanmean(abs(measure(host, row, w)[2][:, 1]))) for w in weights]
            np.testing.assert_allclose(
                loss[host][0], previous["hosts"][host]["metrics"]["r_light"]["mae"][1], atol=1e-12
            )
    risk = np.mean(list(loss.values()), axis=0)
    chosen = weights[np.argmin(risk)]
    save_json(
        out, dict(weights=weights, host_loss=loss, development_risk=risk.tolist(), chosen=chosen)
    )
    print(len(loss), "development galaxies; risks", risk, "selected weight", chosen)


def test(source, folder, model):
    fit_record = read(model)
    new = read(folder / "transfer-sources.json")
    for key in ("plateifu", "mangaid"):
        old_ids = {
            t[key]
            for f in (source, source / "holdout")
            for t in read(f / "transfer-sources.json")["targets"]
        }
        new_ids = {t[key] for t in new["targets"]}
        assert len(new_ids) == 80 and not old_ids.intersection(new_ids)
    inventory = read(folder / "legacy-fields.json")
    result, traces = {}, {}
    for host, row in inventory["hosts"].items():
        metrics = {}
        for arm, w in (("r_light", 0), ("area", 0), ("learned", fit_record["chosen"])):
            seq, p, err = measure(host, row, w, area=arm == "area")
            metrics[arm] = dict(
                mae=np.nanmean(abs(err), axis=0).tolist(),
                signed=np.nanmean(err, axis=0).tolist(),
                valid=np.isfinite(err).sum(axis=0).tolist(),
            )
            traces[host + "__" + arm + "_sequence"] = seq.astype(np.int16)
            traces[host + "__" + arm + "_conditional_p"] = p
            traces[host + "__" + arm + "_error"] = err
        budgets = np.maximum(3, np.ceil(len(row["area"]) * np.asarray(BUDGETS)).astype(int))
        result[host] = dict(
            fields=len(row["area"]),
            regions=sum(row["eligible"]),
            D=row["D"],
            budgets=budgets.tolist(),
            metrics=metrics,
        )
    draws = bootstrap_hosts(len(result), seed=27111)
    performance = {}
    for i, budget in enumerate(BUDGETS):
        losses = {
            a: np.array([v["metrics"][a]["mae"][i] for v in result.values()])
            for a in ("r_light", "area", "learned")
        }
        comp = {}
        for base, arm in (("r_light", "learned"), ("area", "r_light")):
            delta = losses[base] - losses[arm]
            ci = np.quantile(delta[draws].mean(axis=1), [0.025, 0.975])
            valid = min(
                np.mean([v["metrics"][a]["valid"][i] / REPEATS for v in result.values()])
                for a in (base, arm)
            )
            gate = (
                "insufficient"
                if len(result) < 30 or valid < 0.95
                else "identical"
                if np.all(delta == 0)
                else "gain"
                if ci[0] > 0
                else "loss"
                if ci[1] < 0
                else "unresolved"
            )
            comp[base + "_minus_" + arm] = dict(
                difference=float(delta.mean()),
                ci95=ci.tolist(),
                relative_reduction=float(delta.mean() / losses[base].mean()),
                wins=int((delta > 0).sum()),
                ties=int((delta == 0).sum()),
                valid_fraction=float(valid),
                gate=gate,
            )
        performance[str(budget)] = dict(
            mean_mae={a: float(x.mean()) for a, x in losses.items()}, comparisons=comp
        )
    report = dict(
        chosen=fit_record["chosen"],
        n_selected=80,
        n_eligible=len(result),
        hosts=result,
        excluded=inventory["excluded"],
        performance=performance,
    )
    save_json(folder / "feedback.json", report)
    np.savez_compressed(folder / "feedback-traces.npz", **traces)
    print(len(result), "test galaxies", performance["0.5"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=("fit", "test"))
    p.add_argument("--source-dir", type=Path, default=DATA)
    p.add_argument("--folder", type=Path, default=DATA / "feedback")
    p.add_argument("--model", type=Path, default=DATA / "feedback-fit.json")
    args = p.parse_args()
    if args.step == "fit":
        fit(args.source_dir, args.model)
    else:
        test(args.source_dir, args.folder, args.model)
