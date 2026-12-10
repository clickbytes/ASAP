"""Cost-matched retrospective selection of SDSS photometric observations."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import time
from pathlib import Path

import numpy as np
import sklearn
from sklearn.ensemble import HistGradientBoostingRegressor
from threadpoolctl import threadpool_limits

from catalog import BANDS, CACHE, load_sample

ROOT = Path(__file__).resolve().parent
SEED = 262010
BASE = 0


def fit(x, y, role):
    params = dict(max_iter=140, max_leaf_nodes=15, min_samples_leaf=65, learning_rate=.08)
    if role == "gain":
        params.update(max_iter=80, max_leaf_nodes=7, min_samples_leaf=180, learning_rate=.065)
    return HistGradientBoostingRegressor(**params, early_stopping=False, random_state=SEED).fit(x, y)


def summarize(a):
    return float(np.mean(a))


def actions(scores, bands, n):
    """Choose n galaxy-band pairs with at most one action per galaxy."""
    if not 0 <= n <= len(scores):
        raise ValueError(n)
    out = np.zeros(len(scores), dtype=int)
    if n:
        # Stable tie resolution follows ascending objID, independent of labels.
        take = np.argsort(-scores, kind="stable")[:n]
        out[take] = np.broadcast_to(bands, (len(out),))[take]
    assert np.count_nonzero(out) == n
    return out


def select(v, a):
    return v[np.arange(len(v)), a]


def rule_scores(x, risk):
    return dict(blue=-x[:, 2], red=x[:, 2], bright=-x[:, 1], faint=x[:, 1],
                low_z=-x[:, 0], high_z=x[:, 0], risk=risk)


def paired(first, other, plates):
    """Relative MSE reduction; cluster bootstrap keeps paired losses together."""
    _, k = np.unique(plates, return_inverse=True)
    s1 = np.bincount(k, weights=first)
    s2 = np.bincount(k, weights=other)
    rng = np.random.default_rng(SEED)
    values = []
    for _ in range(20):
        draws = rng.integers(len(s1), size=(100, len(s1)))
        values.extend(1 - s1[draws].sum(axis=1)/s2[draws].sum(axis=1))
    return dict(estimate=1-summarize(first)/summarize(other),
                ci95=np.quantile(values,[.025,.975]).tolist())


def quantile90(errors):
    """Split-conformal order statistic for absolute residuals."""
    n = len(errors)
    return float(np.sort(np.abs(errors))[min(n-1, int(np.ceil(.9*(n+1)))-1)])


def calibrate(x, y, pred, gain, risk, budget):
    n = int(np.floor(len(y)*budget))
    loss = (y[:, None]-pred)**2
    best_band = 1+int(np.argmin(loss[:, 1:].mean(axis=0)))
    options = []
    for name, score in rule_scores(x, risk).items():
        for band in [1, 2, 3]:
            a = actions(score, band, n)
            options.append((summarize(select(loss, a)), name, band))
    _, rule, rule_band = min(options)
    adaptive = actions(gain.max(axis=1), 1+gain.argmax(axis=1), n)
    chosen = select(pred, adaptive)
    return dict(best_band=best_band, rule=rule, rule_band=rule_band,
                radius=quantile90(y-chosen), base_radius=quantile90(y-pred[:, 0]),
                band_radius=quantile90(y-pred[:, best_band]))


def report_set(x, y, pred, gain, risk, plates, settings, budget):
    n = int(np.floor(len(y)*budget))
    a = actions(gain.max(axis=1), 1+gain.argmax(axis=1), n)
    a_simple = actions(rule_scores(x, risk)[settings["rule"]], settings["rule_band"], n)
    loss = (pred-y[:, None])**2
    adaptive = select(loss, a)
    simple = select(loss, a_simple)
    fraction = n/len(y)
    fixed = (1-fraction)*loss[:, BASE]+fraction*loss[:, settings["best_band"]]
    proportions = np.bincount(a, minlength=4)/len(a)
    # This is the exact expectation over random permutations of action assignments.
    shuffled = loss @ proportions
    residual = np.abs(select(pred, a)-y)
    hit = residual <= settings["radius"]
    parts = dict(bought=a>0, skipped=a==0, lower_z=x[:, 0]<np.median(x[:, 0]),
                 upper_z=x[:, 0]>=np.median(x[:, 0]), blue=x[:,2]<np.median(x[:,2]),
                 red=x[:,2]>=np.median(x[:,2]))
    values = dict(n=len(y), plates=len(np.unique(plates)), purchases=n,
                  band_counts={name:int((a==i).sum()) for i,name in enumerate(("none",*BANDS))},
                  rmse={name:float(np.sqrt(v.mean())) for name,v in
                        {"adaptive":adaptive,"fixed_random":fixed,"simple":simple,
                         "action_permutation":shuffled,"no_purchase":loss[:,0]}.items()},
                  relative_mse_vs_fixed=paired(adaptive,fixed,plates),
                  relative_mse_vs_simple=paired(adaptive,simple,plates),
                  relative_mse_vs_permuted=paired(adaptive,shuffled,plates),
                  coverage=summarize(hit), interval_width=2*settings["radius"],
                  subgroups={key:dict(n=int(m.sum()),coverage=summarize(hit[m]),
                              rmse=float(np.sqrt(adaptive[m].mean())),
                              purchase_fraction=summarize((a>0)[m]))
                              for key,m in parts.items() if m.any()})
    return values, a


def features(sample):
    x=sample["x"]
    return dict(base=x, **{b:np.column_stack((x, sample["extra"][b])) for b in BANDS},
                full=np.column_stack((x, *(sample["extra"][b] for b in BANDS))),
                redshift=x[:, :1], imaging=x[:, 1:])


def run(sample, cache, out):
    start=time.monotonic()
    # Deterministic ordering is also the budget tie breaker.
    order=np.argsort(sample["ids"],kind="stable")
    for k in ("x","y","plates","fold","ids","ra","dec","n2"):
        sample[k]=sample[k][order]
    sample["extra"]={k:a[order] for k,a in sample["extra"].items()}
    x,y,fold,plates=(sample[k] for k in ("x","y","fold","plates"))
    low=x[:,0]<.12
    train,policy,valid,test=[(fold==j)&low for j in range(4)]
    shifted=(fold==3)&~low
    assert min(len(np.unique(plates[m])) for m in (train,policy,valid,test))>=20
    assert test.sum()>=1000
    assert not set(plates[test|shifted]) & set(plates[train|policy|valid])
    xsets=features(sample)
    pred={}
    for name,xx in xsets.items():
        pred[name]=fit(xx[train],y[train],"mean").predict(xx)
    pred["global"]=np.full(len(y), y[train].mean())
    matrix=np.column_stack([pred[k] for k in ("base",*BANDS)])
    losses=(matrix-y[:,None])**2
    gains=losses[:,0:1]-losses[:,1:]
    gain=np.column_stack([fit(x[policy],gains[policy,b],"gain").predict(x) for b in range(3)])
    risk=fit(x[policy],losses[policy,0],"gain").predict(x)
    results=dict(cutflow=sample["cutflow"], sources=sample["files"], seed=SEED,
                 runtime=dict(python=platform.python_version(), numpy=np.__version__,sklearn=sklearn.__version__),
                 split={name:dict(n=int(m.sum()),plates=len(np.unique(plates[m])),
                        plate_digest=hashlib.sha256(np.unique(plates[m]).astype("<i8").tobytes()).hexdigest())
                        for name,m in [("fit",train),("policy",policy),("validation",valid),("test",test),("shift",shifted)]},
                 budgets={},b0={})
    matrix_out={}
    for budget in (.10,.25,.50):
        settings=calibrate(x[valid],y[valid],matrix[valid],gain[valid],risk[valid],budget)
        res={"calibration":settings}
        for name,m in (("test",test),("shift",shifted)):
            if m.sum() and len(np.unique(plates[m]))>=2:
                evidence,a=report_set(x[m],y[m],matrix[m],gain[m],risk[m],plates[m],settings,budget)
                res[name]=evidence
                if budget==.25:
                    matrix_out[name]=a
        results["budgets"][str(budget)]=res
    for name,m in (("test",test),("shift",shifted)):
        err={k:(y[m]-v[m])**2 for k,v in pred.items()}
        results["b0"][name]={k:dict(rmse=float(np.sqrt(summarize(v))),
                        coverage=summarize(np.abs(y[m]-pred[k][m])<=quantile90(y[valid]-pred[k][valid])),
                        width=2*quantile90(y[valid]-pred[k][valid])) for k,v in err.items()}
        results["b0"][name]["joint_vs_imaging"]=paired(err["base"],err["imaging"],plates[m])
    results["protocol_sha256"]=hashlib.sha256((ROOT/"PROTOKOL.md").read_bytes()).hexdigest()
    results["runtime"]["seconds"]=round(time.monotonic()-start,2)
    out.write_text(json.dumps(results,indent=2,allow_nan=False),encoding="utf-8")
    np.savez_compressed(cache/"predictions.npz", y=y, x=x, fold=fold, plate=plates, ids=sample["ids"],
        ra=sample["ra"],dec=sample["dec"],n2=sample["n2"],pred=matrix,gain=gain,risk=risk,
        full=pred["full"],imaging=pred["imaging"],tz=pred["redshift"],**{"action_"+k:v for k,v in matrix_out.items()})
    print(json.dumps(results["budgets"]["0.25"],indent=1))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,default=CACHE)
    parser.add_argument("--out",type=Path,default=ROOT/"wyniki.json")
    args=parser.parse_args()
    with threadpool_limits(limits=3):
        run(load_sample(args.cache),args.cache,args.out)

