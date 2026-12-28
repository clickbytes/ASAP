"""Artificial redshifting of near-shell galaxies through the line selection (second implementation).

Plan: selection_test_plan.md. Post hoc and exploratory.
"""
import numpy as np
import pandas as pd

from lib import comoving, lum_dist

LINE_ORDER = ["oiii_5007", "h_beta", "nii_6584", "h_alpha"]
CLASSES = [(40, 12), (40, 13), (41, 12), (41, 13), (41, 14), (42, 13), (42, 14), (42, 15), (42, 16),
           (43, 14), (43, 15), (43, 16), (43, 17)]


def _disc(x):
    return 1 - (1 + 1.678 * x) * np.exp(-1.678 * x)


def simulate(sample, realisations=50, seed=20261228):
    """sample is lib.quality_sample(...)."""
    a = sample.assign(mb=np.floor(sample.lgm_tot_p50 * 4).astype(int),
                      db=np.floor(sample.d4000 * 10).astype(int))
    allok = np.ones(len(a), bool)
    for line in LINE_ORDER:
        allok &= (a[line + "_flux_err"] > 0) & (a[line + "_flux"] >= 3 * a[line + "_flux_err"])
    base = a[(a.bptclass == 1) & allok & (a.o3n2 > -1.1) & (a.o3n2 < 1.7)]
    threshold = np.array([a[a.bptclass == 1]["sn_" + l].min() for l in LINE_ORDER]) - 1e-6
    in_classes = lambda x: pd.MultiIndex.from_frame(x[["mb", "db"]]).isin(CLASSES)
    a, base = a[in_classes(a)], base[in_classes(base)]
    w = base.groupby(["mb", "db"]).size()
    w = (w / w.sum()).loc[CLASSES].values

    def emulate(f, e):
        ok = np.all((e > 0) & (f >= threshold * e), axis=1)
        with np.errstate(all="ignore"):
            n2 = np.log10(f[:, 2] / f[:, 3])
            o3 = np.log10(f[:, 0] / f[:, 1])
            ok &= ((n2 < 0.05) & (o3 < 0.61 / (n2 - 0.05) + 1.3) & (o3 - n2 > -1.1) & (o3 - n2 < 1.7))
        return ok, 8.533 - 0.214 * (o3 - n2), 8.743 + 0.462 * n2

    rng = np.random.default_rng(seed)
    data = []
    for k in CLASSES:
        P = base[(base.mb == k[0]) & (base.db == k[1]) & (base.shell == 1)]
        same = a[(a.mb == k[0]) & (a.db == k[1])]
        D = same[same.shell == 4]
        e = D[[l + "_flux_err" for l in LINE_ORDER]].values
        D = D[np.all((e > 0) & (e < 1e4), axis=1)]
        target = (same[same.shell == 4].bptclass == 1).mean() / (same[same.shell == 1].bptclass == 1).mean()
        f = P[[l + "_flux" for l in LINE_ORDER]].values.astype(float)
        en = P[[l + "_flux_err" for l in LINE_ORDER]].values.astype(float)
        pick = rng.integers(0, len(D), (realisations, len(P)))
        zf = D.z.values[pick].astype(float)
        ed = D[[l + "_flux_err" for l in LINE_ORDER]].values.astype(float)[pick]
        zn = P.z.values.astype(float)[None, :]
        s1 = (lum_dist(zn) / lum_dist(zf)) ** 2
        dan, daf = comoving(zn) / (1 + zn), comoving(zf) / (1 + zf)
        r50 = P.petror50_r.values[None, :]
        data.append(dict(P=P, f=f, en=en, ed=ed, target=target,
                         noise=rng.standard_normal((realisations, len(P), 4)),
                         S={"S1 inverse-square": s1,
                            "S2 disc curve of growth": s1 * _disc(1.5 / (r50 * dan / daf)) / _disc(1.5 / r50),
                            "S3 constant surface brightness": s1 * (daf / dan) ** 2}))

    def one(d, scale):
        sc = scale[:, :, None]
        sigma = np.sqrt(np.clip(d["ed"] ** 2 - (sc * d["en"][None]) ** 2, 0, None))
        flux = sc * d["f"][None] + d["noise"] * sigma
        ok, y, yn = emulate(flux.reshape(-1, 4), d["ed"].reshape(-1, 4))
        return ok.reshape(scale.shape), y.reshape(scale.shape), yn.reshape(scale.shape)

    def evaluate(name, scales):
        tot = np.zeros(3)
        for i, (d, scale) in enumerate(zip(data, scales)):
            ok, y, yn = one(d, scale)
            tot += w[i] * np.array([ok.mean(), y[ok].mean() - d["P"].Y.values.mean(),
                                    yn[ok].mean() - d["P"].Yn2.values.mean()])
        target = float(np.dot(w, [d["target"] for d in data]))
        return dict(name=name, survival=float(tot[0]), observed_survival=target,
                    shift_o3n2=float(tot[1]), shift_n2=float(tot[2]))

    out = [evaluate(n, [d["S"][n] for d in data]) for n in data[0]["S"]]
    matched = []
    for d in data:
        low, high = -3.0, 2.0
        for _ in range(40):
            mid = (low + high) / 2
            frac = one(d, d["S"]["S1 inverse-square"] * 10 ** mid)[0].mean()
            low, high = (mid, high) if frac < d["target"] else (low, mid)
        matched.append(d["S"]["S1 inverse-square"] * 10 ** mid)
    out.append(evaluate("S4 survival-matched", matched))
    return out
