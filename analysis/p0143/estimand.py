"""Selection-robust estimand candidates (estimand.md). Eb is primary."""
import numpy as np
import pandas as pd

from lib import LINES, bins, contrast, lum_dist


def candidates(s):
    """s is lib.quality_sample(...). Returns one record per candidate."""
    e0 = (s.bptclass == 1) & (s.o3n2 > -1.1) & (s.o3n2 < 1.7)
    for line in LINES:
        e0 &= (s[line + "_flux_err"] > 0) & (s[line + "_flux"] >= 3 * s[line + "_flux_err"])
    e0 = e0.to_numpy()
    assert e0.sum() == 143414
    floor_flux = {line: 3 * np.median(s.loc[e0, line + "_flux_err"]) for line in LINES}
    z = s.z.to_numpy()

    def floor(line, z_limit):
        return s[line + "_flux"].to_numpy() * (lum_dist(z) / lum_dist(z_limit)) ** 2 >= floor_flux[line]

    ha_valid = (s.h_alpha_flux_err > 0) & (s.h_alpha_flux < 1e7)
    nii_valid = (s.nii_6584_flux_err > 0) & (s.nii_6584_flux < 1e7)
    detected = (nii_valid & (s.nii_6584_flux >= 3 * s.nii_6584_flux_err)).to_numpy()
    n2 = s.n2.to_numpy()
    with np.errstate(all="ignore"):
        n2u = np.log10((np.clip(s.nii_6584_flux, 0, None) + 3 * s.nii_6584_flux_err)
                       / s.h_alpha_flux).to_numpy()

    def y_n2(x):
        return 8.743 + 0.462 * np.clip(x, -1.6, None)

    far = z >= .14
    y3 = (8.533 - 0.214 * s.o3n2).to_numpy()

    def evaluate(name, mask, low, high, censored):
        q = s.loc[mask].copy()
        lo, hi, f = low[mask], high[mask], far[mask]
        q["a"], q["b"], q["m"] = np.where(f, lo, hi), np.where(f, hi, lo), hi
        a, b, m = (contrast(q, yc=c) for c in "abm")
        classes = pd.factorize(pd.Series(list(zip(bins(q.lgm_tot_p50, .25), bins(q.d4000, .1)))))[0]
        n = (pd.DataFrame({"c": classes, "shell": q.shell.to_numpy()}).groupby(["c", "shell"]).size()
             .unstack(fill_value=0).reindex(columns=[1, 2, 3, 4], fill_value=0))
        kept = n[(n >= 30).all(axis=1)]
        cens = censored[mask]
        return dict(
            name=name, classes=m["classes"], n_near=m["n_near"], n_far=m["n_far"],
            catalogue=m["catalogue"], bound_low=a["std"], bound_high=b["std"],
            bound_low_ci=a["lo"], bound_high_ci=b["hi"], at_limit=m["std"],
            per_shell_entry=[int((q.shell == k).sum()) for k in (1, 2, 3, 4)],
            per_shell_matched=[int(kept[k].sum()) for k in (1, 2, 3, 4)],
            per_shell_censored=[int(cens[q.shell.to_numpy() == k].sum()) for k in (1, 2, 3, 4)])

    none = np.zeros(len(s), bool)
    out = [evaluate("E0", e0, y3, y3, none)]
    for z_limit, name in ((.14, "Ea14"), (.22, "Ea22")):
        mask = e0.copy()
        for line in LINES:
            mask &= floor(line, z_limit)
        out.append(evaluate(name, mask, y3, y3, none))

    def eb(name, cut=-.4, sn=3, drop_ambiguous=False, detections_only=False, floor_z=None):
        mask = (ha_valid & (s.h_alpha_flux >= sn * s.h_alpha_flux_err) & nii_valid).to_numpy().copy()
        mask &= np.where(detected, n2 < cut, True)
        if detections_only:
            mask &= detected
        if drop_ambiguous:
            mask &= detected | (n2u < cut)
        if floor_z:
            mask &= floor("h_alpha", floor_z)
        low = np.where(detected, y_n2(np.nan_to_num(n2, nan=-1.6)), y_n2(-1.6))
        high = np.where(detected, low, y_n2(np.minimum(np.nan_to_num(n2u, nan=cut), cut)))
        out.append(evaluate(name, mask, low, high, ~detected))

    eb("Eb")
    eb("Eb_det", detections_only=True)
    eb("Eb_noamb", drop_ambiguous=True)
    eb("Eb_cut02", cut=-.2)
    eb("Eb_HaSN5", sn=5)
    eb("Eb_Ha14", floor_z=.14)
    eb("Eb_Ha22", floor_z=.22)
    return out
