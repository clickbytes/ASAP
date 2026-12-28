"""Reproduce the I-0133 numbers. Writes aggregates only.

python -B analysis/p0143/run.py [--root REPO] [--fits DIR] [--out FILE]
"""
import argparse
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

import estimand
import redshifting
from lib import (DATA_COMMIT, FITS_SHA256, LINES, ZIP_SHA256, bins, contrast, default_fits_dir,
                 lum_dist, quality_sample, read_catalogue, replay_table)
from variants import DIAGNOSTIC, GATE


def gate(d):
    rows = []
    for name, family, query, kw in GATE:
        mask = None if query is None else d.eval(query, engine="python").to_numpy()
        r = contrast(d, mask=mask, **kw)
        row = dict(name=name, family=family, adequate=r["classes"] >= 5, **r)
        # Post hoc: N2 indicator and the two line-ratio parts of the O3N2 contrast.
        if r["classes"]:
            n2, o3, nh = (contrast(d, mask=mask, **{**kw, "yc": c}) for c in ("y_n2", "o3", "n2"))
            row.update(posthoc_n2=n2["std"], posthoc_n2_hi=n2["hi"],
                       posthoc_part_o3=-0.214 * o3["std"], posthoc_part_n2=0.214 * nh["std"])
        rows.append(row)
    return rows


def floors(d):
    """Post hoc: line-luminosity detection floors on the replay table."""
    z = d.z.to_numpy()
    f0 = {l: 3 * np.median(d[l + "_flux_err"]) for l in LINES}
    out = []
    cases = [(("oiii_5007",), z_) for z_ in (.10, .12, .14, .18)]
    cases += [(tuple(LINES), z_) for z_ in (.10, .14, .18)]
    cases += [((l,), .14) for l in ("h_alpha", "h_beta", "nii_6584")]
    for lines, z_limit in cases:
        mask = np.ones(len(d), bool)
        for l in lines:
            mask &= d[l + "_flux"].to_numpy() * (lum_dist(z) / lum_dist(z_limit)) ** 2 >= f0[l]
        o, n = contrast(d, mask=mask), contrast(d, mask=mask, yc="y_n2")
        out.append(dict(lines=list(lines), z_limit=z_limit, o3n2=o, n2=n["std"],
                        o3_hbeta_log_ratio=contrast(d, mask=mask, yc="o3")["std"]))
    return out


def shells(d, registry):
    """Shell means at the published 13 classes and weights, and within-shell redshift slopes."""
    sizes = registry.groupby(["mass_bin", "d_bin"]).n.sum()
    weight = (sizes / sizes.sum()).to_numpy()
    codes = pd.MultiIndex.from_arrays([bins(d.lgm_tot_p50, .25), bins(d.d4000, .1)])
    s = d.assign(k=sizes.index.get_indexer(codes))
    s = s[(s.k >= 0) & (s.z > .02) & (s.z < .22)].copy()
    s["fibre_kpc"] = 1.5 * s.Rkpc / s.petror50_r
    means = []
    for lo, hi in zip((.02, .06, .10, .14), (.06, .10, .14, .22)):
        q = s[(s.z > lo) & (s.z <= hi)]
        row = dict(z=[lo, hi], fibre_radius_kpc_median=float(q.fibre_kpc.median()))
        for c in ("oxygen", "y_n2", "n2", "o3", "sfr_tot_p50", "lgm_tot_p50", "d4000"):
            row[c] = float(weight @ q[q[c] > -99].groupby("k")[c].mean().to_numpy())
        g = q.groupby("k")
        x = q.z - g.z.transform("mean")
        for c in ("oxygen", "y_n2"):
            row["slope_per_z_" + c] = float(x @ (q[c] - g[c].transform("mean")) / (x @ x))
        means.append(row)
    return means


def bpt_share(sample, registry):
    """Share of bptclass==1 by shell among all quality galaxies in the published 13 classes."""
    codes = pd.MultiIndex.from_arrays([bins(sample.lgm_tot_p50, .25), bins(sample.d4000, .1)])
    q = sample[codes.isin(registry.set_index(["mass_bin", "d_bin"]).index)]
    return [float((q[q.shell == k].bptclass == 1).mean()) for k in (1, 2, 3, 4)]


def main():
    here = Path(__file__).resolve()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=here.parents[2])
    p.add_argument("--fits", type=Path, default=default_fits_dir())
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    out = args.out or args.root / "results/sdss-selection-stress.json"

    cat = read_catalogue(args.fits)
    d, registry = replay_table(args.root, cat)
    sample = quality_sample(cat)
    rows = gate(d)
    adequate = [r for r in rows if r["adequate"]]
    result = {
        "record": "I-0133", "status": "exploratory reuse of development data",
        "unit": "dex", "sign": "far (0.14<=z<0.22) minus near (0.02<z<0.06)",
        "interval": "95% spatial delete-one-cell jackknife, classes and weights fixed",
        "inputs": {"replay_zip_sha256": ZIP_SHA256, "astroml_commit": DATA_COMMIT,
                   "fits_sha256": FITS_SHA256},
        "rows_replay": len(d), "rows_quality_no_line_cut": len(sample),
        "gate_summary": {
            "listed": len(rows), "adequate": len(adequate),
            "adequate_negative": sum(r["std"] < 0 for r in adequate),
            "adequate_upper_bound_negative": sum(r["hi"] < 0 for r in adequate),
            "range": [min(r["std"] for r in adequate), max(r["std"] for r in adequate)],
            "posthoc_n2_negative": sum(r["posthoc_n2"] < 0 for r in adequate),
            "posthoc_n2_range": [min(r["posthoc_n2"] for r in adequate),
                                 max(r["posthoc_n2"] for r in adequate)]},
        "gate": rows,
        "diagnostics": [dict(name=n, **contrast(d, **kw)) for n, kw in DIAGNOSTIC],
        "shells": shells(d, registry),
        "posthoc_floors": floors(d),
        "bptclass1_share_by_shell": bpt_share(sample, registry),
        "estimand": estimand.candidates(sample),
        "artificial_redshifting": redshifting.simulate(sample),
    }
    base = next(r for r in rows if r["name"] == "B00")
    assert np.isclose(base["std"], -0.0489626870218, atol=1e-10, rtol=0)
    assert (base["classes"], base["n_near"], base["n_far"]) == (13, 4166, 6721)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8",
                   newline="\n")
    print(json.dumps(result["gate_summary"]))
    print("bptclass==1 share by shell", [round(v, 3) for v in result["bptclass1_share_by_shell"]])
    for r in result["estimand"]:
        print(f"{r['name']:9s} classes={r['classes']:3d} [{r['bound_low']:+.4f}, {r['bound_high']:+.4f}]")
    for r in result["artificial_redshifting"]:
        print(f"{r['name']:32s} survival={r['survival']:.3f} O3N2={r['shift_o3n2']:+.4f} N2={r['shift_n2']:+.4f}")
    print("wrote", out)


if __name__ == "__main__":
    main()
