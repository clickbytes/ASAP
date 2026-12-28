"""P-0143 power from SDSS development data (no DESI input).

python -B analysis/p0143/transfer/power_p0143.py [--fits DIR] [--lib DIR]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, t

sys.dont_write_bytecode = True
ap = argparse.ArgumentParser()
ap.add_argument("--fits", type=Path)
ap.add_argument("--lib", type=Path, default=Path(__file__).resolve().parents[1])
args = ap.parse_args()
sys.path.insert(0, str(args.lib))
from lib import bins, contrast, default_fits_dir, lum_dist, quality_sample, read_catalogue  # noqa: E402

S_MINUS, S_PLUS, M, WIDTH = 0.03, 0.01, 0.03, 0.002

s = quality_sample(read_catalogue(args.fits or default_fits_dir()))
valid_ha = (s.h_alpha_flux_err > 0) & (s.h_alpha_flux < 1e7)
valid_nii = (s.nii_6584_flux_err > 0) & (s.nii_6584_flux < 1e7)
det = valid_nii & (s.nii_6584_flux >= 3 * s.nii_6584_flux_err)
# Floor flux as in I-0133: 3 x median H-alpha error of the published O3N2 sample.
e0 = (s.bptclass == 1) & (s.o3n2 > -1.1) & (s.o3n2 < 1.7)
for line in ("h_alpha", "nii_6584", "oiii_5007", "h_beta"):
    e0 &= (s[line + "_flux_err"] > 0) & (s[line + "_flux"] >= 3 * s[line + "_flux_err"])
floor = 3 * np.median(s.h_alpha_flux_err[e0])
keep = (valid_ha & valid_nii & (s.h_alpha_flux >= 3 * s.h_alpha_flux_err) & (~det | (s.n2 < -0.4))
        & (s.h_alpha_flux * (lum_dist(s.z) / lum_dist(0.22)) ** 2 >= floor))
q = s.loc[keep].copy()
with np.errstate(all="ignore"):
    upper = np.log10((q.nii_6584_flux.clip(lower=0) + 3 * q.nii_6584_flux_err) / q.h_alpha_flux)
d = det[keep].to_numpy()


def y_n2(x):
    return 8.743 + 0.462 * np.clip(x, -1.6, None)


far = (q.z >= 0.14).to_numpy()
top = np.where(d, y_n2(q.n2), y_n2(np.minimum(upper, -0.4)))
low = np.where(d, y_n2(q.n2), y_n2(-1.6))
q["top"], q["lo_b"], q["hi_b"] = top, np.where(far, low, top), np.where(far, top, low)
for support in ("all", "ends"):
    r = {k: contrast(q, yc=k, support=support) for k in ("top", "lo_b", "hi_b")}
    print(f"SDSS Ha22 support={support}: classes {r['top']['classes']} near {r['top']['n_near']} "
          f"far {r['top']['n_far']} bounds [{r['lo_b']['std']:+.4f}, {r['hi_b']['std']:+.4f}] "
          f"at_limit {r['top']['std']:+.4f} CI [{r['top']['lo']:+.4f}, {r['top']['hi']:+.4f}]")
jk_se = (r["top"]["hi"] - r["top"]["lo"]) / (2 * 1.98)

# Per-class moments, near and far, two-shell support.
q["k"] = list(zip(bins(q.lgm_tot_p50, 0.25), bins(q.d4000, 0.1)))
ends = q[(q.z < 0.06) | (q.z >= 0.14)].assign(far=lambda x: (x.z >= 0.14).astype(int))
g = ends.groupby(["k", "far"])["top"].agg(["size", "var"]).unstack()
g = g[(g["size"] >= 30).all(axis=1)]
n = g["size"].to_numpy(float)
v = g["var"].to_numpy(float)
w = n.sum(1) / n.sum()
iid = np.sqrt(np.sum(w[:, None] ** 2 * v / n))
design = max(1.0, jk_se / iid)
frac = n / n.sum(0)
print(f"SDSS jackknife SE {jk_se:.5f}, independent SE {iid:.5f}, factor used {design:.2f}")

for shell, name in ((1, "near"), (4, "far")):
    part = q[q["shell"] == shell]
    x = part.z - part.groupby("k").z.transform("mean")
    y = part.top - part.groupby("k").top.transform("mean")
    print(f"within-{name}-shell slope of Y on z at fixed class: {np.sum(x * y) / np.sum(x * x):+.3f} dex per unit z")

rows = []
for near in (300, 1000, 3000, 10000):
    for infl in (1.0, 2.0):  # 2.0: noisier DESI lines, thinner or clustered classes
        se = infl * design * np.sqrt(np.sum(w[:, None] ** 2 * v / (frac * [near, 5 * near])))
        hw = t.ppf(0.975, 30) * se
        row = dict(near=near, far=5 * near, se_factor=infl, se=se, halfwidth=hw,
                   supported_needs_below=-(hw + S_MINUS + WIDTH / 2),
                   contradicted_needs_above=-M + hw + S_PLUS + WIDTH / 2)
        for true in (0.0, -0.012, -0.03, -0.05):
            row[f"sup@{true}"] = norm.cdf((row["supported_needs_below"] - true) / se)
            row[f"con@{true}"] = norm.sf((row["contradicted_needs_above"] - true) / se)
        rows.append(row)
pd.set_option("display.width", 250)
out = pd.DataFrame(rows)
print(out.iloc[:, :7].round(4).to_string(index=False))
print(out.iloc[:, [0, 2] + list(range(7, 15))].round(3).to_string(index=False))
