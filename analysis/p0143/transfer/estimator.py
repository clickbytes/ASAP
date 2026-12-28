"""GAMA transfer test: far (0.14<=z<0.22) minus near (0.02<z<0.06) mean O3N2 oxygen at fixed
SDSS reference weights over log M* (0.25 dex) x D4000 (0.1) classes.

Input columns: z, d4000, logmass, oxygen, block  (one row per unique galaxy, quality cuts applied).
Input conventions (must be met by the caller, fixed without looking at oxygen):
  oxygen  8.533 - 0.214*O3N2; S/N >= 3 on Ha, Hb, [OIII]5007, [NII]6584; star-forming as SDSS
          bptclass==1; -1.1 < O3N2 < 1.7
  d4000   SDSS WIDE D4000 scale: GAMA D4000N must be converted (1.138*D4000N - 0.047, covariate-only fit)
  logmass total log10 M*/Msun on the SDSS scale (GAMA logmstar + log10(fluxscale) + median offset)
  block   field x 3-degree RA slice (G09, G12, G15: 12 blocks), assigned from positions only

Constants below come from the SDSS DR8 replay (development data) only. Designed before any GAMA outcome
was read, but not registered.
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import t

# (floor(4*logM), floor(10*D4000)): SDSS pooled weight, near n, near mean, far n, far mean
REF = {
    (40, 12): (.046064, 193, 8.531730, 91, 8.442655),
    (40, 13): (.177075, 1116, 8.545626, 87, 8.473466),
    (41, 12): (.023669, 49, 8.569102, 233, 8.494011),
    (41, 13): (.133277, 361, 8.569968, 780, 8.520316),
    (41, 14): (.167729, 830, 8.564078, 324, 8.528033),
    (42, 13): (.065465, 100, 8.581655, 1195, 8.541895),
    (42, 14): (.118691, 279, 8.577244, 1277, 8.541010),
    (42, 15): (.088163, 457, 8.563721, 381, 8.523199),
    (42, 16): (.041411, 389, 8.555253, 60, 8.513351),
    (43, 14): (.050919, 57, 8.579500, 1238, 8.548241),
    (43, 15): (.050758, 106, 8.572174, 811, 8.530893),
    (43, 16): (.026866, 134, 8.556554, 214, 8.512392),
    (43, 17): (.009913, 95, 8.548595, 30, 8.492436),
}
CLASSES = list(REF)
WEIGHT = np.array([REF[k][0] for k in CLASSES])
SDSS_DIFF = np.array([REF[k][4] - REF[k][2] for k in CLASSES])

N_MIN = 2            # per class, per shell
MIN_COVERAGE = 0.60  # summed SDSS reference weight of supported classes
MIN_BLOCKS = 8       # jackknife blocks holding endpoint galaxies
SESOI = 0.02         # dex, smallest effect of interest (magnitude)
SYSTEMATIC = 0.015   # dex, allowance for aperture / calibration / selection, added in quadrature


def classify(diff_hat, se, blocks):
    """Three-way rule. U combines the 95% statistical half-width and the systematic allowance."""
    u = np.sqrt((t.ppf(.975, blocks - 1) * se) ** 2 + SYSTEMATIC ** 2)
    if diff_hat + u < 0:
        return "supported", u
    if diff_hat - u > -SESOI:
        return "contradicted", u
    return "inconclusive", u


def estimate(table):
    d = table[["z", "d4000", "logmass", "oxygen", "block"]].dropna()
    near = (d.z > 0.02) & (d.z < 0.06)
    far = (d.z >= 0.14) & (d.z < 0.22)
    d = d[near | far]
    shell = (d.z >= 0.14).to_numpy().astype(int)
    mb = np.floor(4 * d.logmass.to_numpy(float)).astype(int)
    db = np.floor(10 * d.d4000.to_numpy(float)).astype(int)
    lookup = {k: i for i, k in enumerate(CLASSES)}
    cls = np.array([lookup.get((a, b), -1) for a, b in zip(mb, db)])
    labels, blk = np.unique(d.block.astype(str).to_numpy(), return_inverse=True)

    y = d.oxygen.to_numpy(float)
    keep = cls >= 0
    nblock, nk = len(labels), len(CLASSES)
    count, total, square = (np.zeros((nblock, 2, nk)) for _ in range(3))
    index = (blk[keep], shell[keep], cls[keep])
    np.add.at(count, index, 1)
    np.add.at(total, index, y[keep])
    np.add.at(square, index, y[keep] ** 2)
    n, s, q = count.sum(0), total.sum(0), square.sum(0)

    # Support uses counts only; every leave-one-block-out sample must keep each class non-empty.
    support = (n >= N_MIN).all(0) & ((n - count) > 0).all(axis=(0, 1))
    coverage = float(WEIGHT[support].sum())
    result = {
        "rows_endpoint_near_far": [int((shell == 0).sum()), int((shell == 1).sum())],
        "in_reference_classes_near_far": n.sum(1).astype(int).tolist(),
        "supported_classes": [list(CLASSES[i]) for i in np.flatnonzero(support)],
        "class_counts_near_far": {f"{a},{b}": n[:, i].astype(int).tolist()
                                  for i, (a, b) in enumerate(CLASSES)},
        "coverage": coverage, "blocks": nblock,
    }
    if not support.any() or nblock < 2:
        return dict(result, decision="inconclusive", reason="no support or fewer than 2 blocks")

    w = WEIGHT[support] / coverage

    def contrast(n_, s_):
        return float(w @ (s_[1, support] / n_[1, support] - s_[0, support] / n_[0, support]))

    value = contrast(n, s)
    leave = np.array([contrast(n - c, s - v) for c, v in zip(count, total)])
    se_jack = float(np.sqrt((nblock - 1) * np.mean((leave - leave.mean()) ** 2)))
    # Within-class variance pooled over supported classes, per shell (stable for thin classes).
    var = ((q[:, support] - s[:, support] ** 2 / n[:, support]).sum(1)
           / (n[:, support] - 1).sum(1))
    se_iid = float(np.sqrt(np.sum(w ** 2 * var[:, None] / n[:, support])))
    se = max(se_jack, se_iid)  # few-block jackknife may not undercut the independent-galaxy error
    reference = float(w @ SDSS_DIFF[support])
    decision, u = classify(value, se, nblock)
    reason = ""
    if coverage < MIN_COVERAGE or nblock < MIN_BLOCKS:
        decision, reason = "inconclusive", "precondition failed (coverage or number of blocks)"
    all_near, all_far = y[shell == 0], y[shell == 1]
    result.update(
        estimate=value, se_jackknife=se_jack, se_iid=se_iid, se_used=se, total_halfwidth=float(u),
        interval=[value - float(u), value + float(u)],
        sdss_same_support=reference, gama_minus_sdss=value - reference,
        magnitude_compatible_with_sdss=bool(abs(value - reference) <= u),
        catalogue_contrast=float(all_far.mean() - all_near.mean()),
        shared_classes_contrast=float(s[1, support].sum() / n[1, support].sum()
                                      - s[0, support].sum() / n[0, support].sum()),
        decision=decision, reason=reason)
    return result


if __name__ == "__main__":
    print(json.dumps(estimate(pd.read_csv(sys.argv[1])), indent=1))
