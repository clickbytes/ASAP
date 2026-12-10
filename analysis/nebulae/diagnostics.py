"""Exploratory algebra, noise propagation and multiple line-ratio contrasts."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from catalog import (
    DATA,
    SLOPE,
    components,
    influence_gradient,
    line_matrix,
    load_catalog,
    o3n2,
    select,
)
from policy import bootstrap_hosts
from run import save_json


def ratio_gap(a, b, w):
    return float(np.log10(a.sum() / b.sum()) - np.average(np.log10(a / b), weights=w))


def jensen(x, w):
    return float(np.log10(np.average(x, weights=w)) - np.average(np.log10(x), weights=w))


def noise_and_algebra(f, err):
    hb, o, ha, n = f.T
    j = np.array([jensen(x / ha, ha) for x in (o, hb, n)])
    parts = np.array([-1, 1, 1]) * SLOPE * j
    target = components(f)["D"]
    np.testing.assert_allclose(parts.sum(), target, atol=2e-13)
    if np.min(j) < -1e-13:
        raise AssertionError("Jensen gap below zero")
    cy = -SLOPE * ha * o3n2(f)
    grad = influence_gradient(np.r_[f.sum(axis=0), cy.sum()][None, :])[0]
    k = SLOPE / np.log(10.0)
    dcy = np.column_stack((k * ha / hb, -k * ha / o, -k * (o3n2(f) * np.log(10) + 1), k * ha / n))
    line_grad = grad[:4] + grad[4] * dcy
    noise = float(np.sqrt(((line_grad * err) ** 2).sum()))
    # Constant per-line multiplicative gains cancel between the two calibration terms
    # conditional on the same rows and calibration domain.
    np.testing.assert_allclose((line_grad * f).sum(axis=0), 0, atol=2e-12)
    params = dict(
        jensen_log10=dict(zip(("OIII_over_Ha", "Hb_over_Ha", "NII_over_Ha"), j.tolist())),
        signed_terms_dex=dict(zip(("oxygen", "balmer", "nitrogen"), parts.tolist())),
        first_order_independent_flux_se_dex=noise,
    )
    return params


def summary(values):
    x = np.asarray(values)
    idx = bootstrap_hosts(len(x))
    return dict(
        n_hosts=len(x),
        median=float(np.median(x)),
        min=float(x.min()),
        max=float(x.max()),
        ci95=np.quantile(np.median(x[idx], axis=1), [0.025, 0.975]).tolist(),
    )


def lines(source):
    t = load_catalog(source / "phangs-dr11.fits.gz")
    good, flux, _ = select(t)
    err = line_matrix(t, "_FLUX_ERR")
    out = {}
    for host in np.unique(t["GAL_NAME"]):
        m = good & (t["GAL_NAME"] == host)
        f = flux[m]
        hb, o, ha, n = f.T
        out[host] = noise_and_algebra(f, err[m])
        ratios = {
            "NII_Ha": dict(n=int(m.sum()), log_ratio_mixing=ratio_gap(n, ha, ha)),
            "Ha_Hb": dict(n=int(m.sum()), log_ratio_mixing=ratio_gap(ha, hb, ha)),
            "OIII_Hb": dict(n=int(m.sum()), log_ratio_mixing=ratio_gap(o, hb, ha)),
        }
        for key, lines in (
            ("SII6716_6730", ["SII6716", "SII6730"]),
            ("SIII9068_SII", ["SIII9068", "SII6716", "SII6730"]),
        ):
            sf = np.column_stack([t[k + "_FLUX"][m] for k in lines])
            se = np.column_stack([t[k + "_FLUX_ERR"][m] for k in lines])
            keep = np.all(np.isfinite(sf) & np.isfinite(se) & (se > 0) & (sf >= 5 * se), axis=1)
            a, b = sf[keep, 0], sf[keep, 1:].sum(axis=1)
            ratios[key] = dict(
                n=int(keep.sum()),
                log_ratio_mixing=ratio_gap(a, b, ha[keep]) if keep.sum() >= 30 else None,
            )
        out[host]["ratios"] = ratios
    control = {}
    original = np.array([[1.0, 1.0, 3.0, 1.0], [1.0, 1.0, 3.0, 1.0]])
    for name, col in (("vary_oxygen", 1), ("vary_nitrogen", 3)):
        pert = original.copy()
        pert[:, col] = [0.5, 1.5]
        control[name] = components(pert)["D"]
    assert control["vary_oxygen"] < 0 < control["vary_nitrogen"]
    return dict(
        hosts=out,
        term_medians_dex={
            k: summary([r["signed_terms_dex"][k] for r in out.values()])
            for k in ("oxygen", "balmer", "nitrogen")
        },
        conditional_noise_dex=summary(
            [r["first_order_independent_flux_se_dex"] for r in out.values()]
        ),
        ratio_summary_log10={
            k: summary(
                [
                    r["ratios"][k]["log_ratio_mixing"]
                    for r in out.values()
                    if r["ratios"][k]["log_ratio_mixing"] is not None
                ]
            )
            for k in ratios
        },
        synthetic_two_region_controls_dex=control,
    )


def shift(source):
    saved = json.loads((source / "imaging.json").read_bytes())
    beta_ha = saved["transfer_beta"][2]
    output = {}
    for label in ("PHANGS", "MaNGA"):
        rows = {}
        with np.load(source / ("imaging-" + label + ".npz")) as trace:
            for h, v in saved["surveys"][label]["hosts"].items():
                x = trace[h + "__field_proxy"]
                truth = trace[h + "__field_statistics"]
                frac = float(truth[:, 2].sum() / x.sum())
                metrics = v["metrics"]
                rows[h] = dict(
                    accepted_Ha_fraction=frac,
                    distance_from_source_Ha_fraction=abs(frac - beta_ha),
                    excess_adjusted_mae=metrics["stratified_adjusted"]["mae"][1]
                    - metrics["stratified_ordinary"]["mae"][1],
                    fallback_50=metrics["stratified_adjusted"]["fallback"][1],
                )
        assoc = spearmanr(
            [v["distance_from_source_Ha_fraction"] for v in rows.values()],
            [v["excess_adjusted_mae"] for v in rows.values()],
        )
        output[label] = dict(
            rows=rows,
            accepted_Ha_fraction=summary([v["accepted_Ha_fraction"] for v in rows.values()]),
            rank_correlation=float(assoc.statistic),
            fallback_50=sum(v["fallback_50"] for v in rows.values()),
        )
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, default=DATA)
    p.add_argument("--out", type=Path, default=DATA)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    result = dict(physical=lines(a.source_dir), estimator_transfer=shift(a.source_dir))
    save_json(a.out / "diagnostics.json", result)
    print(result["physical"]["conditional_noise_dex"])
    print(
        [
            (k, v["accepted_Ha_fraction"]["median"], v["rank_correlation"])
            for k, v in result["estimator_transfer"].items()
        ]
    )
