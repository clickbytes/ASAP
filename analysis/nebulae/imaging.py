"""Transfer a survey-sampling estimator and a PHANGS-trained policy to MaNGA."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from catalog import (
    DATA,
    aggregate_fields,
    angular_offsets,
    distortion,
    load_catalog,
    parent_mask,
    select,
)
from policy import BUDGETS, POWERS, REPEATS, bootstrap_hosts, random_stream, replay
from run import save_json
from transfer import manga_measurements
from transfer_sources import CACHE, digest


@dataclass
class Galaxy:
    fields: object
    proxy: np.ndarray
    d: float
    perm: np.ndarray
    draws: np.ndarray
    costs: np.ndarray


def galaxy(label, width, x, y, radii, good, flux):
    fields, cell = aggregate_fields(x, y, radii, good, flux, width)
    if len(fields.strata) < 8 or fields.eligible.sum() < 30:
        return None
    d = float(distortion(fields.totals.sum(axis=0)))
    if not np.isfinite(d):
        return None
    proxy = np.bincount(cell, weights=flux[:, 2], minlength=len(fields.strata))
    if not np.all(np.isfinite(proxy) & (proxy > 0)):
        raise ValueError(f"{label}: invalid Hα imaging proxy")
    perm, draws = random_stream(label, width, len(proxy))
    costs = np.maximum(3, np.ceil(np.array(BUDGETS) * len(proxy)).astype(int))
    return Galaxy(fields, proxy, d, perm, draws, costs)


def read_phangs():
    t = load_catalog(DATA / "phangs-dr11.fits.gz")
    parent = parent_mask(t)
    good, flux, _ = select(t)
    galaxies = {}
    for h in np.unique(t["GAL_NAME"]):
        m = parent & (t["GAL_NAME"] == h)
        x, y = angular_offsets(t["RAJ2000"][m], t["DECJ2000"][m])
        g = galaxy(h, 60, x, y, t["DEPROJ_R_REFF"][m], good[m], flux[m])
        if g is not None:
            galaxies[str(h)] = g
    return galaxies


def extract_radii(cache, source, out):
    manifest = json.loads((source / "transfer-sources.json").read_bytes())
    maps = [v for v in manifest["files"] if "-MAPS-" in v["file"] and "sha256" in v]
    radii = {}
    for row in maps:
        path = cache / row["file"]
        if digest(path) != row["sha256"]:
            raise ValueError(path)
        with fits.open(path, memmap=False) as ff:
            ext = ff["SPX_ELLCOO"]
            if ext.header["C2"].strip() != "R/Re":
                raise ValueError(path)
            radii[ff[0].header["PLATEIFU"]] = ext.data[1]
    np.savez_compressed(out, **radii)


def read_manga(source, radii_path):
    galaxies, excluded = {}, {}
    with np.load(source / "manga-spaxels.npz") as npz, np.load(radii_path) as radii:
        for h in sorted(radii.files):
            planes = {
                key.split("__", 1)[1]: npz[key] for key in npz.files if key.startswith(h + "__")
            }
            _, flux, good = manga_measurements(planes)
            ha = flux[:, 2]
            ivar = planes["EMLINE_GFLUX_IVAR"][2].ravel()
            rr = radii[h].ravel()
            parent = (
                (planes["EMLINE_GFLUX_MASK"][2].ravel() == 0)
                & np.isfinite(ha)
                & (ha > 0)
                & np.isfinite(ivar)
                & (ivar > 0)
                & (ha * np.sqrt(np.maximum(ivar, 0)) >= 3)
                & np.isfinite(rr)
                & (rr >= 0)
            )
            y, x = np.indices(radii[h].shape)
            x, y = x.ravel()[parent], y.ravel()[parent]
            g = None
            if parent.sum() and good[parent].sum() >= 30:
                g = galaxy(
                    "MaNGA-" + h,
                    8,
                    x - np.median(x),
                    y - np.median(y),
                    rr[parent],
                    good[parent],
                    flux[parent],
                )
            if g is not None:
                galaxies[h] = g
            else:
                excluded[h] = dict(
                    parent_pixels=int(parent.sum()), accepted=int(good[parent].sum())
                )
    return galaxies, excluded


def estimate_sequence(g, seq, model, uniform=False):
    """Ordinary and difference estimates on the exact same observed fields."""
    sizes = np.bincount(g.fields.strata, minlength=3)
    r, n = seq.shape
    ordinary = np.full((r, n), np.nan)
    adjusted = ordinary.copy()
    fallback = np.zeros((r, n), bool)
    count = np.zeros((r, 3))
    sums = np.zeros((r, 3, 5))
    residuals = np.zeros_like(sums)
    rows = np.arange(r)
    for t, chosen in enumerate(seq.T):
        h = g.fields.strata[chosen]
        count[rows, h] += 1
        sums[rows, h] += g.fields.totals[chosen]
        residuals[rows, h] += g.fields.totals[chosen] - model[chosen]
        if uniform:
            weights = np.full_like(count, n / (t + 1))
        elif t >= 2:
            weights = sizes / count
        else:
            continue
        ordinary[:, t] = distortion((sums * weights[:, :, None]).sum(axis=1))
        estimate = distortion(model.sum(axis=0) + (residuals * weights[:, :, None]).sum(axis=1))
        fallback[:, t] = ~np.isfinite(estimate)
        adjusted[:, t] = np.where(fallback[:, t], ordinary[:, t], estimate)
    for matrix in (ordinary, adjusted):
        np.testing.assert_allclose(matrix[:, -1], g.d, rtol=0, atol=1e-10)
    return ordinary, adjusted, fallback


def fit_beta(examples):
    return np.mean([g.fields.totals.sum(axis=0) / g.proxy.sum() for g in examples.values()], axis=0)


def tune(examples):
    losses = []
    for h, g in examples.items():
        beta = fit_beta({k: v for k, v in examples.items() if k != h})
        model = g.proxy[:, None] * beta
        per_power = []
        for power in POWERS:
            _, _, y = replay(g.fields, g.perm, g.draws, "adaptive", power, model)
            per_power.append(np.nanmean(np.abs(y[:, g.costs[1] - 1] - g.d)))
        losses.append(per_power)
    means = np.mean(losses, axis=0)
    return POWERS[int(np.argmin(means))], means.tolist()


def evaluate(g, beta, power):
    pred = g.proxy[:, None] * beta
    metrics, traces = {}, {}
    for mode in ("uniform", "stratified", "adaptive"):
        seq, p, est = replay(
            g.fields, g.perm, g.draws, mode, power, pred if mode == "adaptive" else None
        )
        ordinary, adjusted, bad = estimate_sequence(g, seq, pred, uniform=mode == "uniform")
        targets = g.costs - 1
        if mode == "adaptive":
            np.testing.assert_allclose(
                est[:, targets], adjusted[:, targets], atol=1e-11, equal_nan=True
            )
        traces[mode + "_sequence"] = seq.astype(np.int16)
        traces[mode + "_conditional_p"] = p
        for label, y in (("ordinary", ordinary), ("adjusted", adjusted)):
            arm = mode + "_" + label
            errors = y[:, targets] - g.d
            metrics[arm] = dict(
                mae=np.nanmean(abs(errors), axis=0).tolist(),
                signed_error=np.nanmean(errors, axis=0).tolist(),
                valid=np.isfinite(errors).sum(axis=0).tolist(),
                fallback=(
                    bad[:, targets].sum(axis=0) if label == "adjusted" else np.zeros(3, int)
                ).tolist(),
            )
            traces[arm + "_error"] = errors
    return metrics, traces


def summarize(hosts):
    idx = bootstrap_hosts(len(hosts), seed=27081)
    arms = next(iter(hosts.values()))["metrics"].keys()
    results = {}
    for i, b in enumerate(BUDGETS):
        vals = {a: np.array([v["metrics"][a]["mae"][i] for v in hosts.values()]) for a in arms}
        comps = {}
        for label, a, c in (
            ("estimator", "stratified_ordinary", "stratified_adjusted"),
            ("policy", "stratified_adjusted", "adaptive_adjusted"),
        ):
            d = vals[a] - vals[c]
            ci = np.quantile(d[idx].mean(axis=1), [0.025, 0.975])
            valid = min(
                np.mean([v["metrics"][arm]["valid"][i] / REPEATS for v in hosts.values()])
                for arm in (a, c)
            )
            comps[label] = dict(
                difference=float(d.mean()),
                ci95=ci.tolist(),
                wins=int((d > 0).sum()),
                valid_fraction=float(valid),
                gate=(
                    "insufficient"
                    if valid < 0.95 or len(hosts) < 20
                    else "gain"
                    if ci[0] > 0
                    else "loss"
                    if ci[1] < 0
                    else "unresolved"
                ),
            )
        results[str(b)] = dict(
            mean_mae={a: float(v.mean()) for a, v in vals.items()}, comparisons=comps
        )
    return results


def run(source, out, radii_path):
    source_g = read_phangs()
    target_g, excluded = read_manga(source, radii_path)
    beta = fit_beta(source_g)
    power, risk = tune(source_g)
    result = dict(
        transfer_beta=beta.tolist(),
        transfer_power=power,
        training_risk_by_power=risk,
        excluded_manga=excluded,
        surveys={},
    )
    for survey, galaxies in (("PHANGS", source_g), ("MaNGA", target_g)):
        hosts, traces = {}, {}
        for h, g in galaxies.items():
            if survey == "PHANGS":
                fold = {k: v for k, v in source_g.items() if k != h}
                b = fit_beta(fold)
                gamma, _ = tune(fold)
            else:
                b, gamma = beta, power
            metrics, trace = evaluate(g, b, gamma)
            hosts[h] = dict(
                n_fields=len(g.proxy),
                n_eligible=int(g.fields.eligible.sum()),
                D=g.d,
                budgets=g.costs.tolist(),
                beta=b.tolist(),
                power=gamma,
                metrics=metrics,
            )
            traces.update({h + "__" + k: v for k, v in trace.items()})
            traces[h + "__field_proxy"] = g.proxy
            traces[h + "__field_xy"] = g.fields.xy
            traces[h + "__field_stratum"] = g.fields.strata
            traces[h + "__field_statistics"] = g.fields.totals
        result["surveys"][survey] = dict(hosts=hosts, performance=summarize(hosts))
        np.savez_compressed(out / ("imaging-" + survey + ".npz"), **traces)
    save_json(out / "imaging.json", result)
    print("Transfer power", power, "eligible targets", len(target_g))
    print(json.dumps(result["surveys"]["MaNGA"]["performance"]["0.5"], indent=1))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, default=DATA)
    p.add_argument("--out", type=Path, default=DATA)
    p.add_argument("--cache", type=Path, default=CACHE)
    p.add_argument("--extract-radii", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rp = args.source_dir / "manga-radius.npz"
    if args.extract_radii:
        rp = args.out / "manga-radius.npz"
        extract_radii(args.cache, args.source_dir, rp)
    run(args.source_dir, args.out, rp)
