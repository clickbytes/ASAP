"""Run all post hoc baselines and write aggregate JSON (no per-galaxy rows).

python -B analysis/p0143/nebular/run.py --out-dir <dir outside the repo>
"""
import argparse
import hashlib
import json
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from common import (BLOCKS, FRACTIONS, POLICIES, SLOPE, Host, budgets, d_original, expand,
                    load_fields, merge_fields)
from spaxels import field_cells, host_planes, reference_variants, select

REFERENCE_POLICIES = ("area_variance", "r_variance", "proportional_radial", "uniform",
                      "pps_r_horvitz_thompson", "pps_r_unweighted", "top_r", "top_area")
PIXEL_POLICIES = ("area_variance", "r_variance", "proportional_radial", "uniform",
                  "pps_r_unweighted", "top_r", "top_area", "most_central")


def nanmean(x, axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(x, axis=axis)


def policy_job(job):
    v, seed, reps = job
    host, st = Host(v, seed), v["statistics"]
    reference = d_original(st.sum(0))
    ranked = set(host.ranked)
    out = {}
    for name in POLICIES:
        error = np.full((reps, 3), np.nan)
        share = np.zeros((3, 3))  # at 50%: Halpha, eligible spaxels, footprint pixels
        visits = np.zeros(3)
        for rep in range(reps):
            for b, n in enumerate(budgets(len(st))):
                if name in ranked and rep:
                    error[rep, b] = error[0, b]
                    continue
                sel, totals = host.select(name, rep, n)
                error[rep, b] = d_original(totals(st)) - reference
        n = budgets(len(st))[1]
        draws = 1 if name in ranked else reps
        rows = []
        for rep in range(draws):
            sel, _ = host.select(name, rep, n)
            rows.append([st[sel, 2].sum() / st[:, 2].sum(),
                         v["eligible"][sel].sum() / v["eligible"].sum(),
                         v["area"][sel].sum() / v["area"].sum()])
            visits += np.bincount(v["stratum"][sel], minlength=3) / len(sel) / draws
        share = np.mean(rows, axis=0)
        out[name] = dict(mae=nanmean(np.abs(error), 0), valid=np.isfinite(error).mean(0),
                         signed=float(nanmean(error[:, 1])), share=share, visits=visits)
    return out


def pixel_job(job):
    """Same order and estimator, stopped at half of the footprint pixels instead of half of fields."""
    v, seed, reps = job
    host, st = Host(v, seed), v["statistics"]
    reference = d_original(st.sum(0))
    out = {}
    for name in PIXEL_POLICIES:
        error, fraction = [], []
        for rep in range(1 if name in host.ranked else reps):
            if name in host.ranked:
                seq = host.ranked[name]
            elif name == "uniform":
                seq = np.random.default_rng(seed + [rep, 3]).permutation(len(st))
            elif name == "pps_r_unweighted":
                keys = np.random.default_rng(seed + [rep, 4]).exponential(size=len(st))
                seq = np.argsort(keys / np.maximum(v["r_light"], 1e-12))
            else:
                seq = host.select(name, rep, len(st))[0]
            n = max(3, int(np.searchsorted(np.cumsum(v["area"][seq]), 0.5 * v["area"].sum())) + 1)
            sel = seq[:n]
            if name in ("area_variance", "r_variance", "proportional_radial"):
                total = expand(st, v["stratum"], sel)
            else:
                total = st[sel].sum(0)
            error.append(d_original(total) - reference)
            fraction.append(n / len(st))
        out[name] = dict(mae=float(nanmean(np.abs(error))), field_fraction=float(np.mean(fraction)),
                         valid=float(np.isfinite(error).mean()))
    return out


def reference_job(job):
    """Alternative reference weights, correlations, flux noise and calibration."""
    v, seed, reps, planes = job
    flux, ivar, x, y, shape = select(planes)
    cell = field_cells(v, flux, x, y, shape)
    st, r, a = v["statistics"], v["r_light"], v["area"]
    rng = np.random.default_rng(seed + [99])
    total = flux.sum(0)
    weight = flux[:, 2] / total[2]
    q = np.log10((flux[:, 1] / flux[:, 0]) / (flux[:, 3] / flux[:, 2]))
    noisy = np.clip(flux + rng.standard_normal((300,) + flux.shape) / np.sqrt(ivar), 1e-6, None)
    s = noisy.sum(1)
    qn = np.log10((noisy[:, :, 1] / noisy[:, :, 0]) / (noisy[:, :, 3] / noisy[:, :, 2]))
    dn = -SLOPE * np.log10((s[:, 1] / s[:, 0]) / (s[:, 3] / s[:, 2])) \
        + SLOPE * (noisy[:, :, 2] * qn).sum(1) / s[:, 2]
    info = dict(
        D=v["D"], noise_sd=float(dn.std()), noise_shift=float(dn.mean() - v["D"]),
        D_equal=float(-SLOPE * np.log10((total[1] / total[0]) / (total[3] / total[2]))
                      + SLOPE * q.mean()),
        D_n2=float(0.462 * (np.log10(total[3] / total[2])
                            - (weight * np.log10(flux[:, 3] / flux[:, 2])).sum())),
        rho_r_halpha=float(spearmanr(r, st[:, 2])[0]), rho_area_halpha=float(spearmanr(a, st[:, 2])[0]),
        rho_r_area=float(spearmanr(r, a)[0]), matched=cell is not None,
        spaxel_count_matches=bool(len(flux) == v["eligible"].sum()),
    )
    mae = {}
    if cell is not None:
        host = Host(v, seed)
        n = budgets(len(st))[1]
        for label, (stats, value) in reference_variants(v, flux, cell).items():
            full = value(stats.sum(0))
            mae[label] = {}
            for name in REFERENCE_POLICIES:
                draws = 1 if name in host.ranked else reps
                err = [value(host.select(name, rep, n)[1](stats)) - full for rep in range(draws)]
                mae[label][name] = float(nanmean(np.abs(err)))
    return info, mae


def bootstrap(x, seed=1, draws=10000):
    x = x[np.isfinite(x)]
    idx = np.random.default_rng(seed).integers(0, len(x), (draws, len(x)))
    return np.quantile(x[idx].mean(1), [.025, .975]).tolist()


def summarize(results):
    mae = {p: np.array([h[p]["mae"] for h in results]) for p in POLICIES}
    table = {}
    for p in POLICIES:
        row = dict(
            mae=[float(nanmean(mae[p][:, b])) for b in range(3)],
            hosts_with_estimate=[int(np.isfinite(mae[p][:, b]).sum()) for b in range(3)],
            valid_episode_fraction=[float(np.mean([h[p]["valid"][b] for h in results]))
                                    for b in range(3)],
            signed_error_50=float(nanmean([h[p]["signed"] for h in results])),
            median_host_mae_50=float(np.nanmedian(mae[p][:, 1])),
        )
        share = np.mean([h[p]["share"] for h in results], axis=0)
        row.update(halpha_share_50=float(share[0]), eligible_spaxel_share_50=float(share[1]),
                   footprint_share_50=float(share[2]),
                   visit_share_by_radial_stratum_50=np.mean(
                       [h[p]["visits"] for h in results], axis=0).tolist())
        for ref in ("r_variance", "area_variance"):
            d = mae[p][:, 1] - mae[ref][:, 1]
            row["minus_" + ref + "_50"] = dict(
                mean=float(nanmean(d)), ci95=bootstrap(d),
                hosts_better=int((d < 0).sum()))
        table[p] = row
    return table


def frozen_check(root, block):
    """Recompute headline MAE from committed traces and compare with committed JSON."""
    base = root / "results" / "nebulae" / block
    saved = json.loads((base / "legacy.json").read_bytes())
    out = {}
    with np.load(base / "legacy-traces.npz", allow_pickle=False) as traces:
        for arm in ("area", "r_light", "stratified", "shuffled_r"):
            value = np.mean([nanmean(np.abs(traces[h + "__" + arm + "_error"][:, 1]))
                             for h in saved["hosts"]])
            assert abs(value - saved["performance"]["0.5"]["mean_mae"][arm]) < 1e-12
            out[arm] = float(value)
    return out


def median(rows, key):
    return float(np.median([r[key] for r in rows]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--reps", type=int, default=100)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    root = args.repo_root.resolve()
    out = dict(status="post hoc exploratory; no frozen gate is changed", reps=args.reps,
               budgets=list(FRACTIONS), bootstrap=dict(seed=1, draws=10000, unit="galaxy"),
               inputs={}, blocks={})
    with ProcessPoolExecutor(args.jobs) as pool:
        for bi, block in enumerate(BLOCKS):
            base = root / "results" / "nebulae" / block
            for name in ("legacy-fields.json", "manga-spaxels.npz", "legacy.json",
                         "legacy-traces.npz"):
                rel = (base / name).relative_to(root).as_posix()
                out["inputs"][rel] = hashlib.sha256((base / name).read_bytes()).hexdigest()
            fields = load_fields(root, block)
            entry = dict(hosts=len(fields), frozen_mae_50_reproduced=frozen_check(root, block),
                         widths={})
            for width in (8, 16):
                hosts = list(fields.values())
                if width == 16:
                    hosts = [merge_fields(v) for v in hosts]
                    hosts = [v for v in hosts if len(v["stratum"]) >= 8]
                jobs = [(v, [bi, width, i], args.reps) for i, v in enumerate(hosts)]
                entry["widths"][str(width)] = dict(
                    hosts=len(jobs), policies=summarize(list(pool.map(policy_job, jobs))))
                pixels = list(pool.map(pixel_job, jobs))
                table = {}
                for p in PIXEL_POLICIES:
                    table[p] = {k: float(nanmean([h[p][k] for h in pixels])) for k in pixels[0][p]}
                    for ref in ("uniform", "area_variance"):
                        d = np.array([h[p]["mae"] - h[ref]["mae"] for h in pixels])
                        table[p]["minus_" + ref] = dict(mean=float(nanmean(d)), ci95=bootstrap(d))
                entry["widths"][str(width)]["half_footprint_pixels"] = table
            with np.load(base / "manga-spaxels.npz") as archive:
                jobs = [(v, [bi, 8, i], args.reps, host_planes(archive, h))
                        for i, (h, v) in enumerate(fields.items())]
            rows = list(pool.map(reference_job, jobs))
            info = [r[0] for r in rows]
            maes = [r[1] for r in rows if r[1]]
            entry["reference_variants_mae_50"] = dict(
                hosts=len(maes),
                **{label: {p: float(nanmean([m[label][p] for m in maes]))
                           for p in REFERENCE_POLICIES} for label in maes[0]})
            entry["diagnostics"] = dict(
                median_within_host_spearman={k: median(info, "rho_" + k)
                                             for k in ("r_halpha", "area_halpha", "r_area")},
                median_D={k: median(info, k) for k in ("D", "D_equal", "D_n2")},
                hosts_D_negative={k: int(sum(r[k] < 0 for r in info))
                                  for k in ("D", "D_equal", "D_n2")},
                independent_spaxel_flux_noise=dict(
                    median_sd_D=median(info, "noise_sd"),
                    mean_sd_D=float(np.mean([r["noise_sd"] for r in info])),
                    mean_shift_D=float(np.mean([r["noise_shift"] for r in info]))),
                hosts_fields_rebuilt=int(sum(r["matched"] for r in info)),
                hosts_spaxel_count_identical=int(sum(r["spaxel_count_matches"] for r in info)))
            out["blocks"][block] = entry
    args.out_dir.mkdir(parents=True, exist_ok=True)
    target = args.out_dir / "nebular-baselines.json"
    target.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    print(target)


if __name__ == "__main__":
    main()
