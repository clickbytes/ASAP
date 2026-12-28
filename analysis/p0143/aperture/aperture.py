"""Fibre-aperture term from MaNGA DR17 maps (exploratory, post hoc). Writes aggregates only."""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits

COSMO = FlatLambdaCDM(H0=70, Om0=0.3)
LINES = ("Hb-4862", "OIII-5008", "Ha-6564", "NII-6585")
SDSS = {"o3n2": -0.049, "n2": -0.016}
MANGA_FWHM, SDSS_FWHM = 2.5, 1.4  # arcsec, nominal assumptions


def load(path):
    with fits.open(path, memmap=False) as h:
        hdr = h["EMLINE_GFLUX"].header
        idx = {v.strip(): int(k[1:]) - 1 for k, v in hdr.items() if re.fullmatch(r"C\d+", k)}
        take = [idx[n] for n in LINES]
        flux, ivar, mask = (np.array(h["EMLINE_GFLUX" + s].data[take], float if s != "_MASK" else np.int64)
                            for s in ("", "_IVAR", "_MASK"))
        x, y = np.array(h["SPX_SKYCOO"].data, float)
        plate = h[0].header["PLATEIFU"]
    good = np.all((mask == 0) & np.isfinite(flux) & np.isfinite(ivar) & (ivar > 0), axis=0)
    step = np.median(np.abs(np.diff(x, axis=1)))
    return plate, flux, ivar, good, x, y, step


def aperture(gal, radius):
    """Summed line fluxes, errors and covered fraction of a circle of radius arcsec."""
    _, flux, ivar, good, x, y, step = gal
    near = np.hypot(x, y) < radius + step
    off = (np.arange(10) + 0.5) / 10 * step - step / 2
    dx, dy = np.meshgrid(off, off)
    w = (np.hypot(x[near][:, None] + dx.ravel(), y[near][:, None] + dy.ravel()) <= radius).mean(1)
    g = good[near]
    cover = float((w * g).sum() * step**2 / (np.pi * radius**2))
    f = (flux[:, near][:, g] * w[g]).sum(1)
    e = np.sqrt((w[g] ** 2 / ivar[:, near][:, g]).sum(1))
    return f, e, cover


def abundances(f, e, snr):
    if not np.all(f > 0) or not np.all(f >= snr * e):
        return None
    hb, o3, ha, n2 = f
    x, y = np.log10(n2 / ha), np.log10(o3 / hb)
    q = y - x
    if not (x < 0.05 and y < 0.61 / (x - 0.05) + 1.3 and -1.1 < q < 1.7):
        return None
    return {"o3n2": 8.533 - 0.214 * q, "n2": 8.743 + 0.462 * x}


def summary(d, seed=137):
    d = np.asarray(d)
    if len(d) < 3:
        return {"n": len(d)}
    draw = d[np.random.default_rng(seed).integers(len(d), size=(10000, len(d)))]
    ci = lambda v: np.quantile(v, [0.025, 0.975]).tolist()
    return {"n": len(d), "median": float(np.median(d)), "median_ci95": ci(np.median(draw, axis=1)),
            "mean": float(d.mean()), "mean_ci95": ci(draw.mean(1)), "negative": int((d < 0).sum())}


def reweighted(d, keys, weights, seed=137):
    """Class-weighted mean over occupied SDSS classes; hosts resampled, empty classes renormalised."""
    occupied = sorted({k for k in keys if k in weights})
    if not occupied:
        return {"n": 0}
    code = np.array([occupied.index(k) if k in weights else -1 for k in keys])
    d = np.asarray(d)[code >= 0]
    code = code[code >= 0]
    w = np.array([weights[k] for k in occupied])
    if len(d) < 5:  # too few hosts: a mean would expose a single galaxy value
        return {"n": len(d), "classes": len(occupied), "sdss_weight_covered": float(w.sum())}

    def stat(i):
        num = np.bincount(code[i], d[i], len(occupied))
        den = np.bincount(code[i], minlength=len(occupied))
        ok = den > 0
        return float(w[ok] @ (num[ok] / den[ok]) / w[ok].sum())

    rng = np.random.default_rng(seed)
    boot = [stat(rng.integers(len(d), size=len(d))) for _ in range(5000)]
    return {"n": len(d), "classes": len(occupied), "sdss_weight_covered": float(w.sum()),
            "mean": stat(np.arange(len(d))), "mean_ci95": np.quantile(boot, [0.025, 0.975]).tolist()}


def evaluate(gals, meta, small_kpc, large_kpc, small_add=0.0, large_add=0.0, cover=0.9, snr=3):
    rows, cut = [], {"maps": len(gals), "covered": 0, "star_forming_both": 0}
    for gal in gals:
        m = meta[gal[0]]
        arcsec = COSMO.arcsec_per_kpc_proper(m["z"]).value
        ap = [aperture(gal, np.hypot(k * arcsec, add)) for k, add in ((small_kpc, small_add), (large_kpc, large_add))]
        if min(a[2] for a in ap) < cover:
            continue
        cut["covered"] += 1
        v = [abundances(a[0], a[1], snr) for a in ap]
        if None in v:
            continue
        cut["star_forming_both"] += 1
        rows.append((m, {k: v[1][k] - v[0][k] for k in SDSS}))
    return rows, cut


def report(rows, cut, weights, detail):
    out = {"cuts": cut}
    for key, sdss in SDSS.items():
        d = np.array([r[1][key] for r in rows])
        s = summary(d)
        if "median" in s:
            s["fraction_of_sdss"] = {k: s[k] / sdss for k in ("median", "mean")}
            s["fraction_of_sdss"]["mean_ci95"] = sorted(v / sdss for v in s["mean_ci95"])
        if detail:
            matched = [(r[0], v) for r, v in zip(rows, d) if r[0].get("mass") is not None]
            for name in ("mass", "d4000"):
                if len(matched) >= 6:
                    cutv = float(np.median([m[name] for m, _ in matched]))
                    s["by_" + name] = {"split": cutv,
                                       "low": summary([v for m, v in matched if m[name] <= cutv]),
                                       "high": summary([v for m, v in matched if m[name] > cutv])}
            s["sdss_mass_range_10_to_11"] = summary([v for m, v in matched if 10 <= m["mass"] < 11])
            s["sdss_class_weighted"] = reweighted([v for _, v in matched], [m["class"] for m, _ in matched], weights)
            r = s["sdss_class_weighted"]
            if "mean" in r:
                r["fraction_of_sdss"] = r["mean"] / sdss
        out[key] = s
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--maps", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[3])
    ap.add_argument("--fits", type=Path, help="directory with the pinned astroML SDSS tables")
    a = ap.parse_args()
    sys.path.insert(0, str(a.repo / "analysis/p0143"))
    import lib

    fdir = a.fits or lib.default_fits_dir()
    cat = lib.read_catalogue(fdir)
    d, registry = lib.replay_table(a.repo, cat)
    sizes = registry.groupby(["mass_bin", "d_bin"]).n.sum()
    weights = {k: float(v) for k, v in (sizes / sizes.sum()).items()}
    member = np.array([k in weights for k in zip(lib.bins(d.lgm_tot_p50, .25), lib.bins(d.d4000, .1))])
    z = {"near": float(d.z[member & (d.z > .02) & (d.z < .06)].median()),
         "far": float(d.z[member & (d.z >= .14) & (d.z < .22)].median())}
    scale = {k: 1 / COSMO.arcsec_per_kpc_proper(v).value for k, v in z.items()}  # kpc per arcsec
    radii = {"sdss": (1.5 * scale["near"], 1.5 * scale["far"]),
             "desi": (0.75 * scale["near"], 0.75 * scale["far"]),
             "rounded_sdss": (1.2, 4.5), "rounded_desi": (0.6, 2.3)}  # sensitivity: radii in the request

    manifest = json.loads((a.repo / "results/nebulae/feedback/transfer-sources.json").read_text())
    meta = {t["plateifu"]: dict(t) for t in manifest["targets"] if 0.02 < t["z"] < 0.06}
    pins = {f["file"]: f.get("sha256") for f in manifest["files"]}
    gals = []
    for path in sorted(a.maps.glob("manga-*-MAPS-*.fits.gz")):
        if hashlib.sha256(path.read_bytes()).hexdigest() != pins.get(path.name):
            raise ValueError(f"{path.name}: checksum differs from the manifest")
        g = load(path)
        if g[0] in meta:
            gals.append(g)

    sc = SkyCoord(cat["ra"] * u.deg, cat["dec"] * u.deg)
    ok = (cat["lgm_tot_p50"] > 6) & (cat["d4000"] > 0.5) & (cat["d4000"] < 3)
    matched = 0
    for g in gals:
        m = meta[g[0]]
        sep = sc.separation(SkyCoord(m["ra"] * u.deg, m["dec"] * u.deg)).arcsec
        sep[~ok] = np.inf
        i = int(np.argmin(sep))
        if sep[i] < 2 and abs(cat["z"][i] - m["z"]) < 0.002:
            matched += 1
            m["mass"], m["d4000"] = float(cat["lgm_tot_p50"][i]), float(cat["d4000"][i])
            m["class"] = (int(lib.bins(np.array([m["mass"]]), .25)[0]), int(lib.bins(np.array([m["d4000"]]), .1)[0]))
        else:
            m["class"] = None

    out = {"label": "exploratory post hoc; development data; not additive decomposition",
           "sign": "large minus small aperture, dex", "sdss_contrast": SDSS, "median_z": z,
           "radius_kpc": radii, "n_maps": len(gals), "n_sdss_matched": matched,
           "median_manga_z": float(np.median([meta[g[0]]["z"] for g in gals]))}
    for name, (s, l) in radii.items():
        half = MANGA_FWHM / 2
        variants = {"primary": {}, "near_enlarged_manga_psf": {"small_add": half},
                    "both_enlarged": {"small_add": half, "large_add": SDSS_FWHM / 2},
                    "coverage_0.5": {"cover": 0.5}, "no_snr_cut": {"snr": 0}}
        out[name] = {v: report(*evaluate(gals, meta, s, l, **kw), weights, v in ("primary", "near_enlarged_manga_psf"))
                     for v, kw in variants.items()}
    have = [m for m in meta.values() if m.get("mass") is not None]
    out["matched_mass"] = {"median": float(np.median([m["mass"] for m in have])),
                           "n_10_to_11": sum(10 <= m["mass"] < 11 for m in have),
                           "n_in_sdss_classes": sum(m["class"] in weights for m in have)}
    a.out_dir.mkdir(parents=True, exist_ok=True)
    (a.out_dir / "aperture-term.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
