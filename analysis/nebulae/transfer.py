"""Reproduce the two P-0007 host-level transfer endpoints."""

import argparse
from collections import Counter
import json
from pathlib import Path
import re

from astropy.coordinates import SkyCoord
from astropy.io import fits
import numpy as np

from catalog import DATA, components, in_domain, load_catalog, o3n2
from policy import bootstrap_hosts
from run import save_json
from transfer_sources import CACHE, digest


MANGA_LINES = ("Hb-4862", "OIII-5008", "Ha-6564", "NII-6585", "SII-6718", "SII-6732")
CALIFA_LINES = ("hb4861", "oiii5006", "ha6562", "nii6583")


def mean_ci(hosts):
    d = np.array([s["D"] for s in hosts.values()])
    if not len(d):
        return dict(n_hosts=0, sign_gate="insufficient")
    draws = bootstrap_hosts(len(d), seed=27071)
    ci = np.quantile(np.median(d[draws], axis=1), [0.025, 0.975])
    return dict(
        n_hosts=len(d),
        n_elements=sum(h["n"] for h in hosts.values()),
        negative=int((d < 0).sum()),
        median_signed=float(np.median(d)),
        ci95=ci.tolist(),
        sign_gate=(
            "insufficient"
            if len(d) < 20
            else "negative"
            if ci[1] < 0
            else "positive"
            if ci[0] > 0
            else "unresolved"
        ),
    )


def collect_manga(cache, manifest, archive):
    data = {}
    headers = {}
    by_name = {s["file"]: s for s in manifest["files"]}
    for target in manifest["targets"]:
        h = target["plateifu"]
        row = next(s for s in by_name.values() if s["file"].startswith("manga-" + h + "-MAPS"))
        if "sha256" not in row:
            headers[h] = dict(status=row["status"])
            continue
        path = cache / row["file"]
        if digest(path) != row["sha256"]:
            raise ValueError(f"{h}: wrong source checksum")
        with fits.open(path, memmap=False) as ff:
            if ff[0].header["PLATEIFU"] != h:
                raise ValueError(f"{h}: wrong target")
            headers[h] = dict(dapqual=ff[0].header["DAPQUAL"])
            for name in (
                "EMLINE_GFLUX",
                "EMLINE_GFLUX_IVAR",
                "EMLINE_GFLUX_MASK",
                "EMLINE_GEW",
                "EMLINE_GEW_MASK",
            ):
                hdu = ff[name]
                index = {
                    v.strip(): int(k[1:]) - 1
                    for k, v in hdu.header.items()
                    if re.fullmatch(r"C\d+", k)
                }
                wanted = MANGA_LINES if "GFLUX" in name else ("Ha-6564",)
                data[h + "__" + name] = np.asarray(hdu.data[[index[s] for s in wanted]])
    np.savez_compressed(archive, **data)
    return headers


def bpt(y, x, pole, numerator, intercept):
    with np.errstate(divide="ignore", invalid="ignore"):
        return (x < pole) & (y < numerator / (x - pole) + intercept)


def manga_measurements(planes, ew_min=6, sulfur=True):
    flux = planes["EMLINE_GFLUX"].reshape(6, -1).T.astype(float)
    ivar = planes["EMLINE_GFLUX_IVAR"].reshape(6, -1).T.astype(float)
    mask = planes["EMLINE_GFLUX_MASK"].reshape(6, -1).T
    ew = planes["EMLINE_GEW"].ravel()
    emask = planes["EMLINE_GEW_MASK"].ravel()
    lines = 6 if sulfur else 4
    f, iv = flux[:, :lines], ivar[:, :lines]
    keep = np.all(
        (mask[:, :lines] == 0) & np.isfinite(f) & np.isfinite(iv) & (f > 0) & (iv > 0), axis=1
    )
    cuts = {"grid_pixels": len(f), "valid_flux": int(keep.sum())}
    keep &= np.all(f * np.sqrt(np.maximum(iv, 0)) >= 5, axis=1)
    cuts["line_snr"] = int(keep.sum())
    keep &= (emask == 0) & np.isfinite(ew) & (ew > ew_min)
    cuts["ew"] = int(keep.sum())
    hb, o, ha, n, s1, s2 = flux.T
    with np.errstate(divide="ignore", invalid="ignore"):
        y = np.log10(o / hb)
        keep &= bpt(y, np.log10(n / ha), 0.05, 0.61, 1.3)
        if sulfur:
            keep &= bpt(y, np.log10((s1 + s2) / ha), 0.32, 0.72, 1.30)
    cuts["BPT"] = int(keep.sum())
    keep &= in_domain(o3n2(flux[:, :4]))
    cuts["domain"] = int(keep.sum())
    return cuts, flux[:, :4], keep


def manga_host(planes, ew_min=6, sulfur=True, equal=False):
    cuts, flux, keep = manga_measurements(planes, ew_min, sulfur)
    measure = components(flux[keep], equal_weights=equal) if keep.sum() >= 30 else None
    return cuts, measure


def manga_test(archive, targets):
    options = dict(
        primary={},
        EW3={"ew_min": 3},
        EW14={"ew_min": 14},
        equal={"equal": True},
        no_SII={"sulfur": False},
    )
    res = {k: dict(hosts={}, cutflow={}, excluded={}) for k in options}
    with np.load(archive) as npz:
        for target in targets:
            h = target["plateifu"]
            planes = {
                key.split("__", 1)[1]: npz[key] for key in npz.files if key.startswith(h + "__")
            }
            for k, kw in options.items():
                cut, v = manga_host(planes, **kw)
                res[k]["cutflow"][h] = cut
                if v is None:
                    res[k]["excluded"][h] = "fewer than 30 spaxels or invalid integrated O3N2"
                else:
                    res[k]["hosts"][h] = v
    for k, item in res.items():
        item["summary"] = mean_ci(item["hosts"])
        common = sorted(set(item["hosts"]) & set(res["primary"]["hosts"]))
        item["paired_to_primary"] = dict(
            hosts=len(common),
            median_change_dex=float(
                np.median([item["hosts"][h]["D"] - res["primary"]["hosts"][h]["D"] for h in common])
            ),
        )
    return res


def canonical(name):
    return re.sub(r"^(NGC|IC|UGC|MESSIER|M)0+(\d)", r"\1\2", re.sub(r"[\s_]", "", name.upper()))


def califa_test(cache, manifest):
    combined = cache / manifest["combined"]["file"]
    if digest(combined) != manifest["combined"]["sha256"]:
        raise ValueError("Wrong eCALIFA combined file")
    with fits.open(combined) as f:
        all_ids = set(str(r).strip() for r in f[1].data["hiiregid"])
    ph = load_catalog(DATA / "phangs-dr11.fits.gz")
    names = np.unique(ph["GAL_NAME"])
    phnames = {canonical(h) for h in names}
    phnames.update(
        {
            "M74",
            "M61",
            "M66",
            "M95",
            "M99",
            "M100",
            "MESSIER74",
            "MESSIER61",
            "MESSIER66",
            "MESSIER95",
            "MESSIER99",
            "MESSIER100",
        }
    )
    coords = SkyCoord(
        [np.median(ph["RAJ2000"][ph["GAL_NAME"] == h]) for h in names],
        [np.median(ph["DECJ2000"][ph["GAL_NAME"] == h]) for h in names],
        unit="deg",
    )
    measurements, cuts, excluded = {}, {}, {}
    for host, row in manifest["hosts"].items():
        if canonical(host) in phnames:
            excluded[host] = "PHANGS name or alias"
            continue
        if "sha256" not in row:
            excluded[host] = row["status"]
            continue
        path = cache / "ecalifa" / row["file"]
        if digest(path) != row["sha256"]:
            raise ValueError(f"{host}: eCALIFA checksum")
        with fits.open(path, memmap=False) as ff:
            t = ff[1].data
            ids = np.array([str(s).strip() for s in t["hiiregid"]])
            if len(np.unique(ids)) != len(ids):
                raise ValueError(f"{host}: duplicate region ID")
            keep = np.array([name in all_ids for name in ids])
            if keep.any():
                ra, dec = np.median(t["ra"][keep]), np.median(t["dec"][keep])
                if 0 <= ra < 360 and abs(dec) <= 90:
                    centre = SkyCoord(float(ra), float(dec), unit="deg")
                    if min(centre.separation(coords).degree) < 0.1:
                        excluded[host] = "within 0.1 deg of PHANGS centre"
                        continue
            flux = np.column_stack([t["flux" + line] for line in CALIFA_LINES])
            err = np.column_stack([t["e_flux" + line] for line in CALIFA_LINES])
            cut = {"raw_table": len(t), "published_region_ids": int(keep.sum())}
            keep &= np.all(
                np.isfinite(flux) & np.isfinite(err) & (err > 0) & (flux >= 5 * err), axis=1
            )
            cut["line_snr"] = int(keep.sum())
            keep &= in_domain(o3n2(flux))
            cut["domain"] = int(keep.sum())
            v = components(flux[keep]) if keep.sum() >= 30 else None
            cuts[host] = cut
            if v is None:
                excluded[host] = "fewer than 30 regions or invalid integrated O3N2"
            else:
                measurements[host] = v
    return dict(
        hosts=measurements,
        cutflow=cuts,
        excluded=excluded,
        exclusion_counts=dict(Counter(excluded.values())),
        summary=mean_ci(measurements),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=CACHE)
    p.add_argument("--out", type=Path, default=DATA)
    p.add_argument("--branch", choices=("manga", "califa"), required=True)
    p.add_argument("--source-dir", type=Path, default=DATA)
    p.add_argument(
        "--extract", action="store_true", help="Re-extract MaNGA spaxel planes from verified MAPS"
    )
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.branch == "manga":
        manifest = json.loads((args.source_dir / "transfer-sources.json").read_bytes())
        archive = args.source_dir / "manga-spaxels.npz"
        if args.extract:
            archive = args.out / "manga-spaxels.npz"
            headers = collect_manga(args.cache, manifest, archive)
            save_json(args.out / "manga-quality.json", headers)
        test = manga_test(archive, manifest["targets"])
        print(test["primary"]["summary"])
    else:
        manifest = json.loads((args.source_dir / "califa-sources.json").read_bytes())
        test = califa_test(args.cache, manifest)
        print(test["summary"])
    save_json(args.out / (args.branch + "-transfer.json"), test)
