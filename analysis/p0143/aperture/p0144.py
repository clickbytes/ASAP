"""P-0144: aperture term on MaNGA galaxies drawn from the SDSS matched classes.

roster: catalogue-only selection (no MAPS file opened). run: fetch the roster maps and score them.
Outputs hold aggregates, plate-IFU identifiers and checksums; no galaxy-level measurements.
"""
import argparse
import hashlib
import json
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits

DRPALL_SHA256 = "9d34371c157bf7d1b98eb389afd8553243af1f37f2efd2527d02fd8698d862b4"
MODE = "HYB10-MILESHC-MASTARSSP"
URL = ("https://data.sdss.org/sas/dr17/manga/spectro/analysis/v3_1_1/3.1.0/" + MODE
       + "/{p}/{i}/manga-{p}-{i}-MAPS-" + MODE + ".fits.gz")
MANIFESTS = ("transfer-sources.json", "holdout/transfer-sources.json", "feedback/transfer-sources.json")
RADII = (1.4360108379907328, 4.030229766981545)  # kpc, fixed from I-0137
CAP = 160


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def candidates(repo, drpall):
    """Eligible galaxies with their SDSS class, one row per MaNGA ID, in hash order."""
    sys.path.insert(0, str(repo / "analysis/p0143"))
    import lib

    if digest(drpall) != DRPALL_SHA256:
        raise ValueError("drpall differs from the pin")
    archive = repo / "results/sdss-sky/sdss-replay.zip"
    if digest(archive) != lib.ZIP_SHA256:
        raise ValueError("replay ZIP differs from the pin")
    with ZipFile(archive) as z:
        d = pd.read_csv(z.open("galaktyki.csv.gz"), compression="gzip")
        reg = pd.read_csv(z.open("wspolne-populacje.csv"))
    sizes = reg.groupby(["mass_bin", "d_bin"]).n.sum()
    weights = {(int(a), int(b)): float(v) for (a, b), v in (sizes / sizes.sum()).items()}
    keys = list(zip(lib.bins(d.lgm_tot_p50, .25).tolist(), lib.bins(d.d4000, .1).tolist()))
    keep = np.array([k in weights for k in keys]) & (d.z > .02).to_numpy() & (d.z < .06).to_numpy()
    s = d.loc[keep].reset_index(drop=True)
    skeys = [k for k, ok in zip(keys, keep) if ok]

    used = [t for m in MANIFESTS for t in json.loads((repo / "results/nebulae" / m).read_text())["targets"]]
    with fits.open(drpall, memmap=False) as h:
        t = h["MANGA"].data
        mid = np.char.strip(t["mangaid"].astype(str))
        plate = np.char.strip(t["plateifu"].astype(str))
        ok = ((t["drp3qual"] == 0) & (t["mngtarg1"] > 0) & (t["ifudesignsize"] >= 37)
              & (t["z"] > .02) & (t["z"] < .06) & (mid != "") & (mid != "NULL")
              & (t["objra"] >= 0) & (t["objra"] < 360) & (abs(t["objdec"]) <= 90))
        ra, dec, zz = (np.array(t[n][ok], float) for n in ("objra", "objdec", "z"))
        mid, plate = mid[ok], plate[ok]
    pos = SkyCoord(ra * u.deg, dec * u.deg)
    i, sep, _ = pos.match_to_catalog_sky(SkyCoord(s.ra.to_numpy() * u.deg, s.dec.to_numpy() * u.deg))
    _, usep, _ = pos.match_to_catalog_sky(SkyCoord([x["ra"] for x in used] * u.deg, [x["dec"] for x in used] * u.deg))
    old = {x["mangaid"].strip() for x in used} | {x["plateifu"] for x in used}
    bad_ids = {mid[k] for k in range(len(mid)) if usep[k].arcsec < 2 or mid[k] in old or plate[k] in old}
    rows = [dict(mangaid=str(mid[k]), plateifu=str(plate[k]), z=float(zz[k]), sdss=int(i[k]), cls=skeys[int(i[k])])
            for k in range(len(mid))
            if sep[k].arcsec < 2 and abs(s.z[int(i[k])] - zz[k]) < .002 and mid[k] not in bad_ids]
    rank = lambda v: hashlib.sha256(("P-0144|" + v).encode()).hexdigest()
    one, seen = [], set()
    for r in sorted(rows, key=lambda r: (rank(r["mangaid"]), rank(r["plateifu"]))):
        if r["mangaid"] not in one and r["sdss"] not in seen:
            one.append(r["mangaid"])
            seen.add(r["sdss"])
            yield r, weights


def roster(a):
    rows = list(candidates(a.repo, a.drpall))
    weights = rows[0][1]
    chosen = [r for r, _ in rows][:CAP]
    targets = [dict(plateifu=r["plateifu"], url=URL.format(p=r["plateifu"].split("-")[0], i=r["plateifu"].split("-")[1]))
               for r in chosen]
    a.roster.write_text(json.dumps({"protocol": "P-0144", "targets": targets}, indent=1) + "\n", newline="\n")
    occupied = {r["cls"] for r in chosen}
    print(json.dumps({"eligible": len(rows), "selected": len(chosen), "classes": len(occupied),
                      "weight_covered": sum(weights[k] for k in occupied)}))


def fetch(target, directory):
    path = directory / target["url"].rsplit("/", 1)[1]
    for attempt in range(3):
        try:
            if not path.exists():
                with urllib.request.urlopen(target["url"], timeout=60) as r:
                    body = r.read()
                part = path.with_suffix(".part")
                part.write_bytes(body)
                part.replace(path)
            with fits.open(path, memmap=False) as h:
                if h[0].header["PLATEIFU"] != target["plateifu"]:
                    raise ValueError("wrong target")
            return target["plateifu"], path, digest(path)
        except Exception as error:  # recorded; a missing target is never replaced
            path.unlink(missing_ok=True)
            issue = type(error).__name__
            if getattr(error, "code", None) == 404:
                break
            time.sleep(2 ** attempt)
    return target["plateifu"], None, issue


def reading(value, ci, sdss):
    share = value / sdss
    low, high = sorted(x / sdss for x in ci)
    word = ("most" if share >= 2 / 3 and low > 1 / 3 else
            "minor" if share <= 1 / 3 and high < 2 / 3 else "undetermined")
    return {"share": share, "share_ci95": [low, high], "reading": word}


def run(a):
    sys.path.insert(0, str(a.code or a.repo / "analysis/p0143/aperture"))
    import aperture as ap

    listed = json.loads(a.roster.read_text())["targets"]
    info = {r["plateifu"]: (r, w) for r, w in candidates(a.repo, a.drpall)}
    weights = next(iter(info.values()))[1]
    a.maps.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        got = list(pool.map(lambda t: fetch(t, a.maps), listed))
    gals = [ap.load(p) for _, p, _ in got if p]
    meta = {g[0]: {"z": info[g[0]][0]["z"], "class": info[g[0]][0]["cls"]} for g in gals}
    rows, cut = ap.evaluate(gals, meta, *RADII)
    classes = [r[0]["class"] for r in rows]
    covered = sum(weights[k] for k in set(classes))
    enough = len(rows) >= 40 and covered >= 0.6
    out = {"protocol": "P-0144", "roster_sha256": digest(a.roster), "assigned": len(listed),
           "cuts": cut, "usable": len(rows), "class_weight_covered": covered, "conclusive_sample": enough}
    for key, sdss in ap.SDSS.items():
        d = [r[1][key] for r in rows]
        res = {"unweighted": ap.summary(d), "class_weighted": ap.reweighted(d, classes, weights)}
        r = res["class_weighted"]
        res["result"] = (reading(r["mean"], r["mean_ci95"], sdss) if enough else {"reading": "inconclusive"})
        out[key] = res
    a.out_dir.mkdir(parents=True, exist_ok=True)
    (a.out_dir / "p0144.json").write_text(json.dumps(out, indent=1) + "\n", newline="\n")
    (a.out_dir / "p0144-sources.json").write_text(
        json.dumps([{"plateifu": p, "sha256" if f else "failure": h} for p, f, h in got], indent=1) + "\n",
        newline="\n")
    print(json.dumps(out, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("roster", "run"))
    ap.add_argument("--repo", required=True, type=Path)
    ap.add_argument("--drpall", required=True, type=Path)
    ap.add_argument("--roster", required=True, type=Path)
    ap.add_argument("--maps", type=Path, help="run: new empty download directory")
    ap.add_argument("--out-dir", type=Path)
    ap.add_argument("--code", type=Path, help="directory holding the I-0137 aperture.py")
    a = ap.parse_args()
    roster(a) if a.mode == "roster" else run(a)


if __name__ == "__main__":
    main()
