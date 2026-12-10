"""Rebuild the P-0007 target list and fetch the native survey files into a cache."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import tempfile
import time

from astropy.coordinates import SkyCoord
from astropy.io import fits
import numpy as np
import requests

from catalog import DATA, ROOT, load_catalog


CACHE = ROOT / "data-local/nebulae"
SAS = "https://data.sdss.org/sas/dr17/manga/spectro"
DRP = SAS + "/redux/v3_1_1/drpall-v3_1_1.fits"
MODE = "HYB10-MILESHC-MASTARSSP"
CALIFA = "https://ifs.astroscu.unam.mx/CALIFA/HII_regions/main_table.fits.gz"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(url, path, expected=None):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".part", delete=False) as handle:
            tmp = Path(handle.name)
        for attempt in range(3):
            try:
                with requests.get(url, stream=True, timeout=(15, 75)) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as stream:
                        for block in r.iter_content(512 * 1024):
                            stream.write(block)
                with fits.open(tmp, memmap=False) as ff:
                    ff.verify("exception")
                if expected and digest(tmp) != expected:
                    raise ValueError(f"Downloaded source checksum mismatch: {url}")
                tmp.replace(path)
                break
            except (OSError, requests.RequestException) as exc:
                tmp.unlink(missing_ok=True)
                if isinstance(exc, requests.HTTPError) and exc.response.status_code == 404:
                    raise RuntimeError(f"No published file at {url}") from exc
                if attempt == 2:
                    raise RuntimeError(f"Could not retrieve {url}") from exc
                time.sleep(2**attempt)
    sha = digest(path)
    if expected and sha != expected:
        raise ValueError(f"Cached source checksum mismatch: {path}")
    return dict(url=url, file=path.name, bytes=path.stat().st_size, sha256=sha)


def target_list(drp, holdout=False, feedback=False):
    p = load_catalog(DATA / "phangs-dr11.fits.gz")
    hosts = np.unique(p["GAL_NAME"])
    centres = SkyCoord(
        [np.median(p["RAJ2000"][p["GAL_NAME"] == h]) for h in hosts],
        [np.median(p["DECJ2000"][p["GAL_NAME"] == h]) for h in hosts],
        unit="deg",
    )
    with fits.open(drp) as hdus:
        t = hdus["MANGA"].data
        ids = np.char.strip(t["mangaid"].astype(str))
        keep = (
            (t["drp3qual"] == 0)
            & (t["mngtarg1"] > 0)
            & (t["ifudesignsize"] >= 37)
            & (t["z"] > 0.02)
            & (t["z"] < 0.06)
            & (ids != "")
            & (ids != "NULL")
            & (t["objra"] >= 0)
            & (t["objra"] < 360)
            & (abs(t["objdec"]) <= 90)
        )
        cand = t[keep]
        sc = SkyCoord(cand["objra"], cand["objdec"], unit="deg")
        _, dist, _ = sc.match_to_catalog_sky(centres)
        distinct = {}
        for row in sorted(cand[dist.degree > 0.1], key=lambda r: r["plateifu"]):
            distinct.setdefault(str(row["mangaid"]).strip(), row)
        rows = sorted(
            distinct.values(),
            key=lambda r: hashlib.sha256(
                ("ASAP-P0007/" + str(r["plateifu"]).strip()).encode("ascii")
            ).digest(),
        )
        start, stop = (240, 320) if feedback else (80, 240) if holdout else (0, 80)
        block = rows[start:stop]
        selection = [
            dict(
                plateifu=str(r["plateifu"]).strip(),
                mangaid=str(r["mangaid"]).strip(),
                ra=float(r["objra"]),
                dec=float(r["objdec"]),
                z=float(r["z"]),
            )
            for r in block
        ]
        counts = dict(
            catalogue=len(t),
            quality_redshift_bundle=len(cand),
            outside_phangs=int((dist.degree > 0.1).sum()),
            unique_ids=len(rows),
            selected=len(selection),
        )
    return counts, selection


def build(cache, drp_path, manifest_path, holdout=False, feedback=False):
    expected = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    hashes = {v["url"]: v["sha256"] for v in expected.get("files", []) if "sha256" in v}
    drpfile = fetch(DRP, drp_path, hashes.get(DRP))
    counts, targets = target_list(drp_path, holdout, feedback)
    jobs = []
    for row in targets:
        plate, ifu = row["plateifu"].split("-")
        name = f"manga-{plate}-{ifu}-MAPS-{MODE}.fits.gz"
        jobs.append((SAS + f"/analysis/v3_1_1/3.1.0/{MODE}/{plate}/{ifu}/" + name, cache / name))
    if not (holdout or feedback):
        jobs.append((CALIFA, cache / "ecalifa-main_table.fits.gz"))

    def retrieve(job):
        url, path = job
        try:
            return fetch(url, path, hashes.get(url))
        except RuntimeError as err:
            if (
                isinstance(err.__cause__, requests.HTTPError)
                and err.__cause__.response.status_code == 404
            ):
                return dict(url=url, file=path.name, status="HTTP 404")
            raise

    with ThreadPoolExecutor(max_workers=4) as pool:
        files = [drpfile, *pool.map(retrieve, jobs)]
    manifest = dict(selection=counts, targets=targets, files=files)
    if expected and manifest != expected:
        raise ValueError("Selection or source bytes differ from the checked-in manifest")
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(
        counts,
        sum("sha256" in v for v in files),
        "verified files,",
        sum(item.get("bytes", 0) for item in files),
        "bytes",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--drpall", type=Path)
    parser.add_argument("--manifest", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--holdout", action="store_true", help="Fetch the separate P-0009 targets at ranks 81–240"
    )
    group.add_argument("--feedback", action="store_true", help="Fetch P-0011 ranks 241–320")
    args = parser.parse_args()
    folder = DATA / "feedback" if args.feedback else DATA / "holdout" if args.holdout else DATA
    build(
        args.cache,
        args.drpall or args.cache / "drpall-v3_1_1.fits",
        args.manifest or folder / "transfer-sources.json",
        args.holdout,
        args.feedback,
    )
