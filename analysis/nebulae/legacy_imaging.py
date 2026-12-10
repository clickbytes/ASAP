"""Use real DR9 broadband imaging and continuum footprints for P-0010."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from urllib.parse import urlencode

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import map_coordinates

from catalog import DATA, aggregate_fields, distortion
from holdout import fixed_scatter
from imaging import Galaxy, estimate_sequence
from policy import BUDGETS, REPEATS, bootstrap_hosts, random_stream, replay
from run import save_json
from transfer import manga_measurements
from transfer_sources import CACHE, digest, fetch


def sources(cache, source, out):
    targets = json.loads((source / "transfer-sources.json").read_bytes())["targets"]
    old = json.loads(out.read_bytes()) if out.exists() else {}

    def retrieve(r):
        h = r["plateifu"]
        query = urlencode(
            dict(ra=r["ra"], dec=r["dec"], layer="ls-dr9", pixscale=0.262, bands="r", size=256)
        )
        primary = "https://www.legacysurvey.org/viewer/cutout.fits?" + query
        path = cache / "legacy-dr9" / (h + ".fits")
        frozen = old.get(h, {})
        alternate = urlencode(
            dict(layer="ls-dr9", bands="r", size=256, pixscale=0.262, ra=r["ra"], dec=r["dec"])
        )
        urls = (
            [frozen["url"]]
            if "sha256" in frozen
            else [
                primary,
                "https://www.legacysurvey.org/viewer/fits-cutout?" + query,
                "https://www.legacysurvey.org/viewer/cutout.fits?" + alternate,
            ]
        )
        failures = []
        for url in urls:
            try:
                row = fetch(url, path, frozen.get("sha256"))
                return h, row
            except RuntimeError as err:
                failures.append(str(err.__cause__))
        return h, dict(url=primary, file=path.name, status=" | ".join(failures))

    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = dict(pool.map(retrieve, targets))
    if any("sha256" in row and rows[h] != row for h, row in old.items()):
        raise ValueError("Previously verified Legacy image differs from the recorded snapshot")
    save_json(out, rows)
    print(sum("sha256" in r for r in rows.values()), "FITS cutouts among", len(rows), "targets")


def fields_from_images(cache, source, out):
    manifest = json.loads((source / "transfer-sources.json").read_bytes())
    maps = {
        s["file"].split("-MAPS-")[0].removeprefix("manga-"): s
        for s in manifest["files"]
        if "-MAPS-" in s["file"]
    }
    images = json.loads((source / "legacy-sources.json").read_bytes())
    inventory, excluded = {}, {}
    with (
        np.load(source / "manga-spaxels.npz") as spectra,
        np.load(source / "manga-radius.npz") as radii,
    ):
        for t in manifest["targets"]:
            h = t["plateifu"]
            mp = maps[h]
            im = images[h]
            if "sha256" not in mp or "sha256" not in im:
                excluded[h] = dict(
                    reason="unavailable source", detail=mp.get("status", im.get("status"))
                )
                continue
            map_path = cache / mp["file"]
            image_path = cache / "legacy-dr9" / im["file"]
            if digest(map_path) != mp["sha256"] or digest(image_path) != im["sha256"]:
                raise ValueError(f"{h}: wrong source for WCS matching")
            radius = radii[h]
            with fits.open(map_path, memmap=False) as ff:
                ext = ff["BINID"]
                footprint = (ext.data[0] >= 0) & np.isfinite(radius) & (radius >= 0)
                wcs = WCS(ext.header).celestial
            y, x = np.nonzero(footprint)
            if len(x) == 0:
                excluded[h] = dict(reason="empty continuum footprint")
                continue
            ra, dec = wcs.pixel_to_world_values(x, y)
            with fits.open(image_path, memmap=False) as ff:
                hdr = ff[0].header
                if hdr.get("BAND0", hdr.get("BANDS")) != "r":
                    raise ValueError(f"{h}: unexpected broadband filter")
                photo = np.squeeze(ff[0].data).astype(float)
                ix, iy = WCS(hdr).celestial.world_to_pixel_values(ra, dec)
                rlight = map_coordinates(photo, [iy, ix], order=1, mode="constant", cval=np.nan)
            finite = np.isfinite(rlight)
            quality = dict(
                footprint=len(x), finite_r=int(finite.sum()), positive_r=int((rlight > 0).sum())
            )
            if finite.mean() < 0.95 or np.mean(rlight > 0) < 0.5:
                excluded[h] = dict(reason="r-band coverage", **quality)
                continue
            rlight = np.where(finite, np.maximum(rlight, 0), 0)
            planes = {
                key.split("__", 1)[1]: spectra[key]
                for key in spectra.files
                if key.startswith(h + "__")
            }
            _, flux, good = manga_measurements(planes)
            g, cell = aggregate_fields(
                x - np.median(x),
                y - np.median(y),
                radius[footprint],
                good[footprint.ravel()],
                flux[footprint.ravel()],
                8,
            )
            d = float(distortion(g.totals.sum(axis=0)))
            if len(g.xy) < 8 or g.eligible.sum() < 30 or not np.isfinite(d):
                excluded[h] = dict(
                    reason="spectroscopic evaluation or field gate",
                    fields=len(g.xy),
                    eligible=int(g.eligible.sum()),
                    **quality,
                )
                continue
            seed = int.from_bytes(hashlib.sha256(("P0010-r/" + h).encode()).digest()[:8], "big")
            shuffled = np.random.default_rng(seed).permutation(rlight)
            inventory[h] = dict(
                **quality,
                D=d,
                field_xy=g.xy.tolist(),
                stratum=g.strata.tolist(),
                radius=g.radius.tolist(),
                area=g.candidates.tolist(),
                eligible=g.eligible.tolist(),
                r_light=np.bincount(cell, weights=rlight).tolist(),
                shuffled_r=np.bincount(cell, weights=shuffled).tolist(),
                statistics=g.totals.tolist(),
            )
    save_json(out, dict(hosts=inventory, excluded=excluded))


def evaluate(inventory, out):
    from catalog import Fields

    data = json.loads(inventory.read_bytes())
    result, traces = {}, {}
    arms = ("stratified", "area", "r_light", "shuffled_r")
    for h, v in data["hosts"].items():
        f = Fields(
            *[
                np.asarray(v[k])
                for k in ("field_xy", "radius", "stratum", "area", "eligible", "statistics")
            ]
        )
        n = len(f.xy)
        perm, draws = random_stream("MaNGA-" + h, 8, n)
        costs = np.maximum(3, np.ceil(n * np.asarray(BUDGETS)).astype(int))
        g = Galaxy(f, np.asarray(v["r_light"]), v["D"], perm, draws, costs)
        metrics = {}
        for a in arms:
            mode = "stratified" if a == "stratified" else "imaging_only"
            scatter = None if a == "stratified" else fixed_scatter(np.asarray(v[a]), f.strata)
            seq, p, _ = replay(f, perm, draws, mode, known_variances=scatter)
            y, _, _ = estimate_sequence(g, seq, np.zeros_like(f.totals))
            e = y[:, costs - 1] - v["D"]
            metrics[a] = dict(
                mae=np.nanmean(abs(e), axis=0).tolist(),
                signed=np.nanmean(e, axis=0).tolist(),
                valid=np.isfinite(e).sum(axis=0).tolist(),
            )
            traces[h + "__" + a + "_sequence"] = seq.astype(np.int16)
            traces[h + "__" + a + "_conditional_p"] = p
            traces[h + "__" + a + "_error"] = e
        result[h] = dict(
            D=v["D"],
            fields=n,
            regions=int(f.eligible.sum()),
            budgets=costs.tolist(),
            metrics=metrics,
        )
    budget_results = {}
    draws = bootstrap_hosts(len(result), seed=27101)
    for i, b in enumerate(BUDGETS):
        losses = {a: np.array([v["metrics"][a]["mae"][i] for v in result.values()]) for a in arms}
        comps = {}
        for base in ("area", "stratified", "shuffled_r"):
            delta = losses[base] - losses["r_light"]
            ci = np.quantile(delta[draws].mean(axis=1), [0.025, 0.975])
            valid = min(
                np.mean([v["metrics"][a]["valid"][i] / REPEATS for v in result.values()])
                for a in (base, "r_light")
            )
            comps[base + "_minus_r"] = dict(
                difference=float(delta.mean()),
                ci95=ci.tolist(),
                relative_reduction=float(delta.mean() / losses[base].mean()),
                wins=int((delta > 0).sum()),
                valid_fraction=float(valid),
                gate=(
                    "insufficient"
                    if len(result) < 30 or valid < 0.95
                    else "gain"
                    if ci[0] > 0
                    else "loss"
                    if ci[1] < 0
                    else "unresolved"
                ),
            )
        budget_results[str(b)] = dict(
            mean_mae={a: float(x.mean()) for a, x in losses.items()},
            mean_signed_error={
                a: float(np.mean([v["metrics"][a]["signed"][i] for v in result.values()]))
                for a in arms
            },
            comparisons=comps,
        )
    save_json(
        out / "legacy.json",
        dict(
            hosts=result,
            n_eligible=len(result),
            excluded=data["excluded"],
            performance=budget_results,
        ),
    )
    np.savez_compressed(out / "legacy-traces.npz", **traces)
    print(len(result), "hosts", budget_results["0.5"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, default=DATA / "holdout")
    p.add_argument("--out", type=Path, default=DATA / "holdout")
    p.add_argument("--cache", type=Path, default=CACHE)
    p.add_argument("--fetch", action="store_true", help="Fetch and fingerprint independent imaging")
    p.add_argument(
        "--extract", action="store_true", help="Reproject images from native cache to fields"
    )
    p.add_argument("--fetch-only", action="store_true")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.fetch or a.fetch_only:
        sources(a.cache, a.source_dir, a.source_dir / "legacy-sources.json")
    if not a.fetch_only:
        inventory = a.source_dir / "legacy-fields.json"
        if a.extract:
            inventory = a.out / "legacy-fields.json"
            fields_from_images(a.cache, a.source_dir, inventory)
        evaluate(inventory, a.out)
