"""POST HOC PSF sensitivity of the P-0144 estimate (I-0141). Does not change the frozen result.

Writes aggregates only.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE_REPO = Path(__file__).resolve().parents[3]
NEAR_ADD, FAR_ADD = 1.25, 0.7  # arcsec, the I-0137 values


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--maps", required=True, type=Path)
    a.add_argument("--out-dir", required=True, type=Path)
    a.add_argument("--drpall", required=True, type=Path, help="pinned drpall-v3_1_1.fits")
    a.add_argument("--repo", type=Path, default=HERE_REPO)
    a = a.parse_args()
    here = a.repo / "analysis/p0143/aperture"
    sys.path.insert(0, str(here))
    import aperture as ap
    import p0144

    info = {r["plateifu"]: (r, w) for r, w in p0144.candidates(a.repo, a.drpall)}
    weights = next(iter(info.values()))[1]
    sources = json.loads((a.repo / "results/p0144-sources.json").read_text())
    gals, meta = [], {}
    for t in json.loads((here / "roster.json").read_text())["targets"]:
        path = a.maps / t["url"].rsplit("/", 1)[1]
        pin = next(s for s in sources if s["plateifu"] == t["plateifu"])
        if p0144.digest(path) != pin["sha256"]:
            raise ValueError(f"{path.name}: checksum differs from the I-0141 download")
        g = ap.load(path)
        r = info[g[0]][0]
        gals.append(g)
        meta[g[0]] = {"z": r["z"], "class": r["cls"],
                      "small_arcsec": p0144.RADII[0] * ap.COSMO.arcsec_per_kpc_proper(r["z"]).value,
                      "hwhm": fits.getheader(path, 0)["GFWHM"] / 2}

    variants = {
        "frozen_reproduced": ({}, None),
        "near_enlarged": ({"small_add": NEAR_ADD}, None),
        "both_enlarged": ({"small_add": NEAR_ADD, "large_add": FAR_ADD}, None),
        "small_radius_ge_g_hwhm": ({}, lambda m: m["small_arcsec"] >= m["hwhm"]),
        "small_radius_ge_1.5_arcsec": ({}, lambda m: m["small_arcsec"] >= 1.5),
    }
    out = {"label": "POST HOC sensitivity; the frozen P-0144 decision is unchanged",
           "median_g_fwhm_arcsec": float(np.median([2 * m["hwhm"] for m in meta.values()])), "variants": {}}
    for name, (kw, select) in variants.items():
        rows, _ = ap.evaluate(gals, meta, *p0144.RADII, **kw)
        rows = [r for r in rows if select is None or select(r[0])]
        classes = [r[0]["class"] for r in rows]
        covered = sum(weights[k] for k in set(classes))
        enough = len(rows) >= 40 and covered >= 0.6
        res = {"usable": len(rows), "classes": len(set(classes)), "class_weight_covered": covered,
               "conclusive_sample": enough, "median_z": float(np.median([r[0]["z"] for r in rows]))}
        for key, sdss in ap.SDSS.items():
            w = ap.reweighted([r[1][key] for r in rows], classes, weights)
            res[key] = {"mean": w["mean"], "mean_ci95": w["mean_ci95"],
                        **(p0144.reading(w["mean"], w["mean_ci95"], sdss) if enough else {"reading": "inconclusive"})}
        out["variants"][name] = res
    a.out_dir.mkdir(parents=True, exist_ok=True)
    (a.out_dir / "p0144-psf.json").write_text(json.dumps(out, indent=1) + "\n", newline="\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
