"""POST HOC: P-0144 maps at the DESI 0.75 arcsec radius equivalents (design input only).

The small radius is below the MaNGA PSF half width and the large one is only about one FWHM, so the
differences are PSF-diluted. Writes aggregates only.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

RADII = (0.7180054189953664, 2.0151148834907726)  # kpc, the I-0137 DESI equivalents


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--maps", required=True, type=Path)
    a.add_argument("--drpall", required=True, type=Path, help="pinned drpall-v3_1_1.fits")
    a.add_argument("--out-dir", required=True, type=Path)
    a.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[3])
    a = a.parse_args()
    here = a.repo / "analysis/p0143/aperture"
    sys.path.insert(0, str(here))
    import aperture as ap
    import p0144

    info = {r["plateifu"]: (r, w) for r, w in p0144.candidates(a.repo, a.drpall)}
    weights = next(iter(info.values()))[1]
    sources = {s["plateifu"]: s["sha256"] for s in json.loads((a.repo / "results/p0144-sources.json").read_text())}
    gals, meta, fwhm = [], {}, []
    for t in json.loads((here / "roster.json").read_text())["targets"]:
        path = a.maps / t["url"].rsplit("/", 1)[1]
        if p0144.digest(path) != sources[t["plateifu"]]:
            raise ValueError(f"{path.name}: checksum differs from the I-0141 download")
        g = ap.load(path)
        r = info[g[0]][0]
        gals.append(g)
        meta[g[0]] = {"z": r["z"], "class": r["cls"]}
        fwhm.append(fits.getheader(path, 0)["GFWHM"])

    rows, cut = ap.evaluate(gals, meta, *RADII)
    classes = [r[0]["class"] for r in rows]
    z = float(np.median([r[0]["z"] for r in rows]))
    scale = ap.COSMO.arcsec_per_kpc_proper(z).value
    out = {"label": "POST HOC; PSF-diluted; no DESI contrast has been measured", "radius_kpc": RADII,
           "median_z": z, "radius_arcsec_at_median_z": [k * scale for k in RADII],
           "median_g_fwhm_arcsec": float(np.median(fwhm)), "cuts": cut, "usable": len(rows),
           "classes": len(set(classes)), "class_weight_covered": sum(weights[k] for k in set(classes))}
    for key in ap.SDSS:
        d = [r[1][key] for r in rows]
        out[key] = {"class_weighted": ap.reweighted(d, classes, weights), "unweighted": ap.summary(d)}
    a.out_dir.mkdir(parents=True, exist_ok=True)
    (a.out_dir / "p0144-desi-radii.json").write_text(json.dumps(out, indent=1) + "\n", newline="\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
