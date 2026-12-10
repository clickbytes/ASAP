"""SDSS DR8 catalogue for the ASAP B0 retrospective follow-up experiment."""
from __future__ import annotations

import hashlib
from pathlib import Path
import tempfile
import urllib.request

import numpy as np
from astropy.io import fits

DATA_COMMIT = "869ca28294159d4c6302c1e63b9402bd54abf29f"
BLOBS = ("6f874c412a5a2593b412f0e50cd0cf65d9c9a4a6",
         "deff015ae01792d84cae7f2600c58e01d892af14")
CACHE = Path(tempfile.gettempdir()) / "asap-b0-20261210"
BANDS = ("u", "i", "z")
LINES = ("nii_6584", "h_alpha", "oiii_5007", "h_beta")
BASE_NAMES = ("redshift", "r_mag", "g-r", "err_g", "err_r", "extinction_r", "r50", "r90/r50")


def read_archive(cache=CACHE):
    cache.mkdir(parents=True, exist_ok=True)
    parts, manifest = [], []
    for i, expected in enumerate(BLOBS, 1):
        name = f"SDSSspecgalsDR8_{i}.fit.gz"
        path = cache / name
        url = f"https://raw.githubusercontent.com/astroML/astroML-data/{DATA_COMMIT}/datasets/{name}"
        if not path.exists():
            temp_path = path.with_suffix(".partial")
            urllib.request.urlretrieve(url, temp_path)
            temp_path.replace(path)
        content = path.read_bytes()
        oid = hashlib.sha1(f"blob {len(content)}\0".encode() + content).hexdigest()
        if oid != expected:
            raise ValueError(f"{path}: wrong Git blob {oid}, expected {expected}")
        manifest.append({"url": url, "git_blob": oid, "sha256": hashlib.sha256(content).hexdigest()})
        with fits.open(path, memmap=False) as hdus:
            table = hdus[1].data
            parts.append({k: np.array(table[k]) for k in table.names})
    return {k.lower(): np.concatenate([p[k] for p in parts]) for k in parts[0]}, manifest


def split_for_plate(plate):
    # A stable partition across Python releases and independent of all outcomes.
    tag = hashlib.sha256(f"ASAP-B0-v1:{int(plate)}".encode()).digest()
    u = int.from_bytes(tag[:8], "big") / 2**64
    return int(np.searchsorted([0.50, 0.70, 0.80], u, side="right"))


def load_sample(cache=CACHE):
    d, manifest = read_archive(cache)
    ids = d["objid"]
    order = np.lexsort((d["fiberid"], d["plate"], d["mjd"], ids))
    first = np.r_[True, ids[order][1:] != ids[order][:-1]]
    keep = np.zeros(len(ids), dtype=bool)
    keep[order[first]] = True
    cutflow = {"raw": int(len(ids)), "deduplicated": int(keep.sum())}

    def cut(label, condition):
        nonlocal keep
        keep &= condition
        cutflow[label] = int(keep.sum())

    cut("redshift", (d["z"] > 0.02) & (d["z"] < 0.22))
    cut("star_forming", d["bptclass"] == 1)
    for line in LINES:
        flux = d[line + "_flux"].astype(float)
        err = d[line + "_flux_err"].astype(float)
        cut(line, np.isfinite(flux) & np.isfinite(err) & (err > 0) & (flux >= 3 * err))
    with np.errstate(divide="ignore", invalid="ignore"):
        n2 = np.log10(d["nii_6584_flux"].astype(float) / d["h_alpha_flux"])
        o3n2 = np.log10(d["oiii_5007_flux"].astype(float) / d["h_beta_flux"]) - n2
    cut("O3N2_domain", (o3n2 > -1.1) & (o3n2 < 1.7))
    for b in "ugriz":
        m = d["modelmag_" + b]
        err = d["modelmagerr_" + b]
        cut("phot_" + b, np.isfinite(m) & (m > 10) & (m < 25) & (err > 0) & (err < 1))
    r50, r90 = d["petror50_r"], d["petror90_r"]
    cut("r_profile", (r50 > 0) & (r90 > r50) & (r90 < 1000)
        & np.isfinite(d["extinction_r"]) & (d["extinction_r"] >= 0))
    d = {k: a[keep] for k, a in d.items()}
    y = 8.533 - 0.214 * o3n2[keep]
    g, r = d["modelmag_g"], d["modelmag_r"]
    x = np.column_stack((d["z"], r, g-r, d["modelmagerr_g"], d["modelmagerr_r"],
                         d["extinction_r"], d["petror50_r"], d["petror90_r"]/d["petror50_r"]))
    extra = {b: np.column_stack((d["modelmag_" + b]-r, d["modelmagerr_" + b])) for b in BANDS}
    plates, inv = np.unique(d["plate"], return_inverse=True)
    fold = np.array([split_for_plate(p) for p in plates])[inv]
    assert len(np.unique(d["objid"])) == len(y)
    assert np.isfinite(x).all() and all(np.isfinite(v).all() for v in extra.values())
    assert all(len(np.unique(fold[d["plate"] == p])) == 1 for p in plates)
    return dict(x=x, extra=extra, y=y, plates=d["plate"], fold=fold, ids=d["objid"], ra=d["ra"],
                dec=d["dec"], n2=n2[keep], specids=d["specobjid"], mjd=d["mjd"],
                fiber=d["fiberid"], cutflow=cutflow, files=manifest)

