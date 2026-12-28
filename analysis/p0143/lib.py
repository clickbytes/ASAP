"""Inputs, derived columns and the class-standardised far-minus-near contrast (I-0133).

Exploratory reuse of development data. No galaxy-level rows are written by this package.
"""
import hashlib
import tempfile
import urllib.request
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.stats import t as student_t

DATA_COMMIT = "869ca28294159d4c6302c1e63b9402bd54abf29f"
URL = "https://raw.githubusercontent.com/astroML/astroML-data/{}/datasets/{}"
FITS_SHA256 = {
    "SDSSspecgalsDR8_1.fit.gz": "32bdd24ceaf24bc1090af8eb46f37bd2419d0e2e3a694f4759c177969c5e0bc8",
    "SDSSspecgalsDR8_2.fit.gz": "b7b9cee8c159fb54bcf70871895c0f653dc2293f5f70b29726224d2ce2b482bc",
}
ZIP_SHA256 = "a098852dd385e22373918cd5448321e4e027b45cdd31d3b018281c8253068147"
LINES = ("h_alpha", "nii_6584", "oiii_5007", "h_beta")
EDGES = (0.02, 0.06, 0.10, 0.14, 0.22)

_grid = np.linspace(0, 0.25, 25001)
_inv = 1 / np.sqrt(0.3 * (1 + _grid) ** 3 + 0.7)
_chi = np.r_[0, np.cumsum((_inv[1:] + _inv[:-1]) / 2 * np.diff(_grid))] * 299792.458 / 70


def comoving(z):
    """Flat LCDM comoving distance in Mpc (H0=70, Om=0.3)."""
    return np.interp(z, _grid, _chi)


def lum_dist(z):
    return comoving(z) * (1 + z)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def default_fits_dir():
    return Path(tempfile.gettempdir()) / "asap-b0-20261210"


def ensure_fits(directory):
    """Return the two pinned FITS paths, downloading missing ones, and verify SHA-256."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, expected in FITS_SHA256.items():
        path = directory / name
        if not path.exists():
            partial = path.with_suffix(".partial")
            urllib.request.urlretrieve(URL.format(DATA_COMMIT, name), partial)
            partial.replace(path)
        if sha256(path) != expected:
            raise ValueError(f"{path}: SHA-256 differs from the pin")
        paths.append(path)
    return paths


def read_catalogue(fits_dir):
    parts = []
    for path in ensure_fits(fits_dir):
        with fits.open(path, memmap=False) as hdus:
            table = hdus[1].data
            parts.append({k.lower(): np.array(table[k]) for k in table.names if table[k].ndim == 1})
    return {k: np.concatenate([p[k] for p in parts]).astype(parts[0][k].dtype.newbyteorder("="))
            for k in parts[0]}


def cell_of(ra, dec):
    """24 RA x 12 sin(dec) equal-area sky cells, as in the replay."""
    return (np.floor(np.asarray(ra, float) % 360 / 15).astype(int) + 24 * np.minimum(
        11, np.floor(6 * (1 + np.sin(np.deg2rad(np.asarray(dec, float))))).astype(int)))


def quality_sample(cat):
    """Deduplicated galaxies with replay photometry, D4000, mass and redshift cuts; no line cut."""
    order = np.lexsort((cat["fiberid"], cat["plate"], cat["mjd"], cat["objid"]))
    ids = cat["objid"][order]
    d = pd.DataFrame(cat).iloc[order[np.r_[True, ids[1:] != ids[:-1]]]]
    keep = (d.z > 0.02) & (d.z < 0.22)
    for band in "ugriz":
        mag, err = d["modelmag_" + band], d["modelmagerr_" + band]
        keep &= np.isfinite(mag) & (mag > 10) & (mag < 25) & (err > 0) & (err < 1)
    keep &= ((d.petror50_r > 0) & (d.petror90_r > d.petror50_r) & (d.petror90_r < 1000)
             & np.isfinite(d.extinction_r) & (d.extinction_r >= 0))
    keep &= (d.d4000 >= .5) & (d.d4000 <= 3) & (d.d4000_err > 0) & (d.d4000_err <= .2)
    keep &= (d.lgm_tot_p50 >= 6) & (d.lgm_tot_p50 <= 13)
    d = d.loc[keep].copy()
    d["shell"] = np.searchsorted(EDGES[1:-1], d.z, side="right") + 1
    d["cell"] = cell_of(d.ra, d.dec)
    with np.errstate(all="ignore"):
        for line in LINES:
            d["sn_" + line] = d[line + "_flux"] / d[line + "_flux_err"]
        d["n2"] = np.log10(d.nii_6584_flux / d.h_alpha_flux)
        d["o3"] = np.log10(d.oiii_5007_flux / d.h_beta_flux)
    d["o3n2"] = d.o3 - d.n2
    d["Y"] = 8.533 - 0.214 * d.o3n2
    d["Yn2"] = 8.743 + 0.462 * d.n2
    return d


def replay_table(root, cat):
    """Committed analysis table plus line errors, catalogue SFR and derived columns."""
    archive = Path(root) / "results/sdss-sky/sdss-replay.zip"
    if sha256(archive) != ZIP_SHA256:
        raise ValueError(f"{archive}: SHA-256 differs from the pin")
    with ZipFile(archive) as z:
        d = pd.read_csv(z.open("galaktyki.csv.gz"), compression="gzip")
        registry = pd.read_csv(z.open("wspolne-populacje.csv"))
    keys = ["plate", "mjd", "fiberid"]
    extra = [line + "_flux_err" for line in LINES if line + "_flux_err" not in d] + ["sfr_tot_p50"]
    right = pd.DataFrame(cat)[keys + ["objid"] + extra].drop_duplicates(keys + ["objid"])
    d = d.merge(right.rename(columns={"objid": "oid"}), on=keys + ["oid"], how="left",
                validate="one_to_one")
    assert d[extra].notna().all().all()
    z = d.z.to_numpy()
    da = comoving(z) / (1 + z)
    dl = lum_dist(z)
    d["Rkpc"] = d.petror50_r * da * 1000 / 206265
    ha, hb = d.h_alpha_flux.to_numpy(), d.h_beta_flux.to_numpy()
    ebv = np.clip(2.5 / (3.61 - 2.53) * np.log10(ha / hb / 2.86), 0, None)
    d["lha_raw"] = np.log10(4 * np.pi * (dl * 3.0857e24) ** 2 * ha * 1e-17)
    d["lha"] = d.lha_raw + 0.4 * 2.53 * ebv
    d["lha_sd"] = d.lha - np.log10(np.pi * (1.5 * da * 1000 / 206265) ** 2)
    d["lha_s"] = d.lha - d.lgm_tot_p50
    d["Mr"] = d.modelmag_r - d.extinction_r - (5 * np.log10(dl) + 25)
    d["n2"] = np.log10(d.nii_6584_flux / d.h_alpha_flux)
    d["o3"] = np.log10(d.oiii_5007_flux / d.h_beta_flux)
    d["y_n2"] = 8.743 + 0.462 * d.n2
    for line in LINES:
        d["sn_" + line] = d[line + "_flux"] / d[line + "_flux_err"]
    d["sn_min"] = d[["sn_" + line for line in LINES]].min(axis=1)
    d["kauf"] = d.o3 - (0.61 / (d.n2 - 0.05) + 1.3)
    return d, registry


def bins(x, width, offset=0.0):
    return np.floor(np.asarray(x) / width - offset).astype(np.int64)


def contrast(d, dims=("mass", "d4"), mw=.25, mo=0, dw=.10, do=0, extra=None, N=30, support="all",
             weights="pooled", edges=EDGES, mask=None, yc="oxygen"):
    """Far-minus-near contrast at common class weights with a delete-one-cell jackknife."""
    z = d.z.to_numpy()
    base = (z > edges[0]) & (z < edges[4])
    if mask is not None:
        base &= np.asarray(mask)
    s = d.loc[base]
    shell = np.searchsorted(edges[1:4], s.z.to_numpy(), side="right")
    cols = []
    if "mass" in dims:
        cols.append(bins(s.lgm_tot_p50, mw, mo))
    if "d4" in dims:
        cols.append(bins(s.d4000, dw, do))
    for name, spec in (extra or []):
        v = s[name].to_numpy()
        cols.append(np.digitize(v, spec) if isinstance(spec, list) else bins(v, spec))
    if cols:
        cls = np.unique(np.column_stack(cols), axis=0, return_inverse=True)[1].ravel()
    else:
        cls = np.zeros(len(s), int)
    K = cls.max() + 1
    n4 = np.bincount(shell * K + cls, minlength=4 * K).reshape(4, K)
    use = [0, 1, 2, 3] if support == "all" else [0, 3]
    keep = np.all(n4[use] >= N, axis=0)
    ends = (shell == 0) | (shell == 3)
    e = s.loc[ends]
    far = (shell[ends] == 3).astype(int)
    y = e[yc].to_numpy()
    k = int(keep.sum())
    out = dict(classes=k, catalogue=float(y[far == 1].mean() - y[far == 0].mean()), n_near=0,
               n_far=0, std=None, lo=None, hi=None)
    if k == 0:
        return out
    w = {"pooled": n4[use][:, keep].sum(axis=0), "near": n4[0, keep], "far": n4[3, keep],
         "equal": np.ones(k)}[weights].astype(float)
    w = w / w.sum()
    remap = np.full(K, -1)
    remap[keep] = np.arange(k)
    g = remap[cls[ends]]
    ok = g >= 0
    sky, cell = np.unique(e.cell.to_numpy(), return_inverse=True)
    C = len(sky)
    idx = (cell[ok] * 2 + far[ok]) * k + g[ok]
    cnt = np.bincount(idx, minlength=C * 2 * k).reshape(C, 2, k)
    tot = np.bincount(idx, weights=y[ok], minlength=C * 2 * k).reshape(C, 2, k)
    A, B = cnt.sum(0), tot.sum(0)

    def estimate(c, t):
        good = np.all(c > 0, axis=0)
        return w[good] / w[good].sum() @ (t[1, good] / c[1, good] - t[0, good] / c[0, good])

    std = estimate(A, B)
    leaves = np.array([estimate(A - c, B - t) for c, t in zip(cnt, tot)])
    half = student_t.ppf(.975, C - 1) * np.sqrt((C - 1) * np.mean((leaves - leaves.mean()) ** 2))
    out.update(n_near=int(A[0].sum()), n_far=int(A[1].sum()), std=float(std),
               lo=float(std - half), hi=float(std + half))
    return out
