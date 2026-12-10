"""Flux measurements and field geometry for the frozen PHANGS–MUSE replay."""

from dataclasses import dataclass
import gzip
import hashlib
import io
from pathlib import Path

from astropy.io import fits
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "results/nebulae"
FITS_SHA = "07362c128769bba950cff584e6ddd546008d87a455b4bcc145d773f455e355c9"
LINES = ("HB4861", "OIII5006", "HA6562", "NII6583")
INTERCEPT, SLOPE = 8.533, 0.214


def load_catalog(path):
    with gzip.open(path, "rb") as stream:
        blob = stream.read()
    if hashlib.sha256(blob).hexdigest() != FITS_SHA:
        raise ValueError("PHANGS catalogue differs from the frozen ESO TAP snapshot")
    with fits.open(io.BytesIO(blob), memmap=False) as hdus:
        table = hdus[1].data
        out = {k: np.array(table[k]) for k in table.names}
    if len(out["SOURCE_ID"]) != 31399 or len(np.unique(out["SOURCE_ID"])) != 31399:
        raise ValueError("Unexpected catalogue length or duplicate IDs")
    return out


def line_matrix(table, suffix):
    return np.column_stack([table[line + suffix] for line in LINES])


def o3n2(flux):
    hb, o, ha, n = np.moveaxis(np.asarray(flux, dtype=float), -1, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log10(o / hb) - np.log10(n / ha)


def in_domain(q):
    return np.isfinite(q) & (q > -1.1) & (q < 1.7)


def components(flux, equal_weights=False):
    flux = np.asarray(flux, dtype=float)
    q = o3n2(flux)
    summed = flux.sum(axis=0)
    pooled_q = o3n2(summed)
    if len(flux) == 0 or not in_domain(pooled_q):
        return None
    weighted_q = np.average(q, weights=None if equal_weights else flux[:, 2])
    return dict(
        n=len(flux),
        summed_flux=summed.tolist(),
        mean_resolved_q=float(weighted_q),
        pooled=float(INTERCEPT - SLOPE * pooled_q),
        resolved=float(INTERCEPT - SLOPE * weighted_q),
        D=float(SLOPE * (weighted_q - pooled_q)),
    )


def parent_mask(t):
    return (
        (t["FLAG_EDGE"] == 0)
        & (t["FLAG_STAR"] == 0)
        & np.isfinite(t["RAJ2000"])
        & np.isfinite(t["DECJ2000"])
        & np.isfinite(t["DEPROJ_R_REFF"])
    )


def select(t, *, corrected=False, three_bpt=False, snr=5):
    """Derive eligibility and preserve each cumulative cut count."""
    keep = parent_mask(t)
    counts = dict(catalogue=len(keep), positions_flags=int(keep.sum()))
    keep &= (t["BPT_NII"] == 0) & (t["BPT_SII"] == 0)
    if three_bpt:
        keep &= t["BPT_OI"] == 0
    counts["BPT"] = int(keep.sum())
    raw = line_matrix(t, "_FLUX")
    err = line_matrix(t, "_FLUX_ERR")
    keep &= np.all(np.isfinite(raw) & np.isfinite(err) & (err > 0) & (raw >= snr * err), axis=1)
    counts["raw_line_snr"] = int(keep.sum())
    f = line_matrix(t, "_FLUX_CORR") if corrected else raw
    keep &= np.all(np.isfinite(f) & (f > 0), axis=1) & in_domain(o3n2(f))
    counts["calibration_domain"] = int(keep.sum())
    return keep, f, counts


def angular_offsets(ra, dec):
    # Median around a circular reference also works for galaxies crossing RA = 0.
    ref = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(ra)))))
    delta = (ra - ref + 180) % 360 - 180
    x = 3600 * (delta - np.median(delta)) * np.cos(np.radians(np.median(dec)))
    return x, 3600 * (dec - np.median(dec))


@dataclass
class Fields:
    xy: np.ndarray
    radius: np.ndarray
    strata: np.ndarray
    candidates: np.ndarray
    eligible: np.ndarray
    totals: np.ndarray


def fields_for_host(table, parent, eligible, flux, width):
    x, y = angular_offsets(table["RAJ2000"][parent], table["DECJ2000"][parent])
    return aggregate_fields(
        x, y, table["DEPROJ_R_REFF"][parent], eligible[parent], flux[parent], width
    )[0]


def aggregate_fields(x, y, radii, good, flux, width):
    # The median position is the origin of the grid lines.
    xy, cell = np.unique(
        np.floor(np.column_stack((x, y)) / width).astype(int), axis=0, return_inverse=True
    )
    n = len(xy)
    median_r = np.array([np.median(radii[cell == i]) for i in range(n)])
    strata = np.empty(n, dtype=int)
    for k, group in enumerate(np.array_split(np.argsort(median_r, kind="stable"), 3)):
        strata[group] = k
    f = flux[good]
    centered_weighted_y = -SLOPE * f[:, 2] * o3n2(f)
    values = np.column_stack((f, centered_weighted_y))
    sums = np.column_stack([np.bincount(cell[good], weights=v, minlength=n) for v in values.T])
    return (
        Fields(
            xy,
            median_r,
            strata,
            np.bincount(cell, minlength=n),
            np.bincount(cell[good], minlength=n),
            sums,
        ),
        cell,
    )


def distortion(sums):
    """Last axis holds four summed fluxes and sum of Hα times (Y−intercept)."""
    sums = np.asarray(sums, dtype=float)
    q = o3n2(sums[..., :4])
    with np.errstate(divide="ignore", invalid="ignore"):
        d = -SLOPE * q - sums[..., 4] / sums[..., 2]
    return np.where(in_domain(q) & np.all(sums[..., :4] > 0, axis=-1), d, np.nan)


def influence_gradient(sums):
    hb, o, ha, n, centered = sums.T
    k = SLOPE / np.log(10)
    with np.errstate(divide="ignore", invalid="ignore"):
        grad = np.column_stack((k / hb, -k / o, -k / ha + centered / ha**2, k / n, -1 / ha))
    return np.where(np.isfinite(grad), grad, 0)
