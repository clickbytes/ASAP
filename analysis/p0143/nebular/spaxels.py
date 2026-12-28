"""Rebuild field sums from the committed MaNGA spaxel arrays (P-0007 cuts)."""
import numpy as np

from common import SLOPE


def host_planes(archive, host):
    return {k.split("__")[1]: archive[k] for k in archive.files if k.startswith(host + "__")}


def select(planes):
    f = planes["EMLINE_GFLUX"].reshape(6, -1).T.astype(float)
    iv = planes["EMLINE_GFLUX_IVAR"].reshape(6, -1).T.astype(float)
    mask = planes["EMLINE_GFLUX_MASK"].reshape(6, -1).T
    ew, em = planes["EMLINE_GEW"].ravel(), planes["EMLINE_GEW_MASK"].ravel()
    keep = (np.all((mask == 0) & np.isfinite(f) & (f > 0) & (iv > 0), axis=1)
            & np.all(f * np.sqrt(np.maximum(iv, 0)) >= 5, axis=1) & (em == 0) & (ew > 6))
    with np.errstate(all="ignore"):
        hb, o3, ha, n2, s1, s2 = f.T
        y, x, s = np.log10(o3 / hb), np.log10(n2 / ha), np.log10((s1 + s2) / ha)
        keep &= ((x < .05) & (y < .61 / (x - .05) + 1.3) & (s < .32)
                 & (y < .72 / (s - .32) + 1.3) & (y - x > -1.1) & (y - x < 1.7))
    ny, nx = planes["EMLINE_GEW"].shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    return f[keep][:, :4], iv[keep][:, :4], xx.ravel()[keep], yy.ravel()[keep], (nx, ny)


def grid_origin(coord, ha, field_index, field_ha, size):
    """The packaged grid origin, recovered by matching per-column Halpha sums."""
    want = {u: field_ha[field_index == u].sum() for u in np.unique(field_index)}
    for origin in np.arange(0, size, 0.5):
        g = np.floor((coord - origin) / 8).astype(int)
        if (all(abs(ha[g == u].sum() - total) <= 1e-5 * max(total, 1) for u, total in want.items())
                and abs(ha[np.isin(g, list(want))].sum() - ha.sum()) <= 1e-5 * ha.sum()):
            return origin
    return None


def field_cells(v, flux, x, y, shape):
    st, fx, fy = v["statistics"], v["xy"][:, 0], v["xy"][:, 1]
    x0 = grid_origin(x, flux[:, 2], fx, st[:, 2], shape[0])
    y0 = grid_origin(y, flux[:, 2], fy, st[:, 2], shape[1])
    if x0 is None or y0 is None:
        return None
    look = {(a, b): j for j, (a, b) in enumerate(zip(fx, fy))}
    cell = np.array([look.get(k, -1) for k in zip(np.floor((x - x0) / 8).astype(int),
                                                  np.floor((y - y0) / 8).astype(int))])
    if (cell < 0).any():
        return None
    if np.abs(np.bincount(cell, flux[:, 2], len(fx)) - st[:, 2]).max() > 1e-4 * st[:, 2].sum():
        return None
    return cell


def reference_variants(v, flux, cell):
    """Field statistics and estimators for other reference weights/calibration."""
    st = v["statistics"]
    q = np.log10((flux[:, 1] / flux[:, 0]) / (flux[:, 3] / flux[:, 2]))
    n2 = np.log10(flux[:, 3] / flux[:, 2])
    n = len(st)

    def add(w):
        return np.bincount(cell, w, n)

    def equal(t):
        if not t[2] > 0:
            return np.nan
        return -SLOPE * np.log10((t[1] / t[0]) / (t[3] / t[2])) - t[4] / t[5]

    def n2_calibration(t):
        if not t[2] > 0:
            return np.nan
        return 0.462 * (np.log10(t[3] / t[2]) - t[4] / t[2])

    return {
        "equal_spaxel_weight": (np.column_stack((st[:, :4], add(-SLOPE * q), add(np.ones(len(q))))),
                                equal),
        "n2_calibration_halpha_weight": (np.column_stack((st[:, :4], add(flux[:, 2] * n2))),
                                         n2_calibration),
    }
