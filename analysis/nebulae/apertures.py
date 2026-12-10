"""Exploratory MaNGA aperture contrasts in the 80 development targets only."""

import argparse
from pathlib import Path

import numpy as np

from catalog import DATA, INTERCEPT, SLOPE, components, in_domain, o3n2
from diagnostics import summary
from run import save_json
from transfer import bpt, manga_measurements


def measure(planes, radius):
    _, flux, eligible = manga_measurements(planes)
    all_flux = planes["EMLINE_GFLUX"].reshape(6, -1).T.astype(float)
    masks = planes["EMLINE_GFLUX_MASK"].reshape(6, -1).T
    valid = (
        np.all((masks == 0) & np.isfinite(all_flux), axis=1) & np.isfinite(radius) & (radius >= 0)
    )
    out = {}
    for label, lim in (("0.5Re", 0.5), ("1Re", 1.0), ("1.5Re", 1.5), ("footprint", np.inf)):
        footprint = valid & (radius <= lim)
        sel = footprint & eligible
        item = dict(fitted=int(footprint.sum()), selected=int(sel.sum()))
        out[label] = item
        if sel.sum() < 30:
            item["status"] = "fewer than 30 selected spaxels"
            continue
        total = all_flux[footprint].sum(axis=0)
        if not (total > 0).all() or not in_domain(o3n2(total[:4])):
            item["status"] = "invalid integrated flux or calibration domain"
            continue
        hb, o, ha, n, s1, s2 = total
        y = np.log10(o / hb)
        if not (
            bpt(y, np.log10(n / ha), 0.05, 0.61, 1.3)
            and bpt(y, np.log10((s1 + s2) / ha), 0.32, 0.72, 1.30)
        ):
            item["status"] = "integrated BPT outside stellar locus"
            continue
        ref = components(flux[sel])
        if ref is None:
            item["status"] = "selected stack outside calibration"
            continue
        fitted_proxy = float(INTERCEPT - SLOPE * o3n2(total[:4]))
        inclusion = fitted_proxy - ref["pooled"]
        combined = fitted_proxy - ref["resolved"]
        np.testing.assert_allclose(combined, inclusion + ref["D"], atol=2e-13)
        item.update(
            status="measured",
            Y_all_fitted=fitted_proxy,
            Y_pooled_selected=ref["pooled"],
            Y_resolved_selected=ref["resolved"],
            D_selected=ref["D"],
            add_fitted_gas_dex=inclusion,
            total_contrast_dex=combined,
            selected_fraction_Ha=float(flux[sel, 2].sum() / ha),
        )
    return out


def run(source, out):
    hosts = {}
    with (
        np.load(source / "manga-spaxels.npz") as spectra,
        np.load(source / "manga-radius.npz") as rr,
    ):
        for h in sorted(rr.files):
            planes = {
                key.split("__", 1)[1]: spectra[key]
                for key in spectra.files
                if key.startswith(h + "__")
            }
            hosts[h] = measure(planes, rr[h].ravel())
    stats = {}
    for aperture in ("0.5Re", "1Re", "1.5Re", "footprint"):
        vals = [row[aperture] for row in hosts.values() if row[aperture]["status"] == "measured"]
        stats[aperture] = {
            k: summary([r[k] for r in vals])
            for k in (
                "D_selected",
                "add_fitted_gas_dex",
                "total_contrast_dex",
                "selected_fraction_Ha",
            )
        }
    common = [
        row
        for row in hosts.values()
        if row["0.5Re"]["status"] == row["footprint"]["status"] == "measured"
    ]
    paired = {
        k: summary([r["footprint"][k] - r["0.5Re"][k] for r in common])
        for k in ("D_selected", "add_fitted_gas_dex", "total_contrast_dex", "Y_all_fitted")
    }
    save_json(
        out / "apertures.json", dict(hosts=hosts, summary=stats, footprint_minus_half_Re=paired)
    )
    print(stats["footprint"]["add_fitted_gas_dex"], "paired hosts", len(common))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, default=DATA)
    p.add_argument("--out", type=Path, default=DATA)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    run(a.source_dir, a.out)
