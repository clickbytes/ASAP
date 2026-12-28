"""Post hoc check of the B0 pilot's same-exposure O3N2 calibration.

python -B analysis/p0143/calibration/calibration_check.py --out-dir <dir outside the repo> [--fetch]

Committed inputs hold the SQL, the plan and aggregate results only. The per-object GAMA table
(gama_sdss.csv) is not committed: pass --gama PATH, or --fetch to run the committed query.
Either way its SHA-256 must equal the one recorded in kalibracja.json. The two astroML FITS
files are read from --fits (default: temporary directory), downloaded if absent.
"""
import argparse
import hashlib
import json
import re
import tempfile
import urllib.request
from pathlib import Path
from urllib.parse import urlencode, urljoin

import numpy as np
import pandas as pd
from astropy.io import fits

COMMIT = "869ca28294159d4c6302c1e63b9402bd54abf29f"
FITS = {"SDSSspecgalsDR8_1.fit.gz": "32bdd24ceaf24bc1090af8eb46f37bd2419d0e2e3a694f4759c177969c5e0bc8",
        "SDSSspecgalsDR8_2.fit.gz": "b7b9cee8c159fb54bcf70871895c0f653dc2293f5f70b29726224d2ce2b482bc"}
FITS_URL = f"https://raw.githubusercontent.com/astroML/astroML-data/{COMMIT}/datasets/"
GAMA_URL = "https://www.gama-survey.org/dr4/query/index.php"
LINES = ("nii_6584", "h_alpha", "oiii_5007", "h_beta")
GAMA_LINES = dict(nii_6584="NIIR_FLUX", h_alpha="HA_FLUX", oiii_5007="OIIIR_FLUX", h_beta="HB_FLUX")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch_gama(sql, target):
    body = urlencode(dict(query=sql, format="csv", nshow=1, ndownload=1000000, nsov=0)).encode()
    page = urllib.request.urlopen(GAMA_URL, body, timeout=180).read().decode("utf-8", "replace")
    link = re.search(r'href=["\'](\.\./tmp/GAMA_[A-Za-z0-9]+\.csv)["\']', page, re.I)
    if not link:
        raise SystemExit("GAMA returned no CSV link")
    target.write_bytes(urllib.request.urlopen(urljoin(GAMA_URL, link.group(1)), timeout=180).read())


def read_sdss(folder):
    folder.mkdir(parents=True, exist_ok=True)
    keys = ["objid", "specobjid", "plate", "mjd", "fiberid", "ra", "dec", "z", "bptclass",
            "petror50_r", "petror90_r", "extinction_r"]
    keys += [f"modelmag{e}_{b}" for b in "ugriz" for e in ("", "err")]
    keys += [f"{line}_flux{e}" for line in LINES for e in ("", "_err")]
    parts = []
    for name, expected in FITS.items():
        path = folder / name
        if not path.exists():
            urllib.request.urlretrieve(FITS_URL + name, path)
        if sha(path) != expected:
            raise SystemExit(f"checksum mismatch: {path}")
        with fits.open(path, memmap=False) as hdus:
            table = hdus[1].data
            names = {n.lower(): n for n in table.names}
            parts.append(pd.DataFrame({k: np.asarray(table[names[k]]).astype(
                table[names[k]].dtype.newbyteorder("=")) for k in keys}))
    d = pd.concat(parts, ignore_index=True)
    flux = [f"{line}_flux{e}" for line in LINES for e in ("", "_err")]
    d[flux] = d[flux].astype("float64")
    # B0 pilot sample: one row per objid, redshift, BPT, line S/N, O3N2 domain, photometry.
    d = d.sort_values(["objid", "mjd", "plate", "fiberid"]).drop_duplicates("objid")
    d = d[(d.z > .02) & (d.z < .22) & (d.bptclass == 1)]
    ok = np.ones(len(d), bool)
    for line in LINES:
        f, e = d[line + "_flux"], d[line + "_flux_err"]
        ok &= (e > 0) & (f >= 3 * e)
    for b in "ugriz":
        m, e = d["modelmag_" + b], d["modelmagerr_" + b]
        ok &= (m > 10) & (m < 25) & (e > 0) & (e < 1)
    ok &= ((d.petror50_r > 0) & (d.petror90_r > d.petror50_r) & (d.petror90_r < 1000)
           & (d.extinction_r >= 0))
    d = d[ok].copy()
    with np.errstate(all="ignore"):
        d["n2"] = np.log10(d.nii_6584_flux / d.h_alpha_flux)
        d["o3"] = np.log10(d.oiii_5007_flux / d.h_beta_flux)
    d = d[(d.o3 - d.n2 > -1.1) & (d.o3 - d.n2 < 1.7)].copy()
    d["A"] = 8.533 - .214 * (d.o3 - d.n2)
    d["exposure"] = d.specobjid.to_numpy() >> 24
    return d


def unit(ra, dec):
    a, b = np.radians(ra), np.radians(dec)
    return np.column_stack((np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)))


def pair(sdss, gama):
    gama = gama.assign(exposure=gama.SPECID.to_numpy() >> 24)
    m = gama.merge(sdss, on="exposure")
    sep = 2 * np.arcsin(np.linalg.norm(unit(m.RA, m.DEC) - unit(m.ra, m.dec), axis=1) / 2)
    m["sep"] = np.degrees(sep) * 3600
    m = m[(m.sep <= 3) & (np.abs(m.Z - m.z) < .001)].copy()
    with np.errstate(all="ignore"):
        m["n2_B"] = np.log10(m.NIIR_FLUX / m.HA_FLUX)
        m["o3_B"] = np.log10(m.OIIIR_FLUX / m.HB_FLUX)
    q = m.o3_B - m.n2_B
    m = m[(m.n2_B < .05) & (m.o3_B < .61 / (m.n2_B - .05) + 1.3) & (q > -1.1) & (q < 1.7)].copy()
    m["B"] = 8.533 - .214 * (m.o3_B - m.n2_B)
    return m.sort_values(["CATAID", "sep", "SPECID"]).drop_duplicates("CATAID").drop_duplicates("exposure")


def scores(r):
    a = np.abs(r)
    keep = a <= np.quantile(a, .99)
    return dict(n=len(r), rms=float(np.sqrt(np.mean(r * r))), mean=float(r.mean()),
                median=float(np.median(r)), median_abs=float(np.median(a)),
                mad_about_median=float(np.median(np.abs(r - np.median(r)))),
                mean_abs=float(a.mean()), max_abs=float(a.max()),
                rms_without_largest_1pct=float(np.sqrt(np.mean(r[keep] ** 2))),
                share_of_squared_error_in_largest_1pct=float(1 - (r[keep] ** 2).sum() / (r * r).sum()))


def lstsq_rms(train, test, columns):
    def x(d):
        return np.column_stack([np.ones(len(d))] + [d[c] for c in columns])
    beta = np.linalg.lstsq(x(train), (train.B - train.A).to_numpy(), rcond=None)[0]
    r = (test.B - test.A).to_numpy() - x(test) @ beta
    return dict(coefficients=beta.tolist(), **scores(r))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[3])
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--fits", type=Path, default=Path(tempfile.gettempdir()) / "asap-b0-20261210")
    ap.add_argument("--gama", type=Path)
    ap.add_argument("--fetch", action="store_true")
    args = ap.parse_args()
    pilot = args.repo_root / "asap-b0-pilot"
    saved = json.loads((pilot / "kalibracja.json").read_bytes())
    args.out_dir.mkdir(parents=True, exist_ok=True)
    gama_path = args.gama or args.out_dir / "gama_sdss.csv"
    if not gama_path.exists():
        if not args.fetch:
            raise SystemExit("missing gama_sdss.csv (not committed): use --gama PATH or --fetch")
        fetch_gama((pilot / "gama_sdss.sql").read_text(encoding="utf-8"), gama_path)
    if sha(gama_path) != saved["source_sha256"]:
        raise SystemExit("gama_sdss.csv differs from the recorded SHA-256")

    sdss = read_sdss(args.fits)
    m = pair(sdss, pd.read_csv(gama_path, dtype={"SPECID": "int64"}))
    train = m[m.RA.between(125, 145)]
    g12, g15 = m[m.RA.between(165, 195)], m[m.RA.between(205, 230)]
    test = pd.concat([g12, g15])
    delta = lambda d: (d.B - d.A).to_numpy()
    shift = float(np.median(delta(train)))
    before, after = scores(delta(test)), scores(delta(test) - shift)
    assert len(train) == saved["calibration_n"] and len(test) == saved["fields"]["test"]["n"]
    assert abs(shift - saved["median_G09"]) < 1e-9
    assert abs(before["rms"] - saved["fields"]["test"]["rms"]) < 1e-9
    assert abs(after["rms"] - saved["fields"]["test"]["corrected_rms"]) < 1e-9

    constants = dict(
        none=0.0, median_G09=shift, mean_G09=float(delta(train).mean()),
        best_possible_constant_on_test=float(delta(test).mean()))
    per_plate = [float(np.sqrt(np.mean((delta(test) - np.median(delta(g))) ** 2)))
                 for _, g in train.groupby("plate")]
    train = train.assign(log_hbeta=np.log10(train.h_beta_flux))
    test = test.assign(log_hbeta=np.log10(test.h_beta_flux))
    lines = {}
    for line in LINES:
        v = np.log10(test[GAMA_LINES[line]] / test[line + "_flux"])
        lines[line] = dict(median_log10_B_over_A=float(np.median(v)),
                           mad=float(np.median(np.abs(v - np.median(v)))))
    o3part = -.214 * (test.o3_B - test.o3).to_numpy()
    n2part = .214 * (test.n2_B - test.n2).to_numpy()
    quart = pd.qcut(test.h_beta_flux, 4, labels=False)
    result = dict(
        status="post hoc; reproduces a pipeline-to-pipeline agreement, not accuracy",
        inputs=dict(gama_sdss_csv_sha256=saved["source_sha256"], fits_sha256=FITS,
                    committed_per_object_table=False),
        sample=dict(sdss_pilot_rows=len(sdss), pairs=len(m), train=len(train), test=len(test),
                    identical_spectrum_ids=int((m.SPECID == m.specobjid).sum()),
                    z_range=[float(m.z.min()), float(m.z.max())]),
        leakage=dict(
            shared_exposures=len(set(train.exposure) & set(test.exposure)),
            shared_gama_ids=len(set(train.CATAID) & set(test.CATAID)),
            shared_sdss_objids=len(set(train.objid) & set(test.objid)),
            shared_plates=len(set(train.plate) & set(test.plate)),
            train_plates=int(train.plate.nunique()), test_plates=int(test.plate.nunique())),
        constant_corrections={k: dict(shift=v, **scores(delta(test) - v))
                              for k, v in constants.items()},
        reproduced=dict(shift=shift, rms_before=before["rms"], rms_after=after["rms"],
                        relative_reduction=1 - after["rms"] / before["rms"],
                        fraction_of_exposures_improved=float(
                            np.mean(np.abs(delta(test) - shift) < np.abs(delta(test))))),
        single_training_plate_rms_range=[min(per_plate), max(per_plate)],
        reverse_direction=dict(
            shift_from_test_fields=float(np.median(delta(test))),
            G09_rms_after=scores(delta(train) - np.median(delta(test)))["rms"]),
        richer_models_fit_on_G09=dict(
            linear_in_A=lstsq_rms(train, test, ["A"]),
            linear_in_log_hbeta=lstsq_rms(train, test, ["log_hbeta"])),
        index_parts=dict(oiii_hbeta_median=float(np.median(o3part)),
                         nii_halpha_median=float(np.median(n2part))),
        line_fluxes_test=lines,
        by_sdss_hbeta_flux_quartile=[
            dict(quartile=int(i + 1), n=int((quart == i).sum()),
                 median_difference=float(np.median(delta(test)[quart == i])),
                 rms_after=scores(delta(test)[quart == i] - shift)["rms"]) for i in range(4)],
    )
    target = args.out_dir / "calibration-check.json"
    target.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
