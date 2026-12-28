"""Refit the [O III] lines after subtracting a stellar-template continuum (I-0139).

Post hoc. Templates are the SDSS stellar cross-correlation spectra spDR2-000 to
spDR2-022 from https://classic.sdss.org/dr7/algorithms/spectemplates/ and are
not redistributed: pass their directory with --templates-dir. Method and
expectation are recorded in absorption_method.md. Aggregates only.
"""
import argparse
import hashlib
import io
import json
import sys
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import nnls

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doublet_check import C, REST, ZIP, original_fit, pair, ppm, summary  # noqa: E402

MASKS = ((4659.4, 500), (4687.0, 600), (4713.0, 400), (4741.4, 400), (4862.7, 900),
         (4923.3, 400), (4960.3, 700), (5008.24, 700), (5017.1, 500), (5199.6, 500))
SOURCES = (4790., 4815., 5060., 5095., 5130., 5160.)


def load_templates(folder):
    out, digest = [], hashlib.sha256()
    for k in range(23):
        path = folder / f'spDR2-{k:03d}.fit'
        digest.update(path.read_bytes())
        with fits.open(path, memmap=False) as h:
            flux = np.array(h[0].data[0], float)
            wave = 10 ** (h[0].header['COEFF0'] + h[0].header['COEFF1'] * np.arange(len(flux)))
        out.append((wave, flux / np.median(flux[(wave > 4500) & (wave < 5300)])))
    return out, digest.hexdigest()


def continuum(wave, flux, ivar, usable, z, templates):
    """Best NNLS template mix times a degree-4 polynomial on line-free pixels."""
    rest = wave / (1 + z)
    region = (rest > 4480) & (rest < 5320)
    lam = rest[region]
    free = usable[region] & (lam > 4500) & (lam < 5300)
    for centre, half in MASKS:
        free &= np.abs(C * np.log(lam / centre)) > half
    y, w = flux[region][free], np.sqrt(ivar[region][free])
    legendre = np.polynomial.legendre.legvander(2 * (lam - 4900) / 840, 4)
    best = None
    for sigma in (0, 60, 120, 180, 240):
        smooth = [(tw, gaussian_filter1d(tf, sigma / 69.03) if sigma else tf) for tw, tf in templates]
        for vel in (-120, -80, -40, 0, 40, 80, 120):
            basis = np.array([np.interp(lam * np.exp(-vel / C), tw, tf) for tw, tf in smooth]).T
            poly = np.ones(len(lam))
            for _ in range(3):
                weights = nnls(basis[free] * (poly[free] * w)[:, None], y * w, maxiter=2000)[0]
                mix = basis @ weights
                coef = np.linalg.lstsq(legendre[free] * (mix[free] * w)[:, None], y * w, rcond=None)[0]
                poly = legendre @ coef
            model = mix * poly
            chi = np.sum(((model[free] - y) * w) ** 2)
            if best is None or chi < best[0]:
                best = chi, model
    chi = best[0] / (free.sum() - 1)
    base = np.linalg.lstsq(legendre[free] * w[:, None], y * w, rcond=None)[0]
    chi_poly = np.sum(((legendre[free] @ base - y) * w) ** 2) / (free.sum() - 1)
    full = np.zeros_like(flux)
    full[region] = best[1]
    return full, region, chi, chi_poly


def measure(s, fit_line, z):
    """ppm and error with the quality cuts of the archived script."""
    value, error, a, b = pair(s, z)
    snr = [fit_line(s['wave'], s['flux'], s['ivar'], s['usable'], l * (1 + z))[2:] for l in REST]
    ok = min(x[0] for x in snr) >= 5 and max(x[1] for x in snr) < 4
    return value, error, a, b, ok, min(x[0] for x in snr)


def inject(s, fit_line, z, line_fit, rng):
    """Exact laboratory spacing on real line-free pixels of the same spectrum."""
    a, b = line_fit
    v0 = .5 * (a['v'] + b['v'])
    out = []
    for trial, _ in enumerate(SOURCES):
        t = dict(s, flux=s['flux'].copy(), ivar=s['ivar'].copy(), usable=s['usable'].copy())
        phase = rng.uniform(-35, 35)
        for line, (rest, amp) in enumerate(zip(REST, (b['amp'] / 2.98, b['amp']))):
            centre = rest * (1 + z) * np.exp((v0 + phase) / C)
            i = np.flatnonzero(np.abs(C * np.log(s['wave'] / (rest * (1 + z)))) < 1300)
            j = i + int(round(np.log10(SOURCES[(trial + 3 * line) % 6] / rest) / 1e-4))
            t['flux'][i] = s['flux'][j] + amp * np.exp(-.5 * (C * np.log(s['wave'][i] / centre) / b['sig']) ** 2)
            t['ivar'][i], t['usable'][i] = s['ivar'][j], s['usable'][j]
        try:
            value, error, fa, fb, ok, _ = measure(t, fit_line, z)
        except (ValueError, np.linalg.LinAlgError):
            continue
        if ok and min(fa['amp'], fb['amp']) > 0:
            out.append((value, error))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--templates-dir', type=Path, required=True)
    parser.add_argument('--out-dir', type=Path, required=True)
    args = parser.parse_args()
    warnings.filterwarnings('ignore', category=RuntimeWarning)
    path = Path(__file__).resolve()
    root = next((p for p in [Path.cwd(), *path.parents] if (p / ZIP).is_file()), None)
    if root is None:
        raise SystemExit(f'run from the repository root: {ZIP} not found')
    archive = zipfile.ZipFile(root / ZIP)
    fit_line = original_fit(archive)
    templates, digest = load_templates(args.templates_dir)
    table = pd.read_csv(io.BytesIO(archive.read('dublety.csv')))
    rng = {'raw': np.random.default_rng(139), 'subtracted': np.random.default_rng(139)}
    records, injected, chis = [], {'raw': [], 'subtracted': []}, []
    for row in table.itertuples():
        tag = f'{row.plate:04d}-{row.mjd:05d}-{row.fiberid:04d}'
        with fits.open(io.BytesIO(archive.read(f'spectra/{tag}.fits')), memmap=False) as h:
            d = h['COADD'].data
            s = dict(wave=10. ** d['loglam'].astype(float), flux=d['flux'].astype(float),
                     ivar=d['ivar'].astype(float), mask=np.array(d['and_mask']))
        s['usable'] = (s['ivar'] > 0) & (s['mask'] == 0) & np.isfinite(s['flux'])
        model, region, chi, chi_poly = continuum(s['wave'], s['flux'], s['ivar'], s['usable'], row.z, templates)
        sub = dict(s, flux=np.where(region, s['flux'] - model, s['flux']))
        chis.append((chi, chi_poly))
        rec = dict(plate=row.plate, original_ok=row.status == 'ok')
        for name, spec in (('raw', s), ('subtracted', sub)):
            try:
                value, error, a, b, ok, _ = measure(spec, fit_line, row.z)
            except (ValueError, np.linalg.LinAlgError):
                continue
            rec.update({name: value, name + '_err': error, name + '_ok': ok})
            if name == 'raw' and rec['original_ok']:
                cont = np.median(s['flux'][s['usable'] & (np.abs(C * np.log(s['wave'] / (REST[1] * (1 + row.z))) - 0) > 500)
                                          & (np.abs(C * np.log(s['wave'] / (REST[1] * (1 + row.z)))) < 850)])
                rec['ew'] = b['amp'] / cont * b['sig'] / C * REST[1] * np.sqrt(2 * np.pi)
            if rec['original_ok']:
                injected[name] += inject(spec, fit_line, row.z, (a, b), rng[name])
        records.append(rec)
    t = pd.DataFrame(records)

    def stats(frame, name):
        return summary(frame[name], frame[name + '_err'], frame.plate)

    paired = t[t.original_ok & t.subtracted.notna()].copy()
    edges = np.quantile(t[t.original_ok].ew, [1 / 3, 2 / 3])
    paired['tercile'] = np.searchsorted(edges, paired.ew)
    groups = {'all': paired, **{f'ew_{n}': paired[paired.tercile == k] for k, n in enumerate(('low', 'mid', 'high'))}}
    out = dict(label='post hoc stellar-continuum subtraction', templates_sha256=digest,
               median_continuum_chi2_red=dict(templates=float(np.median([c[0] for c in chis])),
                                              polynomial_only=float(np.median([c[1] for c in chis]))),
               paired={})
    for name, g in groups.items():
        shift = g.subtracted - g.raw
        out['paired'][name] = dict(raw=stats(g, 'raw'), subtracted=stats(g, 'subtracted'),
                                   mean_shift=float(shift.mean()),
                                   shift_se=float(shift.std(ddof=1) / np.sqrt(len(g))))
    own = t[t.subtracted_ok.fillna(False).astype(bool)]
    out['all_160_quality_cuts_after_subtraction'] = stats(own, 'subtracted')
    out['injection'] = {name: summary([x[0] for x in v], [x[1] for x in v]) for name, v in injected.items()}

    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / 'doublet-absorption.json').write_text(json.dumps(out, indent=1) + '\n', newline='\n')
    print(json.dumps(out))


if __name__ == '__main__':
    main()
