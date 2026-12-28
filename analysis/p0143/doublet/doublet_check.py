"""Post hoc diagnosis of the SDSS [O III] spacing offset (I-0139).

Reads results/sdss-sky/sdss-replay.zip from the repository in memory. fit_line is
compiled from the archived doublet.py so that the replication and the injections
use the original code. Writes aggregates only to --out-dir/doublet-check.json.
"""
import argparse
import ast
import hashlib
import io
import json
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares

C = 299792.458
REST = np.array([4960.295, 5008.239])
Q0 = (REST[1] - REST[0]) / REST.sum()
ZIP = 'results/sdss-sky/sdss-replay.zip'


def ppm(a, b):
    return 1e6 * ((b - a) / (a + b) / Q0 - 1)


def original_fit(archive):
    tree = ast.parse(archive.read('doublet.py').decode())
    body = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'fit_line']
    scope = dict(np=np, C=C, least_squares=least_squares)
    exec(compile(ast.Module(body, []), 'doublet.py', 'exec'), scope)
    return scope['fit_line']


def fit(wave, flux, ivar, usable, expected, window=850., order=1, vmax=330.,
        start=(0., 100.), exclude=None):
    """fit_line with adjustable choices; returns parameters and errors."""
    v = C * np.log(wave / expected)
    keep = usable & (np.abs(v) < window)
    if exclude is not None:
        keep &= ~exclude
    v, y, w = v[keep], flux[keep], np.sqrt(ivar[keep])
    if len(v) < 14 or sum(abs(v) < 160) < 3:
        raise ValueError('pixels')
    level = np.median(y[abs(v) > 350])
    n = order + 1
    p0 = [level] + [0] * order + [max(.01, max(y[abs(v) < 170]) - level), *start]
    lo = [-np.inf] * n + [0, -vmax, 28]
    hi = [np.inf] * n + [np.inf, vmax, 260]

    def res(p):
        cont = sum(p[k] * (v / 850) ** k for k in range(n))
        return (cont + p[n] * np.exp(-.5 * ((v - p[n + 1]) / p[n + 2]) ** 2) - y) * w

    r = least_squares(res, p0, bounds=(lo, hi))
    if not r.success or np.any(r.active_mask):
        raise ValueError('fit_boundary')
    cov = np.linalg.inv(r.jac.T @ r.jac) * max(1, np.sum(r.fun ** 2) / (len(y) - len(p0)))
    return dict(v=r.x[n + 1], ev=np.sqrt(cov[n + 1, n + 1]), amp=r.x[n],
                sig=r.x[n + 2], center=expected * np.exp(r.x[n + 1] / C))


def joint(s, z):
    """Both lines together: one width, free amplitudes and continua."""
    parts = []
    for rest in REST:
        v = C * np.log(s['wave'] / (rest * (1 + z)))
        k = s['usable'] & (np.abs(v) < 850)
        parts.append((v[k], s['flux'][k], np.sqrt(s['ivar'][k])))

    def res(p):
        out = []
        for i, (v, y, w) in enumerate(parts):
            c0, c1, a = p[3 * i:3 * i + 3]
            centre = p[6] if i == 0 else p[6] + p[7]
            out.append((c0 + c1 * v / 850 + a * np.exp(-.5 * ((v - centre) / p[8]) ** 2) - y) * w)
        return np.concatenate(out)

    p0 = []
    for v, y, _ in parts:
        level = np.median(y[abs(v) > 350])
        p0 += [level, 0, max(.01, y[abs(v) < 170].max() - level)]
    p0 += [0, 0, 100]
    lo = [-np.inf, -np.inf, 0] * 2 + [-330, -150, 28]
    hi = [np.inf] * 6 + [330, 150, 260]
    r = least_squares(res, p0, bounds=(lo, hi))
    if not r.success or np.any(r.active_mask):
        raise ValueError('fit_boundary')
    n = sum(len(p[0]) for p in parts)
    cov = np.linalg.inv(r.jac.T @ r.jac) * max(1, np.sum(r.fun ** 2) / (n - 9))
    a = REST[0] * (1 + z) * np.exp(r.x[6] / C)
    b = REST[1] * (1 + z) * np.exp((r.x[6] + r.x[7]) / C)
    scale = 1e6 / C * (1 - Q0 ** 2) / (2 * Q0)
    return ppm(a, b), np.sqrt(cov[7, 7]) * scale


def pair(s, z, rest=REST, shift=1.0, **kw):
    a = fit(s['wave'] * shift, s['flux'], s['ivar'], s['usable'], rest[0] * (1 + z), **kw)
    b = fit(s['wave'] * shift, s['flux'], s['ivar'], s['usable'], rest[1] * (1 + z), **kw)
    scale = 1e6 / C * (1 - Q0 ** 2) / (2 * Q0)
    return ppm(a['center'], b['center']), scale * np.hypot(a['ev'], b['ev']), a, b


def summary(values, errors=None, plates=None):
    x = np.asarray(values, float)
    out = dict(n=int(len(x)), mean=float(x.mean()), median=float(np.median(x)),
               se=float(x.std(ddof=1) / np.sqrt(len(x))))
    if errors is not None:
        w = np.asarray(errors, float) ** -2
        m = np.sum(w * x) / w.sum()
        out.update(ivw_mean=float(m), ivw_se_formal=float(w.sum() ** -.5),
                   ivw_chi2_red=float(np.sum(w * (x - m) ** 2) / (len(x) - 1)))
        if plates is not None:
            g = pd.Series(w * (x - m)).groupby(np.asarray(plates)).sum().to_numpy()
            out['ivw_se_plate'] = float(np.sqrt(len(g) / (len(g) - 1) * np.sum(g ** 2)) / w.sum())
    return out


def variant(rows, func, base):
    """Run func on every accepted spectrum and compare on the common subset."""
    vals, errs, ref, plates, failed = [], [], [], [], 0
    for r, b in zip(rows, base):
        try:
            value, error = func(r)[:2]
        except (ValueError, np.linalg.LinAlgError):
            failed += 1
            continue
        vals.append(value), errs.append(error), ref.append(b), plates.append(r['plate'])
    out = summary(vals, errs, plates)
    out.update(failed=failed, paired_shift=float(np.mean(np.subtract(vals, ref))),
               paired_se=float(np.std(np.subtract(vals, ref), ddof=1) / np.sqrt(len(vals))))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out-dir', type=Path, required=True)
    args = parser.parse_args()
    warnings.filterwarnings('ignore', category=RuntimeWarning)
    path = Path(__file__).resolve()
    root = next((p for p in [Path.cwd(), *path.parents] if (p / ZIP).is_file()), None)
    if root is None:
        raise SystemExit(f'run from the repository root: {ZIP} not found')
    raw = (root / ZIP).read_bytes()
    z_arch = zipfile.ZipFile(io.BytesIO(raw))
    fit_line = original_fit(z_arch)
    table = pd.read_csv(io.BytesIO(z_arch.read('dublety.csv')))
    rows = []
    for row in table[table.status == 'ok'].itertuples():
        tag = f'{row.plate:04d}-{row.mjd:05d}-{row.fiberid:04d}'
        with fits.open(io.BytesIO(z_arch.read(f'spectra/{tag}.fits')), memmap=False) as h:
            d = h['COADD'].data
            s = dict(loglam=d['loglam'].astype(float), flux=d['flux'].astype(float),
                     ivar=d['ivar'].astype(float), mask=np.array(d['and_mask']))
        s['wave'] = 10. ** s['loglam']
        s['usable'] = (s['ivar'] > 0) & (s['mask'] == 0) & np.isfinite(s['flux']) & np.isfinite(s['ivar'])
        s.update(z=row.z, plate=row.plate, mjd=row.mjd, shell=row.shell, ppm=row.ppm,
                 err=row.ppm_err, sn=min(row.red_sn, row.blue_sn), sky=row.skyline)
        s.update(d4000=row.d4000)
        v = C * np.log(s['wave'] / (REST[1] * (1 + row.z)))
        near_red = fit(s['wave'], s['flux'], s['ivar'], s['usable'], REST[1] * (1 + row.z))
        cont = np.median(s['flux'][s['usable'] & (np.abs(v) > 500) & (np.abs(v) < 850)])
        s['ew'] = near_red['amp'] / cont * near_red['sig'] / C * REST[1] * np.sqrt(2 * np.pi)
        rows.append(s)
    base = np.array([r['ppm'] for r in rows])
    out = dict(label='post hoc diagnosis', zip_sha256=hashlib.sha256(raw).hexdigest())

    # Replication with the archived function.
    rep = []
    for r in rows:
        c = [fit_line(r['wave'], r['flux'], r['ivar'], r['usable'], l * (1 + r['z']))[0] for l in REST]
        rep.append(ppm(*c))
    out['replication'] = dict(summary(base, [r['err'] for r in rows], [r['plate'] for r in rows]),
                              max_abs_difference=float(np.max(np.abs(np.array(rep) - base))))
    out['grid_dloglam'] = [float(min(np.diff(r['loglam']).min() for r in rows)),
                           float(max(np.diff(r['loglam']).max() for r in rows))]

    # Laboratory values: Edlen-type conversion used by SDSS applied to NIST air values.
    air = np.array([4958.911, 5006.843])
    vac = air.copy()
    for _ in range(5):
        vac = air * (1 + 2.735182e-4 + 131.4182 / vac ** 2 + 2.76249e8 / vac ** 4)
    out['wavelengths'] = dict(used=REST.tolist(), air=air.tolist(), converted_vacuum=vac.tolist(),
                              estimate_against_converted=float(np.mean(base) - 1e6 * (((vac[1] - vac[0]) / vac.sum()) / Q0 - 1)),
                              estimate_against_air=float(np.mean(base) - 1e6 * (((air[1] - air[0]) / air.sum()) / Q0 - 1)))

    nist = np.array([4960.295, 5008.240])  # NIST ASD Ritz vacuum values
    out['wavelengths']['estimate_against_nist'] = float(np.mean(base) - 1e6 * (((nist[1] - nist[0]) / nist.sum()) / Q0 - 1))

    heI = 5017.077

    def near(s, rest_line, centre, half=220.):
        shift = C * np.log(centre / rest_line)
        return np.abs(C * np.log(s['wave'] / (rest_line * (1 + s['z']))) - shift) < half

    def mask_he(sign):
        def run(r):
            v0 = C * np.log(heI / REST[1])
            a = fit(r['wave'], r['flux'], r['ivar'], r['usable'], REST[0] * (1 + r['z']))
            ex = np.abs(C * np.log(r['wave'] / (REST[1] * (1 + r['z']))) - sign * v0) < 220
            b = fit(r['wave'], r['flux'], r['ivar'], r['usable'], REST[1] * (1 + r['z']), exclude=ex)
            scale = 1e6 / C * (1 - Q0 ** 2) / (2 * Q0)
            return ppm(a['center'], b['center']), scale * np.hypot(a['ev'], b['ev'])
        return run

    def reweight(kind):
        def run(r):
            s = dict(r)
            if kind == 'uniform':
                s['ivar'] = np.where(r['ivar'] > 0, np.median(r['ivar'][r['ivar'] > 0]), 0)
            elif kind == 'smoothed':
                sm = pd.Series(np.where(r['ivar'] > 0, r['ivar'], np.nan)).rolling(41, center=True, min_periods=5).median()
                s['ivar'] = np.where(r['ivar'] > 0, sm.to_numpy(), 0)
            else:
                s['usable'] = (r['ivar'] > 0) & np.isfinite(r['flux'])
            return pair(s, r['z'])
        return run

    tests = {
        'identity_refit': lambda r: pair(r, r['z']),
        'half_pixel_plus': lambda r: pair(r, r['z'], shift=10 ** .5e-4),
        'mask_HeI_5016': mask_he(1),
        'mask_mirror_of_HeI': mask_he(-1),
        'continuum_constant': lambda r: pair(r, r['z'], order=0),
        'continuum_quadratic': lambda r: pair(r, r['z'], order=2),
        **{f'window_{w}': (lambda r, w=w: pair(r, r['z'], window=w)) for w in (550, 700, 1000, 1200)},
        'bounds_600': lambda r: pair(r, r['z'], vmax=600),
        'start_plus150': lambda r: pair(r, r['z'], start=(150, 180)),
        'start_minus150': lambda r: pair(r, r['z'], start=(-150, 60)),
        'weights_uniform': reweight('uniform'),
        'weights_smoothed': reweight('smoothed'),
        'ignore_and_mask': reweight('mask'),
        'joint_shared_width': lambda r: joint(r, r['z']),
    }
    out['variants'] = {name: variant(rows, func, base) for name, func in tests.items()}

    err = np.array([r['err'] for r in rows])
    sn = np.array([r['sn'] for r in rows])
    plates = np.array([r['plate'] for r in rows])
    groups = {f'sn_{lo}_{hi}': (sn >= lo) & (sn < hi) for lo, hi in ((5, 8), (8, 12), (12, 20), (20, 1e9))}
    for k in range(1, 5):
        groups[f'shell_{k}'] = np.array([r['shell'] == k for r in rows])
    groups['sky_clear'] = np.array([r['sky'] == 0 for r in rows])
    groups['all_pixels_usable'] = np.array([all(np.all(r['usable'][np.abs(C * np.log(r['wave'] / (l * (1 + r['z'])))) < 400]) for l in REST) for r in rows])
    groups['some_pixels_unusable'] = ~groups['all_pixels_usable']
    mjd = np.array([r['mjd'] for r in rows])
    groups['early_mjd'] = mjd <= np.median(mjd)
    groups['late_mjd'] = mjd > np.median(mjd)
    for key in ('ew', 'd4000'):
        x = np.array([r[key] for r in rows])
        edges = np.quantile(x, [1 / 3, 2 / 3])
        for k, name in enumerate(('low', 'mid', 'high')):
            groups[f'{key}_{name}'] = np.searchsorted(edges, x) == k
    out['groups'] = {k: summary(base[m], err[m], plates[m]) for k, m in groups.items() if m.sum() > 4}

    # Robust estimators of the same 141 values, plate bootstrap.
    rng = np.random.default_rng(139)
    ids = [np.flatnonzero(plates == p) for p in np.unique(plates)]
    boot = []
    for _ in range(4000):
        i = np.concatenate([ids[j] for j in rng.integers(len(ids), size=len(ids))])
        w = err[i] ** -2
        boot.append((base[i].mean(), np.median(base[i]), np.sum(w * base[i]) / w.sum()))
    out['bootstrap_95'] = {name: np.percentile(np.array(boot)[:, k], [2.5, 97.5]).tolist()
                           for k, name in enumerate(('mean', 'median', 'ivw'))}

    # Injection: exact laboratory spacing on real line-free noise of the same spectrum.
    sources = (4790., 4815., 5060., 5095., 5130., 5160.)
    step = 1e-4
    records = {'transplanted_noise': [], 'gaussian_noise_line_ivar': []}
    for index, r in enumerate(rows):
        a, b = pair(r, r['z'])[2:]
        sig, v0 = b['sig'], .5 * (a['v'] + b['v'])
        amps = (b['amp'] / 2.98, b['amp'])
        for trial, src in enumerate(sources):
            for kind in records:
                s = dict(r, flux=r['flux'].copy(), ivar=r['ivar'].copy(), usable=r['usable'].copy())
                phase = rng.uniform(-35, 35)
                for line, (rest, amp) in enumerate(zip(REST, amps)):
                    centre = rest * (1 + r['z']) * np.exp((v0 + phase) / C)
                    i = np.flatnonzero(np.abs(C * np.log(r['wave'] / (rest * (1 + r['z'])))) < 1300)
                    signal = amp * np.exp(-.5 * (C * np.log(r['wave'][i] / centre) / sig) ** 2)
                    if kind == 'transplanted_noise':
                        other = sources[(trial + 3 * line) % len(sources)]
                        j = i + int(round(np.log10(other / rest) / step))
                        s['flux'][i] = r['flux'][j] + signal
                        s['ivar'][i], s['usable'][i] = r['ivar'][j], r['usable'][j]
                    else:
                        cont = np.median(r['flux'][i])
                        noise = rng.standard_normal(len(i)) / np.sqrt(np.where(r['ivar'][i] > 0, r['ivar'][i], 1))
                        s['flux'][i] = cont + signal + noise
                try:
                    value, error, fa, fb = pair(s, r['z'])
                    snr = [fit_line(s['wave'], s['flux'], s['ivar'], s['usable'], l * (1 + r['z']))[2:] for l in REST]
                except (ValueError, np.linalg.LinAlgError):
                    continue
                if min(x[0] for x in snr) < 5 or max(x[1] for x in snr) >= 4:
                    continue
                records[kind].append((value, error, index, min(x[0] for x in snr), trial))
    out['injection'] = {}
    for kind, rec in records.items():
        t = pd.DataFrame(rec, columns=['ppm', 'err', 'spectrum', 'sn', 'trial'])
        per = t.groupby('spectrum').ppm.mean()
        item = summary(t.ppm, t.err)
        item['mean_over_spectra'] = float(per.mean())
        item['se_over_spectra'] = float(per.std(ddof=1) / np.sqrt(len(per)))
        item['sn_bins'] = {f'{lo}_{hi}': summary(g.ppm, g.err) for lo, hi in ((5, 8), (8, 12), (12, 20), (20, 1e9))
                           for g in [t[(t.sn >= lo) & (t.sn < hi)]] if len(g) > 4}
        if kind == 'transplanted_noise':
            item['by_blue_source_window'] = {f'{sources[k]:.0f}': summary(g.ppm, g.err) for k, g in t.groupby('trial')}
        out['injection'][kind] = item

    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / 'doublet-check.json').write_text(json.dumps(out, indent=1) + '\n', newline='\n')
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
