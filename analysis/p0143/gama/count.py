"""Aggregate covariate counts and the G2 gate. Usage: count.py DATA_DIR [--zip REPLAY_ZIP] [--out counts.json]

Reads no oxygen or emission-line quantity: from the SDSS replay only
ra, dec, z, d4000, lgm_tot_p50 and the 13 class labels.
"""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ARGS = argparse.ArgumentParser()
ARGS.add_argument('data', type=Path)
ARGS.add_argument('--zip', type=Path, default=None)
ARGS.add_argument('--out', type=Path, default=HERE / 'counts.json')


def xyz(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack((np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)))


def good_d(d, e):
    return d.between(0.5, 3) & (e > 0) & (e <= 0.2)


def percentiles(a):
    return [float(v) for v in np.percentile(a, [16, 50, 84])]


def main():
    args = ARGS.parse_args()
    archive = args.zip or HERE.parents[2] / 'results/sdss-sky/sdss-replay.zip'
    with ZipFile(archive) as z:
        dev = pd.read_csv(z.open('galaktyki.csv.gz'), compression='gzip',
                          usecols=['ra', 'dec', 'z', 'd4000', 'lgm_tot_p50'])
        registry = pd.read_csv(z.open('wspolne-populacje.csv'), usecols=['mass_bin', 'd_bin'])
    classes = sorted({(int(a), int(b)) for a, b in registry.itertuples(index=False)})
    assert len(classes) == 13
    names = [f'{a}/{b}' for a, b in classes]
    g = pd.concat([pd.read_csv(args.data / f'base_{k}.csv', dtype={'SPECID': str}) for k in ('near', 'mid', 'far')],
                  ignore_index=True)
    extra = pd.read_csv(args.data / 'aat_extra.csv', dtype={'SPECID': str})
    assert g.CATAID.is_unique and extra.CATAID.is_unique
    g['shell'] = np.searchsorted([0.06, 0.10, 0.14], g.Z, side='right') + 1
    tree = cKDTree(xyz(dev.ra.to_numpy(float), dev.dec.to_numpy(float)))
    dist, index = tree.query(xyz(g.RA.to_numpy(), g.DEC.to_numpy()),
                             distance_upper_bound=2 * np.sin(np.radians(1 / 3600) / 2))
    g['dev'] = np.isfinite(dist)
    g['dev_ix'] = np.where(g.dev, index, -1)
    g['okD'] = good_d(g.D4000N, g.D4000N_ERR)
    g['logM_tot'] = g.logmstar + np.log10(g.fluxscale.where(g.fluxscale > 0))
    g['okM'] = g.logmstar.between(6, 13) & (g.fluxscale > 0)

    # Harmonization (V2), fitted on covariates of SDSS-sourced overlap objects.
    cal = g[g.dev & (g.SURVEY_CODE == 1) & g.okD & g.okM]
    ref = dev.iloc[cal.dev_ix.to_numpy()]
    x, y = cal.D4000N.to_numpy(), ref.d4000.to_numpy()
    keep = np.abs(y - x - np.median(y - x)) < 0.4
    coef = np.polyfit(x[keep], y[keep], 1)
    mass_offset = float(np.median(ref.lgm_tot_p50.to_numpy() - cal.logM_tot.to_numpy()))
    same_class = lambda d, m: float(np.mean((np.floor(10 * d) == np.floor(10 * y))
                                            & (np.floor(4 * m) == np.floor(4 * ref.lgm_tot_p50.to_numpy()))))

    def labels(frame, variant):
        d, m = frame.D4000N, frame.logM_tot
        if variant == 'V2':
            d, m = d * coef[0] + coef[1], m + mass_offset
        if variant == 'V3':
            m = frame.logmstar
        mb, db = np.floor(4 * m), np.floor(10 * d)
        result = pd.Series(-1, index=frame.index)
        for k, (a, b) in enumerate(classes):
            result[(mb == a) & (db == b) & frame.okD & frame.okM] = k
        return result

    def table(frame, lab, column=None):
        hit = (lambda k, s: (lab == k) & (frame['shell'] == s) & (True if column is None else column))
        return {name: [int(hit(k, s).sum()) for s in (1, 2, 3, 4)] for k, name in enumerate(names)}

    def gate(counts, i=1, j=4):
        return sum(v[i - 1] >= 30 and v[j - 1] >= 30 for v in counts.values())

    # (a2): best AAOmega spectrum of every object, also where the best redshift is external.
    ex = extra.set_index('CATAID')
    a2 = g[(g.SURVEY_CODE == 5) | g.CATAID.isin(ex.index)].copy()
    moved = a2.SURVEY_CODE != 5
    a2.loc[moved, 'D4000N'] = ex.D4000N.reindex(a2.CATAID[moved]).to_numpy()
    a2.loc[moved, 'D4000N_ERR'] = ex.D4000N_ERR.reindex(a2.CATAID[moved]).to_numpy()
    a2['okD'] = good_d(a2.D4000N, a2.D4000N_ERR)
    either = g.SURVEY_CODE.isin([1, 5])
    samples = {'a1_best_is_AAOmega': g[g.SURVEY_CODE == 5], 'a2_any_AAOmega': a2,
               'b_AAOmega_or_SDSS': g[either], 'b_mainsurvey': g[either & (g.SURVEY_CLASS >= 3)]}

    # Indicative line-selection survival: share of SDSS-sourced objects present in the development sample.
    s1 = g[g.SURVEY_CODE == 1]
    lab1 = labels(s1, 'V2')
    total, found = table(s1, lab1), table(s1, lab1, s1.dev)

    out = {'gate': 'at least 8 of 13 classes with >=30 galaxies in both near and far',
           'classes': names, 'shell_order': [1, 2, 3, 4],
           'replay_zip_sha256': hashlib.sha256(archive.read_bytes()).hexdigest(),
           'inputs_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in sorted(args.data.glob('*.csv')) if p.stem.startswith(('base_', 'aat_'))},
           'calibration': {'n': int(len(cal)), 'wide_minus_narrow_16_50_84': percentiles(y - x),
                           'wide_from_narrow_slope_intercept': coef.tolist(),
                           'residual_16_50_84': percentiles(y - np.polyval(coef, x)),
                           'sdss_minus_gama_total_mass_16_50_84': percentiles(ref.lgm_tot_p50.to_numpy() - cal.logM_tot.to_numpy()),
                           'same_class_V1': same_class(x, cal.logM_tot.to_numpy()),
                           'same_class_V2': same_class(np.polyval(coef, x), cal.logM_tot.to_numpy() + mass_offset)},
           'samples': {}}
    pair = g[(g.SURVEY_CODE == 1) & g.okD & g.CATAID.isin(ex.index)]
    other = ex.reindex(pair.CATAID)
    ok = good_d(other.D4000N, other.D4000N_ERR).to_numpy()
    out['paired_AAOmega_minus_SDSS_D4000N'] = {'n': int(ok.sum()), 'p16_50_84': percentiles(
        other.D4000N.to_numpy()[ok] - pair.D4000N.to_numpy()[ok])}

    for name, frame in samples.items():
        record = {'shell_counts': {}}
        for s in (1, 2, 3, 4):
            t = frame[frame['shell'] == s]
            record['shell_counts'][s] = {k: int(v.sum()) for k, v in {
                'spectra_nq_gt_2': t.CATAID > 0, 'good_D4000N': t.okD, 'mass_record': t.logmstar.notna(),
                'good_D4000N_and_mass': t.okD & t.okM, 'petrosian_r50': t.PETROR50_R > 0,
                'grouped': t.GroupID > 0, 'ungrouped': t.GroupID == 0, 'iterative_central': t.RankIterCen == 1,
                'sdss_development_overlap': t.dev}.items()}
        no_cut = frame.copy()
        no_cut['okD'] = frame.D4000N.between(0.5, 3) & (frame.D4000N_ERR > 0)
        for variant in ('V1', 'V2', 'V3'):
            lab = labels(frame, variant)
            counts, overlap = table(frame, lab), table(frame, lab, frame.dev)
            clean = {k: [a - b for a, b in zip(v, overlap[k])] for k, v in counts.items()}
            record[variant] = {'G2_classes': gate(counts), 'G2_pass': gate(counts) >= 8,
                               'G2_classes_excluding_overlap': gate(clean),
                               'G2_classes_without_D4000N_error_cut': gate(table(no_cut, labels(no_cut, variant))),
                               'post_gate_pairs': {'2v4': gate(counts, 2, 4), '3v4': gate(counts, 3, 4), '2v3': gate(counts, 2, 3)},
                               'per_class': counts, 'per_class_overlap': overlap,
                               'per_class_grouped': table(frame, lab, frame.GroupID > 0),
                               'per_class_ungrouped': table(frame, lab, frame.GroupID == 0)}
        expected = {k: [v * found[k][i] / total[k][i] if total[k][i] else 0 for i, v in enumerate(row)]
                    for k, row in record['V2']['per_class'].items()}
        record['V2_G2_classes_expected_after_line_selection'] = gate(expected)
        out['samples'][name] = record

    g23 = g[(g.DEC < -25) & (g.SURVEY_CODE == 5) & (g['shell'] == 1)]
    out['g23_near_AAOmega_without_mass'] = {
        'spectra': len(g23), 'good_D4000N_in_class_range': int((g23.okD & (g23.D4000N >= 1.2) & (g23.D4000N < 1.8)).sum())}
    args.out.write_text(json.dumps(out, indent=1) + '\n', encoding='utf-8')
    for name, record in out['samples'].items():
        print(name, {v: (record[v]['G2_classes'], record[v]['G2_classes_excluding_overlap']) for v in ('V1', 'V2', 'V3')})


if __name__ == '__main__':
    main()
