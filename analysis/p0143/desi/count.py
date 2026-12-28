"""Covariate-only class counts on DESI DR1 main-bright FastSpecFit files (see predeclaration.md).

usage: python -I count.py OUT.json SDSS_REPLAY.zip FILE_URL [FILE_URL ...]
Only the primary header, METADATA and SPECPHOT HDUs are requested; FASTSPEC is never requested.
Everything is held in memory; only aggregate counts are written. A later file is processed only
if the first file downloaded within 200 s.
"""
import concurrent.futures as cf
import csv, datetime, gzip, io, json, re, sys, time, urllib.request, zipfile
import numpy as np

WANT_META = {'TARGETID', 'RA', 'DEC', 'Z', 'ZWARN', 'DELTACHI2', 'SPECTYPE', 'BGS_TARGET'}
WANT_PHOT = {'TARGETID', 'LOGMSTAR', 'DN4000', 'DN4000_IVAR'}
CODE = {'L': 'S1', 'B': 'u1', 'I': '>i2', 'J': '>i4', 'K': '>i8', 'E': '>f4', 'D': '>f8'}
WIDTH = {'L': 1, 'B': 1, 'I': 2, 'J': 4, 'K': 8, 'E': 4, 'D': 8, 'A': 1}
requests_log = []


def now():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def fetch(url, start, n):
    for attempt in range(3):
        try:
            requests_log.append(f'{now()} GET bytes={start}-{start+n-1} {url}')
            req = urllib.request.Request(url, headers={'Range': f'bytes={start}-{start+n-1}',
                                                       'User-Agent': 'research-client'})
            with urllib.request.urlopen(req, timeout=90) as f:
                assert f.status == 206
                data = f.read()
            assert len(data) == n
            return data
        except Exception:
            if attempt == 2:
                raise
            time.sleep(3)


def fetch_parallel(url, start, n, chunk=24 << 20, workers=8):
    buf = bytearray(n)

    def one(off):
        size = min(chunk, n - off)
        buf[off:off + size] = fetch(url, start + off, size)

    with cf.ThreadPoolExecutor(workers) as pool:
        list(pool.map(one, range(0, n, chunk)))
    return buf


def header(url, off):
    raw, h = fetch(url, off, 2880 * 12), {}
    for i in range(0, len(raw), 80):
        card = raw[i:i + 80].decode('ascii', 'replace')
        if card.startswith('END '):
            return h, off + (i + 80 + 2879) // 2880 * 2880
        if card[8:10] == '= ':
            v = card[10:].strip()
            v = v[1:v.index("'", 1)] if v.startswith("'") else v.split('/')[0]
            h[card[:8].strip()] = v.strip()
    raise RuntimeError('FITS header END not found')


def table(url, off, want, expect):
    h, data = header(url, off)
    assert h['EXTNAME'] == expect and int(h.get('PCOUNT', 0)) == 0, h.get('EXTNAME')
    names, formats, offsets, o = [], [], [], 0
    for i in range(1, int(h['TFIELDS']) + 1):
        m = re.match(r'(\d*)([LBIJKEDA])', h[f'TFORM{i}'])
        rep, t = int(m[1] or 1), m[2]
        if h[f'TTYPE{i}'] in want:
            names.append(h[f'TTYPE{i}'])
            offsets.append(o)
            formats.append(f'S{rep}' if t == 'A' else CODE[t])
        o += rep * WIDTH[t]
    row, nrow = int(h['NAXIS1']), int(h['NAXIS2'])
    assert o == row and set(names) == want
    raw = fetch_parallel(url, data, row * nrow)
    a = np.frombuffer(raw, dtype=np.dtype(dict(names=names, formats=formats, offsets=offsets, itemsize=row)))
    cols = {k: np.array(a[k]) for k in names}
    return cols, data + (row * nrow + 2879) // 2880 * 2880, nrow, row * nrow


def read_development(zpath):
    zf = zipfile.ZipFile(zpath)
    name = [n for n in zf.namelist() if n.endswith('galaktyki.csv.gz')][0]
    ra, dec = [], []
    for r in csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(zf.read(name))))):
        ra.append(float(r['ra']))
        dec.append(float(r['dec']))
    return np.array(ra), np.array(dec)


def xyz(ra, dec):
    a, b = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]


def cells(ra, dec):
    # 1 deg x 1 deg at the equator, equal area: uniform in RA and in sin(Dec)
    step = np.sin(np.radians(1.0))
    return (np.floor(ra % 360).astype(np.int64) * 1000
            + np.floor((np.sin(np.radians(dec)) + 1) / step).astype(np.int64))


def class_counts(mb, db, near, far, sel):
    out = {}
    for key, shell in (('near', near), ('far', far)):
        s = sel & shell
        pairs, n = np.unique(np.c_[mb[s], db[s]], axis=0, return_counts=True)
        for (m, d), c in zip(pairs.tolist(), n.tolist()):
            out.setdefault((m, d), {'near': 0, 'far': 0})[key] = c
    return out


def summarise(counts):
    kept = [dict(mass_bin=m, d_bin=d, **v) for (m, d), v in sorted(counts.items())
            if v['near'] >= 30 and v['far'] >= 30]
    return dict(n_classes_ge30_both=len(kept), gate_pass=len(kept) >= 8,
                near_in_kept=sum(c['near'] for c in kept), far_in_kept=sum(c['far'] for c in kept),
                classes=kept)


def process(d, dev_tree, dev_cells):
    z = d['Z']
    good = ((np.char.strip(d['SPECTYPE'].astype(str)) == 'GALAXY') & (d['ZWARN'] == 0)
            & (d['DELTACHI2'] > 40) & ((d['BGS_TARGET'] & 2) != 0))
    with np.errstate(invalid='ignore', divide='ignore'):
        dq = ((d['DN4000'] >= 0.5) & (d['DN4000'] <= 3) & (d['DN4000_IVAR'] > 0)
              & (1 / np.sqrt(d['DN4000_IVAR']) <= 0.2) & np.isfinite(d['LOGMSTAR']) & (d['LOGMSTAR'] > 0))
    first = np.zeros(len(z), bool)
    first[np.unique(d['TARGETID'], return_index=True)[1]] = True
    base = good & first
    near, far = (z > 0.02) & (z < 0.06), (z >= 0.14) & (z < 0.22)
    sel = base & dq
    idx = np.where(sel & (near | far))[0]
    mb = np.zeros(len(z), np.int64)
    db = np.zeros(len(z), np.int64)
    mb[idx] = np.floor(4 * d['LOGMSTAR'][idx].astype(float)).astype(np.int64)
    db[idx] = np.floor(10 * d['DN4000'][idx].astype(float)).astype(np.int64)
    dist, _ = dev_tree.query(xyz(d['RA'][idx], d['DEC'][idx]),
                             distance_upper_bound=2 * np.sin(np.radians(1 / 3600) / 2))
    matched = np.zeros(len(z), bool)
    matched[idx] = np.isfinite(dist)
    cell = cells(d['RA'], d['DEC'])
    outside = ~np.isin(cell, dev_cells)
    occupied = np.unique(cell[base])
    n = lambda m: int(m.sum())
    info = dict(
        rows=len(z), bgs_bright_good_galaxies=n(base), with_quality_covariates=n(sel),
        near_good=n(base & near), near_used=n(sel & near), far_good=n(base & far), far_used=n(sel & far),
        near_matched_development=n(sel & near & matched), far_matched_development=n(sel & far & matched),
        occupied_cells=len(occupied), occupied_cells_outside=int((~np.isin(occupied, dev_cells)).sum()),
        near_used_outside_footprint=n(sel & near & outside), far_used_outside_footprint=n(sel & far & outside),
        z_partition_check=[n(base), n(base & (z <= 0.02)) + n(base & near) + n(base & (z >= 0.06) & (z < 0.14))
                           + n(base & far) + n(base & (z >= 0.22)) + n(base & ~np.isfinite(z))])
    counts = dict(all=class_counts(mb, db, near, far, sel),
                  unmatched=class_counts(mb, db, near, far, sel & ~matched),
                  outside_footprint=class_counts(mb, db, near, far, sel & outside))
    return info, counts, d['TARGETID'][base]


def merge(into, add):
    for k, v in add.items():
        t = into.setdefault(k, {'near': 0, 'far': 0})
        t['near'] += v['near']
        t['far'] += v['far']


def main():
    from scipy.spatial import cKDTree
    out, zpath, urls = sys.argv[1], sys.argv[2], sys.argv[3:]
    ra, dec = read_development(zpath)
    dev_tree, dev_cells = cKDTree(xyz(ra, dec)), np.unique(cells(ra, dec))
    result = dict(started=now(), development_galaxies=len(ra), development_cells=len(dev_cells), files=[])
    pooled, seen = {}, []
    for i, url in enumerate(urls):
        if i and result['files'][0]['download_seconds'] > 200:
            result['skipped'] = urls[i:]
            break
        t0 = time.time()
        _, off = header(url, 0)
        meta, off, nm, bm = table(url, off, WANT_META, 'METADATA')
        phot, off, np_, bp = table(url, off, WANT_PHOT, 'SPECPHOT')
        assert nm == np_ and np.array_equal(meta['TARGETID'], phot['TARGETID'])
        seconds = round(time.time() - t0, 1)
        meta.update(phot)
        info, counts, ids = process(meta, dev_tree, dev_cells)
        del meta, phot
        seen.append(ids)
        result['files'].append(dict(url=url, bytes_downloaded=bm + bp + 3 * 2880 * 12,
                                    download_seconds=seconds, finished=now(), **info,
                                    **{k: summarise(v) for k, v in counts.items()}))
        for k, v in counts.items():
            merge(pooled.setdefault(k, {}), v)
        ids_all = np.concatenate(seen)
        result['duplicate_targetids_across_files'] = int(len(ids_all) - len(np.unique(ids_all)))
        result['pooled'] = {k: summarise(v) for k, v in pooled.items()}
        result['finished'] = now()
        result['requests'] = requests_log
        with open(out, 'w', encoding='utf-8') as f:
            json.dump(result, f, indent=1)
        top = result['files'][-1]
        print(url.rsplit('/', 1)[1], seconds, 's', top['bytes_downloaded'] / 1e6, 'MB',
              {k: top[k]['n_classes_ge30_both'] for k in counts}, flush=True)


if __name__ == '__main__':
    main()
