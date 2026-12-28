"""Limited public IRSA image-metadata slice; no target or image data fetched."""
import collections
import argparse
import datetime
import hashlib
import json
import statistics
import time
import urllib.parse
import urllib.request
from astropy.io import ascii


def main(fields=(375,)):
    start = time.perf_counter()
    field_clause = '(' + ' OR '.join(f'field={int(f)}' for f in fields) + ')'
    where = field_clause + ' AND obsjd>=2458288.5 AND obsjd<2458295.5'
    url = 'https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?' + urllib.parse.urlencode({'WHERE': where})
    with urllib.request.urlopen(url, timeout=45) as response:
        body = response.read(5_000_001)
    if len(body) > 5_000_000:
        raise ValueError('Metadata budget exceeded')
    table = ascii.read(body.decode(), format='ipac')
    keys, exposures, bands = collections.Counter(), {}, {}
    for row in table:
        assert int(row['field']) in fields and 2458288.5 <= float(row['obsjd']) < 2458295.5
        exp, rcid, band = int(row['expid']), int(row['rcid']), str(row['filtercode'])
        keys[(exp, rcid, band)] += 1
        exposures.setdefault(exp, []).append(row)
        bands.setdefault(band, {'quadrant_records': 0, 'bad_bit25_records': 0, 'exposures': set()})
        bands[band]['quadrant_records'] += 1
        bands[band]['bad_bit25_records'] += bool(int(row['infobits']) & (1 << 25))
        bands[band]['exposures'].add(exp)
    for rows in exposures.values():
        if len({(float(r['obsjd']), str(r['filtercode']), int(r['field'])) for r in rows}) != 1:
            raise ValueError('Exposure has inconsistent time or band; do not collapse')
    for band, counts in bands.items():
        times = sorted({float(rows[0]['obsjd']) for rows in exposures.values()
                        if str(rows[0]['filtercode']) == band})
        counts['exposures'] = len(counts['exposures'])
        counts['distinct_times'] = len(times)
        counts['observer_day_gaps'] = [b-a for a,b in zip(times,times[1:])]
        counts['gap_scope'] = 'Pooled across queried fields; not a target cadence'
    field_gaps = {}
    for field in fields:
        field_gaps[str(field)] = {}
        for band in bands:
            times = sorted({float(rows[0]['obsjd']) for rows in exposures.values()
                            if int(rows[0]['field']) == field and str(rows[0]['filtercode']) == band})
            gaps = [b-a for a,b in zip(times,times[1:])]
            field_gaps[str(field)][band] = {'distinct_exposures': len(times),
                'gap_count': len(gaps), 'gap_min_median_max_observer_days':
                [min(gaps), statistics.median(gaps), max(gaps)] if gaps else None}
    result = {'kind': 'limited_public_image_metadata', 'url': url, 'where': where,
              'accessed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'raw_metadata_bytes': len(body), 'raw_metadata_sha256': hashlib.sha256(body).hexdigest(),
              'rows': len(table), 'distinct_exposures': len(exposures),
              'duplicate_exposure_quadrant_band_rows': sum(n-1 for n in keys.values()),
              'quadrants_per_exposure_histogram': dict(collections.Counter(len(v) for v in exposures.values())),
              'bands': bands, 'target_fluxes_read': 0, 'images_downloaded': 0,
              'within_field_band_gaps': field_gaps,
              'exposures_by_field_and_band': {
                  str(field): dict(collections.Counter(str(rows[0]['filtercode']) for rows in exposures.values()
                                                       if int(rows[0]['field']) == field)) for field in fields},
              'limits': ['Declared public fields and seven calendar days; not representative of SN Ia DR2',
                         'Public image opportunities do not establish SN footprint membership',
                         'Image INFOBITS is distinct from source CATFLAGS',
                         'No raw metadata rows or coordinates exported'],
              'runtime_seconds': time.perf_counter()-start}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--fields', default='375')
    args = parser.parse_args()
    main(tuple(int(f) for f in args.fields.split(',')))
