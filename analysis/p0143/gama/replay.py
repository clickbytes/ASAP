"""Replay the saved round2/06 GAMA aggregate SQL verbatim, then with corrected bounds.

Usage: replay.py DATA_DIR [--repo ROOT] [--out replay.json]
Counts only, plus the public RA/Dec projection of the saved overlap screen (kept in memory).
GaussFitComplexv05 is joined on identifiers for record presence; no column of it is selected.
"""
import argparse, csv, datetime, hashlib, io, json, re, urllib.parse, urllib.request
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
URL = 'https://www.gama-survey.org/dr4/query/index.php'
UA = {'User-Agent': 'research-metadata-client/1.0'}
FORBIDDEN = re.compile(r'(?i)(_FLUX|_EW|\bHA_|\bHB_|OIII|NIIR|O3N2|metal)')
FILES = ['gama-overlap', 'gama-envelope', 'gama-gate', 'gama-petro', 'gama-petro-intersection', 'gama-lineage',
         'gama-role-matrix', 'gama-role-support']
JOIN = ('FROM G3CGalv10 g JOIN SpecObjv27 s ON g.CATAID=s.CATAID '
        'JOIN GaussFitComplexv05 l ON l.SPECID=s.SPECID AND l.CATAID=s.CATAID')
BOUNDS = 's.NQ>2 AND s.Z>0.02 AND 0.22>s.Z'
ENVELOPE = '4861*(1+s.Z)>=s.WMIN AND s.WMAX>=6584*(1+s.Z)'
CORRECTED = {
    'gama_nq_redshift': f'SELECT COUNT(*) AS n {JOIN} WHERE s.SURVEY_CODE=5 AND {BOUNDS}',
    'gama_nominal_envelope': f'SELECT COUNT(*) AS n {JOIN} WHERE s.SURVEY_CODE=5 AND {BOUNDS} AND {ENVELOPE}',
    'nominal_four_line_support': 'SELECT s.SURVEY, s.SURVEY_CODE, COUNT(*) AS joined_rows, SUM(s.NQ>2) AS good_redshift, '
                                 f'SUM({BOUNDS} AND {ENVELOPE}) AS nominal_four_line_envelope {JOIN} '
                                 'GROUP BY s.SURVEY,s.SURVEY_CODE'}


def send(name, sql, data):
    assert not FORBIDDEN.search(sql), name
    post = {'query': sql, 'format': 'csv', 'nshow': '100', 'ndownload': '200000', 'nsov': '1000'}
    record = {'name': name, 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'endpoint': URL, 'post': post}
    request = urllib.request.Request(URL, data=urllib.parse.urlencode(post).encode(), headers=UA)
    with urllib.request.urlopen(request, timeout=60) as response:
        page = response.read(12_000_000)
    record['html_sha256'] = hashlib.sha256(page).hexdigest()
    link = re.search(rb'href="(\.\./tmp/GAMA_[A-Za-z0-9]+\.csv)"', page)
    raw = None
    if link:
        request = urllib.request.Request(urllib.parse.urljoin(URL, link.group(1).decode()), headers=UA)
        with urllib.request.urlopen(request, timeout=60) as response:
            raw = response.read(30_000_000)
        record.update(status='ok', response_sha256=hashlib.sha256(raw).hexdigest(), rows=raw.count(b'\n') - 1)
    else:
        record['status'] = 'blocked'
    with open(data / 'queries.jsonl', 'a', encoding='utf-8') as log:
        log.write(json.dumps(record) + '\n')
    return raw, record.get('response_sha256')


def table(raw):
    return list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig')))) if raw else None


def xyz(a):
    r, d = np.radians(a[:, 0]), np.radians(a[:, 1])
    return np.column_stack((np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('data', type=Path)
    parser.add_argument('--repo', type=Path, default=None)
    parser.add_argument('--out', type=Path, default=HERE / 'replay.json')
    args = parser.parse_args()
    root = args.repo or HERE.parents[2]
    source, data, results = root / 'analysis/round2/06', args.data, []
    data.mkdir(parents=True, exist_ok=True)
    for stem in FILES:
        saved = json.loads((source / f'{stem}.json').read_text(encoding='utf-8-sig'))
        for name, item in saved.get('queries', saved).items():
            if not (isinstance(item, dict) and 'query' in item):
                continue
            raw, sha = send(f'replay:{stem}:{name}', item['query'], data)
            results.append({'file': f'{stem}.json', 'name': name,
                            'truncatable': bool(re.search(r'<(?=\S)', item['query'])),
                            'saved': item.get('aggregate_rows'), 'replay': table(raw),
                            'same_response_sha256': sha == item.get('response_sha256')})
    for name, sql in CORRECTED.items():
        raw, sha = send('corrected:' + name, sql, data)
        results.append({'name': 'corrected:' + name, 'query': sql, 'replay': table(raw), 'response_sha256': sha})
    saved = json.loads((source / 'gama-prior-overlap.json').read_text(encoding='utf-8-sig'))
    raw, sha = send('replay:gama-prior-overlap', saved['query'], data)
    positions = pd.read_csv(io.BytesIO(raw)).to_numpy(float)
    with ZipFile(root / 'results/sdss-sky/sdss-replay.zip') as archive:
        prior = pd.read_csv(archive.open('galaktyki.csv.gz'), compression='gzip', usecols=['ra', 'dec'])
    tree = cKDTree(xyz(prior[['ra', 'dec']].to_numpy(float)))
    radius = 2 * np.sin(np.radians(1 / 3600) / 2)
    matches = tree.query_ball_point(xyz(positions), radius)
    shifted = positions.copy()
    shifted[:, 0] = (shifted[:, 0] + 1) % 360
    results.append({'name': 'prior_overlap', 'replay': {
        'gama_position_rows': len(positions), 'prior_rows': len(prior),
        'gama_rows_with_prior_candidate': sum(len(v) > 0 for v in matches), 'candidate_pairs': sum(map(len, matches)),
        'one_degree_RA_shift_candidate_pairs': sum(map(len, tree.query_ball_point(xyz(shifted), radius))),
        'same_response_sha256': sha == saved['position_response_sha256']}})
    args.out.write_text(json.dumps(results, indent=1) + '\n', encoding='utf-8')
    for r in results:
        print(r.get('file', ''), r['name'], r.get('same_response_sha256', r['replay']))
