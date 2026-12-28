"""Covariate-only GAMA DR4 queries with an audit log. Usage: query.py queries.json DATA_DIR

The portal strips SQL from a '<' that is followed by a non-space. Write bounds as `0.22>Z`.
"""
import datetime, hashlib, json, re, sys, time, urllib.parse, urllib.request
from pathlib import Path

URL = 'https://www.gama-survey.org/dr4/query/index.php'
UA = {'User-Agent': 'research-metadata-client/1.0'}
FORBIDDEN = re.compile(r'(?i)(gaussfit|gandalf|emlines|\*(?!\s*\))|flux(?!scale)|_EW|\bEW|HA_|HB_|HALPHA|HBETA|OIII|NII|OII|SII|metal|O3N2|SFR|BPT)')
TRUNCATABLE = re.compile(r'<(?=\S)')


def run(name, sql, data):
    if FORBIDDEN.search(sql.replace('COUNT(*)', 'COUNT(1)')):
        raise SystemExit('refused (emission-line quantity): ' + name)
    if TRUNCATABLE.search(sql):
        raise SystemExit("refused (the portal would truncate at '<'): " + name)
    post = {'query': sql, 'format': 'csv', 'nshow': '100', 'ndownload': '200000', 'nsov': '1000'}
    record = {'name': name, 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'endpoint': URL, 'post': post}
    start = time.monotonic()
    request = urllib.request.Request(URL, data=urllib.parse.urlencode(post).encode(), headers=UA)
    with urllib.request.urlopen(request, timeout=120) as response:
        page = response.read(5_000_000)
    record['html_sha256'] = hashlib.sha256(page).hexdigest()
    link = re.search(rb'href="(\.\./tmp/GAMA_[A-Za-z0-9]+\.csv)"', page)
    if link:
        request = urllib.request.Request(urllib.parse.urljoin(URL, link.group(1).decode()), headers=UA)
        with urllib.request.urlopen(request, timeout=120) as response:
            raw = response.read(60_000_000)
        (data / f'{name}.csv').write_bytes(raw)
        record.update(status='ok', response_sha256=hashlib.sha256(raw).hexdigest(), bytes=len(raw), rows=raw.count(b'\n') - 1)
    else:
        record['status'] = 'blocked'
    record['runtime_s'] = round(time.monotonic() - start, 3)
    with open(data / 'queries.jsonl', 'a', encoding='utf-8') as log:
        log.write(json.dumps(record) + '\n')
    print(name, record['status'], record.get('rows'))


if __name__ == '__main__':
    queries, data = Path(sys.argv[1]), Path(sys.argv[2])
    data.mkdir(parents=True, exist_ok=True)
    for name, sql in json.loads(queries.read_text(encoding='utf-8')).items():
        run(name, sql, data)
