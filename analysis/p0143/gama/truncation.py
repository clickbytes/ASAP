"""Minimal demonstration that the GAMA portal truncates SQL at '<'. Usage: truncation.py DATA_DIR

Covariate-only COUNT queries. Each record keeps the server's echo of the query it executed.
"""
import datetime, hashlib, html, json, re, sys, urllib.parse, urllib.request
from pathlib import Path

URL = 'https://www.gama-survey.org/dr4/query/index.php'
UA = {'User-Agent': 'research-metadata-client/1.0'}
BASE = 'SELECT COUNT(*) AS n FROM SpecObjv27 WHERE NQ>2 AND Z>0.02'
FORMS = {'no_upper_bound': '', 'lt_nospace': ' AND Z<0.22', 'lt_space_after': ' AND Z< 0.22', 'lt_spaces': ' AND Z < 0.22',
         'lt_space_before': ' AND Z <0.22', 'le_spaces': ' AND Z <= 0.22', 'reversed_gt': ' AND 0.22>Z',
         'between': ' AND Z BETWEEN 0.02 AND 0.22', 'not_ge': ' AND NOT Z>=0.22',
         'impossible_lt_nospace': ' AND NQ<0', 'impossible_lt_spaces': ' AND NQ < 0', 'ne_angle': ' AND NQ<>4'}


def send(name, sql, method, data):
    post = {'query': sql, 'format': 'csv', 'nshow': '100', 'ndownload': '2000', 'nsov': '1000'}
    encoded, headers = urllib.parse.urlencode(post), dict(UA)
    if method == 'get':
        request = urllib.request.Request(URL + '?' + encoded, headers=headers)
    elif method == 'post':
        request = urllib.request.Request(URL, data=encoded.encode(), headers=headers)
    else:
        mark = 'x7boundary7x'
        body = ''.join(f'--{mark}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n'
                       for k, v in post.items()) + f'--{mark}--\r\n'
        headers['Content-Type'] = 'multipart/form-data; boundary=' + mark
        request = urllib.request.Request(URL, data=body.encode(), headers=headers)
    record = {'name': name, 'method': method, 'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'sent_query': sql, 'urlencoded_body': encoded}
    with urllib.request.urlopen(request, timeout=60) as response:
        page = response.read(2_000_000)
    record['html_sha256'] = hashlib.sha256(page).hexdigest()
    echo = re.search(rb'<span class="query">(.*?)</span>', page, re.S)
    record['server_echo'] = html.unescape(echo.group(1).decode('latin1')) if echo else None
    link = re.search(rb'href="(\.\./tmp/GAMA_[A-Za-z0-9]+\.csv)"', page)
    record['n'] = None
    if link:
        request = urllib.request.Request(urllib.parse.urljoin(URL, link.group(1).decode()), headers=UA)
        with urllib.request.urlopen(request, timeout=60) as response:
            raw = response.read(10_000)
        record.update(n=int(raw.decode().split()[-1]), response_sha256=hashlib.sha256(raw).hexdigest())
    with open(data / 'truncation.jsonl', 'a', encoding='utf-8') as log:
        log.write(json.dumps(record) + '\n')
    print(f"{name:22s} {method:9s} {record['n']}  echo: {(record['server_echo'] or '')[len(BASE):]!r}")


if __name__ == '__main__':
    target = Path(sys.argv[1])
    target.mkdir(parents=True, exist_ok=True)
    for label, suffix in FORMS.items():
        send(label, BASE + suffix, 'post', target)
    for label in ('lt_nospace', 'lt_spaces', 'reversed_gt'):
        for how in ('get', 'multipart'):
            send(label, BASE + FORMS[label], how, target)
