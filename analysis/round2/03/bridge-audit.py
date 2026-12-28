"""Join public server-selected bridge partitions locally; never upload local IDs."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

parser = argparse.ArgumentParser()
parser.add_argument('stage', type=Path)
args = parser.parse_args()
stage = args.stage
root = Path(__file__).resolve().parents[3]
bridge = defaultdict(set)
counts = []
hashes = {}
for i in range(2):
    path = stage / f'bridge-{i}.csv'
    hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open() as f:
        assert next(f).strip() == '#Table1'
        reader = csv.DictReader(f)
        assert reader.fieldnames == ['dr7objID', 'dr8objID', 'distance']
        n = 0
        for r in reader:
            bridge[r['dr8objID']].add(r['dr7objID'])
            n += 1
        assert n < 500000, 'Possible server truncation'
        counts.append(n)
assert sum(counts) == 760370, 'Does not match independent server COUNT_BIG preflight'
nyu = {}
with (stage / 'id.dat').open() as f:
    for row_index, line in enumerate(f):
        r = line.split()
        key = tuple(map(int, r[1:6]))
        assert key not in nyu
        nyu[key] = row_index
groups = [r.split() for r in (stage / 'group.dat').read_text().splitlines()]

def imaging_tuple(oid):
    x = int(oid)
    return ((x >> 32) & 65535, (x >> 48) & 2047,
            (x >> 29) & 7, (x >> 16) & 4095, x & 65535)

shells = defaultdict(Counter)
with ZipFile(root / 'results/sdss-sky/sdss-replay.zip') as archive:
    with gzip.GzipFile(fileobj=archive.open('galaktyki.csv.gz')) as f:
        reader = csv.reader(io.TextIOWrapper(f))
        header = next(reader)
        oi, si = header.index('oid'), header.index('shell')
        for row in reader:
            counter = shells[row[si]]
            counter['b0_rows'] += 1
            old = bridge.get(row[oi], set())
            counter['no_bridge'] += not old
            counter['ambiguous_bridge'] += len(old) > 1
            if len(old) != 1:
                continue
            counter['unique_bridge'] += 1
            key = imaging_tuple(next(iter(old)))
            if key not in nyu:
                counter['bridge_without_nyu_row'] += 1
                continue
            counter['nyu_row_join'] += 1
            index = nyu[key]
            target = int(groups[index][10])
            counter['nonself_root_reference'] += int(groups[target][10]) != target

print(json.dumps({'kind': 'exploratory outcome-blind public bridge coverage',
    'local_ids_uploaded': False, 'partition_rows': counts,
    'server_preflight_rows': 760370, 'partition_sha256': hashes,
    'unique_public_dr8_ids': len(bridge),
    'nyu_imaging_tuple_unique': True,
    'shells': dict(sorted(shells.items())),
    'identification_is_not_isolation_or_completeness': True}, indent=2))
