#!/usr/bin/env python3
"""Regenerate the original scan, verify its archive checksums, and compare the
tracked summary. Strict byte mode is for the recorded Python/NumPy environment;
floating-point outputs may differ on other platforms. Do not silently relax.
"""
import argparse, gzip, hashlib, json, subprocess, sys
from pathlib import Path
root = Path(__file__).resolve().parents[2]
manifest = json.loads((root / 'results/fractal/reproduction.json').read_text(encoding='utf-8'))
p = argparse.ArgumentParser()
p.add_argument('--out', type=Path, required=True)
p.add_argument('--verify-only', action='store_true')
args = p.parse_args()
out = args.out.resolve()
source = root / 'analysis/fractal/scan.py'
assert hashlib.sha256(source.read_bytes()).hexdigest() == manifest['original_source']['sha256'], 'source mismatch'
if not args.verify_only:
    subprocess.run([sys.executable, str(source), '--out', str(out), '--permutations'], check=True, stdout=subprocess.DEVNULL)
for a in manifest['artifacts']:
    f = out / a['file']
    data = gzip.decompress(f.read_bytes()) if a['hash_basis'] == 'decompressed' else f.read_bytes()
    assert hashlib.sha256(data).hexdigest() == a['sha256'], f'output differs: {f.name}'
    if 'rows' in a:
        assert len(data.splitlines()) - 1 == a['rows'], f'row count differs: {f.name}'
    if a['in_git']:
        assert data == (root / a['path']).read_bytes(), f'tracked output differs: {f.name}'
    print('Verified:', f.name)
print('Original source and all five regenerated outputs verified.')
