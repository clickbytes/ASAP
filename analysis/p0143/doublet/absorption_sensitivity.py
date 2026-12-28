"""Post hoc: repeat absorption_test with other polynomial degrees and [O III] masks.

Runs absorption_test.main unchanged except for the two choices, which are patched
for the duration of each run. All variants are reported; none is preferred.
"""
import argparse
import contextlib
import io
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import absorption_test as base  # noqa: E402

# (polynomial degree, [O III] half-mask in km/s); (4, 700) is the original run.
VARIANTS = ((4, 700), (2, 700), (6, 700), (8, 700), (4, 600), (4, 1200))


def run(degree, half, templates):
    vander, masks, argv = np.polynomial.legendre.legvander, base.MASKS, sys.argv
    np.polynomial.legendre.legvander = lambda x, _: vander(x, degree)
    base.MASKS = tuple((c, half if c in (4960.3, 5008.24) else h) for c, h in masks)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            sys.argv = ['absorption_test', '--templates-dir', str(templates), '--out-dir', tmp]
            with contextlib.redirect_stdout(io.StringIO()):
                base.main()
            return json.loads((Path(tmp) / 'doublet-absorption.json').read_text())
    finally:
        np.polynomial.legendre.legvander, base.MASKS, sys.argv = vander, masks, argv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--templates-dir', type=Path, required=True)
    parser.add_argument('--out-dir', type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for degree, half in VARIANTS:
        full = run(degree, half, args.templates_dir)
        row = dict(degree=degree, oiii_half_mask_kms=half,
                   all=full['paired']['all']['subtracted'],
                   ew_low=full['paired']['ew_low']['subtracted'],
                   continuum_chi2_red=full['median_continuum_chi2_red']['templates'],
                   injection_subtracted=full['injection']['subtracted'])
        rows.append(row)
        a, low = row['all'], row['ew_low']
        print(degree, half, a['n'], *(round(v) for v in (
            a['ivw_mean'], a['ivw_se_plate'], a['mean'], a['se'],
            low['ivw_mean'], low['ivw_se_plate'], low['mean'], low['se'])),
            round(row['continuum_chi2_red'], 3),
            round(row['injection_subtracted']['mean']), round(row['injection_subtracted']['ivw_mean']), flush=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / 'doublet-absorption-sensitivity.json').write_text(
        json.dumps(dict(label='post hoc sensitivity', variants=rows), indent=1) + '\n', newline='\n')


if __name__ == '__main__':
    main()
