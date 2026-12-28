"""Outcome-blind B0 join-readiness audit; only allowed metadata is retained.

Optional group files remain outside the repository pending license review.
This is an exploratory metadata diagnostic, not a population test.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
META = ('plate', 'mjd', 'fiberid', 'oid', 'ra', 'dec', 'z', 'shell', 'cell')
EXTERNAL_FILES = ('group.dat', 'id.dat', 'lss.dat', 'mregion.dat',
                  'README.dr72bright34', 'sectors.dat')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metadata():
    archive = ROOT / 'results/sdss-sky/sdss-replay.zip'
    with ZipFile(archive) as z:
        # Explicit projection: no oxygen, flux, mass or D4000 field retained.
        with gzip.GzipFile(fileobj=z.open('galaktyki.csv.gz')) as f:
            reader = csv.reader(io.TextIOWrapper(f))
            header = next(reader)
            positions = [header.index(k) for k in META]
            rows = [dict(zip(META, (row[i] for i in positions))) for row in reader]
    oid = [r['oid'] for r in rows]
    spectra = [(r['plate'], r['mjd'], r['fiberid']) for r in rows]
    shells = {}
    for shell in sorted({r['shell'] for r in rows}):
        sample = [r for r in rows if r['shell'] == shell]
        shells[shell] = {
            'rows': len(sample),
            'z_gt_0p20': sum(float(r['z']) > .20 for r in sample),
            'plates': len({r['plate'] for r in sample}),
        }
    return {
        'archive_sha256': sha(archive),
        'projected_columns': list(META),
        'rows': len(rows),
        'unique_oid': len(set(oid)),
        'unique_spectrum_keys': len(set(spectra)),
        'duplicate_oid_rows': len(oid) - len(set(oid)),
        'duplicate_spectrum_rows': len(spectra) - len(set(spectra)),
        'oid_above_javascript_safe_integer': sum(int(x) > 2**53-1 for x in oid),
        'shells': shells,
        'external_membership_join_performed': False,
        'missing_required_fields': ['DR7-to-DR8 bridge', 'membership catalogue',
            'collision/redshift-origin flag', 'sector completeness',
            'angular mask and neighbour-support depth'],
    }


def unique_index(rows, key):
    out = {}
    for row in rows:
        value = row[key]
        if not isinstance(value, str):
            raise ValueError('Identifiers must remain exact strings')
        if value in out:
            raise ValueError('Ambiguous bridge key')
        out[value] = row
    return out


def validated_bridge(b0, bridge, members):
    """No coordinate guessing, cross-release ID equality, or absent=isolated."""
    source = unique_index(b0, 'dr8')
    links = unique_index(bridge, 'dr8')
    unique_index(bridge, 'dr7')
    groups = unique_index(members, 'dr7')
    result = []
    for key in source:
        link = links.get(key)
        member = groups.get(link['dr7']) if link else None
        result.append({'dr8': key,
                       'status': 'matched' if member else 'unknown',
                       'group': member['group'] if member else None})
    return result


def controls():
    b0 = [{'dr8': '1237660000000000001'}, {'dr8': '1237660000000000002'}]
    bridge = [{'dr8': b0[0]['dr8'], 'dr7': '587700000000000001'}]
    members = [{'dr7': bridge[0]['dr7'], 'group': '0'}]
    result = validated_bridge(b0, bridge, members)
    assert [r['status'] for r in result] == ['matched', 'unknown']
    assert result[0]['group'] == '0'  # Zero is a valid group index.
    assert result[1]['group'] is None
    rejected = 0
    cases = [(b0, bridge + bridge, members),
             (b0, bridge + [{'dr8': b0[1]['dr8'], 'dr7': bridge[0]['dr7']}], members),
             (b0, bridge, members + members),
             ([{'dr8': 1237660000000000001}], bridge, members)]
    for args in cases:
        try:
            validated_bridge(*args)
        except ValueError:
            rejected += 1
    assert rejected == len(cases)
    return {'label': 'synthetic software controls', 'rejected_ambiguous_or_numeric_keys': rejected,
            'unmatched_remains_unknown': True, 'zero_group_preserved': True}


def numeric_rows(path):
    with path.open() as f:
        for line in f:
            if line.strip() and not line.startswith('#'):
                yield line.split()


def external(stage):
    groups = list(numeric_rows(stage / 'group.dat'))
    lss = list(numeric_rows(stage / 'lss.dat'))
    ids = list(numeric_rows(stage / 'id.dat'))
    sectors = list(numeric_rows(stage / 'sectors.dat'))
    assert len(groups) == len(lss) == len(ids), 'Parallel-file row counts differ'
    # Independent row-position and sky checks detect a scrambled parallel file.
    assert all(int(r[0]) == i for i, r in enumerate(groups))
    assert all(l[0] == r[0] for l, r in zip(lss, ids)), 'NYU master IDs differ'
    # Catalogues round positions differently: report residuals rather than
    # silently selecting a match radius after looking at them.
    sky_deltas = []
    for g, l in zip(groups, lss):
        dra = (float(g[1]) - float(l[3]) + 180) % 360 - 180
        ddec = float(g[2]) - float(l[4])
        sky_deltas.append(3600 * math.hypot(dra * math.cos(math.radians(float(l[4]))), ddec))
    n = len(groups)
    central = [int(g[10]) for g in groups]
    assert all(0 <= c < n for c in central)
    nonself = sum(int(groups[c][10]) != c for c in central)
    bad_targets = {c for c in central if int(groups[c][10]) != c}
    # Characterize, never rewrite, the non-self-rooted references.
    reaches_root = 0
    cycles = 0
    max_hops = 0
    for start in bad_targets:
        seen = set()
        node = start
        while node not in seen and int(groups[node][10]) != node:
            seen.add(node)
            node = int(groups[node][10])
        cycles += node in seen
        reaches_root += node not in seen
        max_hops = max(max_hops, len(seen))
    counts = Counter(central)
    fractions = [float(s[1]) for s in sectors]
    return {'files': {p.name: {'bytes': p.stat().st_size, 'sha256': sha(p)}
                      for p in sorted(stage / name for name in EXTERNAL_FILES)},
            'rows': n, 'distinct_igrp_labels': len(counts),
            'singleton_igrp_labels': sum(v == 1 for v in counts.values()),
            'multirow_igrp_labels': sum(v > 1 for v in counts.values()),
            'nyu_master_ids_unique': len({r[0] for r in ids}) == n,
            'row_index_master_id_alignment': True,
            'group_column_counts': sorted({len(g) for g in groups}),
            'row_position_residual_arcsec_max': max(sky_deltas),
            'row_position_residual_arcsec_mean': sum(sky_deltas) / n,
            'coordinate_equality_is_not_asserted': True,
            'rows_whose_igrp_target_is_not_self_rooted': nonself,
            'distinct_igrp_targets_not_self_rooted': sum(int(groups[c][10]) != c for c in counts),
            'nonself_targets_with_Psat_gt_0p5': sum(float(groups[c][6]) > .5 for c in bad_targets),
            'nonself_target_chains_reaching_self_root': reaches_root,
            'nonself_target_chains_cyclic': cycles,
            'nonself_target_chain_max_hops': max_hops,
            'all_igrp_targets_in_bounds': True,
            'group_root_gate_passed': nonself == 0,
            'sectors': len(sectors),
            'sector_fgotten_range': [min(fractions), max(fractions)],
            'sector_count_includes_collision_assignments': True,
            'isolation_labels_created': False,
            'b0_join_performed': False}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--external-stage', type=Path)
    parser.add_argument('--check-saved', action='store_true')
    args = parser.parse_args()
    report = {'kind': 'exploratory outcome-blind metadata diagnostic',
              'b0': metadata(), 'controls': controls()}
    if args.external_stage:
        report['external'] = external(args.external_stage)
    if args.check_saved:
        saved = json.loads(Path(__file__).with_name('metadata-audit.json').read_text())
        for key in report:
            assert report[key] == saved[key], f'Saved {key} metadata changed'
    print(json.dumps(report, indent=2))
