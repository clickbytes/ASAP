"""P-0140. Run the fixed P-0139 procedure on a different angular and redshift grid."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path
import time

import numpy as np
import offgrid as model

# These are process-local settings, repeated on import in each spawned worker.
model.Z = (.3, .4)
model.ANGLES = (37.5, 67.5, 112.5, 142.5)


def interpolate(rows, d, z, angle, alt):
    knots = [.3, .5]
    assert z in model.Z
    pair = []
    for knot in knots:
        group = sorted((r for r in rows if r['displacement_c_over_H0'] == d and r['base_redshift'] == knot),
                       key=lambda r: r['angle_degrees'])
        a = np.radians([r['angle_degrees'] for r in group])
        assert np.allclose(a, np.radians([30,60,90,120,150]), rtol=0, atol=1e-14)
        t = math.radians(angle)
        mu = np.array([r['angular_rate_uas_per_year'] for r in group])
        v = np.array([model.C*r['redshift_drift_per_decade']/(1+knot) for r in group])
        if alt:
            x = np.cos(a)[::-1]
            angular = math.sin(t)*np.interp(math.cos(t), x, (mu/np.sin(a))[::-1])
            velocity = np.interp(math.cos(t), x, v[::-1])
        else:
            angular, velocity = np.interp(t,a,mu), np.interp(t,a,v)
        pair.append([angular,velocity])
    return np.average(pair,axis=0,weights=[.5-z,z-.3])


def compare(rays):
    grid = json.loads(model.FIXTURE.read_text())['curvature']
    summaries = []
    for z in model.Z:
        rows = [r for r in rays if r['base_redshift']==z]
        assert len(rows)==8
        summary = dict(z=z)
        for method in ('linear','cosine'):
            errors = []
            for i, row in enumerate(rows):
                angle = model.ANGLES[i%4]
                d = model.D[i//4]
                assert abs(row['angle_degrees'] - angle)<1e-10 and row['displacement_c_over_H0']==d
                direct = [row['angular_rate_uas_per_year'],model.C*row['redshift_drift_per_decade']/(1+z)]
                errors.append(interpolate(grid,d,z,angle,method=='cosine')-direct)
            mu, v = np.array(errors).T
            centered = v - np.repeat(v.reshape(2,4).mean(axis=1),4)
            summary[method] = {key:dict(rms=float(np.mean(a*a)**.5),max_abs=float(np.max(abs(a))),errors=a.tolist())
                               for key,a in [('mu',mu),('velocity',v),('centered_velocity',centered)]}
        summary['max_refinement_mu'] = max(r['refinement']['angular_difference_uas_per_year'] for r in rows)
        summary['max_refinement_velocity'] = max(r['refinement']['redshift_difference_per_decade']*model.C/(1+z) for r in rows)
        summaries.append(summary)
    return dict(order='offset 0.1 then 0.5, increasing angle 37.5,67.5,112.5,142.5', error='interpolated minus direct',
                units=['microarcseconds/year','cm/s per decade'],by_redshift=summaries,
                cosine_lower_all_four=all(b['cosine'][k]['rms']<b['linear'][k]['rms']
                                          for b in summaries for k in ('mu','centered_velocity')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--score',action='store_true')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    assert not (args.check and args.score)
    start = time.perf_counter()
    fake = [dict(displacement_c_over_H0=.1,angle_degrees=a,base_redshift=z,
                 angular_rate_uas_per_year=-z*math.sin(math.radians(a)),
                 redshift_drift_per_decade=-z*math.cos(math.radians(a))*(1+z)/model.C)
            for a in range(30,151,30) for z in (.3,.5)]
    for angle in model.ANGLES:
        for z in model.Z:
            t=math.radians(angle)
            assert np.allclose(interpolate(fake,.1,z,angle,True),[-z*math.sin(t),-z*math.cos(t)],atol=1e-14,rtol=0)
    out = dict(protocol='P-0140',synthetic=True,integrated=False)
    if args.score:
        with ProcessPoolExecutor(max_workers=2) as pool:
            flat = sum(pool.map(model.integrate,[(d,67.5,False) for d in model.D]),[])
            out['flat'] = flat
            out['flat_ok'] = all(r['refinement']['passed'] and r['homogeneous_control']['passed'] for r in flat)
            if out['flat_ok']:
                out['rays'] = sum(pool.map(model.integrate,[(d,a,True) for d in model.D for a in model.ANGLES]),[])
                out['integrated'] = True
                if all(r['refinement']['passed'] for r in out['rays']):
                    out['comparison'] = compare(out['rays'])
    if args.check:
        saved = json.loads(Path(__file__).with_suffix('.json').read_text())
        assert len(saved['flat']) == 4 and len(saved['rays']) == 16
        assert all(r['homogeneous_control']['passed'] for r in saved['flat'])
        assert all(r['refinement']['passed'] for r in saved['flat']+saved['rays'])
        new = compare(saved['rays'])
        assert new['cosine_lower_all_four'] == saved['comparison']['cosine_lower_all_four']
        for a,b in zip(new['by_redshift'],saved['comparison']['by_redshift'],strict=True):
            for method in ('linear','cosine'):
                for key in a[method]:
                    assert np.allclose(a[method][key]['errors'],b[method][key]['errors'],atol=1e-12,rtol=1e-10)
        out['replayed']=True
    out['runtime_seconds']=time.perf_counter()-start
    print(json.dumps(out,indent=2,allow_nan=False))
