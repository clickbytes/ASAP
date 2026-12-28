"""P-0139. New synthetic rays only run under --score."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
import math
from pathlib import Path
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SOLVER = ROOT / 'analysis/radial-fixed-worldline-drift.py'
FIXTURE = ROOT / 'results/radial-fixed-worldline-drift.json'
C = 29979245800.
Z = (.5, .625)
ANGLES = (45, 75, 105, 135)
D = (.1, .5)


def integrate(job):
    d, deg, curved = job
    spec = importlib.util.spec_from_file_location('rays', SOLVER)
    rays = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rays)
    a = math.radians(deg)
    sources = rays.base_sources(d, a, Z, curved)
    return [rays.evaluate_source(d, a, z, s, curved) for z, s in zip(Z, sources, strict=True)]


def predict(grid, d, z, deg, alt):
    rows = [r for r in grid if r['displacement_c_over_H0'] == d]
    angles = np.radians([30,60,90,120,150])
    target = math.radians(deg)
    values = []
    for zz in (.5,.75):
        group = sorted((r for r in rows if r['base_redshift'] == zz), key=lambda r:r['angle_degrees'])
        assert np.allclose(np.radians([r['angle_degrees'] for r in group]), angles, atol=1e-14, rtol=0)
        mu = np.array([r['angular_rate_uas_per_year'] for r in group])
        v = np.array([r['redshift_drift_per_decade'] for r in group])*C/(1+zz)
        if alt:
            x = -np.cos(angles)
            m = np.interp(-math.cos(target), x, mu/np.sin(angles))*math.sin(target)
            vel = np.interp(-math.cos(target), x, v)
        else:
            m, vel = (np.interp(target, angles, y) for y in (mu, v))
        values.append([m,vel])
    assert z in Z and min(angles)<=target<=max(angles)
    return np.average(values, axis=0, weights=[.75-z,z-.5])


def summarize(rows, grid):
    report = []
    scores = []
    for z in Z:
        direct = [r for r in rows if r['base_redshift']==z]
        assert [(r['displacement_c_over_H0'],round(r['angle_degrees'])) for r in direct] == [(d,a) for d in D for a in ANGLES]
        truth = np.array([[r['angular_rate_uas_per_year'],C*r['redshift_drift_per_decade']/(1+z)] for r in direct])
        def stats(delta):
            v = delta[:,1].reshape(2,4)
            centered = (v-v.mean(axis=1,keepdims=True)).ravel()
            channels = [delta[:,0],delta[:,1],centered]
            return {k:dict(rms=float(np.mean(x*x)**.5),max_abs=float(np.max(abs(x))),errors=x.tolist())
                    for k,x in zip(('mu','velocity','centered_velocity'),channels,strict=True)}
        report.append({'z':z})
        for method in ('linear','cosine'):
            estimate = [predict(grid,d,z,a,method=='cosine') for d in D for a in ANGLES]
            report[-1][method]=stats(np.asarray(estimate)-truth)
        for channel in ('mu','centered_velocity'):
            scores.append(report[-1]['cosine'][channel]['rms']<report[-1]['linear'][channel]['rms'])
        report[-1]['max_refinement_mu']=max(r['refinement']['angular_difference_uas_per_year'] for r in direct)
        report[-1]['max_refinement_velocity']=max(r['refinement']['redshift_difference_per_decade']*C/(1+z) for r in direct)
    return dict(order='offset 0.1 then 0.5, increasing angle 45,75,105,135',error='interpolated minus direct',
                units=['microarcseconds/year','cm/s per decade'],by_redshift=report,cosine_lower_all_four=all(scores))


def controls():
    grid = [dict(displacement_c_over_H0=.1,angle_degrees=a,base_redshift=z,
                 angular_rate_uas_per_year=-math.sin(math.radians(a)),
                 redshift_drift_per_decade=-math.cos(math.radians(a))*(1+z)/C)
            for a in range(30,151,30) for z in (.5,.75)]
    for deg in ANGLES:
        a = math.radians(deg)
        target = np.array([-math.sin(a),-math.cos(a)])
        for z in Z:
            assert max(abs(predict(grid,.1,z,deg,True)-target)) < 1e-14
            assert np.linalg.norm(predict(grid,.1,z,deg,False)-target) > .01


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--score',action='store_true')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    assert not (args.check and args.score)
    start=time.perf_counter()
    controls()
    out=dict(protocol='P-0139',synthetic=True,integrated=False)
    if args.score or args.check:
        grid=json.loads(FIXTURE.read_text())['curvature']
        if args.score:
            with ProcessPoolExecutor(max_workers=2) as pool:
                flat=sum(pool.map(integrate,[(d,75,False) for d in D]),[])
                out['flat']=flat
                out['flat_ok']=all(r['refinement']['passed'] and r['homogeneous_control']['passed'] for r in flat)
                if out['flat_ok']:
                    out['rays']=sum(pool.map(integrate,[(d,a,True) for d in D for a in ANGLES]),[])
                    out['integrated']=True
                    if all(r['refinement']['passed'] for r in out['rays']):
                        out['comparison']=summarize(out['rays'],grid)
            out['runtime_seconds']=time.perf_counter()-start
        else:
            saved=json.loads(Path(__file__).with_suffix('.json').read_text())
            assert len(saved['flat'])==4 and len(saved['rays'])==16
            assert all(r['homogeneous_control']['passed'] for r in saved['flat'])
            assert all(r['refinement']['passed'] for r in saved['flat']+saved['rays'])
            computed=summarize(saved['rays'],grid)
            assert computed['cosine_lower_all_four']==saved['comparison']['cosine_lower_all_four']
            for new, old in zip(computed['by_redshift'],saved['comparison']['by_redshift'],strict=True):
                for method in ('linear','cosine'):
                    for ch in new[method]:
                        assert np.allclose(new[method][ch]['errors'],old[method][ch]['errors'],atol=1e-12,rtol=1e-10)
            out['replayed']=True
    print(json.dumps(out,indent=2,allow_nan=False))
