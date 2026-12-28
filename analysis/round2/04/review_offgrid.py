"""Independent scalar interpolation and Decimal aggregate review of P-0139.

Reads saved rays only; never imports or runs the ray solver.
"""
import bisect
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path

root=Path(__file__).resolve().parents[3]
path=root/'analysis/round2/offgrid.json'
if not path.exists():
    print(json.dumps({'status':'pending saved offgrid.json; no validation claimed'}))
    raise SystemExit(0)
saved=json.loads(path.read_text())
grid=json.loads((root/'results/radial-fixed-worldline-drift.json').read_text())['curvature']
C=29979245800

def lerp(xs,ys,x):
    j=max(0,min(len(xs)-2,bisect.bisect_right(xs,x)-1))
    t=(x-xs[j])/(xs[j+1]-xs[j])
    return ys[j]*(1-t)+ys[j+1]*t

def prediction(d,z,deg,alt):
    answer=[]
    for zz in (.5,.75):
        rows=sorted((r for r in grid if r['displacement_c_over_H0']==d and r['base_redshift']==zz),key=lambda r:r['angle_degrees'])
        angles=[math.radians(r['angle_degrees']) for r in rows]
        xs=[-math.cos(a) for a in angles] if alt else angles
        x=-math.cos(math.radians(deg)) if alt else math.radians(deg)
        mu=[r['angular_rate_uas_per_year']/(math.sin(a) if alt else 1) for r,a in zip(rows,angles)]
        v=[C*r['redshift_drift_per_decade']/(1+zz) for r in rows]
        answer.append([lerp(xs,mu,x)*(math.sin(math.radians(deg)) if alt else 1),lerp(xs,v,x)])
    t=(z-.5)/.25
    return [answer[0][i]*(1-t)+answer[1][i]*t for i in (0,1)]

checks=0
max_difference=0
resolution=[]
for block in saved['comparison']['by_redshift']:
    z=block['z']
    rays=sorted((r for r in saved['rays'] if r['base_redshift']==z),key=lambda r:(r['displacement_c_over_H0'],r['angle_degrees']))
    assert len(rays)==8
    for method in ('linear','cosine'):
        errors=[[],[]]
        for r in rays:
            est=prediction(r['displacement_c_over_H0'],z,r['angle_degrees'],method=='cosine')
            truth=[r['angular_rate_uas_per_year'],C*r['redshift_drift_per_decade']/(1+z)]
            for i in (0,1): errors[i].append(est[i]-truth[i])
        centered=[]
        for start in (0,4):
            mean=math.fsum(errors[1][start:start+4])/4
            centered.extend(v-mean for v in errors[1][start:start+4])
        for ch,values in zip(('mu','velocity','centered_velocity'),errors+[centered]):
            record=block[method][ch]
            with localcontext() as ctx:
                ctx.prec=50
                rms=float((sum(Decimal(str(v))**2 for v in values)/Decimal(len(values))).sqrt())
            for actual,expected in [(rms,record['rms']),(max(map(abs,values)),record['max_abs'])]+list(zip(values,record['errors'])):
                assert math.isclose(actual,expected,rel_tol=1e-10,abs_tol=1e-12)
                max_difference=max(max_difference,abs(actual-expected));checks+=1
    for field,computed in [('max_refinement_mu',max(r['refinement']['angular_difference_uas_per_year'] for r in rays)),
       ('max_refinement_velocity',max(C*r['refinement']['redshift_difference_per_decade']/(1+z) for r in rays))]:
        assert math.isclose(computed,block[field],rel_tol=1e-12,abs_tol=1e-15);checks+=1
    relevant=[r for r in grid if r['base_redshift'] in (.5,.75)]
    node_mu=max(r['refinement']['angular_difference_uas_per_year'] for r in relevant)
    node_v=max(C*r['refinement']['redshift_difference_per_decade']/(1+r['base_redshift']) for r in relevant)
    mu_floor=2*node_mu+block['max_refinement_mu']
    centered_floor=2*(node_v+block['max_refinement_velocity'])
    resolution.append({'z':z,'conservative_mu_step_difference_scale':mu_floor,
      'conservative_centered_velocity_step_difference_scale':centered_floor,
      'cosine_mu_RMS_over_step_scale':block['cosine']['mu']['rms']/mu_floor,
      'cosine_centered_velocity_RMS_over_step_scale':block['cosine']['centered_velocity']['rms']/centered_floor})
assert len(saved['flat'])==4 and len(saved['rays'])==16
assert all(r['refinement']['passed'] for r in saved['flat']+saved['rays'])
assert all(r['homogeneous_control']['passed'] for r in saved['flat'])
decision=all(b['cosine'][ch]['rms']<b['linear'][ch]['rms'] for b in saved['comparison']['by_redshift'] for ch in ('mu','centered_velocity'))
assert decision==saved['comparison']['cosine_lower_all_four']
print(json.dumps({'status':'saved arithmetic independently reproduced; no new integration',
 'scalar_checks':checks,'maximum_difference':max_difference,'cosine_lower_all_four':decision,
 'resolution_diagnostics':resolution,'resolution_scope':'finite-step differences are diagnostics, not certified solver error bounds'},indent=2))
