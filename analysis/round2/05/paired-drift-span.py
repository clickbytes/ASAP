"""Saved P-0077 paired-worldline acceleration-span audit, no new fixture score."""
import json,math,hashlib,time
from pathlib import Path
import numpy as np
start=time.perf_counter();root=Path(__file__).resolve().parents[3];path=root/'results/radial-fixed-worldline-drift.json';d=json.loads(path.read_text());conversion=d['angular_conversion_uas_per_rad'];out=[]
for offset in (.1,.5):
 rows=[r for r in d['curvature'] if r['displacement_c_over_H0']==offset];assert len(rows)==25
 angle=np.deg2rad([r['angle_degrees'] for r in rows]);z=np.array([r['base_redshift'] for r in rows]);mu=np.array([r['angular_rate_uas_per_year'] for r in rows])/conversion;nu=np.array([r['redshift_drift_per_decade'] for r in rows])/(10*(1+z))
 # Remove an arbitrary scalar drift monopole at each redshift from data AND columns.
 def center(v):
  v=v.copy()
  for zz in np.unique(z):v[z==zz]-=v[z==zz].mean(axis=0)
  return v
 Nmu=np.column_stack((-np.sin(angle),np.cos(angle)));Nnu=center(np.column_stack((-np.cos(angle),-np.sin(angle))));nuc=center(nu)
 N=np.vstack((Nmu,Nnu));y=np.concatenate((mu,nuc));q=np.linalg.lstsq(N,y,rcond=None)[0];res=y-N@q
 angular_res=mu-Nmu@np.linalg.lstsq(Nmu,mu,rcond=None)[0]
 fake=np.array([2e-12,-3e-12]);assert np.max(np.abs(N@fake-N@np.linalg.lstsq(N,N@fake,rcond=None)[0]))<1e-25
 # FLRW proper motion zero plus arbitrary redshift-only drift is killed by centering.
 assert np.max(np.abs(center(np.array([1+v for v in z]))))<1e-14
 out.append(dict(offset_c_over_H0=offset,rows=25,linked_design_rank=int(np.linalg.matrix_rank(N)),raw_angular_RMS_uas_per_year=float(np.sqrt(np.mean(mu**2))*conversion),angular_RMS_after_free_two_component_acceleration_uas_per_year=float(np.sqrt(np.mean(angular_res**2))*conversion),paired_template_norm_per_year=float(np.linalg.norm(y)),paired_residual_norm_per_year=float(np.linalg.norm(res)),illustrative_common_unit_unweighted_retained_fraction=float(np.linalg.norm(res)/np.linalg.norm(y))))
print(json.dumps(dict(scope='saved same-source P-0077 template span arithmetic; common-unit unweighted norm is not survey significance',input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),angular_and_fractional_drift_units='per observer proper year',results=out,elapsed_seconds=time.perf_counter()-start),indent=2))
