"""P-0138 interpolation sensitivity. Synthetic-only until --score release."""
import argparse,importlib.util,json,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
spec=importlib.util.spec_from_file_location('mask137',Path(__file__).with_name('mask-drift.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);p=m.p83
ORIGINAL=p.interpolate_rate

def interpolate(surface,z,angle,angular=False,alternative=False):
 if not alternative:return ORIGINAL(surface,z,angle)
 a=np.asarray(surface['alpha_deg']);sine=np.sin(np.deg2rad(a));values=surface['rate']/sine[None,:] if angular else surface['rate'];cosine=np.cos(np.deg2rad(a))[::-1]
 assert np.all(np.diff(cosine)>0)
 transformed=dict(z=surface['z'],alpha_deg=cosine,rate=values[:,::-1]);v=ORIGINAL(transformed,z,float(np.cos(np.deg2rad(angle))))
 return v*np.sin(np.deg2rad(angle)) if angular else v

def synthetic():
 zs=np.array([.1,.3,.5,.75,1.]);a=np.array([30.,60.,90.,120.,150.]);K=10*m.C/m.U
 A=dict(z=zs,alpha_deg=a,rate=np.tile(-np.sin(np.deg2rad(a)),(5,1)));V=dict(z=zs,alpha_deg=a,rate=np.tile(-K*np.cos(np.deg2rad(a)),(5,1)))
 original_error=0.;checks=0
 for z in zs:
  for alpha in a:
   for surf,angular in ((A,True),(V,False)):
    assert np.isclose(interpolate(surf,z,alpha,angular,True),ORIGINAL(surf,z,alpha),atol=1e-14,rtol=1e-12);checks+=1
 for z in (.17,.42,.8):
  for alpha in (41.,74.,108.,139.):
   assert abs(interpolate(A,z,alpha,True,True)+np.sin(np.deg2rad(alpha)))<1e-14
   assert abs(interpolate(V,z,alpha,False,True)+K*np.cos(np.deg2rad(alpha)))<1e-14
   original_error=max(original_error,abs(interpolate(A,z,alpha,True,False)+np.sin(np.deg2rad(alpha))))
   mono={**V,'rate':np.repeat((zs**2)[:,None],5,axis=1)};assert abs(interpolate(mono,z,alpha,False,True)-np.interp(z,zs,zs**2))<1e-14;checks+=3
 assert original_error>0
 return dict(checks=checks,node_agreement=True,axial_signs=True,cosine_reversed_increasing=True,alternative_exact_dipole=True,velocity_monopole=True,original_max_angular_unit_dipole_error=original_error,historical_mask_scored=False)

def signals(sub,axis,A,V,alternative):
 def wrapper(surface,z,alpha,nearest=False):
  if nearest:return ORIGINAL(surface,z,alpha,nearest=True)
  return interpolate(surface,z,alpha,True,alternative)
 p.interpolate_rate=wrapper
 try:N,ya,_=p.design_matrix(sub,axis,A)
 finally:p.interpolate_rate=ORIGINAL
 n=np.stack([p.radec_to_unit(a,d) for a,d in zip(sub['ra_deg'],sub['dec_deg'])]);alpha=np.rad2deg(np.arccos(np.clip(n@axis,-1,1)))
 yv=np.array([interpolate(V,float(z),float(a),False,alternative) for z,a in zip(sub['z'],alpha)])
 return N,ya,yv,n

def score():
 manifest,path,grid=p.read_and_validate_manifest(p.DEFAULT_MANIFEST);obs,_=p.prepare_metadata(p.read_metadata_tsv(path));surfaces=p.load_p0077_surfaces(grid);raw=json.loads(grid.read_text());prior=json.loads((ROOT/'analysis/round2/05/mask-drift.json').read_text());cases=[]
 for offset,A in surfaces.items():
  V={**A,'rate':np.zeros((5,5))}
  for row in raw['curvature']:
   if row['displacement_c_over_H0']==offset:V['rate'][np.searchsorted(A['z'],row['base_redshift']),np.searchsorted(A['alpha_deg'],row['angle_degrees'])]=m.C*row['redshift_drift_per_decade']/(1+row['base_redshift'])
  unitA={**A,'rate':np.tile(-np.sin(np.deg2rad(A['alpha_deg'])),(5,1))};unitV={**V,'rate':np.tile(-10*m.C/m.U*np.cos(np.deg2rad(A['alpha_deg'])),(5,1))}
  for name,axis in p.AXES:
   n=np.stack([p.radec_to_unit(a,d) for a,d in zip(obs['ra_deg'],obs['dec_deg'])]);alpha=np.rad2deg(np.arccos(np.clip(n@axis,-1,1)));idx=np.flatnonzero((alpha>=30-1e-12)&(alpha<=150+1e-12));sub={k:v[idx] for k,v in obs.items()};cv=p.cell_ids(sub['ra_deg'],sub['dec_deg']);ca=(2*cv[:,None]+np.arange(2)).ravel();H=m.hats(sub['z'],A['z']);nn=len(idx);values=[];unit=[];vectors=[]
   for alternative in (False,True):
    N,ya,yv,direction=signals(sub,axis,A,V,alternative);vv=-10*m.C/m.U*direction;la=np.column_stack((N,np.zeros((2*nn,5))));lv=np.column_stack((vv,np.zeros((nn,4)),H));sa=np.column_stack((N,np.zeros((2*nn,8))));sv=np.column_stack((np.zeros((nn,7)),vv,H));ln,lr,lt=m.joint(la,lv,ya,yv,ca,cv,1,True);sn,sr,st=m.joint(sa,sv,ya,yv,ca,cv,1,True);assert (lr,lt,sr,st)==(12,13,15,16);values.append((ln,sn));vectors.append((ya,yv))
    _,ua,uv,_=signals(sub,axis,unitA,unitV,alternative);unit.append(m.joint(la,lv,ua,uv,ca,cv,1,True)[0])
   dn=m.joint(la,lv,vectors[1][0]-vectors[0][0],vectors[1][1]-vectors[0][1],ca,cv,1,True)[0];assert abs(values[1][0]-values[0][0])<=dn+1e-8;assert unit[1]<1e-8
   old=next(c for c in prior['cases'] if c['offset']==offset and c['axis']==name and c['calibration'] and c['velocity_sd_cm_s_decade']==1);assert np.isclose(values[0][0],old['linked_norm'],rtol=1e-8,atol=1e-10)
   cases.append(dict(offset=offset,axis=name,original_linked_norm=values[0][0],original_split_norm=values[0][1],alternative_linked_norm=values[1][0],alternative_split_norm=values[1][1],linked_difference_norm=dn,original_unit_acceleration_residual_norm=unit[0],alternative_unit_acceleration_residual_norm=unit[1],original_benchmark_pass=values[0][0]>=3,alternative_benchmark_pass=values[1][0]>=3))
 return dict(protocol='P-0138',cases=cases)
if __name__=='__main__':
 pa=argparse.ArgumentParser();pa.add_argument('--score',action='store_true');args=pa.parse_args();start=time.perf_counter();out=score() if args.score else synthetic();out['elapsed_seconds']=time.perf_counter()-start;print(json.dumps(out,indent=2))
