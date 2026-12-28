"""P-0137 primary cell inverse/weighted Gram; default metadata and synthetic only."""
import argparse,importlib.util,json,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
spec=importlib.util.spec_from_file_location('p83',ROOT/'analysis/quasar-astrometric-drift-design.py');p83=importlib.util.module_from_spec(spec);spec.loader.exec_module(p83)
C=29979245800.;U=180/np.pi*3600e6

def inverse(values,cells,sigma,tau):
 _,g=np.unique(cells,return_inverse=True);counts=np.bincount(g);sums=np.zeros((len(counts),values.shape[1]));np.add.at(sums,g,values)
 return values/sigma**2-sums[g]*(tau**2/(sigma**2*(sigma**2+counts[g]*tau**2)))[:,None]

def metric(N,y,groups,sigma,tau):
 M=np.column_stack((N,y));W=inverse(M,groups,sigma,tau);G=M.T@W;G=(G+G.T)/2;scale=np.sqrt(np.diag(G));assert np.all(scale>0);Q=G/np.outer(scale,scale)
 nr=np.linalg.matrix_rank(Q[:-1,:-1],tol=1e-10);rank=np.linalg.matrix_rank(Q,tol=1e-10)
 b=np.linalg.lstsq(Q[:-1,:-1],Q[:-1,-1],rcond=1e-12)[0]*scale[-1]/scale[:-1];r=y-N@b
 value=np.sqrt(max(0,float(r@inverse(r[:,None],groups,sigma,tau)[:,0])))
 return float(value),int(nr),int(rank)

def joint(NA,NV,ya,yv,ca,cv,sv,cal):
 # Block inverse: channels independent; component calibration groups remain distinct.
 A=np.column_stack((NA,ya));V=np.column_stack((NV,yv));WA=inverse(A,ca,100.,3.2 if cal else 0);WV=inverse(V,cv,sv,.1 if cal else 0);G=A.T@WA+V.T@WV;G=(G+G.T)/2;sc=np.sqrt(np.diag(G));Q=G/np.outer(sc,sc);b=np.linalg.lstsq(Q[:-1,:-1],Q[:-1,-1],rcond=1e-12)[0]*sc[-1]/sc[:-1];ra=ya-NA@b;rv=yv-NV@b
 n=np.sqrt(max(0,float(ra@inverse(ra[:,None],ca,100.,3.2 if cal else 0)[:,0]+rv@inverse(rv[:,None],cv,sv,.1 if cal else 0)[:,0])))
 return float(n),int(np.linalg.matrix_rank(Q[:-1,:-1],tol=1e-10)),int(np.linalg.matrix_rank(Q,tol=1e-10))

def hats(z,knots):return np.array([np.interp(z,knots,np.eye(len(knots))[j]) for j in range(len(knots))]).T

def synthetic():
 rng=np.random.default_rng(137);cells=np.repeat(np.arange(4),5);X=rng.normal(size=(20,4));D=4*np.eye(20)+.09*(cells[:,None]==cells[None,:]);assert np.max(np.abs(inverse(X,cells,2,.3)-np.linalg.solve(D,X)))<1e-12
 z=np.linspace(.1,1,20);H=hats(z,np.array([.1,.3,.5,.75,1.]));assert np.max(np.abs(H.sum(1)-1))<1e-14
 N=rng.normal(size=(20,3));y=N@np.array([.3,-.4,.8]);assert metric(N,y,cells,2,.3)[0]<1e-12
 # Linked acceleration plus frame/monopole is exactly in its joint nuisance span.
 na=rng.normal(size=(40,12));nv=rng.normal(size=(20,12));q=rng.normal(size=12);ca=np.arange(40)%8
 assert joint(na,nv,na@q,nv@q,ca,cells,1,True)[0]<1e-10
 ya=rng.normal(size=40);yv=rng.normal(size=20);a=rng.normal(size=(40,7));v=rng.normal(size=(20,8));la=np.column_stack((a,np.zeros((40,5))));lv=np.column_stack((v[:,:3],np.zeros((20,4)),v[:,3:]));sa=np.column_stack((a,np.zeros((40,8))));sv=np.column_stack((np.zeros((20,7)),v))
 ln,lr,lt=joint(la,lv,ya,yv,ca,cells,1,False);sn,sr,st=joint(sa,sv,ya,yv,ca,cells,1,False);an=metric(a,ya,ca,100,0)[0];vn=metric(v,yv,cells,1,0)[0]
 assert ln>=sn-1e-10 and abs(sn**2-an**2-vn**2)<1e-10 and (lr,lt,sr,st)==(12,13,15,16)
 assert joint(la,lv,ya,yv,ca,cells,1,True)[0]<=ln+1e-10
 return dict(split_identity=True,linked_dominance=True,covariance_contraction=True,expected_ranks=True,dense_inverse=True,hat_monopole=True,nuisance_null=True,linked_acceleration_null=True)

def run(score):
 start=time.perf_counter();checks=synthetic();manifest,path,grid=p83.read_and_validate_manifest(p83.DEFAULT_MANIFEST);obs,selection=p83.prepare_metadata(p83.read_metadata_tsv(path));out=dict(protocol='P-0137',outcomes_accessed=False,synthetic=checks,selection=selection)
 counts=[]
 for name,axis in p83.AXES:
  n=np.stack([p83.radec_to_unit(a,d) for a,d in zip(obs['ra_deg'],obs['dec_deg'])]);alpha=np.rad2deg(np.arccos(np.clip(n@axis,-1,1)));counts.append(dict(axis=name,selected_sources=int(((alpha>=30-1e-12)&(alpha<=150+1e-12)).sum())))
 out['metadata_support']=counts
 if score:
  surfaces=p83.load_p0077_surfaces(grid);raw=json.loads(grid.read_text());cases=[]
  for offset,surface in surfaces.items():
   vs={**surface,'rate':np.zeros((5,5))}
   for row in raw['curvature']:
    if row['displacement_c_over_H0']==offset:
     i=np.searchsorted(vs['z'],row['base_redshift']);j=np.searchsorted(vs['alpha_deg'],row['angle_degrees']);vs['rate'][i,j]=C*row['redshift_drift_per_decade']/(1+row['base_redshift'])
   for name,axis in p83.AXES:
    n=np.stack([p83.radec_to_unit(a,d) for a,d in zip(obs['ra_deg'],obs['dec_deg'])]);alpha=np.rad2deg(np.arccos(np.clip(n@axis,-1,1)));idx=np.flatnonzero((alpha>=30-1e-12)&(alpha<=150+1e-12));sub={k:v[idx] for k,v in obs.items()};directions=n[idx];angle=alpha[idx];N,ya,_=p83.design_matrix(sub,axis,surface);yv=np.array([p83.interpolate_rate(vs,float(z),float(a)) for z,a in zip(sub['z'],angle)]);H=hats(sub['z'],surface['z']);V=-10*C/U*directions;cv=p83.cell_ids(sub['ra_deg'],sub['dec_deg']);ca=(2*cv[:,None]+np.arange(2)).ravel();nrow=len(yv)
    linkedA=np.column_stack((N,np.zeros((2*nrow,5))));linkedV=np.column_stack((V,np.zeros((nrow,4)),H));splitA=np.column_stack((N,np.zeros((2*nrow,8))));splitV=np.column_stack((np.zeros((nrow,7)),V,H))
    for sv in (1.,10.):
     for cal in (False,True):
      an,_,_=metric(N,ya,ca,100.,3.2 if cal else 0);vn,_,_=metric(np.column_stack((V,H)),yv,cv,sv,.1 if cal else 0);ln,lr,lt=joint(linkedA,linkedV,ya,yv,ca,cv,sv,cal);sn,sr,st=joint(splitA,splitV,ya,yv,ca,cv,sv,cal)
      old=p83.weighted_metrics(N,ya,cv,np.array([p83.redshift_bin(float(z)) for z in sub['z']]),3.2 if cal else 0)['projected_signal_error_units'];assert np.isclose(an,old,rtol=1e-8,atol=1e-10)
      assert ln+1e-8>=sn and abs(sn**2-an**2-vn**2)<1e-7*max(1,sn**2)
      cases.append(dict(offset=offset,axis=name,velocity_sd_cm_s_decade=sv,calibration=cal,selected_sources=nrow,support=p83.support_summary(obs,idx),angular_norm=an,velocity_norm=vn,linked_norm=ln,split_norm=sn,linked_nuisance_rank=lr,linked_total_rank=lt,split_nuisance_rank=sr,split_total_rank=st))
  for case in cases:
   if case['calibration']:
    ref=next(r for r in cases if not r['calibration'] and all(r[k]==case[k] for k in ('offset','axis','velocity_sd_cm_s_decade')));assert case['linked_norm']<=ref['linked_norm']+1e-8 and case['split_norm']<=ref['split_norm']+1e-8
  out['cases']=cases
  out['benchmark']=[dict(offset=d,linked_axes_passing=sum(c['linked_norm']>=3 and (c['linked_nuisance_rank'],c['linked_total_rank'])==(12,13) for c in cases if c['offset']==d and c['calibration'] and c['velocity_sd_cm_s_decade']==1),split_axes_passing=sum(c['split_norm']>=3 and (c['split_nuisance_rank'],c['split_total_rank'])==(15,16) for c in cases if c['offset']==d and c['calibration'] and c['velocity_sd_cm_s_decade']==1)) for d in (.1,.5)]
 out['elapsed_seconds']=time.perf_counter()-start;return out
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--score',action='store_true');a=p.parse_args();print(json.dumps(run(a.score),indent=2))
