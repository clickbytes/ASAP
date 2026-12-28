"""P-0136 primary Cholesky/lstsq solver. Synthetic only unless --score released."""
import argparse,json,math,hashlib,time
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
C=29979245800.;U=180/math.pi*3600e6
ANGULAR=(100.,1.,.01);VELOCITY=(10.,1.,.01);RHOS=(-.5,0.,.5)
def design(angle,z):
 a=np.deg2rad(angle);n=len(a);zero=np.zeros((n,2));A=np.column_stack((-np.sin(a),np.cos(a)));V=-10*C/U*np.column_stack((np.cos(a),np.sin(a)));I=(np.asarray(z)[:,None]==np.unique(z)[None,:]).astype(float)
 angular=np.column_stack((A,np.ones(n)));velocity=np.column_stack((V,I))
 linked=np.column_stack((np.vstack((A,V)),np.r_[np.ones(n),np.zeros(n)],np.vstack((np.zeros_like(I),I))))
 split=np.column_stack((np.vstack((A,zero)),np.vstack((zero,V)),np.r_[np.ones(n),np.zeros(n)],np.vstack((np.zeros_like(I),I))))
 return linked,split,angular,velocity

def covariance(angle,sa,sv,rho,calibration):
 n=len(angle);S=np.diag(np.r_[np.full(n,float(sa*sa)),np.full(n,float(sv*sv))]);S[:n,n:]=np.eye(n)*rho*sa*sv;S[n:,:n]=S[:n,n:].T
 if calibration:
  same=(np.asarray(angle)[:,None]==np.asarray(angle)[None,:]).astype(float);S[:n,:n]+=sa*sa*same;S[n:,n:]+=sv*sv*same
 return S

def norm(y,N,S):
 L=np.linalg.cholesky(S);w=solve_triangular(L,y,lower=True);X=solve_triangular(L,N,lower=True);scale=np.linalg.norm(X,axis=0);assert np.all(scale>0);Q=X/scale
 assert np.linalg.matrix_rank(Q,tol=1e-10)==N.shape[1]
 b=np.linalg.lstsq(Q,w,rcond=1e-10)[0];return float(np.linalg.norm(w-Q@b))

def evaluate(angle,z,y,sa,sv,rho,calibration):
 n=len(angle);L,P,A,V=design(angle,z);S=covariance(angle,sa,sv,rho,calibration)
 linked=norm(y,L,S);split=norm(y,P,S);angular=norm(y[:n],A,S[:n,:n]);velocity=norm(y[n:],V,S[n:,n:])
 assert linked+1e-9*max(1,split)>=split
 if rho==0:assert abs(split**2-angular**2-velocity**2)<1e-8*max(1,split**2)
 return dict(linked_norm=linked,split_norm=split,angular_norm=angular,velocity_norm=velocity,linked_error_multiplier_for_norm3=linked/3,split_error_multiplier_for_norm3=split/3)

def synthetic():
 angle=np.repeat([30.,60.,90.,120.,150.],5);z=np.tile([.1,.3,.5,.75,1.],5);L,P,A,V=design(angle,z);checks=0
 # All nuisance combinations, including homogeneous velocity monopoles, must vanish.
 for N in (L,P):
  y=N@np.arange(1,N.shape[1]+1);assert norm(y,N,covariance(angle,1,1,.5,True))<1e-10;checks+=1
 y=np.r_[np.sin(np.deg2rad(2*angle))*(1+z),np.cos(np.deg2rad(3*angle))*(1+z)]
 for sa in ANGULAR:
  for sv in VELOCITY:
   for rho in RHOS:
    no=evaluate(angle,z,y,sa,sv,rho,False);cal=evaluate(angle,z,y,sa,sv,rho,True)
    for key in ('linked_norm','split_norm','angular_norm','velocity_norm'):assert cal[key]<=no[key]+1e-8*max(1,no[key]);checks+=1
 assert abs(U-206264806247.09637)<1e-4;assert abs(10*C/U-1.4534348513185595)<1e-8;checks+=2
 # Positive acceleration toward alpha=0: aberration decreases alpha; Doppler blueshift.
 assert A[0,0]<0 and V[0,0]<0;checks+=1
 # Derivative conversion: delta alpha/(2h)*H0*U, delta z/(2h)*H0*10.
 h=.001;H0=70*31557600/3.0856775814913673e19;da=.002;dz=.004
 mu=da/(2*h)*H0*U;v=C*(dz/(2*h)*H0*10)/(1+.5)
 assert np.isclose(mu/U,H0,rtol=1e-12,atol=0) and np.isclose(v/C,2*H0*10/1.5,rtol=1e-12,atol=0);checks+=1
 return dict(mode='synthetic-only',checks=checks,historical_rows_read=False,case_covariances_checked=54)

def score():
 path=Path(__file__).resolve().parents[3]/'results/radial-fixed-worldline-drift.json';d=json.loads(path.read_text());assert abs(d['angular_conversion_uas_per_rad']-U)<1e-4;cases=[]
 for offset in (.1,.5):
  rows=[r for r in d['curvature'] if r['displacement_c_over_H0']==offset];assert len(rows)==25
  angle=np.array([r['angle_degrees'] for r in rows]);z=np.array([r['base_redshift'] for r in rows]);y=np.r_[[r['angular_rate_uas_per_year'] for r in rows],[C*r['redshift_drift_per_decade']/(1+r['base_redshift']) for r in rows]]
  for sa in ANGULAR:
   for sv in VELOCITY:
    for rho in RHOS:
     for cal in (False,True):cases.append(dict(offset=offset,angular_sd_uas_yr=sa,velocity_sd_cm_s_decade=sv,rho=rho,calibration=cal,**evaluate(angle,z,y,sa,sv,rho,cal)))
 for row in cases:
  if row['calibration']:
   other=next(c for c in cases if not c['calibration'] and all(c[k]==row[k] for k in ('offset','angular_sd_uas_yr','velocity_sd_cm_s_decade','rho')))
   assert row['linked_norm']<=other['linked_norm']+1e-8*max(1,other['linked_norm']);assert row['split_norm']<=other['split_norm']+1e-8*max(1,other['split_norm'])
 return dict(protocol='P-0136',source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),cases=cases,diagnostics=[dict(offset=c['offset'],calibration=c['calibration'],linked_at_least_three=c['linked_norm']>=3,split_at_least_three=c['split_norm']>=3) for c in cases if c['angular_sd_uas_yr']==1 and c['velocity_sd_cm_s_decade']==1 and c['rho']==0])
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--score',action='store_true');a=p.parse_args();start=time.perf_counter();out=score() if a.score else synthetic();out['elapsed_seconds']=time.perf_counter()-start;print(json.dumps(out,indent=2))
