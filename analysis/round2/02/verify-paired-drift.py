"""Independent P0136 symmetric-eigen whitening verifier; default synthetic only."""
import argparse,json,time,hashlib
from pathlib import Path
import numpy as np
C=29979245800.;U=180/np.pi*3600*1e6

def inputs(angle,z,sa,sv,rho,calibration,conversion=U):
    n=len(z);A=np.column_stack((-np.sin(angle),np.cos(angle)));V=-10*C/conversion*np.column_stack((np.cos(angle),np.sin(angle)))
    Z=(z[:,None]==np.unique(z)).astype(float);Q=(angle[:,None]==np.unique(angle)).astype(float)
    common=np.zeros((2*n,1+Z.shape[1]));common[:n,0]=1;common[n:,1:]=Z
    linked=np.column_stack((np.vstack((A,V)),common));split=np.column_stack((np.block([[A,np.zeros_like(A)],[np.zeros_like(V),V]]),common))
    cov=np.block([[sa*sa*np.eye(n),rho*sa*sv*np.eye(n)],[rho*sa*sv*np.eye(n),sv*sv*np.eye(n)]])
    if calibration:cov+=np.block([[sa*sa*Q@Q.T,np.zeros((n,n))],[np.zeros((n,n)),sv*sv*Q@Q.T]])
    return cov,linked,split,np.column_stack((A,np.ones(n))),np.column_stack((V,Z))
def norm(y,N,cov):
    eigen,vectors=np.linalg.eigh(cov);assert eigen.min()>0
    W=(vectors/np.sqrt(eigen)).T;d=W@N;scale=np.linalg.norm(d,axis=0);assert np.all(scale>0)
    u,s,_=np.linalg.svd(d/scale,full_matrices=False);rank=int((s>1e-10*s[0]).sum());assert rank==N.shape[1]
    q=u[:,:rank];v=W@y;return float(np.linalg.norm(v-q@(q.T@v)))
def solve(y,a,z,sa,sv,rho,cal,u=U):
    cov,L,S,A,V=inputs(a,z,sa,sv,rho,cal,u);n=len(z)
    l=norm(y,L,cov);s=norm(y,S,cov);an=norm(y[:n],A,cov[:n,:n]);vn=norm(y[n:],V,cov[n:,n:]);assert l+1e-9>=s
    if rho==0:assert abs(s*s-an*an-vn*vn)<1e-8*max(1,s*s)
    return l,s,an,vn

def synthetic():
    a=np.tile(np.deg2rad([10,45,90,135,170]),5);z=np.repeat(np.arange(5),5);cov,L,S,A,V=inputs(a,z,1,1,0,False)
    injected=L@np.arange(L.shape[1]);assert norm(injected,L,cov)<1e-10
    y=np.sin(np.arange(50));base=solve(y,a,z,1,1,0,False);cal=solve(y,a,z,1,1,0,True);assert cal[0]<=base[0]+1e-10 and cal[1]<=base[1]+1e-10
    for rho in [-.5,.5]:solve(y,a,z,.01,10,rho,True)
    assert np.isclose(10*C/U,.1*2997924580000/U)
    return {'acceleration_frame_monopoles_absorbed':True,'homogeneous_null':norm(np.zeros(50),L,cov)==0,'positive_definite_correlated_covariance':True,'linked_split_order':True,'calibration_contraction':True,'zero_correlation_channel_identity':True,'velocity_unit_factor':10*C/U}
def main():
    pa=argparse.ArgumentParser();pa.add_argument('--score',action='store_true');pa.add_argument('--output',type=Path);args=pa.parse_args();start=time.perf_counter();out={'protocol':'P-0136','historical_grid_scored':False,'synthetic':synthetic(),'solver':'symmetric eigendecomposition covariance whitening; normalized SVD nuisance range'}
    if args.score:
        path=Path(__file__).resolve().parents[3]/'results/radial-fixed-worldline-drift.json';raw=path.read_bytes();data=json.loads(raw);cases=[]
        for offset in [.1,.5]:
            rows=[r for r in data['curvature'] if r['displacement_c_over_H0']==offset];assert len(rows)==25
            a=np.deg2rad([r['angle_degrees'] for r in rows]);z=np.array([r['base_redshift'] for r in rows]);y=np.r_[[r['angular_rate_uas_per_year'] for r in rows],[C*r['redshift_drift_per_decade']/(1+r['base_redshift']) for r in rows]]
            for sa in [100,1,.01]:
                for sv in [10,1,.01]:
                    for rho in [-.5,0,.5]:
                        for cal in [False,True]:
                            l,s,an,vn=solve(y,a,z,sa,sv,rho,cal,data['angular_conversion_uas_per_rad']);cases.append(dict(offset=offset,angular_sd_uas_yr=sa,velocity_sd_cm_s_decade=sv,rho=rho,calibration=cal,linked_norm=l,split_norm=s,angular_norm=an,velocity_norm=vn,linked_error_multiplier_for_norm3=l/3,split_error_multiplier_for_norm3=s/3))
        out.update(historical_grid_scored=True,input_sha256=hashlib.sha256(raw).hexdigest(),cases=cases)
    out['runtime_seconds']=time.perf_counter()-start;payload=json.dumps(out,indent=2)+'\n'
    if args.output:args.output.write_text(payload)
    print(payload)
if __name__=='__main__':main()
