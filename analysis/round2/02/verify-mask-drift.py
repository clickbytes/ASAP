"""P0137 independent cell square-root whitening; default synthetic only."""
import argparse,importlib.util,json,time
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
ROOT=Path(__file__).resolve().parents[3];C=29979245800.
def white(A,g,sigma,tau):
    g=np.unique(g,return_inverse=True)[1];n=np.bincount(g);out=A/sigma
    for j in range(A.shape[1]):
        mean=np.bincount(g,weights=A[:,j])/n
        out[:,j]+=(mean*(1/np.sqrt(sigma*sigma+n*tau*tau)-1/sigma))[g]
    return out

def project(y,N):
    norm=np.linalg.norm(N,axis=0);u,s,_=np.linalg.svd(N/norm,full_matrices=False);rank=int((s>1e-10*s[0]).sum());res=y-u[:,:rank]@(u[:,:rank].T@y)
    total=np.linalg.matrix_rank(np.column_stack((N/norm,y/max(np.linalg.norm(y),1e-300))),tol=1e-10)
    return float(np.linalg.norm(res)),rank,int(total)
def synthetic():
    rng=np.random.default_rng(137);A=rng.normal(size=(24,4));g=np.repeat(np.arange(6),4);W=white(np.eye(24),g,2,.7);cov=4*np.eye(24)+.49*(g[:,None]==g);assert np.max(abs(W@cov@W.T-np.eye(24)))<1e-12
    assert np.max(abs(white(A,g,2,.7)-W@A))<1e-12
    n=rng.normal(size=(24,3));y=n@np.arange(3);assert project(y,n)[0]<1e-12
    A=rng.normal(size=(40,7));D=rng.normal(size=(20,3));H=np.eye(5)[np.arange(20)%5]
    L=np.block([[A,np.zeros((40,5))],[np.column_stack((D,np.zeros((20,4)))),H]])
    S=np.block([[A,np.zeros((40,8))],[np.zeros((20,7)),D,H]])
    assert project(L@np.arange(12),L)[0]<1e-10
    yy=rng.normal(size=60);ln=project(yy,L)[0];sn=project(yy,S)[0]
    assert ln+1e-10>=sn
    assert abs(sn**2-project(yy[:40],A)[0]**2-project(yy[40:],np.column_stack((D,H)))[0]**2)<1e-10
    return {'linked_acceleration_null':True,'velocity_monopole_null':True,'split_channel_identity':True,'linked_dominance':True,'dense_whitening':True,'matrix_operator_equivalence':True,'injected_nuisance_null':True}
def main():
    pa=argparse.ArgumentParser();pa.add_argument('--score',action='store_true');pa.add_argument('--output',type=Path);a=pa.parse_args();start=time.perf_counter();out={'protocol':'P-0137','paired_grid_scored':False,'synthetic':synthetic(),'solver':'within-cell mean square-root shrink and normalized SVD'}
    if a.score:
        spec=importlib.util.spec_from_file_location('history',ROOT/'analysis/quasar-astrometric-drift-design.py');h=importlib.util.module_from_spec(spec);spec.loader.exec_module(h)
        manifest,meta,fixture=h.read_and_validate_manifest(h.DEFAULT_MANIFEST);obs,counts=h.prepare_metadata(h.read_metadata_tsv(meta));obs['chi']=h.dimensionless_comoving_distances(obs['z']);surfaces=h.load_p0077_surfaces(fixture);data=json.loads(fixture.read_text());U=data['angular_conversion_uas_per_rad'];cases=[]
        for offset in [.1,.5]:
            surface=surfaces[offset];zz=surface['z'];aa=surface['alpha_deg'];vel=np.empty((5,5))
            for row in data['curvature']:
                if row['displacement_c_over_H0']==offset:vel[np.searchsorted(zz,row['base_redshift']),np.searchsorted(aa,row['angle_degrees'])]=C*row['redshift_drift_per_decade']/(1+row['base_redshift'])
            interpolation=RegularGridInterpolator((zz,aa),vel)
            for name,axis in h.AXES:
                nvec=np.stack([h.radec_to_unit(r,d) for r,d in zip(obs['ra_deg'],obs['dec_deg'])]);angle=np.degrees(np.arccos(np.clip(nvec@axis,-1,1)));index=np.flatnonzero((angle>=30-1e-12)&(angle<=150+1e-12));sub={k:v[index] for k,v in obs.items()};n=len(index);z=sub['z'];direction=nvec[index];cells=h.cell_ids(sub['ra_deg'],sub['dec_deg']);Nang,yang,_=h.design_matrix(sub,axis,surface);yv=interpolation(np.column_stack((z,np.clip(angle[index],30,150))))
                hats=np.column_stack([np.interp(z,zz,np.eye(5)[j]) for j in range(5)]);dip=-10*C/U*direction
                NL=np.block([[Nang,np.zeros((2*n,5))],[np.column_stack((dip,np.zeros((n,4)))),hats]])
                NS=np.block([[Nang,np.zeros((2*n,8))],[np.zeros((n,7)),dip,hats]])
                Nv=np.column_stack((dip,hats));groups=np.repeat(cells,2)*2+np.tile([0,1],n)
                for sv in [1,10]:
                    for cal in [False,True]:
                        ta,tv=(3.2,.1) if cal else (0.,0.)
                        wa=white(np.column_stack((yang,Nang)),groups,100,ta);wv=white(np.column_stack((yv,Nv)),cells,sv,tv);an,_,_=project(wa[:,0],wa[:,1:]);vn,_,_=project(wv[:,0],wv[:,1:])
                        values=[]
                        for N in [NL,NS]:
                            A=white(np.column_stack((yang,N[:2*n])),groups,100,ta);V=white(np.column_stack((yv,N[2*n:])),cells,sv,tv);W=np.vstack((A,V));values.append(project(W[:,0],W[:,1:]))
                        linked,split=values;assert linked[0]+1e-8>=split[0];assert abs(split[0]**2-an**2-vn**2)<1e-7*max(1,split[0]**2)
                        cases.append(dict(offset=offset,axis=name,velocity_sd_cm_s_decade=sv,calibration=cal,selected_sources=n,support=h.support_summary(obs,index),angular_norm=an,velocity_norm=vn,linked_norm=linked[0],split_norm=split[0],linked_nuisance_rank=linked[1],linked_total_rank=linked[2],split_nuisance_rank=split[1],split_total_rank=split[2]))
        out.update(paired_grid_scored=True,cases=cases,metadata_counts=counts,input_manifest=manifest)
    out['runtime_seconds']=time.perf_counter()-start;payload=json.dumps(out,indent=2)+'\n'
    if a.output:a.output.write_text(payload)
    print(payload)
if __name__=='__main__':main()
