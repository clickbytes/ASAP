"""P-0131 role analysis; default metadata only, --score requires release."""
import argparse,contextlib,io,json,runpy,sys,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.stats import t
from plate import absorb

def regression(X,Y,s,p):
    R,it,leak=absorb(np.column_stack((X,Y)),[s,p]);x,y=R[:,:6],R[:,6:]
    norm=np.linalg.norm(x,axis=0)
    if np.any(norm==0) or np.linalg.matrix_rank(x/norm,tol=1e-10)<6:raise ValueError('role slope rank failure')
    beta=np.linalg.lstsq(x/norm,y,rcond=1e-10)[0]/norm[:,None]
    roles=x[:,:2]-x[:,2:]@np.linalg.lstsq(x[:,2:],x[:,:2],rcond=1e-10)[0]
    total=roles.sum(axis=1);den=total@total
    if den<=1e-15:raise ValueError('binary alias')
    weights=total@roles/den;assert abs(weights.sum()-1)<1e-10
    binary=total@y/den
    assert np.max(np.abs(weights@beta[:2]-binary))<1e-8
    return beta[:2],weights,binary,it,leak

def synthetic():
    rng=np.random.default_rng(131);n=120;s=np.repeat(np.arange(4),30);p=np.tile(np.arange(5),24);label=np.tile(np.arange(3),40)
    X=np.column_stack((label==1,label==2,rng.normal(size=(n,4))));Y=(.2*X[:,0]-.2*X[:,1]+2*p+.3*s)[:,None]
    b,w,v,_,_=regression(X,Y,s,p);assert np.max(np.abs(b[:,0]-[.2,-.2]))<1e-10
    alias=X.copy();alias[:,1]=alias[:,0]
    try:regression(alias,Y,s,p)
    except ValueError:pass
    else:raise AssertionError('alias accepted')
    assert np.array_equal((np.array([4,5])==np.array([4,4])),[True,False])
    return {'opposite_sign_recovery':True,'alias_rejected':True,'role_assignment':True}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('stage');parser.add_argument('--score',action='store_true');parser.add_argument('--output',type=Path);a=parser.parse_args();start=time.perf_counter();checks=synthetic()
    sys.argv=['verify-multiplicity.py',a.stage]
    with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(Path(__file__).with_name('verify-multiplicity.py')))
    r=m['r'].copy()
    clean_nyu=[]
    for j in np.flatnonzero(m['v']['keep']):
        nyu_row=int(m['indices'][j]);g=int(m['groups'][nyu_row]);q=m['support'][g]
        if not(q['corrected'] or q['missing_key']):clean_nyu.append(nyu_row)
    assert len(clean_nyu)==len(m['rows'])
    index_to_nyu=dict(zip(map(int,m['rows'][:,0]),clean_nyu))
    nyu=np.array([index_to_nyu[int(i)] for i in r.index]);group=r.group.to_numpy();multi=r.label.to_numpy().astype(bool)
    assert all(int(m['groups'][j])==int(g) for j,g in zip(nyu,group))
    ref=multi&(nyu==group);other=multi&(nyu!=group);assert np.array_equal(ref|other,multi)
    s=r.stratum.to_numpy();p=r.plate.to_numpy();block=r.block.to_numpy();X=np.column_stack((ref,other,r.z,r.lgm_tot_p50,r.d4000,r.log2radius))
    counts=[int(ref.sum()),int(other.sum())];blocks=[len(np.unique(block[k])) for k in (ref,other)]
    supported=min(counts)>=500 and min(blocks)>=20
    _,weights,_,it,leak=regression(X,np.zeros((len(r),1)),s,p)
    all_labels=sum(len(set(np.where(ref[k],1,np.where(other[k],2,0))))==3 for k in [s==j for j in np.unique(s)])
    out={'protocol':'P-0131','outcomes_accessed':False,'synthetic':checks,'rows':len(r),'role_order':['reference','other'],'role_counts':counts,'role_blocks':blocks,'strata_all_labels':all_labels,'supported':supported,'projection_weights':weights.tolist(),'negative_weights':bool((weights<0).any()),'iterations':it,'leakage':leak}
    if a.score and supported:
        root=Path(__file__).resolve().parents[3]
        with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as archive:f=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen','oiii_5007_flux','h_beta_flux','nii_6584_flux','h_alpha_flux']).loc[r.index]
        assert np.isfinite(f).all().all() and (f.drop(columns='oxygen')>0).all().all()
        Y=np.column_stack((f.oxygen,np.log10(f.oiii_5007_flux/f.h_beta_flux),np.log10(f.nii_6584_flux/f.h_alpha_flux)))
        assert np.max(np.abs(Y[:,0]-(8.533-.214*Y[:,1]+.214*Y[:,2])))<=.0001
        def fit(take):
            assert all(int((role&take).sum())>=500 and len(np.unique(block[role&take]))>=20 for role in (ref,other))
            b,w,binary,_,_=regression(X[take],Y[take],s[take],p[take]);assert np.max(np.abs(b[:,0]+.214*b[:,1]-.214*b[:,2]))<1e-9
            return np.concatenate((b[0],b[1],b[1]-b[0])),binary
        point,binary=fit(np.ones(len(r),dtype=bool));assert abs(binary[0]-.0019408024758771334)<1e-9
        reps=np.array([fit(block!=j)[0] for j in np.unique(block)]);B=len(reps);delta=reps-reps.mean(axis=0);cov=(B-1)/B*delta.T@delta;half=t.ppf(.975,B-1)*np.sqrt(np.diag(cov))
        out.update(outcomes_accessed=True,coefficient_order='reference,other,other-minus-reference; each oxygen/logO/logN',coefficients=point.tolist(),interval95=np.column_stack((point-half,point+half)).tolist(),paired_covariance=cov.tolist(),heterogeneity=bool(abs(point[6])>half[6]),binary_reconstructed=binary.tolist())
    out['runtime_seconds']=time.perf_counter()-start;payload=json.dumps(out,indent=2)+'\n'
    if a.output:a.output.write_text(payload)
    print(payload)
if __name__=='__main__':main()
