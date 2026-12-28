"""P-0130; default synthetic/metadata only. --score requires coordinator release."""
import argparse,contextlib,io,json,runpy,sys,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.stats import t

def absorb(A,groups,tol=1e-11,maxiter=10000):
    R=np.array(A,dtype=float,copy=True)
    gg=[np.unique(g,return_inverse=True)[1] for g in groups]
    counts=[np.bincount(g) for g in gg]
    scale=max(1.,np.linalg.norm(R))
    for iteration in range(1,maxiter+1):
        old=R.copy()
        for g,n in zip(gg,counts):
            for j in range(R.shape[1]):R[:,j]-=(np.bincount(g,weights=R[:,j],minlength=len(n))/n)[g]
        if np.linalg.norm(R-old)<=tol*scale:
            leakage=max(np.linalg.norm(np.bincount(g,weights=R[:,j])/np.sqrt(n)) for g,n in zip(gg,counts) for j in range(R.shape[1]))
            if leakage<=tol*scale:return R,iteration,leakage/scale
    raise ValueError('alternating projections failed convergence')

def fit(X,Y,strata,plates=None):
    R,it,leak=absorb(np.column_stack((X,Y)),[strata]+([] if plates is None else [plates]))
    x,y=R[:,:5],R[:,5:];norm=np.linalg.norm(x,axis=0)
    if np.any(norm==0) or np.linalg.matrix_rank(x/norm,tol=1e-10)<5:raise ValueError('slope rank failure')
    coef=np.linalg.lstsq(x/norm,y,rcond=1e-10)[0]/norm[:,None]
    label=x[:,0]-x[:,1:]@np.linalg.lstsq(x[:,1:],x[:,0],rcond=1e-10)[0]
    return coef[0],float(label@label),it,leak

def synthetic():
    s=np.repeat(np.arange(4),12);p=np.tile(np.repeat(np.arange(3),4),4)
    rng=np.random.default_rng(130);X=rng.normal(size=(48,5));Y=(X@np.array([.2,.1,-.3,.4,.2])+np.array([1.,-2.,3.])[p])[:,None]
    b,_,_,_=fit(X,Y,s,p);assert abs(b[0]-.2)<1e-10
    D=np.column_stack((np.eye(4)[s],np.eye(3)[p],X));explicit=np.linalg.lstsq(D,Y,rcond=None)[0][-5]
    assert np.max(np.abs(b-explicit))<1e-10
    alias=X.copy();alias[:,0]=p
    try:fit(alias,Y,s,p)
    except ValueError:pass
    else:raise AssertionError('alias accepted')
    return {'plate_cancellation':True,'explicit_dummy_equivalence':True,'exact_alias_rejected':True}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('stage');parser.add_argument('--score',action='store_true');parser.add_argument('--output',type=Path);a=parser.parse_args();start=time.perf_counter();checks=synthetic()
    sys.argv=['verify-multiplicity.py',a.stage]
    with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(Path(__file__).with_name('verify-multiplicity.py')))
    r=m['r'];X=np.column_stack((r.label,r.z,r.lgm_tot_p50,r.d4000,r.log2radius));s=r.stratum.to_numpy();p=r.plate.to_numpy();block=r.block.to_numpy()
    zero=np.zeros((len(r),1));_,v0,_,_=fit(X,zero,s);_,vp,it,leak=fit(X,zero,s,p);fraction=vp/v0
    out={'protocol':'P-0130','outcomes_accessed':False,'synthetic':checks,'rows':len(r),'strata':int(r.stratum.nunique()),'plates':int(r.plate.nunique()),'blocks':int(r.block.nunique()),'multiplicity_residual_information_fraction':fraction,'metadata_iterations':it,'metadata_normalized_leakage':leak,'resolved':fraction>=.1}
    if a.score and out['resolved']:
        root=Path(__file__).resolve().parents[3]
        with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as archive:f=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen','oiii_5007_flux','h_beta_flux','nii_6584_flux','h_alpha_flux']).loc[r.index]
        assert np.isfinite(f).all().all() and (f.drop(columns='oxygen')>0).all().all()
        Y=np.column_stack((f.oxygen,np.log10(f.oiii_5007_flux/f.h_beta_flux),np.log10(f.nii_6584_flux/f.h_alpha_flux)))
        assert np.max(np.abs(Y[:,0]-(8.533-.214*Y[:,1]+.214*Y[:,2])))<=.0001
        def pair(take):
            b,v,_,_=fit(X[take],Y[take],s[take]);c,w,_,_=fit(X[take],Y[take],s[take],p[take]);assert w/v>=.1
            for coef in (b,c):assert abs(coef[0]+.214*coef[1]-.214*coef[2])<1e-9
            return np.concatenate((b,c,c-b))
        point=pair(np.ones(len(r),dtype=bool));assert abs(point[0]-.0020429924611164)<1e-9
        reps=np.array([pair(block!=b) for b in np.unique(block)]);B=len(reps);delta=reps-reps.mean(axis=0);cov=(B-1)/B*delta.T@delta;half=t.ppf(.975,B-1)*np.sqrt(np.diag(cov))
        out.update(outcomes_accessed=True,coefficient_order='preplate,plate,plate-minus-preplate; each oxygen/logO/logN',coefficients=point.tolist(),interval95=np.column_stack((point-half,point+half)).tolist(),paired_covariance=cov.tolist(),plate_lower_limit_positive=bool(point[3]-half[3]>0))
    out['runtime_seconds']=time.perf_counter()-start;payload=json.dumps(out,indent=2)+'\n'
    if a.output:a.output.write_text(payload)
    print(payload)
if __name__=='__main__':main()
