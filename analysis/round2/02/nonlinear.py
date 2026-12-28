"""P-0132 frozen common-support nonlinear stress. Default metadata only."""
import argparse,runpy,sys,contextlib,io,json,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.stats import t
from plate import absorb

def enriched(C,mean,sd):
    z=(C-mean)/sd
    return np.column_stack((z,*[z[:,i]*z[:,j] for i in range(4) for j in range(i,4)]))
def fit(X,Y,s,p):
    R,it,leak=absorb(np.column_stack((X,Y)),[s,p]);x,y=R[:,:X.shape[1]],R[:,X.shape[1]:]
    norm=np.linalg.norm(x,axis=0)
    if np.any(norm==0) or np.linalg.matrix_rank(x/norm,tol=1e-10)<X.shape[1]:raise ValueError('slope rank failure')
    xn=x/norm;gram=xn.T@xn
    beta=np.linalg.solve(gram,xn.T@y)/norm[:,None]
    contrast=np.zeros(X.shape[1]);contrast[:2]=[-1,1]
    factor=float((contrast/norm)@np.linalg.solve(gram,contrast/norm))
    return beta[:2],factor,it

def synthetic():
    rng=np.random.default_rng(132);n=200;c=rng.normal(size=(n,4));q=c[:,0]**2;role=(q>1).astype(float);other=rng.normal(size=n);C=enriched(c,c.mean(0),c.std(0));X=np.column_stack((role,other,C));Y=(.3*role-.2*other+.7*q)[:,None];s=np.arange(n)%4;p=np.arange(n)%5
    b,_,_=fit(X,Y,s,p);assert np.max(np.abs(b[:,0]-[.3,-.2]))<1e-9
    raw,_,_=fit(X[:,:6],Y,s,p);assert abs(raw[0,0]-.3)>.01
    alias=X.copy();alias[:,1]=alias[:,0]
    try:fit(alias,Y,s,p)
    except ValueError:pass
    else:raise AssertionError('alias accepted')
    return {'omitted_quadratic':True,'enriched_recovery':True,'alias_rejected':True}

def main():
    pa=argparse.ArgumentParser();pa.add_argument('stage');pa.add_argument('--score',action='store_true');pa.add_argument('--output',type=Path);a=pa.parse_args();start=time.perf_counter();checks=synthetic();captured={};path=Path(__file__).with_name('roles.py').resolve()
    def tracer(frame,event,arg):
        if event=='return' and frame.f_code.co_name=='main' and Path(frame.f_code.co_filename).resolve()==path:captured.update(frame.f_locals)
    sys.argv=['roles.py',a.stage];sys.setprofile(tracer)
    try:
        with contextlib.redirect_stdout(io.StringIO()):runpy.run_path(str(path),run_name='__main__')
    finally:sys.setprofile(None)
    r=captured['r'];ref=captured['ref'];other=captured['other'];s=captured['s'];p=captured['p'];block=captured['block'];label=np.where(ref,1,np.where(other,2,0));keep=[]
    for ss in np.unique(s):
        k=s==ss
        if all(np.sum(k&(label==v))>=5 for v in [0,1,2]) and all(len(np.unique(block[k&(label==v)]))>=3 for v in [1,2]):keep.append(ss)
    take=np.isin(s,keep);r=r[take];ref=ref[take];other=other[take];s=s[take];p=p[take];block=block[take]
    counts=[int(ref.sum()),int(other.sum())];blocks=[len(np.unique(block[k])) for k in [ref,other]];supported=min(counts)>=500 and min(blocks)>=20 and len(keep)>=30
    C=r[['z','lgm_tot_p50','d4000','log2radius']].to_numpy();mean=C.mean(0);sd=C.std(0);assert np.all(sd>0)
    Z=enriched(C,mean,sd);X0=np.column_stack((ref,other,Z[:,:4]));X1=np.column_stack((ref,other,Z));zero=np.zeros((len(r),1));_,v0,_=fit(X0,zero,s,p);_,v1,it=fit(X1,zero,s,p);fraction=v0/v1
    out={'protocol':'P-0132','outcomes_accessed':False,'synthetic':checks,'rows':len(r),'strata':len(keep),'blocks':len(np.unique(block)),'role_counts':counts,'role_blocks':blocks,'loss_from_P0131':79572-len(r),'contrast_information_fraction':fraction,'supported':bool(supported and fraction>=.1),'global_covariate_mean':mean.tolist(),'global_covariate_population_sd':sd.tolist(),'iterations':it}
    if a.score and out['supported']:
        root=Path(__file__).resolve().parents[3]
        with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as archive:y=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen']).oxygen.loc[r.index].to_numpy()[:,None]
        assert np.isfinite(y).all()
        def pair(k):
            b,v,_=fit(X0[k],y[k],s[k],p[k]);c,w,_=fit(X1[k],y[k],s[k],p[k]);assert v/w>=.1
            bb=np.array([b[0,0],b[1,0],b[1,0]-b[0,0]]);cc=np.array([c[0,0],c[1,0],c[1,0]-c[0,0]])
            return np.concatenate((bb,cc,cc-bb))
        point=pair(np.ones(len(r),dtype=bool));reps=np.array([pair(block!=j) for j in np.unique(block)]);B=len(reps);delta=reps-reps.mean(0);cov=(B-1)/B*delta.T@delta;half=t.ppf(.975,B-1)*np.sqrt(np.diag(cov))
        out.update(outcomes_accessed=True,coefficient_order='restricted,enriched,enriched-minus-restricted; each reference/other/difference',coefficients=point.tolist(),interval95=np.column_stack((point-half,point+half)).tolist(),paired_covariance=cov.tolist(),restricted_difference_minus_P0131=float(point[2]-.005619033463170037),nonlinear_difference_lower_positive=bool(point[5]-half[5]>0))
    out['runtime_seconds']=time.perf_counter()-start;payload=json.dumps(out,indent=2)+'\n'
    if a.output:a.output.write_text(payload)
    print(payload)
if __name__=='__main__':main()
