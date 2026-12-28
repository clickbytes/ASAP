"""Released P-0130 check by plate-eliminated stratum Schur complement."""
import contextlib,io,json,runpy,sys,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.stats import t
ROOT=Path(__file__).resolve().parents[3]
def fit(X,Y,s,p):
 _,s=np.unique(s,return_inverse=True);ns=np.bincount(s);A=np.column_stack((X,Y))
 if p is None:R=A-np.array([np.bincount(s,weights=A[:,j])/ns for j in range(A.shape[1])]).T[s];fe_rank=len(ns)
 else:
  _,p=np.unique(p,return_inverse=True);np_=np.bincount(p)
  C=coo_matrix((np.ones(len(s)),(s,p)),shape=(len(ns),len(np_))).tocsr()
  pm=np.array([np.bincount(p,weights=A[:,j])/np_ for j in range(A.shape[1])]).T
  AP=A-pm[p]
  S=np.diag(ns)-(C.multiply(1/np_)@C.T).toarray()
  B=np.array([np.bincount(s,weights=AP[:,j]) for j in range(A.shape[1])]).T
  val,U=eigh(S);keep=val>1e-9;theta=(U[:,keep]/val[keep])@(U[:,keep].T@B)
  ptheta=(C.T@theta)/np_[:,None];R=AP-theta[s]+ptheta[p];fe_rank=int(keep.sum()+len(np_))
 xx,yy=R[:,:5],R[:,5:];norm=np.linalg.norm(xx,axis=0)
 if np.any(norm<=1e-10*np.maximum(1,np.linalg.norm(X,axis=0))):raise ValueError('absorbed slope')
 rank=np.linalg.matrix_rank(xx/norm,tol=1e-10)
 if rank!=5:raise ValueError('slope rank')
 beta=np.linalg.lstsq(xx/norm,yy,rcond=1e-10)[0]/norm[:,None]
 label=xx[:,0]-xx[:,1:]@np.linalg.lstsq(xx[:,1:],xx[:,0],rcond=None)[0]
 leakage=max(np.linalg.norm(np.bincount(g,weights=R[:,j])/np.sqrt(np.bincount(g))) for g in ([s] if p is None else [s,p]) for j in range(R.shape[1]))/max(1,np.linalg.norm(A))
 return beta[0],float(label@label),float(leakage),int(rank),fe_rank

def main(stage,out):
 start=time.monotonic()
 rng=np.random.default_rng(60130);ss=np.repeat(np.arange(4),12);pp=np.tile(np.repeat(np.arange(3),4),4);xx=rng.normal(size=(48,5));yy=(xx@np.array([.2,.1,-.3,.4,.2])+ss+3*pp)[:,None]
 beta,*_=fit(xx,yy,ss,pp)
 explicit=np.linalg.lstsq(np.column_stack((np.eye(4)[ss],np.eye(3)[pp],xx)),yy,rcond=None)[0][-5]
 assert abs(beta[0]-.2)<1e-10 and abs(beta[0]-explicit[0])<1e-10
 alias=xx.copy();alias[:,0]=pp
 try:fit(alias,yy,ss,pp)
 except ValueError:pass
 else:raise AssertionError('alias accepted')
 sys.argv=['verify-multiplicity.py',stage]
 with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(ROOT/'analysis/round2/02/verify-multiplicity.py'))
 r=m['r'];X=np.column_stack((r.label,r.z,r.lgm_tot_p50,r.d4000,r.log2radius));s=r.stratum.to_numpy();p=r.plate.to_numpy();blocks=r.block.to_numpy()
 with ZipFile(ROOT/'results/sdss-sky/sdss-replay.zip') as archive:f=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen','oiii_5007_flux','h_beta_flux','nii_6584_flux','h_alpha_flux']).loc[r.index]
 assert np.isfinite(f).all().all() and (f.drop(columns='oxygen')>0).all().all()
 Y=np.column_stack((f.oxygen,np.log10(f.oiii_5007_flux/f.h_beta_flux),np.log10(f.nii_6584_flux/f.h_alpha_flux)))
 assert np.max(np.abs(Y[:,0]-(8.533-.214*Y[:,1]+.214*Y[:,2])))<=.0001
 maxleak=0
 def pair(take):
  nonlocal maxleak
  a,va,la,ra,fa=fit(X[take],Y[take],s[take],None);b,vb,lb,rb,fb=fit(X[take],Y[take],s[take],p[take]);maxleak=max(maxleak,la,lb)
  assert vb/va>=.1
  return np.concatenate((a,b,b-a)),vb/va,[ra,rb],[fa,fb]
 point,fraction,ranks,feranks=pair(np.ones(len(r),bool));reps=np.array([pair(blocks!=b)[0] for b in np.unique(blocks)])
 centered=reps-reps.mean(0);cov=(len(reps)-1)/len(reps)*centered.T@centered;half=t.ppf(.975,len(reps)-1)*np.sqrt(np.diag(cov))
 result={'scope':'released P-0130 only; independent Schur absorption, shared metadata roster','rows':len(r),'strata':len(np.unique(s)),'plates':len(np.unique(p)),'blocks':len(reps),'coefficients':point.tolist(),'interval95':np.column_stack((point-half,point+half)).tolist(),'paired_covariance':cov.tolist(),'information_fraction':fraction,'slope_ranks':ranks,'fixed_effect_ranks':feranks,'maximum_normalized_leakage':maxleak,'runtime_s':time.monotonic()-start}
 Path(out).write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in ('paired_covariance','interval95')}))
if __name__=='__main__':main(*sys.argv[1:])
