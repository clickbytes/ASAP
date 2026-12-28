"""Released exact P-0131 verification: Schur fixed effects, original-index role mapping."""
import contextlib,io,json,runpy,sys,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.stats import t
nonlinear_mode='--nonlinear' in sys.argv
start=time.perf_counter();root=Path(__file__).resolve().parents[3];stage=sys.argv[1]
sys.argv=['verify-multiplicity.py',stage]
with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(root/'analysis/round2/02/verify-multiplicity.py'))
r=m['r'];nyu_by_key={}
v=m['v'];d=v['data']
for j in np.flatnonzero(v['keep']):
 row=int(v['indices'][j]);g=int(v['group'][row]);q=v['support'][g]
 if q['corrected'] or q['missing_key']:continue
 key=tuple(int(d['selected'][k][row]) for k in ('PLATE','MJD','FIBERID'));assert key not in nyu_by_key;nyu_by_key[key]=row
nyu=np.array([nyu_by_key[tuple(map(int,key))] for key in r[['plate','mjd','fiberid']].to_numpy()]);group=r.group.to_numpy();multi=r.label.to_numpy().astype(bool)
assert np.array_equal(v['group'][nyu],group)
ref=multi&(nyu==group);other=multi&(nyu!=group);assert not np.any(ref&other);assert np.array_equal(ref|other,multi)
X=np.column_stack((ref,other,r.z,r.lgm_tot_p50,r.d4000,r.log2radius));s=r.stratum.to_numpy();p=r.plate.to_numpy();block=r.block.to_numpy()
# Independently eliminate plate intercepts and solve the stratum Schur system.
source=(root/'analysis/round2/06/verify_plate_schur.py').read_text();body=source[source.index('def fit('):source.index(' xx,yy=R[:,:5]')]+ ' return R\n';ns=dict(np=np,eigh=eigh,coo_matrix=coo_matrix);exec(body,ns);residual=ns['fit']
with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as ar:f=pd.read_csv(ar.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen'] if nonlinear_mode else ['oxygen','oiii_5007_flux','h_beta_flux','nii_6584_flux','h_alpha_flux']).loc[r.index]
Y=f.oxygen.to_numpy()[:,None] if nonlinear_mode else np.column_stack((f.oxygen,np.log10(f.oiii_5007_flux/f.h_beta_flux),np.log10(f.nii_6584_flux/f.h_alpha_flux)))
if not nonlinear_mode:assert np.max(np.abs(Y[:,0]-(8.533-.214*Y[:,1]+.214*Y[:,2])))<=.0001
if nonlinear_mode:
 keep=[]
 for ss in np.unique(s):
  k=s==ss;label=np.where(ref,1,np.where(other,2,0))
  if all(np.sum(k&(label==v))>=5 for v in (0,1,2)) and all(len(np.unique(block[k&(label==v)]))>=3 for v in (1,2)):keep.append(ss)
 take=np.isin(s,keep);r=r[take];X=X[take];Y=Y[take,:1];s=s[take];p=p[take];block=block[take];ref=ref[take];other=other[take]
 C=X[:,2:];mean=C.mean(0);sd=C.std(0);assert np.all(sd>0);Z=(C-mean)/sd
 A=np.column_stack((X[:,:2],Z));B=np.column_stack((A,*[Z[:,i]*Z[:,j] for i in range(4) for j in range(i,4)]))
 assert len(r)==53540
 def nonlinear_fit(design,k):
  R=residual(design[k],Y[k],s[k],p[k]);n=design.shape[1];xx,yy=R[:,:n],R[:,n:];norm=np.linalg.norm(xx,axis=0);assert np.linalg.matrix_rank(xx/norm,tol=1e-10)==n
  beta=np.linalg.lstsq(xx/norm,yy,rcond=1e-10)[0]/norm[:,None]
  gram=(xx/norm).T@(xx/norm);contrast=np.zeros(n);contrast[:2]=[-1,1];factor=(contrast/norm)@np.linalg.solve(gram,contrast/norm)
  roles=xx[:,:2]-xx[:,2:]@np.linalg.lstsq(xx[:,2:],xx[:,:2],rcond=1e-10)[0];total=roles.sum(1);weights=total@roles/(total@total)
  assert abs(weights.sum()-1)<1e-10;assert abs((weights@beta[:2]).item()-(total@yy/(total@total)).item())<1e-8
  return np.array([beta[0,0],beta[1,0],beta[1,0]-beta[0,0]]),float(factor),weights
 def pair(k):
  for role in (ref,other):assert (role&k).sum()>=500 and len(np.unique(block[role&k]))>=20
  a,v,w0=nonlinear_fit(A,k);b,w,w1=nonlinear_fit(B,k);assert v/w>=.1
  return np.concatenate((a,b,b-a)),v/w,[w0.tolist(),w1.tolist()]
 point,fraction,weights=pair(np.ones(len(r),bool));reps=np.array([pair(block!=j)[0] for j in np.unique(block)]);delta=reps-reps.mean(0);cov=(len(reps)-1)/len(reps)*delta.T@delta
 saved=json.loads((root/'analysis/round2/02/nonlinear-result.json').read_text());coefdiff=float(np.max(np.abs(point-saved['coefficients'])));covdiff=float(np.max(np.abs(cov-saved['paired_covariance'])));assert coefdiff<1e-8 and covdiff<1e-10
 assert np.max(np.abs(mean-saved['global_covariate_mean']))<1e-12 and np.max(np.abs(sd-saved['global_covariate_population_sd']))<1e-12
 half=t.ppf(.975,len(reps)-1)*np.sqrt(np.diag(cov));out=dict(scope='released exact P-0132 Schur verification only',rows=len(r),loss_from_P0131=79572-len(r),strata=len(keep),role_counts=[int(ref.sum()),int(other.sum())],projection_weights_restricted_enriched=weights,coefficients=point.tolist(),interval95=np.column_stack((point-half,point+half)).tolist(),paired_covariance=cov.tolist(),contrast_information_fraction=fraction,maximum_coefficient_difference=coefdiff,maximum_covariance_difference=covdiff,blocks=len(reps),elapsed_seconds=time.perf_counter()-start)
 print(json.dumps(out,indent=2));sys.exit(0)
for role in (ref,other):assert role.sum()>=500 and len(np.unique(block[role]))>=20
def fit(take):
 for role in (ref,other):assert int((role&take).sum())>=500 and len(np.unique(block[role&take]))>=20
 R=residual(X[take],Y[take],s[take],p[take]);xx,yy=R[:,:6],R[:,6:];scale=np.linalg.norm(xx,axis=0);assert np.linalg.matrix_rank(xx/scale,tol=1e-10)==6
 beta=np.linalg.lstsq(xx/scale,yy,rcond=1e-10)[0]/scale[:,None];roles=xx[:,:2]-xx[:,2:]@np.linalg.lstsq(xx[:,2:],xx[:,:2],rcond=1e-10)[0];total=roles.sum(1);weights=total@roles/(total@total);binary=total@yy/(total@total)
 assert abs(weights.sum()-1)<1e-10;assert np.max(np.abs(weights@beta[:2]-binary))<1e-8
 assert np.max(np.abs(beta[:2,0]+.214*beta[:2,1]-.214*beta[:2,2]))<1e-9
 return np.concatenate((beta[0],beta[1],beta[1]-beta[0])),weights,binary
assert r.index.is_unique
point,weights,binary=fit(np.ones(len(r),bool));reps=np.array([fit(block!=b)[0] for b in np.unique(block)]);delta=reps-reps.mean(0);cov=(len(reps)-1)/len(reps)*delta.T@delta
saved=json.loads((root/'analysis/round2/02/roles-result.json').read_text());coefdiff=float(np.max(np.abs(point-saved['coefficients'])));covdiff=float(np.max(np.abs(cov-saved['paired_covariance'])));assert coefdiff<1e-8 and covdiff<1e-10
half=t.ppf(.975,len(reps)-1)*np.sqrt(np.diag(cov));out=dict(scope='independent numerical verification of released exact P-0131 only',rows=len(r),role_counts=[int(ref.sum()),int(other.sum())],projection_weights=weights.tolist(),coefficients=point.tolist(),binary_reconstructed=binary.tolist(),paired_covariance=cov.tolist(),interval95=np.column_stack((point-half,point+half)).tolist(),maximum_coefficient_difference=coefdiff,maximum_covariance_difference=covdiff,blocks=len(reps),elapsed_seconds=time.perf_counter()-start)
print(json.dumps(out,indent=2))
