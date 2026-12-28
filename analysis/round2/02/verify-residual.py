"""Released P-0129 independent aggregation using 02 metadata roster."""
import argparse,runpy,sys,contextlib,io,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
p=argparse.ArgumentParser();p.add_argument('stage');p.add_argument('--output',type=Path,required=True);a=p.parse_args()
sys.argv=['verify-multiplicity.py',a.stage]
with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(Path(__file__).with_name('verify-multiplicity.py')))
r=m['r'].copy();root=Path(__file__).resolve().parents[3]
with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as archive:
    f=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen','oiii_5007_flux','h_beta_flux','nii_6584_flux','h_alpha_flux'])
f=f.loc[r.index];flux=f.iloc[:,0:0]
for k in ['oiii_5007_flux','h_beta_flux','nii_6584_flux','h_alpha_flux']:assert (f[k]>0).all() and np.isfinite(f[k]).all()
Y=np.column_stack((f.oxygen,np.log10(f.oiii_5007_flux/f.h_beta_flux),np.log10(f.nii_6584_flux/f.h_alpha_flux)))
closure=float(np.max(np.abs(Y[:,0]-(8.533-.214*Y[:,1]+.214*Y[:,2]))));assert closure<=.0001
X=np.column_stack((r.label,r.z,r.lgm_tot_p50,r.d4000,r.log2radius))
strata=r.stratum.to_numpy();blocks=r.block.to_numpy()
def fit(take):
    xx=X[take].copy();yy=Y[take].copy();ss=strata[take]
    # Independent sufficient cross-products accumulated stratum by stratum.
    gram=np.zeros((5,5));cross=np.zeros((5,3))
    for s in np.unique(ss):
        x=xx[ss==s];y=yy[ss==s];x=x-x.mean(axis=0);y=y-y.mean(axis=0)
        gram+=x.T@x;cross+=x.T@y
    assert np.linalg.matrix_rank(gram)==5
    adjusted=np.linalg.solve(gram,cross)
    raw=cross[0]/gram[0,0]
    balance=gram[0,1:]/gram[0,0]
    assert np.max(np.abs(raw-adjusted[0]-balance@adjusted[1:]))<1e-9
    assert abs(raw[0]+.214*raw[1]-.214*raw[2])<1e-10
    return np.concatenate((raw,adjusted[0],adjusted[0]-raw)),adjusted,balance
allmask=np.ones(len(r),dtype=bool);point,coef,balance=fit(allmask)
assert abs(point[0]-.0030262021066719664)<1e-10
reps=np.array([fit(blocks!=b)[0] for b in np.unique(blocks)])
center=reps-reps.mean(axis=0);cov=(len(reps)-1)/len(reps)*(center.T@center)
out={'scope':'released P-0129 verification; shared identity source, independent cross-products','rows':len(r),'strata':int(r.stratum.nunique()),'blocks':len(reps),'closure_max_abs_dex':closure,'coefficient_order':'raw oxygen,raw logO,raw logN,adjusted oxygen,adjusted logO,adjusted logN,adjusted-minus-raw oxygen/logO/logN','coefficients':point.tolist(),'adjusted_design_coefficients':coef.tolist(),'signed_balance':balance.tolist(),'paired_jackknife_covariance':cov.tolist()}
a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'coefficients':point.tolist(),'closure':closure}))
