"""P-0133 independent sufficient-statistic verifier; default outcome-blind."""
import argparse,runpy,sys,contextlib,io,json,hashlib
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd

def stats(x,y,s):
    out={}
    for key in np.unique(s):
        a=x[s==key];b=y[s==key];out[int(key)]=(len(a),a.sum(0),float(b.sum()),a.T@a,a.T@b)
    return out

def predict(x,y,s,block):
    total=stats(x,y,s);prediction=np.full(len(y),np.nan);folds=[]
    for b in np.unique(block):
        test=block==b;part=stats(x[test],y[test],s[test]);G=np.zeros((x.shape[1],x.shape[1]));h=np.zeros(x.shape[1]);means={}
        for key,(n,sx,sy,xx,xy) in total.items():
            if key in part:
                nn,ax,ay,axx,axy=part[key];n=n-nn;sx=sx-ax;sy=sy-ay;xx=xx-axx;xy=xy-axy
            if n==0:raise ValueError('unseen training stratum')
            G+=xx-np.outer(sx,sx)/n;h+=xy-sx*sy/n;means[key]=(sx/n,sy/n)
        scales=np.sqrt(np.maximum(np.diag(G),0))
        if np.any(scales==0) or np.linalg.matrix_rank(G/np.outer(scales,scales),tol=1e-10)<x.shape[1]:raise ValueError('training rank failure')
        beta=np.linalg.solve(G/np.outer(scales,scales),h/scales)/scales
        for key in np.unique(s[test]):
            k=test&(s==key);mx,my=means[int(key)];prediction[k]=my+(x[k]-mx)@beta
        folds.append(int(b))
    assert np.isfinite(prediction).all();return prediction

def synthetic():
    rng=np.random.default_rng(133);n=120;s=np.arange(n)%3;b=np.arange(n)%5;cov=rng.normal(size=(n,1));role=(np.arange(n)%2)[:,None];y=.3*cov[:,0]+.7*role[:,0]+s
    p=predict(np.column_stack((cov,role)),y,s,b);assert np.max(np.abs(p-y))<1e-10
    q=predict(cov,y,s,b);assert np.mean((q-y)**2)>.01
    zero=predict(cov,np.zeros(n),s,b);assert np.max(abs(zero))==0
    try:predict(cov,y,b,b)
    except ValueError:pass
    else:raise AssertionError('unseen stratum accepted')
    # A held-out target contributes equally to total and subtracted block stats.
    yy=y.copy();yy[b==0]+=100
    pp=predict(np.column_stack((cov,role)),yy,s,b);assert np.max(abs(pp[b==0]-p[b==0]))<1e-10
    return {'known_advantage':True,'exact_null':True,'unseen_stratum_rejection':True,'held_target_invariance':True}

def main():
    pa=argparse.ArgumentParser();pa.add_argument('stage');pa.add_argument('--score',action='store_true');pa.add_argument('--output',type=Path);a=pa.parse_args();checks=synthetic();captured={};path=Path(__file__).with_name('roles.py').resolve()
    def tracer(frame,event,arg):
        if event=='return' and frame.f_code.co_name=='main' and Path(frame.f_code.co_filename).resolve()==path:captured.update(frame.f_locals)
    sys.argv=['roles.py',a.stage];sys.setprofile(tracer)
    try:
        with contextlib.redirect_stdout(io.StringIO()):runpy.run_path(str(path),run_name='__main__')
    finally:sys.setprofile(None)
    r=captured['r'];s=captured['s'];block=captured['block'];ref=captured['ref'];other=captured['other'];cov=r[['z','lgm_tot_p50','d4000','log2radius']].to_numpy();designs=[cov,np.column_stack((cov,ref|other)),np.column_stack((cov,ref,other))]
    for x in designs:predict(x,np.zeros(len(r)),s,block)
    assert r.groupby('group').block.nunique().max()==1
    out={'protocol':'P-0133','outcomes_accessed':False,'synthetic':checks,'rows':len(r),'blocks':len(np.unique(block)),'all_metadata_folds_supported':True,'representation':'train totals minus held-block sufficient statistics per stratum'}
    plates=r.plate.to_numpy()
    overlap=[float(np.isin(plates[block==b],np.unique(plates[block!=b])).mean()) for b in np.unique(block)]
    out['held_rows_plate_overlap_fraction_range']=[min(overlap),max(overlap)]
    if a.score:
        root=Path(__file__).resolve().parents[3]
        assert hashlib.sha256((root/'results/sdss-sky/sdss-replay.zip').read_bytes()).hexdigest()=='a098852dd385e22373918cd5448321e4e027b45cdd31d3b018281c8253068147'
        with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as archive:y=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen']).oxygen.loc[r.index].to_numpy()
        pp=[predict(x,y,s,block) for x in designs];errors=[y-p for p in pp];sq=np.array([e*e for e in errors]);gains=sq[0]-sq[1:];fold=np.array([[g[block==b].mean() for b in np.unique(block)] for g in gains]);role=np.where(ref,1,np.where(other,2,0))
        out.update(outcomes_accessed=True,model_order=['baseline','binary','roles'],rmse=np.sqrt(sq.mean(1)).tolist(),mae=[float(np.mean(abs(e))) for e in errors],mean_mse_gains=gains.mean(1).tolist(),relative_gains=(gains.mean(1)/sq[0].mean()).tolist(),equal_block_mean_gains=fold.mean(1).tolist(),positive_blocks=(fold>0).sum(1).tolist(),block_gain_ranges=np.column_stack((fold.min(1),fold.max(1))).tolist(),block_gain_medians=np.median(fold,axis=1).tolist(),role_counts=[int((role==j).sum()) for j in range(3)],role_total_squared_error_changes=[[float(g[role==j].sum()) for j in range(3)] for g in gains],diagnostic_pass=bool(gains[1].mean()>0 and (fold[1]>0).sum()>len(np.unique(block))/2))
    payload=json.dumps(out,indent=2)+'\n'
    if a.output:a.output.write_text(payload)
    print(payload)
if __name__=='__main__':main()
