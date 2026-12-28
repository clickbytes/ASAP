"""P-0134 independent plate-disjoint verification; default mode does not read outcomes."""
import argparse,runpy,sys,contextlib,io,json,time
from pathlib import Path
import numpy as np

def training_mask(block,plate,b):
    test=block==b;return (~test)&~np.isin(plate,np.unique(plate[test]))
def synthetic():
    b=np.array([0,0,1,1,2,2]);p=np.array([10,11,11,12,13,13])
    mask=training_mask(b,p,0);assert np.array_equal(mask,[False,False,False,True,True,True])
    assert np.array_equal(training_mask(b,np.array([10,10,11,11,12,12]),0),b!=0)
    s=np.array([0,1,1,0,0,0]);assert 1 not in s[mask]
    return {'crossing_plate_removed':True,'disjoint_case':True,'lost_stratum_detected':True}
def main():
    pa=argparse.ArgumentParser();pa.add_argument('stage');pa.add_argument('--score',action='store_true');pa.add_argument('--output',type=Path);a=pa.parse_args();start=time.perf_counter();checks=synthetic();captured={};path=Path(__file__).with_name('roles.py').resolve()
    def tracer(frame,event,arg):
        if event=='return' and frame.f_code.co_name=='main' and Path(frame.f_code.co_filename).resolve()==path:captured.update(frame.f_locals)
    sys.argv=['roles.py',a.stage];sys.setprofile(tracer)
    try:
        with contextlib.redirect_stdout(io.StringIO()):runpy.run_path(str(path),run_name='__main__')
    finally:sys.setprofile(None)
    r=captured['r'];s=captured['s'];block=captured['block'];ref=captured['ref'];other=captured['other'];plate=r.plate.to_numpy();group=r.group.to_numpy();cov=r[['z','lgm_tot_p50','d4000','log2radius']].to_numpy();designs=[cov,np.column_stack((cov,ref|other)),np.column_stack((cov,ref,other))]
    failed=[];removed=[];coverage=np.zeros(len(r),int)
    for b in np.unique(block):
        test=block==b;train=training_mask(block,plate,b);coverage[test]+=1;removed.append(int(((block!=b)&~train).sum()))
        assert not np.intersect1d(group[test],group[train]).size and not np.intersect1d(plate[test],plate[train]).size
        missing=np.setdiff1d(s[test],s[train]);reason=[]
        if len(missing):reason.append('unseen_training_strata')
        else:
            for k,X in enumerate(designs):
                x=X[train].copy();ss=s[train]
                for key in np.unique(ss):x[ss==key]-=x[ss==key].mean(0)
                norm=np.linalg.norm(x,axis=0)
                if np.any(norm==0) or np.linalg.matrix_rank(x/norm,tol=1e-10)<X.shape[1]:reason.append('rank_failure_model_'+str(k))
        if reason:failed.append({'block':int(b),'reason':reason,'missing_stratum_count':len(missing),'training_rows':int(train.sum()),'test_rows':int(test.sum())})
    assert np.all(coverage==1)
    out={'protocol':'P-0134','outcomes_accessed':False,'synthetic':checks,'rows':len(r),'blocks':len(np.unique(block)),'all_metadata_folds_supported':not failed,'failed_blocks':failed,'additional_training_rows_removed_range':[min(removed),max(removed)],'rows_predicted_once_metadata':int((coverage==1).sum()),'outcome_scoring_permitted_by_support':not failed,'runtime_seconds':time.perf_counter()-start}
    if a.score and not failed:
        import importlib.util
        spec=importlib.util.spec_from_file_location('p133check',Path(__file__).with_name('verify-prediction.py'));prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
        from zipfile import ZipFile
        import pandas as pd,hashlib
        root=Path(__file__).resolve().parents[3];archive_path=root/'results/sdss-sky/sdss-replay.zip'
        assert hashlib.sha256(archive_path.read_bytes()).hexdigest()=='a098852dd385e22373918cd5448321e4e027b45cdd31d3b018281c8253068147'
        with ZipFile(archive_path) as archive:y=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen']).oxygen.loc[r.index].to_numpy()
        pp=[]
        for X in designs:
            predicted=np.full(len(y),np.nan);total=prior.stats(X,y,s)
            for b in np.unique(block):
                test=block==b;train=training_mask(block,plate,b);removed_stats=prior.stats(X[~train],y[~train],s[~train]);G=np.zeros((X.shape[1],X.shape[1]));h=np.zeros(X.shape[1]);means={}
                for key,(n,sx,sy,xx,xy) in total.items():
                    if key in removed_stats:
                        nn,ax,ay,axx,axy=removed_stats[key];n-=nn;sx=sx-ax;sy-=ay;xx=xx-axx;xy=xy-axy
                    if n==0:raise ValueError('unsupported training stratum')
                    G+=xx-np.outer(sx,sx)/n;h+=xy-sx*sy/n;means[key]=(sx/n,sy/n)
                norm=np.sqrt(np.diag(G));beta=np.linalg.solve(G/np.outer(norm,norm),h/norm)/norm
                for key in np.unique(s[test]):
                    k=test&(s==key);mx,my=means[int(key)];predicted[k]=my+(X[k]-mx)@beta
            assert np.isfinite(predicted).all();pp.append(predicted)
        errors=[y-p for p in pp];sq=np.array([e*e for e in errors]);gains=sq[0]-sq[1:];fold=np.array([[g[block==b].mean() for b in np.unique(block)] for g in gains]);role=np.where(ref,1,np.where(other,2,0))
        out.update(outcomes_accessed=True,model_order=['baseline','binary','roles'],rmse=np.sqrt(sq.mean(1)).tolist(),mae=[float(np.mean(abs(e))) for e in errors],mean_mse_gains=gains.mean(1).tolist(),relative_gains=(gains.mean(1)/sq[0].mean()).tolist(),equal_block_mean_gains=fold.mean(1).tolist(),positive_blocks=(fold>0).sum(1).tolist(),block_gain_ranges=np.column_stack((fold.min(1),fold.max(1))).tolist(),block_gain_medians=np.median(fold,axis=1).tolist(),role_counts=[int((role==j).sum()) for j in range(3)],role_total_squared_error_changes=[[float(g[role==j].sum()) for j in range(3)] for g in gains],diagnostic_pass=bool(gains[1].mean()>0 and (fold[1]>0).sum()>len(np.unique(block))/2))
        baseline=json.loads((Path(__file__).with_name('prediction-verification.json')).read_text());out['signed_role_gain_change_vs_P0133']=float(out['mean_mse_gains'][1]-baseline['mean_mse_gains'][1])
    payload=json.dumps(out,indent=2)+'\n'
    if a.output:a.output.write_text(payload)
    print(payload)
if __name__=='__main__':main()
