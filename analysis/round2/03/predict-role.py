"""P-0133: metadata/synthetic default; --score requires explicit release."""
import argparse,contextlib,hashlib,io,json,runpy,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2]

def predict(x,y,stratum,xt,st):
    keys,inv=np.unique(stratum,return_inverse=True);counts=np.bincount(inv)
    at=np.searchsorted(keys,st)
    if np.any(at>=len(keys)) or not np.array_equal(keys[np.minimum(at,len(keys)-1)],st):
        raise ValueError('Unseen test stratum')
    mx=np.column_stack([np.bincount(inv,weights=x[:,j])/counts for j in range(x.shape[1])])
    my=np.bincount(inv,weights=y)/counts
    centered=x-mx[inv];scale=np.linalg.norm(centered,axis=0)
    if np.any(scale==0) or np.linalg.matrix_rank(centered/scale,tol=1e-10)!=x.shape[1]:
        raise ValueError('Training slope rank failure')
    coef=np.linalg.lstsq(centered/scale,y-my[inv],rcond=1e-10)[0]/scale
    return my[at]+(xt-mx[at])@coef

def synthetic():
    rng=np.random.default_rng(133);n=360;s=np.tile(np.arange(3),120);role=np.tile(np.arange(3),120)
    # Avoid alias of role with stratum.
    role=rng.integers(0,3,n);cov=rng.normal(size=(n,4));x=np.column_stack((cov,role==1,role==2))
    train=np.arange(n)<270;test=~train;y=2*s+.2*(role==1)-.2*(role==2)
    base=predict(cov[train],y[train],s[train],cov[test],s[test])
    full=predict(x[train],y[train],s[train],x[test],s[test])
    assert np.mean((y[test]-full)**2)<1e-20 and np.mean((y[test]-base)**2)>1e-4
    zero=predict(x[train],np.zeros(train.sum()),s[train],x[test],s[test]);assert np.max(np.abs(zero))==0
    mutated=y.copy();mutated[test]+=100
    assert np.any(mutated[test]!=y[test]) and np.array_equal(mutated[train],y[train])
    assert np.array_equal(full,predict(x[train],mutated[train],s[train],x[test],s[test]))
    try:predict(x[train],y[train],s[train],x[test],s[test]+100)
    except ValueError:pass
    else:raise AssertionError('Unseen stratum accepted')
    return {'known_role_advantage':True,'exact_null':True,'unseen_stratum_rejected':True,'held_target_invariance':True}

def run(stage,score=False):
    pins=json.loads((HERE/'predict-role-pins.json').read_text())
    for name,digest in pins.items():assert hashlib.sha256((ROOT/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==digest,name
    sys.argv=['role-support.py',str(stage)]
    with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(HERE/'role-support.py'),run_name='__main__')
    r=m['r'];assert len(r)==79572 and r.stratum.nunique()==377 and r.block.nunique()==101
    s=r.stratum.to_numpy();blocks=r.block.to_numpy();groups=r.group.to_numpy();plate=r.plate.to_numpy();roles=r.role.to_numpy()
    assert r.groupby('group').block.nunique().max()==1
    cov=r[['z','lgm_tot_p50','d4000','log2radius']].to_numpy()
    designs={'baseline':cov,'binary':np.column_stack((cov,r.label)),
             'role':np.column_stack((cov,roles=='reference',roles=='other'))}
    if score:
        with ZipFile(ROOT/'results/sdss-sky/sdss-replay.zip') as archive:
            y=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen']).oxygen.loc[r.index].to_numpy()
        assert np.isfinite(y).all()
    else:y=np.zeros(len(r))
    predictions={name:np.full(len(r),np.nan) for name in designs};coverage=np.zeros(len(r),dtype=int)
    overlap=[];folds=[];failures=[]
    for block in np.unique(blocks):
        test=blocks==block;train=~test
        assert not(set(groups[test])&set(groups[train]))
        overlap.append(len(set(plate[test])&set(plate[train])))
        try:
            for name,x in designs.items():predictions[name][test]=predict(x[train],y[train],s[train],x[test],s[test])
        except ValueError as exc:
            failures.append({'block':int(block),'reason':str(exc)});continue
        coverage[test]+=1
        if score:
            errors={name:(y[test]-v[test])**2 for name,v in predictions.items()}
            folds.append({name:float(np.mean(errors['baseline']-errors[name])) for name in ('binary','role')})
    complete=bool(np.all(coverage==1) and not failures)
    out={'protocol':'P-0133','outcomes_accessed':score,'synthetic_controls':synthetic(),'rows':len(r),
         'folds':101,'complete_prediction_coverage':complete,'rows_predicted_once':int((coverage==1).sum()),
         'model_slope_counts':{name:x.shape[1] for name,x in designs.items()},
         'unsupported_folds':failures,'shared_plate_counts_per_fold':overlap,
         'shared_plate_count_range':[min(overlap),max(overlap)],'groups_disjoint_in_every_fold':True}
    if score and complete:
        error={name:(y-pred) for name,pred in predictions.items()}
        mse={name:float(np.mean(e**2)) for name,e in error.items()}
        out['models']={name:{'RMSE_dex':float(np.sqrt(mse[name])),'MAE_dex':float(np.mean(np.abs(e)))} for name,e in error.items()}
        out['gains']={}
        for name in ('binary','role'):
            delta=error['baseline']**2-error[name]**2;foldgain=np.array([v[name] for v in folds])
            out['gains'][name]={'baseline_minus_alternative_MSE_dex2':float(delta.mean()),
                'relative_MSE_gain':float(delta.mean()/mse['baseline']) if mse['baseline'] else None,
                'equal_block_mean_gain_dex2':float(foldgain.mean()),'block_gain_range_dex2':[float(foldgain.min()),float(foldgain.max())],
                'block_gain_median_dex2':float(np.median(foldgain)),'blocks_improved':int((foldgain>0).sum()),
                'paired_squared_error_change_by_role':{role:{'rows':int((roles==role).sum()),
                    'sum_baseline_minus_alternative_squared_error_dex2':float(delta[roles==role].sum())} for role in np.unique(roles)}}
        out['binary_minus_role_MSE_dex2']=mse['binary']-mse['role']
        out['primary_diagnostic_positive']=bool(out['gains']['role']['baseline_minus_alternative_MSE_dex2']>0 and out['gains']['role']['blocks_improved']>101/2)
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);p.add_argument('--score',action='store_true');a=p.parse_args()
    print(json.dumps(run(a.stage,a.score),indent=2))
