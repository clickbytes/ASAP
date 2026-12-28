"""P-0134 plate-disjoint sensitivity; metadata checks precede any target access."""
import argparse,contextlib,hashlib,io,json,runpy,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2]
prior=runpy.run_path(str(HERE/'predict-role.py'),run_name='p0134_prior')
predict=prior['predict']

def split(blocks,plates,held):
    test=blocks==held
    train=(~test)&~np.isin(plates,np.unique(plates[test]))
    return train,test

def synthetic():
    train,test=split(np.array([0,1,1]),np.array([3,3,4]),0)
    assert train.tolist()==[False,False,True] and test.tolist()==[True,False,False]
    train,test=split(np.array([0,1,1]),np.array([3,4,4]),0)
    assert train.tolist()==[False,True,True]
    rng=np.random.default_rng(134);x=rng.normal(size=(30,4));s=np.repeat([0,1],15)
    try:predict(x[:15],np.zeros(15),s[:15],x[15:],s[15:])
    except ValueError:pass
    else:raise AssertionError('Lost stratum accepted')
    return {'crossing_plate_removed':True,'disjoint_plate_unchanged':True,'lost_stratum_rejected':True}

def run(stage,score=False):
    for filename in ('predict-role-pins.json','predict-plate-pins.json'):
        for name,digest in json.loads((HERE/filename).read_text()).items():
            assert hashlib.sha256((ROOT/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==digest,name
    sys.argv=['role-support.py',str(stage)]
    with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(HERE/'role-support.py'),run_name='__main__')
    r=m['r'];assert len(r)==79572 and r.stratum.nunique()==377 and r.block.nunique()==101
    s=r.stratum.to_numpy();blocks=r.block.to_numpy();groups=r.group.to_numpy();plates=r.plate.to_numpy();roles=r.role.to_numpy()
    assert r.index.is_unique and r.groupby('group').block.nunique().max()==1
    cov=r[['z','lgm_tot_p50','d4000','log2radius']].to_numpy()
    designs={'baseline':cov,'binary':np.column_stack((cov,r.label)),
             'role':np.column_stack((cov,roles=='reference',roles=='other'))}
    zero=np.zeros(len(r));removed=[];failures=[];coverage=np.zeros(len(r),dtype=int)
    for b in np.unique(blocks):
        train,test=split(blocks,plates,b)
        assert not(set(groups[train])&set(groups[test])) and not(set(plates[train])&set(plates[test]))
        assert not(set(r.index[train])&set(r.index[test]))
        removed.append(int((~test).sum()-train.sum()))
        try:
            for x in designs.values():predict(x[train],zero[train],s[train],x[test],s[test])
        except ValueError as exc:
            failures.append({'block':int(b),'reason':str(exc),'training_rows':int(train.sum()),'test_rows':int(test.sum())})
            continue
        coverage[test]+=1
    complete=bool(np.all(coverage==1) and not failures)
    out={'protocol':'P-0134','outcomes_accessed':False,'synthetic_controls':synthetic(),'rows':len(r),'folds':101,
        'extra_training_rows_removed_range':[min(removed),max(removed)],'extra_training_rows_removed_per_fold':removed,
        'rows_supported_once':int((coverage==1).sum()),'complete_prediction_support':complete,'failed_blocks':failures,
        'zero_shared_group_row_plate_ids_every_fold':True}
    if not score or not complete:return out
    # Fail-closed metadata gate above precedes the only outcome reader.
    with ZipFile(ROOT/'results/sdss-sky/sdss-replay.zip') as archive:
        y=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen']).oxygen.loc[r.index].to_numpy()
    assert np.isfinite(y).all()
    predictions={name:np.full(len(r),np.nan) for name in designs};folds=[];seen=np.zeros(len(r),int)
    for b in np.unique(blocks):
        train,test=split(blocks,plates,b)
        for name,x in designs.items():predictions[name][test]=predict(x[train],y[train],s[train],x[test],s[test])
        seen[test]+=1
        errors={name:(y[test]-v[test])**2 for name,v in predictions.items()}
        folds.append({name:float(np.mean(errors['baseline']-errors[name])) for name in ('binary','role')})
    assert np.all(seen==1)
    error={name:y-pred for name,pred in predictions.items()};mse={name:float(np.mean(e**2)) for name,e in error.items()}
    out.update(outcomes_accessed=True,rows_predicted_once=int((seen==1).sum()),models={name:{'RMSE_dex':float(np.sqrt(mse[name])),
               'MAE_dex':float(np.mean(np.abs(e)))} for name,e in error.items()},gains={})
    previous=json.loads((HERE/'predict-role-result.json').read_text())
    for name in ('binary','role'):
        delta=error['baseline']**2-error[name]**2;fg=np.array([v[name] for v in folds])
        gain=float(delta.mean())
        out['gains'][name]={'baseline_minus_alternative_MSE_dex2':gain,'relative_MSE_gain':gain/mse['baseline'] if mse['baseline'] else None,
            'equal_block_mean_gain_dex2':float(fg.mean()),'block_gain_range_dex2':[float(fg.min()),float(fg.max())],
            'block_gain_median_dex2':float(np.median(fg)),'blocks_improved':int((fg>0).sum()),
            'change_in_pooled_gain_vs_P0133_dex2':gain-previous['gains'][name]['baseline_minus_alternative_MSE_dex2'],
            'paired_squared_error_change_by_role':{role:{'rows':int((roles==role).sum()),
                'sum_baseline_minus_alternative_squared_error_dex2':float(delta[roles==role].sum())} for role in np.unique(roles)}}
    out['binary_minus_role_MSE_dex2']=mse['binary']-mse['role']
    out['primary_diagnostic_positive']=bool(out['gains']['role']['baseline_minus_alternative_MSE_dex2']>0 and out['gains']['role']['blocks_improved']>101/2)
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);p.add_argument('--score',action='store_true');a=p.parse_args()
    print(json.dumps(run(a.stage,a.score),indent=2))
