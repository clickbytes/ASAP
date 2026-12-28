"""P-0128 implementation. Default reads covariates only; --score is explicit.

Do not invoke --score before implementation commit and coordinator release.
"""
import argparse,contextlib,csv,gzip,hashlib,io,json,runpy,sys
from collections import Counter,defaultdict
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def estimate(rows,strata,weights,omit=None):
    values=[]
    partition=defaultdict(list)
    for r in rows:
        if r['block']!=omit:partition[r['stratum']].append(r)
    for key in strata:
        r=partition[key]
        y=[[x['y'] for x in r if x['label']==label] for label in (0,1)]
        if not all(y):raise ValueError('Deletion emptied a frozen stratum/label')
        values.append(np.mean(y[1])-np.mean(y[0]))
    return float(np.dot(values,weights))

def synthetic():
    rows=[dict(stratum=(1,),block=b,label=label,y=2*label+b/10)
          for b in range(4) for label in (0,1) for _ in range(2)]
    assert abs(estimate(rows,[(1,)],[1])-2)<1e-12
    assert abs(estimate(rows,[(1,)],[1],omit=0)-2)<1e-12
    null=[dict(r,y=r['y']-2*r['label']) for r in rows]
    assert abs(estimate(null,[(1,)],[1]))<1e-12
    grouped=[dict(r,block=0) for r in rows]
    try:estimate(grouped,[(1,)],[1],omit=0)
    except ValueError:pass
    else:raise AssertionError('Empty group deletion was accepted')
    assert not supported(999,1000,20,{1:(100,100),2:(100,100),3:(100,100)})
    assert supported(1000,1000,20,{1:(100,100),2:(100,100),3:(100,100)})
    example=[dict(group=1,cell=7),dict(group=1,cell=2),dict(group=2,cell=4)]
    blocks=assign_blocks(example)
    assert blocks=={1:2,2:4}
    assert abs(jackknife_se(np.array([1.,2.,3.]))-np.sqrt(4/3))<1e-12
    return {'signed':True,'group_deletion':True,'null':True,'unsupported':True}

def supported(n0,n1,blocks,shells):
    return n0>=1000 and n1>=1000 and blocks>=20 and sum(min(v)>=100 for v in shells.values())>=3

def assign_blocks(rows):
    blocks={}
    for r in rows:blocks[r['group']]=min(blocks.get(r['group'],r['cell']),r['cell'])
    return blocks

def jackknife_se(replicates):
    return float(np.sqrt((len(replicates)-1)/len(replicates)*np.sum((replicates-replicates.mean())**2)))

def run(stage,score=False):
    # All source pins are LF-normalized; native downloaded-byte pins are checked by ledger.
    pins=json.loads((HERE/'multiplicity-pins.json').read_text())
    for name,digest in pins.items():
        content=(ROOT/name).read_bytes().replace(b'\r\n',b'\n')
        assert hashlib.sha256(content).hexdigest()==digest,f'Source changed: {name}'
    native_registry=json.loads((HERE/'metadata-audit.json').read_text())
    assert hashlib.sha256((ROOT/'results/sdss-sky/sdss-replay.zip').read_bytes()).hexdigest()==native_registry['b0']['archive_sha256']
    sys.argv=['eligibility-ledger.py',str(stage)]
    with contextlib.redirect_stdout(io.StringIO()):
        ledger=runpy.run_path(str(HERE/'eligibility-ledger.py'),run_name='__main__')
    expected0=[34628,32570,13084,4156];expected1=[6231,5566,1866,416]
    for i in range(4):
        counts=ledger['out'][str(i+1)]
        assert counts['clean_singleton_label_rows']==expected0[i]
        assert counts['clean_multirow_label_rows']==expected1[i]
    d=ledger['data']; idx=d['indices']; original=ledger['keep']
    clean=np.array([ledger['support'][int(ledger['group'][j])]['corrected']==0 and
                    ledger['support'][int(ledger['group'][j])]['missing_key']==0 for j in idx])
    eligible={tuple(int(d['selected'][k][j]) for k in ('PLATE','MJD','FIBERID')):j
              for j in idx[original&clean]}
    cols=['plate','mjd','fiberid','shell','cell','z','lgm_tot_p50','d4000','petror50_r']
    if score:cols.append('oxygen')
    rows=[];excluded=Counter()
    with ZipFile(ROOT/'results/sdss-sky/sdss-replay.zip') as archive:
        with gzip.GzipFile(fileobj=archive.open('galaktyki.csv.gz')) as stream:
            reader=csv.reader(io.TextIOWrapper(stream));header=next(reader)
            positions={k:header.index(k) for k in cols}
            for raw in reader:
                key=tuple(int(raw[positions[k]]) for k in ('plate','mjd','fiberid'))
                if key not in eligible:continue
                j=eligible[key]; z,mass,dd,r=(float(raw[positions[k]]) for k in ('z','lgm_tot_p50','d4000','petror50_r'))
                if not all(np.isfinite([z,mass,dd,r])) or r<=0:
                    excluded['invalid_covariates']+=1;continue
                shell=int(raw[positions['shell']]);group=int(ledger['group'][j]);label=int(ledger['rich'][group]>=2)
                rows.append(dict(group=group,label=label,cell=int(raw[positions['cell']]),shell=shell,
                    covariates=[z,mass,dd,float(np.log2(r)),r],
                    stratum=(shell,int(np.floor(z/.02)),int(np.floor(4*mass)),int(np.floor(10*dd)),int(np.floor(2*np.log2(r)))),
                    **({'y':float(raw[positions['oxygen']])} if score else {})))
    blocks=assign_blocks(rows)
    cells=defaultdict(list)
    for r in rows:r['block']=blocks[r['group']];cells[r['stratum']].append(r)
    frozen=[];weights=[]
    for key,members in sorted(cells.items()):
        labels=[[r for r in members if r['label']==label] for label in (0,1)]
        if min(map(len,labels))>=10 and min(len({r['block'] for r in x}) for x in labels)>=3:
            frozen.append(key);n0,n1=map(len,labels);weights.append(n0*n1/(n0+n1))
    weights=np.array(weights);weights=weights/weights.sum() if len(weights) else weights
    frozen_set=set(frozen)
    retained=[r for r in rows if r['stratum'] in frozen_set]
    counts=Counter(r['label'] for r in retained);occupied=sorted({r['block'] for r in retained})
    shells={s:tuple(sum(r['shell']==s and r['label']==l for r in retained) for l in (0,1)) for s in range(1,5)}
    ok=supported(counts[0],counts[1],len(occupied),shells)
    excluded['outside_clean_roster']=143414-len(eligible)
    excluded['unsupported_stratum_rows']=len(rows)-len(retained)
    supported_shells=[s for s,v in shells.items() if min(v)>=100]
    report={'protocol':'P-0128','outcomes_accessed':score,'synthetic_controls':synthetic(),
        'clean_roster_rows':len(eligible),'finite_covariate_rows':len(rows),'excluded':dict(excluded),
        'retained_strata':len(frozen),'retained_single_rows':counts[0],'retained_multi_rows':counts[1],
        'occupied_blocks':len(occupied),'shell_single_multi_counts':shells,
        'supported_shells':supported_shells,'supported':ok}
    if score and ok:
        primary=estimate(retained,frozen,weights)
        reps=np.array([estimate(retained,frozen,weights,omit=b) for b in occupied])
        se=jackknife_se(reps)
        critical=float(t.ppf(.975,len(reps)-1))
        shell_estimates={str(s):estimate(retained,[k for k in frozen if k[0]==s],
            weights[[k[0]==s for k in frozen]]/weights[[k[0]==s for k in frozen]].sum())
            for s in range(1,5) if any(k[0]==s for k in frozen)}
        contrast=lambda rs:float(np.mean([r['y'] for r in rs if r['label']==1])-np.mean([r['y'] for r in rs if r['label']==0]))
        report.update(primary_dex=primary,jackknife_se_dex=se,interval95_dex=[primary-critical*se,primary+critical*se],
            replicate_range_dex=[float(reps.min()),float(reps.max())],replicate_count=len(reps),
            shell_estimates_dex=shell_estimates,raw_dex=contrast(rows),common_support_unweighted_dex=contrast(retained),
            prediction_pass=bool(primary>=.005 and primary-critical*se>0 and
                sum(shell_estimates[str(s)]>0 for s in supported_shells)>=3))
    if ok:
        balance=[]
        class_balance=[]
        for key in frozen:
            members=cells[key]
            means=[np.mean([r['covariates'] for r in members if r['label']==l],axis=0) for l in (0,1)]
            balance.append(means[1]-means[0])
            class_balance.append({'stratum':key,'multi_minus_single_covariates':(means[1]-means[0]).tolist()})
        report['weighted_within_class_balance_multi_minus_single']=dict(zip(
            ('z','log_mass','D4000','log2_radius_arcsec','radius_arcsec'),np.asarray(weights@np.array(balance)).tolist()))
        report['within_class_balance_order']=['z','log_mass','D4000','log2_radius_arcsec','radius_arcsec']
        report['within_class_balance']=class_balance
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);p.add_argument('--score',action='store_true')
    a=p.parse_args();print(json.dumps(run(a.stage,a.score),indent=2))
