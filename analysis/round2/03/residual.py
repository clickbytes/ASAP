"""P-0129 wrapper; default synthetic only. --score requires coordinator release.

P-0128 sources and pins are read without modification. A return-frame hook
retains its exact in-memory roster; no identifiers or raw rows are exported.
"""
import argparse,csv,gzip,hashlib,io,json,runpy,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.stats import t
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def fit(rows,targets,adjusted,omit=None):
    keep=np.array([r['block']!=omit for r in rows])
    chosen=[r for r,k in zip(rows,keep) if k]
    y=np.asarray(targets)[keep].copy()
    if y.ndim==1:y=y[:,None]
    x=np.array([[r['label']]+(r['covariates'][:4] if adjusted else []) for r in chosen],dtype=float)
    strata={}
    for i,r in enumerate(chosen):strata.setdefault(r['stratum'],[]).append(i)
    for ix in strata.values():
        x[ix]-=x[ix].mean(axis=0);y[ix]-=y[ix].mean(axis=0)
    coef,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
    return {'rank':int(rank),'required_rank':x.shape[1],'coefficient':coef[0],
            'slopes':coef[1:],'resolved':bool(rank==x.shape[1])}

def synthetic():
    rows=[];ys=[];ratios=[]
    rng=np.random.default_rng(129)
    for s in range(3):
        for b in range(8):
            for label in (0,1):
                c=rng.normal(size=4);c[0]+=label
                rows.append(dict(stratum=(s,),block=b,label=label,covariates=c.tolist()))
                o=.4*label+.2*c[0]+s;n=.5*label+.1*c[1]+s
                ratios.append([o,n]);ys.append(8.533-.214*o+.214*n)
    raw=fit(rows,ys,False);adj=fit(rows,ys,True)
    terms=fit(rows,ratios,True)
    assert raw['resolved'] and adj['resolved']
    assert abs(adj['coefficient'][0]-.0214)<1e-12
    assert abs(-.214*terms['coefficient'][0]+.214*terms['coefficient'][1]-adj['coefficient'][0])<1e-12
    aliased=[dict(r,covariates=[r['label']]*4) for r in rows]
    assert not fit(aliased,ys,True)['resolved']
    assert abs(raw['coefficient'][0]-adj['coefficient'][0])>1e-4
    assert fit(rows,[-v for v in ys],True)['coefficient'][0]<0
    json.dumps({'resolved':raw['resolved'],'adjusted_positive_lower95':bool(np.float64(1)>0)})
    return {'suppression':True,'sign':True,'alias_rank_failure':True,'two_term_reconstruction':True}

def score(stage):
    pins=json.loads((HERE/'residual-pins.json').read_text())
    for name,digest in pins.items():
        assert hashlib.sha256((ROOT/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==digest,name
    original=runpy.run_path(str(HERE/'multiplicity.py'),run_name='p0129_original')
    captured={};code=original['run'].__code__
    def trace(frame,event,arg):
        if event=='return' and frame.f_code is code:captured.update(frame.f_locals)
    sys.setprofile(trace)
    try:baseline=original['run'](stage,True)
    finally:sys.setprofile(None)
    assert abs(baseline['primary_dex']-.0030262021066719664)<=1e-10
    rows=captured['retained'];assert len(rows)==79572 and len(captured['frozen'])==377 and len(captured['occupied'])==101
    all_flux=[]
    cols=('plate','mjd','fiberid','z','lgm_tot_p50','d4000','petror50_r','oiii_5007_flux','h_beta_flux','nii_6584_flux','h_alpha_flux')
    with ZipFile(ROOT/'results/sdss-sky/sdss-replay.zip') as archive:
        with gzip.GzipFile(fileobj=archive.open('galaktyki.csv.gz')) as f:
            reader=csv.reader(io.TextIOWrapper(f));header=next(reader);ix={k:header.index(k) for k in cols}
            for raw in reader:
                key=tuple(int(raw[ix[k]]) for k in cols[:3])
                if key not in captured['eligible']:continue
                cov=[float(raw[ix[k]]) for k in cols[3:7]]
                if not all(np.isfinite(cov)) or cov[3]<=0:continue
                expected=captured['rows'][len(all_flux)]['covariates']
                assert np.array_equal(expected,[cov[0],cov[1],cov[2],float(np.log2(cov[3])),cov[3]])
                all_flux.append([float(raw[ix[k]]) for k in cols[7:]])
    assert len(all_flux)==len(captured['rows'])
    # Original rows and this pass retain the identical source-file ordering.
    frozen=set(captured['frozen'])
    flux=np.array([v for r,v in zip(captured['rows'],all_flux) if r['stratum'] in frozen])
    y=np.array([r['y'] for r in rows])
    usable=bool(np.all(np.isfinite(flux)) and np.all(flux>0))
    ratio=np.column_stack((np.log10(flux[:,0]/flux[:,1]),np.log10(flux[:,2]/flux[:,3]))) if usable else None
    closure=float(np.max(np.abs(8.533-.214*ratio[:,0]+.214*ratio[:,1]-y))) if usable else None
    decomposition=usable and closure<=.0001
    targets=np.column_stack((y,ratio)) if decomposition else y[:,None]
    fits=[fit(rows,targets,a) for a in (False,True)]
    assert abs(fits[0]['coefficient'][0]-baseline['primary_dex'])<=1e-10
    balance=np.array([baseline['weighted_within_class_balance_multi_minus_single'][k] for k in ('z','log_mass','D4000','log2_radius_arcsec')])
    change=float(fits[0]['coefficient'][0]-fits[1]['coefficient'][0]) if fits[1]['resolved'] else None
    identity=float(fits[1]['slopes'][:,0]@balance) if fits[1]['resolved'] else None
    if fits[1]['resolved']:assert abs(change-identity)<=1e-9
    result={'protocol':'P-0129','outcomes_accessed':True,'rows':len(rows),'strata':377,'blocks':101,
        'tracer_order':['oxygen_proxy','log_OIII_Hbeta','log_NII_Halpha'] if decomposition else ['oxygen_proxy'],
        'positive_finite_fluxes':usable,'maximum_proxy_closure_dex':closure,'decomposition_supported':decomposition,
        'raw_minus_adjusted_dex':change,'slopes_times_original_balance_dex':identity,'designs':{}}
    replicas=[]
    for adjusted,current in zip((False,True),fits):
        entry={'within_stratum_rank':current['rank'],'required_within_stratum_rank':current['required_rank'],
               'full_design_rank_including_stratum_intercepts':377+current['rank'],'resolved':current['resolved']}
        if current['resolved']:
            repfits=[fit(rows,targets,adjusted,omit=b) for b in captured['occupied']]
            if not all(r['resolved'] for r in repfits):entry['deletion_rank_failure']=True;result['designs'][str(adjusted)]=entry;continue
            rep=np.array([r['coefficient'] for r in repfits]);replicas.append(rep)
            covariance=(len(rep)-1)/len(rep)*(rep-rep.mean(axis=0)).T@(rep-rep.mean(axis=0))
            critical=t.ppf(.975,len(rep)-1);se=np.sqrt(covariance[0,0]);beta=float(current['coefficient'][0])
            entry.update(proxy_coefficient_dex=beta,interval95_dex=[float(beta-critical*se),float(beta+critical*se)],
                         tracer_coefficients=current['coefficient'].tolist(),centered_covariate_slopes=current['slopes'].tolist(),
                         replicate_covariance=covariance.tolist(),replicate_range_dex=[float(rep[:,0].min()),float(rep[:,0].max())])
            if decomposition:
                terms=[float(-.214*current['coefficient'][1]),float(.214*current['coefficient'][2])]
                assert abs(sum(terms)-beta)<=.0001
                entry['line_contributions_dex']=terms
                transform=np.diag([1,-.214,.214]);entry['paired_line_term_covariance']=(transform@covariance@transform).tolist()
            result['designs'][str(adjusted)]=entry
        else:result['designs'][str(adjusted)]=entry
    if len(replicas)==2:
        delta=replicas[1][:,0]-replicas[0][:,0]
        se=float(np.sqrt((len(delta)-1)/len(delta)*np.sum((delta-delta.mean())**2)))
        result['adjusted_minus_raw_jackknife_se_dex']=se
        pair=np.column_stack((replicas[0][:,0],replicas[1][:,0]));centered=pair-pair.mean(axis=0)
        result['paired_raw_adjusted_proxy_covariance']=( (len(delta)-1)/len(delta)*centered.T@centered).tolist()
        point=-change;critical=float(t.ppf(.975,len(delta)-1))
        result['adjusted_minus_raw_interval95_dex']=[point-critical*se,point+critical*se]
        result['adjusted_positive_lower95']=bool(result['designs']['True']['interval95_dex'][0]>0)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path,nargs='?');p.add_argument('--score',action='store_true');a=p.parse_args()
    checks=synthetic()
    if a.score:
        if a.stage is None:p.error('stage required for released scoring')
        out=score(a.stage);out['synthetic_controls']=checks
    else:out={'protocol':'P-0129','outcomes_accessed':False,'synthetic_controls':checks}
    print(json.dumps(out,indent=2))
