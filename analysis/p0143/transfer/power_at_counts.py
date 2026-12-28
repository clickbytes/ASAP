"""Transfer power at the expected GAMA counts of I-0134; rewrites power_at_a2_counts.csv."""
import json, sys, numpy as np, pandas as pd
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
import estimator as E, power as P
from scipy.stats import t
J=json.loads((HERE/'expected_counts.json').read_text(encoding='utf8'))['samples']
def run(lam,true,infl,nmin,cov=E.MIN_COVERAGE,noise=0.05,R=20000,seed=2):
    rng=np.random.default_rng(seed)
    cn=rng.poisson(lam[:,0],(R,13)); cf=rng.poisson(lam[:,1],(R,13))
    S=(cn>=nmin)&(cf>=nmin); C=(S*E.WEIGHT).sum(1); ok=C>=cov
    W=S*E.WEIGHT/np.maximum(C,1e-9)[:,None]; v=P.sd**2+noise**2
    se=np.sqrt((W**2*(v[0]/np.maximum(cn,1)+v[1]/np.maximum(cf,1))).sum(1))
    D=rng.normal(true,np.maximum(infl*se,1e-9))
    seh=np.maximum(se,infl*se*np.sqrt(rng.chisquare(11,R)/11))
    U=np.sqrt((t.ppf(.975,11)*seh)**2+E.SYSTEMATIC**2)
    return ok.mean(), (np.median(infl*se[ok]) if ok.any() else np.nan), (ok&(D+U<0)).mean(), (ok&(D-U>-E.SESOI)).mean()
rows=[]
for name in ['a1_best_is_AAOmega','a2_any_AAOmega','b_AAOmega_or_SDSS','b_mainsurvey']:
    lam=np.array(J[name])
    for nmin in (2,3,5):
        for infl in (1.0,1.5):
            r={a:run(lam,a,infl,nmin) for a in (0,-0.02,-0.05)}
            rows.append(dict(sample=name,near=lam[:,0].sum().round(1),far=lam[:,1].sum().round(),nmin=nmin,infl=infl,P_cov=r[0][0],SE=r[0][1],
              sup_0=r[0][2],con_0=r[0][3],sup_02=r[-0.02][2],con_02=r[-0.02][3],sup_05=r[-0.05][2],con_05=r[-0.05][3]))
T=pd.DataFrame(rows).round(4); pd.set_option('display.width',250); print(T.to_string(index=False)); T.to_csv(HERE/'power_at_a2_counts.csv',index=False,lineterminator='\n')
