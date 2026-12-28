import io, sys, zipfile
from pathlib import Path
import numpy as np, pandas as pd
sys.dont_write_bytecode=True
import estimator as E
from scipy.stats import t
HERE=Path(__file__).resolve().parent
with zipfile.ZipFile(HERE.parents[2]/'results/sdss-sky/sdss-replay.zip') as z:
    d=pd.read_csv(io.BytesIO(z.read('galaktyki.csv.gz')),compression='gzip')
d['k']=list(zip(np.floor(4*d.lgm_tot_p50).astype(int),np.floor(10*d.d4000).astype(int)))
sd=np.zeros((2,13)); nref=np.zeros((2,13))
for j,(a,b) in enumerate([(1,E.REF),(4,E.REF)]):
    x=d[d['shell']==a]; g=x.groupby('k').oxygen.agg(['std','size'])
    s_,n_=g['std'].to_dict(),g['size'].to_dict(); sd[j]=[s_[k] for k in E.CLASSES]; nref[j]=[n_[k] for k in E.CLASSES]
frac=nref/nref.sum(1,keepdims=True)
def power(Nn,Nf,true,infl,noise=0.05,nmin=E.N_MIN,cov=E.MIN_COVERAGE,R=4000,blocks=12,seed=1):
    rng=np.random.default_rng(seed)
    cn=rng.multinomial(Nn,frac[0],R); cf=rng.multinomial(Nf,frac[1],R)
    S=(cn>=nmin)&(cf>=nmin); C=(S*E.WEIGHT).sum(1); ok=C>=cov
    W=S*E.WEIGHT/np.maximum(C,1e-9)[:,None]
    v=sd**2+noise**2
    se=np.sqrt((W**2*(v[0]/np.maximum(cn,1)+v[1]/np.maximum(cf,1))).sum(1))
    D=rng.normal(true,np.maximum(infl*se,1e-9))
    seh=np.maximum(se,infl*se*np.sqrt(rng.chisquare(blocks-1,R)/(blocks-1)))
    U=np.sqrt((t.ppf(.975,blocks-1)*seh)**2+E.SYSTEMATIC**2)
    sup=ok&(D+U<0); con=ok&(D-U>-E.SESOI)
    return dict(p_cov=ok.mean(),cov=C.mean(),se=np.median((infl*se)[ok]) if ok.any() else np.nan,sup=sup.mean(),con=con.mean())
def table(Ns,Nf=None,infls=(1.0,1.5)):
    rows=[]
    for N in Ns:
        for m in infls:
            r={a:power(N,Nf or max(1000,3*N),a,m) for a in (0,-0.02,-0.05)}
            rows.append(dict(N_near=N,infl=m,P_cov=r[0]['p_cov'],SE=r[0]['se'],
                sup_0=r[0]['sup'],con_0=r[0]['con'],sup_02=r[-0.02]['sup'],con_02=r[-0.02]['con'],
                sup_05=r[-0.05]['sup'],con_05=r[-0.05]['con']))
    return pd.DataFrame(rows).round(4)
if __name__=='__main__':
    pd.set_option('display.width',200)
    for nmin,cov in [(10,.7),(5,.6)]:
        print('nmin',nmin,'cov',cov)
        for N in (50,100,150,200,300,500,1000):
            r=power(N,max(1000,3*N),-0.05,1.0,nmin=nmin,cov=cov)
            print(N,{k:round(float(v),4) for k,v in r.items()})
    T=table([50,100,150,200,300,500,1000,3000]); print(T.to_string(index=False)); T.to_csv(HERE/'power_table.csv',index=False,lineterminator='\n')
