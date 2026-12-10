"""Diagnostics for the pilot: unequal action costs, interval score and temperature labels."""
import hashlib
import json
from io import StringIO
import numpy as np
import pandas as pd
import requests

from analysis import ROOT, actions, paired, quantile90, select
from catalog import BANDS, CACHE
from transfer import nearest


def weighted_allocation(gain,cost,budget):
    # Greedy gain per unit cost. At most one observation per galaxy.
    score=gain/cost
    order=np.argsort(-score.ravel(),kind="stable")
    choice=np.zeros(len(gain),int)
    left=budget
    for at in order:
        i,b=divmod(at,3)
        if choice[i]==0 and cost[b]<=left:
            choice[i]=b+1
            left-=cost[b]
            if left==0:break
    assert left==0 and np.where(choice>0,np.r_[0,cost][choice],0).sum()==budget
    return choice


def costs(p):
    x,y=p["x"],p["y"]
    val=(p["fold"]==2)&(x[:,0]<.12)
    test=(p["fold"]==3)&(x[:,0]<.12)
    results={}
    for prices in ((1,1,1),(2,1,1),(4,1,1),(1,1,2)):
        cost=np.array(prices)
        pred_val=p["pred"][val]
        lv=(pred_val-y[val,None])**2
        # A divisible total gives the same cost for each single-band allocation.
        unit=int(np.lcm.reduce(cost))
        vbudget=(val.sum()//4//unit)*unit
        nbudget=(test.sum()//4//unit)*unit
        band=1+int(np.argmin([np.mean(lv[:,0]+(lv[:,j+1]-lv[:,0])*(vbudget//cost[j])/val.sum()) for j in range(3)]))
        decisions=weighted_allocation(p["gain"][test],cost,nbudget)
        err=(p["pred"][test]-y[test,None])**2
        fixed_fraction=(nbudget//cost[band-1])/test.sum()
        expected=(1-fixed_fraction)*err[:,0]+fixed_fraction*err[:,band]
        results[str(prices)]=dict(cost_units=int(nbudget),selected=int((decisions!=0).sum()), fixed_band=BANDS[band-1],
            fixed_selected=int(nbudget//cost[band-1]),relative_mse=paired(select(err,decisions),expected,p["plate"][test]))
    return results


def interval_score(p):
    y,x,fold=p["y"],p["x"],p["fold"]
    results={}
    for k in ("base","adaptive"):
        records={}
        for name,f in (("val",2),("test",3)):
            m=(fold==f)&(x[:,0]<.12)
            g=p["gain"][m]
            a=actions(g.max(1),1+g.argmax(1),int(m.sum()//4)) if k=="adaptive" else np.zeros(m.sum(),int)
            records[name]=np.abs(select(p["pred"][m],a)-y[m])
        h=quantile90(records["val"])
        r=records["test"]
        results[k]=dict(halfwidth=h,score=float((2*h+20*np.maximum(0,r-h)).mean()))
    return results


def direct(p):
    file=CACHE/"izotov.tsv"
    if not file.exists():
        r=requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",params={"-source":"J/A+A/448/955/gal",
                    "-out.max":"unlimited","-out":"Name,RAJ2000,DEJ2000,12+logO/H,e_12+logO/H"},timeout=120)
        r.raise_for_status()
        file.write_bytes(r.content)
    lines=[line for line in file.read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")]
    f=pd.read_csv(StringIO("\n".join([lines[0],*lines[3:]])),sep="\t")
    n0=len(f)
    for k in ("RAJ2000","DEJ2000","12+logO/H"):f[k]=pd.to_numeric(f[k],errors="coerce")
    f=f.dropna(subset=["RAJ2000","DEJ2000","12+logO/H"]).copy()
    dist,j=nearest(f.RAJ2000,f.DEJ2000,p)
    f["separation"]=dist
    f["j"]=j
    m=f.loc[dist<=3].sort_values("separation").drop_duplicates("j").copy()
    j=m.j.to_numpy()
    m["r"]=p["y"][j]-m["12+logO/H"].to_numpy()
    selected=(p["fold"][j]==3)&(p["x"][j,0]<.12)
    def summary(a):
        return dict(n=len(a), median_difference=float(np.median(a)) if len(a) else None,
                    rms=float(np.sqrt(np.mean(a**2))) if len(a) else None)
    normalized="\n".join(lines)
    return dict(catalogued=n0,finite_coordinates_and_y=len(f),data_sha256=hashlib.sha256(normalized.encode()).hexdigest(),
                all_matched=summary(m.r),test_matched=summary(m.r[selected]),coverage_threshold=100)


if __name__=="__main__":
    with np.load(CACHE/"predictions.npz") as p:
        result=dict(costs=costs(p),interval_score=interval_score(p),direct_Te=direct(p))
    (ROOT/"kontrole.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(result,indent=1))
