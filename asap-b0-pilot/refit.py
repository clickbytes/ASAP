"""Replay a real additional spectral fit. Its output can disagree with the scoring catalogue."""
import hashlib
import json
import numpy as np
import pandas as pd
from sklearn.tree import DecisionTreeRegressor

from analysis import ROOT, SEED, paired
from balmer import acquisition_probability
from calibration import get_pairs
from catalog import CACHE, load_sample
from fetch_gama import fetch
from replication import difference, features


def load_refits():
    s=load_sample()
    low,_=get_pairs(s)
    high,_=get_pairs(s,"gama_high.csv","gama_high.sql")
    ewfile=CACHE/"gama_ew.csv"
    if not ewfile.exists(): fetch(ewfile,"gama_ew.sql")
    low=low.merge(pd.read_csv(ewfile,dtype={"SPECID":"int64"}),on=["CATAID","SPECID"],validate="one_to_one")
    low=low.loc[s["x"][low.row,0]<.12]
    high=high.loc[s["x"][high.row,0]>=.12]
    f=pd.concat([low,high],ignore_index=True)
    f=f.loc[(f.HA_EW>0)&(f.HB_EW>0)].copy()
    cf=CACHE/"gama_complex.csv"
    if not cf.exists(): fetch(cf,"gama_complex.sql")
    complex_flux=pd.read_csv(cf,dtype={"SPECID":"int64"})
    valid=(complex_flux.HA_FITFAIL==0)&(complex_flux.HB_FITFAIL==0)
    for name in ("HA","HB","NIIR","OIIIR"):
        val=complex_flux[name+"_FLUX"]
        err=complex_flux[name+"_FLUX_ERR"]
        valid &= (err>0)&(val>=3*err)
    with np.errstate(divide="ignore",invalid="ignore"):
        o3n2=np.log10(complex_flux.OIIIR_FLUX/complex_flux.HB_FLUX)-np.log10(complex_flux.NIIR_FLUX/complex_flux.HA_FLUX)
    valid &= (o3n2>-1.1)&(o3n2<1.7)
    complex_flux["new_y"]=(8.533-.214*o3n2).where(valid)
    f=f.merge(complex_flux[["SPECID","CATAID","new_y"]],how="left",on=["CATAID","SPECID"],validate="one_to_one")
    return f, cf


def main():
    f,cf=load_refits()
    tr=f.RA.between(125,145)&(f.Z<.12)
    valid=f.new_y.notna()
    cheap=difference(f,2.5)
    cheap-=np.median(cheap[tr])
    residual=(f.new_y-f.A).to_numpy()
    offset=float(np.median(residual[tr&valid]))
    residual=np.where(valid,residual-offset,cheap)
    l0,l1=cheap**2,residual**2
    tree=DecisionTreeRegressor(max_depth=2,min_samples_leaf=25,random_state=SEED).fit(features(f)[tr],(l0-l1)[tr])
    out=dict(plan_sha256=hashlib.sha256((ROOT/"KOSZT-DOPASOWANIA.md").read_bytes()).hexdigest(),
             source_sha256=hashlib.sha256(cf.read_bytes()).hexdigest(),train=int(tr.sum()),train_valid=int((tr&valid).sum()),offset=offset)
    for name,m in [("low",f.Z<.12),("high",f.Z>=.12)]:
        for field,fieldmask in [("all",f.RA.between(165,195)|f.RA.between(205,230)),
                                ("G12",f.RA.between(165,195)),("G15",f.RA.between(205,230))]:
            use=m&fieldmask
            n=int(use.sum()//4)
            base=l0[use]
            change=(l1-l0)[use]
            learned=acquisition_probability(tree.predict(features(f)[use]),n)
            simple=acquisition_probability(-f.HB_EW[use].to_numpy(),n)
            v={k:base+change*w for k,w in dict(random=n/use.sum(),simple=simple,learned=learned).items()}
            within=valid[use].to_numpy()
            blocks=f.plate[use].to_numpy()
            result=dict(n=int(use.sum()),plates=len(set(blocks)), valid=int(within.sum()), budget=n,
                        all_valid_worse=float((change[within]>0).mean()), learned_vs_simple=paired(v["learned"],v["simple"],blocks))
            for k,loss in v.items():
                result[k+"_vs_no_purchase"]=paired(loss,base,blocks)
                result[k+"_vs_random"]=paired(loss,v["random"],blocks)
            result["rmse"]={k:float(np.sqrt(loss.mean())) for k,loss in {**v,"no_purchase":base}.items()}
            result["useful_learned"]=bool(all(result[k]["estimate"]>.01 and result[k]["ci95"][0]>0
                                               for k in ("learned_vs_no_purchase","learned_vs_simple")))
            out[name+"_"+field]=result
    (ROOT/"dopasowanie.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({k:v for k,v in out.items() if k.endswith("_all")},indent=1))


if __name__=="__main__":
    main()
