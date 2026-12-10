"""Evaluate the frozen reprocessing decisions on higher-redshift, unseen spectral comparisons."""
import hashlib
import json
import numpy as np
import pandas as pd
from sklearn.tree import DecisionTreeRegressor

from analysis import ROOT, SEED, paired
from balmer import acquisition_probability, correction
from calibration import get_pairs
from catalog import CACHE, load_sample
from fetch_gama import fetch


def features(f):
    return f[["B","HA_EW","HB_EW","Z"]].to_numpy()


def difference(f,c):
    return (f.B-f.A).to_numpy()+correction(f.HA_EW.to_numpy(),f.HB_EW.to_numpy(),c)


def evaluate(f,c,offset,tree):
    residual=difference(f,c)-offset
    loss=residual**2
    n=len(loss)//4
    random=loss*(1-n/len(loss))
    simple=loss*(1-acquisition_probability(-f.HB_EW.to_numpy(),n))
    learned=loss*(1-acquisition_probability(tree.predict(features(f)),n))
    return dict(n=len(f), plates=f.plate.nunique(),actions=n,
        rmse={k:float(np.sqrt(v.mean())) for k,v in dict(no_action=loss,random=random,simple=simple,learned=learned).items()},
        simple_vs_random=paired(simple,random,f.plate), tree_vs_random=paired(learned,random,f.plate),
        tree_vs_simple=paired(learned,simple,f.plate))


def main():
    s=load_sample()
    low,_=get_pairs(s)
    ewfile=CACHE/"gama_ew.csv"
    if not ewfile.exists():
        fetch(ewfile,"gama_ew.sql")
    low=low.merge(pd.read_csv(ewfile,dtype={"SPECID":"int64"}),on=["CATAID","SPECID"],validate="one_to_one")
    high,flow=get_pairs(s,"gama_high.csv","gama_high.sql")
    high=high.loc[(s["x"][high.row,0]>=.12)&(s["x"][high.row,0]<.22)]
    low=low.loc[(low.HA_EW>0)&(low.HB_EW>0)&(s["x"][low.row,0]<.12)]
    high=high.loc[(high.HA_EW>0)&(high.HB_EW>0)]
    train=low.loc[low.RA.between(125,145)]
    lowtest=low.loc[low.RA.between(165,195)|low.RA.between(205,230)]
    high12=high.loc[high.RA.between(165,195)]
    high15=high.loc[high.RA.between(205,230)]
    hightest=pd.concat([high12,high15])
    assert not(set(train.plate)&set(hightest.plate))
    assert not(set(low.CATAID)&set(high.CATAID))
    out=dict(plan_sha256=hashlib.sha256((ROOT/"REPLIKACJA.md").read_bytes()).hexdigest(),
             source_sha256=hashlib.sha256((CACHE/"gama_high.csv").read_bytes()).hexdigest(),
             flow=flow,train_n=len(train),variants={})
    for c in (0.,2.5):
        d=difference(train,c)
        offset=float(np.median(d))
        tree=DecisionTreeRegressor(max_depth=2,min_samples_leaf=25,random_state=SEED).fit(features(train),(d-offset)**2)
        v={"offset":offset}
        for name,f in [("low",lowtest),("G12_high",high12),("G15_high",high15),("high",hightest)]:
            if len(f)>3:v[name]=evaluate(f,c,offset,tree)
        row=v["high"]
        adequate=row["n"]>=100 and row["plates"]>=20
        v["simple_threshold_passed"]=bool(adequate and row["simple_vs_random"]["estimate"]>.05 and row["simple_vs_random"]["ci95"][0]>0)
        v["learned_threshold_passed"]=bool(adequate and row["tree_vs_random"]["estimate"]>.05 and row["tree_vs_random"]["ci95"][0]>0
                                          and row["tree_vs_simple"]["estimate"]>.01 and row["tree_vs_simple"]["ci95"][0]>0)
        out["variants"][str(c)]=v
    (ROOT/"replikacja.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({k:v["high"] for k,v in out["variants"].items()},indent=1))


if __name__=="__main__":
    main()
