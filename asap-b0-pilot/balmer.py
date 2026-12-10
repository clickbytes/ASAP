"""Published Balmer corrections and cost-matched reprocessing of archival spectra."""
import hashlib
import json
import numpy as np
import pandas as pd
from sklearn.tree import DecisionTreeRegressor

from analysis import ROOT, SEED, paired
from calibration import get_pairs
from catalog import CACHE, load_sample
from fetch_gama import fetch
from transfer import get_gama


def correction(ha,hb,c):
    return .214*np.log10((1+c/hb)/(1+c/ha))


def rmse_comparison(err, baseline, plates):
    rel=paired(err**2,baseline**2,plates)
    return dict(n=len(err), bias=float(err.mean()), rms=float(np.sqrt(np.mean(err**2))),
                relative_rmse_reduction={k:(1-np.sqrt(1-np.asarray(v))).tolist() for k,v in rel.items()})


def acquisition_probability(scores,n):
    # Marginal purchase probabilities for exact-budget allocation with uniformly broken ties.
    cut=np.sort(scores)[-n]
    prob=(scores>cut).astype(float)
    tie=scores==cut
    prob[tie]=(n-prob.sum())/tie.sum()
    assert abs(prob.sum()-n)<1e-8
    return prob


def main():
    s=load_sample()
    f,_=get_pairs(s)
    file=CACHE/"gama_ew.csv"
    if not file.exists():
        fetch(file,"gama_ew.sql")
    ew=pd.read_csv(file,dtype={"SPECID":"int64"})
    f=f.merge(ew,on=["CATAID","SPECID"],validate="one_to_one")
    initial=len(f)
    f=f.loc[(f.HA_EW>0)&(f.HB_EW>0)&np.isfinite(f.HA_EW+f.HB_EW)].copy()
    tr=f.RA.between(125,145)
    va=f.RA.between(165,195)|f.RA.between(205,230)
    result=dict(plan_sha256=hashlib.sha256((ROOT/"BALMER.md").read_bytes()).hexdigest(),
                source_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                n_before=initial, n_after=len(f), train=int(tr.sum()), test=int(va.sum()), balmer={})
    r=(f.B-f.A).to_numpy()
    offset=float(np.median(r[tr]))
    blocks=f.plate[va].to_numpy()
    for c in (0.,.7,2.5):
        e=r+correction(f.HA_EW.to_numpy(),f.HB_EW.to_numpy(),c)
        result["balmer"][str(c)]=rmse_comparison(e[va],r[va],blocks)
    result["median_offset"]=rmse_comparison((r-offset)[va],r[va],blocks)

    features=f[["B","HA_EW","HB_EW","Z"]].to_numpy()
    loss=(r-offset)**2
    tree=DecisionTreeRegressor(max_depth=2,min_samples_leaf=25,random_state=SEED).fit(features[tr],loss[tr])
    test_loss=loss[va]
    n=len(test_loss)//4
    tree_prob=acquisition_probability(tree.predict(features[va]),n)
    simple_prob=acquisition_probability(-f.HB_EW[va].to_numpy(),n)
    rand_loss=test_loss*(1-n/len(test_loss))
    tree_loss=test_loss*(1-tree_prob)
    simple_loss=test_loss*(1-simple_prob)
    result["policy"]=dict(budget=n, baseline_offset=offset, tree_vs_random=paired(tree_loss,rand_loss,blocks),
        tree_vs_simple=paired(tree_loss,simple_loss,blocks),simple_vs_random=paired(simple_loss,rand_loss,blocks),
        rmse={k:float(np.sqrt(v.mean())) for k,v in dict(random=rand_loss,tree=tree_loss,simple=simple_loss,
                                                          no_action=test_loss).items()})
    result["balmer_threshold_passed"]=bool(result["balmer"]["2.5"]["relative_rmse_reduction"]["estimate"]>.1
                             and result["balmer"]["2.5"]["relative_rmse_reduction"]["ci95"][0]>0)
    result["tree_threshold_passed"]=all(result["policy"][k]["estimate"]>.01 and result["policy"][k]["ci95"][0]>0
                                        for k in ("tree_vs_random","tree_vs_simple"))
    _,_,_,_,overlap=get_gama(s)
    t=f.merge(overlap[["CATAID","sdss_row","Z","y","HA_EW","HB_EW"]],on="CATAID",suffixes=("","_C"))
    t=t.loc[(t.row==t.sdss_row)&(np.abs(t.Z_C-s["x"][t.row,0])<.001)&(t.HA_EW_C>0)&(t.HB_EW_C>0)]
    raw=t.y-t.A
    result["AAOmega_vs_A"]={}
    for c in (0.,.7,2.5):
        corrected=raw+correction(t.HA_EW_C,t.HB_EW_C,c)
        result["AAOmega_vs_A"][str(c)]=rmse_comparison(corrected.to_numpy(),raw.to_numpy(),t.plate)
    (ROOT/"balmer.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(result,indent=1))


if __name__=="__main__":
    main()
