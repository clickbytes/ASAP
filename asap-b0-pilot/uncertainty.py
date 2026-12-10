"""Vary both the calibration plates and the test plates when validating the constant shift."""
import json
import numpy as np
from analysis import ROOT,SEED
from calibration import get_pairs
from catalog import load_sample


def main():
    f,_=get_pairs(load_sample())
    f["delta"]=f.B-f.A
    train=f.loc[f.RA.between(125,145)]
    test=f.loc[f.RA.between(165,195)|f.RA.between(205,230)]
    t=[g.delta.to_numpy() for _,g in train.groupby("plate")]
    v=[g.delta.to_numpy() for _,g in test.groupby("plate")]
    rng=np.random.default_rng(SEED)
    values=[];offsets=[]
    for _ in range(2000):
        off=np.median(np.concatenate([t[i] for i in rng.integers(len(t),size=len(t))]))
        r=np.concatenate([v[i] for i in rng.integers(len(v),size=len(v))])
        values.append(1-np.sqrt(np.mean((r-off)**2)/np.mean(r*r)))
        offsets.append(off)
    out=dict(training_plates=len(t),test_plates=len(v),median_shift_ci95=np.quantile(offsets,[.025,.975]).tolist(),
             relative_rmse_reduction_ci95=np.quantile(values,[.025,.975]).tolist())
    (ROOT/"niepewnosc.json").write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(out)


if __name__=="__main__":main()
