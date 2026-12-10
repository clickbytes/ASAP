"""Use a different AAOmega season of the same galaxy as an independent reading."""
import hashlib
import json
import numpy as np
import pandas as pd
from analysis import ROOT, paired
from balmer import correction, acquisition_probability
from refit import load_refits
from replication import difference
from fetch_gama import fetch
from catalog import CACHE


def main():
    old,_=load_refits()
    tr=old.RA.between(125,145)&(old.Z<.12)
    sb=float(np.median(difference(old,2.5)[tr]))
    sc=float(np.nanmedian((old.new_y-old.A)[tr]))
    file=CACHE/"gama_repeat.csv"
    if not file.exists():fetch(file,"gama_repeat.sql")
    f=pd.read_csv(file).sort_values(["CATAID","SPECID"])
    raw=len(f)
    f=f.loc[~f.CATAID.isin(old.CATAID)&(f.HA_EW>0)&(f.HB_EW>0)].copy()
    f["season"]=f.SPECID.str.extract(r"^G(?:12|15)_Y(\d+)_",expand=False)
    n2=np.log10(f.NIIR_FLUX/f.HA_FLUX)
    o3=np.log10(f.OIIIR_FLUX/f.HB_FLUX)
    good=(n2<.05)&(o3<.61/(n2-.05)+1.3)&(o3-n2>-1.1)&(o3-n2<1.7)
    f["b"]=8.533-.214*(o3-n2)+correction(f.HA_EW,f.HB_EW,2.5)-sb
    valid=(f.HA_FITFAIL==0)&(f.HB_FITFAIL==0)
    for k in ("HA","HB","NIIR","OIIIR"):
        valid &= (f["E_"+k]>0)&(f["C_"+k]>=3*f["E_"+k])
    with np.errstate(divide="ignore",invalid="ignore"):
        q=np.log10(f.C_OIIIR/f.C_HB)-np.log10(f.C_NIIR/f.C_HA)
    valid &= (q>-1.1)&(q<1.7)
    f["c"]=(8.533-.214*q-sc).where(valid,f.b)
    f=f.loc[good&f.season.notna()].drop_duplicates(["CATAID","season"])
    f["i"]=f.groupby("CATAID").cumcount()
    pairs=f.loc[f.i==0].merge(f.loc[f.i==1,["CATAID","b","Z","season"]],on="CATAID",suffixes=("","_ref"),validate="one_to_one")
    pairs=pairs.loc[(pairs.Z-pairs.Z_ref).abs()<.001]
    assert (pairs.season!=pairs.season_ref).all()
    w=json.loads((ROOT/"laczenie.json").read_text())["weight"]
    out=dict(plan_sha256=hashlib.sha256((ROOT/"POWTORZENIA.md").read_bytes()).hexdigest(),
             source_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),sql_rows=raw,qualified_pairs=len(pairs),weight=w)
    for name,m in [("low",(pairs.Z<.12)&(pairs.Z_ref<.12)),("high",(pairs.Z>=.12)&(pairs.Z_ref>=.12)),
                   ("all",np.ones(len(pairs),bool))]:
        a=pairs.loc[m]
        if len(a)<2:continue
        n=min(int((a.HB_EW<=2.399275).sum()),len(a)//4)
        prob=acquisition_probability(-a.HB_EW.to_numpy(),n) if n else np.zeros(len(a))
        b=(a.b-a.b_ref).to_numpy()
        c=(a.b-a.b_ref+w*(a.c-a.b)).to_numpy()
        loss=b*b+prob*(c*c-b*b)
        cells=(np.floor(a.RA)*180+np.floor(a.DEC+90)).to_numpy()
        rel=paired(loss,b*b,cells)
        out[name]=dict(n=len(a),cells=len(set(cells)),actions=n,relative_mse=rel,rmse_base=float(np.sqrt((b*b).mean())),
                       rmse_adaptive=float(np.sqrt(loss.mean())),passed=bool(len(a)>=100 and len(set(cells))>=20 and
                           n>=20 and rel["estimate"]>.01 and rel["ci95"][0]>0))
    (ROOT/"powtorzenia.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(out,indent=1))


if __name__=="__main__":
    main()
