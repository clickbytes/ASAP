"""Cross the recorded SDSS spectrum with the GAMA reduction of the same exposure."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

from analysis import ROOT, SEED, paired
from catalog import CACHE, load_sample
from fetch_gama import fetch
from transfer import get_gama, sphere


def describe(delta, blocks):
    delta = np.asarray(delta, float)
    _, cluster = np.unique(blocks, return_inverse=True)
    total = np.bincount(cluster, weights=delta)
    counts = np.bincount(cluster)
    draws = np.random.default_rng(SEED).integers(len(total), size=(2000, len(total)))
    means = total[draws].sum(1) / counts[draws].sum(1)
    return dict(n=len(delta), plates=len(total), mean=float(delta.mean()), median=float(np.median(delta)),
                rms=float(np.sqrt(np.mean(delta**2))), mean_ci95=np.quantile(means,[.025,.975]).tolist())


def exposure(specid):
    return int(specid) >> 24


def get_pairs(s, filename="gama_sdss.csv", query="gama_sdss.sql"):
    file = CACHE / filename
    if not file.exists():
        fetch(file, query)
    f = pd.read_csv(file, dtype={"SPECID":"int64"})
    f["exposure"] = f.SPECID.map(exposure)
    spec = s["specids"]
    assert np.all((spec >> 50) == s["plates"])
    assert np.all(((spec >> 38) & 4095) == s["fiber"])
    assert np.all((((spec >> 24) & 16383) + 50000) == s["mjd"])
    sx = pd.DataFrame(dict(exposure=spec >> 24, sdss_id=spec, row=np.arange(len(spec))))
    assert sx.exposure.is_unique
    common = f.merge(sx, on="exposure")
    flow = dict(sql_rows=len(f), exposure_match=len(common))
    j = common.row.to_numpy()
    common["sep"] = np.degrees(2*np.arcsin(np.linalg.norm(sphere(common.RA,common.DEC)
                                 - sphere(s["ra"][j],s["dec"][j]), axis=1)/2))*3600
    common["dz"] = np.abs(common.Z.to_numpy()-s["x"][j,0])
    common = common.loc[(common.sep<=3)&(common.dz<.001)].copy()
    flow["coord_z_match"]=len(common)
    n2=np.log10(common.NIIR_FLUX/common.HA_FLUX)
    o3=np.log10(common.OIIIR_FLUX/common.HB_FLUX)
    common["B"]=8.533-.214*(o3-n2)
    common["n2_B"]=n2
    common = common.loc[(n2<.05)&(o3<.61/(n2-.05)+1.3)&(o3-n2>-1.1)&(o3-n2<1.7)]
    common=common.sort_values(["CATAID","sep","SPECID"]).drop_duplicates("CATAID").drop_duplicates("row").copy()
    j=common.row.to_numpy()
    common["A"]=s["y"][j]
    common["n2_A"]=s["n2"][j]
    common["plate"]=s["plates"][j]
    flow["unique_qualified"]=len(common)
    flow["identical_full_specid"]=int((common.SPECID==common.sdss_id).sum())
    return common, flow


def main():
    s=load_sample()
    f,flow=get_pairs(s)
    _,_,_,_,overlap=get_gama(s)
    g09=f.RA.between(125,145)
    g12=f.RA.between(165,195)
    g15=f.RA.between(205,230)
    delta=f.B-f.A
    correction=float(np.median(delta[g09]))
    out=dict(plan_sha256=hashlib.sha256((ROOT/"KALIBRACJA.md").read_bytes()).hexdigest(),
             source_sha256=hashlib.sha256((CACHE/"gama_sdss.csv").read_bytes()).hexdigest(),flow=flow,
             calibration_n=int(g09.sum()),median_G09=correction, fields={})
    for name,m in [("G09",g09),("G12",g12),("G15",g15),("test",g12|g15),("all",np.ones(len(f),bool))]:
        if not m.any():continue
        r=delta[m].to_numpy()
        blocks=f.plate[m].to_numpy()
        shift=describe(r,blocks)
        rel=paired((r-correction)**2,r**2,blocks)
        shift["corrected_rms"]=float(np.sqrt(np.mean((r-correction)**2)))
        shift["relative_rmse_reduction"]={k:(1-np.sqrt(1-np.asarray(v))).tolist() for k,v in rel.items()}
        n2part=.214*(f.n2_B[m]-f.n2_A[m]).to_numpy()
        shift["N2_mean_contribution_dex"]=float(n2part.mean())
        shift["O3_mean_contribution_dex"]=float((r-n2part).mean())
        shift["disagreement_lower_bound"]=shift["rms"]/2
        out["fields"][name]=shift
    assert not(set(f.plate[g09]) & set(f.plate[g12|g15]))
    t=f.merge(overlap[["CATAID","sdss_row","Z","y"]].rename(columns={"y":"C","Z":"zC"}),on="CATAID")
    t=t.loc[(t.row==t.sdss_row)&(np.abs(t.zC-s["x"][t.row,0])<.001)]
    out["triples"]={"n":len(t)}
    if len(t):
        ab,bc=t.B-t.A,t.C-t.B
        assert np.allclose(ab+bc,t.C-t.A)
        for k,r in [("B_minus_A",ab),("C_minus_B",bc),("C_minus_A",t.C-t.A),
                    ("difference_between_components",bc-ab)]:
            out["triples"][k]=describe(r,t.plate)
    test=out["fields"]["test"]
    out["threshold_passed"]=bool(test["n"]>=100 and abs(correction)>.01 and
        test["relative_rmse_reduction"]["estimate"]>.1 and test["relative_rmse_reduction"]["ci95"][0]>0)
    # Store only aggregate results in the working tree; coordinates remain in the public archives.
    (ROOT/"kalibracja.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(out,indent=1))


if __name__=="__main__":
    main()
