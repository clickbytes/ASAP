"""Frozen SDSS-to-GAMA transport test. Train exclusively on SDSS plates."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from threadpoolctl import threadpool_limits

from catalog import BANDS, CACHE, load_sample
from analysis import ROOT, calibrate, fit, paired, quantile90, report_set
from fetch_gama import fetch


def sphere(ra, dec):
    a,d=np.radians(ra),np.radians(dec)
    return np.column_stack((np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)))


def nearest(ra, dec, reference):
    chord,j=cKDTree(sphere(reference["ra"],reference["dec"])).query(sphere(ra,dec))
    return np.degrees(2*np.arcsin(np.clip(chord/2,0,1)))*3600,j


def sdss_inputs(s):
    # The GAMA equatorial input catalogue has no per-band errors.
    x=s["x"][:,[0,1,2,5,6,7]]
    return x,{b:s["extra"][b][:,0:1] for b in BANDS}


def get_gama(sdss, cache=CACHE):
    path=cache/"gama.csv"
    if not path.exists():fetch(path)
    f=pd.read_csv(path).sort_values(["CATAID","SPECID"]).drop_duplicates("CATAID")
    flow={"unique_sql":len(f)}
    select=(f["PETROR50_R"]>0)&(f["PETROR90_R"]>f["PETROR50_R"])&(f["PETROR90_R"]<1000)
    select &= (f["EXTINCTION_R"]>=0)&(f.MODELMAG_U-f.MODELMAG_R>0)&(f.MODELMAG_U-f.MODELMAG_R<6)
    for col in ["MODELMAG_"+b for b in "UGRIZ"]:
        select &= (f[col]>10)&(f[col]<25)
    f=f.loc[select].copy()
    flow["photometry"]=len(f)
    n2=np.log10(f.NIIR_FLUX/f.HA_FLUX)
    o3=np.log10(f.OIIIR_FLUX/f.HB_FLUX)
    sf=(n2<.05)&(o3<.61/(n2-.05)+1.3)
    oh=8.533-.214*(o3-n2)
    f["y"]=oh
    f["n2"]=n2
    f=f.loc[sf&(o3-n2>-1.1)&(o3-n2<1.7)].copy()
    flow["star_forming_in_calibration"]=len(f)
    dist,j=nearest(f.RA,f.DEC,sdss)
    f["separation"]=dist
    f["sdss_row"]=j
    overlap=f.loc[dist<=3].copy()
    f=f.loc[dist>3].reset_index(drop=True)
    flow["after_overlap_exclusion"]=len(f)
    x=np.column_stack((f.Z,f.MODELMAG_R,f.MODELMAG_G-f.MODELMAG_R,f.EXTINCTION_R,
                       f.PETROR50_R,f.PETROR90_R/f.PETROR50_R))
    ex={b:(f["MODELMAG_"+b.upper()]-f.MODELMAG_R).to_numpy()[:,None] for b in BANDS}
    return f,x,ex,flow,overlap


def train_common(s):
    x,ex=sdss_inputs(s)
    y=s["y"]
    low=x[:,0]<.12
    fitset,policy,val=[(s["fold"]==i)&low for i in range(3)]
    pmodels=[fit(x[fitset],y[fitset],"mean")]
    for b in BANDS:
        pmodels.append(fit(np.column_stack((x,ex[b]))[fitset],y[fitset],"mean"))
    pred=predict(x,ex,pmodels)
    err=(pred-y[:,None])**2
    gmodels=[fit(x[policy],(err[:,0]-err[:,j])[policy],"gain") for j in [1,2,3]]
    rmodel=fit(x[policy],err[policy,0],"gain")
    gain=np.column_stack([m.predict(x) for m in gmodels])
    risk=rmodel.predict(x)
    configuration=calibrate(x[val],y[val],pred[val],gain[val],risk[val],.25)
    return pmodels,gmodels,rmodel,configuration,(pred,gain,risk)


def predict(x,ex,models):
    return np.column_stack([models[0].predict(x)]+[
            m.predict(np.column_stack((x,ex[b]))) for b,m in zip(BANDS,models[1:])])


def main():
    s=load_sample()
    f,xg,extras,flow,overlap=get_gama(s)
    x,ex=sdss_inputs(s)
    y=s["y"]
    models,gm,rm,cfg,(ps,gs,rs)=train_common(s)
    pg=predict(xg,extras,models)
    gg=np.column_stack([m.predict(xg) for m in gm])
    rg=rm.predict(xg)
    yg=f.y.to_numpy()
    cells=(f.RA.to_numpy()//1*180+(f.DEC.to_numpy()+90)//1).astype(int)
    source=(s["fold"]==3)&(x[:,0]<.12)
    settings=dict(csv_sha256=hashlib.sha256((CACHE/"gama.csv").read_bytes()).hexdigest(),
                  cutflow=flow, strategy=cfg, transfer_protocol_sha256=hashlib.sha256((ROOT/"TRANSFER.md").read_bytes()).hexdigest())
    # No external calibration; every fitted model below uses SDSS alone.
    train=(s["fold"]==0)&(x[:,0]<.12);val=(s["fold"]==2)&(x[:,0]<.12)
    image=fit(x[train,1:],y[train],"mean")
    no_z_sdss=image.predict(x[:,1:])
    no_z_gama=image.predict(xg[:,1:])
    masks={"sdss_test":source,"gama_bright":(f.PETROMAG_R<18).to_numpy(),
           "gama_faint":(f.PETROMAG_R>=18).to_numpy()}
    for key,m in masks.items():
        if key=="sdss_test":
            xx,yt,pp,ggain,rr,blocks,no_z=x,y,ps,gs,rs,s["plates"],no_z_sdss
        else:
            xx,yt,pp,ggain,rr,blocks,no_z=xg,yg,pg,gg,rg,cells,no_z_gama
        if not m.any():continue
        row,_=report_set(xx[m],yt[m],pp[m],ggain[m],rr[m],blocks[m],cfg,.25)
        row["base_vs_imaging"]=paired((yt[m]-pp[m,0])**2,(yt[m]-no_z[m])**2,blocks[m])
        row["base_bias"]=float(np.mean(pp[m,0]-yt[m]))
        row["base_coverage"]=float(np.mean(np.abs(pp[m,0]-yt[m])<=quantile90(ps[val,0]-y[val])))
        row["no_z_rmse"]=float(np.sqrt(np.mean((no_z[m]-yt[m])**2)))
        settings[key]=row
    settings["overlap_n"]=len(overlap)
    if len(overlap):
        j=overlap.sdss_row.to_numpy()
        delta=overlap.y.to_numpy()-y[j]
        settings["overlap_diagnostic"]={"n":len(j),"median_gama_minus_sdss":float(np.median(delta)),
                              "rmse_between_surveys":float(np.sqrt(np.mean(delta**2))),
                              "central_68pct":np.quantile(delta,[.16,.84]).tolist(),
                              "median_dz":float(np.median(np.abs(overlap.Z.to_numpy()-x[j,0])))}
    (ROOT/"transfer.json").write_text(json.dumps(settings,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({k:[v["n"],v["plates"],v["coverage"],v["relative_mse_vs_fixed"],v["base_vs_imaging"]]
                      for k,v in settings.items() if isinstance(v,dict) and "relative_mse_vs_fixed" in v},indent=1))


if __name__=="__main__":
    with threadpool_limits(limits=3):
        main()

