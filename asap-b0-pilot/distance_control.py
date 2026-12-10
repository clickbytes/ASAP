"""Exploratory representation test declared in KONTROLA-ODLEGLOSCI.md."""
import json
import numpy as np
from threadpoolctl import threadpool_limits
from scipy.integrate import cumulative_trapezoid

from analysis import ROOT, fit, paired, quantile90
from catalog import load_sample
from transfer import get_gama, sdss_inputs


def physical(xx, fiber_radius):
    red,r,gr,ext,r50,conc=xx.T
    zgrid=np.linspace(0,.25,4001)
    dc=(299792.458/70)*cumulative_trapezoid(1/np.sqrt(.3*(1+zgrid)**3+.7),zgrid,initial=0)
    comoving=np.interp(red,zgrid,dc)
    dl=comoving*(1+red)
    da=comoving/(1+red)
    mr=r-ext-25-5*np.log10(dl)
    size=da*1000*np.radians(r50/3600)
    absolute=np.column_stack((mr,size,gr,ext,conc))
    coverage=fiber_radius/r50
    return dict(apparent=xx[:,1:],apparent_z=xx,absolute=absolute,
        absolute_z=np.column_stack((absolute,red)),aperture=np.column_stack((absolute,coverage)),
        aperture_z=np.column_stack((absolute,coverage,red)))


def main():
    s=load_sample()
    f,xg,_,_,_=get_gama(s)
    xs,_=sdss_inputs(s);ys=s["y"];yg=f.y.to_numpy()
    # Fibres of the legacy SDSS and AAOmega spectrographs have diameters ~3 and ~2 arcsec.
    src,dest=physical(xs,1.5),physical(xg,1.)
    train=(s["fold"]==0)&(xs[:,0]<.12);val=(s["fold"]==2)&(xs[:,0]<.12)
    masks={"sdss_test":(s["fold"]==3)&(xs[:,0]<.12),"sdss_shift":(s["fold"]==3)&(xs[:,0]>=.12),
           "gama_bright":(f.PETROMAG_R<18).to_numpy(),"gama_faint":(f.PETROMAG_R>=18).to_numpy()}
    blocks=(f.RA.to_numpy()//1*180+(f.DEC.to_numpy()+90)//1).astype(int)
    res={k:{} for k in masks};losses={k:{} for k in masks}
    for model,x in src.items():
        clf=fit(x[train],ys[train],"mean")
        ps=clf.predict(x);pg=clf.predict(dest[model])
        radius=quantile90(ps[val]-ys[val])
        for name,m in masks.items():
            error=(ps-ys if name.startswith("sdss") else pg-yg)[m]
            losses[name][model]=error**2
            res[name][model]=dict(n=int(m.sum()),rmse=float(np.sqrt(np.mean(error**2))),
                bias=float(np.mean(error)),coverage=float(np.mean(np.abs(error)<=radius)),width=2*radius)
    for name,m in masks.items():
        yloss=losses[name]
        block=(s["plates"] if name.startswith("sdss") else blocks)[m]
        for base in ["apparent","absolute","aperture"]:
            res[name][base+"_z_gain"]=paired(yloss[base+"_z"],yloss[base],block)
        res[name]["fraction_gain_remaining"]=res[name]["absolute_z_gain"]["estimate"]/res[name]["apparent_z_gain"]["estimate"]
    (ROOT/"odleglosc.json").write_text(json.dumps(res,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({k:[v["apparent_z_gain"],v["absolute_z_gain"],v["aperture_z_gain"]] for k,v in res.items()}))


if __name__=="__main__":
    with threadpool_limits(limits=3):
        main()

