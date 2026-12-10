"""Inventory independent IFU observations and weak-Hbeta targets for the next measurement."""
import hashlib
import json
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from analysis import ROOT
from catalog import CACHE
from refit import load_refits
from transfer import nearest
from fetch_gama import fetch

URL="https://data.sdss.org/sas/dr17/manga/spectro/redux/v3_1_1/drpall-v3_1_1.fits"


def main():
    file=CACHE/"drpall-v3_1_1.fits"
    if not file.exists():
        r=requests.get(URL,timeout=180);r.raise_for_status()
        file.write_bytes(r.content)
    with fits.open(file,memmap=False) as hdus:
        raw=hdus["MANGA"].data
        good=(raw["drp3qual"]==0)&(raw["nsa_z"]>0)
        data={k:np.asarray(raw[k][good]) for k in ("objra","objdec","nsa_z","plateifu","mangaid")}
    ref=dict(ra=data["objra"],dec=data["objdec"])
    def match(frame):
        d,j=nearest(frame.RA,frame.DEC,ref)
        sel=(d<=3)&(np.abs(frame.Z.to_numpy()-data["nsa_z"][j])<.001)
        return [{"CATAID":int(a),"plateifu":str(b).strip(),"separation_arcsec":float(c)} for a,b,c
                in zip(frame.CATAID[sel],data["plateifu"][j[sel]],d[sel])]
    old,_=load_refits()
    newfile=CACHE/"gama_repeat.csv"
    if not newfile.exists():fetch(newfile,"gama_repeat.sql")
    f=pd.read_csv(newfile)
    n2=np.log10(f.NIIR_FLUX/f.HA_FLUX);o3=np.log10(f.OIIIR_FLUX/f.HB_FLUX)
    valid=(n2<.05)&(o3<.61/(n2-.05)+1.3)&(o3-n2>-1.1)&(o3-n2<1.7)&(f.HA_EW>0)&(f.HB_EW>0)
    weak=f.loc[valid&(f.HB_EW<=2.399275)].sort_values(["CATAID","SPECID"]).drop_duplicates("CATAID")
    fresh=weak.loc[~weak.CATAID.isin(old.CATAID)]
    oldweak=old.loc[old.HB_EW<=2.399275]
    out=dict(drpall_url=URL,drpall_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
             sdss_pairs=len(old),sdss_matches=match(old),sdss_weak=len(oldweak),sdss_weak_matches=match(oldweak),
             AAOmega_weak=int(len(weak)),AAOmega_weak_new=int(len(fresh)),AAOmega_new_ifu=match(fresh),
             AAOmega_new_by_z={"low":int((fresh.Z<.12).sum()),"high":int((fresh.Z>=.12).sum())},
             AAOmega_new_identifiers=fresh.CATAID.astype(int).tolist())
    (ROOT/"kandydaci.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf-8")
    print({k:len(v) if isinstance(v,list) else v for k,v in out.items()})


if __name__=="__main__":main()
