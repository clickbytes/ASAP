"""Stored aggregate and deterministic aperture-identifiability bounds only."""
import json,time,hashlib
from pathlib import Path

def main():
 t=time.monotonic();root=Path(__file__).resolve().parents[3]
 p=root/'results/jades-paired-oxygen-proxy.json';raw=p.read_bytes();x=json.loads(raw)
 cells=[]
 for field,data in x['high_redshift_aperture_control'].items():
  for cell,v in data.items():
   z=v['paired_3pix_minus_5pix_contrast'];cells.append({'field':field,'historical_cell_label':cell,'n':z['pairs'],'interaction_mae_dex':z['mae_dex'],'interaction_median_dex':z['median_dex']})
 n=sum(c['n'] for c in cells);mae=sum(c['n']*c['interaction_mae_dex'] for c in cells)/n
 # Gauge counterexample: same interaction, arbitrarily different common correction.
 aP,aG=.03,-.01;delta=aP-aG
 assert abs((aP+10)-(aG+10)-delta)<1e-12
 assert abs(delta-.04)<1e-12
 print(json.dumps({'scope':'exploratory aggregate reuse; no target rows or new scores','source_sha256':hashlib.sha256(raw).hexdigest(),'cells':cells,'total_paired_rows':n,'pooled_interaction_mae_dex':mae,'lower_bound_on_max_of_two_aperture_effect_maes_dex':mae/2,'individual_aperture_correction_upper_bound':'unbounded without additional assumptions','marginal_errors_determine_paired_variance':False,'synthetic_gauge_checks':2,'runtime_s':time.monotonic()-t},indent=2))
if __name__=='__main__':main()
