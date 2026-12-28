"""Metadata-only P-0128 aperture sensitivity; no oxygen access."""
import hashlib
import json
import math
from pathlib import Path
from scipy.integrate import quad

root = Path(__file__).resolve().parents[3]
path = root / 'analysis/round2/03/multiplicity-support.json'
raw = path.read_bytes().replace(b'\r\n', b'\n')
data = json.loads(raw)
assert data['outcomes_accessed'] is False

def da(z):
    return 299792.458/70/(1+z)*quad(lambda x: 1/math.sqrt(.3*(1+x)**3+.7),0,z)[0]

rows=[]
for k in sorted({r['stratum'][1] for r in data['within_class_balance']}):
    lo, hi = .02*k, .02*(k+1)
    mid=(lo+hi)/2
    step=1e-5
    derivative=(math.log(da(mid+step))-math.log(da(mid-step)))/(2*step)
    rows.append({'redshift_bin':k,'nominal_edges':[lo,hi],
        'DA_edge_ratio':da(hi)/da(lo) if lo else None,
        'physical_half_light_radius_possible_ratio':math.sqrt(2)*da(hi)/da(lo) if lo else None,
        'fractional_DA_response_to_300_km_s':abs(derivative)*(1+mid)*300/299792.458,
        'd_ln_DA_dz_at_bin_center':derivative})
result={'status':'analytic sensitivities at nominal frozen bin edges; not observed pair mismatches',
 'metadata_sha256_LF':hashlib.sha256(raw).hexdigest(),'outcomes_accessed':False,
 'cosmology':{'H0':70,'Omega_m':.3},
 'weighted_metadata_balance':data['weighted_within_class_balance_multi_minus_single'],
 'angular_radius_same_bin_max_ratio':math.sqrt(2),'bins':rows,
 'limitations':['Bin edges may extend past original shell support; these are conservative nominal-bin envelopes.',
 'Angular half-light-radius matching does not directly match fibre coverage or radial emission profiles.',
 'Velocity sensitivity is a first-order conditional distance-assignment term, not a full Doppler flux correction.']}
print(json.dumps(result,indent=2,allow_nan=False))
