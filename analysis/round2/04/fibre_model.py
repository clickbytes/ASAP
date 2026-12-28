"""Synthetic exponential line-ratio aperture control, no observed fluxes."""
import json
import math
from scipy.integrate import quad

def fraction(x):
    return 1-(1+x)*math.exp(-x)

def ratio(x, gradient):
    # Radius is in exponential scale lengths; gradient is dex/scale length.
    numerator=quad(lambda r:r*math.exp(-r)*10**(gradient*r),0,x)[0]
    denominator=quad(lambda r:r*math.exp(-r),0,x)[0]
    return math.log10(numerator/denominator)

rows=[]
for x in (.5,1,2):
    assert math.isclose(quad(lambda r:r*math.exp(-r),0,x)[0],fraction(x),rel_tol=1e-12)
    assert abs(ratio(x,0))<1e-14
    for gradient in (-.1,0,.1):
        delta=ratio(x,gradient)-ratio(1.5*x,gradient)
        if gradient: assert delta*gradient<0
        rows.append({'GAMA_radius_over_Rd':x,'SDSS_radius_over_Rd':1.5*x,
          'gradient_dex_per_Rd':gradient,'GAMA_minus_SDSS_log_ratio_dex':delta,
          'GAMA_enclosed_reference_fraction':fraction(x),
          'SDSS_enclosed_reference_fraction':fraction(1.5*x)})
print(json.dumps({'status':'synthetic face-on exponential reference-line model; not oxygen calibration',
 'angular_diameter_arcsec':{'AAOmega':2,'SDSS':3},'same_redshift_physical_radius_ratio':2/3,
 'same_angular_size_coverage_radius_ratio':2/3,
 'required_GAMA_to_SDSS_angular_half_light_radius_ratio_for_equal_coverage':2/3,
 'controls':['zero gradient','direct enclosed-flux quadrature','gradient sign reversal'],
 'rows':rows},indent=2,allow_nan=False))
