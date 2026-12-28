"""Unit conversions only for hypothetical P-0137 velocity budgets."""
import json
c=299792458.
out=[]
for cm in (1.,10.):
 ms=cm/100;fraction=ms/c
 assert abs(fraction*c*100-cm)<1e-12
 out.append({'cm_per_second_per_decade':cm,'metres_per_second_per_year':ms/10,'fractional_wavelength_change_over_decade':fraction,'shift_at_5000_angstrom_over_decade':5000*fraction,'factor_below_examined_SB2_slope_uncertainty':3.56/(ms/10)})
print(json.dumps({'scope':'unit conversions; no instrument forecast or observed score','rows':out,'synthetic_roundtrip_checks':2},indent=2))
