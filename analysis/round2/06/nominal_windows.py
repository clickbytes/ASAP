"""Exact rational nominal-support arithmetic; not source eligibility."""
from fractions import Fraction as F
import json,time
# Rounded catalogue column labels; exact physical centroids are not asserted.
LINES={'O2_3727':3727,'Hbeta_4861':4861,'O3_5007':5007,'Halpha_6563':6563,'N2_6584':6584,'S2_6718':6718,'S2_6732':6732}
RANGES={'G140M_F100LP':(9700,18900),'G235M_F170LP':(16600,31700),'G395M_F290LP':(28700,52700)}
def window(lo,hi,lines):
 lower=max(F(lo,LINES[x])-1 for x in lines);upper=min(F(hi,LINES[x])-1 for x in lines)
 return None if lower>upper else {'lower_exact':str(lower),'upper_exact':str(upper),'lower':float(lower),'upper':float(upper)}
def main():
 t=time.monotonic()
 assert window(3727,6732,list(LINES))['lower_exact']=='0'
 assert window(3727,6732,list(LINES))['upper_exact']=='0'
 assert window(9700,10000,list(LINES)) is None
 groups={'all_needed':list(LINES),'blue':['O2_3727','Hbeta_4861','O3_5007'],'red':['Halpha_6563','N2_6584','S2_6718','S2_6732']}
 print(json.dumps({'scope':'exact arithmetic conditional on approximate nominal ranges and rounded labels; zero source rows read',
 'line_labels_angstrom':LINES,'nominal_ranges_angstrom':RANGES,
 'individual_line_windows':{g:{x:window(lo,hi,[x]) for x in LINES} for g,(lo,hi) in RANGES.items()},
 'simultaneous_windows':{g:{k:window(lo,hi,v) for k,v in groups.items()} for g,(lo,hi) in RANGES.items()},
 'all_three_gratings_nominal_union_all_lines':window(9700,52700,list(LINES)),
 'gap_aware_source_windows':'unknown; source/shutter-specific wavelength masks required',
 'runtime_s':time.monotonic()-t},indent=2))
if __name__=='__main__':main()
