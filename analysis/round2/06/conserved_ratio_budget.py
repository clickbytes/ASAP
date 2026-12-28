"""Deterministic P-0135 normalization/ratio uncertainty thresholds, no data."""
import math,json,time
A=math.log(2)/4.468;P=4.468/.704

def main():
 t=time.monotonic();r=.08/.1;y0=r**(1/(P-1));pivot=P**(-1/(P-1));gap=pivot-pivot**P
 cases=[]
 for er in (0.,.01,.05):
  # er bounds log10 normalized final ratio, including initial/injected yield prior.
  rlo=r*10**(-er);threshold=rlo**(1/(P-1));es=math.log10(threshold/.8)
  cases.append({'normalized_ratio_log10_halfwidth_dex':er,'young_branch_exclusion_S_upper_must_be_less_than':threshold,'largest_S_log10_halfwidth_about_0p8_for_young_exclusion_dex':es})
 assert abs(y0**(P-1)-r)<1e-14
 # A constructive earliest-injection witness at the young endpoint.
 S=.96;Q=S/y0-1;assert 0<=Q<=1
 assert abs((y0**P*(1+Q))/(y0*(1+Q))-r)<1e-14
 print(json.dumps({'synthetic':True,'half_lives_Gyr':[4.468,.704],'normalized_ratio':r,'minimum_age_any_history_Gyr':-math.log(y0)/A,'pivot_age_Gyr':-math.log(pivot)/A,'young_branch_definition':'proper duration at or below pivot age','young_branch_inventory_floor':y0,'robust_thresholds':cases,'hypothetical_S_0p8_with_0p1dex_bounds':[.8*10**(-.1),.8*10**.1],'young_witness_S_0p96':{'duration_Gyr':-math.log(y0)/A,'injected_slow_inventory':Q},'guaranteed_pivot_gap_condition':'(1-r_min)*S_max < pivot-pivot**P, plus valid joint inventory domain','pivot_gap_height':gap,'runtime_s':time.monotonic()-t},indent=2))
if __name__=='__main__':main()
