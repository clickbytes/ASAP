"""Deterministic P-0128 proxy sensitivity; no outcomes or scores."""
import json,math,time

def proxy(o3,hb,n2,ha):return 8.533-.214*math.log10(o3*ha/(hb*n2))
def main():
 t=time.monotonic();d=.005;k=10**(d/.214);base=proxy(2,1,.2,3)
 assert abs(proxy(20,10,2,30)-base)<1e-12
 assert abs(proxy(4,2,1,15)-base)<1e-12 # separate constant blue/red gains
 assert abs(proxy(2,1,.2*k,3)-base-d)<1e-12
 assert abs(proxy(2/k,1,.2,3)-base-d)<1e-12
 z1=proxy(4,1,.2,3);z2=proxy(1,1,.2,3);mixed=proxy(2.5,1,.2,3)
 w=(2.5/k-1)/3
 assert abs(proxy(1+3*w,1,.2,3)-mixed-d)<1e-12
 print(json.dumps({'scope':'synthetic algebra; P-0128 outcome not read','benchmark_dex':d,'adopted_proxy_slope':-.214,'required_double_ratio_log10_change':-d/.214,'required_double_ratio_factor':1/k,'single_denominator_line_gain_factor_for_positive_benchmark':k,'four_coherent_line_log10_gain_magnitude':d/(4*.214),'synthetic_mixing':{'equal_Hbeta_weight':.5,'proxy_of_sum_minus_weighted_component_proxy_dex':mixed-(z1+z2)/2,'weight_for_positive_benchmark':w,'weight_change':w-.5},'synthetic_assertions':5,'runtime_s':time.monotonic()-t},indent=2))
if __name__=='__main__':main()
