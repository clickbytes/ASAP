"""Synthetic fixed-yield population envelopes and partial duration inversion."""
import json
import math
from scipy.optimize import brentq

a=math.log(2)/4.468
b=math.log(2)/.704
r0=.1

def bounds(t,q=1,slow=a,fast=b):
    assert fast>=slow>=0 and t>=0 and q>=0
    lo=r0*math.exp(-(fast-slow)*t)
    hi=r0*(math.exp(-fast*t)+q)/(math.exp(-slow*t)+q)
    return lo,hi

controls=0
for t in (0,1,5,20):
    lo,hi=bounds(t)
    for j in range(201):
        age=t*j/200
        for q in (0,.2,1):
            ratio=r0*(math.exp(-b*t)+q*math.exp(-b*age))/(math.exp(-a*t)+q*math.exp(-a*age))
            assert lo-1e-14<=ratio<=hi+1e-14
            controls+=1
    assert math.isclose(bounds(t,slow=a,fast=a)[0],r0)
    assert math.isclose(bounds(t,slow=a,fast=a)[1],r0)
    assert math.isclose(*bounds(t,q=0))
target=.08
roots=[]
for i in range(1000):
    x,y=i/10,(i+1)/10
    if (bounds(x)[1]-target)*(bounds(y)[1]-target)<0:
        roots.append(brentq(lambda t:bounds(t)[1]-target,x,y))
assert len(roots)==2
minimum_age=math.log(r0/target)/(b-a)
assert minimum_age<roots[0]<roots[1]
L=5.563349324990026e-5
proper=[5*(1-L),5]
interval=[bounds(proper[1])[0],max(bounds(t)[1] for t in proper)]
print(json.dumps({'status':'synthetic analytical inversion, no measured ratio',
 'half_lives_gyr':[4.468,.704],'initial_ratio':r0,'maximum_injected_slow_parent':1,
 'five_gyr_envelope':bounds(5),'pulse_controls':controls,
 'synthetic_ratio':target,'lower_bound_minimum_duration_gyr':minimum_age,
 'upper_bound_excluded_open_duration_interval_gyr':roots,
 'allowed_duration_intervals_gyr':[[minimum_age,roots[0]],[roots[1],None]],
 'coordinate_duration_gyr':5,'stipulated_global_rate_loss_cap':L,
 'proper_duration_interval_gyr':proper,'union_ratio_envelope':interval,
 'limits':['No removal, fixed initial and injected yield, fixed state-dependent rates.',
 'Unbounded late injection makes the upper ratio approach the injected yield.',
 'Duration inversion is conditional; common rate changes preserve ratios when rates are equal.']},indent=2))
