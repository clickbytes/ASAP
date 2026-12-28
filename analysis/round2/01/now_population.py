"""Synthetic forward population envelopes, no observed abundance input."""
import json
import math
import time

start=time.perf_counter()
def kernel(rate,duration):
    return -math.expm1(-rate*duration)/rate if rate else duration
def evolve(n,rate,duration,source):
    return n*math.exp(-rate*duration)+source*kernel(rate,duration)
assert evolve(1,.1,0,.2)==1
assert evolve(1,0,5,.2)==2
assert abs(evolve(1,.1,5,0)-math.exp(-.5))<1e-14
duration=5.
ratio0=.1
rate238=math.log(2)/4.468
rate235=math.log(2)/.704
a238=math.exp(-rate238*duration)
a235=math.exp(-rate235*duration)
constant=[]
for source238 in [0,.05,.1,.2]:
    n238=evolve(1,rate238,duration,source238)
    n235=evolve(ratio0,rate235,duration,ratio0*source238)
    constant.append({'source238_per_initial238_per_gyr':source238,
                     'n238_per_initial238':n238,'n235_per_initial238':n235,'ratio235_238':n235/n238})
assert all(a['ratio235_238']<=b['ratio235_238'] for a,b in zip(constant,constant[1:]))
qmax=1.
closed=ratio0*a235/a238
late=ratio0*(a235+qmax)/(a238+qmax)
for injection_time in [0,1,2,3,4,5]:
    residual=duration-injection_time
    r=ratio0*(a235+qmax*math.exp(-rate235*residual))/(a238+qmax*math.exp(-rate238*residual))
    assert closed-1e-14<=r<=late+1e-14
corners=[]
for t238 in [4.463,4.473]:
    for t235 in [.703,.705]:
        corners.append(ratio0*math.exp(-(math.log(2)/t235-math.log(2)/t238)*duration))
print(json.dumps({'kind':'synthetic_population_at_later_epoch','elapsed_proper_gyr':duration,
 'initial_ratio235_238':ratio0,'constant_fixed_yield_sources':constant,
 'arbitrary_nonnegative_fixed_yield_source_total238_bound':qmax,
 'ratio_envelope_arbitrary_source_timing':[closed,late],
 'closed_ratio_half_life_corner_range':[min(corners),max(corners)],
 'half_life_corner_status':'quoted-error deterministic sensitivity, not confidence interval',
 'assumptions':['No transport or destruction beyond fixed alpha decay',
                'Shared injected 235/238 ratio fixed to synthetic initial value',
                'No observational abundance or redshift used','Local proper interval stipulated, not inferred'],
 'runtime_seconds':time.perf_counter()-start},indent=2))
