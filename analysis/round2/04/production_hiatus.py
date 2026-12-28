"""Synthetic production-hiatus extension; no real parameter fitting."""
import json
import math
from scipy.optimize import brentq

a=math.log(2)/4.468
b=math.log(2)/.704
d=b-a
r0=.1
target=.08
critical=math.log(r0/target)/d

def bound(t,h,q=1):
    assert min(t,h,q)>=0
    lo=r0*math.exp(-d*t)
    if t<h or q==0:
        return lo,lo
    hi=r0*(math.exp(-b*t)+q*math.exp(-b*h))/(math.exp(-a*t)+q*math.exp(-a*h))
    return lo,hi

count=0
for t in (0,.1,1,5,20):
    for h in (0,.1,critical,.5,2):
        lo,hi=bound(t,h)
        if t>=h:
            for j in range(101):
                age=h+(t-h)*j/100
                for q in (0,.2,1):
                    ratio=r0*(math.exp(-b*t)+q*math.exp(-b*age))/(math.exp(-a*t)+q*math.exp(-a*age))
                    assert lo-1e-14<=ratio<=hi+1e-14
                    count+=1
        assert math.isclose(*bound(t,h,q=0))
        assert hi<=r0*math.exp(-d*min(t,h))+1e-14
assert math.isclose(bound(critical,critical)[1],target,abs_tol=1e-14)
assert bound(10,critical)[1]<target
assert bound(10,.5)[1]<target
assert math.isclose(bound(5,0)[1],.06897316881592398,rel_tol=1e-12)
rows=[]
for h in (0,.1,.2,critical,.5):
    roots=[]
    for j in range(2000):
        x,y=max(h,j/10),max(h,(j+1)/10)
        if y>x and (bound(x,h)[1]-target)*(bound(y,h)[1]-target)<0:
            roots.append(brentq(lambda t:bound(t,h)[1]-target,x,y))
    rows.append({'hiatus_gyr':h,'upper_bound_crossings_gyr':roots,
                 'old_age_upper_limit':r0*math.exp(-d*h)})
print(json.dumps({'status':'synthetic sharp fixed-yield hiatus envelope',
 'critical_hiatus_gyr':critical,'target_ratio':target,'pulse_controls':count,
 'critical_equality_upper_at_T_equal_h':bound(critical,critical)[1],
 'hiatus_scenarios':rows},indent=2))
