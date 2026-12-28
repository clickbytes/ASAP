"""Synthetic bounded-yield stress test of P-0135; no measured inputs."""
import json
import math
from scipy.optimize import linprog
import numpy as np

a=math.log(2)/4.468
b=math.log(2)/.704
p=b/a
r0=.1
low,high=.08,.12
Q=1

def region(t,s,h=0):
    A=math.exp(-a*t); B=r0*math.exp(-b*t)
    j=s-A
    if t<h:
        return (B,B) if abs(j)<1e-12 else None
    oldest,latest=math.exp(-a*t),math.exp(-a*h)
    if j<0 or j>Q*latest: return None
    return B+low*j*max(oldest,j/Q)**(p-1),B+high*j*latest**(p-1)

checks=[]
for t in (1,5,20):
    x=np.linspace(math.exp(-a*t),1,1001)
    for frac in (.1,.5,.9):
        j=frac
        s=math.exp(-a*t)+j
        interval=region(t,s)
        # Source mass at each x with a choice of endpoint yields; LP extrema.
        mass=np.ones((1,len(x)))
        lower=linprog(low*x**p,A_ub=mass,b_ub=[1],A_eq=x[None,:],b_eq=[j],bounds=(0,None),method='highs',options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
        upper=linprog(-high*x**p,A_ub=mass,b_ub=[1],A_eq=x[None,:],b_eq=[j],bounds=(0,None),method='highs',options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
        assert lower.success and upper.success
        base=r0*math.exp(-b*t)
        assert lower.fun+base>=interval[0]-1e-8
        assert abs(-upper.fun+base-interval[1])<1e-8
        # Convex chord interpolation error is bounded by max f'' * dx^2/8.
        gap=low*p*(p-1)*(x[1]-x[0])**2/8
        assert lower.fun+base-interval[0]<=gap+1e-8
        checks.append({'T':t,'S':s,'exact_fast_interval':interval,'LP_lower_gap':lower.fun+base-interval[0]})
assert region(0,1)==(r0,r0)
assert region(0,3) is None
assert region(1,math.exp(-a))==(r0*math.exp(-b),)*2
t,h,R=20,.3,.08
q=(R*math.exp(-a*t)-r0*math.exp(-b*t))/(high*math.exp(-b*h)-R*math.exp(-a*h))
assert 0<=q<=1
s=math.exp(-a*t)+q*math.exp(-a*h)
f=r0*math.exp(-b*t)+q*high*math.exp(-b*h)
assert math.isclose(f/s,R,rel_tol=1e-12)
assert region(t,s,h)[0]<=f<=region(t,s,h)[1]+1e-14
print(json.dumps({'status':'synthetic yield multipliers 0.8–1.2; no physical prior inferred',
 'old_branch_hiatus_threshold_gyr':math.log(high/R)/(b-a),
 'fixed_yield_threshold_gyr':math.log(r0/R)/(b-a),
 'persisting_old_witness':{'T':t,'hiatus':h,'injected_yield':high,'source_mass':q,'S':s,'ratio':f/s},
 'LP_controls':checks,'zero_input_zero_time_impossible_checks':True},indent=2))
