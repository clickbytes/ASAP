"""Independent fixed-duration LP witnesses; does not import lead implementation."""
import json
import math
import time
import numpy as np
from scipy.optimize import linprog
start=time.perf_counter()
a=math.log(2)/4.468
p=4.468/.704
rows=[]
for s,t,expected in [(.8,20,True),(1.15,.3,True),(1.15,1,False),
                     (1.15,10,True),(1.15,12,False),(1.7,.4,True),(1.7,4,False)]:
    # Native injection ages, not the lead's survival-grid parameterization.
    ages=np.linspace(0,t,4097)
    slow=np.exp(-a*ages); fast=np.exp(-a*p*ages)
    required=[s-math.exp(-a*t), .8*s-math.exp(-a*p*t)]
    fit=linprog(np.zeros(len(ages)),A_ub=np.ones((1,len(ages))),b_ub=[1],
                A_eq=np.vstack([slow,fast]),b_eq=required,bounds=(0,None),method='highs')
    assert fit.success==expected
    result={'inventory':s,'proper_gyr':t,'feasible':fit.success}
    if fit.success:
        used=np.flatnonzero(fit.x>1e-10)
        result['discrete_witness']=[{'injection_age_gyr':float(ages[j]),'injected_slow':float(fit.x[j])} for j in used]
        result['injected_total']=float(fit.x.sum())
        result['maximum_inventory_residual']=float(np.max(abs(np.vstack([slow,fast])@fit.x-required)))
    rows.append(result)
print(json.dumps({'kind':'independent_inventory_review','cases':rows,
                  'limits':['Finite grid validates selected interior cases, not continuous endpoints',
                            'Same mathematical population assumptions; no independent observations'],
                  'runtime_seconds':time.perf_counter()-start},indent=2))
