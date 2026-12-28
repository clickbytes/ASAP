"""Deterministic exact-rational cubic alias check; no random draws."""
from fractions import Fraction as F
import json
h=F(7,10)
points=[(F(0),)*3]
for i in range(3):
 for sign in (1,-1): points.append(tuple(h*sign if k==i else F(0) for k in range(3)))
 for j in range(i):
  for si,sj in ((1,1),(1,-1),(-1,1),(-1,-1)): points.append(tuple(h*(si*(k==i)+sj*(k==j)) for k in range(3)))
def solve(samples):
 X=[[F(1),x,y,z,x*x/2,y*y/2,z*z/2,x*y,x*z,y*z] for x,y,z in samples]
 values=[x*y*y for x,y,z in samples]
 A=[[sum(r[i]*r[j] for r in X) for j in range(10)]+[sum(r[i]*v for r,v in zip(X,values))] for i in range(10)]
 for k in range(10):
  p=next(i for i in range(k,10) if A[i][k]);A[k],A[p]=A[p],A[k];d=A[k][k];A[k]=[v/d for v in A[k]]
  for i in range(10):
   if i!=k:
    d=A[i][k];A[i]=[v-d*w for v,w in zip(A[i],A[k])]
 return [r[-1] for r in A]
rows=[]
for name,samples in [('complete',points),('omit-positive-x',points[:1]+points[2:])]:
 a=solve(samples);dg=a[1];dl=(a[5]+a[6])/2
 # Base quadratic at anchor zero: lambda=-.024, gradient=(.072,0,0).
 lam=F(-3,125);g=F(9,125)
 derivative=-dg/lam+g*dl/lam**2
 assert all(a[i]==0 for i in [2,3,7,8,9])
 rows.append(dict(design=name,coefficients=[str(v) for v in a],gradient_x_per_cubic=str(dg),transverse_curvature_per_cubic=str(dl),center_x_derivative_per_cubic=str(derivative),center_x_derivative_numeric=float(derivative)))
assert rows[0]['transverse_curvature_per_cubic']=='0'
assert rows[1]['transverse_curvature_per_cubic']!='0'
print(json.dumps(dict(scope='exact rational local cubic alias; base center (3,0,0) Gly; no campaign',rows=rows),indent=2))
