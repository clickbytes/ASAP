"""Conditional geometry/calibration budget; no measured targets are parsed."""
import contextlib,io,json,runpy,time
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
start=time.perf_counter()
with contextlib.redirect_stdout(io.StringIO()):
    m=runpy.run_path(str(Path(__file__).with_name('footprint.py')))
data,S=m['data'],m['S']
def setup(keep):
    s=S[keep]; plate=data.plate.to_numpy()[keep]
    _,group=np.unique(plate,return_inverse=True)
    X=np.column_stack((np.ones(len(s)),s))
    n=np.bincount(group); sums=np.zeros((len(n),9));np.add.at(sums,group,X)
    raw=X.T@X
    def fisher(r):
        w=1/n if np.isinf(r) else r*r/(1+n*r*r)
        H=raw-sums.T@(w[:,None]*sums)
        if np.isinf(r): return H[1:,1:]
        return H[1:,1:]-np.outer(H[1:,0],H[0,1:])/H[0,0]
    return fisher,n
f,n=setup(np.ones(len(S),dtype=bool)); F0=f(0)
def envelope(fn,r):
    v,u=eigh(fn(r),fn(0))
    return {'rho':str(r),'information_fraction_min':float(v[0]),'information_fraction_max':float(v[-1]),'worst_mode_coefficients':u[:,0].tolist()}
rows=[envelope(f,r) for r in [0,.001,.01,.03,.1,.3,1,3,10,np.inf]]
budgets=[]
for eta in [.9,.5,.1]:
    lo,hi=0.,100.
    for _ in range(70):
        mid=(lo+hi)/2
        if eigh(f(mid),F0,eigvals_only=True)[0]>=eta:lo=mid
        else:hi=mid
    budgets.append({'minimum_information_fraction':eta,'maximum_plate_sd_over_object_sd':lo})
blocks=[]
for quadrant in range(4):
    keep=(np.floor(data.ra.to_numpy()/90).astype(int)!=quadrant)
    fn,nn=setup(keep)
    blocks.append({'omitted_ra_quadrant':quadrant,'remaining_rows':int(keep.sum()),'remaining_plates':len(nn),'rho_0_1':envelope(fn,.1),'free_offsets':envelope(fn,np.inf)})
# Independent dense Woodbury check on deterministic geometry subset.
s=S[:80]; p=data.plate.to_numpy()[:80]; _,g=np.unique(p,return_inverse=True)
Z=np.eye(g.max()+1)[g];X=np.column_stack((np.ones(80),s));rho=.3
V=np.eye(80)+rho*rho*Z@Z.T
H=X.T@np.linalg.solve(V,X); A=X.T@X-X.T@Z@np.linalg.solve(np.eye(Z.shape[1])/rho**2+Z.T@Z,Z.T@X)
assert np.max(np.abs(H-A))<1e-10
out={'scope':'conditional geometry Fisher fractions, not observed sensitivity','archive_sha256':m['out']['archive_sha256'],'rho_definition':'independent Gaussian plate-offset SD / independent per-object noise SD','monopole':'profiled unrestricted in every finite-rho arm','plate_count':len(n),'plate_size_min_max':[int(n.min()),int(n.max())],'envelopes':rows,'uniform_direction_budgets':budgets,'ra_block_omissions':blocks,'dense_identity_max_error':float(np.max(np.abs(H-A))),'runtime_seconds':time.perf_counter()-start}
print(json.dumps(out,indent=2))
