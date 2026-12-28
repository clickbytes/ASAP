"""Geometry-only exchangeable plate calibration modes; no measured targets."""
import contextlib,io,runpy,json,time,argparse
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
pa=argparse.ArgumentParser();pa.add_argument('--output',type=Path);args=pa.parse_args();start=time.perf_counter()
with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(Path(__file__).with_name('calibration_budget.py')))
f=m['f'];reference=f(0);rows=[]
for rho in [.03,.1,.3,1.]:
    for correlation in [0.,.5,.9,1.]:
        effective=rho*np.sqrt(1-correlation);values,vectors=eigh(f(effective),reference)
        rows.append({'plate_scatter_over_row_scatter':rho,'exchangeable_correlation':correlation,'effective_differential_scatter_ratio':effective,'information_min_max':[float(values[0]),float(values[-1])],'worst_angular_coefficients':vectors[:,0].tolist()})
# Explicit covariance test: arbitrary common-mode variance cancels once a
# common unknown intercept is profiled, with independent plate modes fixed.
S=m['S'][:80];ids=m['data'].plate.to_numpy()[:80];_,index=np.unique(ids,return_inverse=True);Z=np.eye(index.max()+1)[index];X=np.column_stack((np.ones(80),S))
def gram(common):
    V=np.eye(80)+.1**2*(Z@Z.T)+common*np.ones((80,80));H=X.T@np.linalg.solve(V,X)
    return H[1:,1:]-np.outer(H[1:,0],H[0,1:])/H[0,0]
base=gram(0);err=max(float(np.max(abs(gram(c)-base))) for c in [.1,1.,10.]);assert err<1e-9
# Mode eigenvectors are F0-orthonormal, rather than Euclidean normalized.
values,vectors=eigh(f(.1),reference);orth=float(np.max(abs(vectors.T@reference@vectors-np.eye(8))));assert orth<1e-10
out={'scope':'synthetic covariance modes on previously selected observed coordinates only','mode_order':['x','y','z','x2-y2','2z2-x2-y2','xy','xz','yz'],'archive_sha256':m['m']['out']['archive_sha256'],'exchangeable_mode_grid':rows,'dense_profiled_common_mode_max_error':err,'generalized_eigenvector_orthogonality_error':orth,'illustrative_half_information_differential_ratio':m['budgets'][1]['maximum_plate_sd_over_object_sd'],'runtime_seconds':time.perf_counter()-start}
payload=json.dumps(out,indent=2)+'\n'
if args.output:args.output.write_text(payload)
print(json.dumps({'dense_error':err,'orthogonality_error':orth,'runtime_seconds':out['runtime_seconds']}))
