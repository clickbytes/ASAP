"""Compare saved P-0129 aggregates; no survey input or outcome loader."""
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
a=json.loads((HERE/'residual-result.json').read_text())
b=json.loads((HERE.parent/'02/residual-verification.json').read_text())
assert (a['rows'],a['strata'],a['blocks'])==(b['rows'],b['strata'],b['blocks'])
coef=np.array(a['designs']['False']['tracer_coefficients']+a['designs']['True']['tracer_coefficients'])
delta=float(np.max(np.abs(coef-np.array(b['coefficients'][:6]))))
cov=np.array(b['paired_jackknife_covariance'])
errors=[np.max(np.abs(np.array(a['designs']['False']['replicate_covariance'])-cov[:3,:3])),
        np.max(np.abs(np.array(a['designs']['True']['replicate_covariance'])-cov[3:6,3:6])),
        np.max(np.abs(np.array(a['paired_raw_adjusted_proxy_covariance'])-cov[np.ix_([0,3],[0,3])]))]
assert delta<1e-12 and max(errors)<1e-15
assert abs(a['adjusted_minus_raw_jackknife_se_dex']**2-cov[6,6])<1e-15
assert abs(a['maximum_proxy_closure_dex']-b['closure_max_abs_dex'])<1e-15
print(json.dumps({'comparison':'shared identity input; independent original rows versus sufficient-statistic fits',
    'coefficient_max_absolute_difference':delta,'covariance_max_absolute_difference':float(max(errors)),
    'closure_agrees':True,'roster_counts_agree':True,'paired_change_variance_agrees':True,
    'independent_observational_replication':False},indent=2))
