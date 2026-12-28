"""Deterministic bias budgets from previously saved aggregates, no outcomes opened."""
import hashlib
import json
import math
from pathlib import Path
root = Path(__file__).resolve().parents[3]
paths = ['results/des-rise-decline.json','results/des-shape-cadence-injection.json']
d, c = [json.loads((root/p).read_text()) for p in paths]
b = d['fall_minus_rise']
v = d['rise_fall_covariance']
variance = v[0][0]+v[1][1]-2*v[0][1]
zlo,zhi = d['arms']['rise']['observed_redshift_range']
span = math.log1p(zhi)-math.log1p(zlo)
ztf_span = math.log1p(.24907361536181583)-math.log1p(.11690957724029838)
interval = d['paired_95_interval']
assert variance > 0 and interval[0] < b < interval[1] < 0
assert abs(b-(d['arms']['fall']['slope_wavelength_corrected']-d['arms']['rise']['slope_wavelength_corrected']))<1e-12
out = {'kind':'conditional_analytic_bias_budget_not_empirical_score',
       'input_sha256':{p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in paths},
       'reported_shape_slope':b,'reported_interval':interval,
       'paired_slope_standard_error_from_covariance':math.sqrt(variance),
       'independent_arm_standard_error_incorrect_if_covariance_ignored':math.sqrt(v[0][0]+v[1][1]),
       'des_log1pz_endpoint_span':span,
       'linear_bias_endpoint_log_shape_change_to_match_point':b*span,
       'linear_bias_endpoint_ratio_multiplier_to_match_point':math.exp(b*span),
       'ztf_center_overlap_log1pz_span':ztf_span,
       'ztf_same_slope_log_shape_change':b*ztf_span,
       'ztf_same_slope_ratio_multiplier':math.exp(b*ztf_span),
       'point_bias_magnitude_required':abs(b),
       'reported_interval_minimum_bias_magnitude_for_zero_intrinsic':abs(interval[1]),
       'cadence_heterogeneous_prior_median':c['summary']['common_heterogeneous']['recovered_shape_slope']['median'],
       'limits':['Endpoint calculations assume a linear trend; are not measured endpoint contrasts',
                 'No finite distribution-free slope bound from aggregate redshift span alone',
                 'ZTF wavelength overlap is not event/field or noise support',
                 'Synthetic trial percentiles do not bound all possible cadence mechanisms']}
print(json.dumps(out,indent=2))
