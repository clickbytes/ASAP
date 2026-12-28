"""Algebraic sensitivity of previously used CS31082-001 anchors; no fit."""
import ast
import hashlib
import json
import math
from pathlib import Path

source = Path(__file__).resolve().parents[2] / 'lead-mixed-age-bounds.py'
raw = source.read_bytes()
tree = ast.parse(raw)
values = {}
for statement in tree.body:
    if isinstance(statement, ast.Assign):
        for target in statement.targets:
            if isinstance(target, ast.Name) and target.id in ['PUBLISHED','PRODUCTION_LOG10']:
                values[target.id] = ast.literal_eval(statement.value)
u, th, pb = values['PUBLISHED']
conversion = math.log(10)/(math.log(2)/4.468-math.log(2)/14.05)
rows = []
for rho in [-1,0,1]:
    var = u[1]**2+th[1]**2-2*rho*u[1]*th[1]
    rows.append({'assumed_U_Th_error_correlation':rho,
                 'log_U_Th_sigma_dex':math.sqrt(var),
                 'measurement_only_age_sigma_gyr':conversion*math.sqrt(var)})
assert abs(rows[0]['log_U_Th_sigma_dex']-.16)<1e-12
assert abs(rows[-1]['log_U_Th_sigma_dex']-.06)<1e-12
variance_u_th = u[1]**2+th[1]**2
variance_pb_th = pb[1]**2+th[1]**2
cov = th[1]**2
assert abs(variance_u_th+variance_pb_th-2*cov-(u[1]**2+pb[1]**2))<1e-12
result = {'kind':'published_anchor_algebra_not_new_empirical_score',
          'source':'analysis/lead-mixed-age-bounds.py', 'source_sha256':hashlib.sha256(raw).hexdigest(),
          'derived_log10_ratios':{'U_Th':u[0]-th[0],'Pb_Th':pb[0]-th[0]},
          'independent_element_error_covariance_dex2':[[variance_u_th,cov],[cov,variance_pb_th]],
          'correlation_sensitivity':rows,
          'historical_production_bracket_width_age_sensitivity_gyr':[
              {'log10_initial_U_Th_interval':interval,'full_age_width_gyr':conversion*(interval[1]-interval[0])}
              for interval in values['PRODUCTION_LOG10']],
          'limits':['Quoted errors are not an observed joint covariance',
                    'Production brackets are historical sensitivity scenarios, not measured yields',
                    'Pb is elemental total, not a pure radiogenic daughter isotope',
                    'No external tables reproduced; no new abundance likelihood fitted']}
print(json.dumps(result,indent=2))
