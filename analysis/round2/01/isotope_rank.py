"""Deterministic local identifiability identities, not an observational fit."""
import json
import math
import numpy as np


def main():
    # Historical repository anchors, not a new nuclear-data evaluation.
    lu, lt, lr = [math.log(2)/t for t in (4.468, 14.05, 42.3)]
    charge = math.log(2)/32.9 - lr/1e9  # excess hazard per bare-ion year
    cases = {
        'two_ratios_independent_production_age_charge': [[1,0,-lu,0],[0,1,-lr,-charge]],
        'two_ratios_shared_production_age_charge': [[1,-lu,0],[1,-lr,-charge]],
        'u_th_shared_production_known_charge': [[1,-lu],[1,-lt]],
        'u_th_re_one_shared_production_age_charge': [[1,-lu,0],[1,-lt,0],[1,-lr,-charge]],
        'u_th_re_independent_production_age_charge': [[1,0,0,-lu,0],[0,1,0,-lt,0],[0,0,1,-lr,-charge]],
    }
    out = {}
    for name, rows in cases.items():
        a = np.array(rows)
        rank = int(np.linalg.matrix_rank(a))
        _, _, vh = np.linalg.svd(a, full_matrices=True)
        null = vh[rank:]
        assert np.max(np.abs(a @ null.T), initial=0) < 1e-12
        out[name] = {'observations': a.shape[0], 'parameters': a.shape[1],
                     'rank': rank, 'nullity': a.shape[1]-rank,
                     'matrix': rows, 'null_vectors': null.tolist()}
    assert [v['nullity'] for v in out.values()] == [2,1,0,0,2]
    # Synthetic 0.1 dex independent log-abundance errors, common stable D.
    c = np.array([[.02,.01],[.01,.02]])
    contrast = np.array([1.,-1.])
    var = float(contrast @ c @ contrast)
    assert abs(var-.02) < 1e-14
    conversion = math.log(10)/(lu-lt)
    # Algebraic common-denominator closure, not a third independent clock.
    b = np.array([[1,0,-1],[0,1,-1],[1,-1,0]])
    assert np.linalg.matrix_rank(b) == 2
    print(json.dumps({'kind':'analytic_rank_and_stipulated_uncertainty',
        'units': {'age':'Gyr','bare_exposure':'year','ratios':'natural log; synthetic errors in dex'},
        'cases':out, 'three_pairwise_ratios_rank':2,
        'synthetic_shared_denominator_covariance_dex2':c.tolist(),
        'u_th_age_gyr_per_dex':conversion,
        'synthetic_u_th_age_sigma_gyr_measurement_only':math.sqrt(var)*conversion,
        'production_ratio_sigma_0p1_dex_age_sigma_gyr':.1*conversion,
        're_neutral_gyr_equivalent_bare_years':lr/charge,
        'limits':['No measured abundance or age fitted','Common production response is an assumption, not an empirical fact',
                  'Charge exposure is an integrated two-state hazard, not a recovered history',
                  'Numerical condition numbers depend on parameter units; rank does not']},indent=2))


if __name__ == '__main__':
    main()
