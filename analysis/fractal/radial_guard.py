#!/usr/bin/env python3
"""Exploratory counterexamples: a local center estimate is not evidence of radial symmetry."""
import json
import numpy as np
from scan import inverse_center


def diagnostic(x, grad, hess):
    n = len(x)
    u = grad / np.linalg.norm(grad)
    P = np.eye(n) - np.outer(u, u)
    lam = np.trace(P @ hess @ P) / (n - 1)
    scale = np.linalg.norm(hess)
    return {
        'center': inverse_center(x, grad, hess).tolist(),
        'tangent_anisotropy': float(np.linalg.norm(P @ hess @ P - lam * P) / scale),
        'mixed_curvature': float(np.linalg.norm(P @ hess @ u) / scale),
    }


def main():
    cases = []
    tests = 0
    for n in range(3, 7):
        x = np.arange(1, n + 1, dtype=float)
        radial = diagnostic(x, 2 * x, 2 * np.eye(n))
        assert np.linalg.norm(radial['center']) < 1e-12
        assert max(radial['tangent_anisotropy'], radial['mixed_curvature']) < 1e-12
        tests += 2
        # An ellipsoid has no spherical symmetry; the inverse still returns a number.
        B = np.diag(np.arange(1, n + 1, dtype=float))
        ellipsoid = diagnostic(x, 2 * B @ x, 2 * B)
        assert np.linalg.norm(ellipsoid['center']) > 0.1
        assert max(ellipsoid['tangent_anisotropy'], ellipsoid['mixed_curvature']) > 0.01
        tests += 2
        # Add a nonradial cubic whose first two derivatives vanish at this point.
        # It is indistinguishable from the sphere to second order at x, but not nearby.
        v = np.eye(n)[1]
        anchor = x.copy()
        def nonradial(y):
            s = (y - anchor) @ v
            return diagnostic(y, 2 * y + 3 * s**2 * v, 2 * np.eye(n) + 6 * s * np.outer(v, v))
        local = nonradial(x)
        displaced = nonradial(x + v)
        assert np.allclose(local['center'], radial['center'])
        assert max(local['tangent_anisotropy'], local['mixed_curvature']) < 1e-12
        assert np.linalg.norm(displaced['center']) > 0.1
        assert max(displaced['tangent_anisotropy'], displaced['mixed_curvature']) > 0.01
        tests += 4
        cases.append({'n': n, 'radial': radial, 'ellipsoid': ellipsoid,
                      'nonradial_same_local_derivatives': local, 'nonradial_displaced': displaced})
    print(json.dumps({'scope': 'synthetic exact-derivative controls, not astronomical data',
                      'assertions': tests, 'cases': cases}, indent=2))


if __name__ == '__main__':
    main()
