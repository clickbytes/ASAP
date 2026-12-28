"""Synthetic P-0135. Dimensionless inventories in initial parent units."""
import json
import math
import time

import numpy as np
from scipy.optimize import brentq, linprog

A = math.log(2) / 4.468
P = 4.468 / 0.704
R = 0.08 / 0.1


def envelope(y, s):
    """y is closed slow survival. Additional slow inventory u has unit source cap."""
    u = s - y
    if u < -1e-12 or u > 1 + 1e-12 or not 0 <= y <= 1:
        raise ValueError("impossible slow inventory")
    u = min(1.0, max(0.0, u))
    return y ** P + u * max(y, u) ** (P - 1), y ** P + u


def intervals(s):
    if not 0 < s <= 2:
        return []
    lo, hi = max(0., s-1), min(1., s)
    mid = s/2
    lower = lambda y: envelope(y, s)[0] - R*s
    upper = lambda y: envelope(y, s)[1] - R*s
    if lower(mid) > 1e-13:
        return []
    if lower(lo) > 0:
        lo = brentq(lower, lo, mid)
    if lower(hi) > 0:
        hi = brentq(lower, mid, hi)
    # Upper is convex with a unique stationary point; exclude its open negative region.
    pivot = max(lo, min(hi, P ** (-1/(P-1))))
    pieces = []
    if upper(pivot) >= -1e-13:
        pieces.append((lo, hi))
    else:
        if upper(lo) >= 0:
            pieces.append((lo, brentq(upper, lo, pivot)))
        if upper(hi) >= 0:
            pieces.append((brentq(upper, pivot, hi), hi))
    return [[-math.log(b)/A, -math.log(a)/A if a else None]
            for a, b in reversed(pieces) if b > 0]


def verify_witness(y, s, f):
    low, high = envelope(y, s)
    assert low - 1e-10 <= f <= high + 1e-10
    u, z = max(0, s-y), max(y, s-y)
    w = (f-low)/(high-low) if high-low > 1e-12 else 0
    q1 = (1-w)*u/z if z else 0
    q2 = w*u
    assert min(q1, q2) >= -1e-9 and q1+q2 <= 1+1e-9
    assert abs(y + q1*z + q2 - s) < 1e-9
    assert abs(y**P + q1*z**P + q2 - f) < 1e-9


def checks():
    assert intervals(0) == intervals(2.1) == intervals(2) == []
    assert envelope(1, 1.4) == (1.4, 1.4)
    for y in (.1, .5, .99):
        assert envelope(y, y) == (y**P, y**P)
    for args in ((.5, .2), (.4, 1.5)):
        try:
            envelope(*args)
        except ValueError:
            continue
        raise AssertionError("impossible inventory accepted")
    errors = []
    for t in (0., .5, 5., 10., 15.):
        y = math.exp(-A*t)
        z = np.exp(-A*np.linspace(0, t, 257))
        for u in (0., .05, .25, .6, .9, 1.):
            s = y+u
            bounds = envelope(y, s)
            for sign, f in zip((1, -1), bounds):
                verify_witness(y, s, f)
                lp = linprog(sign*z**P, A_ub=[np.ones(len(z))], b_ub=[1.],
                             A_eq=[z], b_eq=[u], method="highs")
                assert lp.success
                gap = lp.fun + sign*(y**P - f)
                assert gap >= -1e-7
                errors.append(abs(gap))
    rows = []
    for s in (.8, 1.15, 1.7):
        spans = intervals(s)
        for t0, t1 in spans:
            for t in (t0, t1 if t1 is not None else t0+100):
                verify_witness(math.exp(-A*t), s, R*s)
        for t in np.linspace(0, 30, 3001):
            y = math.exp(-A*t)
            ok = y <= s <= y+1
            if ok:
                low, high = envelope(y, s)
                ok = low <= R*s <= high
            assert ok == any(a <= t and (b is None or t <= b) for a,b in spans)
        rows.append(dict(slow_inventory=s, allowed_proper_gyr=spans))
    return dict(protocol="P-0135", synthetic=True, final_ratio=.08,
                cases=rows, null_endpoint="unbounded by this model",
                lp_checks=len(errors), max_absolute_grid_gap=max(errors),
                membership_checks=9003)


if __name__ == "__main__":
    start = time.perf_counter()
    result = checks()
    result["runtime_seconds"] = time.perf_counter()-start
    print(json.dumps(result, indent=2, allow_nan=False))
