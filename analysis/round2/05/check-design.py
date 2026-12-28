"""Exact-rational oracle for the floating-point stencil design audit (stdlib only)."""
import json
import math
import sys
from fractions import Fraction as F


def inverse(matrix):
    n = len(matrix)
    augmented = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for k in range(n):
        pivot = next(i for i in range(k, n) if augmented[i][k])
        augmented[k], augmented[pivot] = augmented[pivot], augmented[k]
        scale = augmented[k][k]
        augmented[k] = [v / scale for v in augmented[k]]
        for i in range(n):
            if i != k:
                scale = augmented[i][k]
                augmented[i] = [x - scale * y for x, y in zip(augmented[i], augmented[k])]
    return [row[n:] for row in augmented]


def points(h):
    samples = [(F(0), F(0), F(0))]
    for i in range(3):
        for sign in (1, -1):
            samples.append(tuple(h * sign if k == i else F(0) for k in range(3)))
        for j in range(i):
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                samples.append(tuple(h * (si * (k == i) + sj * (k == j)) for k in range(3)))
    return samples


def basis(point, kind):
    x, y, z = point
    if kind == "full":
        return [F(1), x, y, z, x*x/2, y*y/2, z*z/2, x*y, x*z, y*z]
    if kind == "iso":
        return [F(1), x, y, z, (x*x+y*y+z*z)/2]
    return [F(1), x*x/2, y*y/2, z*z/2, x*y, x*z, y*z,
            x**4, y**4, z**4, x*x*y*y, x*x*z*z, y*y*z*z,
            x*y*(x*x+y*y), x*z*(x*x+z*z), y*z*(y*y+z*z)]


outer = [[F(i*j, 14) for j in (1, 2, 3)] for i in (1, 2, 3)]
target_hessian = [(1-outer[i][i])/2 for i in range(3)] + [-outer[0][1], -outer[0][2], -outer[1][2]]


def weights(samples, kind, hessian_target=None):
    hessian_target = target_hessian if hessian_target is None else hessian_target
    design = [basis(point, kind) for point in samples]
    target = ([F(0)]*4 + hessian_target if kind == "full" else
              [F(0)]*4+[F(1)] if kind == "iso" else
              [F(0)]+hessian_target+[F(0)]*9)
    gram = [[sum(row[i]*row[j] for row in design) for j in range(len(target))] for i in range(len(target))]
    inv = inverse(gram)
    coefs = [sum(x*y for x,y in zip(row,target)) for row in inv]
    return [sum(x*y for x,y in zip(row,coefs)) for row in design]


report = json.load(open(sys.argv[1], encoding="utf-8-sig"))
lookup = {row["name"]: row for row in report["rows"]}
output = []
for name, spacings, kind in (
    ("full-quadratic-0.7", (F(1),), "full"),
    ("isotropic-quadratic-0.7", (F(1),), "iso"),
    ("full-quadratic-two-scales", (F(1),F(2)), "full"),
    ("quartic-unbiased-two-scales", (F(1),F(2)), "quartic"),
):
    samples = [point for spacing in spacings for point in points(spacing)]
    stencil_weights = weights(samples, kind)
    coefficient = sum(w*w for w in stencil_weights)
    quartic = sum(w*sum(x*x for x in point)**2 for w, point in zip(stencil_weights, samples))
    row = lookup[name]
    assert math.isclose(float(coefficient), row["variance_coefficient_at_reference_h"], rel_tol=1e-10)
    assert math.isclose(float(quartic)*.7**2, row["responses"]["centered-radial-quartic"], rel_tol=1e-10, abs_tol=1e-10)
    output.append({"design":name,"exact_variance_coefficient":str(coefficient),"exact_unit_h_quartic_response":str(quartic)})
axis_weights = weights(points(F(1)), "full", [F(0),F(1,2),F(1,2),F(0),F(0),F(0)])
diagonal_weights = weights(points(F(1)), "full", [F(1,3)]*3 + [F(-1,3)]*3)
axis_variance = sum(w*w for w in axis_weights)
diagonal_variance = sum(w*w for w in diagonal_weights)
coefficient_b = (axis_variance-diagonal_variance)*F(3,2)
coefficient_a = axis_variance-coefficient_b
assert coefficient_a == F(113,168)
assert coefficient_b == F(1,24)
print(json.dumps({"scope":"exact rational synthetic oracle; no Monte Carlo","design_checks":len(output),"rows":output,
                  "fine_full_quadratic_variance_identity":{"A":str(coefficient_a),"B":str(coefficient_b),
                      "form":"sigma^2/h^4 * (A+B*sum(u_i^4))"}},indent=2))
