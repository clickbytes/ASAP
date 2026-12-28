"""Independent discretized LP checks of the exact cone-envelope integrals.

Synthetic software validation only. The RNG controls numerical constraint
instances; it is not a preregistered scientific prediction or held-out test.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.sparse import lil_matrix


HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("history_bounds", HERE / "history_bounds.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def compare_saved(saved, current, key="root"):
    if isinstance(saved, dict):
        assert saved.keys() == current.keys(), key
        for field in saved:
            compare_saved(saved[field], current[field], key + "." + field)
    elif isinstance(saved, list):
        assert len(saved) == len(current), key
        for i, (a, b) in enumerate(zip(saved, current)):
            compare_saved(a, b, key + f"[{i}]")
    elif isinstance(saved, float):
        assert math.isclose(saved, current, rel_tol=1e-10, abs_tol=1e-14), key
    else:
        assert saved == current, key


def lp_bounds(times, lower, upper, cap, global_max, resolution):
    grid = np.unique(np.concatenate((np.linspace(times[0], times[-1], resolution + 1), times)))
    dt = np.diff(grid)
    n = len(grid)
    cost = np.zeros(n)
    cost[:-1] += dt / 2
    cost[1:] += dt / 2
    matrix = lil_matrix((2 * (n - 1), n))
    bound = np.repeat(cap * dt, 2)
    for i in range(n - 1):
        matrix[2 * i, i], matrix[2 * i, i + 1] = -1, 1
        matrix[2 * i + 1, i], matrix[2 * i + 1, i + 1] = 1, -1
    boxes = [(0, global_max) for _ in grid]
    for t, lo, hi in zip(times, lower, upper):
        i = int(np.searchsorted(grid, t))
        boxes[i] = (max(0, lo), min(global_max, hi))
    options = {"dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9}
    results = [linprog(sign * cost, A_ub=matrix.tocsr(), b_ub=bound,
                       bounds=boxes, method="highs", options=options) for sign in (1, -1)]
    assert all(result.success for result in results)
    # Any Lipschitz function's trapezoid error is bounded on each interval by
    # K*dt^2/4, so the LP approximations have this conservative integral gap.
    error_bound = cap * float(np.sum(dt * dt)) / 4
    return results[0].fun, -results[1].fun, error_bound


def validate():
    rng = np.random.default_rng(2026122804)
    results = []
    for case in range(24):
        times = np.concatenate(([0.], np.sort(rng.uniform(.02, .98, 3)), [1.]))
        values = rng.uniform(.1, .9, len(times))
        cap = float(max(abs(np.diff(values)) / np.diff(times)) * 1.2)
        errors = rng.uniform(0, .08, len(times))
        lower, upper = values - errors, values + errors
        exact = module.lipschitz_snapshot_bounds(times, lower, upper, cap, 1)
        low, high, gap = lp_bounds(times, lower, upper, cap, 1, 250)
        assert exact[0] <= low + 1e-8
        assert exact[1] >= high - 1e-8
        assert low - exact[0] <= gap + 1e-8
        assert exact[1] - high <= gap + 1e-8
        results.append({"case": case, "rate_derivative_cap": cap,
                        "exact_integral_bounds": exact,
                        "lp_integral_bounds": [low, high],
                        "maximum_lp_gap": max(low - exact[0], exact[1] - high),
                        "certified_discretization_error_bound": gap})
    # Reproduce the saved research product in memory, keeping its bytes fixed.
    saved = json.loads((HERE / "history-bounds.json").read_text(encoding="utf-8"))
    current = module.calculate()
    compare_saved(saved, current)
    return {"status": "synthetic software check, not independent scientific validation",
            "method": "independent scipy HiGHS linear programs on 250-interval meshes plus snapshot knots",
            "seed": 2026122804, "cases": len(results),
            "maximum_lp_gap": max(row["maximum_lp_gap"] for row in results),
            "all_gaps_within_lipschitz_trapezoid_bound": True,
            "saved_research_product_reproduced": True,
            "saved_replay_tolerance": {"relative": 1e-10, "absolute": 1e-14, "counts_and_strings": "exact"},
            "environment": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
            "history_bounds_source_sha256_after_crlf_to_lf": hashlib.sha256((HERE / "history_bounds.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
            "cases_detail": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = json.dumps(validate(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
