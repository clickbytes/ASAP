"""Independent proper-time geodesic ODE check of the stationary example."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


HERE = Path(__file__).resolve().parent


def calculate():
    saved = json.loads((HERE / "static-orbit-bound.json").read_text(encoding="utf-8"))
    inputs, orbit = saved["inputs"], saved["orbit"]
    A, e = inputs["compactness_A_GM_over_ac2"], inputs["eccentricity"]
    j2, energy = orbit["dimensionless_angular_momentum_squared_j2"], orbit["energy_E"]
    binding = A * (1 - e * e - 4 * A) / (1 - e * e - A * (3 + e * e))
    energy_minus_one = -binding / (1 + energy)
    mu = orbit["mean_fractional_rate_loss"]
    a_over_c_gyr = inputs["a_kpc"] * 3.0856775814913673e16 / 299792.458 / (365.25 * 86400 * 1e9)
    scale = a_over_c_gyr / math.sqrt(A)

    # Independent equation of radial motion, differentiated from the effective
    # potential. q=sqrt(A)*tau*c/a and yloss=sqrt(A)*(t-tau)*c/a.
    def rhs(q, state):
        x, radial_velocity, accumulated_loss = state
        acceleration = -1 / x ** 2 + (j2 / A) / x ** 3 - 3 * j2 / x ** 4
        clock_loss = (energy_minus_one + 2 * A / x) / (1 - 2 * A / x)
        return radial_velocity, acceleration, clock_loss

    def apocentre(q, state):
        return state[1]

    apocentre.direction = -1
    apocentre.terminal = True

    def mean_crossing(q, state):
        x = state[0]
        instantaneous_loss = (energy_minus_one + 2 * A / x) / energy
        return instantaneous_loss - mu

    mean_crossing.direction = -1
    mean_crossing.terminal = False
    solution = solve_ivp(rhs, (0, 20), [1 - e, 0, 0], method="DOP853",
                         rtol=2e-11, atol=[1e-12, 1e-12, 1e-16],
                         events=[apocentre, mean_crossing], max_step=.1)
    assert solution.success
    assert len(solution.t_events[0]) == len(solution.t_events[1]) == 1
    q_end = solution.t_events[0][0]
    x_end, _, loss_end = solution.y_events[0][0]
    assert math.isclose(x_end, 1 + e, rel_tol=1e-9)
    coordinate_period = 2 * scale * (q_end + loss_end)
    proper_period = 2 * scale * q_end
    loss_years = 2 * scale * loss_end * 1e9
    q_cross = solution.t_events[1][0]
    loss_cross = solution.y_events[1][0][2]
    phase_bound_years = 2 * scale * (loss_cross - mu * (q_cross + loss_cross)) * 1e9
    assert math.isclose(coordinate_period, orbit["radial_period_gyr"], rel_tol=1e-9)
    assert math.isclose(proper_period, orbit["proper_time_per_radial_period_gyr"], rel_tol=1e-9)
    assert math.isclose(loss_years, orbit["loss_per_radial_period_years"], rel_tol=1e-9)
    assert math.isclose(phase_bound_years, orbit["phase_primitive_range_bound_years"], rel_tol=1e-9)
    x, p = solution.y[:2]
    conserved_energy_squared = A * p * p + (1 - 2 * A / x) * (1 + j2 / x ** 2)
    maximum_energy_residual = float(np.max(np.abs(conserved_energy_squared - energy * energy)))
    assert maximum_energy_residual < 5e-14
    return {"status": "independent ODE software formulation; same analyst and same exact synthetic constants",
            "method": "DOP853 proper-time radial equation with apocentre and mean-clock-rate events",
            "accepted_steps": len(solution.t) - 1,
            "relative_comparison_tolerance": 1e-9,
            "ode_radial_period_gyr": coordinate_period,
            "ode_proper_period_gyr": proper_period,
            "ode_loss_per_period_years": loss_years,
            "ode_phase_range_bound_years": phase_bound_years,
            "quadrature_loss_per_period_years": orbit["loss_per_radial_period_years"],
            "quadrature_phase_range_bound_years": orbit["phase_primitive_range_bound_years"],
            "maximum_conserved_energy_squared_residual": maximum_energy_residual,
            "all_comparisons_pass": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = json.dumps(calculate(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
