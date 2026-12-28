"""P-0102 calibration of synthetic oxygen intervals with disjoint model parents."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-oxygen-interval-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
FAMILIES = ("single", "common_screen_mixture", "differential_screen_mixture")



def helper(filename):
    from importlib.util import module_from_spec, spec_from_file_location
    import sys

    spec = spec_from_file_location(filename.removesuffix(".py"), ROOT / "analysis" / filename)
    module = module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def split_native_parents(coordinates, rng):
    halves = ([], [])
    for metallicity in np.unique(coordinates[:, 0]):
        subgroup = np.flatnonzero(coordinates[:, 0] == metallicity)
        order = rng.permutation(subgroup)
        for group, items in zip(halves, np.array_split(order, 2)):
            group.extend(items.tolist())
    return tuple(np.asarray(group) for group in halves)


def mixed_log_flux(op, first, second, weights, differential=False):
    first = first - first[0]
    second = second - second[0]
    if differential:
        second = op.forward_attenuation(second, .15, 0)
    return np.log10(weights[0] * np.power(10, first) + weights[1] * np.power(10, second))


def profile(model_ratio, values, sigmas, model_index, oh_axis):
    use = np.isfinite(sigmas) & (sigmas > 0) & (np.arange(len(sigmas)) < 7)
    model = model_ratio[:, use] / sigmas[use]
    target = values[use] / sigmas[use]
    denom = np.sum(model ** 2, axis=1)
    dot = np.maximum(0, model @ target)
    chi2 = np.maximum(0, target @ target - dot ** 2 / denom)
    costs = np.full(len(oh_axis), np.inf)
    np.minimum.at(costs, model_index, chi2)
    minimum = np.min(costs)
    points = oh_axis[np.abs(costs - minimum) <= 1e-10]
    included = oh_axis[costs <= minimum + 1]
    return np.array([np.median(points), included[0], included[-1]])


def generate(field_errors, coordinates, source_rows, grid, prepared, op, rng):
    native = coordinates[source_rows].copy()
    native[:, 0] = prepared["heldout_indices"][native[:, 0]]
    oh = grid["oh"][native[:, 0]]
    flux = np.log10(grid["flux"][tuple(native.T)])
    n = len(field_errors)
    singles = rng.choice(len(native), size=n, replace=len(native) < n)
    pairs = np.array([(i, j) if oh[i] < oh[j] else (j, i)
                      for i, j in itertools.combinations(range(len(native)), 2)
                      if abs(oh[i] - oh[j]) >= .25 - 1e-12], dtype=int)
    indices = rng.choice(len(pairs), size=n, replace=False)
    pairs = pairs[indices]
    dust = rng.choice(op.EBV_VALUES, n)
    nii = rng.choice(op.NII_SHIFTS_DEX, n)
    noise = rng.normal(size=(n, 9))
    cases = {family: [] for family in FAMILIES}
    true = {family: [] for family in FAMILIES}
    for i, ((lo, hi), single) in enumerate(zip(pairs, singles)):
        weights = op.MIX_WEIGHTS[i % len(op.MIX_WEIGHTS)]
        logs = (
            flux[single],
            mixed_log_flux(op, flux[lo], flux[hi], weights),
            mixed_log_flux(op, flux[lo], flux[hi], weights, differential=True),
        )
        mean_oh = op.mix_linear_oxygen(float(oh[lo]), float(oh[hi]), weights)
        for family, log_flux, target in zip(FAMILIES, logs, (oh[single], mean_oh, mean_oh)):
            thick = op.forward_attenuation(log_flux, dust[i], nii[i])
            ideal = 30 * np.power(10, thick - thick[0])
            cases[family].append(ideal + field_errors[i] * noise[i])
            true[family].append(target)
    counts = {"unique_single_zone_parents": len(set(singles)), "distinct_mixture_pairs": len(pairs),
              "unique_mixture_parents": len(np.unique(pairs))}
    return cases, {family: np.asarray(values) for family, values in true.items()}, counts


def calibration_radius(point, target):
    errors = np.sort(np.abs(point - target))
    rank = int(np.ceil((len(errors) + 1) * .8))
    if rank > len(errors):
        raise ValueError("calibration family is too small")
    return float(errors[rank - 1])


def summarize(lo, hi, target):
    width = hi - lo
    score = width + 10 * (np.maximum(lo - target, 0) + np.maximum(target - hi, 0))
    return {"coverage": float(np.mean((lo <= target) & (target <= hi))),
            "mean_width_dex": float(np.mean(width)), "mean_interval_score_dex": float(np.mean(score))}


def score(pins):
    previous = helper("jades-shaped-photoionization.py")
    jades = helper("jades-oxygen-line-support.py")
    op = helper("nebular-oxygen-observation-operator.py")
    error_ratios, coverage = previous.noise_design(previous.build_roster(
        previous.load_error_tables(DATA / previous.FITS_FILE, jades), jades))
    if any(row["selected"] != 48 for row in coverage):
        return {"protocol": "P-0102", "status": "blocked_by_noise_design_support", "coverage": coverage}
    grid = op.read_native_grid(op.GRID_PATH)
    prepared = op.build_training_fit_grid(grid)
    candidates = op.candidate_models(prepared)
    model_flux = np.power(10, candidates["log_flux"] - candidates["log_flux"][:, :1])
    rng = np.random.Generator(np.random.PCG64(10237))
    coords = prepared["heldout_valid_local"]
    halves = split_native_parents(coords, rng)
    if np.intersect1d(*halves).size:
        raise ValueError("field parent sets intersect")
    recovered = {}
    radii = {}
    for field_index, field in enumerate(("GN", "GS")):
        errors = error_ratios[field_index * 96:(field_index + 1) * 96]
        if len(errors) != 96:
            raise ValueError("field errors misaligned")
        cases, truth, counts = generate(errors, coords, halves[field_index], grid, prepared, op, rng)
        estimates = {family: np.array([profile(model_flux, values, sigmas, candidates["oh_index"],
                                               candidates["fit_oh"]) for values, sigmas in zip(cases[family], errors)])
                     for family in FAMILIES}
        recovered[field] = (estimates, truth, counts)
        radii[field] = {family: calibration_radius(estimates[family][:, 0], truth[family])
                        for family in FAMILIES[:2]}
    field_results = {}
    gate_coverages = []
    gains = []
    for field, (estimates, truth, counts) in recovered.items():
        opposite = "GN" if field == "GS" else "GS"
        comparisons = {}
        for family in FAMILIES:
            point, lo, hi = estimates[family].T
            target = truth[family]
            standard = summarize(lo, hi, target)
            calibrated = {donor: summarize(point - width, point + width, target)
                          for donor, width in radii[opposite].items()}
            comparisons[family] = {"raw_profile": standard, "calibration_results": calibrated,
                                   "median_signed_point_error_dex": float(np.median(point - target))}
            if family in FAMILIES[:2]:
                matched = calibrated[family]
                gate_coverages.append(matched["coverage"])
                gains.append(standard["mean_interval_score_dex"] - matched["mean_interval_score_dex"])
        field_results[field] = {"source_counts": counts, "donor_field": opposite, "results": comparisons}
    gate = all(.72 <= value <= .88 for value in gate_coverages) and sum(gain > 0 for gain in gains) >= 3
    return {"protocol": "P-0102", "status": "scored", "source_pins": pins, "observed_flux_read": False,
            "source_partition_sizes": [len(half) for half in halves], "opposite_field_donor_radii": radii,
            "results_by_field": field_results, "matched_family_interval_score_gains": gains,
            "matched_family_coverages": gate_coverages, "nominal_coverage_and_proper_score_gate": gate}


def check(test_op):
    points = np.arange(10.)
    assert calibration_radius(points, np.zeros(10)) == 8
    interval = summarize(np.array([0., 0.]), np.array([1., 1.]), np.array([2., .5]))
    assert interval == {"coverage": .5, "mean_width_dex": 1., "mean_interval_score_dex": 6.}
    coords = np.array([[i, j, 0] for i in range(3) for j in range(4)])
    first, second = split_native_parents(coords, np.random.default_rng(16))
    assert len(first) == len(second) == 6 and not np.intersect1d(first, second).size
    a, b = np.zeros(9), np.log10(np.ones(9) * 20)
    mix = mixed_log_flux(test_op, a, b, (.25, .75))
    assert np.allclose(mix, 0)
    patch = mixed_log_flux(test_op, a, b, (.25, .75), differential=True)
    assert np.all(patch < 0) and np.all(patch > np.log10(.25))
    known = profile(np.array([[1., 1.], [1., 2.]]), np.array([3., 6.]), np.ones(2),
                    np.array([0, 1]), np.array([7., 8.]))
    assert np.array_equal(known, [8, 8, 8])
    return 6


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    checks = check(helper("nebular-oxygen-observation-operator.py"))
    if not args.score:
        print(f"{checks} synthetic assertions passed")
        return
    start = perf_counter()
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    result = score(pins)
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
