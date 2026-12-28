"""P-0101 evaluate simulated oxygen recovery with a pinned JADES error design."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/jades-shaped-photoionization-input-hashes.json"
DATA = ROOT / ".git/asap-session-inputs"
FITS_FILE = "jades-dr4-combined.fits"
FOUR = np.array([0, 1, 2, 3])
ARMS = {"four": FOUR, "seven": np.arange(7), "nine": np.arange(9)}
CONTRASTS = (("four", "seven"), ("seven", "nine"))
PER_CELL = 48
FLUX_ERROR_COLUMNS = (
    "HBaB_4861_flux_err", "HBaA_6563_flux_err", "O3_5007_flux_err",
    "N2_6584_flux_err", "O2_3727_flux_err", "S2_6718_flux_err",
    "S2_6732_flux_err", "O3_4363_flux_err", "Ne3_3869_flux_err",
)


def load_helper(filename):
    spec = importlib.util.spec_from_file_location(filename.removesuffix(".py"), ROOT / "analysis" / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def load_error_tables(path, jades):
    from astropy.io import fits

    jades.schema_only(path)
    with fits.open(path, mode="readonly", memmap=True) as hdus:
        selected = {
            "Obs_info": jades.expected_columns()["Obs_info"],
            jades.APERTURES[0]: ("Unique_ID", "NIRCam_DR5_ID", *FLUX_ERROR_COLUMNS),
            jades.APERTURES[1]: ("Unique_ID", "NIRCam_DR5_ID"),
        }
        return {name: {column: hdus[name].data[column].copy() for column in columns}
                for name, columns in selected.items()}


def build_roster(tables, jades):
    mappings = {}
    repeated = set()
    for name, table in tables.items():
        mappings[name], duplicates = jades.P0073.unambiguous_index(table["Unique_ID"])
        repeated.update(duplicates)
    metadata = tables["Obs_info"]
    fields = [jades.clean_text(value) for value in metadata["Field"]]
    parents = metadata["NIRCam_DR5_ID"]
    parent_counts = Counter((field, int(id_)) for field, id_ in zip(fields, parents) if int(id_) > 0)
    cases = {(field, zbin): [] for field in jades.FIELDS for zbin in ("low", "middle")}
    possible = set.intersection(*(set(index) for index in mappings.values())) - repeated
    for uid in possible:
        row = mappings["Obs_info"][uid]
        field, parent = fields[row], int(parents[row])
        zbin = jades.redshift_bin(float(metadata["z_Spec"][row]))
        if (field, zbin) not in cases or parent <= 0 or parent_counts[(field, parent)] != 1:
            continue
        if jades.clean_text(metadata["z_Spec_flag"][row]) not in ("A", "B"):
            continue
        for aperture in jades.APERTURES:
            if int(tables[aperture]["NIRCam_DR5_ID"][mappings[aperture][uid]]) != parent:
                raise ValueError(f"{aperture} counterpart fields disagree with Obs_info")
        aperture = jades.APERTURES[0]
        index = mappings[aperture][uid]
        errors = np.array([float(tables[aperture][line][index]) for line in FLUX_ERROR_COLUMNS])
        valid = np.isfinite(errors) & (errors > 0)
        if not np.all(valid[FOUR]):
            continue
        ratio = np.full(9, np.nan)
        ratio[valid] = errors[valid] / errors[0]
        cases[(field, zbin)].append((hashlib.sha256(f"P-0101:{uid}".encode("utf-8")).hexdigest(), ratio))
    return cases


def noise_design(cases):
    metadata = []
    ratios = []
    for (field, zbin), available in sorted(cases.items()):
        selected = sorted(available, key=lambda row: row[0])[:PER_CELL]
        values = np.asarray([item[1] for item in selected]).reshape(-1, 9)
        valid = np.isfinite(values)
        ratios.extend(values)
        patterns = Counter("".join(map(str, row.astype(int))) for row in valid)
        quantiles = {}
        for label, good, levels in zip(FLUX_ERROR_COLUMNS, valid.T, values.T):
            quantiles[label] = np.quantile(levels[good], [.10, .50, .90]).tolist() if np.any(good) else None
        metadata.append({"field": field, "redshift_bin": zbin, "base_error_supported": len(available),
                         "selected": len(selected), "line_availability_patterns": dict(patterns),
                         "error_ratio_p10_p50_p90": quantiles})
    return np.asarray(ratios), metadata


def profile_fit(values, sigmas, models, model_oh_index, oh_axis, indices):
    model = models[:, indices] / sigmas[indices]
    target = values[indices] / sigmas[indices]
    norm2 = np.sum(model ** 2, axis=1)
    dot = np.maximum(0, model @ target)
    chi2 = np.maximum(0, target @ target - dot ** 2 / norm2)
    profile = np.full(len(oh_axis), np.inf)
    np.minimum.at(profile, model_oh_index, chi2)
    fit_min = np.min(profile)
    tied = oh_axis[np.abs(profile - fit_min) <= 1e-10]
    supported = oh_axis[profile <= fit_min + 1]
    return np.median(tied), float(supported[-1] - supported[0])


def experiment(dataset, ratios, noise, candidates, snr):
    true_flux = snr * np.power(10, dataset["noiseless"] - dataset["noiseless"][:, :1])
    model_logs = candidates["log_flux"]
    models = np.power(10, model_logs - model_logs[:, :1])
    y = true_flux + noise * ratios
    true_oh = dataset["true_oh"]
    fits = {label: [] for label in ARMS}
    removed = {label: [] for label in ARMS}
    for values, sigmas in zip(y, ratios):
        valid = np.isfinite(sigmas) & (sigmas > 0)
        detected = valid & (values >= 5 * sigmas)
        for label, all_indices in ARMS.items():
            kept = all_indices[valid[all_indices]]
            full = profile_fit(values, sigmas, models, candidates["oh_index"], candidates["fit_oh"], kept)
            fits[label].append(full)
            selected = all_indices[detected[all_indices]]
            reduced = (profile_fit(values, sigmas, models, candidates["oh_index"], candidates["fit_oh"], selected)
                       if len(selected) >= 4 and selected[0] == 0 else (np.nan, np.nan))
            removed[label].append(reduced)

    def loss(estimate, truth):
        residual = estimate[:, 0] - truth
        return {"cases": len(truth), "mae_dex": float(np.mean(np.abs(residual))),
                "median_bias_dex": float(np.median(residual)),
                "median_profile_span_dex": float(np.median(estimate[:, 1]))} if len(truth) else {"cases": 0}

    kept_primary = {label: loss(np.array(estimate), true_oh) for label, estimate in fits.items()}
    secondary = {}
    contrasts = {}
    for standard, richer in CONTRASTS:
        left, right = kept_primary[standard], kept_primary[richer]
        gain = left["mae_dex"] - right["mae_dex"]
        narrow = right["median_profile_span_dex"] <= left["median_profile_span_dex"]
        contrasts[richer + "_over_" + standard] = {
            "mae_gain_dex": gain, "median_span_not_increased": narrow, "gate_passed": gain >= .025 and narrow,
        }
        estimates = {label: np.array(removed[label]) for label in (standard, richer)}
        common = np.isfinite(estimates[standard][:, 0]) & np.isfinite(estimates[richer][:, 0])
        secondary[richer + "_over_" + standard] = {
            label: {"all_available_likelihood": loss(np.asarray(fits[label])[common], true_oh[common]),
                    "snr5_censored": loss(estimates[label][common], true_oh[common])}
            for label in estimates
        }
    return {"all_available_likelihood": kept_primary, "contrasts": contrasts, "snr5_common_subset": secondary}


def verify_pins():
    pins = json.loads(PIN_FILE.read_text(encoding="utf-8"))
    import hashlib
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != sha:
            raise ValueError(f"input digest mismatch: {name}")
    return pins


def score():
    pins = verify_pins()
    jades = load_helper("jades-oxygen-line-support.py")
    operator = load_helper("nebular-oxygen-observation-operator.py")
    ratios, coverage = noise_design(build_roster(load_error_tables(DATA / FITS_FILE, jades), jades))
    result = {"protocol": "P-0101", "pins": pins, "real_flux_values_read": False, "error_design_cells": coverage}
    if any(cell["selected"] < PER_CELL for cell in coverage):
        return {**result, "status": "blocked_by_noise_design_support"}
    grid = operator.read_native_grid(operator.GRID_PATH)
    prepared = operator.build_training_fit_grid(grid)
    candidates = operator.candidate_models(prepared)
    rng = np.random.Generator(np.random.PCG64(10109))
    suites = {"single_zone": operator.pick_single_cases(grid, prepared, rng),
              "mixture": operator.pick_mixture_cases(grid, prepared, rng)}
    noise = rng.normal(size=ratios.shape)
    results = {}
    for family, suite in suites.items():
        results[family] = {
            "source_parents_or_pairs": suite["selected_parent_count"],
            "unique_component_parents": suite.get("unique_component_parent_count", suite["selected_parent_count"]),
            "snr": {str(snr): experiment(suite, ratios, noise, candidates, snr) for snr in (10, 30)},
        }
    gates = {richer + "_over_" + standard: all(
        family["snr"]["30"]["contrasts"][richer + "_over_" + standard]["gate_passed"]
        for family in results.values()
    ) for standard, richer in CONTRASTS}
    return {**result, "status": "scored", "synthetic_design": results, "joint_family_gates": gates}


def self_test():
    models = np.array([[1., 1., 1.], [1., 2., 4.]])
    indices, oh = np.array([0, 1]), np.array([7., 8.])
    values = np.array([3., 6., 12.])
    assert profile_fit(values, np.ones(3), models, indices, oh, np.arange(3)) == (8, 0)
    assert profile_fit(values, np.ones(3), models, indices, oh, np.array([0])) == (7.5, 1)
    values[2] = -12
    assert profile_fit(values, np.ones(3), models, indices, oh, np.arange(3))[0] == 7.5
    assert profile_fit(values, np.array([1., 1., np.nan]), models, indices, oh, np.array([0, 1]))[0] == 8
    weighted_model = models[:, [0, 1]]
    assert profile_fit(np.array([2., 4.]), np.array([10., 1.]), weighted_model, indices, oh, np.array([0, 1]))[0] > 7
    jades = load_helper("jades-oxygen-line-support.py")
    tables = jades.make_synthetic_tables()
    for aperture in jades.APERTURES:
        n = len(tables[aperture]["Unique_ID"])
        for column in FLUX_ERROR_COLUMNS:
            tables[aperture][column] = np.ones(n)
    roster = build_roster(tables, jades)
    assert set(roster) == {(field, zbin) for field in ("GN", "GS") for zbin in ("low", "middle")}
    _, summary = noise_design(roster)
    assert sum(cell["selected"] for cell in summary) > 0
    return 7


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    checks = self_test()
    if not args.score:
        print(f"{checks} synthetic assertions passed")
        return
    start = perf_counter()
    result = score()
    result["synthetic_assertions"] = checks
    result["runtime_seconds"] = perf_counter() - start
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
