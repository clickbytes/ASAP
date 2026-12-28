"""P-0063 compare a fixed central remote-dipole template with published bulk velocities."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np


DATA = Path(".git/asap-session-inputs")
INPUT = DATA / "sayers-table1-table7.csv"
ORIGINAL_PDF = DATA / "sayers-1812.06926.pdf"
TEMPLATE = Path("results/radial-remote-dipole.json")
DIGESTS = {
    "original_pdf": "b74c9e392c4f5f662cf0555de5c45421f01e73004afd3731470e722ee1afb93b",
    "local_transcription": "adc04c2dd4e92097c8786d0a031a0e3cd151f5904150655aae60cee4702fcb5f",
    "fixture": "66514a578ec9b46418643f61366481613576b428b7ff44e54b7552c5d2846b70",
}
COLUMNS = ("name", "redshift", "velocity_km_s", "error_plus_km_s", "error_minus_km_s")
EXTRA_DISPERSIONS = (0, 300, 500)
MIN_ROWS = 8


def canonical_name(text):
    return re.sub("[^a-z0-9+-]", "", text.strip().lower().replace("−", "-"))


def read_input(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)
        if tuple(reader.fieldnames) != COLUMNS:
            raise ValueError("unexpected transcription columns")
        return validate_records(list(reader))


def validate_records(rows):
    names = [canonical_name(row["name"]) for row in rows]
    if not all(names) or len(set(names)) != len(names):
        raise ValueError("empty or duplicated normalized cluster row")
    numbers = np.asarray([[float(row[k]) for k in COLUMNS[1:]] for row in rows], dtype=float)
    accepted = (np.isfinite(numbers).all(axis=1) & (numbers[:, 0] >= 0.1) &
                (numbers[:, 0] <= 1) & (numbers[:, 2:] > 0).all(axis=1))
    return numbers[accepted], len(rows)


def contrast(velocity, template, variance):
    weight = 1 / variance
    offsets = {name: float(np.average(velocity - pred, weights=weight)) for name, pred in
               (("fixture", template), ("zero", np.zeros_like(velocity)))}
    result = {}
    for mode in ("fixed_zero_point", "free_common_zero_point"):
        adjusted = offsets if mode.startswith("free") else {"fixture": 0.0, "zero": 0.0}
        chi2 = {name: float(np.sum(weight*(velocity-pred-adjusted[name])**2)) for name, pred in
                (("fixture", template), ("zero", np.zeros_like(velocity)))}
        result[mode] = {"chi2": chi2, "delta_chi2_fixture_minus_zero": chi2["fixture"]-chi2["zero"],
                        "offset_km_s": adjusted}
    target = velocity - np.average(velocity, weights=weight)
    predictor = template - np.average(template, weights=weight)
    information = float(np.sum(weight * predictor**2))
    result["free_amplitude_sensitivity"] = {
        "amplitude": float(np.sum(weight * predictor * target) / information) if information else None,
        "error_one_sigma": float(information**-0.5) if information else None,
    }
    return result


def compare_fixture(data, template):
    velocity = data[:, 1]
    sigma_published = data[:, 2:].mean(axis=1)
    summary = {str(extra): contrast(velocity, template, sigma_published**2 + extra**2)
               for extra in EXTRA_DISPERSIONS}
    loo = []
    for i in range(len(data)):
        keep = np.arange(len(data)) != i
        fitted = contrast(velocity[keep], template[keep], sigma_published[keep]**2 + 300**2)
        loo.append(fitted["free_common_zero_point"]["delta_chi2_fixture_minus_zero"])
    primary = summary["300"]
    return {"by_added_dispersion_km_s": summary,
            "leave_one_free_offset_delta_chi2_range": [float(min(loo)), float(max(loo))],
            "decision_pass": (all(primary[mode]["delta_chi2_fixture_minus_zero"] >= 9 for mode in
                                 ("fixed_zero_point", "free_common_zero_point")) and min(loo) > 0)}


def run():
    for key, path in (("original_pdf", ORIGINAL_PDF), ("local_transcription", INPUT), ("fixture", TEMPLATE)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != DIGESTS[key]:
            raise ValueError(f"{key} input does not match the pinned digest")
    data, rows = read_input(INPUT)
    if len(data) < MIN_ROWS:
        return {"protocol": "P-0063", "table_rows": rows, "eligible_rows": len(data), "support_met": False}
    fixture = json.loads(TEMPLATE.read_text())["nonuniform_fixture"]["scatterer_results"]
    output = []
    for seed in (0.01, 0.02):
        records = sorted((row for row in fixture if row["seed_scale_factor"] == seed),
                         key=lambda row: row["redshift"])
        z, v = zip(*[(row["redshift"], row["dipole_temperature_scale_c_times_a1_km_s"]) for row in records])
        prediction = np.interp(data[:, 0], z, v)
        output.append({"seeding_scale_factor": seed, **compare_fixture(data, prediction)})
    return {"protocol": "P-0063", "input_sha256": DIGESTS, "table_rows": rows,
            "eligible_rows": len(data), "support_met": True,
            "redshift_range": [float(data[:, 0].min()), float(data[:, 0].max())],
            "median_symmetrized_uncertainty_km_s": float(np.median(data[:, 2:].mean(axis=1))),
            "positive_away_sign_basis": "Sayers 2019 comparison to the optically receding component in Sayers 2013",
            "results": output, "both_slices_pass": all(row["decision_pass"] for row in output)}


def self_test():
    assert canonical_name("MACS J0018.5−1222") == canonical_name("MACS J0018.5-1222")
    row = dict(zip(COLUMNS, ("NGC 1", "0.3", "-30", "50", "30")))
    vec, n = validate_records([row])
    assert n == 1 and vec[0, 1] == -30
    try:
        validate_records([row, {**row, "name": "ngc1"}])
    except ValueError:
        pass
    else:
        raise AssertionError("normalized duplicate accepted")
    template = np.array([3., 0, 2, 5])
    variance = np.full(4, 2.)
    velocity = template * 2 + 7
    fit = contrast(velocity, template, variance)
    assert fit["free_amplitude_sensitivity"]["amplitude"] == 2
    exact = contrast(template + 7, template, variance)
    assert exact["free_common_zero_point"]["chi2"]["fixture"] == 0
    assert exact["free_common_zero_point"]["offset_km_s"]["fixture"] == 7
    assert contrast(velocity, np.ones(4), variance)["free_amplitude_sensitivity"]["amplitude"] is None
    print("P-0063: seven synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "sayers-direct-bulk-velocity.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
