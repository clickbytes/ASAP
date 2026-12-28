"""Offline control runs for the two-hour programme. Never opens held-out fluxes."""
import json
import hashlib
import math
from itertools import product
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import time

root = Path(__file__).resolve().parents[1]


def saved(name):
    return json.loads((root / "analysis/round2" / (name + ".json")).read_text(encoding="utf-8"))


def verify_drift():
    primary = saved("05/paired-drift")
    other = saved("02/paired-drift-verification")
    # Hash the actual historical input. The original catalogue is not needed here.
    fixture = root / "results/radial-fixed-worldline-drift.json"
    # P-0083 pinned the Windows checkout bytes, while Git stores LF.
    lf = fixture.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(lf).hexdigest() == "ef7ae255960fa69ec21fdbb499ed226f38ce27726f9d5acd4096960ca22b3471"
    digest = hashlib.sha256(lf.replace(b"\n", b"\r\n")).hexdigest()
    assert digest == primary["source_sha256"] == other["input_sha256"]
    fields = ("offset", "angular_sd_uas_yr", "velocity_sd_cm_s_decade", "rho", "calibration")
    def keyed(record):
        table = {tuple(c[k] for k in fields): c for c in record["cases"]}
        assert len(table) == len(record["cases"]) == 108
        return table
    a, b = keyed(primary), keyed(other)
    maximum = 0.0
    grid = product((.1, .5), (100, 1, .01), (10, 1, .01), (-.5, 0, .5), (False, True))
    for key in grid:
        c, v = a[key], b[key]
        for label in ("angular_norm", "velocity_norm", "linked_norm", "split_norm"):
            assert c[label] > 0 and math.isfinite(v[label])
            maximum = max(maximum, abs(c[label]-v[label])/c[label])
            if key[-1]:
                assert c[label] <= a[key[:-1]+(False,)][label]+1e-10
        assert c["linked_norm"] + 1e-10 >= c["split_norm"]
        if not key[-2]:
            assert math.isclose(c["split_norm"], math.hypot(c["angular_norm"], c["velocity_norm"]), rel_tol=1e-9)
        for method in ("linked", "split"):
            norm = c[method+"_norm"]
            assert math.isclose(norm/3, c[method+"_error_multiplier_for_norm3"])
            if key[1:4] == (1, 1, 0):
                assert norm < 3
    # Numerical regression tolerance only. The mixed-unit eigen solver has
    # covariance scale ratios up to 1e8 before the additional offsets.
    assert maximum < 5e-8
    print(f"P-0136 paired grid verified, max relative solver difference {maximum:.3g}")


def verify_mask():
    record = saved("05/mask-drift")
    other = saved("02/mask-drift-verification")
    original = json.loads((root / "results/quasar-astrometric-drift-design.json").read_text())
    assert not record["outcomes_accessed"] and other["paired_grid_scored"]
    assert original["inputs"]["metadata_sha256"] == other["input_manifest"]["metadata_file"]["sha256"]
    def keyed(rows):
        table = {(r["offset"], r["axis"], r["velocity_sd_cm_s_decade"], r["calibration"]): r for r in rows}
        assert len(rows) == len(table) == 48
        return table
    a, b = keyed(record["cases"]), keyed(other["cases"])
    for d, group in original["displacements"].items():
        passes = {"linked": 0, "split": 0}
        for axis, sigma, cal in product(group["axes"], (1, 10), (False, True)):
            k = float(d), axis["axis"], sigma, cal
            c, v = a[k], b[k]
            assert c["support"] == v["support"] == axis["support"]
            assert c["selected_sources"] == v["selected_sources"] == axis["selected_sources"]
            model = "primary_cell_shared" if cal else "independent_only"
            previous = axis["covariance"][model]["projected_signal_error_units"]
            assert abs(c["angular_norm"] - previous) < 1e-10
            assert math.isclose(c["split_norm"], math.hypot(c["angular_norm"], c["velocity_norm"]), rel_tol=1e-9)
            assert c["linked_norm"] + 1e-10 >= c["split_norm"]
            for name in ("linked_norm", "split_norm", "angular_norm", "velocity_norm"):
                assert abs(c[name] - v[name]) < 1e-9
                if cal:
                    assert c[name] <= a[k[:-1]+(False,)][name]+1e-10
            for method, rank in (("linked", 12), ("split", 15)):
                for suffix, required in (("_nuisance_rank", rank), ("_total_rank", rank+1)):
                    assert c[method+suffix] == v[method+suffix] == required
                if cal and sigma == 1 and c[method+"_norm"] >= 3:
                    passes[method] += 1
        report = next(x for x in record["benchmark"] if x["offset"] == float(d))
        assert all(report[k+"_axes_passing"] == count == 0 for k, count in passes.items())
    print("P-0137 coverage, angular replay, two solvers and 48 designs verified")
    interpolation = saved("05/mask-interpolation")["cases"]
    assert len(interpolation) == len({(c["offset"], c["axis"]) for c in interpolation}) == 12
    for row in interpolation:
        fit = a[row["offset"], row["axis"], 1, True]
        for method in ("linked_norm", "split_norm"):
            assert abs(fit[method] - row["original_"+method]) < 1e-9
            assert row["alternative_"+method] < 3
        assert abs(row["alternative_linked_norm"] - fit["linked_norm"]) <= row["linked_difference_norm"] + 1e-9
        assert row["alternative_unit_acceleration_residual_norm"] < 1e-8
        assert row["original_unit_acceleration_residual_norm"] > 0
    print("P-0138 matched-mask contrasts and axial cancellation verified")


def check_records():
    # Check committed outcomes without rescoring an experiment or fetching catalogues.
    for name in ("pilot", "stress", "incomplete"):
        record = saved("05/" + name)
        assert len(record["results"]) == 10
        assert record["seed_last"] - record["seed_first"] == 399
        for scenario, row in record["results"].items():
            twin = record["results"]["F-shared"]
            for key in (("reference", "correlated", "missing") if name == "stress" else (None,)):
                arms = (row[key] if key else row)["arms"]
                for arm, rates in arms.items():
                    assert 0 <= rates["guarded"]["count"] <= rates["discovery"]["count"] <= 400
                    if scenario == "R1":
                        other = (twin[key] if key else twin)["arms"][arm]
                        assert rates["guarded"] == other["guarded"]
    score = saved("03/multiplicity-result")
    verify = saved("02/multiplicity-verification")["outcome"]
    assert score["retained_multi_rows"] + score["retained_single_rows"] == verify["outcome_rows_retained"]
    assert score["occupied_blocks"] == verify["jackknife_blocks"] == 101
    assert score["prediction_pass"] is verify["gate_pass"] is False
    assert abs(score["primary_dex"] - verify["standardized_difference_dex"]) < 1e-10
    for a, b in zip(score["interval95_dex"], verify["jackknife_interval95_dex"], strict=True):
        assert abs(a - b) < 1e-10
    residual = saved("03/residual-result")
    cross = saved("02/residual-verification")
    plate = saved("02/plate-result")
    schur = saved("06/plate-schur-verification")
    for offset, label in ((0, "False"), (3, "True")):
        design = residual["designs"][label]
        assert abs(design["proxy_coefficient_dex"] - cross["coefficients"][offset]) < 1e-10
        assert abs(sum(design["line_contributions_dex"]) - design["proxy_coefficient_dex"]) < 1e-9
    assert abs(cross["coefficients"][3] - plate["coefficients"][0]) < 1e-10
    for a, b in zip(plate["coefficients"], schur["coefficients"], strict=True):
        assert abs(a - b) < 1e-10
    roles = saved("02/roles-result")
    ref, other, diff = roles["coefficients"][::3]
    weights = roles["projection_weights"]
    assert abs(other - ref - diff) < 1e-10
    assert abs(ref * weights[0] + other * weights[1] - plate["coefficients"][3]) < 1e-10
    support = saved("03/role-support")
    assert support["groups_both_and_same_original_stratum"] <= support["groups_both_retained_roles"]
    assert support["roster_rows"] == roles["rows"] == 79572
    nonlinear = saved("02/nonlinear-result")
    assert nonlinear["rows"] + nonlinear["loss_from_P0131"] == roles["rows"]
    assert nonlinear["blocks"] == 101 and nonlinear["supported"]
    c = nonlinear["coefficients"]
    for i in (0, 3, 6):
        assert abs(c[i+1] - c[i] - c[i+2]) < 1e-10
    for i in range(3):
        assert abs(c[i+3] - c[i] - c[i+6]) < 1e-10
    assert nonlinear["interval95"][5][0] > 0
    lo, hi = nonlinear["interval95"][8]
    assert lo < 0 < hi
    prediction = saved("03/predict-role-result")
    verify_prediction(prediction, saved("02/prediction-verification"))
    disjoint = saved("03/predict-plate-result")
    alternative = saved("02/plate-prediction-verification")
    verify_prediction(disjoint, alternative)
    split = saved("05/fold-support")
    assert sum(x["test_rows"] for x in split["folds"]) == prediction["rows"]
    assert sum(x["test_rows_on_shared_plates"] for x in split["folds"]) == 33761
    assert [x["training_rows_on_shared_plates"] for x in split["folds"]] == disjoint["extra_training_rows_removed_per_fold"]
    assert disjoint["extra_training_rows_removed_range"] == alternative["additional_training_rows_removed_range"]
    for model in ("binary", "role"):
        key = "baseline_minus_alternative_MSE_dex2"
        delta = disjoint["gains"][model][key] - prediction["gains"][model][key]
        assert abs(delta - disjoint["gains"][model]["change_in_pooled_gain_vs_P0133_dex2"]) < 1e-14
    print("P-0125 through P-0134 saved comparisons passed")


def verify_prediction(record, second):
    assert record["protocol"] == second["protocol"]
    if record["protocol"] == "P-0134":
        assert record["complete_prediction_support"] and record["zero_shared_group_row_plate_ids_every_fold"]
        assert not record["failed_blocks"] and not second["failed_blocks"]
    else:
        assert record["complete_prediction_coverage"] and record["groups_disjoint_in_every_fold"]
    assert record["rows_predicted_once"] == second["rows"] == 79572
    assert record["folds"] == second["blocks"] == 101
    assert record["outcomes_accessed"] and second["outcomes_accessed"]
    for i, name in enumerate(("baseline", "binary", "role")):
        model = record["models"][name]
        for metric in ("rmse", "mae"):
            assert abs(model[metric.upper() + "_dex"] - second[metric][i]) < 1e-10
        if not i:
            continue
        gain = record["gains"][name]
        mse = gain["baseline_minus_alternative_MSE_dex2"]
        assert abs(mse - second["mean_mse_gains"][i-1]) < 1e-12
        assert abs(gain["relative_MSE_gain"] - second["relative_gains"][i-1]) < 1e-10
        assert gain["blocks_improved"] == second["positive_blocks"][i-1]
        parts = gain["paired_squared_error_change_by_role"]
        for j, role in enumerate(("singleton", "reference", "other")):
            assert parts[role]["rows"] == second["role_counts"][j]
            total = parts[role]["sum_baseline_minus_alternative_squared_error_dex2"]
            assert abs(total - second["role_total_squared_error_changes"][i-1][j]) < 1e-8
        assert abs(sum(second["role_total_squared_error_changes"][i-1])/record["rows"] - mse) < 1e-12
    role_gain = record["gains"]["role"]
    passed = role_gain["blocks_improved"] > 50 and role_gain["relative_MSE_gain"] > 0
    assert record["primary_diagnostic_positive"] == second["diagnostic_pass"] == passed


def check(file, *args):
    start = time.monotonic()
    runner = ["node"] if file.endswith(".mjs") else [sys.executable, "-B"]
    run = subprocess.run([*runner, "analysis/round2/" + file, *args],
                         cwd=root, stdout=subprocess.PIPE, check=True)
    output = run.stdout.decode("utf-8")
    if output.startswith("Saved audit matched: "):
        output = output.split("\n", 1)[1]
    result = json.loads(output)
    print(f"{file} passed in {time.monotonic() - start:.3f} s")
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions for the checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--act", action="store_true", help="also require the separately staged ACT catalogue")
    args = parser.parse_args()
    check_records()
    verify_drift()
    verify_mask()
    assert check("offgrid.py", "--check")["replayed"]
    assert check("04/review_offgrid.py")["scalar_checks"] == 124
    assert check("transfer.py", "--check")["replayed"]
    assert check("04/review_transfer.py")["scalar_checks"] == 124
    for experiment in ("offgrid", "transfer"):
        data = saved(experiment)
        sides = [step[side] for ray in data["flat"] + data["rays"]
                 for step in ray["half_steps"] for side in ("minus", "plus")]
        assert len(sides) == 120 and all(x["root_reported_success"] for x in sides)
        assert max(x["null_max"] for x in sides) < 1e-7
        assert max(x["endpoint_max_abs"] for x in sides) < 1e-7
        assert data["comparison"]["cosine_lower_all_four"]
    assert check("drift-precision.py")["maximum_relative_error_vs_primary"] < 1e-9
    assert check("02/verify-mask-drift.py")["paired_grid_scored"] is False
    assert check("05/paired-drift.py")["historical_rows_read"] is False
    assert check("02/verify-paired-drift.py")["historical_grid_scored"] is False
    check("05/paired-drift-span.py")
    assert not check("05/mask-interpolation.py")["historical_mask_scored"]
    assert not check("02/verify-interpolation.py")["mask_scored"]
    forward = check("01/now_population.py")
    inverse = check("04/production_inverse.py")
    for a, b in zip(forward["ratio_envelope_arbitrary_source_timing"], inverse["five_gyr_envelope"], strict=True):
        assert abs(a-b) < 1e-12
    hiatus = check("04/production_hiatus.py")
    assert check("04/yield_bounds.py")["old_branch_hiatus_threshold_gyr"] > hiatus["critical_hiatus_gyr"]
    assert abs(inverse["lower_bound_minimum_duration_gyr"] - hiatus["critical_hiatus_gyr"]) < 1e-12
    inventory = check("inventory.py")
    assert inventory["lp_checks"] == 60 and inventory["max_absolute_grid_gap"] < 0.0002
    for case, stored in zip(inventory["cases"], saved("inventory")["cases"], strict=True):
        assert case["slow_inventory"] == stored["slow_inventory"]
        for pair, other in zip(case["allowed_proper_gyr"], stored["allowed_proper_gyr"], strict=True):
            for a, b in zip(pair, other, strict=True):
                assert a == b or abs(a-b) < 1e-8
    assert len(check("01/review_inventory.py")["cases"]) == 7
    decimal = check("01/high_precision_inventory_review.py")
    assert len(decimal["finite_endpoints"]) == 7 and len(decimal["D06_thresholds"]) == 3
    check("01/verify.py")
    check("01/isotope_rank.py")
    check("01/isotope_profile_identity.py")
    check("01/published_pair_sensitivity.py")
    check("01/des_bias_budget.py")
    flags = ["--retrospective", "--check", "analysis/round2/02/summary.json"] if args.act else []
    check("02/template_compression.py", *flags)
    if not args.act:
        print("ACT catalogue replay skipped. Use --act with pinned local inputs.")
    sky = check("02/footprint.py")
    assert sky["plate_residual_rank"] == 8 and sky["plates"] == 1971
    check("02/calibration_budget.py")
    assert check("02/calibration_modes.py")["dense_error"] < 1e-9
    check("03/audit.py", "--check-saved")
    for name in ("history_bounds", "validate_bounds", "static_orbit_bound", "validate_orbit"):
        check(f"04/{name}.py")
    check("04/aperture_bins.py")
    check("04/fibre_model.py")
    for name in ("pilot", "stress", "incomplete"):
        assert check(f"05/{name}.mjs")["fresh_seeds_scored"] is False
    check("05/cubic-check.py")
    check("05/identification.mjs")
    check("05/tracer-identification.mjs")
    check("05/chemical-spatial-sensitivity.py")
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "design.json"
        path.write_text(json.dumps(check("05/design-controls.mjs")), encoding="utf-8")
        check("05/check-design.py", path)
    check("06/ceers_metadata.py")
    check("06/verify.py")
    check("06/nominal_windows.py")
    check("06/aperture_identifiability.py")
    check("06/proxy_sensitivity.py")
    check("06/drift_budget_units.py")
    assert check("06/conserved_ratio_budget.py")["synthetic"]
    assert check("06/gama_roles.py")["role_sensitive_rows"] == 7856
    subprocess.run(["node", "tools/round2-figure.mjs", "--check"], cwd=root, check=True)
    subprocess.run(["node", "tools/round2-inventory.mjs", "--check"], cwd=root, check=True)
