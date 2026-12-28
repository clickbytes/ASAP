"""Offline control runs for the two-hour programme. Never opens held-out fluxes."""
import json
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import time

root = Path(__file__).resolve().parents[1]


def saved(name):
    return json.loads((root / "analysis/round2" / (name + ".json")).read_text(encoding="utf-8"))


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
    print("P-0125 through P-0133 saved comparisons passed")


def verify_prediction(record, second):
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
    check("03/audit.py", "--check-saved")
    for name in ("history_bounds", "validate_bounds", "static_orbit_bound", "validate_orbit"):
        check(f"04/{name}.py")
    check("04/aperture_bins.py")
    check("04/fibre_model.py")
    for name in ("pilot", "stress", "incomplete"):
        assert check(f"05/{name}.mjs")["fresh_seeds_scored"] is False
    check("05/cubic-check.py")
    check("05/identification.mjs")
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
    subprocess.run(["node", "tools/round2-figure.mjs", "--check"], cwd=root, check=True)
