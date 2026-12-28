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
    print("P-0125 through P-0128 saved comparisons passed")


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
    check("01/published_pair_sensitivity.py")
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
    for name in ("pilot", "stress", "incomplete"):
        assert check(f"05/{name}.mjs")["fresh_seeds_scored"] is False
    check("05/cubic-check.py")
    check("05/identification.mjs")
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "design.json"
        path.write_text(json.dumps(check("05/design-controls.mjs")), encoding="utf-8")
        check("05/check-design.py", path)
    check("06/ceers_metadata.py")
    check("06/verify.py")
    check("06/nominal_windows.py")
    check("06/aperture_identifiability.py")
    check("06/proxy_sensitivity.py")
