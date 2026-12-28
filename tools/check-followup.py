"""Offline replay of I-0132 from published outputs. No survey stage or fresh integrations."""
import json
import math
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads((ROOT/path).read_text(encoding="utf-8"))


def run(program, *flags):
    out = subprocess.check_output([sys.executable, "-B", program, *flags], cwd=ROOT, encoding="utf-8")
    return json.loads(out)


def check_sky():
    record = read("results/monopole-mask.json")
    assert record["protocol"] == "P-0142"
    assert all(record["controls"].values())
    assert record["metadata_sha256"] == read("research/quasar-astrometric-drift-inputs.json")["metadata_file"]["sha256"]
    prior = read("analysis/round2/05/mask-interpolation.json")
    old = {(c["axis"],c["offset"]): c["alternative_linked_norm"] for c in prior["cases"]}
    mask = read("analysis/round2/05/mask-drift.json")
    counts = {c["axis"]:c["selected_sources"] for c in mask["cases"]}
    seen = set()
    background = {}
    crossings = []
    for c in record["cases"]:
        key = c["axis"], c["offset"]
        assert key not in seen and c["n"] == counts[c["axis"]]
        seen.add(key)
        assert c["rank"] == 12 and c["expanded_rank"] == 13
        t,b,r = c["template"], c["pure_background"], c["signed_cosine"]
        assert abs(old[key]-t)<1e-8 and t>0 and b>0 and -1<=r<=1
        assert abs(background.setdefault(c["axis"][-1],b)-b)<1e-8
        assert abs(math.sqrt(t*t+b*b+2*t*b*r)-c["naive_restoration"])<1e-8
        assert abs(abs(b*r)-c["absolute_response"])<1e-8
        assert c["absolute_response"] < 0.028
        assert abs(t*math.sqrt(1-r*r)-c["adjusted_template"])<1e-8
        assert max(c["adjusted_background"],c["adjusted_invariance_error"],c["max_projection_disagreement"])<1e-8
        if t<3<=c["naive_restoration"]:
            crossings.append(key)
        assert c["adjusted_template"] < 3
    assert len(seen)==12 and seen==set(old)
    assert record["naive_crossings"] == len(crossings) == 3
    assert set(crossings)=={("+Y",.5),("-Y",.5),("-Z",.5)}
    assert len(background)==3 and max(background.values())<3 and record["masks_background_at_least_three"]==0
    assert [round(f(background.values()), 3) for f in (min, max)] == [2.346, 2.668]
    assert round(max(c["adjusted_template"] for c in record["cases"]), 5) == 1.93311
    print("P-0142: 12 template comparisons, three distinct angular masks, both signed orientations checked.")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    start = time.perf_counter()
    assert run("analysis/redshift-grid.py","--check")["replay"]
    audit = run("analysis/verify-redshift-grid.py")
    assert audit["arithmetic_comparisons"]==416 and audit["endpoint_evaluations"]==576
    assert all(audit["decisions"].values()) and audit["maximum_absolute_difference"]<1e-11
    data = read("results/redshift-grid.json")
    cases = data["comparison"]["cases"]
    assert len(cases) == 4 and not data["comparison"]["reported_root_failures"]
    assert {(c["scale"], c["z"]) for c in cases} == {(s, z) for s in (1., .65) for z in (.35, .45)}
    for method, limits in (("coarse_reference", [94.75, 95.50]),
                           ("fine", [64.10, 70.27]), ("fine_reference", [96.69, 97.65])):
        gains = [100 * (1 - c[method]["raw"]["rms"] / c["coarse"]["raw"]["rms"]) for c in cases]
        assert [round(f(gains), 2) for f in (min, max)] == limits, (method, gains)
    centered_changes = [100 * (c["fine"]["centered"]["rms"] / c["coarse"]["centered"]["rms"] - 1)
                        for c in cases]
    assert round(max(centered_changes), 2) == 3.39
    for row in cases:
        for mesh in ("coarse","fine"):
            for channel in ("angular","centered"):
                assert abs(row[mesh][channel]["rms"] - row[mesh+"_reference"][channel]["rms"])<1e-11
    assert [(r["scale"],r["z"]) for r in cases if r["fine"]["centered"]["rms"]>r["coarse"]["centered"]["rms"]] == [(1.,.45)]
    print("P-0141: 576 endpoints, 416 scalar comparisons, both raw RMS decisions and directional exception verified.")
    assert all(run("analysis/monopole-mask.py")["controls"].values())
    check_sky()
    subprocess.run([sys.executable, "-B", "tools/redshift-grid-figure.py","--check"], cwd=ROOT, check=True)
    subprocess.run([sys.executable, "-B", "tools/round2-report.py"], cwd=ROOT, check=True)
    print(f"Offline checks passed in {time.perf_counter()-start:.3f} s.")


if __name__=="__main__":
    main()
