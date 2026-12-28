"""Audit P-0141 using only stored endpoints, independently recomputed units and scalar weights."""
from collections import Counter
import json
from math import cos, sin, radians, sqrt, fsum, isclose, degrees
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parents[1]
C = 29979245800.0
H = 70 * 31557600 / 3.0856775814913673e19
OFFSETS = (.1,.5)
ANGLES = (52.5,82.5,97.5,127.5)
PLAN = {"node": ((30,60,90,120,150), (.3,.4,.5)),
        "probe": (ANGLES, (.35,.45)), "flat": ((82.5,), (.35,.45))}


def reference(z):
    x = 1+z
    return 10*C*H*(1-sqrt(.3*x+.7/x**2))


def recover(row):
    assert [h["half_step"] for h in row["half_steps"]] == [.001,.0005,.00025]
    assert row["refinement"]["passed"]
    z = row["base_redshift"]
    for step in row["half_steps"]:
        a,b = step["minus"],step["plus"]
        for side in (a,b):
            assert side["endpoint_max_abs"] <= 1e-10 and side["null_max"] <= 1e-7
        rate = H/(2*step["half_step"])
        mu = degrees(b["angle_rad"]-a["angle_rad"])*rate*3.6e9
        dz = (b["redshift"]-a["redshift"])*rate*10
        assert isclose(step["angular_rate_uas_per_year"],mu,abs_tol=1e-13,rel_tol=1e-12)
        assert isclose(step["redshift_drift_per_decade"],dz,abs_tol=1e-23,rel_tol=1e-12)
    assert isclose(mu,row["angular_rate_uas_per_year"],abs_tol=1e-13)
    assert isclose(dz,row["redshift_drift_per_decade"],abs_tol=1e-23)
    v = dz*C/(1+z)
    if row["kind"] == "flat":
        assert abs(mu)<=.005 and abs(v-reference(z))<=max(1e-13*C/(1+z),.01*abs(reference(z)))
    return mu,v


def cell(table,s,d,a,z,fine,sub):
    left = 30*(int(a)//30)
    right = left+30
    f = (cos(radians(a))-cos(radians(left)))/(cos(radians(right))-cos(radians(left)))
    zs = (.3,.5) if not fine else ((.3,.4) if z<.4 else (.4,.5))
    g = (z-zs[0])/(zs[1]-zs[0])
    assert 0 < f < 1 and 0 < g < 1
    mu, v = 0., 0.
    for angle, wa in [(left,1-f), (right,f)]:
        for knot, wz in [(zs[0],1-g), (zs[1],g)]:
            x,y = table["node",s,d,angle,knot]
            mu += wa*wz*x*sin(radians(a))/sin(radians(angle))
            v += wa*wz*y
    if sub:
        v += reference(z) - ((1-g)*reference(zs[0])+g*reference(zs[1]))
    x,y = table["probe",s,d,a,z]
    return mu-x,v-y


def verify():
    data = json.loads((ROOT/"results/redshift-grid.json").read_text())
    assert data["synthetic"] and data["protocol"]=="P-0141" and not data["failures"]
    assert set(data["metric_derivative_errors"]) == {"1.0", "0.65"}
    assert max(data["metric_derivative_errors"].values()) < 1e-7
    old = json.loads((ROOT/"results/radial-fixed-worldline-drift.json").read_text())
    expected = {(kind,s,d,a,z) for kind,(angles,zs) in PLAN.items() for s in (1.,.65)
                if kind!="flat" or s==1. for d in OFFSETS for a in angles for z in zs}
    table = {}
    for row in data["rows"]:
        angle = round(row["angle_degrees"],8)
        key = (row["kind"],row["scale"],row["displacement_c_over_H0"],angle,row["base_redshift"])
        assert key not in table and key in expected
        if key[0:2]==("node",1.) and key[-1]!=.4:
            assert {k:v for k,v in row.items() if k not in ("scale","kind")} in old["curvature"]
        table[key] = recover(row)
    assert table.keys()==expected
    changes = []
    root_failures = 0
    for r in data["rows"]:
        _, middle, fine = r["half_steps"]
        z = r["base_redshift"]
        root_failures += sum(not h[k]["root_reported_success"] for h in r["half_steps"] for k in ("plus","minus"))
        mu = abs(fine["angular_rate_uas_per_year"] - middle["angular_rate_uas_per_year"])
        dz = abs(fine["redshift_drift_per_decade"] - middle["redshift_drift_per_decade"])
        assert mu <= max(.005,.01*abs(fine["angular_rate_uas_per_year"]))
        assert dz <= max(1e-13,.01*abs(fine["redshift_drift_per_decade"]))
        changes.append((mu,C*dz/(1+z)))
    assert data["comparison"]["reported_root_failures"] == root_failures
    for channel, field in enumerate(("max_mu_step_change", "max_v_step_change")):
        assert isclose(max(x[channel] for x in changes),data["comparison"][field], rel_tol=1e-12)
    checks = []
    decreases = {"reference_beats_coarse_all": [], "fine_beats_coarse_all": []}
    cases = data["comparison"]["cases"]
    assert len(cases)==4 and {(c["scale"],c["z"]) for c in cases}=={(s,z) for s in (1.,.65) for z in (.35,.45)}
    for case in cases:
        s,z = case["scale"],case["z"]
        raw = {}
        for name in ("coarse","coarse_reference","fine","fine_reference"):
            errs = [cell(table,s,d,a,z,name.startswith("fine"),name.endswith("reference"))
                    for d in OFFSETS for a in ANGLES]
            mu,v = zip(*errs)
            means = [fsum(v[i:i+4])/4 for i in (0,4)]
            centered = [w-means[i//4] for i,w in enumerate(v)]
            stats = case[name]
            assert len(stats["errors"]) == 2 and all(len(block)==4 for block in stats["errors"])
            stored = [pair for block in stats["errors"] for pair in block]
            for a,b in zip(errs,stored,strict=True):
                checks.extend(abs(x-y) for x,y in zip(a,b,strict=True))
            checks.extend(abs(x-y) for x,y in zip(means,stats["mean_v_by_offset"],strict=True))
            for label,vector in (("angular",mu),("raw",v),("centered",centered)):
                rms = sqrt(fsum(x*x for x in vector)/8)
                checks.extend([abs(stats[label]["rms"]-rms),abs(stats[label]["max_abs"]-max(map(abs,vector)))])
            raw[name]=sqrt(fsum(x*x for x in v)/8)
            checks.append(abs(raw[name]**2-stats["centered"]["rms"]**2-fsum(x*x for x in means)/2))
            if name.endswith("_reference"):
                plain=case[name.split("_")[0]]
                for label in ("angular","centered"):
                    checks.append(abs(stats[label]["rms"]-plain[label]["rms"]))
        decreases["reference_beats_coarse_all"].append(raw["coarse_reference"] < raw["coarse"])
        decreases["fine_beats_coarse_all"].append(raw["fine"] < raw["coarse"])
    assert max(checks)<1e-11
    decisions = {k:all(v) for k,v in decreases.items()}
    for k,value in decisions.items():
        assert value == data["comparison"][k]
    return dict(protocol="P-0141", scope="Same saved integrations. Independent scalar reduction only.",
                rows=dict(Counter(k[0] for k in table)),endpoint_evaluations=len(table)*6,
                arithmetic_comparisons=len(checks),maximum_absolute_difference=max(checks),
                decisions=decisions)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    begin = time.perf_counter()
    report = verify()
    published = ROOT / "results/redshift-grid-review.json"
    if published.exists():
        old = json.loads(published.read_text())
        for field in ("protocol", "rows", "endpoint_evaluations", "arithmetic_comparisons", "decisions"):
            assert report[field] == old[field]
    report["runtime_seconds"] = time.perf_counter()-begin
    print(json.dumps(report,indent=2))
