"""Independent checks for the PHANGS measurement and saved decision traces."""

import argparse
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sqlite3

from astropy.io import fits
import numpy as np

from catalog import DATA, ROOT, Fields
from imaging import read_manga
from policy import random_stream, replay


def read(path):
    return json.loads(path.read_bytes())


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-8, atol=5e-12, equal_nan=True)


def sql_phangs(source):
    """Direct raw-row SQL aggregation with an independent selection and estimator."""
    names = (
        "GAL_NAME",
        "FLAG_EDGE",
        "FLAG_STAR",
        "RAJ2000",
        "DECJ2000",
        "DEPROJ_R_REFF",
        "BPT_NII",
        "BPT_SII",
        "HB4861_FLUX",
        "OIII5006_FLUX",
        "HA6562_FLUX",
        "NII6583_FLUX",
        "HB4861_FLUX_ERR",
        "OIII5006_FLUX_ERR",
        "HA6562_FLUX_ERR",
        "NII6583_FLUX_ERR",
    )
    with fits.open(source / "phangs-dr11.fits.gz") as ff, sqlite3.connect(":memory:") as db:
        db.create_function("lg", 1, lambda x: math.log10(x) if x and x > 0 else None)
        db.execute("CREATE TABLE obs(g,e,s,ra,de,r,b1,b2,hb,o,ha,n,ehb,eo,eha,en)")
        db.executemany(
            "INSERT INTO obs VALUES (" + ",".join("?" * len(names)) + ")",
            zip(*(ff[1].data[k].tolist() for k in names)),
        )
        statement = """
        WITH filtered AS (SELECT *, lg(o/hb)-lg(n/ha) AS q FROM obs
          WHERE e=0 AND s=0 AND ra IS NOT NULL AND de IS NOT NULL AND r IS NOT NULL
          AND b1=0 AND b2=0 AND min(ehb,eo,eha,en)>0
          AND hb>=5*ehb AND o>=5*eo AND ha>=5*eha AND n>=5*en),
        pooled AS (SELECT g,count(*) AS nr,lg(sum(o)/sum(hb))-lg(sum(n)/sum(ha)) AS rq,
          sum(ha*q)/sum(ha) AS wq FROM filtered WHERE q>-1.1 AND q<1.7 GROUP BY g)
        SELECT g,nr,8.533-0.214*rq,8.533-0.214*wq,0.214*(wq-rq)
          FROM pooled WHERE nr>=30 AND rq>-1.1 AND rq<1.7 ORDER BY g
        """
        rows = db.execute(statement).fetchall()
    report = read(source / "mixing.json")["primary"]["hosts"]
    assert len(rows) == len(report) == 19
    for host, n, y1, y2, d in rows:
        ref = report[host]
        assert n == ref["n"]
        close([y1, y2, d], [ref["pooled"], ref["resolved"], ref["D"]])
    return sum(row[1] for row in rows)


def recompute_d(v):
    hb, o, ha, n, w = v.T
    with np.errstate(divide="ignore", invalid="ignore"):
        q = np.log10(o / hb) - np.log10(n / ha)
        return np.where(
            (q > -1.1) & (q < 1.7) & (np.min(v[:, :4], axis=1) > 0), -0.214 * q - w / ha, np.nan
        )


def direct_error(seq, stats, strata, reference, costs, uniform):
    r, n = seq.shape
    assert np.all(np.sort(seq, axis=1) == np.arange(n))
    out = []
    for k in costs:
        chosen = seq[:, :k]
        if uniform:
            total = stats[chosen].sum(axis=1)
        else:
            total = np.zeros((r, 5))
            for h in range(3):
                yes = strata[chosen] == h
                assert (yes.sum(axis=1) > 0).all()
                total += (stats[chosen] * yes[:, :, None]).sum(axis=1) * (
                    (strata == h).sum() / yes.sum(axis=1)
                )[:, None]
        out.append(recompute_d(total) - reference)
    return np.array(out).T


def check_observing(source):
    folder = source / "holdout"
    r9 = read(folder / "holdout.json")
    r10 = read(folder / "legacy.json")
    inventory = read(folder / "legacy-fields.json")["hosts"]
    p9, _ = read_manga(folder, folder / "manga-radius.npz")
    actions = 0
    feedback = source / "feedback"
    studies = [
        ("P9", r9, folder / "traces.npz", None),
        ("P10", r10, folder / "legacy-traces.npz", inventory),
        (
            "P11",
            read(feedback / "feedback.json"),
            feedback / "feedback-traces.npz",
            read(feedback / "legacy-fields.json")["hosts"],
        ),
    ]
    for name, report, tracefile, fields in studies:
        with np.load(tracefile) as trace:
            for h, v in report["hosts"].items():
                if name == "P9":
                    f = p9[h].fields
                    stats, strata = f.totals, f.strata
                else:
                    stats = np.array(fields[h]["statistics"])
                    strata = np.array(fields[h]["stratum"])
                close(recompute_d(stats.sum(axis=0)[None, :])[0], v["D"])
                for a, m in v["metrics"].items():
                    key = h + "__" + a
                    seq = trace[key + "_sequence"]
                    p = trace[key + "_conditional_p"]
                    assert ((p > 0) & (p <= 1)).all()
                    errors = direct_error(seq, stats, strata, v["D"], v["budgets"], a == "uniform")
                    close(errors, trace[key + "_error"])
                    close(np.nanmean(abs(errors), axis=0), m["mae"])
                    np.testing.assert_array_equal(np.isfinite(errors).sum(axis=0), m["valid"])
                    actions += seq.size
    return actions


def crossfit_and_future(source):
    report = read(source / "acquisition.json")
    checked = 0
    for width in ("60", "30"):
        hosts = report[width]["hosts"]
        errors = {}
        with np.load(source / f"traces-{width}.npz") as t:
            for h, v in hosts.items():
                errors[h] = []
                for a in ("power0", "power0.5", "power1"):
                    values = t[h + "__" + a + "_D"][:, v["costs"][1] - 1]
                    errors[h].append(np.nanmean(abs(values - v["reference"])))
        for h, v in hosts.items():
            other = np.mean([e for k, e in errors.items() if k != h], axis=0)
            close(list(v["other_host_training_mae"].values()), other)
            close(v["selected_power"], [0, 0.5, 1][np.argmin(other)])
            checked += 1
    inv = read(source / "fields-60.json")["NGC0628"]
    f = Fields(
        *[
            np.array(inv[k])
            for k in (
                "xy",
                "median_radius_reff",
                "radial_stratum",
                "n_parent",
                "n_spectroscopic",
                "sufficient_statistics",
            )
        ]
    )
    order, draws = random_stream("NGC0628", 60, len(f.xy), repeats=1)
    seq, p, _ = replay(f, order, draws, "adaptive", 1.0)
    for t in (0, 3, 7):
        alt = f.totals.copy()
        future = np.setdiff1d(np.arange(len(alt)), seq[0, :t])
        alt[future] *= np.arange(2, len(future) + 2)[:, None]
        g = Fields(f.xy, f.radius, f.strata, f.candidates, f.eligible, alt)
        seq2, p2, _ = replay(g, order, draws, "adaptive", 1.0)
        np.testing.assert_array_equal(seq[:, : t + 1], seq2[:, : t + 1])
        close(p[:, : t + 1], p2[:, : t + 1])
    prior = np.array([3.0, 0.8, 1.0])
    seq, p, _ = replay(f, order, draws, "image_feedback", 0.5, known_variances=prior)
    for t in (0, 3, 7):
        alt = f.totals.copy()
        hidden = np.setdiff1d(np.arange(len(alt)), seq[0, :t])
        alt[hidden] *= np.arange(2, len(hidden) + 2)[:, None]
        g = Fields(f.xy, f.radius, f.strata, f.candidates, f.eligible, alt)
        changed, prob, _ = replay(g, order, draws, "image_feedback", 0.5, known_variances=prior)
        np.testing.assert_array_equal(changed[:, : t + 1], seq[:, : t + 1])
        close(prob[:, : t + 1], p[:, : t + 1])
    return checked


def metadata(source):
    folders = (source, source / "holdout", source / "feedback")
    manifests = [read(folder / "transfer-sources.json") for folder in folders]
    for key in ("plateifu", "mangaid"):
        ids = [t[key] for m in manifests for t in m["targets"]]
        assert len(ids) == len(set(ids)) == 320
    for folder, manifest in zip(folders, manifests, strict=True):
        images = read(folder / "legacy-sources.json")
        assert set(images) == {t["plateifu"] for t in manifest["targets"]}
        assert all("sha256" in row for row in images.values())
        for row in manifest["files"]:
            assert "sha256" in row or row.get("status") == "HTTP 404"
    with gzip.open(source / "phangs-dr11.fits.gz", "rb") as f:
        blob = f.read()
    with fits.open(io.BytesIO(blob)) as ff:
        assert ff[1].header["NAXIS2"] == 31399 and ff[1].header["TFIELDS"] == 75
    assert (
        hashlib.sha256(blob).hexdigest()
        == "07362c128769bba950cff584e6ddd546008d87a455b4bcc145d773f455e355c9"
    )
    for filename in ("P-0006.md", "P-0007.md", "P-0008.md", "P-0009.md", "P-0010.md", "P-0011.md"):
        assert (ROOT / "protocols" / filename).is_file()


def check_native(source, cache):
    assets = {}

    def add(folder, row):
        if "sha256" in row:
            path = folder / row["file"]
            if path in assets and assets[path] != (row["bytes"], row["sha256"]):
                raise ValueError(f"Conflicting source identities: {path}")
            assets[path] = row["bytes"], row["sha256"]

    for folder in (source, source / "holdout", source / "feedback"):
        for row in read(folder / "transfer-sources.json")["files"]:
            add(cache, row)
        for row in read(folder / "legacy-sources.json").values():
            add(cache / "legacy-dr9", row)
    califa = read(source / "califa-sources.json")
    add(cache, califa["combined"])
    for row in califa["hosts"].values():
        add(cache / "ecalifa", row)
    for path, (size, sha) in assets.items():
        assert path.stat().st_size == size, path
        with path.open("rb") as stream:
            assert hashlib.file_digest(stream, "sha256").hexdigest() == sha, path
    print(f"Native files verified: {len(assets):,}; bytes: {sum(v[0] for v in assets.values()):,}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DATA)
    parser.add_argument(
        "--native-cache", type=Path, help="Verify every original FITS size and digest."
    )
    args = parser.parse_args()
    metadata(args.source_dir)
    if args.native_cache:
        check_native(args.source_dir, args.native_cache)
    n = sql_phangs(args.source_dir)
    folds = crossfit_and_future(args.source_dir)
    actions = check_observing(args.source_dir)
    print(f"SQL: {n} eligible regions, 19 host endpoints. {folds} held-out tuning folds verified.")
    print(
        f"Future-field perturbations passed. Independently reconstructed traces over {actions:,} field decisions."
    )
