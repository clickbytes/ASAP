"""I-0136: the flux-weighted mixing difference D under several abundance indicators (post hoc).

python -B analysis/p0143/mixing/compute.py [--fetch] [--cache-dir DIR] [--out-dir DIR]
Writes OUT/mixing-indicators.json (aggregates only).
"""
import argparse
import hashlib
import json
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np

COLS = ("hb", "o3", "ha", "n2", "s2")
K = dict(hb=3.61, o3=3.47, ha=2.53, n2=2.52, s2=2.43)


def lg(x):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log10(x)


def q_o3n2(f):
    return lg(f[..., 1] / f[..., 0]) - lg(f[..., 3] / f[..., 2])


def q_n2(f):
    return lg(f[..., 3] / f[..., 2])


def q_d16(f):
    return lg(f[..., 3] / f[..., 4]) + 0.264 * q_n2(f)


def scal(f):
    ebv = np.clip(2.5 / (K["hb"] - K["ha"]) * lg(f[..., 2] / f[..., 0] / 2.86), 0, None)
    c = {name: f[..., i] * 10 ** (0.4 * K[name] * ebv) for i, name in enumerate(COLS)}
    r3, n2, s2 = 1.333 * c["o3"] / c["hb"], 1.333 * c["n2"] / c["hb"], c["s2"] / c["hb"]
    a, b, s = lg(r3 / s2), lg(n2), lg(s2)
    upper = 8.424 + 0.030 * a + 0.751 * b + (-0.349 + 0.182 * a + 0.508 * b) * s
    lower = 8.072 + 0.789 * a + 0.726 * b + (1.069 - 0.170 * a + 0.022 * b) * s
    return np.where(b >= -0.6, upper, lower)


# name: (calibrated value, range variable, low, high, needs [SII])
INDICATORS = {
    "O3N2_M13": (lambda f: 8.533 - 0.214 * q_o3n2(f), q_o3n2, -1.1, 1.7, False),
    "O3N2_PP04": (lambda f: 8.73 - 0.32 * q_o3n2(f), q_o3n2, -1.0, 1.9, False),
    "N2_M13": (lambda f: 8.743 + 0.462 * q_n2(f), q_n2, -1.6, -0.2, False),
    "N2_PP04lin": (lambda f: 8.90 + 0.57 * q_n2(f), q_n2, -2.5, -0.3, False),
    "N2_PP04cub": (lambda f: np.polyval([0.32, 1.26, 2.03, 9.37], q_n2(f)), q_n2, -2.5, -0.3, False),
    "N2S2Ha_D16": (lambda f: 8.77 + q_d16(f) + 0.45 * (q_d16(f) + 0.3) ** 5, q_d16, -1.1, 0.5, True),
    "Scal_PG16": (scal, scal, 7.0, 8.8, True),
}


NEEDS = {"O3N2": ("hb", "o3", "n2"), "N2": ("n2",), "N2S2Ha": ("n2", "s2")}


def bootstrap(values):
    d = np.asarray(values, float)
    draws = np.random.default_rng(27071).integers(len(d), size=(10000, len(d)))
    return dict(n_hosts=len(d), positive=int((d > 0).sum()), negative=int((d < 0).sum()),
                median=float(np.median(d)),
                ci95=np.quantile(np.median(d[draws], axis=1), [.025, .975]).tolist())


def host_values(f, name, equal=False, ranged=False):
    """D and its terms for one host; None when the host does not support the indicator."""
    y, x, lo, hi, sulfur = INDICATORS[name]
    f = f[np.isfinite(y(f))]
    if sulfur:
        f = f[f[:, 4] > 0]
    inside = (x(f) > lo) & (x(f) < hi)
    if ranged:
        f = f[inside]
    if len(f) < (30 if ranged else 2):
        return None
    total = f.sum(axis=0)
    xp = float(x(total))
    if not np.isfinite(y(total)) or (ranged and not lo < xp < hi):
        return None
    w = np.full(len(f), 1 / len(f)) if equal else f[:, 2] / f[:, 2].sum()
    out = dict(D=float(y(total) - w @ y(f)), rows=len(f), outside=int((~inside).sum()) if not ranged else 0,
               pooled_outside=int(not lo < xp < hi))
    # Gaps of ratios over H-alpha, with the H-alpha weights that make them non-negative.
    ha = f[:, 2] / f[:, 2].sum()
    gap = {c: float(lg(total[i] / total[2]) - ha @ lg(f[:, i] / f[:, 2]))
           for i, c in ((0, "hb"), (1, "o3"), (3, "n2"), (4, "s2"))
           if c in NEEDS.get(name.split("_")[0], ())}
    assert all(v > -1e-12 for v in gap.values())
    terms = {}
    if not equal:
        if name.startswith("O3N2"):
            c = 0.214 if name.endswith("M13") else 0.32
            terms = dict(oxygen=-c * gap["o3"], balmer=c * gap["hb"], nitrogen=c * gap["n2"])
        elif name in ("N2_M13", "N2_PP04lin"):
            terms = dict(nitrogen=(0.462 if name == "N2_M13" else 0.57) * gap["n2"])
        elif name == "N2_PP04cub":
            mean_x = float(w @ x(f))
            at_mean = float(np.polyval([0.32, 1.26, 2.03, 9.37], mean_x))
            terms = dict(ratio_mixing=float(y(total)) - at_mean, curvature=at_mean - float(w @ y(f)))
        elif name == "N2S2Ha_D16":
            terms = dict(nitrogen=1.264 * gap["n2"], sulphur=-gap["s2"])
            terms["curvature"] = out["D"] - terms["nitrogen"] - terms["sulphur"]
        if terms:
            assert abs(sum(terms.values()) - out["D"]) < 1e-9
    out["terms"] = terms
    return out


def summarise(hosts, name, **kw):
    rows = [r for r in (host_values(f, name, **kw) for f in hosts.values()) if r]
    if not rows:
        return dict(n_hosts=0)
    out = bootstrap([r["D"] for r in rows])
    n = sum(r["rows"] for r in rows)
    out.update(rows=n, share_rows_outside_range=sum(r["outside"] for r in rows) / n,
               hosts_pooled_outside_range=sum(r["pooled_outside"] for r in rows),
               terms={k: bootstrap([r["terms"][k] for r in rows]) for k in rows[0]["terms"]})
    return out


def stack(hb, o3, ha, n2, s2):
    return np.column_stack([np.asarray(v, float) for v in (hb, o3, ha, n2, s2)])


def phangs(root):
    from catalog import load_catalog, parent_mask, select
    t = load_catalog(root / "results/nebulae/phangs-dr11.fits.gz")
    good = select(t)[0]
    f = stack(*(t[c + "_FLUX"] for c in ("HB4861", "OIII5006", "HA6562", "NII6583")),
              t["SII6716_FLUX"] + t["SII6730_FLUX"])
    sn = np.ones(len(good), bool)
    for c in ("HA6562", "NII6583"):
        sn &= (t[c + "_FLUX_ERR"] > 0) & (t[c + "_FLUX"] >= 5 * t[c + "_FLUX_ERR"])
    alt = parent_mask(t) & sn & (q_n2(f) < -0.4)
    names = np.unique(t["GAL_NAME"])
    return ({h: f[good & (t["GAL_NAME"] == h)] for h in names},
            {h: f[alt & (t["GAL_NAME"] == h)] for h in names})


def manga(root):
    from transfer import manga_measurements
    data = root / "results/nebulae"
    manifest = json.loads((data / "transfer-sources.json").read_bytes())
    published = json.loads((data / "manga-transfer.json").read_bytes())["primary"]["hosts"]
    main, alt = {}, {}
    with np.load(data / "manga-spaxels.npz") as z:
        for target in manifest["targets"]:
            h = target["plateifu"]
            p = {k.split("__", 1)[1]: z[k] for k in z.files if k.startswith(h + "__")}
            flux = p["EMLINE_GFLUX"].reshape(6, -1).T.astype(float)
            f = stack(flux[:, 0], flux[:, 1], flux[:, 2], flux[:, 3], flux[:, 4] + flux[:, 5])
            if h in published:
                main[h] = f[manga_measurements(p)[2]]
            ivar = p["EMLINE_GFLUX_IVAR"].reshape(6, -1).T.astype(float)
            mask = p["EMLINE_GFLUX_MASK"].reshape(6, -1).T
            ew, em = p["EMLINE_GEW"].ravel(), p["EMLINE_GEW_MASK"].ravel()
            keep = (em == 0) & np.isfinite(ew) & (ew > 6)
            for i in (2, 3):
                keep &= (mask[:, i] == 0) & (ivar[:, i] > 0) & (flux[:, i] > 0)
                keep &= flux[:, i] * np.sqrt(np.clip(ivar[:, i], 0, None)) >= 5
            keep &= q_n2(f) < -0.4
            if keep.sum() >= 30:
                alt[h] = f[keep]
    return main, alt


def fetch_califa(manifest, cache):
    jobs = [(manifest["combined"], cache / manifest["combined"]["file"])]
    jobs += [(r, cache / "ecalifa" / r["file"]) for r in manifest["hosts"].values() if "file" in r]
    (cache / "ecalifa").mkdir(parents=True, exist_ok=True)

    def get(job):
        row, path = job
        if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]:
            return
        blob = urllib.request.urlopen(row["url"], timeout=120).read()
        if hashlib.sha256(blob).hexdigest() != row["sha256"]:
            raise ValueError(f"{path.name}: checksum differs from the manifest")
        path.write_bytes(blob)

    with ThreadPoolExecutor(6) as pool:
        list(pool.map(get, jobs))


def califa(root, cache, fetch):
    from astropy.io import fits
    data = root / "results/nebulae"
    manifest = json.loads((data / "califa-sources.json").read_bytes())
    published = json.loads((data / "califa-transfer.json").read_bytes())
    if fetch:
        fetch_califa(manifest, cache)
    with fits.open(cache / manifest["combined"]["file"]) as h:
        ids_all = {str(r).strip() for r in h[1].data["hiiregid"]}
    main, alt = {}, {}
    # Hosts already excluded as PHANGS overlaps stay excluded; hosts without O3N2 support can enter R_noO3.
    for host, row in manifest["hosts"].items():
        if "PHANGS" in published["excluded"].get(host, "") or "sha256" not in row:
            continue
        path = cache / "ecalifa" / row["file"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError(f"{host}: eCALIFA checksum")
        with fits.open(path, memmap=False) as ff:
            t = ff[1].data
            keep = np.array([str(s).strip() in ids_all for s in t["hiiregid"]])
            flux = {c: np.array(t["flux" + c], float) for c in
                    ("hb4861", "oiii5006", "ha6562", "nii6583", "sii6716", "sii6730")}
            sn = {c: (np.array(t["e_flux" + c], float) > 0) & (flux[c] >= 5 * np.array(t["e_flux" + c], float))
                  for c in ("hb4861", "oiii5006", "ha6562", "nii6583")}
        f = stack(flux["hb4861"], flux["oiii5006"], flux["ha6562"], flux["nii6583"],
                  flux["sii6716"] + flux["sii6730"])
        f[~np.isfinite(f[:, 4]), 4] = -1
        if host in published["hosts"]:
            q = q_o3n2(f)
            m = keep & np.logical_and.reduce(list(sn.values())) & (q > -1.1) & (q < 1.7)
            main[host] = f[m]
        m = keep & sn["ha6562"] & sn["nii6583"] & (q_n2(f) < -0.4)
        if m.sum() >= 30:
            alt[host] = f[m]
    return main, alt


def check_published(root, survey, hosts):
    data = root / "results/nebulae"
    if survey == "PHANGS":
        return
    name, path = (("manga", "manga-transfer.json") if survey == "MaNGA" else ("califa", "califa-transfer.json"))
    saved = json.loads((data / path).read_bytes())
    saved = saved["primary"]["hosts"] if name == "manga" else saved["hosts"]
    assert set(saved) == set(hosts)
    for h, f in hosts.items():
        assert abs(host_values(f, "O3N2_M13")["D"] - saved[h]["D"]) < 1e-6, (survey, h)


def main():
    here = Path(__file__).resolve()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=here.parents[3])
    p.add_argument("--cache-dir", type=Path)
    p.add_argument("--out-dir", type=Path)
    p.add_argument("--fetch", action="store_true", help="download missing eCALIFA files (78 MB, pinned)")
    a = p.parse_args()
    cache = a.cache_dir or a.root / "data-local/nebulae"
    out = a.out_dir or a.root / "results"
    sys.path.insert(0, str(a.root / "analysis/nebulae"))
    surveys = dict(PHANGS=phangs(a.root), MaNGA=manga(a.root), eCALIFA=califa(a.root, cache, a.fetch))
    result = dict(record="I-0136", status="post hoc, exploratory", unit="dex",
                  sign="D = Y(summed flux) - weighted mean of Y(element flux)", surveys={})
    for survey, (hosts, alt) in surveys.items():
        check_published(a.root, survey, hosts)
        block = {}
        for name in INDICATORS:
            block[name] = dict(R_pub=summarise(hosts, name), R_range=summarise(hosts, name, ranged=True),
                               W_equal=summarise(hosts, name, equal=True))
            if name.startswith("N2_"):
                block[name]["R_noO3"] = summarise(alt, name)
            for rule, r in block[name].items():
                if r["n_hosts"]:
                    print(f"{survey:8s} {name:11s} {rule:8s} hosts={r['n_hosts']:3d} +{r['positive']:3d} -{r['negative']:3d} "
                          f"med={r['median']:+.5f} [{r['ci95'][0]:+.5f},{r['ci95'][1]:+.5f}] out={r['share_rows_outside_range']:.3f}")
                    if rule == "R_pub" and r["terms"]:
                        print("           terms", {k: (round(v["median"], 5), v["positive"], v["negative"]) for k, v in r["terms"].items()})
        result["surveys"][survey] = block
    out.mkdir(parents=True, exist_ok=True)
    (out / "mixing-indicators.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n",
                                               encoding="utf-8", newline="\n")
    print("wrote", out / "mixing-indicators.json")


if __name__ == "__main__":
    main()
