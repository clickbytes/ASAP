"""P-0081 independent local survey transfer of a CO-conditioned O/H proxy."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / ".git/asap-session-inputs"
PINS = ROOT / "research/xcold-allsmog-input-hashes.json"
CATALOGUES = {
    "xcoldgass-vizier.fits": "https://vizier.cfa.harvard.edu/viz-bin/asu-binfits?-source=J%2FApJS%2F233%2F22%2Fcatalog&-out.all=1&-out.max=unlimited",
    "allsmog-sample-cfa.tsv": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F604%2FA53%2Fsample&-out.all=1&-out.max=unlimited",
    "allsmog-co-cfa.tsv": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F604%2FA53%2Ftablec2&-out.max=unlimited",
}
EXPOSED_TRAINING = {10019, 9483, 48521, 113122, 50550, 42025, 42174, 33039, 109122, 20286, 41783}
SENTINELS = {-99.0, -999.0, -9999.0}
RATIOS = (0.79, 0.6, 1.0)


def numeric(value):
    try:
        converted = float(value)
    except (TypeError, ValueError):
        return math.nan
    return converted if math.isfinite(converted) and converted not in SENTINELS else math.nan


def coordinate_match(ra_degrees, dec_degrees, parent):
    coordinates = SkyCoord(ra=ra_degrees * u.deg, dec=dec_degrees * u.deg)
    return coordinates.match_to_catalog_sky(parent)[1].arcsec <= 5


def load_xcold(path):
    with fits.open(path, memmap=True) as hdus:
        table = hdus[1].data
        keys = Counter(table["GASS"])
        sky = SkyCoord(ra=table["RAJ2000"] * u.deg, dec=table["DEJ2000"] * u.deg)
        allowed = ("GASS", "logMstar", "logSFR-MPAJHU", "ZPP04-O3N2", "AGNClass", "Flag-CO",
                   "LCO-COR", "e_LCO-COR", "l_LCO-COR", "RAJ2000", "zSDSS")
        # Restrict the source rows passed to model selection to this allowlist.
        rows = np.rec.fromarrays([table[name] for name in allowed], names=allowed)
    training = []
    counts = Counter(input=len(rows))
    for row in rows:
        identifier = int(row["GASS"])
        if keys[identifier] != 1 or identifier in EXPOSED_TRAINING:
            counts["duplicate_or_exposed_key"] += 1
            continue
        mass, sfr, target, lco, err, ra, z = (numeric(row[k]) for k in (
            "logMstar", "logSFR-MPAJHU", "ZPP04-O3N2", "LCO-COR", "e_LCO-COR", "RAJ2000", "zSDSS"))
        if not (9 <= mass < 10 and int(row["AGNClass"]) == 1 and np.isfinite([sfr, target, ra, z]).all()):
            counts["outside_optical_tracer_or_missing_features"] += 1
            continue
        if int(row["Flag-CO"]) != 1 or str(row["l_LCO-COR"]).strip() or not (lco > 0 and err > 0):
            counts["missing_or_nondetected_CO"] += 1
            continue
        training.append((mass, sfr, math.log10(lco), target, ra, z))
    return np.asarray(training), sky, dict(counts)


def read_tsv(path):
    contents = [line for line in path.read_text(encoding="utf-8-sig").splitlines()
                if line.strip() and not line.startswith("#")]
    # VizieR TSV begins with names, units and a dashed separator.
    if len(contents) < 3 or not contents[2].startswith("--"):
        raise ValueError(f"{path.name}: unexpected tab-separated catalogue header")
    return list(csv.DictReader(io.StringIO("\n".join([contents[0], *contents[3:]])), delimiter="\t"))


def allsmog_key(row):
    return row["Samp"].strip(), int(row["Seq"])


def cleaned_name(row):
    return "".join(char for char in row["Name"].casefold() if char.isalnum())


def unique_rows(rows):
    keys = [allsmog_key(row) for row in rows]
    counts = Counter(keys)
    return {key: row for key, row in zip(keys, rows, strict=True) if counts[key] == 1}


def allsmog_score_rows(sample, co, parent):
    optical, radio = unique_rows(sample), unique_rows(co)
    common = set(optical) & set(radio)
    counts = Counter(sample_rows=len(sample), co_rows=len(co), unique_pairs=len(common))
    evaluation = []
    for key in sorted(common):
        if key[0] != "A":
            counts["not_APEX"] += 1
            continue
        s, c = optical[key], radio[key]
        if not cleaned_name(s) or cleaned_name(s) != cleaned_name(c):
            counts["name_disagrees"] += 1
            continue
        sky = SkyCoord(s["RAJ2000"].strip(), s["DEJ2000"].strip(), unit=(u.hourangle, u.deg))
        if coordinate_match(sky.ra.deg, sky.dec.deg, parent):
            counts["shares_sky_source_with_xcoldgass"] += 1
            continue
        mass, sfr, target, z = (numeric(s[k]) for k in ("logM*", "logSFR", "O3N2PP04", "zopt"))
        if not (9 <= mass < 10 and np.isfinite([sfr, target, z]).all()):
            counts["outside_optical_tracer_or_missing_features"] += 1
            continue
        lco, err = numeric(c["L'CO"]), numeric(c["e_L'CO"])
        if c["l_L'CO"].strip() or not (lco > 0 and err > 0):
            counts["missing_or_nondetected_CO"] += 1
            continue
        evaluation.append((mass, sfr, math.log10(lco) + 8, target, float(sky.ra.deg), z))
    return np.asarray(evaluation), dict(counts)


def design(x, with_co):
    return np.column_stack((np.ones(len(x)), x[:, :(3 if with_co else 2)]))


def fit(train, with_co):
    x = design(train, with_co)
    coeff, _, rank, _ = np.linalg.lstsq(x, train[:, 3], rcond=None)
    if rank != x.shape[1]:
        raise ValueError("training design is rank deficient")
    return coeff


def co_support(train, test, ratio):
    features = test[:, :3].copy()
    features[:, 2] -= math.log10(ratio)
    low, high = np.min(train[:, :3], axis=0), np.max(train[:, :3], axis=0)
    inside = (features >= low) & (features <= high)
    return features, np.all(inside, axis=1), (~inside).sum(axis=0).tolist()


def errors_report(residual):
    return {"mae_dex": float(np.mean(np.abs(residual))), "rmse_dex": float(np.sqrt(np.mean(residual ** 2))),
            "mean_signed_prediction_minus_label_dex": float(np.mean(residual)),
            "median_absolute_dex": float(np.median(np.abs(residual)))}


def evaluate(train, test):
    models = {name: fit(train, plus) for name, plus in (("mass_sfr", False), ("mass_sfr_co", True))}
    _, primary, _ = co_support(train, test, RATIOS[0])
    results = {}
    for ratio in RATIOS:
        x, mask, failures = co_support(train, test, ratio)
        y = test[mask, 3]
        row = {"supported_pairs": int(mask.sum()), "overlap_with_primary_count": int((mask & primary).sum()),
               "per_feature_outside_count": failures}
        if not mask.any():
            results[ratio] = row
            continue
        base = design(x[mask], False) @ models["mass_sfr"] - y
        active = design(x[mask], True) @ models["mass_sfr_co"] - y
        gain = np.abs(base) - np.abs(active)
        ra = test[mask, 4]
        boundary = float(np.median(ra))
        groups = [gain[ra < boundary], gain[ra >= boundary]]
        fold_means = [float(np.mean(half)) if len(half) else None for half in groups]
        supported = len(train) >= 40 and len(y) >= 20 and all(group.size for group in groups)
        row.update({"median_redshift": float(np.median(test[mask, 5])), "median_log_stellar_mass": float(np.median(x[mask, 0])),
                    "sky_RA_median_degrees": boundary, "RA_block_counts": [int(g.size) for g in groups],
                    "mass_sfr": errors_report(base), "mass_sfr_co": errors_report(active),
                    "paired_mean_mae_gain_dex": float(np.mean(gain)),
                    "paired_mae_gain_by_RA_block_dex": fold_means,
                    "support_met": bool(supported),
                    "primary_gate_passed": bool(np.mean(gain) >= 0.01 and all(g > 0 for g in fold_means))
                    if ratio == RATIOS[0] and supported else None})
        results[ratio] = row
    return {"train_rows": len(train), "candidate_test_rows": len(test),
            "train_median_redshift": float(np.median(train[:, 5])),
            "train_median_log_stellar_mass": float(np.median(train[:, 0])),
            "train_feature_order": ["log_stellar_mass", "log_sfr_mpa_jhu", "log_co10_equivalent_luminosity"],
            "train_feature_bounds": {"min": np.min(train[:, :3], axis=0).tolist(), "max": np.max(train[:, :3], axis=0).tolist()},
            "train_coefficients": {name: coeff.tolist() for name, coeff in models.items()}, "by_r21": results}


def self_test():
    assert math.isnan(numeric("-9999")) and numeric("1.2") == 1.2
    assert unique_rows([{"Samp": "A", "Seq": "1"}, {"Samp": "A", "Seq": "1"}]) == {}
    assert cleaned_name({"Name": " PGC-123 "}) == cleaned_name({"Name": "pgc123"})
    parent = SkyCoord([0] * u.deg, [0] * u.deg)
    assert coordinate_match(0, 0.001, parent)
    assert not coordinate_match(0, 0.003, parent)
    rng = np.random.default_rng(1081)
    covariates = rng.normal(size=(90, 3))
    target = 8.5 + 0.1 * covariates[:, 2]
    train = np.column_stack((covariates, target, np.arange(90), np.full(90, 0.02)))
    test = train[:45].copy()
    test[:, 2] += math.log10(0.79)
    result = evaluate(train, test)["by_r21"][0.79]
    assert result["supported_pairs"] == len(test) and result["primary_gate_passed"]
    assert result["mass_sfr_co"]["mae_dex"] < 1e-12
    altered = test.copy()
    altered[:, 3] += 1
    assert evaluate(train, test)["train_coefficients"] == evaluate(train, altered)["train_coefficients"]
    print("P-0081: eight synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "xcold-allsmog-oxygen-transfer.json")
    args = parser.parse_args()
    self_test()
    if not args.score:
        return
    pins = json.loads(PINS.read_text())
    for source, expected in pins.items():
        if hashlib.sha256((DATA / source).read_bytes()).hexdigest() != expected:
            raise ValueError(f"{source}: input hash mismatch")
    train, parent, train_counts = load_xcold(DATA / "xcoldgass-vizier.fits")
    sample, co = (read_tsv(DATA / f"allsmog-{name}-cfa.tsv") for name in ("sample", "co"))
    test, test_counts = allsmog_score_rows(sample, co, parent)
    result = {"protocol": "P-0081", "source_sha256": pins, "source_urls": CATALOGUES,
              "training_selection": train_counts, "evaluation_selection": test_counts}
    if len(train) < 4 or len(test) == 0:
        result.update(status="insufficient_input_support", train_rows=len(train), candidate_test_rows=len(test))
    else:
        result.update(status="scored", **evaluate(train, test))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
