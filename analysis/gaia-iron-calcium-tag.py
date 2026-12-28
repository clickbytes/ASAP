"""P-0114 common support for a two-coordinate Gaia/GALAH/APOGEE tag."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PIN_FILE = ROOT / "research/gaia-iron-calcium-input-hashes.json"
spec = importlib.util.spec_from_file_location("p0114_gaia", ROOT / "analysis/gaia-rvs-chemical-tag.py")
gaia = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gaia)
NAMES = ("fe_h", "ca_fe")


def quality_stages(flags):
    numeric = len(flags) >= 29 and flags[:29].isascii() and flags[:29].isdigit()
    atmosphere = (numeric and all(value in "01" for value in flags[:13])
                  and flags[7] == flags[12] == "0")
    iron = atmosphere and flags[27] == "0" and flags[28] in "01"
    calcium = iron and flags[21] == "0" and flags[22] in "01"
    return atmosphere, iron, calcium


def tag_metrics(values, dimension):
    widths = np.array([.15, .10])[:dimension]
    tagged = np.all(np.abs(values[:, :, :dimension]) <= widths, axis=2)
    union = int(np.logical_or.reduce(tagged).sum())
    intersection = int(np.logical_and.reduce(tagged).sum())
    pairwise = {
        f"{gaia.SURVEYS[i]}_{gaia.SURVEYS[j]}": {
            "jaccard": gaia.prior._jaccard(tagged[i], tagged[j]),
        } for i, j in gaia.PAIRS
    }
    return {"triple_union_positive": union, "triple_intersection_positive": intersection,
            "triple_jaccard": intersection / union if union else None, "pairs": pairwise}


def assess(values, ra):
    if not len(ra):
        return {"support_met": False, "registered_replication": None, "folds": []}
    cuts = gaia.prior.ra_quartile_cuts(ra)
    blocks = gaia.prior.assign_ra_quartiles(ra, cuts)
    folds = []
    for fold in range(4):
        test = blocks == fold
        if not test.any() or test.all():
            folds.append({"fold": fold, "heldout_rows": int(test.sum()), "supported": False})
            continue
        training = values[:, ~test]
        biases = np.median(training[0:1] - training, axis=1)
        raw = values[:, test]
        aligned = raw + biases[:, None, :]
        measurements = {arm: {label: tag_metrics(array, dimension)
                              for label, dimension in (("iron_only", 1), ("iron_calcium", 2))}
                        for arm, array in (("raw", raw), ("calibrated", aligned))}
        supported = test.sum() >= 50 and all(
            measures["iron_calcium"]["triple_union_positive"] >= 10 for measures in measurements.values())
        folds.append({"fold": fold, "heldout_rows": int(test.sum()), "supported": bool(supported),
                      "training_offsets_dex": biases.tolist(), "agreement": measurements})
    support = all(fold["supported"] for fold in folds)
    averaged = {}
    if support:
        for arm in ("raw", "calibrated"):
            by_arm = {}
            for label in ("iron_only", "iron_calcium"):
                measurements = [fold["agreement"][arm][label] for fold in folds]
                pair_names = measurements[0]["pairs"].keys()
                by_arm[label] = {"triple_jaccard": average_gated([m["triple_jaccard"] for m in measurements]),
                                 "pairwise_jaccard": {key: average_gated([m["pairs"][key]["jaccard"]
                                                                         for m in measurements])
                                                      for key in pair_names}}
            averaged[arm] = by_arm
    primary = averaged["calibrated"]["iron_calcium"] if support else {}
    coefficients = list(primary.get("pairwise_jaccard", {}).values())
    triple = primary.get("triple_jaccard")
    return {"support_met": support, "folds": folds, "ra_cut_degrees": cuts.tolist(),
            "equal_fold_agreement": averaged, "registered_replication": (
                triple is not None and triple >= .50 and all(c is not None and c >= .65 for c in coefficients)
                if support else None)}


def average_gated(values):
    return float(np.mean(values)) if None not in values else None


def score():
    roster, roster_pin = gaia.read_checked_roster()
    responses, _ = gaia.load_pinned_responses(roster, roster_pin)
    aligned = gaia.read_existing_spectra()
    if gaia.roster_definition(aligned) != roster:
        raise ValueError("the parent overlap does not reproduce the frozen Gaia roster")
    position = {id_: index for index, id_ in enumerate(aligned["source_id"])}
    result = {}
    for tracer, (tmin, tmax, gmin, gmax) in gaia.TRACERS.items():
        counts = {"roster": len(roster[tracer]), "returned": 0, "valid_gaia_tracer": 0,
                  "first_13_flags": 0, "iron_flags": 0, "calcium_flags": 0, "joint_abundance_and_ra_support": 0}
        values, ras = [], []
        for id_ in roster[tracer]:
            if id_ not in responses:
                continue
            row = responses[id_]
            counts["returned"] += 1
            if not (tmin <= gaia.number(row["teff_gspspec"]) <= tmax and
                    gmin <= gaia.number(row["logg_gspspec"]) <= gmax):
                continue
            counts["valid_gaia_tracer"] += 1
            stages = quality_stages(row["flags_gspspec"])
            for key, passed in zip(("first_13_flags", "iron_flags", "calcium_flags"), stages):
                counts[key] += int(passed)
            if not stages[-1]:
                continue
            index = position[id_]
            triplet = np.stack((aligned["galah"]["abundances"][index, [0, 3]],
                                aligned["apogee"]["abundances"][index, [0, 3]], gaia.abundances(row)[[0, 3]]))
            ra = float(aligned["apogee"]["ra"][index])
            if not np.all(np.isfinite(triplet) & (np.abs(triplet) <= [.7, .5])) or not 0 <= ra < 360:
                continue
            counts["joint_abundance_and_ra_support"] += 1
            values.append(triplet)
            ras.append(ra)
        fits = assess(np.asarray(values).reshape(-1, 3, 2).transpose(1, 0, 2), np.asarray(ras))
        result[tracer] = {"selection": counts, "primary_dwarf_test": tracer == "dwarfs", **fits}
    return result


def self_test():
    assert quality_stages("0" * 29) == (True, True, True)
    assert quality_stages("0" * 21 + "1" + "0" * 7) == (True, True, False)
    assert quality_stages("0" * 27 + "1" + "0") == (True, False, False)
    assert quality_stages("0" * 7 + "1" + "0" * 21) == (False, False, False)
    rng = np.random.default_rng(1)
    n = 240
    base = rng.uniform(-.06, .06, size=(n, 2))
    other = base + np.array([.25, .2])
    heldout_only = other.copy()
    heldout_only[:60] += .2
    predictions = assess(np.stack((base, heldout_only, base)), np.arange(n))
    assert predictions["support_met"]
    assert np.allclose(predictions["folds"][0]["training_offsets_dex"][1], [-.25, -.2])
    prediction = assess(np.stack((base, other, base)), np.arange(n))
    assert prediction["registered_replication"]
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
    pins = json.loads(PIN_FILE.read_text())
    for name, sha in pins["inputs"].items():
        with (ROOT / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"input digest mismatch: {name}")
    result = {"protocol": "P-0114", "coordinates": NAMES, "pins": pins, "same_roster_as_p0084": True,
              "tracers": score(), "synthetic_assertions": checks, "runtime_seconds": perf_counter() - start}
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
