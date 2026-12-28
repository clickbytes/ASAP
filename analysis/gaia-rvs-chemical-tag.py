"""P-0084 Gaia third-instrument fingerprint support and agreement."""
import argparse
import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import time

import numpy as np
import requests


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / ".git/asap-session-inputs"
spec = importlib.util.spec_from_file_location("solar_tag", Path(__file__).with_name("solar-fingerprint-cross-survey.py"))
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)
ROSTER = DATA / "gaia-rvs-chemical-roster.json"
ROSTER_PIN = ROOT / "research/gaia-rvs-chemical-roster-pin.json"
RESPONSE_PINS = ROOT / "research/gaia-rvs-chem-input-hashes.json"
STAGED_RESPONSES = DATA / "gaia-rvs-chem-staged-response-hashes.json"
ENDPOINT = "https://datalab.noirlab.edu/query/query"
ARCHIVE_TABLE = "gaia_dr3.astrophysical_parameters"
COORDINATES = ("Fe_H", "Mg_Fe", "Si_Fe", "Ca_Fe", "Ni_Fe")
GAIA_COLUMNS = ("source_id", "teff_gspspec", "logg_gspspec", "flags_gspspec", "mh_gspspec",
                "fem_gspspec", "mgfe_gspspec", "sife_gspspec", "cafe_gspspec", "nife_gspspec")
BATCH_SIZE = 250
TRACERS = {"dwarfs": (5000, 6300, 4.0, 4.8), "giants": (4000, 5200, 1.5, 3.3)}
SURVEYS = ("GALAH", "APOGEE", "Gaia")
PAIRS = ((0, 1), (0, 2), (1, 2))
UPPER_LIMIT_FLAGS = (16, 18, 22, 28, 32)
UNCERTAINTY_FLAGS = (17, 19, 23, 29, 33)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_existing_spectra():
    manifest = prior._read_manifest(prior.DEFAULT_MANIFEST)
    prior.inspect_schema(prior.DEFAULT_GALAH, "galah_dr4", manifest)
    prior.inspect_schema(prior.DEFAULT_APOGEE, "apogee_dr17", manifest)
    galah, _ = prior._read_galah(prior.DEFAULT_GALAH)
    apogee, _ = prior._read_apogee(prior.DEFAULT_APOGEE)
    aligned, _ = prior.exact_join(galah, apogee)
    return aligned


def roster_definition(aligned):
    return {tracer: sorted(aligned["source_id"][prior.tracer_mask(aligned, tracer)].tolist()) for tracer in TRACERS}


def freeze_roster():
    by_tracer = roster_definition(read_existing_spectra())
    ROSTER.write_text(json.dumps({"protocol": "P-0084", "source_ids": by_tracer}, separators=(",", ":")) + "\n",
                      encoding="utf-8")
    return {"protocol": "P-0084", "path": ROSTER.name, "sha256": digest(ROSTER),
            "tracer_counts": {name: len(ids) for name, ids in by_tracer.items()},
            "batch_size": BATCH_SIZE, "archive_table": ARCHIVE_TABLE, "endpoint": ENDPOINT,
            "allowed_gaia_columns": GAIA_COLUMNS}


def read_checked_roster():
    pin = json.loads(ROSTER_PIN.read_text())
    if pin["protocol"] != "P-0084" or pin["sha256"] != digest(ROSTER) or pin["batch_size"] != BATCH_SIZE:
        raise ValueError("Gaia query roster is missing its exact frozen pin")
    by_tracer = json.loads(ROSTER.read_text())["source_ids"]
    for name in TRACERS:
        identifiers = by_tracer[name]
        if identifiers != sorted(set(identifiers)) or any(not isinstance(i, int) or i <= 0 for i in identifiers):
            raise ValueError("Gaia query identifiers must be unique positive integers")
        if len(identifiers) != pin["tracer_counts"][name]:
            raise ValueError("Gaia query roster count changed")
    return by_tracer, pin


def query_batches(roster):
    ids = sorted(set().union(*roster.values()))
    return [ids[i:i + BATCH_SIZE] for i in range(0, len(ids), BATCH_SIZE)]


def validated_rows(payload, allowed_ids):
    if not payload.strip():
        raise ValueError("Gaia query did not return a CSV header")
    reader = csv.DictReader(io.StringIO(payload.decode("utf-8-sig")))
    if tuple(reader.fieldnames or ()) != GAIA_COLUMNS:
        raise ValueError("Gaia response headers differ from the frozen allowlist")
    results = []
    seen = set()
    allowed = set(allowed_ids)
    for row in reader:
        identifier = int(row["source_id"])
        if identifier in seen or identifier not in allowed:
            raise ValueError("Gaia response has a duplicate or out-of-batch identifier")
        seen.add(identifier)
        results.append(row)
    return results


def fetch_batch(item):
    ordinal, ids = item
    sql = f"SELECT {','.join(GAIA_COLUMNS)} FROM {ARCHIVE_TABLE} WHERE source_id IN ({','.join(map(str, ids))})"
    path = DATA / f"gaia-rvs-chem-batch-{ordinal:03d}.csv"
    if path.is_file() and path.stat().st_size:
        rows = validated_rows(path.read_bytes(), ids)
        return {"file": path.name, "sha256": digest(path), "rows": len(rows),
                "query_sha256": hashlib.sha256(sql.encode("ascii")).hexdigest()}
    payload = None
    for attempt in range(4):
        response = requests.get(ENDPOINT, params={"sql": sql, "ofmt": "csv", "async": "false"},
                                headers={"X-DL-AuthToken": "anonymous.0.0.anon_access", "Accept": "text/csv"},
                                timeout=45)
        if response.ok:
            payload = response.content
            break
        capacity_error = response.status_code == 400 and "too many clients already" in response.text
        if (response.status_code not in (429, 500, 502, 503, 504) and not capacity_error) or attempt == 3:
            raise RuntimeError(f"Gaia query batch {ordinal} returned HTTP {response.status_code}")
        time.sleep(5 * (attempt + 1))
    rows = validated_rows(payload, ids)
    path.write_bytes(payload)
    return {"file": path.name, "sha256": digest(path), "rows": len(rows),
            "query_sha256": hashlib.sha256(sql.encode("ascii")).hexdigest()}


def fetch_responses(roster, pin):
    batches = query_batches(roster)
    entries = [fetch_batch(item) for item in enumerate(batches, start=1)]
    manifest = {"protocol": "P-0084", "roster_sha256": pin["sha256"], "endpoint": ENDPOINT,
                "archive_table": ARCHIVE_TABLE, "columns": GAIA_COLUMNS, "batches": entries}
    STAGED_RESPONSES.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"batches": len(batches), "returned_rows": sum(row["rows"] for row in manifest["batches"]),
                      "staged_manifest": STAGED_RESPONSES.name}))


def gaia_good_flags(flags):
    if len(flags) < 33 or not flags[:33].isascii() or not flags[:33].isdigit():
        return False
    return (all(value in "01" for value in flags[:13]) and flags[7] == flags[12] == "0"
            and all(flags[pos - 1] == "0" for pos in UPPER_LIMIT_FLAGS)
            and all(flags[pos - 1] in "01" for pos in UNCERTAINTY_FLAGS))


def number(raw):
    return float(raw) if raw not in (None, "", "null", "NULL") else float("nan")


def abundances(record):
    return np.array([number(record["mh_gspspec"]) + number(record["fem_gspspec"]),
                     *(number(record[column]) for column in GAIA_COLUMNS[6:])])


def in_broad_support(values):
    return bool(np.isfinite(values).all() and np.all(np.abs(values) <= (0.7, 0.5, 0.5, 0.5, 0.5)))


def fold_metrics(values, names):
    labels = [prior._label(values[i], names) for i in range(3)]
    distances = [prior._normalized_distance(values[i], names) for i in range(3)]
    union = int(np.logical_or.reduce(labels).sum())
    intersection = int(np.logical_and.reduce(labels).sum())
    pairwise = {}
    for i, j in PAIRS:
        pairwise[f"{SURVEYS[i]}_{SURVEYS[j]}"] = {
            "jaccard": prior._jaccard(labels[i], labels[j]),
            "rank_rho": prior.spearman(distances[i], distances[j]),
            "median_signed_coordinate_difference_dex": np.median(values[i] - values[j], axis=0).tolist(),
            "median_absolute_coordinate_difference_dex": np.median(np.abs(values[i] - values[j]), axis=0).tolist(),
        }
    return {"triple_union_positive": union, "triple_intersection_positive": intersection,
            "triple_jaccard": intersection / union if union else None, "pairs": pairwise}


def agreement(values, ra):
    if not len(ra):
        return {"support_met": False, "registered_replication": None, "folds": []}
    cuts = prior.ra_quartile_cuts(ra)
    splits = prior.assign_ra_quartiles(ra, cuts)
    out = []
    for fold in range(4):
        test = splits == fold
        if not test.any() or test.all():
            out.append({"fold": fold, "heldout_rows": int(test.sum()), "supported": False})
            continue
        offsets = np.median(values[0:1, ~test, :] - values[:, ~test, :], axis=1)
        held = values[:, test, :]
        adjusted = held + offsets[:, None, :]
        metrics = {arm: {label: fold_metrics(fold_values, names)
                         for label, names in (("iron_only", ("fe_h",)), ("multielement", prior.MAIN_ABUNDANCES))}
                   for arm, fold_values in (("raw", held), ("calibrated", adjusted))}
        supported = int(test.sum()) >= 50 and all(arm["multielement"]["triple_union_positive"] >= 10
                                                  for arm in metrics.values())
        out.append({"fold": fold, "heldout_rows": int(test.sum()), "supported": supported,
                    "training_offsets_dex": offsets.tolist(), "agreement": metrics})
    supported = all(row["supported"] for row in out)
    summaries = {}
    if supported:
        for arm in ("raw", "calibrated"):
            summaries[arm] = {}
            for label in ("iron_only", "multielement"):
                reports = [row["agreement"][arm][label] for row in out]
                triple = [r["triple_jaccard"] for r in reports]
                pair_components = {name: [r["pairs"][name]["jaccard"] for r in reports]
                                   for name in reports[0]["pairs"]}
                summaries[arm][label] = {
                    "triple_jaccard": float(np.mean(triple)) if None not in triple else None,
                    "pairwise_jaccard": {key: float(np.mean(vals)) if None not in vals else None
                                         for key, vals in pair_components.items()},
                }
    replicated = None
    if supported:
        main = summaries["calibrated"]["multielement"]
        replicated = (main["triple_jaccard"] is not None and main["triple_jaccard"] >= 0.50
                      and all(x is not None and x >= 0.65 for x in main["pairwise_jaccard"].values()))
    return {"support_met": supported, "registered_replication": replicated, "RA_cuts_degrees": cuts.tolist(),
            "folds": out, "equal_block_summaries": summaries}


def score(aligned, roster, response):
    output = {}
    for tracer, (t_min, t_max, g_min, g_max) in TRACERS.items():
        identifiers = set(roster[tracer])
        selected = {i: ix for ix, i in enumerate(aligned["source_id"]) if i in identifiers}
        counts = {"roster": len(roster[tracer]), "returned": 0, "valid_gaia_tracer": 0,
                  "valid_gaia_quality_flags": 0, "joint_abundance_and_RA_support": 0}
        arrays, ras = [], []
        for identifier, index in selected.items():
            if identifier not in response:
                continue
            counts["returned"] += 1
            row = response[identifier]
            teff, gravity = number(row["teff_gspspec"]), number(row["logg_gspspec"])
            if not (t_min <= teff <= t_max and g_min <= gravity <= g_max):
                continue
            counts["valid_gaia_tracer"] += 1
            if not gaia_good_flags(row["flags_gspspec"]):
                continue
            counts["valid_gaia_quality_flags"] += 1
            vals = (aligned["galah"]["abundances"][index, :5], aligned["apogee"]["abundances"][index, :5], abundances(row))
            ra = float(aligned["apogee"]["ra"][index])
            if not all(in_broad_support(v) for v in vals) or not (0 <= ra < 360):
                continue
            counts["joint_abundance_and_RA_support"] += 1
            ras.append(ra)
            arrays.append(vals)
        array = np.asarray(arrays, dtype=float).reshape((-1, 3, 5)).transpose((1, 0, 2))
        metrics = agreement(array, np.asarray(ras))
        if tracer != "dwarfs":
            metrics["registered_replication"] = None
        output[tracer] = {"selection": counts, **metrics}
    return output


def load_pinned_responses(roster, pin):
    manifest = json.loads(RESPONSE_PINS.read_text())
    batches = query_batches(roster)
    if manifest["protocol"] != "P-0084" or manifest["roster_sha256"] != pin["sha256"] or len(manifest["batches"]) != len(batches):
        raise ValueError("Gaia outcomes lack all frozen response hashes")
    response = {}
    for batch, entry in zip(batches, manifest["batches"], strict=True):
        path = DATA / entry["file"]
        if digest(path) != entry["sha256"]:
            raise ValueError("Gaia response digest mismatch")
        rows = validated_rows(path.read_bytes(), batch)
        if len(rows) != entry["rows"]:
            raise ValueError("Gaia response cardinality mismatch")
        response.update({int(row["source_id"]): row for row in rows})
    return response, manifest


def self_test():
    assert gaia_good_flags("0" * 41)
    assert not gaia_good_flags("0" * 7 + "1" + "0" * 33)
    assert not gaia_good_flags("0" * 31 + "1" + "0" * 9)
    assert not gaia_good_flags("0" * 32 + "2" + "0" * 8)
    row = dict(zip(GAIA_COLUMNS, ("101", "5500", "4.5", "0"*41, "0.2", "-0.1", "0", "0", "0", "0"), strict=True))
    np.testing.assert_array_equal(abundances(row), [0.1, 0, 0, 0, 0])
    sample = (",".join(GAIA_COLUMNS) + "\n" + ",".join(row.values())).encode()
    assert validated_rows(sample, [101]) == [row]
    try:
        validated_rows(b"", [101])
    except ValueError:
        pass
    else:
        raise AssertionError("an empty transport body is not an authoritative empty result")
    distances = np.linspace(-0.2, 0.2, 240)
    g = np.column_stack((distances, np.zeros((240, 4))))
    a = g + 0.08
    cross = agreement(np.stack((g, a, g - 0.08)), np.tile(np.arange(4), 60))
    assert cross["support_met"] and cross["registered_replication"]
    assert not agreement(np.zeros((3, 4, 5)), np.arange(4))["support_met"]
    expected = fold_metrics(np.zeros((3, 3, 5)), prior.MAIN_ABUNDANCES)
    assert expected["triple_jaccard"] == 1
    print("P-0084: ten synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--roster-only", action="store_true")
    mode.add_argument("--fetch", action="store_true")
    mode.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "gaia-rvs-chemical-tag-report.json")
    args = parser.parse_args()
    self_test()
    if args.roster_only:
        print(json.dumps(freeze_roster(), indent=2))
    if args.fetch:
        roster, pin = read_checked_roster()
        fetch_responses(roster, pin)
    if args.score:
        roster, pin = read_checked_roster()
        response, response_manifest = load_pinned_responses(roster, pin)
        aligned = read_existing_spectra()
        if roster_definition(aligned) != roster:
            raise ValueError("local parent spectra do not reproduce the frozen Gaia roster")
        result = {"protocol": "P-0084", "roster": pin, "gaia_responses": response_manifest,
                  "coordinate_order": COORDINATES, "survey_order": SURVEYS, "tracers": score(aligned, roster, response)}
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
