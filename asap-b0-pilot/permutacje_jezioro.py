"""Replay exactly 100 orders of five archived observations of lake-water particles."""
import argparse
import hashlib
import itertools
import json
import math
import statistics
import urllib.request
from collections import Counter
from pathlib import Path

import xlrd


ROOT = Path(__file__).resolve().parent
REV = "4d637283051de654c8c49683b509cd9db6d7e199"
NAME = "10533_2025_1284_MOESM1_ESM.xls"
URL = f"https://raw.githubusercontent.com/clickbytes/recurrent-abiogenesis/{REV}/analysis/lake-particles/{NAME}"
CHECKSUM = "a5b964c2bb7852c12c94622834e909d9ea081138e4877660ada603733e8d364f"
LABELS = {
    "Control EDTA 6 mM": "kontrola",
    "Tratamiento: 1 mM FeCl3": "Fe1",
    "Tratamiento: 0.2 mM FeCl3": "Fe0.2",
    "Tratamiento: 1 mM CaCl2": "Ca1",
    "Tratamiento: 0.2 mM CaCl2": "Ca0.2",
    "Tratamiento: 05 mM FeCl3 + 0.5 mM CaCl2": "Fe+Ca",
}
ARMS = ("Ca1", "Ca0.2", "Fe1", "Fe0.2", "Fe+Ca")
ROUNDS = (1, 2, 3, 4, 5)


def load_readings(raw):
    if hashlib.sha256(raw).hexdigest() != CHECKSUM:
        raise ValueError("Unexpected workbook version")
    sheet = xlrd.open_workbook(file_contents=raw).sheet_by_name("Final Data")
    arms = {}
    arm = None
    active = False
    for row in range(sheet.nrows):
        first, replica = sheet.row_values(row, 0, 2)
        if first == "Experimento Cationes":
            active = True
        if not active:
            continue
        if isinstance(first, str) and first.strip() in LABELS:
            arm = LABELS[first.strip()]
            if arm in arms:
                raise ValueError("Repeated condition")
            arms[arm] = []
            continue
        if arm is None or replica.strip() not in ("Réplica 1", "Réplica 2"):
            continue
        values = sheet.row_values(row, 2, 7)
        if not all(isinstance(v, float) and math.isfinite(v) and v >= 0 for v in values):
            raise ValueError(f"Incomplete or invalid technical readings in row {row+1}")
        if replica.strip() == "Réplica 1":
            assert isinstance(first, float)
            arms[arm].append({"hour": int(first), "replicas": []})
        else:
            assert len(arms[arm][-1]["replicas"]) == 1
        arms[arm][-1]["replicas"].append(values)
    assert set(arms) == set(LABELS.values())
    for rows in arms.values():
        assert len(rows) == 5 and all(len(r["replicas"]) == 2 for r in rows)
        assert all(r["hour"] < s["hour"] for r, s in zip(rows, rows[1:]))
    return arms


def orders():
    # Each cyclic family places each round once at every position. Keep the two
    # families that contain chronological and reverse order; select 18 others by hash.
    families = [(1,) + p for p in itertools.permutations((2, 3, 4, 5))]
    include = [ROUNDS, (1, 5, 4, 3, 2)]
    def key(order):
        return hashlib.sha256(("Hummingbird-order-v1/" + "".join(map(str, order))).encode()).digest()
    include += sorted((p for p in families if p not in include), key=key)[:18]
    chosen = sorted(p[i:] + p[:i] for p in include for i in range(5))
    assert len(set(chosen)) == len(chosen) == 100
    for column in zip(*chosen):
        assert Counter(column) == {t: 20 for t in ROUNDS}
    return chosen


def measurements(arms, label, rnd, replica):
    return arms[label][rnd - 1]["replicas"][replica]


def centre(arms, label, rnd, replica):
    return statistics.median(measurements(arms, label, rnd, replica))


def distance(xs, ys):
    return statistics.mean(abs(math.log(x/y)) for x, y in zip(xs, ys))


def profile(arms, label, rounds, replica):
    return [centre(arms, label, rnd, replica) for rnd in rounds]


def prediction(arms, label, rounds, train, test):
    target = profile(arms, label, rounds, test)
    distances = {a: distance(target, profile(arms, a, rounds, train)) for a in ARMS}
    best = min(distances.values())
    winners = [a for a in ARMS if abs(distances[a] - best) <= 1e-12]
    return winners[0] if len(winners) == 1 else "remis"


def separation(arms, pair, train):
    templates = [profile(arms, a, sorted(pair), train) for a in ARMS]
    return min(distance(x, y) for x, y in itertools.combinations(templates, 2))


def stopping(arms, label, order, train, test):
    # These are observed technical ranges, not statistical confidence intervals.
    candidates = list(ARMS)
    for k, rnd in enumerate(order, 1):
        observed = centre(arms, label, rnd, test)
        left = []
        for a in candidates:
            tech = measurements(arms, a, rnd, train)
            if min(tech) <= observed <= max(tech):
                left.append(a)
        candidates = left
        if k >= 2 and len(candidates) <= 1:
            break
    return {"read": k, "compatible": candidates, "called": candidates[0] if len(candidates) == 1 else None}


def evaluate(arms, order, train):
    test = 1-train
    called = {}
    correct = []
    for k in ROUNDS:
        called[k] = {a: prediction(arms, a, order[:k], train, test) for a in ARMS}
        correct.append(sum(a == guess for a, guess in called[k].items()))
    stop = {a: stopping(arms, a, order, train, test) for a in ARMS}
    return {"correct_by_prefix": correct, "two_read_predictions": called[2], "stopping": stop}


def select_order(arms, order_list, train):
    def rank(p):
        pair = tuple(sorted(p[:2]))
        return (-separation(arms, pair, train), max(pair), pair, p)
    return min(order_list, key=rank)


def run(arms):
    order_list = orders()
    selected = [select_order(arms, order_list, train) for train in (0, 1)]
    rows = []
    for index, order in enumerate(order_list, 1):
        rows.append({"id": index, "order": order,
                     "reference_1_test_2": evaluate(arms, order, 0),
                     "reference_2_test_1": evaluate(arms, order, 1)})
    forward = "reference_1_test_2"
    per_pair = {}
    for row in rows:
        pair = "-".join(map(str, sorted(row["order"][:2])))
        correct = row[forward]["correct_by_prefix"][1]
        if pair in per_pair:
            assert per_pair[pair]["correct"] == correct
        else:
            per_pair[pair] = {"correct": correct, "orders": 0}
        per_pair[pair]["orders"] += 1
    assert len(per_pair) == 10
    assert len({r[forward]["correct_by_prefix"][-1] for r in rows}) == 1
    ranges = [[min(arms[a][t-1]["hour"] for a in ARMS), max(arms[a][t-1]["hour"] for a in ARMS)] for t in ROUNDS]
    summary = {}
    for train, key in enumerate((forward, "reference_2_test_1")):
        selected_row = next(r for r in rows if r["order"] == selected[train])
        chron = next(r for r in rows if r["order"] == ROUNDS)
        summary[key] = {"selected_on_reference_id": selected_row["id"],
                        "selected_pair": selected[train][:2],
                        "selected_correct": selected_row[key]["correct_by_prefix"][1],
                        "selected_predictions": selected_row[key]["two_read_predictions"],
                        "chronological_correct": chron[key]["correct_by_prefix"][1],
                        "all_five_correct": chron[key]["correct_by_prefix"][-1],
                        "two_read_score_histogram": dict(sorted(Counter(r[key]["correct_by_prefix"][1] for r in rows).items()))}
    # The control was sampled on a different time grid. Its last reading is a
    # descriptive anchor and was never supplied to either classifier.
    final = {a: {"hour": vals[-1]["hour"], "medians_nm": [centre(arms,a,5,t) for t in (0,1)]}
             for a, vals in arms.items()}
    return {"source": URL, "input_sha256": CHECKSUM, "capacity": 100, "orders_run": len(rows),
            "labels": ARMS, "rounds_h_since_experiment_start": ranges, "final_readings": final,
            "summary": summary, "distinct_two_round_sets": per_pair, "orders": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Local copy of the archived workbook; otherwise fetched by pinned URL")
    parser.add_argument("--out", type=Path, default=ROOT/"permutacje-jezioro.json")
    args = parser.parse_args()
    if args.input:
        raw = args.input.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=60) as response:
            raw = response.read()
    results = run(load_readings(raw))
    args.out.write_text(json.dumps(results, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(results["summary"], ensure_ascii=False, indent=2))
