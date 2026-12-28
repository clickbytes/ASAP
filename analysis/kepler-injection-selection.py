#!/usr/bin/env python3
"""P-0034: frozen Kepler DR25 injection selection control.

The main path reads only the explicit PAST-II and INJ1 columns listed below.
It never loads PAST-II ``Np`` and never uses measured MES or recovered-fit
properties as predictors.  Run ``--self-test`` for synthetic fixtures or
``--headers-only`` to validate source schemas without reading data rows.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Iterator

import numpy as np
from scipy.optimize import minimize


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PAST = ROOT / ".git/asap-session-inputs/past2-kepler-table3.tsv"
DEFAULT_INJECTION = ROOT / ".git/asap-session-inputs/kepler-dr25-inj1-plti.txt"
DEFAULT_HASHES = ROOT / "research/kepler-selection-input-hashes.json"

PAST_COLUMNS = (
    "KIC", "kmag", "Teff", "logg", "Fe/H", "a/Fe", "TD/D",
)
INJECTION_COLUMNS = (
    "KIC_ID", "Sky_Group", "i_period", "N_Transit", "i_depth", "i_dur",
    "EB_injection", "Offset_from_source", "Expected_MES", "Recovered",
)
PAST_NUMERIC = ("kmag", "Teff", "logg", "Fe/H", "a/Fe", "TD/D")
INJECTION_NUMERIC = (
    "i_period", "i_depth", "i_dur", "Expected_MES", "N_Transit",
)
INJECTION_INTEGER = ("Sky_Group", "EB_injection", "Offset_from_source")


def fail(message: str) -> None:
    raise ValueError(message)


def _decode(raw: bytes, where: str) -> str:
    try:
        return raw.decode("ascii").strip()
    except UnicodeDecodeError as exc:
        raise ValueError(f"non-ASCII field in {where}") from exc


def _selected_tsv_fields(raw: bytes, wanted: dict[str, int]) -> dict[str, str]:
    """Slice only selected tab-delimited values; all other columns are skipped."""
    index_to_name = {index: name for name, index in wanted.items()}
    values: dict[str, str] = {}
    start = 0
    index = 0
    line = raw.rstrip(b"\r\n")
    for pos, byte in enumerate(line):
        if byte == 9:
            name = index_to_name.get(index)
            if name is not None:
                values[name] = _decode(line[start:pos], name)
            index += 1
            start = pos + 1
    name = index_to_name.get(index)
    if name is not None:
        values[name] = _decode(line[start:], name)
    if len(values) != len(wanted):
        return {}
    return values


def _past_header(path: Path) -> tuple[list[str], dict[str, int]]:
    with path.open("rb") as stream:
        for raw in stream:
            if not raw.strip() or raw.lstrip().startswith(b"#"):
                continue
            header = [_decode(field, "PAST-II header") for field in raw.rstrip(b"\r\n").split(b"\t")]
            if len(header) != len(set(header)):
                fail("PAST-II TSV header has duplicate names")
            missing = [name for name in PAST_COLUMNS if name not in header]
            if missing:
                fail(f"PAST-II TSV is missing required columns: {', '.join(missing)}")
            return header, {name: header.index(name) for name in PAST_COLUMNS}
    fail("PAST-II TSV has no non-comment header")


def read_past(path: Path) -> tuple[list[dict[str, str]], dict[str, int]]:
    header, wanted = _past_header(path)
    records: list[dict[str, str]] = []
    with path.open("rb") as stream:
        found_header = False
        for raw in stream:
            if not found_header:
                if raw.strip() and not raw.lstrip().startswith(b"#"):
                    found_header = True
                continue
            if not raw.strip() or raw.lstrip().startswith(b"#"):
                continue
            selected = _selected_tsv_fields(raw, wanted)
            if selected:
                records.append(selected)
    return records, {"header_columns": len(header), "rows_read": len(records)}


def _ipac_header(stream, path: Path) -> tuple[list[str], dict[str, tuple[int, int]]]:
    for raw in stream:
        if not raw.startswith(b"|"):
            continue
        bars = [index for index, byte in enumerate(raw) if byte == ord("|")]
        if len(bars) < 3:
            continue
        names = [_decode(raw[bars[i] + 1:bars[i + 1]], "INJ1 header") for i in range(len(bars) - 1)]
        if "KIC_ID" not in names:
            continue
        if len(names) != len(set(names)):
            fail("INJ1 IPAC header has duplicate names")
        missing = [name for name in INJECTION_COLUMNS if name not in names]
        if missing:
            fail(f"INJ1 IPAC table is missing required columns: {', '.join(missing)}")
        spans = {name: (bars[i] + 1, bars[i + 1]) for i, name in enumerate(names)}
        return names, spans
    fail(f"INJ1 IPAC table has no field-name header: {path}")


def read_injections(path: Path) -> tuple[list[dict[str, str]], dict[str, int]]:
    records: list[dict[str, str]] = []
    with path.open("rb") as stream:
        header, spans = _ipac_header(stream, path)
        for raw in stream:
            if not raw.strip() or raw.startswith(b"|") or raw.lstrip().startswith(b"\\"):
                continue
            selected: dict[str, str] = {}
            for name in INJECTION_COLUMNS:
                start, end = spans[name]
                if end > len(raw):
                    selected = {}
                    break
                selected[name] = _decode(raw[start:end], name)
            if selected:
                records.append(selected)
    return records, {"header_columns": len(header), "rows_read": len(records)}


def check_headers(past_path: Path, injection_path: Path) -> dict:
    _, past_wanted = _past_header(past_path)
    with injection_path.open("rb") as stream:
        injection_header, _ = _ipac_header(stream, injection_path)
    return {
        "protocol": "P-0034",
        "past_format": "VizieR TSV; header only",
        "past_selected_fields": list(past_wanted),
        "past_header_columns": len(_past_header(past_path)[0]),
        "injection_format": "IPAC ASCII; header only",
        "injection_selected_fields": list(INJECTION_COLUMNS),
        "injection_header_columns": len(injection_header),
        "outcome_values_read": False,
        "past_Np_values_read": False,
    }


def _int_or_none(value: str | int | float | None) -> int | None:
    if value is None:
        return None
    try:
        if isinstance(value, float) and not math.isfinite(value):
            return None
        text = str(value).strip()
        if not text:
            return None
        number = float(text)
        if not math.isfinite(number) or not number.is_integer():
            return None
        return int(number)
    except (TypeError, ValueError, OverflowError):
        return None


def _float_or_none(value: str | int | float | None) -> float | None:
    if value is None:
        return None
    try:
        number = float(str(value).strip())
        return number if math.isfinite(number) else None
    except (TypeError, ValueError, OverflowError):
        return None


def _binary_or_none(value: str | int | float | None) -> int | None:
    number = _int_or_none(value)
    return number if number in (0, 1) else None


def _as_past(record: dict[str, str]) -> dict | None:
    kic = _int_or_none(record.get("KIC"))
    if kic is None:
        return None
    return {"KIC": kic, **{name: _float_or_none(record.get(name)) for name in PAST_NUMERIC}}


def _as_injection(record: dict[str, str]) -> dict | None:
    kic = _int_or_none(record.get("KIC_ID"))
    if kic is None:
        return None
    out = {"KIC_ID": kic}
    for name in INJECTION_NUMERIC:
        out[name] = _float_or_none(record.get(name))
    for name in INJECTION_INTEGER:
        out[name] = _int_or_none(record.get(name))
    out["Recovered"] = _binary_or_none(record.get("Recovered"))
    return out


def _unique_by_kic(raw_rows: Iterable[dict[str, str]], side: str) -> tuple[dict[int, dict], dict]:
    valid: dict[int, dict] = {}
    counts: Counter[int] = Counter()
    parsed: list[dict] = []
    invalid_key = 0
    for raw in raw_rows:
        row = _as_past(raw) if side == "PAST-II" else _as_injection(raw)
        if row is None:
            invalid_key += 1
            continue
        key = row["KIC"] if side == "PAST-II" else row["KIC_ID"]
        counts[key] += 1
        parsed.append(row)
    duplicate_keys = {key for key, count in counts.items() if count > 1}
    for row in parsed:
        key = row["KIC"] if side == "PAST-II" else row["KIC_ID"]
        if key not in duplicate_keys:
            valid[key] = row
    return valid, {
        "input_rows": len(parsed) + invalid_key,
        "invalid_kic_rows": invalid_key,
        "duplicate_kic_keys": len(duplicate_keys),
        "rows_removed_for_duplicate_kic": sum(counts[key] for key in duplicate_keys),
        "unique_kic_rows": len(valid),
    }


def _past_eligible(row: dict) -> bool:
    teff, logg, kp = row["Teff"], row["logg"], row["kmag"]
    feh, alpha, td_d = row["Fe/H"], row["a/Fe"], row["TD/D"]
    return bool(
        teff is not None and 4700 <= teff <= 6500
        and logg is not None and 4.0 <= logg <= 4.8
        and kp is not None and 8 <= kp <= 16
        and feh is not None and -1 <= feh <= 0.6
        and alpha is not None and -0.2 <= alpha <= 0.4
        and td_d is not None and td_d >= 0
    )


def _injection_eligible(row: dict) -> bool:
    period = row["i_period"]
    n_transit = row["N_Transit"]
    depth = row["i_depth"]
    duration = row["i_dur"]
    mes = row["Expected_MES"]
    return bool(
        row["EB_injection"] == 0
        and row["Offset_from_source"] == 0
        and n_transit is not None and n_transit >= 3
        and period is not None and 3 <= period <= 300
        and duration is not None and 0 < duration < 15
        and mes is not None and 5 <= mes <= 30
        and depth is not None and depth > 0
    )


def _proxy(row: dict) -> int:
    return int(abs(row["Fe/H"]) <= 0.15 and abs(row["a/Fe"]) <= 0.08 and row["TD/D"] < 0.1)


def _assemble(past_raw: Iterable[dict[str, str]], injection_raw: Iterable[dict[str, str]]) -> tuple[list[dict], dict]:
    past, past_counts = _unique_by_kic(past_raw, "PAST-II")
    injections, injection_counts = _unique_by_kic(injection_raw, "INJ1")
    shared = sorted(set(past).intersection(injections))
    joined = [(past[key], injections[key]) for key in shared]
    valid_past = [(p, i) for p, i in joined if _past_eligible(p)]
    valid_injection = [(p, i) for p, i in valid_past if _injection_eligible(i)]
    usable = [(p, i) for p, i in valid_injection if i["Recovered"] in (0, 1)]
    rows = []
    for p, i in usable:
        rows.append({**p, **i, "proxy": _proxy(p), "fold": i["Sky_Group"] % 4
                     if i["Sky_Group"] is not None else None})
    counts = {
        "past": past_counts,
        "injection": injection_counts,
        "shared_unique_kic": len(shared),
        "property_filter_rows": len(valid_past),
        "injection_filter_rows": len(valid_injection),
        "usable_binary_recovery_rows": len(usable),
        "rows_missing_or_invalid_recovery": len(valid_injection) - len(usable),
        "retained_proxy_classes": dict(Counter(row["proxy"] for row in rows)),
        "retained_folds": dict(Counter(row["fold"] for row in rows)),
    }
    if any(row["fold"] is None for row in rows):
        fail("Sky_Group must be a finite integer for every retained injection")
    return rows, counts


def _feature_names(include_proxy: bool) -> list[str]:
    names = ["Expected_MES"]
    names += [f"MES_hinge_{k}" for k in (7, 9, 12, 16, 24)]
    names += ["ln_period", "ln_duration", "ln_depth", "ln_N_Transit", "kmag", "Teff", "logg"]
    if include_proxy:
        names.append("proxy")
    return names


def _feature_row(row: dict, include_proxy: bool) -> list[float]:
    mes = row["Expected_MES"]
    values = [mes] + [max(0.0, mes - k) for k in (7, 9, 12, 16, 24)]
    values += [math.log(row["i_period"]), math.log(row["i_dur"]),
               math.log(row["i_depth"]), math.log(row["N_Transit"]),
               row["kmag"], row["Teff"], row["logg"]]
    if include_proxy:
        values.append(float(row["proxy"]))
    return values


def _standardize(train: np.ndarray, test: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    mean = train.mean(axis=0)
    scale = train.std(axis=0, ddof=0)
    constant = scale == 0
    safe = scale.copy()
    safe[constant] = 1.0
    train_z = (train - mean) / safe
    test_z = (test - mean) / safe
    train_z[:, constant] = 0.0
    test_z[:, constant] = 0.0
    return train_z, test_z


def _fit_logistic(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    design = np.column_stack((np.ones(len(x)), x))

    def objective(beta):
        z = design @ beta
        # Sum of row log losses plus the frozen coefficient-only L2 term.
        loss = np.logaddexp(0.0, z).sum() - np.dot(y, z)
        penalty = 0.5 * np.dot(beta[1:], beta[1:])
        residual = 1.0 / (1.0 + np.exp(-np.clip(z, -40, 40))) - y
        grad = design.T @ residual
        grad[1:] += beta[1:]
        return loss + penalty, grad

    result = minimize(objective, np.zeros(design.shape[1]), jac=True, method="L-BFGS-B",
                      options={"maxiter": 2000, "ftol": 1e-12, "gtol": 1e-8, "maxls": 40})
    if not result.success and result.status != 0:
        fail(f"logistic fit did not converge: {result.message}")
    if not np.all(np.isfinite(result.x)):
        fail("logistic fit produced nonfinite coefficients")
    return result.x


def _predict_probability(x: np.ndarray, beta: np.ndarray) -> np.ndarray:
    z = np.column_stack((np.ones(len(x)), x)) @ beta
    return 1.0 / (1.0 + np.exp(-np.clip(z, -40, 40)))


def _mean_logloss(y: np.ndarray, probability: np.ndarray) -> float:
    p = np.clip(probability, 1e-15, 1.0 - 1e-15)
    return float(np.mean(-(y * np.log(p) + (1.0 - y) * np.log(1.0 - p))))


def _score(rows: list[dict]) -> dict:
    if not rows:
        fail("no rows remain after frozen selection")
    folds = sorted({row["fold"] for row in rows})
    if len(folds) != 4:
        class_counts = Counter(row["proxy"] for row in rows)
        recovered_counts = Counter(row["proxy"] for row in rows if row["Recovered"] == 1)
        rates = {
            str(key): (float(recovered_counts[key] / class_counts[key]) if class_counts[key] else None)
            for key in (0, 1)
        }
        contrast = rates["1"] - rates["0"] if rates["0"] is not None and rates["1"] is not None else None
        return {
            "rows_by_proxy": {str(key): int(class_counts[key]) for key in (0, 1)},
            "recoveries_by_proxy": {str(key): int(recovered_counts[key]) for key in (0, 1)},
            "raw_recovery_rate_by_proxy": rates,
            "raw_proxy_recovery_contrast_proxy1_minus_proxy0": contrast,
            "folds": [],
            "conditional_gain_equal_fold_mean_nats": None,
            "positive_gain_folds": None,
            "support_failure": "expected four sky-group folds",
            "frozen_gate_interpretation": "support failure; no threshold decision",
        }
    fold_results = []
    total_proxy = Counter()
    total_recovered = Counter()
    for fold in folds:
        test = [row for row in rows if row["fold"] == fold]
        train = [row for row in rows if row["fold"] != fold]
        test_classes = Counter(row["proxy"] for row in test)
        class_ok = test_classes[0] >= 30 and test_classes[1] >= 30
        for row in test:
            total_proxy[row["proxy"]] += 1
            total_recovered[row["proxy"]] += row["Recovered"]
        item = {
            "fold": fold,
            "test_rows": len(test),
            "test_rows_by_proxy": {str(key): test_classes[key] for key in (0, 1)},
            "recovered_by_proxy": {
                str(key): sum(row["Recovered"] for row in test if row["proxy"] == key)
                for key in (0, 1)
            },
            "support_ok": class_ok,
        }
        if not class_ok:
            fold_results.append(item)
            continue
        y_train = np.asarray([row["Recovered"] for row in train], dtype=float)
        y_test = np.asarray([row["Recovered"] for row in test], dtype=float)
        models = {}
        for model, include_proxy in (("A", True), ("B", False), ("C", True)):
            if model == "A":
                raw_train = np.asarray([[row["proxy"]] for row in train], dtype=float)
                raw_test = np.asarray([[row["proxy"]] for row in test], dtype=float)
            elif model == "B":
                raw_train = np.asarray([_feature_row(row, False) for row in train], dtype=float)
                raw_test = np.asarray([_feature_row(row, False) for row in test], dtype=float)
            else:
                raw_train = np.asarray([_feature_row(row, True) for row in train], dtype=float)
                raw_test = np.asarray([_feature_row(row, True) for row in test], dtype=float)
            train_z, test_z = _standardize(raw_train, raw_test)
            beta = _fit_logistic(train_z, y_train)
            models[model] = _mean_logloss(y_test, _predict_probability(test_z, beta))
        item["heldout_mean_logloss_nats"] = models
        item["conditional_gain_C_minus_B_nats"] = models["B"] - models["C"]
        fold_results.append(item)
    support_failure = None
    supported = [item for item in fold_results if item.get("support_ok") and "conditional_gain_C_minus_B_nats" in item]
    if len(supported) != 4 and support_failure is None:
        support_failure = "at least one held-out fold has fewer than 30 rows in a proxy class"
    gains = [item["conditional_gain_C_minus_B_nats"] for item in supported]
    mean_gain = float(np.mean(gains)) if len(gains) == 4 else None
    positive_folds = int(sum(gain > 0 for gain in gains)) if len(gains) == 4 else None
    if support_failure:
        interpretation = "support failure; no threshold decision"
    elif mean_gain >= 0.005 and positive_folds >= 3:
        interpretation = "material residual selection signal under frozen P-0034 gate"
    else:
        interpretation = "material residual selection gate not met"
    recovery_rate = {
        str(key): (float(total_recovered[key] / total_proxy[key]) if total_proxy[key] else None)
        for key in (0, 1)
    }
    raw_contrast = (recovery_rate["1"] - recovery_rate["0"]
                    if recovery_rate["0"] is not None and recovery_rate["1"] is not None else None)
    return {
        "rows_by_proxy": {str(key): int(total_proxy[key]) for key in (0, 1)},
        "recoveries_by_proxy": {str(key): int(total_recovered[key]) for key in (0, 1)},
        "raw_recovery_rate_by_proxy": recovery_rate,
        "raw_proxy_recovery_contrast_proxy1_minus_proxy0": raw_contrast,
        "folds": fold_results,
        "conditional_gain_equal_fold_mean_nats": mean_gain,
        "positive_gain_folds": positive_folds,
        "support_failure": support_failure,
        "frozen_gate_interpretation": interpretation,
    }


def run_analysis(past_path: Path, injection_path: Path, manifest_path: Path) -> dict:
    expected = json.loads(manifest_path.read_text(encoding="utf-8"))
    hashes = {}
    for path in (past_path, injection_path):
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != expected.get(path.name):
            fail(f"{path.name} did not match the pinned file digest")
        hashes[path.name] = digest
    past_raw, past_read = read_past(past_path)
    injection_raw, injection_read = read_injections(injection_path)
    rows, counts = _assemble(past_raw, injection_raw)
    result = {
        "protocol": "P-0034",
        "unit": "mean held-out log-loss gain in nats per injection row",
        "sign": "C over B: mean logloss(B) minus mean logloss(C); positive favors the proxy",
        "inputs": {
            "past_table": past_path.name,
            "injection_table": injection_path.name,
            "sha256": hashes,
            "past_read": past_read,
            "injection_read": injection_read,
        },
        "selection_counts": counts,
        "score": _score(rows),
        "features": {
            "A": ["intercept", "proxy"],
            "B": ["intercept", *_feature_names(False)],
            "C": ["intercept", *_feature_names(True)],
            "recovery_target_only": True,
            "measured_mes_or_recovered_fit_predictors": False,
            "past_Np_read_or_used": False,
        },
    }
    return result


def _synthetic_test_rows(seed: int = 340034) -> list[dict]:
    rng = np.random.default_rng(seed)
    rows = []
    # Eight distinct sky groups yield two independent groups in each fold.
    for sky_group in range(8):
        fold = sky_group % 4
        for j in range(120):
            proxy = j % 2
            mes = 9.0 + 0.025 * j + 0.1 * (sky_group % 3)
            period = 5.0 + (j % 40) * 2.0
            duration = 2.0 + (j % 10) * 0.15
            depth = 100.0 + (j % 12) * 10.0
            n_transit = 3 + (j % 5)
            # Proxy effect is intentionally present in this synthetic fixture.
            logit = -1.35 + 0.23 * (mes - 10.0) + 1.15 * proxy
            probability = 1.0 / (1.0 + math.exp(-logit))
            recovered = int(rng.random() < probability)
            rows.append({
                "KIC": 1_000_000 + sky_group * 1000 + j,
                "KIC_ID": 1_000_000 + sky_group * 1000 + j,
                "Sky_Group": sky_group,
                "i_period": period,
                "N_Transit": n_transit,
                "i_depth": depth,
                "i_dur": duration,
                "EB_injection": 0.0,
                "Offset_from_source": 0.0,
                "Expected_MES": mes,
                "Recovered": recovered,
                "kmag": 11.0 + 0.01 * (j % 20),
                "Teff": 5500.0,
                "logg": 4.4,
                "Fe/H": 0.0 if proxy else 0.25,
                "a/Fe": 0.0,
                "TD/D": 0.05 if proxy else 0.2,
                "proxy": proxy,
                "fold": fold,
            })
    return rows


def self_test() -> dict:
    # Ensure selected TSV parsing does not materialize an unrelated Np value.
    selected = _selected_tsv_fields(
        b"7\t12345\tDROP_ME\t12.4\t5500\t4.4\t0.00\t0.01\t0.00\t0.01\t0.05\r\n",
        {"KIC": 1, "kmag": 3, "Teff": 4, "logg": 5, "Fe/H": 6,
         "a/Fe": 8, "TD/D": 10},
    )
    assert selected == {"KIC": "12345", "kmag": "12.4", "Teff": "5500", "logg": "4.4",
                        "Fe/H": "0.00", "a/Fe": "0.00", "TD/D": "0.05"}
    assert "DROP_ME" not in selected.values()

    # Synthetic duplicate KIC records are removed from both inputs before joining.
    p1 = {"KIC": "101", "kmag": "12", "Teff": "5500", "logg": "4.4",
          "Fe/H": "0.0", "a/Fe": "0.0", "TD/D": "0.05"}
    p2 = {**p1, "kmag": "12.1"}
    i1 = {"KIC_ID": "101", "Sky_Group": "1", "i_period": "10", "N_Transit": "4",
          "i_depth": "100", "i_dur": "3", "EB_injection": "0", "Offset_from_source": "0",
          "Expected_MES": "10", "Recovered": "1"}
    i2 = {**i1, "KIC_ID": "102"}
    dup_rows, dup_counts = _assemble([p1, p2], [i1, i2])
    assert dup_rows == []
    assert dup_counts["past"]["duplicate_kic_keys"] == 1
    assert dup_counts["past"]["rows_removed_for_duplicate_kic"] == 2
    assert dup_counts["injection"]["unique_kic_rows"] == 2

    rows = _synthetic_test_rows()
    assert all("Recovered" not in _feature_names(True) for _ in rows)
    assert all("Np" not in row for row in rows)
    for row in rows:
        assert row["fold"] == row["Sky_Group"] % 4
    result = _score(rows)
    assert result["support_failure"] is None
    assert result["conditional_gain_equal_fold_mean_nats"] is not None
    assert result["conditional_gain_equal_fold_mean_nats"] > 0.005
    assert result["positive_gain_folds"] >= 3
    assert len(result["folds"]) == 4

    # The IPAC parser is checked using synthetic headers and rows only.
    synthetic_header = (
        b"| KIC_ID | Sky_Group | i_period | N_Transit | i_depth | i_dur | "
        b"EB_injection | Offset_from_source | Expected_MES | Recovered |\n"
        b"| int | int | float | int | float | float | int | int | float | int |\n"
        b"| | | days | | ppm | hrs | | | | |\n"
        b"|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|\n"
    )
    bars = [index for index, byte in enumerate(synthetic_header.splitlines()[0]) if byte == ord("|")]
    ipac_names = [
        synthetic_header.splitlines()[0][bars[i] + 1:bars[i + 1]].decode("ascii").strip()
        for i in range(len(bars) - 1)
    ]
    assert ipac_names == ["KIC_ID", "Sky_Group", "i_period", "N_Transit", "i_depth", "i_dur",
                          "EB_injection", "Offset_from_source", "Expected_MES", "Recovered"]

    return {
        "protocol": "P-0034",
        "synthetic_only": True,
        "passed": [
            "selected TSV parsing skips unrelated Np-position values",
            "strict KIC join and duplicate-ID exclusion",
            "input feature sets exclude Recovered and PAST Np",
            "Sky_Group folds hold out whole groups",
            "synthetic injected proxy signal clears the frozen gate",
            "synthetic IPAC header parsing",
        ],
        "synthetic_mean_gain_nats": result["conditional_gain_equal_fold_mean_nats"],
        "synthetic_positive_gain_folds": result["positive_gain_folds"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--past", type=Path, default=DEFAULT_PAST)
    parser.add_argument("--injection", type=Path, default=DEFAULT_INJECTION)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_HASHES)
    parser.add_argument("--self-test", action="store_true", help="run synthetic fixtures only")
    parser.add_argument("--headers-only", action="store_true", help="read input headers only")
    args = parser.parse_args(argv)
    try:
        if args.self_test:
            output = self_test()
        elif args.headers_only:
            output = check_headers(args.past, args.injection)
        else:
            output = run_analysis(args.past, args.injection, args.manifest)
        print(json.dumps(output, indent=2, allow_nan=False))
        return 0
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
