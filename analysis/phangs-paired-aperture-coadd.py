#!/usr/bin/env python3
"""P-0104 synthetic coadds from the pinned PHANGS-MUSE catalog.

The self-test uses an in-memory catalog fixture. The explicit ``--score`` path
reuses the exact P-0093 parser, eligibility selection, held-host split, and
host-weighted ridge helpers; it emits aggregate metrics only.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from collections import Counter, defaultdict
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
INPUT_PATH = ROOT / ".git/asap-session-inputs/phangs-brazzini-auroral-catalog.tsv"
MANIFEST_PATH = ROOT / "research/phangs-auroral-host-transfer-input-hashes.json"
PROTOCOL = "P-0104"
P0093_SOURCE_SHA256 = "aa6ef9e7f50c51ad0ab5f0feee34df60580f2b9dbe44fe0cadd282b96edf47e2"
WEIGHT_SCHEMES = {
    "equal_hbeta": (0.5, 0.5),
    "first_component_80pct": (0.8, 0.2),
}
BOOTSTRAP_DRAWS = 20_000
BOOTSTRAP_SEED = 10401
MIN_PAIR_COUNT = 30
MIN_EVAL_HOSTS = 6
MIN_PAIRS_PER_SCORED_HOST = 2
PENALTY_GATE_DEX = 0.025


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_p0093():
    source = ROOT / "analysis" / "phangs-auroral-host-transfer.py"
    if sha256_file(source) != P0093_SOURCE_SHA256:
        raise ValueError("P-0093 parser/host-ridge helper hash differs from the frozen dependency")
    spec = importlib.util.spec_from_file_location("asap_p0104_p0093_helpers", source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load P-0093 helper {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


P0093 = load_p0093()


def validate_weights(weights: tuple[float, float]) -> tuple[float, float]:
    if len(weights) != 2 or any(not math.isfinite(float(value)) or float(value) < 0.0 for value in weights):
        raise ValueError("pair weights must be two finite nonnegative numbers")
    values = (float(weights[0]), float(weights[1]))
    if not math.isclose(sum(values), 1.0, rel_tol=0.0, abs_tol=1e-12):
        raise ValueError("pair weights must sum to one")
    return values


def normalized_line_fluxes(row: dict[str, Any]) -> np.ndarray:
    """Return released line fluxes divided by that region's archived Hbeta."""
    hb = float(row["FHb"])
    values = np.asarray([
        hb / hb,
        float(row["FHa"]) / hb,
        float(row["FOIII5007"]) / hb,
        float(row["FNII6584"]) / hb,
        float(row["FSII6717"]) / hb,
        float(row["FSII6731"]) / hb,
    ], dtype=float)
    if np.any(~np.isfinite(values)) or np.any(values <= 0.0):
        raise ValueError("P-0104 coaddition requires positive finite selected line fluxes")
    return values


def coadded_line_fluxes(
    first: dict[str, Any], second: dict[str, Any], weights: tuple[float, float]
) -> np.ndarray:
    """Hbeta-weighted average of component fluxes normalized by each Hbeta."""
    w1, w2 = validate_weights(weights)
    a = normalized_line_fluxes(first)
    b = normalized_line_fluxes(second)
    combined = w1 * a + w2 * b
    if np.any(~np.isfinite(combined)) or np.any(combined <= 0.0):
        raise ValueError("linear normalized-flux coadd is invalid")
    return combined


def features_from_normalized_fluxes(fluxes: np.ndarray) -> np.ndarray:
    hb, ha, oiii, nii, sii6717, sii6731 = np.asarray(fluxes, dtype=float)
    if np.any(~np.isfinite([hb, ha, oiii, nii, sii6717, sii6731])) or min(
        hb, ha, oiii, nii, sii6717, sii6731
    ) <= 0.0:
        raise ValueError("coadded line-flux ratios must be positive and finite")
    log_oiii_hb = math.log10(oiii / hb)
    log_nii_ha = math.log10(nii / ha)
    log_sii_ha = math.log10((sii6717 + sii6731) / ha)
    return np.asarray([log_oiii_hb - log_nii_ha, log_sii_ha, log_nii_ha], dtype=float)


def coadd_features(
    first: dict[str, Any], second: dict[str, Any], weights: tuple[float, float]
) -> np.ndarray:
    return features_from_normalized_fluxes(coadded_line_fluxes(first, second, weights))


def mix_oxygen_dex(first_dex: float, second_dex: float, weights: tuple[float, float]) -> float:
    """Average linear O/H with Hbeta weights, then return 12+log10(O/H)."""
    w1, w2 = validate_weights(weights)
    first, second = float(first_dex), float(second_dex)
    if not math.isfinite(first) or not math.isfinite(second):
        raise ValueError("oxygen labels or predictions must be finite")
    abundance = w1 * 10.0 ** (first - 12.0) + w2 * 10.0 ** (second - 12.0)
    if not math.isfinite(abundance) or abundance <= 0.0:
        raise ValueError("linear O/H mixture is invalid")
    return 12.0 + math.log10(abundance)


def pairing_digest(row: dict[str, Any]) -> tuple[str, int]:
    identifier = int(row["ID"])
    payload = f"P-0104:{row['Galaxy']}:{identifier}".encode("utf-8")
    return hashlib.sha256(payload).hexdigest(), identifier


def disjoint_host_pairs(
    records: list[dict[str, Any]], eval_hosts: list[str]
) -> tuple[dict[str, list[tuple[dict[str, Any], dict[str, Any]]]], dict[str, int]]:
    by_host: dict[str, list[dict[str, Any]]] = defaultdict(list)
    wanted = set(eval_hosts)
    for row in records:
        host = str(row["Galaxy"])
        if host in wanted:
            by_host[host].append(row)
    pairs: dict[str, list[tuple[dict[str, Any], dict[str, Any]]]] = {}
    unmatched: dict[str, int] = {}
    for host in eval_hosts:
        ordered = sorted(by_host.get(host, []), key=pairing_digest)
        pairs[host] = [(ordered[index], ordered[index + 1]) for index in range(0, len(ordered) - 1, 2)]
        unmatched[host] = len(ordered) % 2
    return pairs, unmatched


def fit_host_models(records: list[dict[str, Any]], heldout_host: str) -> dict[str, Any]:
    hosts = [str(row["Galaxy"]) for row in records]
    train_idx, test_idx = P0093.host_fold_indices(hosts, heldout_host)
    if len(test_idx) == 0:
        raise ValueError("cannot fit a held-host fold without held-out rows")
    if len(train_idx) < P0093.MIN_TRAINING_ROWS:
        raise ValueError("P-0104 host fold has fewer than the frozen P-0093 training-row minimum")
    x = np.stack([P0093.feature_vector(row) for row in records])
    y = np.asarray([float(row["A(O)"]) for row in records], dtype=float)
    train_hosts = [hosts[int(index)] for index in train_idx]
    return {
        "A": P0093.fit_ridge(
            x[train_idx, :1], y[train_idx], train_hosts, alpha=P0093.RIDGE_STRENGTH
        ),
        "ABC": P0093.fit_ridge(
            x[train_idx, :], y[train_idx], train_hosts, alpha=P0093.RIDGE_STRENGTH
        ),
        "train_idx": train_idx,
        "test_idx": test_idx,
        "x": x,
        "y": y,
        "hosts": hosts,
    }


def host_pair_metrics(
    records: list[dict[str, Any]],
    pairs: list[tuple[dict[str, Any], dict[str, Any]]],
    models: dict[str, Any],
    model_name: str,
    weights: tuple[float, float],
) -> dict[str, float]:
    coadd_predictions: list[float] = []
    resolved_predictions: list[float] = []
    targets: list[float] = []
    for first, second in pairs:
        pair_features = np.stack((P0093.feature_vector(first), P0093.feature_vector(second)))
        component_x = pair_features[:, :1] if model_name == "A" else pair_features
        component_estimates = P0093.predict_ridge(models[model_name], component_x)
        resolved_prediction = mix_oxygen_dex(
            float(component_estimates[0]), float(component_estimates[1]), weights
        )
        coadd_x = coadd_features(first, second, weights)
        coadd_x = coadd_x[:1].reshape((1, 1)) if model_name == "A" else coadd_x.reshape((1, 3))
        coadd_prediction = float(P0093.predict_ridge(models[model_name], coadd_x)[0])
        target = mix_oxygen_dex(float(first["A(O)"]), float(second["A(O)"]), weights)
        coadd_predictions.append(coadd_prediction)
        resolved_predictions.append(resolved_prediction)
        targets.append(target)

    coadd = np.asarray(coadd_predictions, dtype=float)
    resolved = np.asarray(resolved_predictions, dtype=float)
    truth = np.asarray(targets, dtype=float)
    if len(truth) != len(pairs) or len(truth) == 0:
        raise ValueError("each scored host must contain nonempty aligned pairs")
    coadd_error = coadd - truth
    resolved_error = resolved - truth
    shift = coadd - resolved
    return {
        "pair_count": int(len(truth)),
        "coadd_mae_dex": float(np.mean(np.abs(coadd_error))),
        "coadd_mean_signed_bias_dex": float(np.mean(coadd_error)),
        "resolved_merge_mae_dex": float(np.mean(np.abs(resolved_error))),
        "resolved_merge_mean_signed_bias_dex": float(np.mean(resolved_error)),
        "coadd_minus_resolved_prediction_mean_dex": float(np.mean(shift)),
        "coadd_minus_resolved_prediction_mean_absolute_dex": float(np.mean(np.abs(shift))),
        "coadd_minus_resolved_mae_dex": float(np.mean(np.abs(coadd_error)) - np.mean(np.abs(resolved_error))),
    }


def bootstrap_intervals(host_summaries: dict[str, dict[str, dict[str, dict[str, float]]]]) -> dict[str, Any]:
    hosts = sorted(host_summaries)
    if len(hosts) < 1:
        raise ValueError("P-0104 bootstrap requires at least one held-out host")
    rng = np.random.Generator(np.random.PCG64(BOOTSTRAP_SEED))
    draw_indices = rng.integers(0, len(hosts), size=(BOOTSTRAP_DRAWS, len(hosts)))

    def interval(values: np.ndarray) -> list[float]:
        means = np.mean(values[draw_indices], axis=1)
        return [float(value) for value in np.quantile(means, [0.025, 0.975])]

    results: dict[str, Any] = {}
    for scheme in WEIGHT_SCHEMES:
        results[scheme] = {"material_penalty_ABC_equal_host": None,
                           "matched_A_minus_ABC_coadd_mae_dex": None,
                           "matched_A_minus_ABC_resolved_mae_dex": None}
        penalty = np.asarray([
            host_summaries[host][scheme]["ABC"]["coadd_minus_resolved_mae_dex"] for host in hosts
        ], dtype=float)
        a_coadd_minus_abc = np.asarray([
            host_summaries[host][scheme]["A"]["coadd_mae_dex"]
            - host_summaries[host][scheme]["ABC"]["coadd_mae_dex"] for host in hosts
        ], dtype=float)
        a_resolved_minus_abc = np.asarray([
            host_summaries[host][scheme]["A"]["resolved_merge_mae_dex"]
            - host_summaries[host][scheme]["ABC"]["resolved_merge_mae_dex"] for host in hosts
        ], dtype=float)
        results[scheme] = {
            "material_penalty_ABC_equal_host": interval(penalty),
            "matched_A_minus_ABC_coadd_mae_dex": interval(a_coadd_minus_abc),
            "matched_A_minus_ABC_resolved_mae_dex": interval(a_resolved_minus_abc),
        }
    return {
        "confidence_level": 0.95,
        "method": "percentile bootstrap over paired held-out hosts; the same resampled host indices are used across contrasts",
        "draws": BOOTSTRAP_DRAWS,
        "generator": "NumPy PCG64",
        "seed": BOOTSTRAP_SEED,
        "intervals": results,
    }


def aggregate_results(
    host_summaries: dict[str, dict[str, dict[str, dict[str, float]]]],
    pairs_by_host: dict[str, list[tuple[dict[str, Any], dict[str, Any]]]],
) -> dict[str, Any]:
    hosts = sorted(host_summaries)
    host_count = len(hosts)
    total_pairs = sum(len(pairs_by_host[host]) for host in hosts)
    minimum_improved = math.ceil((2.0 / 3.0) * host_count)
    summaries: dict[str, Any] = {}
    for scheme in WEIGHT_SCHEMES:
        summaries[scheme] = {}
        for model in ("A", "ABC"):
            rows = [host_summaries[host][scheme][model] for host in hosts]
            penalty = np.asarray([row["coadd_minus_resolved_mae_dex"] for row in rows], dtype=float)
            summaries[scheme][model] = {
                "pair_count": int(sum(int(row["pair_count"]) for row in rows)),
                "coadd_vs_linear_mixed_label": {
                    "host_equal_mae_dex": float(np.mean([row["coadd_mae_dex"] for row in rows])),
                    "host_equal_mean_signed_bias_dex": float(np.mean([row["coadd_mean_signed_bias_dex"] for row in rows])),
                },
                "resolved_predictions_mixed_in_linear_oxygen_vs_linear_mixed_label": {
                    "host_equal_mae_dex": float(np.mean([row["resolved_merge_mae_dex"] for row in rows])),
                    "host_equal_mean_signed_bias_dex": float(np.mean([row["resolved_merge_mean_signed_bias_dex"] for row in rows])),
                },
                "coadd_minus_merged_resolved_prediction": {
                    "host_equal_mean_dex": float(np.mean([row["coadd_minus_resolved_prediction_mean_dex"] for row in rows])),
                    "host_equal_mean_absolute_dex": float(np.mean([row["coadd_minus_resolved_prediction_mean_absolute_dex"] for row in rows])),
                },
                "coadd_minus_resolved_host_mae_dex": {
                    "host_equal_mean": float(np.mean(penalty)),
                    "hosts_with_positive_increase": int(np.sum(penalty > 1e-12)),
                    "hosts_evaluated": int(host_count),
                },
            }
        a_coadd = np.asarray([
            host_summaries[host][scheme]["A"]["coadd_mae_dex"] for host in hosts
        ])
        abc_coadd = np.asarray([
            host_summaries[host][scheme]["ABC"]["coadd_mae_dex"] for host in hosts
        ])
        a_resolved = np.asarray([
            host_summaries[host][scheme]["A"]["resolved_merge_mae_dex"] for host in hosts
        ])
        abc_resolved = np.asarray([
            host_summaries[host][scheme]["ABC"]["resolved_merge_mae_dex"] for host in hosts
        ])
        summaries[scheme]["matched_ABC_minus_A_differences"] = {
            "coadd_ABC_minus_A_mae_dex": float(np.mean(abc_coadd - a_coadd)),
            "coadd_A_minus_ABC_gain_dex_positive_favors_ABC": float(np.mean(a_coadd - abc_coadd)),
            "resolved_ABC_minus_A_mae_dex": float(np.mean(abc_resolved - a_resolved)),
            "resolved_A_minus_ABC_gain_dex_positive_favors_ABC": float(np.mean(a_resolved - abc_resolved)),
        }

    primary_rows = [host_summaries[host]["equal_hbeta"]["ABC"] for host in hosts]
    primary_penalty = np.asarray([row["coadd_minus_resolved_mae_dex"] for row in primary_rows], dtype=float)
    primary_penalty_mean = float(np.mean(primary_penalty))
    positive_hosts = int(np.sum(primary_penalty > 1e-12))
    gate = {
        "primary_case": "ABC equal-Hbeta coadd versus linear-mixed resolved ABC predictions",
        "mean_host_equal_coadd_mae_increase_dex": primary_penalty_mean,
        "minimum_mae_increase_dex": PENALTY_GATE_DEX,
        "hosts_with_positive_mae_increase": positive_hosts,
        "hosts_evaluated": host_count,
        "minimum_hosts_with_positive_increase": minimum_improved,
        "material_coadd_penalty": bool(primary_penalty_mean >= PENALTY_GATE_DEX and positive_hosts >= minimum_improved),
    }
    return {
        "evaluation_hosts": int(host_count),
        "disjoint_pairs": int(total_pairs),
        "pair_count_by_host_min": int(min(int(host_summaries[host]["equal_hbeta"]["ABC"]["pair_count"]) for host in hosts)),
        "pair_count_by_host_max": int(max(int(host_summaries[host]["equal_hbeta"]["ABC"]["pair_count"]) for host in hosts)),
        "weights_and_models": summaries,
        "primary_material_coadd_penalty_gate": gate,
        "host_bootstrap": bootstrap_intervals(host_summaries),
    }


def evaluate_records(records: list[dict[str, Any]]) -> dict[str, Any]:
    """Evaluate coadds while training each fold only on original other-host rows."""
    counts = Counter(str(row["Galaxy"]) for row in records)
    eval_hosts = sorted(host for host, count in counts.items() if count >= P0093.MIN_REGIONS_PER_EVAL_HOST)
    pairs_by_host, unmatched = disjoint_host_pairs(records, eval_hosts)
    pair_total = sum(len(pairs_by_host[host]) for host in eval_hosts)
    minimum_host_pairs = min((len(pairs_by_host[host]) for host in eval_hosts), default=0)
    support = {
        "selected_regions": int(len(records)),
        "hosts_with_P0093_evaluation_eligibility": int(len(eval_hosts)),
        "disjoint_pairs": int(pair_total),
        "minimum_pairs_per_scored_host": int(minimum_host_pairs),
        "unmatched_regions_dropped": int(sum(unmatched.values())),
        "all_pairs_disjoint_within_host": True,
    }
    if (len(eval_hosts) < MIN_EVAL_HOSTS or pair_total < MIN_PAIR_COUNT
            or minimum_host_pairs < MIN_PAIRS_PER_SCORED_HOST):
        return {
            "protocol": PROTOCOL,
            "status": "failed_pair_support_gate",
            "scope": "synthetic coadds of a selected local PHANGS-MUSE catalog; not independent ground truth",
            "support": support,
            "minimum_pair_count": MIN_PAIR_COUNT,
            "minimum_evaluable_hosts": MIN_EVAL_HOSTS,
            "minimum_pairs_per_scored_host": MIN_PAIRS_PER_SCORED_HOST,
            "scores_computed": False,
        }

    host_summaries: dict[str, dict[str, dict[str, dict[str, float]]]] = {}
    for host in eval_hosts:
        models = fit_host_models(records, host)
        host_summaries[host] = {}
        for scheme, weights in WEIGHT_SCHEMES.items():
            host_summaries[host][scheme] = {
                model_name: host_pair_metrics(records, pairs_by_host[host], models, model_name, weights)
                for model_name in ("A", "ABC")
            }
    aggregate = aggregate_results(host_summaries, pairs_by_host)
    if aggregate["evaluation_hosts"] != len(eval_hosts) or aggregate["disjoint_pairs"] != pair_total:
        raise AssertionError("aggregate support counts drifted from deterministic pair construction")
    return {
        "protocol": PROTOCOL,
        "status": "scored",
        "scope": "synthetic Hbeta-weighted coadds of the selected PHANGS-MUSE catalog; shared labels are not independent abundance ground truth",
        "support": support,
        "pairing": {
            "key": "SHA-256 of UTF-8 P-0104:<Galaxy>:<integer ID>, integer ID as tie-break",
            "within_host_order": "disjoint adjacent pairs; no region reused; last unmatched region dropped",
            "coadd_operator": "Hbeta-weighted linear average of each region's archived line flux divided by that region's archived Hbeta",
            "oxygen_target": "same Hbeta-weighted linear O/H average of the two published 12+log(O/H) labels, converted back to dex",
            "weight_schemes": {name: list(weights) for name, weights in WEIGHT_SCHEMES.items()},
            "no_pair_selection_on_label_or_separation": True,
        },
        "training": {
            "fold_scheme": "P-0093 leave-one-eligible-host-out",
            "training_rows": "original selected regions from all other hosts; no coadds enter training",
            "models": "frozen P-0093 A and ABC ridge with training-only weighted standardization and equal-host weights",
        },
        "results": aggregate,
        "caveats": [
            "The Hbeta-weighted linear O/H target is an illustrative aperture proxy, not oxygen inventory or gas-mass weighting.",
            "Published direct-method labels share oxygen and Balmer flux information with these predictors.",
            "The coadd and resolved predictions use the same pairs and host-specific models; their shift is a measurement-operator change.",
        ],
        "aggregate_only_output": True,
    }


def score(input_path: Path = INPUT_PATH, manifest_path: Path = MANIFEST_PATH) -> dict[str, Any]:
    manifest = P0093.verify_input_pin(input_path, manifest_path)
    records, parse_audit = P0093.parse_tsv(input_path.read_text(encoding="utf-8-sig"))
    if manifest.get("rows_metadata") is not None and manifest["rows_metadata"] != len(records):
        raise ValueError("parsed TSV row count differs from the frozen P-0093 manifest")
    selected, selection_audit = P0093.selection_filter(records)
    result = evaluate_records(selected)
    result["input_reuse"] = {
        "protocol": "P-0093",
        "sha256": str(manifest["sha256"]).lower(),
        "source_url": manifest.get("source_url"),
        "source_table": manifest.get("source_table"),
        "parsed_row_count": int(len(records)),
        "parse_audit": parse_audit,
        "P0093_selection_audit": selection_audit,
        "P0093_helper_sha256": P0093_SOURCE_SHA256,
    }
    return result


def synthetic_records() -> list[dict[str, Any]]:
    lines = [
        "# P-0104 synthetic parser fixture",
        "\t".join(P0093.INPUT_FIELDS),
        "\t".join(["", ""] + ["flux-unit"] * 14 + ["dex", "dex"]),
        "-\t-\t" + "\t".join(["-"] * (len(P0093.INPUT_FIELDS) - 2)),
    ]
    for host_index in range(6):
        host = f"SYN-H{host_index}"
        region_count = 13 if host_index == 0 else 12
        for region_index in range(region_count):
            hb = 100.0 + 5.0 * region_index + host_index
            ha = 2.85 * hb
            log_o3hb = -0.55 + 0.035 * region_index + 0.025 * host_index
            log_niha = -1.05 + 0.021 * region_index + 0.032 * host_index
            log_siiha = -0.82 + 0.017 * region_index + 0.055 * host_index
            oiii = hb * 10.0 ** log_o3hb
            nii = ha * 10.0 ** log_niha
            sii_total = ha * 10.0 ** log_siiha
            sii6717, sii6731 = 0.57 * sii_total, 0.43 * sii_total
            abundance = (
                8.20 + 0.19 * (log_o3hb + 0.5) - 0.12 * (log_niha + 1.0)
                + 0.10 * (log_siiha + 0.8) + 0.009 * host_index
            )
            row = [
                host, str(region_index + 1), hb, hb / 10.0, ha, ha / 10.0,
                oiii, oiii / 10.0, nii, nii / 10.0,
                sii6717, sii6717 / 10.0, sii6731, sii6731 / 10.0,
                abundance, 0.04, nii * 0.01, nii * 0.01 / 8.0,
            ]
            lines.append("\t".join(
                str(value) if isinstance(value, str) else format(float(value), ".12g") for value in row
            ))
    return P0093.parse_tsv("\n".join(lines) + "\n")[0]


def self_test() -> dict[str, Any]:
    checks = 0

    def check(condition: bool, message: str) -> None:
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(message)

    records = synthetic_records()
    selected, selection_audit = P0093.selection_filter(records)
    check(len(selected) == 73 and selection_audit["eligible_rows"] == 73,
          "P-0093 parser/selection did not preserve the synthetic eligible roster")
    counts = Counter(str(row["Galaxy"]) for row in selected)
    eval_hosts = sorted(host for host, count in counts.items() if count >= P0093.MIN_REGIONS_PER_EVAL_HOST)
    pairs, unmatched = disjoint_host_pairs(selected, eval_hosts)
    check(sum(len(host_pairs) for host_pairs in pairs.values()) == 36,
          "synthetic P-0104 pair count is not six complete pairs per host")
    check(unmatched[eval_hosts[0]] == 1 and sum(unmatched.values()) == 1,
          "odd last synthetic region was not dropped exactly once")
    check(all(
        len({int(row["ID"]) for pair in host_pairs for row in pair}) == 2 * len(host_pairs)
        for host_pairs in pairs.values()
    ), "a region was reused in disjoint host pairs")
    pairs_again, unmatched_again = disjoint_host_pairs(selected, eval_hosts)
    check(unmatched == unmatched_again and all(
        [(int(first["ID"]), int(second["ID"])) for first, second in pairs[host]]
        == [(int(first["ID"]), int(second["ID"])) for first, second in pairs_again[host]]
        for host in eval_hosts
    ), "hash-ordered pairs are not deterministic")

    first, second = pairs[eval_hosts[0]][0]
    first_ratios = normalized_line_fluxes(first)
    second_ratios = normalized_line_fluxes(second)
    equal_fluxes = coadded_line_fluxes(first, second, (0.5, 0.5))
    check(np.allclose(equal_fluxes, 0.5 * first_ratios + 0.5 * second_ratios, rtol=0.0, atol=1e-12)
          and math.isclose(float(equal_fluxes[0]), 1.0, abs_tol=1e-12),
          "coaddition was not the linear average of Hbeta-normalized line fluxes")
    feature = coadd_features(first, second, (0.5, 0.5))
    expected_feature = features_from_normalized_fluxes(0.5 * first_ratios + 0.5 * second_ratios)
    check(np.allclose(feature, expected_feature, rtol=0.0, atol=1e-12),
          "coadded line ratios were not formed from the coadded normalized flux vector")
    mixed = mix_oxygen_dex(8.0, 9.0, (0.5, 0.5))
    expected_mixed = 12.0 + math.log10(0.5 * 10.0 ** (8.0 - 12.0) + 0.5 * 10.0 ** (9.0 - 12.0))
    check(math.isclose(mixed, expected_mixed, rel_tol=0.0, abs_tol=1e-12)
          and math.isclose(mix_oxygen_dex(8.37, 8.37, (0.8, 0.2)), 8.37, abs_tol=1e-12),
          "dex labels were averaged directly instead of mixing linear O/H")

    heldout_host = eval_hosts[0]
    models_before = fit_host_models(selected, heldout_host)
    altered = [dict(row) for row in selected]
    for row in altered:
        if row["Galaxy"] == heldout_host:
            row["A(O)"] += 1.5
            row["FOIII5007"] *= 3.0
    models_after = fit_host_models(altered, heldout_host)
    check(all(np.array_equal(models_before[name]["coefficients"], models_after[name]["coefficients"])
              and np.array_equal(models_before[name]["mean"], models_after[name]["mean"])
              and np.array_equal(models_before[name]["scale"], models_after[name]["scale"])
              for name in ("A", "ABC")),
          "held-out host values leaked into P-0093 training models")

    output = evaluate_records(selected)
    output_again = evaluate_records(selected)
    check(output["status"] == "scored" and output["results"]["disjoint_pairs"] == 36,
          "synthetic paired coadd evaluation did not pass support")
    check(output["results"]["host_bootstrap"] == output_again["results"]["host_bootstrap"],
          "paired host bootstrap is not deterministic")
    check(output["aggregate_only_output"] and "per_pair" not in output and "row_predictions" not in output,
          "synthetic scoring output contains individual pair data")

    return {
        "protocol": PROTOCOL,
        "status": "synthetic_checks_passed",
        "synthetic_assertions": checks,
        "real_catalog_rows_or_outcomes_read": False,
        "synthetic_eligible_regions": int(len(selected)),
        "synthetic_disjoint_pairs": int(output["results"]["disjoint_pairs"]),
        "synthetic_evaluation_hosts": int(output["results"]["evaluation_hosts"]),
        "synthetic_unmatched_regions_dropped": int(output["support"]["unmatched_regions_dropped"]),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test", action="store_true", help="run synthetic-only tests")
    modes.add_argument("--score", action="store_true", help="score P-0104 coadds from the pinned catalog")
    parser.add_argument("--input", type=Path, default=INPUT_PATH)
    parser.add_argument("--manifest", type=Path, default=MANIFEST_PATH)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    started = time.perf_counter()
    try:
        result = self_test() if args.self_test else score(args.input, args.manifest)
    except Exception as error:
        result = {
            "protocol": PROTOCOL,
            "status": "synthetic_check_failed" if args.self_test else "blocked_before_score",
            "reason": str(error),
            "real_scores_computed": False,
        }
        encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.output:
            args.output.write_text(encoded, encoding="utf-8")
        else:
            print(encoded, end="")
        return 1
    result["runtime_seconds"] = float(time.perf_counter() - started)
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
