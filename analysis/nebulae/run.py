"""Reproduce the P-0006 endpoint and left-out-host field acquisition replay."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from catalog import (
    DATA,
    ROOT,
    SLOPE,
    components,
    distortion,
    fields_for_host,
    load_catalog,
    o3n2,
    parent_mask,
    select,
)
from policy import bootstrap_hosts, crossfit, run_host


def save_json(path, obj):
    path.write_text(
        json.dumps(obj, indent=2, allow_nan=False, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


def physical_endpoint(t):
    hosts = np.unique(t["GAL_NAME"])
    scenarios = {
        "primary": {},
        "corrected": {"corrected": True},
        "three_BPT": {"three_bpt": True},
        "SNR10": {"snr": 10},
        "equal_weights": {},
    }
    report, selected = {}, {}
    for name, options in scenarios.items():
        good, flux, cutflow = select(t, **options)
        details = {}
        for host in hosts:
            mask = (t["GAL_NAME"] == host) & good
            result = components(flux[mask], equal_weights=name == "equal_weights")
            if mask.sum() >= 30 and result is not None:
                details[str(host)] = result
        d = np.array([v["D"] for v in details.values()])
        idx = bootstrap_hosts(len(d))
        abs_ci = np.quantile(np.median(np.abs(d[idx]), axis=1), [0.025, 0.975])
        report[name] = dict(
            cutflow=cutflow,
            hosts=details,
            n_hosts=len(d),
            positive_hosts=int((d > 0).sum()),
            median_abs=float(np.median(abs(d))),
            median_abs_ci95=abs_ci.tolist(),
            median_signed=float(np.median(d)),
            median_signed_ci95=np.quantile(np.median(d[idx], axis=1), [0.025, 0.975]).tolist(),
            threshold_0_010=(
                "above" if abs_ci[0] > 0.01 else "below" if abs_ci[1] < 0.01 else "unresolved"
            ),
        )
        if name == "primary":
            selected = (good, flux)
    return report, selected


def run_grid(t, width, reference, selected, out):
    good, flux = selected
    metadata, errors, traces, inventory = {}, {}, {}, {}
    parent = parent_mask(t)
    for host, result in reference.items():
        f = fields_for_host(t, parent & (t["GAL_NAME"] == host), good, flux, width)
        np.testing.assert_allclose(distortion(f.totals.sum(axis=0)), result["D"], atol=1e-12)
        inventory[host] = dict(
            xy=f.xy.tolist(),
            median_radius_reff=f.radius.tolist(),
            radial_stratum=f.strata.tolist(),
            n_parent=f.candidates.tolist(),
            n_spectroscopic=f.eligible.tolist(),
            sufficient_statistics=f.totals.tolist(),
        )
        if len(f.strata) < 8:
            continue
        meta, tr, err = run_host(host, width, f, result["D"])
        metadata[host], errors[host] = meta, err
        traces.update({host + "__" + k: v for k, v in tr.items()})
    heldout, summary, _ = crossfit(errors, metadata)
    save_json(out / f"fields-{width}.json", inventory)
    np.savez_compressed(out / f"traces-{width}.npz", **traces)
    return dict(
        hosts=heldout,
        performance=summary,
        excluded_lt8_fields=sorted(set(reference) - set(heldout)),
    )


def main(source, out):
    t = load_catalog(source)
    report, selected = physical_endpoint(t)
    good, flux = selected
    sample = flux[good][:100]
    np.testing.assert_allclose(components(sample)["D"], components(sample * 123)["D"], atol=1e-12)
    const = np.array([1.0, 0.8, 3.1, 0.6])[None, :] * np.arange(1, 51)[:, None]
    np.testing.assert_allclose(components(const)["D"], 0, atol=1e-12)
    q = o3n2(sample)
    expected = SLOPE * (np.average(q, weights=sample[:, 2]) - o3n2(sample.sum(axis=0)))
    np.testing.assert_allclose(
        expected, components(sample)["pooled"] - components(sample)["resolved"], atol=1e-12
    )
    out.mkdir(parents=True, exist_ok=True)
    save_json(out / "mixing.json", report)
    acquisition = {
        str(width): run_grid(t, width, report["primary"]["hosts"], selected, out)
        for width in (60, 30)
    }
    save_json(out / "acquisition.json", acquisition)
    primary = report["primary"]
    print(json.dumps({k: v for k, v in primary.items() if k != "hosts"}, indent=1))
    for width, v in acquisition.items():
        print(width, json.dumps(v["performance"]["0.5"]))
    print(
        "Protocol SHA256 (LF):",
        hashlib.sha256(
            (ROOT / "protocols/P-0006.md").read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DATA / "phangs-dr11.fits.gz")
    parser.add_argument("--out", type=Path, default=DATA)
    args = parser.parse_args()
    main(args.source, args.out)
