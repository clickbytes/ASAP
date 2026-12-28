"""P-0073 same-object oxygen-line proxy comparison on JADES DR4."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PIN = ROOT / "research/jades-dr4-paired-oxygen-input.json"
DATA = ROOT / ".git/asap-session-inputs"
P3, P5, G3, G5 = "R100_3pix", "R100_5pix", "R1000_3pix", "R1000_5pix"
EXTENSIONS = ("Obs_info", P3, P5, G3, G5)
FIELDS = ("GN", "GS")
BRANCH_FACTOR = 1 + 1 / 2.98
MIN_COUNT = 30


def unambiguous_index(values):
    keys = [str(value).strip() for value in values]
    counts = Counter(keys)
    duplicates = {key for key, count in counts.items() if count > 1}
    return {key: i for i, key in enumerate(keys) if key and key not in duplicates}, duplicates


def trustworthy_line(flux, error):
    return math.isfinite(flux) and math.isfinite(error) and error > 0 and flux >= 5 * error


def log_proxy(numerator, numerator_error, hb, hb_error, blend=False):
    if not (trustworthy_line(numerator, numerator_error) and trustworthy_line(hb, hb_error)):
        return None
    ratio = math.log10(numerator) - math.log10(hb)
    return ratio - math.log10(BRANCH_FACTOR) if blend else ratio


def assemble(tables):
    mappings, duplicates = {}, set()
    for extension, table in tables.items():
        mappings[extension], repeated = unambiguous_index(table["Unique_ID"])
        duplicates |= repeated
    metadata = tables["Obs_info"]
    fields = np.char.strip(np.asarray(metadata["Field"], dtype=str))
    nircam = np.asarray(metadata["NIRCam_DR5_ID"], dtype=np.int64)
    counterpart_counts = Counter((field, identifier) for field, identifier in zip(fields, nircam) if identifier > 0)
    common = set.intersection(*(set(index) for index in mappings.values())) - duplicates
    counts = {"rows_per_extension": {name: len(t["Unique_ID"]) for name, t in tables.items()},
              "unique_ids_duplicated_in_any_extension": len(duplicates),
              "unique_ids_common_to_all_extensions": len(common),
              "counterpart_missing": 0, "counterpart_duplicated": 0,
              "quality_or_field_rejected": 0, "outside_both_redshift_ranges": 0}
    rows = []
    for uid in sorted(common):
        i = mappings["Obs_info"][uid]
        field, identifier = fields[i], nircam[i]
        if identifier <= 0:
            counts["counterpart_missing"] += 1
            continue
        if counterpart_counts[field, identifier] != 1:
            counts["counterpart_duplicated"] += 1
            continue
        z = float(metadata["z_Spec"][i])
        flag = str(metadata["z_Spec_flag"][i]).strip()
        if field not in FIELDS or flag not in ("A", "B") or not math.isfinite(z):
            counts["quality_or_field_rejected"] += 1
            continue
        is_primary = 2.05 <= z < 5.25
        if not (is_primary or 5.4 <= z < 8.5):
            counts["outside_both_redshift_ranges"] += 1
            continue
        row = {"field": str(field), "z": z, "sample": "primary" if is_primary else "aperture"}
        used = (P3, G3) if is_primary else (P3, P5, G3, G5)
        for extension in used:
            index = mappings[extension][uid]
            table = tables[extension]
            if int(table["NIRCam_DR5_ID"][index]) != identifier:
                raise ValueError(f"{extension}: metadata/table counterpart disagreement")
            blend = is_primary and extension == P3
            numerator = "O3_5007d" if blend else "O3_5007"
            row[extension] = log_proxy(
                float(table[f"{numerator}_flux"][index]), float(table[f"{numerator}_flux_err"][index]),
                float(table["HBaB_4861_flux"][index]), float(table["HBaB_4861_flux_err"][index]), blend)
        rows.append(row)
    return rows, counts


def residual_summary(values):
    if not values:
        return {"pairs": 0, "median_dex": None, "median_absolute_dex": None, "mae_dex": None}
    values = np.asarray(values, dtype=float)
    return {"pairs": int(values.size), "median_dex": float(np.median(values)),
            "median_absolute_dex": float(np.median(np.abs(values))),
            "mae_dex": float(np.mean(np.abs(values)))}


def matched_residuals(rows, prism, grating):
    return [row[prism] - row[grating] for row in rows
            if row[prism] is not None and row[grating] is not None]


def analyze(rows):
    primary, aperture, residuals = {}, {}, {}
    for field in FIELDS:
        mid, high = {}, {}
        for tag, low_side in (("low", True), ("high", False)):
            mid_rows = [r for r in rows if r["field"] == field and r["sample"] == "primary"
                        and (r["z"] < 3.5) == low_side]
            differences = matched_residuals(mid_rows, P3, G3)
            residuals[field, tag] = differences
            mid[tag] = {**residual_summary(differences), "eligible_before_line_filters": len(mid_rows),
                        "supported_prism": sum(r[P3] is not None for r in mid_rows),
                        "supported_grating": sum(r[G3] is not None for r in mid_rows)}
            high_rows = [r for r in rows if r["field"] == field and r["sample"] == "aperture"
                         and (r["z"] < 6.5) == low_side]
            common = [r for r in high_rows if all(r[ext] is not None for ext in (P3, P5, G3, G5))]
            d3, d5 = matched_residuals(common, P3, G3), matched_residuals(common, P5, G5)
            high[tag] = {"eligible_before_line_filters": len(high_rows),
                         "prism_minus_grating_3pix": residual_summary(d3),
                         "prism_minus_grating_5pix": residual_summary(d5),
                         "paired_3pix_minus_5pix_contrast": residual_summary([a - b for a, b in zip(d3, d5)]),
                         "all_5pix_pairs": residual_summary(matched_residuals(high_rows, P5, G5))}
        low_value, high_value = mid["low"]["median_dex"], mid["high"]["median_dex"]
        mid["high_minus_low_median_dex"] = high_value - low_value if None not in (low_value, high_value) else None
        primary[field], aperture[field] = mid, high

    calibration_transfer = {}
    for train, test in (FIELDS, FIELDS[::-1]):
        training_low = primary[train]["low"]
        held_high = np.asarray(residuals[test, "high"])
        if training_low["pairs"] and held_high.size:
            raw = float(np.mean(np.abs(held_high)))
            offset = training_low["median_dex"]
            corrected = float(np.mean(np.abs(held_high - offset)))
            calibration_transfer[f"{train}_to_{test}"] = {"fitted_offset_dex": offset,
                                                         "high_z_pairs": int(held_high.size),
                                                         "raw_high_z_mae_dex": raw, "corrected_high_z_mae_dex": corrected}
    supported = all(primary[field][tag]["pairs"] >= MIN_COUNT for field in FIELDS for tag in ("low", "high"))
    trends = [primary[field]["high_minus_low_median_dex"] for field in FIELDS]
    passed = all(abs(value) >= 0.05 for value in trends) and trends[0] * trends[1] > 0 if supported else None
    return {"primary_3pix": primary, "high_redshift_aperture_control": aperture,
            "opposite_field_low_to_high_offset_transfer": calibration_transfer,
            "trend_gate": {"minimum_pairs_per_cell": MIN_COUNT, "support_met": supported, "passed": passed}}


def self_test():
    assert math.isclose(log_proxy(10 * BRANCH_FACTOR, 1, 5, 1, True), math.log10(2))
    assert math.isclose(log_proxy(10, 1, 5, 1), log_proxy(100, 10, 50, 10))
    assert log_proxy(4.99, 1, 5, 1) is None and log_proxy(10, 1, 0, 1) is None
    assert log_proxy(10, 0, 5, 1) is None and log_proxy(float("nan"), 1, 5, 1) is None
    assert unambiguous_index(["a", "b", "a", "", "c"]) == ({"b": 1, "c": 4}, {"a"})
    fixture = [{"sample": "primary", "field": field, "z": z, P3: p, G3: 0.1}
               for field in FIELDS for z, p in ((2.5, 0.2), (4.5, 0.3)) for _ in range(30)]
    scored = analyze(fixture)
    assert scored["trend_gate"]["passed"]
    assert math.isclose(scored["primary_3pix"]["GN"]["high_minus_low_median_dex"], 0.1)
    assert not analyze(fixture[:-1])["trend_gate"]["support_met"]
    print("P-0073: eight synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "jades-paired-oxygen-proxy-report.json")
    args = parser.parse_args()
    self_test()
    if not args.score:
        return
    from astropy.io import fits

    pin = json.loads(PIN.read_text())
    path = DATA / pin["file"]
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != pin["sha256"]:
        raise ValueError("JADES input digest mismatch")
    with fits.open(path, memmap=True) as hdus:
        tables = {name: hdus[name].data for name in EXTENSIONS}
        rows, counts = assemble(tables)
    result = {"protocol": "P-0073", "source": pin, "join_counts": counts, **analyze(rows)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
