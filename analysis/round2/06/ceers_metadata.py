"""Metadata-only CEERS diagnostic; no spectra, fluxes, or raw tables are saved.

Default: synthetic software checks. --live queries explicitly listed MAST
metadata columns and official aperture/yield CSVs, printing only our aggregate
diagnostic. CAOM endpoints do not establish valid per-target wavelength pixels.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import math
import re
import time
import urllib.parse
import urllib.request

ENDPOINT = "https://mast.stsci.edu/api/v0/invoke"
COLUMNS = "obsid,obs_id,instrument_name,filters,target_name,s_ra,s_dec,em_min,em_max,proposal_id,calib_level"
FILTERS = [
    {"paramName": "obs_collection", "values": ["JWST"]},
    {"paramName": "proposal_id", "values": ["1345"]},
    {"paramName": "instrument_name", "values": ["NIRSPEC/MSA"]},
]
POINTINGS = (4, 5, 7, 8, 9, 10)
GRATINGS = ("G140M", "G235M", "G395M")
TACC = "http://web.corral.tacc.utexas.edu/ceersdata/DR07/NIRSpec"


def aperture_diagnostic(text, pointing):
    reader = csv.DictReader(io.StringIO(text))
    expected = {"MPT_ID"} | {f"px{i}_{g}" for g in GRATINGS for i in (1, 2)}
    if set(reader.fieldnames or []) != expected:
        raise ValueError("Aperture metadata schema changed; inspect header before proceeding")
    rows = list(reader)
    ids, widths, shifted = set(), {g: Counter() for g in GRATINGS}, 0
    all_three_width3 = 0
    for r in rows:
        ident = int(r["MPT_ID"])
        if ident in ids:
            raise ValueError("Duplicate MPT_ID within an aperture table")
        ids.add(ident)
        bounds = [tuple(float(r[f"px{i}_{g}"]) for i in (1, 2)) for g in GRATINGS]
        for g, (lower, upper) in zip(GRATINGS, bounds):
            if not all(map(math.isfinite, (lower, upper))) or upper <= lower:
                raise ValueError("Missing or invalid aperture bounds")
            widths[g][str(upper - lower)] += 1
        shifted += len(set(bounds)) > 1
        all_three_width3 += all(upper - lower == 3 for lower, upper in bounds)
    return {"pointing": pointing, "aperture_rows": len(rows),
            "boundary_difference_histogram_pixels": {g: dict(sorted(v.items())) for g, v in widths.items()},
            "different_bounds_between_gratings_rows": shifted,
            "boundary_difference_exactly_3_all_gratings_rows": all_three_width3,
            "boundary_difference_is_not_proven_operator_equivalence": True}


def fetch_aperture(pointing):
    url = f"{TACC}/nirspec{pointing}/P{pointing}_Mgrat_custaper.csv"
    with urllib.request.urlopen(url, timeout=15) as response:
        raw = response.read(100001)
    if len(raw) > 100000:
        raise ValueError("Unexpected metadata response size")
    result = aperture_diagnostic(raw.decode("utf-8-sig"), pointing)
    result.update({"url": url, "raw_bytes": len(raw),
                   "raw_sha256": hashlib.sha256(raw).hexdigest(),
                   "transport": "HTTP; server authenticity not established"})
    ids = {int(r["MPT_ID"]) for r in csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))}
    return result, ids


def yield_diagnostic(aperture_ids, caom_rows):
    url = f"{TACC}/CEERS_NIRSpec_MSA_master_yield_dr0.7.csv"
    expected = {"MSA_ID", "ra", "dec"} | {f"{m}_{p}" for m, ps in (
        ("Mgrat", POINTINGS), ("prism", (4, 5, 7, 8, 9, 10, 11, 12))) for p in ps}
    with urllib.request.urlopen(url, timeout=15) as response:
        header = response.readline()
        if set(next(csv.reader([header.decode("utf-8-sig").strip()]))) != expected:
            raise ValueError("Yield schema changed; stop before reading unreviewed columns")
        rest = response.read(500001)
    if len(rest) > 500000:
        raise ValueError("Unexpected yield metadata size")
    raw = header + rest
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    ids = [int(r["MSA_ID"]) for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("Master yield source IDs are not unique")
    medium = {p: {int(r["MSA_ID"]) for r in rows if r[f"Mgrat_{p}"] == "True"} for p in POINTINGS}
    for r in rows:
        if any(r[k] not in ("True", "False") for k in expected - {"MSA_ID", "ra", "dec"}):
            raise ValueError("Unrecognized coverage flag")
    union = set().union(*medium.values())
    archive_tokens = {g: {int(m.group(1)) for r in caom_rows if g in r["filters"]
                          and (m := re.search(r"_s([0-9]+)_", r["obs_id"]))} for g in GRATINGS}
    by_id = {int(r["MSA_ID"]): r for r in rows}
    reconciliation = []
    for p in POINTINGS:
        group = [r for r in caom_rows if "G140M" in r["filters"] and
                 re.search(rf"-P{p}-MR-", r["target_name"])]
        tokens = {int(m.group(1)) for r in group if
                  (m := re.search(r"_s([0-9]+)_", r["obs_id"]))}
        matched = tokens & medium[p]
        separations = []
        for r in group:
            m = re.search(r"_s([0-9]+)_", r["obs_id"])
            if not m or int(m.group(1)) not in matched:
                continue
            y = by_id[int(m.group(1))]
            ra1, de1, ra2, de2 = map(math.radians, (float(r["s_ra"]), float(r["s_dec"]), float(y["ra"]), float(y["dec"])))
            h = math.sin((de1-de2)/2)**2 + math.cos(de1)*math.cos(de2)*math.sin((ra1-ra2)/2)**2
            separations.append(math.degrees(2*math.asin(math.sqrt(min(1,h))))*3600)
        reconciliation.append({"pointing": p, "matched_numeric_source_ids": len(matched),
            "yield_only_ids": len(medium[p]-tokens), "archive_only_tokens": len(tokens-medium[p]),
            "distinct_caom_coordinates_all_row_types": len({(r["s_ra"],r["s_dec"]) for r in group}),
            "matched_coordinate_separation_arcsec_min_max": [min(separations),max(separations)] if separations else None,
            "matched_within_one_arcsec": sum(x <= 1 for x in separations),
            "coordinate_pairs_examined": len(separations)})
    return {"pointing_source_coordinate_reconciliation": reconciliation,
            "url": url, "raw_bytes": len(raw), "raw_sha256": hashlib.sha256(raw).hexdigest(),
            "transport": "HTTP; server authenticity not established",
            "master_metadata_rows": len(rows), "medium_unique_msa_ids": len(union),
            "medium_pointing_memberships": sum(map(len, medium.values())),
            "medium_ids_in_multiple_pointings": sum(sum(i in s for s in medium.values()) > 1 for i in union),
            "archive_source_token_numeric_join": {g: {
                "matched_yield_medium_ids": len(ids & union),
                "yield_medium_ids_without_s_token": len(union - ids),
                "s_tokens_without_yield_medium_id": len(ids - union)} for g, ids in archive_tokens.items()},
            "pointing_join_diagnostics": [{"pointing": p, "yield_medium_ids": len(medium[p]),
                "aperture_ids": len(aperture_ids[p]),
                "yield_ids_without_aperture": len(medium[p] - aperture_ids[p]),
                "aperture_ids_without_yield_flag": len(aperture_ids[p] - medium[p])} for p in POINTINGS],
            "coverage_flags_are_not_verified_wavelength_or_precision_support": True}


def request_spec(page=1, pagesize=5000):
    return {"service": "Mast.Caom.Filtered", "params": {
        "columns": COLUMNS, "filters": FILTERS}, "format": "json",
        "pagesize": pagesize, "page": page}


def instrument_spec(page=1, pagesize=5000):
    return {"service": "Mast.Jwst.Filtered.Nirspec", "params": {
        "columns": "filename,program,observtn,visit_id,obslabel,grating,filter,apername,pps_aper,msametfl,msametid,msaconid,exp_type",
        "filters": [{"paramName": "program", "values": ["01345"]},
                    {"paramName": "exp_type", "values": ["NRS_MSASPEC"]},
                    {"paramName": "grating", "values": ["G140M", "G235M", "G395M"]}]},
        "format": "json", "pagesize": pagesize, "page": page}


def fetch(query):
    payload = urllib.parse.urlencode({"request": json.dumps(query)}).encode()
    request = urllib.request.Request(ENDPOINT, data=payload)
    with urllib.request.urlopen(request, timeout=30) as response:
        result = json.load(response)
    if result.get("status") != "COMPLETE":
        raise ValueError(f"Incomplete archive response: {result.get('status')}")
    return result


def collect(get=fetch, pagesize=5000, spec=request_spec, identity="obsid"):
    rows, seen = [], set()
    first = get(spec(1, pagesize))
    allowed = set(spec(1, pagesize)["params"]["columns"].split(","))
    paging = first["paging"]
    total, pages = int(paging["rowsFiltered"]), int(paging["pagesFiltered"])
    if pages < 1 or pages > 20:
        raise ValueError("Unexpected page count; review scope before continuing")
    for page in range(1, pages + 1):
        result = first if page == 1 else get(spec(page, pagesize))
        if int(result["paging"]["rowsFiltered"]) != total:
            raise ValueError("Archive changed during pagination")
        for row in result["data"]:
            if set(row) - allowed:
                raise ValueError("Unexpected column: metadata allowlist violated")
            if row[identity] in seen:
                raise ValueError("Repeated identifier across pages; incomplete pagination")
            seen.add(row[identity])
            rows.append(row)
    if len(rows) != total:
        raise ValueError(f"Incomplete roster: {len(rows)} != {total}")
    return rows, pages


def summarize_instrument(rows):
    for r in rows:
        if int(r["program"]) != 1345 or r["exp_type"] != "NRS_MSASPEC" or r["grating"] not in ("G140M", "G235M", "G395M"):
            raise ValueError("Instrument result outside requested scope")
    canonical = json.dumps(sorted(rows, key=lambda x: x["filename"]),
                           sort_keys=True, separators=(",", ":"))
    return {"file_metadata_rows": len(rows),
            "canonical_metadata_sha256": hashlib.sha256(canonical.encode()).hexdigest(),
            "grating_file_counts": dict(sorted(Counter(r["grating"] for r in rows).items())),
            "aperture_keyword_counts": dict(sorted(Counter(r["apername"] for r in rows).items())),
            "observation_label_counts": dict(sorted(Counter(r["obslabel"] for r in rows).items())),
            "distinct_visit_count": len({r["visit_id"] for r in rows}),
            "distinct_msa_metadata_filenames": len({r["msametfl"] for r in rows if r["msametfl"]}),
            "missing_msa_metadata_rows": sum(not r["msametfl"] for r in rows),
            "custom_extraction_width_pixels": "not present in requested instrument keywords",
            "meaning": "file metadata; repeated processing products are not independent exposures or targets"}


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        if row["proposal_id"] != "1345" or row["instrument_name"] != "NIRSPEC/MSA":
            raise ValueError("Archive returned an out-of-scope record")
        grouped[(row["filters"], row["calib_level"])].append(row)
    cells = []
    for (mode, level), group in sorted(grouped.items()):
        # ID suffix is only an archive source token; non-s tokens must not
        # silently become astrophysical source counts.
        source_tokens = {m.group(1) for r in group if
                         (m := re.search(r"_(s[0-9]+)_", r["obs_id"]))}
        cells.append({"mode": mode, "calib_level": level, "archive_rows": len(group),
                      "identifier_prefix_counts": dict(sorted(Counter(
                          m.group(1) if (m := re.search(r"_([a-z])[0-9]+_", r["obs_id"]))
                          else "unparsed" for r in group).items())),
                      "distinct_source_tokens_not_unique_sky_targets": len(source_tokens),
                      "missing_wavelength_envelope_rows": sum(
                          r["em_min"] is None or r["em_max"] is None for r in group),
                      "wavelength_envelopes_nm": sorted({
                          (r["em_min"], r["em_max"]) for r in group
                          if r["em_min"] is not None and r["em_max"] is not None}),
                      "pointing_labels": dict(sorted(Counter(
                          r["target_name"] for r in group).items()))})
    canonical = json.dumps(sorted(rows, key=lambda x: x["obsid"]),
                           sort_keys=True, separators=(",", ":"))
    return {"archive_rows": len(rows), "canonical_metadata_sha256":
            hashlib.sha256(canonical.encode()).hexdigest(), "cells": cells,
            "source_level_valid_pixels": "unknown",
            "aperture_compatibility": "unknown",
            "unique_astrophysical_target_count": "unknown",
            "external_transfer_performance": "not evaluated"}


def self_test():
    def row(i, token="s000001", mode="F100LP;G140M"):
        return dict(obsid=i, obs_id=f"jw01345-o001_{token}_nirspec", instrument_name="NIRSPEC/MSA",
                    filters=mode, target_name="SYNTHETIC", s_ra=0, s_dec=0,
                    em_min=1000, em_max=1800, proposal_id="1345", calib_level=3)
    fixture = [row(1), row(2), row(3, "b000001"), row(4, "s000002", "CLEAR;PRISM")]
    def fake(q):
        p, n = q["page"], q["pagesize"]
        return {"status": "COMPLETE", "paging": {"rowsFiltered": 4, "pagesFiltered": 2},
                "data": fixture[(p-1)*n:p*n]}
    rows, pages = collect(fake, 2)
    out = summarize(rows)
    assert len(rows) == 4 and pages == 2
    assert out["cells"][1]["distinct_source_tokens_not_unique_sky_targets"] == 1
    assert out["cells"][1]["archive_rows"] == 3
    missing = summarize([{**row(1), "em_min": None}])
    assert missing["cells"][0]["missing_wavelength_envelope_rows"] == 1
    assert missing["cells"][0]["wavelength_envelopes_nm"] == []
    header = "MPT_ID," + ",".join(f"px{i}_{g}" for g in GRATINGS for i in (1, 2))
    ap = aperture_diagnostic(header + "\n1,0.5,3.5,1.5,4.5,0.5,3.5\n", 0)
    assert ap["boundary_difference_exactly_3_all_gratings_rows"] == 1
    assert ap["different_bounds_between_gratings_rows"] == 1
    for bad in (lambda q: {**fake(q), "data": fixture[:2]},
                lambda q: {**fake(q), "data": []},
                lambda q: {**fake(q), "data": [{**row(q["page"]), "flux": 1}]}):
        try:
            collect(bad, 2)
        except ValueError:
            pass
        else:
            raise AssertionError("Pagination/allowlist failure was not rejected")
    return {"synthetic_checks": 10, "passed": True,
            "scope": "software only; no observational transfer or support test"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    start = time.monotonic()
    output = {"synthetic": self_test()}
    if args.live:
        rows, pages = collect()
        output.update({"caom_retrieved_utc": datetime.now(timezone.utc).isoformat(),
                       "request": request_spec(), "endpoint": ENDPOINT,
                       "pages": pages, "diagnostic": summarize(rows)})
        instrument_rows, instrument_pages = collect(spec=instrument_spec, identity="filename")
        output["instrument_request"] = instrument_spec()
        output["instrument_pages"] = instrument_pages
        output["instrument_diagnostic"] = summarize_instrument(instrument_rows)
        with ThreadPoolExecutor(max_workers=3) as pool:
            aperture_results = list(pool.map(fetch_aperture, POINTINGS))
        output["custom_aperture_diagnostics"] = [r[0] for r in aperture_results]
        output["yield_metadata_diagnostic"] = yield_diagnostic(
            {p: result[1] for p, result in zip(POINTINGS, aperture_results)}, rows)
    output["completed_utc"] = datetime.now(timezone.utc).isoformat()
    output["runtime_s"] = round(time.monotonic() - start, 6)
    print(json.dumps(output, indent=2))
