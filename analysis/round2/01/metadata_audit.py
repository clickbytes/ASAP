"""Read only release documentation, CSV header and Parquet footer schema.

No SN rows, light-curve flux, fitted parameters or observing-log row groups
are read or saved. Remote bytes stay in memory; stdout is an audit summary.
Run with Python -B. This is a metadata availability audit, not a survey score.
"""
import argparse
import csv
import datetime
import hashlib
import io
import json
import math
import re
import struct
import time
import urllib.request
import xml.etree.ElementTree as ET

COMMIT = "260e136be064708e1238719880ce18844027422e"
BASE = "https://ztfcosmo.in2p3.fr/download/"


def request(url, headers=None, method=None, limit=1_000_000):
    with urllib.request.urlopen(urllib.request.Request(
            url, headers=headers or {}, method=method), timeout=45) as response:
        status, response_headers = response.status, dict(response.headers)
        if headers and "Range" in headers and status != 206:
            raise RuntimeError("Range ignored; closed without reading body")
        body = b"" if method == "HEAD" else response.read(limit + 1)
        if len(body) > limit:
            raise RuntimeError("Response exceeded bounded read")
        return status, response_headers, body


class Compact:
    """Minimal independent Thrift compact reader for a Parquet schema prefix.

    Implements only metadata value decoding. The schema reader stops before
    row-group metadata; the summary reader inspects precomputed statistics.
    Neither reads pages, row groups or photometry.
    """
    def __init__(self, data):
        self.data, self.pos = data, 0

    def take(self, n):
        end = self.pos + n
        if end > len(self.data):
            raise ValueError("Truncated compact value")
        out, self.pos = self.data[self.pos:end], end
        return out

    def byte(self):
        return self.take(1)[0]

    def varint(self):
        out, shift = 0, 0
        while shift <= 63:
            b = self.byte()
            out |= (b & 127) << shift
            if not b & 128:
                return out
            shift += 7
        raise ValueError("Overlong varint")

    def integer(self):
        v = self.varint()
        return (v >> 1) ^ -(v & 1)

    def value(self, kind):
        if kind in (1, 2):
            return kind == 1
        if kind == 3:
            return int.from_bytes(self.take(1), "little", signed=True)
        if kind in (4, 5, 6):
            return self.integer()
        if kind == 7:
            return struct.unpack("<d", self.take(8))[0]
        if kind == 8:
            return self.take(self.varint())
        if kind in (9, 10):
            h = self.byte()
            count, element = h >> 4, h & 15
            if count == 15:
                count = self.varint()
            return [self.value(element) for _ in range(count)]
        if kind == 12:
            result, previous = {}, 0
            while True:
                h = self.byte()
                if h == 0:
                    return result
                field = previous + (h >> 4) if h >> 4 else self.integer()
                result[field] = self.value(h & 15)
                previous = field
        if kind == 11:
            count = self.varint()
            if count == 0:
                return []
            types = self.byte()
            return [(self.value(types >> 4), self.value(types & 15))
                    for _ in range(count)]
        raise ValueError(f"Unsupported compact type {kind}")

    def parquet_schema(self):
        previous = 0
        while True:
            h = self.byte()
            if not h:
                raise ValueError("No schema in footer")
            field = previous + (h >> 4) if h >> 4 else self.integer()
            value = self.value(h & 15)
            if field == 2:
                return [{"name": item[4].decode(), "physical_type": item.get(1),
                         "repetition": item.get(3), "children": item.get(5)}
                        for item in value]
            previous = field


def footer_summary(footer):
    # FileMetadata is a compact struct. Only precomputed numeric statistics
    # of observing-log columns are exported, never SN data or visit rows.
    metadata = Compact(footer).value(12)
    groups = metadata[4]
    if metadata[3] != sum(g[3] for g in groups):
        raise ValueError("Footer row-count inconsistency")
    selected = {"mjd", "rcid", "fieldid", "expid", "infobits", "skynoise", "gain", "maglimit", "zp"}
    ranges = {key: [] for key in sorted(selected)}
    for group in groups:
        for column in group[1]:
            column_meta = column.get(3, {})
            path = column_meta.get(3, [])
            if len(path) != 1:
                continue
            name = path[0].decode()
            if name not in selected:
                continue
            stats = column_meta.get(12, {})
            # Modern min_value/max_value, fallback to legacy min/max.
            lo, hi = stats.get(6, stats.get(2)), stats.get(5, stats.get(1))
            if lo is None or hi is None:
                continue
            fmt = "<" + {1: "i", 2: "q", 4: "f", 5: "d"}[column_meta[1]]
            if len(lo) != struct.calcsize(fmt) or len(hi) != struct.calcsize(fmt):
                raise ValueError(f"Unexpected statistics representation for {name}")
            ranges[name].append((struct.unpack(fmt, lo)[0], struct.unpack(fmt, hi)[0]))
            if ranges[name][-1][0] > ranges[name][-1][1]:
                raise ValueError("Reversed footer statistics")
    mjd_min = min(v[0] for v in ranges["mjd"])
    mjd_max = max(v[1] for v in ranges["mjd"])
    epoch = datetime.datetime(1858, 11, 17)
    return {"declared_rows": metadata[3], "row_group_count": len(groups),
            "row_group_row_count_sum": sum(g[3] for g in groups),
            "mjd_epoch_calendar_labels": [str(epoch + datetime.timedelta(days=v))
                                          for v in [mjd_min, mjd_max]],
            "mjd_float32_spacing_seconds_at_bounds": [
                2.**(math.floor(math.log2(abs(v)))-23)*86400 for v in [mjd_min, mjd_max]],
            "footer_statistics_only": {key: {
                "minimum": min(v[0] for v in values),
                "maximum": max(v[1] for v in values),
                "groups_with_statistics": len(values)} for key, values in ranges.items() if values},
            "limits": "Min/max do not establish cadence, unique counts, completeness or quality"}


def audit():
    started = time.perf_counter()
    out = {"kind": "external_metadata_only", "accessed_utc":
           datetime.datetime.now(datetime.timezone.utc).isoformat(),
           "reader_code_commit": COMMIT, "sn_rows_read": 0,
           "lightcurves_read": 0, "observing_log_row_groups_read": 0}
    source_url = f"https://raw.githubusercontent.com/ZwickyTransientFacility/ztfcosmo/{COMMIT}/ztfcosmo/io.py"
    _, _, source = request(source_url)
    text = source.decode()
    assert '"observing_logs.parquet"' in text
    assert 'ztfdr2name.replace("/", "__")' in text
    out["reader_source"] = {"url": source_url,
                            "sha256": hashlib.sha256(source).hexdigest()}
    header_url = BASE + "tables__snia_data.csv"
    # The 240-byte length was established by initial header-only inspection.
    # A range request now prevents even HTTP client prefetch of outcome rows.
    _, csv_headers, header = request(header_url, {"Range": "bytes=0-239"}, limit=240)
    match = re.fullmatch(r"bytes 0-239/(\d+)", csv_headers.get("Content-Range", ""))
    if not match or int(match[1]) < 240 or len(header) != 240:
        raise ValueError("Invalid CSV Content-Range or body length")
    if not header.endswith(b"\n") or header.count(b"\n") != 1:
        raise ValueError("Changed CSV header; do not extend into outcome rows")
    names = next(csv.reader(io.StringIO(header.decode())))
    assert "redshift" in names and "t0" in names and "x1" in names
    out["sn_table"] = {"url": header_url, "header_sha256":
                       hashlib.sha256(header).hexdigest(), "columns": names,
                       "bytes_consumed_by_application": len(header),
                       "range_response": csv_headers.get("Content-Range")}
    logs_url = BASE + "tables__observing_logs.parquet"
    _, head, _ = request(logs_url, method="HEAD")
    _, tail_headers, tail = request(logs_url, {"Range": "bytes=-8"}, limit=8)
    assert tail[-4:] == b"PAR1"
    metadata_bytes = int.from_bytes(tail[:4], "little")
    if not 0 < metadata_bytes < 1_000_000:
        raise ValueError("Unexpected metadata size")
    size = int(head["Content-Length"])
    first, last = size - 8 - metadata_bytes, size - 9
    _, foot_headers, footer = request(
        logs_url, {"Range": f"bytes={first}-{last}"}, limit=metadata_bytes)
    assert len(footer) == metadata_bytes
    schema = Compact(footer).parquet_schema()
    assert schema[0]["children"] == len(schema)-1
    assert tail_headers.get("ETag") == foot_headers.get("ETag") == head.get("ETag")
    assert tail_headers.get("Content-Range") == f"bytes {size-8}-{size-1}/{size}"
    assert foot_headers.get("Content-Range") == f"bytes {first}-{last}/{size}"
    out["observing_logs"] = {"url": logs_url, "http_content_length": size,
        "last_modified": head.get("Last-Modified"), "etag": head.get("ETag"),
        "footer_sha256": hashlib.sha256(footer).hexdigest(),
        "footer_bytes": metadata_bytes, "schema": schema,
        "footer_summary": footer_summary(footer),
        "range_responses": [tail_headers.get("Content-Range"),
                            foot_headers.get("Content-Range")]}
    out["filters"] = {}
    keep = {"WavelengthMin", "WavelengthMax", "WavelengthEff", "WavelengthUnit",
            "ProfileReference", "Description"}
    for band in "gri":
        url = "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=Palomar/ZTF." + band
        _, _, body = request(url)
        params = {e.attrib["name"]: e.attrib["value"] for e in ET.fromstring(body).iter()
                  if e.tag.endswith("PARAM") and e.attrib.get("name") in keep}
        assert params["WavelengthUnit"] == "Angstrom"
        out["filters"][band] = {"url": url, "response_sha256":
                               hashlib.sha256(body).hexdigest(), "metadata": params}
    out["limits"] = ["No survey completeness or event support measured",
                     "A schema is not proof of usable rows or quality semantics",
                     "Source code Apache-2.0 does not establish remote data license",
                     "SVO min/max are 1%-of-maximum transmission boundaries",
                     "No third-party table rows or throughput arrays exported"]
    out["runtime_seconds"] = time.perf_counter() - started
    return out


def self_test():
    # Hand-written synthetic compact schema: version=1, schema=[name='root'].
    raw = bytes([0x15, 2, 0x19, 0x1c, 0x48, 4]) + b"root" + bytes([0])
    assert Compact(raw).parquet_schema() == [
        {"name": "root", "physical_type": None, "repetition": None, "children": None}]
    assert Compact(bytes([1])).integer() == -1
    assert Compact(bytes([0xac, 2])).varint() == 300
    try:
        Compact(b"").byte()
    except ValueError:
        pass
    else:
        raise AssertionError("Truncation not rejected")
    # Hand-written compact metadata with one FLOAT MJD column. It is an
    # isolated summary-reader fixture, not a complete Parquet file. This
    # guards the real FLOAT-versus-DOUBLE regression found during the audit.
    hi, lo = 59273.55859375, 58288.171875
    stats = b"\x58\x04" + struct.pack("<f", hi) + b"\x18\x04" + struct.pack("<f", lo) + b"\0"
    col_meta = b"\x15\x08\x29\x18\x03mjd\x9c" + stats + b"\0"
    chunk = b"\x3c" + col_meta + b"\0"
    group = b"\x19\x1c" + chunk + b"\x26\x04\0"
    fake = b"\x36\x04\x19\x1c" + group + b"\0"
    summary = footer_summary(fake)
    assert summary["declared_rows"] == summary["row_group_row_count_sum"] == 2
    bounds = summary["footer_statistics_only"]["mjd"]
    assert bounds["minimum"] == lo and bounds["maximum"] == hi
    assert summary["mjd_float32_spacing_seconds_at_bounds"] == [337.5, 337.5]
    return {"synthetic_parser_assertions": 7, "status": "pass"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--online", action="store_true")
    args = parser.parse_args()
    print(json.dumps(audit() if args.online else self_test(), indent=2))
