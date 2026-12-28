"""P-0037 DESI DR1 native-camera paired input and range reader.

The default invocation runs synthetic checks only.  ``--score`` is the
explicit post-freeze study path and uses the frozen P-0037 match-candidate
metadata by default.  Native coadds are read with HTTP byte ranges; this
script never needs to download a full coadd file.

Integrity note: each acquired byte range is SHA-256 hashed and tied to the
source URL, total object size, ETag and Last-Modified validator.  The range
reader uses If-Range when a validator is available and rejects a changed or
non-range response.  These hashes authenticate the bytes actually used, but
are not a full-file SHA-256 of a multi-gigabyte coadd.  For reproducible
replay, retain the recorded URLs, validators, range offsets and range hashes.
The public DR1 release is expected to be immutable, but server-side HTTP
validators are not a cryptographic signature.
"""

import argparse
import csv
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import re
import time
from collections import Counter
from zipfile import ZipFile

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / ".git" / "asap-session-inputs"
DEFAULT_METADATA = INPUTS / "desi-sdss-replay-match-candidates.json"
DEFAULT_OUTPUT = INPUTS / "desi-native-paired-score.json"
DATA_LAB_QUERY = "https://datalab.noirlab.edu/query/query"
DATA_LAB_TOKEN = "anonymous.0.0.anon_access"
DESI_DR1_ROOT = "https://data.desi.lbl.gov/public/dr1"
WINDOW = 12.0
CAMERAS = ("B", "R", "Z")
FITS_BLOCK = 2880
MAX_RANGE_BYTES = 16 * 1024 * 1024
ZPIX_BATCH_SIZE = 10
ZPIX_RETRY_DELAYS = (2.0, 5.0)


def load_paired_module():
    path = ROOT / "analysis" / "paired-doublet-repeatability.py"
    spec = importlib.util.spec_from_file_location("paired_doublet_repeatability", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load shared P-0037 helpers: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


paired = load_paired_module()


class MemoryRangeSource:
    """Small in-memory range source used only by the synthetic self-test."""

    def __init__(self, data):
        self.data = bytes(data)
        self.size = len(self.data)
        self.url = "memory://synthetic-p0037-coadd"
        self.etag = '"synthetic-v1"'
        self.last_modified = "synthetic"
        self.ranges = {}

    def read(self, start, length):
        if start < 0 or length < 0 or start + length > self.size:
            raise ValueError("synthetic range outside object")
        end = start + length
        data = self.data[start:end]
        if len(data) != length:
            raise IOError("short synthetic range")
        self.ranges[(start, end - 1)] = data
        return data

    def provenance(self):
        return {
            "url": self.url,
            "total_bytes": self.size,
            "etag": self.etag,
            "last_modified": self.last_modified,
            "range_count": len(self.ranges),
            "range_bytes": sum(len(value) for value in self.ranges.values()),
            "ranges": [
                {"start": start, "end_inclusive": end, "bytes": len(value),
                 "sha256": hashlib.sha256(value).hexdigest()}
                for (start, end), value in sorted(self.ranges.items())
            ],
        }


class FakeHttpResponse:
    def __init__(self, status_code, headers, body, url="https://example.invalid/mock"):
        self.status_code = status_code
        self.headers = headers
        self.content = body
        self.url = url
        self.closed = False

    @property
    def text(self):
        return self.content.decode("utf-8", errors="replace")

    def close(self):
        self.closed = True


class FakeHttpSession:
    """HTTP transport fixture; never opens a network connection."""

    def __init__(self, data, ignore_range=False):
        self.data = bytes(data)
        self.ignore_range = ignore_range
        self.requests = []

    def get(self, url, headers, timeout, stream):
        self.requests.append({"url": url, "headers": dict(headers), "stream": stream})
        if self.ignore_range:
            return FakeHttpResponse(200, {"Content-Length": str(len(self.data))}, self.data)
        match = re.fullmatch(r"bytes=(\d+)-(\d+)", headers["Range"])
        if not match:
            raise AssertionError("synthetic transport received malformed Range")
        start, end = map(int, match.groups())
        body = self.data[start:end + 1]
        return FakeHttpResponse(206, {
            "Content-Range": f"bytes {start}-{end}/{len(self.data)}",
            "Content-Length": str(len(body)),
            "ETag": '"fixture-v1"',
            "Last-Modified": "Mon, 01 Jan 2024 00:00:00 GMT",
        }, body)


class FakeCatalogSession:
    """Catalog fixture that forces one capacity retry, then succeeds."""

    def __init__(self, capacity_failures=1):
        self.capacity_failures = capacity_failures
        self.query_sizes = []

    def get(self, url, params, headers, timeout):
        sql = params["sql"]
        id_text = sql.rsplit("IN (", 1)[1].split(")", 1)[0]
        targetids = [int(value) for value in id_text.split(",") if value]
        self.query_sizes.append(len(targetids))
        if self.capacity_failures > 0:
            self.capacity_failures -= 1
            return FakeHttpResponse(
                400, {"Content-Type": "text/plain"},
                b'FATAL: sorry, too many clients already', url,
            )
        lines = ["targetid,survey,program,healpix,zcat_primary,zwarn,spectype,z"]
        lines.extend(f"{targetid},main,bright,100,t,0,GALAXY,0.1" for targetid in targetids)
        return FakeHttpResponse(
            200, {"Content-Type": "text/csv"}, "\n".join(lines).encode("utf-8"), url
        )


class HttpRangeSource:
    """HTTP range reader that refuses full-body fallbacks and mixed versions."""

    def __init__(self, url, session=None, timeout=(10, 90)):
        import requests

        self.url = url
        self.session = session or requests.Session()
        self.timeout = timeout
        self.size = None
        self.etag = None
        self.last_modified = None
        self._validator_kind = None
        self.cache = {}
        self.ranges = {}
        self.read(0, FITS_BLOCK)

    def read(self, start, length):
        if start < 0 or length <= 0 or length > MAX_RANGE_BYTES:
            raise ValueError("invalid or oversized HTTP byte range")
        end = start + length - 1
        key = (start, end)
        if key in self.cache:
            return self.cache[key]
        if self.size is not None and end >= self.size:
            raise ValueError("requested byte range exceeds source object")

        headers = {"Range": f"bytes={start}-{end}"}
        if self._validator_kind == "etag" and self.etag:
            headers["If-Range"] = self.etag
        elif self._validator_kind == "last_modified" and self.last_modified:
            headers["If-Range"] = self.last_modified
        response = self.session.get(
            self.url, headers=headers, timeout=self.timeout, stream=True
        )
        try:
            if response.status_code != 206:
                raise IOError(
                    f"range request returned HTTP {response.status_code}; refusing full-file fallback"
                )
            match = re.fullmatch(
                r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", "")
            )
            if not match:
                raise IOError("missing or malformed Content-Range")
            actual_start, actual_end, total = map(int, match.groups())
            if (actual_start, actual_end) != (start, end):
                raise IOError("server returned a different byte range")
            if self.size is not None and total != self.size:
                raise IOError("source size changed during range acquisition")

            response_etag = response.headers.get("ETag")
            response_modified = response.headers.get("Last-Modified")
            if self.size is None:
                self.size = total
                self.etag = response_etag
                self.last_modified = response_modified
                if self.etag:
                    self._validator_kind = "etag"
                elif self.last_modified:
                    self._validator_kind = "last_modified"
            elif self.etag and response_etag and response_etag != self.etag:
                raise IOError("ETag changed during range acquisition")
            elif self.last_modified and response_modified and response_modified != self.last_modified:
                raise IOError("Last-Modified changed during range acquisition")

            data = response.content
            if len(data) != length:
                raise IOError("short HTTP byte-range response")
        finally:
            response.close()

        self.cache[key] = data
        self.ranges[key] = data
        return data

    def provenance(self):
        return {
            "url": self.url,
            "total_bytes": self.size,
            "etag": self.etag,
            "last_modified": self.last_modified,
            "range_count": len(self.ranges),
            "range_bytes": sum(len(value) for value in self.ranges.values()),
            "ranges": [
                {"start": start, "end_inclusive": end, "bytes": len(value),
                 "sha256": hashlib.sha256(value).hexdigest()}
                for (start, end), value in sorted(self.ranges.items())
            ],
        }


def _header_at(source, offset):
    chunks = []
    position = offset
    while len(chunks) * FITS_BLOCK <= 1024 * 1024:
        chunk = source.read(position, FITS_BLOCK)
        if len(chunk) != FITS_BLOCK:
            raise IOError("short FITS header block")
        chunks.append(chunk)
        position += FITS_BLOCK
        found_end = any(
            chunk[index:index + 8].decode("ascii", errors="replace").strip() == "END"
            for block in chunks[-1:]
            for index in range(0, FITS_BLOCK, 80)
        )
        if found_end:
            raw = b"".join(chunks)
            return fits.Header.fromstring(raw.decode("ascii"), sep=""), len(raw)
    raise ValueError("FITS header exceeds one MiB without END card")


def _data_size(header):
    naxis = int(header.get("NAXIS", 0))
    if naxis == 0:
        return 0
    elements = math.prod(int(header.get(f"NAXIS{axis}", 0)) for axis in range(1, naxis + 1))
    bitpix = abs(int(header.get("BITPIX", 8)))
    pcount = int(header.get("PCOUNT", 0))
    gcount = int(header.get("GCOUNT", 1))
    return (bitpix // 8) * (pcount + elements) * gcount


def read_hdu_index(source):
    """Read only FITS headers and return byte offsets for every HDU."""
    if source.size is None:
        source.read(0, FITS_BLOCK)
    result = {}
    offset = 0
    ordinal = 0
    while offset < source.size:
        header, header_size = _header_at(source, offset)
        data_offset = offset + header_size
        size = _data_size(header)
        name = str(header.get("EXTNAME", "PRIMARY")).strip().upper()
        if name in result:
            raise ValueError(f"duplicate FITS HDU name: {name}")
        result[name] = {
            "name": name,
            "ordinal": ordinal,
            "header": header,
            "header_offset": offset,
            "header_size": header_size,
            "data_offset": data_offset,
            "data_size": size,
        }
        next_offset = data_offset + ((size + FITS_BLOCK - 1) // FITS_BLOCK) * FITS_BLOCK
        if next_offset <= offset:
            raise ValueError("invalid FITS HDU size/offset")
        if next_offset > source.size:
            if next_offset - source.size <= FITS_BLOCK:
                break
            raise IOError("FITS HDU extends beyond range source size")
        offset = next_offset
        ordinal += 1
    if "PRIMARY" not in result or "FIBERMAP" not in result:
        raise ValueError("native coadd lacks PRIMARY or FIBERMAP HDU")
    return result


def _column_width(form):
    match = re.fullmatch(r"(\d*)([A-Z])", str(form).strip().upper())
    if not match:
        raise ValueError(f"unsupported FITS TFORM value {form!r}")
    repeat = int(match.group(1) or "1")
    kind = match.group(2)
    widths = {"A": 1, "L": 1, "B": 1, "I": 2, "J": 4, "K": 8,
              "E": 4, "D": 8, "C": 8, "M": 16, "P": 8, "Q": 16}
    if kind == "X":
        return (repeat + 7) // 8
    if kind not in widths:
        raise ValueError(f"unsupported FITS TFORM code {kind!r}")
    return repeat * widths[kind]


def target_row_index(source, hdus, targetid):
    info = hdus["FIBERMAP"]
    header = info["header"]
    row_size = int(header["NAXIS1"])
    row_count = int(header["NAXIS2"])
    if row_size <= 0 or row_count <= 0 or row_size * row_count != info["data_size"]:
        raise ValueError("unexpected FIBERMAP table dimensions")
    column_offset = 0
    target_offset = None
    target_form = None
    for column in range(1, int(header.get("TFIELDS", 0)) + 1):
        name = str(header.get(f"TTYPE{column}", "")).strip().upper()
        form = header.get(f"TFORM{column}")
        if name == "TARGETID":
            target_offset = column_offset
            target_form = str(form).strip().upper()
            break
        column_offset += _column_width(form)
    if target_offset is None or target_form not in ("K", "1K"):
        raise ValueError("FIBERMAP lacks an int64 TARGETID column")
    if column_offset + 8 > row_size:
        raise ValueError("TARGETID field exceeds FIBERMAP row width")
    table = source.read(info["data_offset"], info["data_size"])
    ids = np.ndarray(
        shape=(row_count,), dtype=">i8", buffer=table,
        offset=target_offset, strides=(row_size,),
    ).astype(np.int64)
    indices = np.flatnonzero(ids == int(targetid))
    if len(indices) != 1:
        raise ValueError(f"expected one TARGETID row, found {len(indices)}")
    return int(indices[0]), row_size, row_count


def _dtype_for_bitpix(bitpix):
    mapping = {-64: ">f8", -32: ">f4", 8: ">u1", 16: ">i2", 32: ">i4", 64: ">i8"}
    if int(bitpix) not in mapping:
        raise ValueError(f"unsupported FITS BITPIX {bitpix}")
    return np.dtype(mapping[int(bitpix)])


def image_data(source, info, row=None, unsigned_mask=False):
    header = info["header"]
    axes = int(header.get("NAXIS", 0))
    if axes < 1:
        raise ValueError(f"{info['name']} is not an image HDU")
    count_x = int(header["NAXIS1"])
    dtype = _dtype_for_bitpix(header["BITPIX"])
    bytes_per_pixel = dtype.itemsize
    if row is None:
        if axes != 1:
            raise ValueError(f"{info['name']} expected a one-dimensional image")
        start = info["data_offset"]
        length = count_x * bytes_per_pixel
    else:
        if axes != 2 or row < 0 or row >= int(header["NAXIS2"]):
            raise ValueError(f"{info['name']} has incompatible row dimensions")
        start = info["data_offset"] + row * count_x * bytes_per_pixel
        length = count_x * bytes_per_pixel
    raw = source.read(start, length)
    values = np.frombuffer(raw, dtype=dtype).copy()
    scale = float(header.get("BSCALE", 1.0))
    zero = float(header.get("BZERO", 0.0))
    if unsigned_mask and int(header["BITPIX"]) == 32:
        # FITS unsigned-32 convention: signed storage + BZERO=2**31.
        values = (values.astype(np.int64) * int(scale) + int(zero)).astype(np.uint32)
    elif scale != 1.0 or zero != 0.0:
        values = values.astype(np.float64) * scale + zero
    return values


def choose_camera(source, hdus, z):
    lower = (float(paired.CENTERS[0]) - WINDOW) * (1.0 + z)
    upper = (float(paired.CENTERS[1]) + WINDOW) * (1.0 + z)
    attempted = []
    for camera in CAMERAS:
        name = f"{camera}_WAVELENGTH"
        if name not in hdus:
            attempted.append({"camera": camera, "reason": "missing_wavelength_hdu"})
            continue
        wave_info = hdus[name]
        wave = image_data(source, wave_info)
        if not np.isfinite(wave).all() or len(wave) < 2 or np.any(np.diff(wave) <= 0):
            attempted.append({"camera": camera, "reason": "invalid_wavelength"})
            continue
        attempted.append({
            "camera": camera,
            "wavelength_min_angstrom": float(wave[0]),
            "wavelength_max_angstrom": float(wave[-1]),
            "required_min_angstrom": float(lower),
            "required_max_angstrom": float(upper),
        })
        if wave[0] <= lower and wave[-1] >= upper:
            return camera, wave, attempted
    raise ValueError("camera_edge: no single native camera covers both full line windows")


def native_pixels(source, targetid, z):
    if not np.isfinite(z) or z <= -1:
        raise ValueError("invalid redshift")
    hdus = read_hdu_index(source)
    row, row_size, row_count = target_row_index(source, hdus, targetid)
    camera, wave, camera_checks = choose_camera(source, hdus, z)
    arrays = []
    for kind in ("FLUX", "IVAR", "MASK"):
        name = f"{camera}_{kind}"
        if name not in hdus:
            raise ValueError(f"native coadd missing {name}")
        values = image_data(source, hdus[name], row=row, unsigned_mask=(kind == "MASK"))
        arrays.append(values)
    flux, ivar, mask = arrays
    if not (len(wave) == len(flux) == len(ivar) == len(mask)):
        raise ValueError("native wavelength/flux/ivar/mask length mismatch")
    return {
        "targetid": int(targetid),
        "camera": camera,
        "wavelength": wave,
        "flux": flux,
        "ivar": ivar,
        "mask": mask,
        "row_index": row,
        "row_size_bytes": row_size,
        "row_count": row_count,
        "camera_checks": camera_checks,
    }


def _parse_primary_rows(text, requested_ids):
    reader = csv.DictReader(io.StringIO(text))
    required = {"targetid", "survey", "program", "healpix", "zcat_primary", "zwarn", "spectype", "z"}
    if not reader.fieldnames or not required.issubset({name.strip().lower() for name in reader.fieldnames}):
        raise ValueError("Data Lab returned unexpected CSV schema")
    rows = []
    for raw in reader:
        row = {str(key).strip().lower(): value for key, value in raw.items()}
        try:
            targetid = int(row["targetid"])
            z = float(row["z"])
            healpix = int(row["healpix"])
            zwarn = int(row["zwarn"])
        except (TypeError, ValueError) as error:
            raise ValueError("Data Lab returned invalid DESI metadata values") from error
        if targetid not in requested_ids:
            raise ValueError("Data Lab returned an unrequested TARGETID")
        primary_text = str(row["zcat_primary"]).strip().lower()
        if primary_text not in ("t", "true", "1", "f", "false", "0"):
            raise ValueError("Data Lab returned invalid zcat_primary flag")
        rows.append({
            "targetid": targetid,
            "survey": str(row["survey"]).strip().lower(),
            "program": str(row["program"]).strip().lower(),
            "healpix": healpix,
            "zcat_primary": primary_text in ("t", "true", "1"),
            "zwarn": zwarn,
            "spectype": str(row["spectype"]).strip().upper(),
            "z": z,
        })
    return rows


def fetch_zpix_rows(targetids, session=None, retry_delays=ZPIX_RETRY_DELAYS):
    """Fetch only catalog metadata needed to resolve native coadd URLs.

    Use stable ten-target batches. Retry transient Data Lab connection-capacity
    errors with bounded backoff; do not recursively split those failures,
    because doing so amplifies load on an already busy database. Retain every
    query hash, attempt status and response hash in the returned provenance.
    """
    import requests

    requested = sorted({int(value) for value in targetids})
    if not requested:
        empty_hash = hashlib.sha256(b"").hexdigest()
        return [], {"url": DATA_LAB_QUERY, "targetids": [], "sha256": empty_hash,
                    "query_sql_sha256": empty_hash, "batches": [], "unresolved_targetids": []}
    session = session or requests.Session()
    batches = []
    unresolved = []
    all_rows = []

    def run_batch(batch_ids):
        sql_ids = ",".join(str(value) for value in batch_ids)
        sql = (
            "SELECT targetid, survey, program, healpix, zcat_primary, zwarn, spectype, z "
            "FROM desi_dr1.zpix WHERE targetid IN (" + sql_ids + ")"
        )
        record = {
            "batch_index": len(batches) + 1,
            "targetids": list(batch_ids),
            "query_sql": sql,
            "query_sql_sha256": hashlib.sha256(sql.encode("utf-8")).hexdigest(),
            "attempts": [],
        }
        parsed = None
        for attempt_index in range(len(retry_delays) + 1):
            response = None
            attempt = {"attempt": attempt_index + 1}
            try:
                response = session.get(
                    DATA_LAB_QUERY,
                    params={"sql": sql, "ofmt": "csv", "async": "false"},
                    headers={"X-DL-AuthToken": DATA_LAB_TOKEN, "Accept": "text/csv"},
                    timeout=(10, 90),
                )
                body = response.content
                status = int(response.status_code)
                attempt.update({
                    "url": response.url,
                    "http_status": status,
                    "content_type": response.headers.get("Content-Type"),
                    "response_bytes": len(body),
                    "response_sha256": hashlib.sha256(body).hexdigest(),
                })
                if status == 200:
                    try:
                        parsed = _parse_primary_rows(body.decode("utf-8-sig"), set(batch_ids))
                    except (UnicodeDecodeError, ValueError) as error:
                        attempt["error"] = f"parse_error:{type(error).__name__}:{error}"
                    else:
                        attempt["returned_rows"] = len(parsed)
                else:
                    prefix = " ".join(body[:240].decode("utf-8", errors="replace").split())
                    attempt["error"] = f"http_{status}:{prefix}"
            except requests.RequestException as error:
                attempt["error"] = f"request_error:{type(error).__name__}:{error}"
            finally:
                if response is not None:
                    response.close()
            record["attempts"].append(attempt)
            if parsed is not None:
                record["http_status"] = attempt.get("http_status")
                record["returned_rows"] = len(parsed)
                record["response_sha256"] = attempt.get("response_sha256")
                record["url"] = attempt.get("url")
                batches.append(record)
                all_rows.extend(parsed)
                return

            error_text = str(attempt.get("error", "" )).lower()
            is_capacity_error = (
                "too many clients already" in error_text
                or attempt.get("http_status") in (429, 500, 502, 503, 504)
            )
            if is_capacity_error and attempt_index < len(retry_delays):
                time.sleep(float(retry_delays[attempt_index]))
                continue
            break

        final_attempt = record["attempts"][-1]
        record["http_status"] = final_attempt.get("http_status")
        record["url"] = final_attempt.get("url")
        record["error"] = final_attempt.get("error", "query_failed")
        record["response_sha256"] = final_attempt.get("response_sha256")
        record["response_bytes"] = final_attempt.get("response_bytes", 0)
        batches.append(record)
        unresolved.extend(batch_ids)

    for start in range(0, len(requested), ZPIX_BATCH_SIZE):
        run_batch(requested[start:start + ZPIX_BATCH_SIZE])

    all_rows.sort(key=lambda row: (row["targetid"], row["survey"], row["program"], row["healpix"]))
    query_hashes = "\n".join(record["query_sql_sha256"] for record in batches).encode("ascii")
    response_hashes = "\n".join(
        attempt.get("response_sha256", "")
        for record in batches for attempt in record["attempts"]
    ).encode("ascii")
    return all_rows, {
        "url": DATA_LAB_QUERY,
        "batch_size": ZPIX_BATCH_SIZE,
        "query_sql_sha256": hashlib.sha256(query_hashes).hexdigest(),
        "sha256": hashlib.sha256(response_hashes).hexdigest(),
        "response_bytes": sum(
            attempt.get("response_bytes", 0)
            for record in batches for attempt in record["attempts"]
        ),
        "targetids": requested,
        "batches": batches,
        "unresolved_targetids": sorted(set(unresolved)),
    }


def native_coadd_url(row):
    survey = str(row["survey"]).lower()
    program = str(row["program"]).lower()
    pix = int(row["healpix"])
    if not re.fullmatch(r"[a-z0-9]+", survey) or not re.fullmatch(r"[a-z0-9]+", program) or pix < 0:
        raise ValueError("invalid survey/program/HEALPix path metadata")
    group = pix // 100
    relative = (
        f"spectro/redux/iron/healpix/{survey}/{program}/{group}/{pix}/"
        f"coadd-{survey}-{program}-{pix}.fits"
    )
    return f"{DESI_DR1_ROOT}/{relative}"


def select_native_zpix(targetid, sparcl_source, rows):
    all_rows = [row for row in rows if int(row["targetid"]) == int(targetid)]
    primary = [row for row in all_rows if row["zcat_primary"]]
    if len(primary) != 1:
        raise ValueError(f"native_catalog_primary_ambiguous: found {len(primary)} primary rows")
    row = primary[0]
    if row["zwarn"] != 0:
        raise ValueError("native_catalog_nonzero_zwarn")
    if row["spectype"] != "GALAXY" or sparcl_source.get("spectype") != "GALAXY":
        raise ValueError("native_catalog_spectype_mismatch")
    if int(sparcl_source.get("targetid")) != int(row["targetid"]):
        raise ValueError("native_catalog_targetid_mismatch")
    if sparcl_source.get("redshift") is None or abs(float(row["z"]) - float(sparcl_source["redshift"])) > 1e-4:
        raise ValueError("native_catalog_redshift_mismatch")
    return row


def _candidate_metadata(source):
    keys = ("_dr", "sparcl_id", "specid", "targetid", "ra", "dec", "redshift",
            "redshift_warning", "specprimary", "spectype")
    return {key: source.get(key) for key in keys if key in source}


def _sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def score_native(metadata_path=DEFAULT_METADATA, output_path=DEFAULT_OUTPUT):
    """Post-freeze paired score. Never called by the default/self-test path."""
    metadata_path = Path(metadata_path)
    matches, selection_counts = paired.select_matches(
        json.loads(metadata_path.read_text(encoding="utf-8"))
    )
    targetids = [int(source["targetid"]) for _, source in matches]
    catalog_rows, query_provenance = fetch_zpix_rows(targetids)
    acquisition_failures = Counter()
    instrument_failures = Counter()
    exclusion_records = []
    pairs = []
    pair_records = []
    native_sources = {}

    with ZipFile(paired.SDSS) as archive:
        for sdss_row, sparcl_source in matches:
            targetid = int(sparcl_source["targetid"])
            source_meta = _candidate_metadata(sparcl_source)
            source = None
            zpix = None
            url = None
            try:
                zpix = select_native_zpix(targetid, sparcl_source, catalog_rows)
                url = native_coadd_url(zpix)
                source = HttpRangeSource(url)
                native = native_pixels(source, targetid, float(sdss_row["z"]))
                native_sources[str(targetid)] = {
                    "data_release": "DESI-DR1",
                    "sparcl_source": source_meta,
                    "native_catalog": zpix,
                    "native_url": url,
                    "native_camera": native["camera"],
                    "row_index": native["row_index"],
                    "camera_checks": native["camera_checks"],
                    "range_provenance": source.provenance(),
                }
            except Exception as error:
                reason = str(error).split(":", 1)[0].strip().lower().replace(" ", "_")
                reason = reason or "native_acquisition_error"
                acquisition_failures[reason] += 1
                exclusion = {
                    "sdss": sdss_row["sdss"],
                    "targetid": targetid,
                    "sparcl_id": sparcl_source.get("sparcl_id"),
                    "reason": reason,
                    "sparcl_source": source_meta,
                }
                if zpix is not None:
                    exclusion["native_catalog"] = zpix
                if url is not None:
                    exclusion["native_url"] = url
                if source is not None:
                    exclusion["range_provenance"] = source.provenance()
                exclusion_records.append(exclusion)
                continue

            native_value, native_error = paired.spacing(
                native["wavelength"], native["flux"], native["ivar"],
                native["mask"], float(sdss_row["z"]),
            )
            try:
                with fits.open(io.BytesIO(archive.read(sdss_row["sdss"]))) as hdus:
                    plate = int(hdus[0].header["PLATEID"])
                    pixels = hdus["COADD"].data
                    sdss_value, sdss_error = paired.spacing(
                        10.0 ** pixels["loglam"].astype(float), pixels["flux"],
                        pixels["ivar"], pixels["or_mask"], float(sdss_row["z"]),
                    )
            except Exception:
                plate = None
                sdss_value, sdss_error = None, "spectrum_read_error"
            if native_error:
                instrument_failures[f"desi_native:{native_error}"] += 1
            if sdss_error:
                instrument_failures[f"sdss:{sdss_error}"] += 1
            if native_error or sdss_error:
                exclusion_records.append({
                    "sdss": sdss_row["sdss"],
                    "plate": plate,
                    "targetid": targetid,
                    "sparcl_id": sparcl_source.get("sparcl_id"),
                    "reasons": [reason for reason in (
                        f"desi_native:{native_error}" if native_error else None,
                        f"sdss:{sdss_error}" if sdss_error else None,
                    ) if reason],
                    "native_url": url,
                    "native_camera": native["camera"],
                    "range_provenance": source.provenance(),
                })
                continue

            pairs.append(((sdss_value, native_value), plate))
            pair_records.append({
                "sdss": sdss_row["sdss"],
                "plate": plate,
                "targetid": targetid,
                "sparcl_id": sparcl_source.get("sparcl_id"),
                "specid": sparcl_source.get("specid"),
                "sdss_offset_ppm": float(sdss_value),
                "desi_native_offset_ppm": float(native_value),
                "difference_desi_minus_sdss_ppm": float(native_value - sdss_value),
                "native_url": url,
                "camera": native["camera"],
            })

    report = {
        "protocol": "P-0037",
        "variant": "native-camera-range",
        "metadata_rows": len(json.loads(metadata_path.read_text(encoding="utf-8"))),
        "selection_counts": dict(selection_counts),
        "matched_spectra_retrieved": len(native_sources),
        "native_catalog_rows_returned": len(catalog_rows),
        "native_catalog_query": query_provenance,
        "wavelength_conventions": "DESI DR1 vacuum barycentric native B/R/Z camera; SDSS archived vacuum log wavelength; SDSS catalogue z used for both rest frames",
        "native_integrity_method": "SHA-256 for each requested byte range plus source URL, total length, ETag and Last-Modified; no full coadd file hash",
        "instrument_exclusions_nonexclusive": dict(instrument_failures),
        "native_acquisition_failures": dict(acquisition_failures),
        "exclusion_records": exclusion_records,
        "summary": paired.paired_summary(pairs),
        "pairs": pair_records,
        "source_metadata": native_sources,
        "source_sha256": {
            Path(paired.SDSS).name: _sha256_file(paired.SDSS),
            metadata_path.name: _sha256_file(metadata_path),
            "native_catalog_query_response": query_provenance["sha256"],
        },
    }
    Path(output_path).write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    return report


def synthetic_fits_fixture(z=0.1, crop_b_edge=False):
    """Construct an in-memory two-row coadd-like FITS fixture."""
    rest_low = float(paired.CENTERS[0]) - 20
    rest_high = float(paired.CENTERS[1]) + 20
    wave = np.arange(rest_low * (1 + z), rest_high * (1 + z), 0.55)
    midpoint = float(np.mean(paired.CENTERS))

    def make_flux(grid):
        result = np.zeros((2, len(grid)), dtype=np.float32)
        for row, base in ((0, 1.0), (1, 2.0)):
            result[row] = base + 0.01 * (grid / (1 + z) - midpoint)
            for center, peak in zip(paired.CENTERS, (15.0, 27.0)):
                observed_center = center * (1 + z)
                result[row] += peak * np.exp(
                    -0.5 * ((grid - observed_center) / (1.25 * (1 + z))) ** 2
                )
        return result

    columns = [fits.Column(name="TARGETID", format="K", array=np.array([1001, 2002], dtype=np.int64))]
    fibermap = fits.BinTableHDU.from_columns(columns, name="FIBERMAP")
    hdus = [fits.PrimaryHDU(), fibermap]
    for camera in CAMERAS:
        cam_wave = wave.copy()
        if camera == "B" and crop_b_edge:
            cam_wave = np.linspace(wave[0] + 10, wave[-1] + 10, len(wave), dtype=np.float64)
        elif camera == "Z":
            cam_wave = np.linspace(wave[0] + 20, wave[-1] + 100, len(wave), dtype=np.float64)
        cam_flux = make_flux(cam_wave)
        cam_ivar = np.full_like(cam_flux, 25.0, dtype=np.float32)
        cam_mask = np.zeros(cam_flux.shape, dtype=np.uint32)
        cam_mask[:, ::13] = 1
        hdus.append(fits.ImageHDU(data=cam_wave, name=f"{camera}_WAVELENGTH"))
        hdus.append(fits.ImageHDU(data=cam_flux, name=f"{camera}_FLUX"))
        hdus.append(fits.ImageHDU(data=cam_ivar, name=f"{camera}_IVAR"))
        hdus.append(fits.ImageHDU(data=cam_mask, name=f"{camera}_MASK"))
    stream = io.BytesIO()
    fits.HDUList(hdus).writeto(stream)
    return stream.getvalue(), z


def self_test():
    data, z = synthetic_fits_fixture()
    source = MemoryRangeSource(data)
    native = native_pixels(source, 2002, z)
    value, error = paired.spacing(
        native["wavelength"], native["flux"], native["ivar"], native["mask"], z
    )
    assert error is None and abs(value) < 0.01
    assert native["row_index"] == 1 and native["targetid"] == 2002
    assert native["camera"] == "B"
    assert native["row_count"] == 2
    assert source.provenance()["range_bytes"] < len(data)
    assert all(len(entry["sha256"]) == 64 for entry in source.provenance()["ranges"])

    transport = FakeHttpSession(data)
    http_source = HttpRangeSource("https://example.invalid/synthetic.fits", session=transport)
    assert http_source.read(0, FITS_BLOCK) == data[:FITS_BLOCK]
    assert http_source.read(FITS_BLOCK, FITS_BLOCK) == data[FITS_BLOCK:2 * FITS_BLOCK]
    assert transport.requests[1]["headers"].get("If-Range") == '"fixture-v1"'
    assert http_source.provenance()["range_count"] == 2
    try:
        HttpRangeSource("https://example.invalid/ignore-range.fits",
                        session=FakeHttpSession(data, ignore_range=True))
        raise AssertionError("HTTP range reader accepted a full-body fallback")
    except IOError as error:
        assert "refusing full-file fallback" in str(error)

    fallback_data, fallback_z = synthetic_fits_fixture(crop_b_edge=True)
    fallback = native_pixels(MemoryRangeSource(fallback_data), 2002, fallback_z)
    fallback_value, fallback_error = paired.spacing(
        fallback["wavelength"], fallback["flux"], fallback["ivar"], fallback["mask"], fallback_z
    )
    assert fallback["camera"] == "R" and fallback_error is None and abs(fallback_value) < 0.01

    # A pure wavelength scale changes centers and grid together; q is invariant.
    scaled = native["wavelength"] * 1.0001
    scaled_value, scaled_error = paired.spacing(scaled, native["flux"], native["ivar"], native["mask"], z)
    assert scaled_error is None and abs(scaled_value - value) < 0.02

    catalog_rows = [
        {"targetid": 2002, "survey": "sv3", "program": "dark", "healpix": 25977,
         "zcat_primary": True, "zwarn": 0, "spectype": "GALAXY", "z": 0.1},
        {"targetid": 2002, "survey": "main", "program": "dark", "healpix": 25977,
         "zcat_primary": False, "zwarn": 0, "spectype": "GALAXY", "z": 0.1},
    ]
    sparcl = {"targetid": 2002, "spectype": "GALAXY", "redshift": 0.10005}
    primary = select_native_zpix(2002, sparcl, catalog_rows)
    assert primary["survey"] == "sv3" and native_coadd_url(primary).endswith(
        "/sv3/dark/259/25977/coadd-sv3-dark-25977.fits"
    )
    assert _parse_primary_rows(
        "targetid,survey,program,healpix,zcat_primary,zwarn,spectype,z\n"
        "2002,sv3,dark,25977,t,0,GALAXY,0.1\n", {2002}
    )[0]["zcat_primary"] is True
    catalog_session = FakeCatalogSession(capacity_failures=1)
    catalog_rows, query_provenance = fetch_zpix_rows(
        range(100, 112), session=catalog_session, retry_delays=(0, 0)
    )
    assert len(catalog_rows) == 12 and not query_provenance["unresolved_targetids"]
    assert catalog_session.query_sizes == [10, 10, 2]
    assert len(query_provenance["batches"]) == 2
    assert len(query_provenance["batches"][0]["attempts"]) == 2
    assert all(
        record["query_sql_sha256"] == hashlib.sha256(record["query_sql"].encode()).hexdigest()
        for record in query_provenance["batches"]
    )
    return {"synthetic_checks": 16, "study_flux_opened": False, "study_scoring_run": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--self-test", action="store_true", help="run local synthetic checks (default)")
    mode.add_argument("--score", action="store_true", help="run the post-freeze P-0037 native paired score")
    parser.add_argument("--metadata", type=Path, default=DEFAULT_METADATA,
                        help="P-0037 candidate metadata JSON; default is the frozen session input")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT,
                        help="local JSON destination used only with --score")
    args = parser.parse_args()
    if args.score:
        full_report = score_native(args.metadata, args.output)
        report = {
            "local_report": str(args.output),
            "metadata_rows": full_report["metadata_rows"],
            "selection_counts": full_report["selection_counts"],
            "matched_spectra_retrieved": full_report["matched_spectra_retrieved"],
            "summary": full_report["summary"],
        }
    else:
        report = self_test()
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
