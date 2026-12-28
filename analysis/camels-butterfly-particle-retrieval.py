"""Retrieve only CAMELS BE dark matter IDs by bounded HDF5 HTTP reads."""
import argparse
from collections import OrderedDict
import hashlib
from io import RawIOBase
import json
from pathlib import Path
from time import perf_counter

import h5py
import numpy as np
import requests

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / ".git/asap-session-inputs"
SNAPSHOT = (
    "https://users.flatironinstitute.org/~camels/Sims/IllustrisTNG/"
    "L25n256/BE/BE_{realization}/snapshot_072.hdf5"
)
BLOCK = 1 << 20
BUDGET = 200_000_000


class HTTPRangeFile(RawIOBase):
    def __init__(self, url, session, limit=BUDGET):
        self.session = session
        self.url = url
        remote = session.head(url, timeout=30, allow_redirects=True)
        remote.raise_for_status()
        self.length = int(remote.headers["Content-Length"])
        if self.length <= 0 or remote.headers.get("Accept-Ranges") != "bytes":
            raise ValueError("remote snapshot length or range capability is invalid")
        self.etag = remote.headers.get("ETag")
        self.modified = remote.headers.get("Last-Modified")
        self.limit = limit
        self.position = 0
        self.transferred = 0
        self.requests = 0
        self.cache = OrderedDict()

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        starts = {0: 0, 1: self.position, 2: self.length}
        self.position = starts[whence] + offset
        if self.position < 0:
            raise OSError("negative range position")
        return self.position

    def fetch(self, start, stop):
        size = stop - start
        if size <= 0 or self.transferred + size > self.limit:
            raise OSError("snapshot range budget exhausted or invalid")
        headers = {"Range": f"bytes={start}-{stop - 1}", "Accept-Encoding": "identity"}
        if self.etag and not self.etag.startswith("W/"):
            headers["If-Match"] = self.etag
        with self.session.get(self.url, headers=headers, stream=True, timeout=(15, 60)) as response:
            expected = f"bytes {start}-{stop - 1}/{self.length}"
            if response.status_code != 206 or response.headers.get("Content-Range") != expected:
                raise OSError(f"unexpected byte response HTTP {response.status_code}")
            received_etag = response.headers.get("ETag")
            if self.etag and received_etag and received_etag != self.etag:
                raise OSError("snapshot ETag changed within range retrieval")
            body = response.raw.read(size + 1)
        if len(body) != size:
            raise OSError("snapshot range response has unexpected byte count")
        self.transferred += size
        self.requests += 1
        return body

    def readinto(self, destination):
        end = min(self.length, self.position + len(destination))
        start = self.position
        if end <= start:
            return 0
        view = memoryview(destination).cast("B")
        if end - start >= BLOCK:
            position = start
            while position < end:
                stop = min(end, position + 8 * BLOCK)
                view[position - start:stop - start] = self.fetch(position, stop)
                position = stop
        else:
            position = start
            while position < end:
                base = position // BLOCK * BLOCK
                if base not in self.cache:
                    self.cache[base] = self.fetch(base, min(base + BLOCK, self.length))
                    if len(self.cache) > 8:
                        self.cache.popitem(last=False)
                else:
                    self.cache.move_to_end(base)
                block = self.cache[base]
                stop = min(end, base + len(block))
                view[position - start:stop - start] = block[position - base:stop - base]
                position = stop
        self.position = end
        return end - start


def verify_header(source):
    header = source["Header"].attrs
    if int(header["NumFilesPerSnapshot"]) != 1 or float(header["BoxSize"]) != 25000:
        raise ValueError("expected native single-volume snapshot with 25000 ckpc/h box")
    if abs(float(header["Time"]) - .6505079852691187) > 1e-10:
        raise ValueError("native snapshot 072 scale factor mismatch")
    dataset = source["PartType1/ParticleIDs"]
    if dataset.ndim != 1 or len(dataset) != int(header["NumPart_ThisFile"][1]):
        raise ValueError("PartType1 ID count differs from its header")
    if dataset.dtype.kind not in ("u", "i") or not 1 <= dataset.dtype.itemsize <= 8:
        raise ValueError("expected exact integer dark matter identifiers")
    return dataset


def run(realization, metadata_only):
    start = perf_counter()
    url = SNAPSHOT.format(realization=realization)
    with requests.Session() as session, HTTPRangeFile(url, session) as remote:
        with h5py.File(remote, "r") as source:
            ids = verify_header(source)
            report = {"url": url, "content_length": remote.length, "etag": remote.etag,
                      "last_modified": remote.modified, "dataset": ids.name, "id_dtype": str(ids.dtype),
                      "id_count": len(ids), "hdf5_storage": {"file_offset": ids.id.get_offset(),
                                                             "chunks": ids.chunks, "compression": ids.compression}}
            if not metadata_only:
                data = ids[:]
                if data.dtype.kind == "i" and np.any(data < 0):
                    raise ValueError("negative dark matter identifiers")
                path = DATA / f"camels-tng-be{realization}-dm-072.npy"
                np.save(path, data.astype(np.uint64, copy=False), allow_pickle=False)
                with path.open("rb") as stream:
                    report["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                report["file"] = path.name
            report.update(transferred_bytes=remote.transferred, range_requests=remote.requests,
                          runtime_seconds=perf_counter() - start)
    if not metadata_only:
        metadata = DATA / f"camels-tng-be{realization}-dm-072-transport.json"
        metadata.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("realization", type=int, choices=range(6))
    parser.add_argument("--metadata-only", action="store_true")
    args = parser.parse_args()
    run(args.realization, args.metadata_only)
