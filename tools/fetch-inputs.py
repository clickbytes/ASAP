#!/usr/bin/env python3
"""Fetch ASAP research inputs listed in research/inputs-manifest.json.

Every file is checked against the manifest SHA-256 before it gets its final name.
An existing file that does not match is reported and left untouched.

  python -B tools/fetch-inputs.py TARGET [--group NAME ...] [--dry-run]

Files without an automatic route are listed with their manual instructions.
Exit code: 0 if every selected automatic file is present and verified, else 1.
"""
import argparse
import collections
import hashlib
import http.client
import json
import os
import sys
import time
import urllib.error
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

USER_AGENT = "input-fetcher/1.0"
ROOT = Path(__file__).resolve().parents[1]
AUTOMATIC = ("http", "repository", "zip-member")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def inside(base, relative):
    path = (base / relative).resolve()
    if base.resolve() not in path.parents:
        raise ValueError("path leaves the target directory: " + relative)
    return path


def download(url, part, size, byte_range=None):
    """Download into part, resuming with a Range request when possible."""
    if not url.lower().startswith(("https://", "http://")):
        raise ValueError("unsupported URL scheme: " + url)
    for attempt in range(3):
        have = part.stat().st_size if part.exists() else 0
        if have == size:
            return
        if have > size:
            part.unlink()
            have = 0
        headers = {"User-Agent": USER_AGENT, "Accept-Encoding": "identity"}
        if byte_range:
            have = 0
            headers["Range"] = "bytes=%d-%d" % tuple(byte_range)
        elif have:
            headers["Range"] = "bytes=%d-" % have
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=60) as response:
                if byte_range and response.status != 206:
                    raise OSError("server ignored the byte range")
                resumed = bool(have) and response.status == 206 and str(
                    response.headers.get("Content-Range", "")).startswith("bytes %d-" % have)
                total = have if resumed else 0
                with open(part, "ab" if resumed else "wb") as stream:
                    for block in iter(lambda: response.read(1 << 20), b""):
                        total += len(block)
                        if total > size:
                            stream.close()
                            part.unlink()  # not the recorded file: never resume from it
                            raise ValueError("server sent more bytes than the manifest records")
                        stream.write(block)
            if total == size or attempt == 2:
                return
        except urllib.error.HTTPError as error:
            if error.code == 416 and part.exists():
                part.unlink()  # stale partial file: start again
            if error.code in (401, 403, 404, 410) or attempt == 2:
                raise
        except (OSError, http.client.HTTPException):
            if attempt == 2:
                raise
        time.sleep(2 ** attempt)


def obtain(entry, target):
    how = entry["retrieval"]
    final = inside(target, entry["path"])
    if final.exists():
        if final.stat().st_size == entry["bytes"] and sha256(final) == entry["sha256"]:
            return "present"
        return "MISMATCH-EXISTING (left untouched)"
    final.parent.mkdir(parents=True, exist_ok=True)
    part = final.with_name(final.name + ".part")
    if how["method"] == "http":
        download(how["url"], part, entry["bytes"], how.get("range"))
    elif how["method"] == "repository":
        raw = inside(ROOT, how["repo_path"]).read_bytes()
        lf = raw.replace(b"\r\n", b"\n")
        for data in (raw, lf, lf.replace(b"\n", b"\r\n")):
            if hashlib.sha256(data).hexdigest() == entry["sha256"]:
                break
        part.write_bytes(data)
    else:
        archive = inside(target, how["archive"])
        if not archive.exists():
            return "SKIPPED (fetch %s first)" % how["archive"]
        with zipfile.ZipFile(archive) as bundle:
            part.write_bytes(bundle.read(how["member"]))
    if part.stat().st_size != entry["bytes"] or sha256(part) != entry["sha256"]:
        if part.stat().st_size < entry["bytes"]:
            return "INCOMPLETE (run again to resume)"
        os.replace(part, final.with_name(final.name + ".unverified"))
        return "SHA256-MISMATCH (kept as .unverified)"
    if final.exists():
        return "MISMATCH-EXISTING (left untouched)"
    os.rename(part, final)
    return "fetched"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("target", nargs="?", help="directory to fill")
    ap.add_argument("--manifest", default=str(ROOT / "research" / "inputs-manifest.json"))
    ap.add_argument("--group", action="append", help="limit to a group; repeatable")
    ap.add_argument("--list-groups", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="show the plan; no network, no writes")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    with open(args.manifest, encoding="utf-8") as stream:
        files = json.load(stream)["files"]
    groups = collections.defaultdict(list)
    for entry in files:
        groups[entry["group"]].append(entry)
    if args.list_groups:
        for name, members in sorted(groups.items()):
            auto = sum(e["retrieval"]["method"] in AUTOMATIC for e in members)
            print("%-18s files=%-5d automatic=%-5d bytes=%d" % (name, len(members), auto,
                                                             sum(e["bytes"] for e in members)))
        return 0
    if not args.target:
        ap.error("TARGET is required")
    unknown = set(args.group or []) - set(groups)
    if unknown:
        ap.error("unknown group: " + ", ".join(sorted(unknown)))
    selected = [e for e in files if not args.group or e["group"] in args.group]
    automatic = [e for e in selected if e["retrieval"]["method"] in AUTOMATIC
                 and e["retrieval"].get("check") != "query-not-byte-stable"]
    # zip members need their archive, so they run last
    automatic.sort(key=lambda e: (e["retrieval"]["method"] == "zip-member", e["path"]))
    manual = [e for e in selected if e not in automatic]
    target = Path(args.target)
    for entry in manual:
        how = entry["retrieval"]
        if how["method"] != "pip":
            print("NOT-AUTOMATIC %s [%s] %s" % (entry["path"], how["method"], how.get("note", "")))
    if any(e["retrieval"]["method"] == "pip" for e in manual):
        print("NOT-AUTOMATIC python-deps: install with pip (see docs/DATA-INPUTS.md)")
    if args.dry_run:
        for entry in automatic:
            how = entry["retrieval"]
            print("PLAN %s %d %s" % (entry["path"], entry["bytes"],
                                     how.get("url") or how.get("repo_path") or how.get("archive")))
        print("dry run: automatic=%d bytes=%d not-automatic=%d" % (
            len(automatic), sum(e["bytes"] for e in automatic), len(manual)))
        return 0
    target.mkdir(parents=True, exist_ok=True)

    def run(entry):
        try:
            state = obtain(entry, target)
        except Exception as error:  # report and continue with the other files
            state = "FAILED %s: %s" % (type(error).__name__, error)
        print("%s %s" % (state, entry["path"]), flush=True)
        return state

    plain = [e for e in automatic if e["retrieval"]["method"] != "zip-member"]
    with ThreadPoolExecutor(max(1, min(args.workers, 4))) as pool:
        states = list(pool.map(run, plain))
    states += [run(e) for e in automatic if e["retrieval"]["method"] == "zip-member"]
    good = sum(s in ("present", "fetched") for s in states)
    print("verified=%d failed=%d not-automatic=%d" % (good, len(states) - good, len(manual)))
    return 0 if good == len(states) else 1


if __name__ == "__main__":
    sys.exit(main())
