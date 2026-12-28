#!/usr/bin/env python3
"""Read-only check of an inputs directory against research/inputs-manifest.json.

  python -B tools/verify-inputs.py DIRECTORY [--group NAME ...] [--all]

python-deps (pip-installed, not byte-reproducible) is skipped unless --all.
Exit code: 0 if every selected file is present and identical, else 1.
"""
import argparse
import hashlib
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("directory")
    ap.add_argument("--manifest", default=str(ROOT / "research" / "inputs-manifest.json"))
    ap.add_argument("--group", action="append", help="limit to a group; repeatable")
    ap.add_argument("--all", action="store_true", help="include python-deps")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    if not os.path.isdir(args.directory):
        print("not a directory:", args.directory)
        return 1
    with open(args.manifest, encoding="utf-8") as stream:
        files = json.load(stream)["files"]
    unknown = set(args.group or []) - {e["group"] for e in files}
    if unknown:
        ap.error("unknown group: " + ", ".join(sorted(unknown)))
    selected = [e for e in files
                if (not args.group or e["group"] in args.group)
                and (args.all or args.group or e["group"] != "python-deps")]

    def check(entry):
        path = os.path.join(args.directory, *entry["path"].split("/"))
        try:
            if not os.path.isfile(path):
                return "MISSING", entry["path"]
            if os.path.getsize(path) != entry["bytes"] or digest(path) != entry["sha256"]:
                return "CHANGED", entry["path"]
        except OSError as error:
            return "CHANGED", "%s (%s)" % (entry["path"], error)
        return "OK", entry["path"]

    with ThreadPoolExecutor(max(1, args.workers)) as pool:
        results = list(pool.map(check, selected))
    counts = {"OK": 0, "MISSING": 0, "CHANGED": 0}
    for state, path in results:
        counts[state] += 1
        if state != "OK":
            print(state, path)
    print("checked=%d ok=%d missing=%d changed=%d" % (
        len(results), counts["OK"], counts["MISSING"], counts["CHANGED"]))
    return 0 if counts["OK"] == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
