"""Identify eCALIFA hosts from the combined catalogue and retrieve uncorrected lines."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from urllib.parse import quote

from astropy.io import fits
import requests

from catalog import DATA
from transfer_sources import CACHE, CALIFA, fetch


def build(cache, manifest_path):
    combined = cache / "ecalifa-main_table.fits.gz"
    previous = json.loads(manifest_path.read_bytes()) if manifest_path.exists() else {}
    source = fetch(CALIFA, combined, previous.get("combined", {}).get("sha256"))
    with fits.open(combined) as f:
        counts = Counter(str(r).strip().rsplit("-", 1)[0] for r in f[1].data["hiiregid"])
    hosts = sorted(h for h, n in counts.items() if n >= 30)
    dest = cache / "ecalifa"
    dest.mkdir(parents=True, exist_ok=True)

    def download(h):
        if "/" in h or "\\" in h:
            raise ValueError(f"Unexpected catalogue identifier {h}")
        filename = f"HII.{h}.flux_elines.fits"
        u = CALIFA.rsplit("/", 1)[0] + "/new_fitsfiles/" + quote(filename)
        expected = previous.get("hosts", {}).get(h, {})
        try:
            raw = fetch(u, dest / filename, expected.get("sha256"))
            return h, dict(combined_regions=counts[h], **raw)
        except RuntimeError as err:
            if (
                isinstance(err.__cause__, requests.HTTPError)
                and err.__cause__.response.status_code == 404
            ):
                return h, dict(combined_regions=counts[h], url=u, status="HTTP 404")
            raise

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = dict(pool.map(download, hosts))
    out = dict(
        combined=source,
        total_regions=sum(counts.values()),
        total_hosts=len(counts),
        candidate_hosts=len(hosts),
        hosts=results,
    )
    if previous and out != previous:
        raise ValueError("eCALIFA source manifest changed")
    manifest_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(
        len(results),
        "hosts checked,",
        sum("sha256" in row for row in results.values()),
        "downloaded",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=CACHE)
    p.add_argument("--manifest", type=Path, default=DATA / "califa-sources.json")
    args = p.parse_args()
    build(args.cache, args.manifest)
