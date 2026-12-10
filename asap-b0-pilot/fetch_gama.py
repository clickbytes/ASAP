"""Fetch only the published GAMA DR4 columns required for the transfer test."""
from pathlib import Path
from urllib.parse import urljoin, urlparse
import re
import hashlib
import requests

from catalog import CACHE

ROOT = Path(__file__).parent
URL = "https://www.gama-survey.org/dr4/query/index.php"


def fetch(target, sql_file="gama.sql"):
    sql = (ROOT / sql_file).read_text(encoding="utf-8")
    page = requests.post(URL, data=dict(query=sql, format="csv", nshow=1, ndownload=1000000, nsov=0),
                         timeout=180)
    page.raise_for_status()
    hit = re.search(r'href=["\'](\.\./tmp/GAMA_[A-Za-z0-9]+\.csv)["\']', page.text, re.I)
    if not hit:
        raise RuntimeError("The GAMA query did not return a CSV result: " + re.sub(r"<[^>]+>"," ",page.text)[-700:])
    download_url = urljoin(URL, hit.group(1))
    if urlparse(download_url).netloc != "www.gama-survey.org":
        raise RuntimeError("Unexpected data host")
    result = requests.get(download_url,timeout=180)
    result.raise_for_status()
    if "CATAID" not in result.text.splitlines()[0].upper():
        raise ValueError(f"Bad CSV header: {result.text[:250]}")
    target.write_bytes(result.content)
    print("GAMA bytes, SHA-256:",len(result.content),hashlib.sha256(result.content).hexdigest())


if __name__=="__main__":
    CACHE.mkdir(exist_ok=True,parents=True)
    fetch(CACHE/"gama.csv")

