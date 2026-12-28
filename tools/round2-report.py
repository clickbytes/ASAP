"""Bundle the English report or verify its evidence links, figures and mask table."""
import argparse
import base64
from html.parser import HTMLParser
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "docs" / "round2" / "report.html"


class Evidence(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []
        self.images = []
        self.row = None
        self.table = []
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if "id" in values:
            assert values["id"] not in self.ids
            self.ids.add(values["id"])
        if tag == "a":
            self.links.append(values["href"])
        elif tag == "img":
            assert values["alt"]
            self.images.append(values["src"])
        elif tag == "tr":
            self.row = []

    def handle_data(self, data):
        if self.row is not None and data.strip():
            self.row.append(data.strip())

    def handle_endtag(self, tag):
        if tag == "tr":
            self.table.append(self.row)
            self.row = None


def bundle(revision):
    html = REPORT.read_text(encoding="utf-8")
    assert '<html lang="en">' in html
    evidence = Evidence()
    evidence.feed(html)
    evidence.close()
    assert len(evidence.table) == 7
    cases = json.loads((ROOT / "results/monopole-mask.json").read_text(encoding="utf-8"))["cases"]
    columns = ["pure_background", "template", "naive_restoration", "adjusted_template"]
    expected = {c["axis"].replace("-", "−"): [f"{c[key]:.3f}" for key in columns]
                for c in cases if c["offset"] == 0.5}
    assert len(expected) == 6
    for axis, *numbers in evidence.table[1:]:
        assert numbers == expected.pop(axis), (axis, numbers)
    for href in set(evidence.links):
        if href.startswith("#"):
            assert href[1:] in evidence.ids
        else:
            target = (REPORT.parent / href).resolve()
            assert target.is_file(), href
            path = target.relative_to(ROOT).as_posix()
            remote = f"https://github.com/clickbytes/ASAP/blob/{revision}/{path}"
            html = html.replace(f'href="{href}"', f'href="{remote}"')
    assert set(evidence.images) == {"oxygen.svg", "redshift-grid.svg"}
    for src in evidence.images:
        svg = (REPORT.parent / src).read_text(encoding="utf-8")
        data = base64.b64encode(svg.encode("utf-8")).decode("ascii")
        html = html.replace(f'src="{src}"', f'src="data:image/svg+xml;base64,{data}"')
    print(f"Verified 24 table values, {len(evidence.links)} links and two SVG figures.")
    return html


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Optional external HTML file")
    parser.add_argument("--revision", default="main", help="main or a full commit for GitHub evidence links")
    args = parser.parse_args()
    if not re.fullmatch("main|[0-9a-f]{40}", args.revision):
        parser.error("Use main or a full lowercase commit hash.")
    page = bundle(args.revision)
    if args.out:
        if args.out.resolve().is_relative_to(ROOT) or args.out.suffix.lower() != ".html":
            parser.error("Choose an HTML file outside the source checkout.")
        args.out.write_text(page, encoding="utf-8", newline="\n")
        print(args.out)
