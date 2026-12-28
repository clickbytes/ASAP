"""Plot the P-0141 stored errors. No integrations or survey data."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs/round2/redshift-grid.svg"
INK, GREEN, RUST, DIM = "#18364a", "#007868", "#ad4e23", "#4b6475"


def chart():
    cases = json.loads((ROOT / "results/redshift-grid.json").read_text())["comparison"]["cases"]
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1030" height="676" viewBox="0 0 1030 676" role="img" aria-labelledby="heading detail">',
             '<title id="heading">Redshift drift interpolation errors</title>',
             '<desc id="detail">The analytic reference lowers raw RMS by about 95 percent. Within each grid, directional errors do not change.</desc>',
             '<rect width="1030" height="676" rx="14" fill="#ffffff"/>',
             '<g font-family="system-ui, sans-serif" font-size="16">']

    def label(x, y, title, size=16, color=INK, bold=False, anchor="start"):
        weight = "700" if bold else "400"
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{weight}">{title}</text>')

    label(30, 34, "P-0141   /   SYNTHETIC LIGHT CONES", 14, GREEN, True)
    label(30, 72, "The reference removes a common interpolation error", 28, bold=True)
    label(30, 102, "Velocity RMS in cm/s per decade  ·  32 test sources  ·  The two panels have different scales.", 17, DIM)
    for x, name, color in [(32, "Direct interpolation", RUST), (293, "With analytic reference", GREEN)]:
        parts.append(f'<rect x="{x}" y="128" width="22" height="10" rx="2" fill="{color}"/>')
        label(x+31, 139, name)
    label(30, 189, "Scale", 15, DIM)
    label(114, 189, "z", 15, DIM)
    for x, title, top in [(208, "Raw error", "0.05"), (635, "After removing angle means", "0.002")]:
        label(x, 189, title, 17, INK, True)
        label(x, 213, "0", 13, DIM)
        label(x+260, 213, top, 13, DIM, anchor="end")
        for pos in (x,x+130,x+260):
            parts.append(f'<path d="M{pos} 221V552" stroke="#d7e3e7" stroke-width="1"/>')
    for index, c in enumerate(cases):
        y = 252 + 85*index
        label(30, y+5, f"{c['scale']:.2f}", bold=True)
        label(114, y+5, f"{c['z']:.2f}")
        for x, key, upper, prec in [(208, "raw", .05, 5), (635, "centered", .002, 6)]:
            for dy, method, color in [(-12, "coarse", RUST), (12, "coarse_reference", GREEN)]:
                value = c[method][key]["rms"]
                assert 0 < value <= upper
                width = round(260*value/upper, 3)
                parts.append(f'<rect x="{x}" y="{y+dy-6}" width="{width}" height="12" rx="2" fill="{color}"/>')
                label(x+273, y+dy+5, f"{value:.{prec}f}", 15, color, True)
        if index < len(cases)-1:
            parts.append(f'<path d="M30 {y+42}H994" stroke="#e1e9ed"/>')
    parts.append('<rect x="24" y="569" width="982" height="85" rx="10" fill="#eaf4f2"/>')
    label(40, 598, "Same coarse grid in both methods. A shift common to all angles cancels after centering.", 16, INK, True)
    label(40, 628, "Scale sets the radial curvature profile. Each row combines two offsets and four angles at one redshift.", 16, DIM)
    parts.append("</g></svg>")
    return "\n".join(parts)+"\n"


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args=parser.parse_args()
    svg=chart()
    if args.check:
        if svg != OUT.read_text(encoding="utf-8"):
            raise SystemExit("redshift-grid.svg differs from the saved numerical results")
        print("P-0141 figure verified")
    else:
        OUT.write_text(svg, encoding="utf-8")
