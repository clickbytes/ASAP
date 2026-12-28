"""Generate or check the closed Round 2 history from Git, without using the working tree."""
import argparse
from collections import defaultdict
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs/ROUND2-ARCHIVE.md"
START = "467ba245be63b9e2fbbec3bdf17f3f5141064f89"
END = "4786060102486bf6458d2a2517057e502ec103ff"
URL = "https://github.com/clickbytes/ASAP"

# Protocol number, primary program, saved result, type of evidence.
RUNS = [
    (125, "05/pilot.mjs", "05/pilot.json", "Synthetic quadratic recovery"),
    (126, "05/stress.mjs", "05/stress.json", "Synthetic covariance and support"),
    (127, "05/incomplete.mjs", "05/incomplete.json", "Synthetic incomplete stencil"),
    (128, "03/multiplicity.py", "03/multiplicity-result.json", "Existing spectra, size test"),
    (129, "03/residual.py", "03/residual-result.json", "Existing spectra, residuals"),
    (130, "02/plate.py", "02/plate-result.json", "Existing spectra, plates"),
    (131, "02/roles.py", "02/roles-result.json", "Existing spectra, roles"),
    (132, "02/nonlinear.py", "02/nonlinear-result.json", "Existing spectra, restricted fit"),
    (133, "03/predict-role.py", "03/predict-role-result.json", "Internal spatial prediction"),
    (134, "03/predict-plate.py", "03/predict-plate-result.json", "Internal plate exclusion"),
    (135, "inventory.py", "inventory.json", "Synthetic feasibility"),
    (136, "05/paired-drift.py", "05/paired-drift.json", "Synthetic covariance"),
    (137, "05/mask-drift.py", "05/mask-drift.json", "Real coordinates, synthetic drift"),
    (138, "05/mask-interpolation.py", "05/mask-interpolation.json", "Same mask, numerical control"),
    (139, "offgrid.py", "offgrid.json", "Synthetic midpoint rays"),
    (140, "transfer.py", "transfer.json", "Synthetic quarter-point rays"),
]


def git(*args):
    return subprocess.check_output(["git", "-c", "core.commitGraph=false", *args],
                                   cwd=ROOT, encoding="utf-8").splitlines()


def link(commit):
    return f"[{commit[:7]}]({URL}/commit/{commit})"


def generate():
    lines = git("log", "--reverse", "--format=@@%H%x09%s", "--name-only", f"{START}..{END}")
    commits = []
    subjects = {}
    paths = defaultdict(list)
    for line in lines:
        if line.startswith("@@"):
            commit, title = line[2:].split("\t", 1)
            commits.append(commit)
            subjects[commit] = title
        elif line:
            paths[line].append(commit)
    changed = set(git("diff", "--name-only", START, END))
    if len(commits) != 48 or len(changed) != 251 or commits[-1] != END or changed != set(paths):
        raise ValueError("Incomplete or unexpected archive history. Supply the original Git range.")
    out = ["# Round 2 archive · 28 December 2026", "",
           f"The [original session]({URL}/compare/{START}...{END}) contains {len(commits)} commits "
           f"and {len(paths)} changed paths. The base is {link(START)} (excluded). "
           f"The last original record is {link(END)} (included). Later documentation and work are outside the range.",
           "", "[Research decisions](ROUND2.md) · [Earlier archive](SESSION-ARCHIVE.md) · "
           "[Baseline review](../iterations/I-0128.md) · [Reproduction and limitations](ROUND2-REPLAY.md)", "",
           "Generated from repository history with `python -B tools/round2-archive.py`. "
           "Run with `--check` to verify every entry against the full Git history. "
           "Links below identify the archived versions even if a later commit changes a path.", "",
           "## First recorded versions", "",
           "The hashes below mean first appearance in this range. They establish publication order only. "
           "The source version used on a retry may differ. P-0129 reached the outcome before "
           "[serialization failed](../analysis/round2/03/residual-failure.json). "
           "Its [repair](https://github.com/clickbytes/ASAP/commit/2942901) preceded the saved successful result. "
           "P-0135 recorded the method and illustrative cases together after a separate specification.", "",
           "| Plan | Evidence | Protocol | Program | Result |", "|---|---|---|---|---|"]
    for number, program, result, scope in RUNS:
        label = f"P-{number:04d}"
        files = [f"protocols/{label}.md", "analysis/round2/"+program, "analysis/round2/"+result]
        first = [paths[p][0] for p in files]
        order = [commits.index(c) for c in first]
        if not (order[0] < order[1] <= order[2]):
            raise ValueError(f"Check the publication order for {label}")
        versions = [f"[{c[:7]}]({URL}/blob/{c}/{p})" for p,c in zip(files,first,strict=True)]
        out.append(f"| {label} | {scope} | " + " | ".join(versions) + " |")
    out.extend(["", "## All commits", "", "| Order | Commit | Subject |", "|---:|---|---|"])
    for n, c in enumerate(commits, 1):
        out.append(f"| {n} | {link(c)} | {subjects[c]} |")
    out.extend(["", "## All paths at the end of the session", "",
                "Each path links to the frozen file. The last column lists every commit touching it, "
                "including metadata checks, corrections, documentation and later verification.", "",
                "| File | Change history |", "|---|---|"])
    for path in sorted(paths):
        out.append(f"| [{path}]({URL}/blob/{END}/{path}) | " +
                   ", ".join(link(c) for c in paths[path]) + " |")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = generate()
    if args.check:
        if report != OUT.read_text(encoding="utf-8"):
            raise SystemExit("Archived history differs from the generated index")
    else:
        OUT.write_text(report, encoding="utf-8")
    print("Round 2 archive: 16 protocol chains, 48 commits and 251 paths verified.")
