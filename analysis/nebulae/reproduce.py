"""Rebuild and compare the I-0010 results in an isolated temporary directory."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

from catalog import DATA
from imaging import extract_radii


def compare(file, reference):
    if file.suffix == ".json":
        if json.loads(file.read_bytes()) != json.loads(reference.read_bytes()):
            raise AssertionError(f"Different JSON values: {reference}")
    elif file.suffix == ".npz":
        with np.load(file) as actual, np.load(reference) as expected:
            if set(actual.files) != set(expected.files):
                raise AssertionError(f"Different array keys: {reference}")
            for name in actual.files:
                np.testing.assert_array_equal(actual[name], expected[name], err_msg=name)


def rebuild(work, native):
    scripts = Path(__file__).resolve().parent
    hold = work / "holdout"
    cal = work / "calibration"
    feedback = work / "feedback"
    hold.mkdir()
    cal.mkdir()
    feedback.mkdir()
    copied = set()

    def stage(relative):
        shutil.copyfile(DATA / relative, work / relative)
        copied.add(relative)

    def run(script, *args):
        subprocess.run(
            [sys.executable, "-B", scripts / script, *args], check=True, stdout=subprocess.DEVNULL
        )

    stage(Path("phangs-dr11.fits.gz"))
    for folder in (Path("."), Path("holdout"), Path("feedback")):
        stage(folder / "transfer-sources.json")
        for name in ("manga-spaxels.npz", "manga-radius.npz", "manga-quality.json"):
            if native is None:
                stage(folder / name)
        if native is not None:
            stage(folder / "legacy-sources.json")
    cache_arg = ("--cache", native) if native else ()
    run("run.py", "--source", work / "phangs-dr11.fits.gz", "--out", work)
    if native is not None:
        stage(Path("califa-sources.json"))
        run("transfer.py", "--branch", "califa", "--source-dir", work, "--out", work, *cache_arg)
    run(
        "transfer.py",
        "--branch",
        "manga",
        "--source-dir",
        work,
        "--out",
        work,
        *(("--extract",) if native else ()),
        *cache_arg,
    )
    run(
        "imaging.py",
        "--source-dir",
        work,
        "--out",
        work,
        *(("--extract-radii",) if native else ()),
        *cache_arg,
    )
    run(
        "holdout.py",
        "--source-dir",
        hold,
        "--out",
        hold,
        "--model",
        work / "imaging.json",
        *(("--extract",) if native else ()),
        *cache_arg,
    )
    for source, output in ((hold, hold), (work, cal)):
        if native is None:
            stage(output.relative_to(work) / "legacy-fields.json")
        run(
            "legacy_imaging.py",
            "--source-dir",
            source if native else output,
            "--out",
            output,
            *(("--extract",) if native else ()),
            *cache_arg,
        )
    for script in ("apertures", "diagnostics", "robustness"):
        run(script + ".py", "--source-dir", work, "--out", work)
    run("feedback.py", "fit", "--source-dir", work, "--model", work / "feedback-fit.json")
    run(
        "transfer.py",
        "--branch",
        "manga",
        "--source-dir",
        feedback,
        "--out",
        feedback,
        *(("--extract",) if native else ()),
        *cache_arg,
    )
    if native:
        extract_radii(native, feedback, feedback / "manga-radius.npz")
    else:
        stage(Path("feedback/legacy-fields.json"))
    run(
        "legacy_imaging.py",
        "--source-dir",
        feedback,
        "--out",
        feedback,
        *(("--extract",) if native else ()),
        *cache_arg,
    )
    run(
        "feedback.py",
        "test",
        "--source-dir",
        work,
        "--folder",
        feedback,
        "--model",
        work / "feedback-fit.json",
    )
    count = 0
    for file in sorted(work.rglob("*")):
        relative = file.relative_to(work)
        if relative not in copied and file.suffix in (".json", ".npz"):
            compare(file, DATA / relative)
            count += 1
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--native-cache",
        type=Path,
        help="Also re-extract from the verified original MaNGA, eCALIFA and DR9 FITS.",
    )
    args = parser.parse_args()
    start = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="asap-nebula-replay-") as temp:
        n = rebuild(Path(temp), args.native_cache)
    print(f"Matched {n} regenerated JSON/NPZ products in {time.perf_counter() - start:.1f} s.")
