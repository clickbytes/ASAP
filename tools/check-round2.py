"""Offline control runs for the two-hour programme. Never opens held-out fluxes."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

root = Path(__file__).resolve().parents[1]


def check(file, *args):
    start = time.monotonic()
    runner = ["node"] if file.endswith(".mjs") else [sys.executable, "-B"]
    run = subprocess.run([*runner, "analysis/round2/" + file, *args],
                         cwd=root, stdout=subprocess.PIPE, check=True)
    result = json.loads(run.stdout)
    print(f"{file} passed in {time.monotonic() - start:.3f} s")
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions for the checks")
    check("03/audit.py", "--check-saved")
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "design.json"
        path.write_text(json.dumps(check("05/design-controls.mjs")), encoding="utf-8")
        check("05/check-design.py", path)
    check("06/ceers_metadata.py")
