# Replaying the late-session scores on a fresh checkout

The P-0120–P-0123 manifests pin exact source and aggregate bytes. Git checkout line-ending conversion may change those bytes. The table gives the verified line endings for reconstructing each tracked input from its Git blob in an isolated replay checkout. Preserve the final newline and the full file contents. Verify the SHA-256 in the corresponding manifest before running the score. The source-byte reconstruction was checked against all four late-session manifests. Archived FITS and particle inputs still need to be acquired separately using their original provenance records.

| Files | Pinned line endings |
|---|---|
| `analysis/jades-oxygen-line-support.py`; `results/jades-masked-line-closure.json`; `results/jades-masked-sulfur-closure.json`; `results/jades-masked-line-calibration.json`; `research/camels-butterfly-particle-input-hashes.json`; `results/camels-butterfly-particle-overlap.json` | All CRLF |
| `analysis/jades-paired-oxygen-proxy.py`; `analysis/nebular-oxygen-observation-operator.py`; `analysis/camels-butterfly-particle-overlap.py` | All LF |
| `analysis/jades-shaped-photoionization.py` | LF except the newline after line 248 is CRLF |
| `analysis/jades-masked-line-closure.py` | LF except the newline after line 176 is CRLF |
| `analysis/jades-masked-sulfur-closure.py` | LF except the newline after line 142 is CRLF |
| `analysis/jades-masked-line-calibration.py` | LF except the newline after line 140 is CRLF |

Use the commands and actual durations in [I-0124](../iterations/I-0124.md), [I-0125](../iterations/I-0125.md), [I-0126](../iterations/I-0126.md) and [I-0127](../iterations/I-0127.md). Compare scientific payloads after removing the runtime field where documented. The primary P-0109 aggregate has a separate exact checksum replay in [I-0122](../iterations/I-0122.md).
