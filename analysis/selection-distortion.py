"""Reproduce the I-0009 far-minus-near selection contrast and paired intervals."""
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import t


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "results/sdss-sky/sdss-replay.zip"
LABELS = ["catalogue", "shared_classes", "standardized", "restriction", "weighting", "total"]


def contrasts(count, total, weights):
    """Axes are shell (near, far) and class (outside support, then shared classes)."""
    inside = count[:, 1:]
    if np.any(inside <= 0):
        raise ValueError("A reference class is empty in a comparison shell.")
    catalogue = total.sum(axis=1) / count.sum(axis=1)
    shared = total[:, 1:].sum(axis=1) / inside.sum(axis=1)
    standardized = (total[:, 1:] / inside) @ weights
    raw, common, fixed = (values[1] - values[0] for values in (catalogue, shared, standardized))
    return np.array([raw, common, fixed, raw - common, common - fixed, raw - fixed])


def calculate():
    with ZipFile(ARCHIVE) as archive:
        rows = pd.read_csv(archive.open("galaktyki.csv.gz"), compression="gzip",
                           usecols=["shell", "cell", "oxygen", "lgm_tot_p50", "d4000"])
        registry = pd.read_csv(archive.open("wspolne-populacje.csv"))
        published = json.load(archive.open("wyniki.json"))

    # The reference class proportions are pooled over all four original shells.
    sizes = registry.groupby(["mass_bin", "d_bin"]).n.sum()
    weights = (sizes / sizes.sum()).to_numpy()
    ends = rows.loc[rows.shell.isin([1, 4])]
    codes = pd.MultiIndex.from_arrays([np.floor(4 * ends.lgm_tot_p50).astype(int),
                                       np.floor(10 * ends.d4000).astype(int)])
    group = sizes.index.get_indexer(codes) + 1
    sky, cell = np.unique(ends.cell, return_inverse=True)
    shape = (len(sky), 2, len(weights) + 1)
    index = np.ravel_multi_index((cell, (ends.shell == 4).astype(int), group), shape)
    count = np.bincount(index, minlength=np.prod(shape)).reshape(shape)
    total = np.bincount(index, weights=ends.oxygen, minlength=np.prod(shape)).reshape(shape)
    all_count, all_total = count.sum(axis=0), total.sum(axis=0)

    estimate = contrasts(all_count, all_total, weights)
    leaves = np.array([contrasts(all_count - c, all_total - y, weights)
                       for c, y in zip(count, total)])
    assert np.allclose(leaves[:, 3] + leaves[:, 4], leaves[:, 5], atol=1e-12, rtol=0)
    assert np.isclose(estimate[2], published["standardized"]["last_minus_first"]["estimate"],
                      atol=1e-10, rtol=0)
    # All comparisons omit the same sky cell together, retaining their covariance.
    errors = np.sqrt((len(sky) - 1) * np.mean((leaves - leaves.mean(axis=0))**2, axis=0))
    half_width = t.ppf(.975, len(sky) - 1) * errors
    return {
        "unit": "dex", "sign": "far minus near; total = catalogue minus standardized",
        "interval": "95% spatial delete-one-cell jackknife, fixed support and pooled weights",
        "occupied_endpoint_cells": len(sky), "reference_classes": len(weights),
        "catalogue_n_near_far": all_count.sum(axis=1).tolist(),
        "shared_classes_n_near_far": all_count[:, 1:].sum(axis=1).tolist(),
        "estimates": {name: {"estimate": val, "ci95": [val - half, val + half]}
                      for name, val, half in zip(LABELS, estimate, half_width)},
    }


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, allow_nan=False))
