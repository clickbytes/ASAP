"""Fit two tabular acquisition policies and replay them on the original B0 test plates."""

import argparse
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "asap-b0-pilot"))
from analysis import actions, paired, rule_scores, select  # noqa: E402
from catalog import CACHE  # noqa: E402

STATE_NAMES = ["redshift", "g_minus_r", "r_mag", "r50_arcsec"]
STATE_COLUMNS = [0, 2, 1, 6]
BINS = 4
PRIOR_COUNT = 32


def gain_table(cell, gains, parent):
    """Regularize a sparse cell toward its parent using 32 equivalent observations."""
    shape = parent.shape[:-1]
    flat = np.ravel_multi_index(tuple(cell.T), shape)
    count = np.bincount(flat, minlength=np.prod(shape)).reshape(shape)
    totals = np.stack(
        [
            np.bincount(flat, weights=column, minlength=count.size).reshape(shape)
            for column in gains.T
        ],
        axis=-1,
    )
    table = (totals + PRIOR_COUNT * parent) / (count[..., None] + PRIOR_COUNT)
    return count, table


def acquire(table, cells, budget):
    gains = table[tuple(cells.T)]
    # Most scores within a cell are tied. Break ties independently of object ID and sky position.
    order = np.random.default_rng(411).permutation(len(gains))
    result = np.empty(len(order), dtype=int)
    result[order] = actions(gains[order].max(axis=1), 1 + gains[order].argmax(axis=1), budget)
    return result


def population_cube():
    with ZipFile(ROOT / "results/sdss-sky/sdss-replay.zip") as archive:
        galaxies = pd.read_csv(
            archive.open("galaktyki.csv.gz"),
            compression="gzip",
            usecols=["oid", "shell", "lgm_tot_p50", "d4000", "oxygen"],
        )
        registry = pd.read_csv(archive.open("wspolne-populacje.csv"))
    galaxies["mass_bin"] = np.floor(4 * galaxies.lgm_tot_p50).astype(int)
    galaxies["d_bin"] = np.floor(10 * galaxies.d4000).astype(int)
    mass = np.arange(galaxies.mass_bin.min(), galaxies.mass_bin.max() + 1)
    d4000 = np.arange(galaxies.d_bin.min(), galaxies.d_bin.max() + 1)
    shape = (4, len(mass), len(d4000))
    flat = np.ravel_multi_index(
        (galaxies.shell - 1, galaxies.mass_bin - mass[0], galaxies.d_bin - d4000[0]), shape
    )
    n = np.bincount(flat, minlength=np.prod(shape)).reshape(shape)
    total = np.bincount(flat, weights=galaxies.oxygen, minlength=n.size).reshape(shape)
    mean = np.divide(total, n, out=np.full(shape, np.nan), where=n > 0)
    arrays = dict(
        population_count=n,
        population_mean_oxygen=mean,
        mass_lower=mass / 4,
        d4000_lower=d4000 / 10,
        redshift_edges=np.array([0.02, 0.06, 0.10, 0.14, 0.22]),
    )
    sizes = registry.groupby(["mass_bin", "d_bin"]).n.sum()
    return arrays, galaxies, sizes / sizes.sum()


def measure_distortion(frame, column, weights):
    """Catalogue minus standardized far-minus-near contrast on exactly the same plates."""
    ends = frame.loc[frame.shell.isin([1, 4])]
    raw = ends.groupby("shell")[column].mean()
    cells = ends.groupby(["mass_bin", "d_bin", "shell"])[column].mean().unstack()
    cells = cells.reindex(weights.index)
    if cells[[1, 4]].isna().any().any():
        raise ValueError("A reference class is absent on test plates.")
    return float((raw[4] - raw[1]) - weights.dot(cells[4] - cells[1]))


def plot_population(arrays, destination):
    """Show the four redshift slices on the same mass, D4000 and count scales."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import LogNorm
    from matplotlib.figure import Figure

    counts = arrays["population_count"]
    mass = arrays["mass_lower"]
    d4000 = arrays["d4000_lower"]
    redshift = arrays["redshift_edges"]
    figure = Figure(figsize=(9.2, 6.6), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(2, 2, sharex=True, sharey=True)
    for i, ax in enumerate(axes.flat):
        data = np.ma.masked_equal(counts[i].T, 0)
        mesh = ax.pcolormesh(
            np.append(mass, mass[-1] + 0.25),
            np.append(d4000, d4000[-1] + 0.1),
            data,
            cmap="viridis",
            norm=LogNorm(vmin=1, vmax=counts.max()),
        )
        ax.set_title(
            f"z = {redshift[i]:.2f}–{redshift[i + 1]:.2f}   |   {counts[i].sum():,} galaxies",
            fontsize=11,
        )
    figure.suptitle("SDSS galaxy populations across four redshift slices", fontsize=15)
    figure.supxlabel("Stellar mass, log₁₀(M★ / M☉)")
    figure.supylabel("4000 Å break strength, D4000")
    figure.colorbar(
        mesh, ax=list(axes.flat), label="Galaxies per cell (white = empty)", shrink=0.88
    )
    figure.savefig(destination, dpi=150)


def run(predictions, output_dir):
    with np.load(predictions) as saved:
        x, y, pred, fold, plates, ids = (
            saved[k] for k in ("x", "y", "pred", "fold", "plate", "ids")
        )
    if np.any(np.diff(ids) <= 0):
        raise ValueError("The B0 replay expects unique galaxies sorted by ID.")
    low = x[:, 0] < 0.12
    train = (fold == 1) & low  # distinct plates from the underlying predictors (fold 0)
    assert not set(plates[train]) & set(plates[fold == 3])
    state = x[:, STATE_COLUMNS]
    edges = np.quantile(state[train], [0.25, 0.5, 0.75], axis=0).T
    bins = np.column_stack(
        [np.searchsorted(edge, column, side="right") for edge, column in zip(edges, state.T)]
    )
    loss_train = (pred[train] - y[train, None]) ** 2
    gains = loss_train[:, 0:1] - loss_train[:, 1:]
    prior = np.broadcast_to(gains.mean(axis=0), (BINS, BINS, BINS, 3))
    n3, q3 = gain_table(bins[train, :3], gains, prior)
    n4, q4 = gain_table(bins[train], gains, np.broadcast_to(q3[..., None, :], (BINS,) * 4 + (3,)))
    arrays, galaxy, weights = population_cube()
    report = dict(
        state_order=STATE_NAMES,
        action_order=["skip", "u", "i", "z_photometric"],
        bins=BINS,
        prior_count=PRIOR_COUNT,
        tie_seed=411,
        budget_fraction=0.25,
        policy_training_n=int(train.sum()),
        policy_training_plates=len(np.unique(plates[train])),
        quartile_cuts=edges.tolist(),
        reward_unit="dex^2",
        population_shape=list(arrays["population_count"].shape),
        population_occupied=int(np.count_nonzero(arrays["population_count"])),
        population_n=int(arrays["population_count"].sum()),
        occupancy={},
        tests={},
    )
    for name, n, q in [("3D", n3, q3), ("4D", n4, q4)]:
        arrays["n_" + name] = n
        arrays["Q_" + name] = np.concatenate((np.zeros(n.shape + (1,)), q), axis=-1)
        report["occupancy"][name] = dict(
            total=n.size, occupied=int((n > 0).sum()), below_32=int((n < PRIOR_COUNT).sum())
        )
    assert n3.sum() == n4.sum() == train.sum() and np.array_equal(n4.sum(axis=-1), n3)
    arrays["policy_quartile_cuts"] = edges
    baseline = json.loads((ROOT / "asap-b0-pilot/wyniki.json").read_text(encoding="utf-8-sig"))
    settings = baseline["budgets"]["0.25"]["calibration"]
    # The validation-selected rule only uses g-r. Fail if that source rule changes.
    assert settings["rule"] == "blue" and settings["rule_band"] == 2
    test_frames = []
    for name, mask in [("main", (fold == 3) & low), ("higher_z", (fold == 3) & ~low)]:
        size = int(mask.sum())
        budget = size // 4
        predictors = pred[mask]
        losses = (predictors - y[mask, None]) ** 2
        blue = rule_scores(x[mask], np.zeros(size))["blue"]
        plans = {
            "simple": actions(blue, 2, budget),
            "3D": acquire(q3, bins[mask, :3], budget),
            "4D": acquire(q4, bins[mask], budget),
        }
        assert all(np.count_nonzero(plan) == budget for plan in plans.values())
        cost = {key: select(losses, plan) for key, plan in plans.items()}
        numbers = {key: float(np.sqrt(values.mean())) for key, values in cost.items()}
        stored = baseline["budgets"]["0.25"]["test" if name == "main" else "shift"]
        assert np.isclose(numbers["simple"], stored["rmse"]["simple"], atol=1e-10, rtol=0)
        test_plates = plates[mask]
        report["tests"][name] = dict(
            n=size,
            purchases=budget,
            plates=len(np.unique(test_plates)),
            band_counts={k: np.bincount(a, minlength=4).tolist() for k, a in plans.items()},
            rmse_dex=numbers,
            relative_mse_3D_vs_simple=paired(cost["3D"], cost["simple"], test_plates),
            relative_mse_4D_vs_simple=paired(cost["4D"], cost["simple"], test_plates),
            relative_mse_4D_vs_3D=paired(cost["4D"], cost["3D"], test_plates),
        )
        test_frames.append(
            pd.DataFrame(
                dict(
                    oid=ids[mask],
                    target=y[mask],
                    **{k: select(predictors, a) for k, a in plans.items()},
                )
            )
        )
    audit = galaxy.merge(pd.concat(test_frames), on="oid", validate="one_to_one")
    assert np.allclose(audit.target, audit.oxygen, rtol=0, atol=1e-9)
    estimates = {k: measure_distortion(audit, k, weights) for k in ["oxygen", "simple", "3D", "4D"]}
    report["distortion_audit"] = dict(
        unit="dex",
        n_per_shell=audit.groupby("shell").size().tolist(),
        reference_classes=len(weights),
        measured_D=estimates["oxygen"],
        predicted_D={k: estimates[k] for k in plans},
        signed_error={k: estimates[k] - estimates["oxygen"] for k in plans},
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output_dir / "tensors.npz", **arrays)
    plot_population(arrays, output_dir / "population-cube.png")
    (output_dir / "replay.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, default=CACHE / "predictions.npz")
    parser.add_argument("--out", type=Path, default=ROOT / "results/bandit")
    args = parser.parse_args()
    if not args.predictions.is_file():
        parser.error(
            "Build predictions.npz with asap-b0-pilot/analysis.py as described in docs/BANDIT-TENSOR.md."
        )
    run(args.predictions, args.out)
