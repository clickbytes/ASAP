"""Render scientific figures from the saved data and acquisition traces."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from catalog import DATA, INTERCEPT, SLOPE, angular_offsets, load_catalog, o3n2, parent_mask, select


def read(p):
    return json.loads(p.read_bytes())


def mix_figure(source, out):
    ph = read(source / "mixing.json")["primary"]
    ma = read(source / "manga-transfer.json")["primary"]
    ca = read(source / "califa-transfer.json")
    diag = read(source / "diagnostics.json")["physical"]["hosts"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.7), layout="constrained")
    rows = [
        (ph["hosts"], ph["median_signed_ci95"]),
        (ma["hosts"], ma["summary"]["ci95"]),
        (ca["hosts"], ca["summary"]["ci95"]),
    ]
    rng = np.random.default_rng(411)
    colors = ["#22786d", "#4778a8", "#97714a"]
    for i, ((hosts, ci), color) in enumerate(zip(rows, colors)):
        d = np.array([v["D"] for v in hosts.values()])
        ax = axes[0]
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(d)), d, s=13, color=color, alpha=0.39, lw=0)
        med = np.median(d)
        ax.errorbar(
            i,
            med,
            yerr=[[med - ci[0]], [ci[1] - med]],
            color="#172c3c",
            marker="D",
            ms=5,
            capsize=6,
            lw=2.2,
        )
    axes[0].set(
        xticks=range(3),
        xticklabels=["PHANGS\n19 galaxies", "MaNGA\n42 galaxies", "eCALIFA\n256 galaxies"],
        ylabel="Pooled minus resolved oxygen proxy (dex)",
        title="Measured mixing within each galaxy",
    )
    for i, (label, col) in enumerate(
        [("oxygen", colors[0]), ("balmer", colors[1]), ("nitrogen", colors[2])]
    ):
        v = [x["signed_terms_dex"][label] for x in diag.values()]
        axes[1].scatter(v, i + rng.uniform(-0.09, 0.09, len(v)), s=21, alpha=0.55, color=col, lw=0)
        axes[1].plot(np.median(v), i, "D", color="#172c3c", ms=6)
    axes[1].set(
        yticks=[0, 1, 2],
        yticklabels=["[O III]/Hα", "Hβ/Hα", "[N II]/Hα"],
        xlabel="Signed contribution (dex)",
        title="Three terms of the PHANGS contrast",
    )
    axes[1].invert_yaxis()
    axes[1].axvline(0, color="#888", ls="--", lw=1)
    axes[0].axhline(0, color="#888", ls="--", lw=1)
    fig.suptitle("How summing light changes the O3N2 abundance proxy", fontsize=15)
    fig.savefig(out / "mixing.png", dpi=170)
    plt.close(fig)


def decision_figure(source, out):
    a = read(source / "holdout/holdout.json")
    b = read(source / "holdout/legacy.json")
    fresh = read(source / "feedback/legacy.json")
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.6), sharey=True, layout="constrained")
    for ax, v, arms, title in [
        (
            axes[0],
            a,
            [
                ("uniform", "Uniform"),
                ("stratified", "Radial"),
                ("adaptive", "Adaptive"),
                ("imaging_only", "Hα image only"),
            ],
            "Hα proxy from spectroscopy",
        ),
        (
            axes[1],
            b,
            [
                ("area", "Field area"),
                ("stratified", "Radial"),
                ("shuffled_r", "Shuffled r band"),
                ("r_light", "Observed r band"),
            ],
            "Independent r imaging",
        ),
        (
            axes[2],
            fresh,
            [
                ("area", "Field area"),
                ("stratified", "Radial"),
                ("shuffled_r", "Shuffled r band"),
                ("r_light", "Observed r band / learned"),
            ],
            "Independent r imaging, fresh hosts",
        ),
    ]:
        for (arm, label), color, marker in zip(
            arms, ["#89959d", "#365c8d", "#ad662f", "#187867"], ["o", "s", "^", "D"]
        ):
            means = [v["performance"][f]["mean_mae"][arm] * 1000 for f in ("0.25", "0.5", "0.75")]
            ax.plot([25, 50, 75], means, lw=2, ms=5, marker=marker, color=color, label=label)
        ax.set(
            xticks=[25, 50, 75],
            xlabel="Budget (% of virtual fields)",
            title=f"{title}\n{v['n_eligible']} galaxies",
        )
        ax.legend(frameon=False, fontsize=9)
        ax.grid(axis="y", alpha=0.22)
    axes[0].set_ylabel("Mean absolute error in D (10⁻³ dex)")
    axes[0].set_ylim(bottom=0)
    fig.suptitle("Field selection at matched observing budgets", fontsize=15)
    fig.savefig(out / "field-selection.png", dpi=170)
    plt.close(fig)


def example_figure(source, out):
    t = load_catalog(source / "phangs-dr11.fits.gz")
    h = "NGC0628"
    parent = parent_mask(t) & (t["GAL_NAME"] == h)
    eligible, flux, _ = select(t)
    good = eligible[parent]
    x, y = angular_offsets(t["RAJ2000"][parent], t["DECJ2000"][parent])
    field = read(source / "fields-60.json")[h]
    record = read(source / "acquisition.json")["60"]["hosts"][h]
    cost = record["costs"][1]
    xy = np.asarray(field["xy"])
    with np.load(source / "traces-60.npz") as tr:
        seq = tr[h + "__stratified_fields"][0, :cost]
        est = tr[h + "__stratified_D"][0, cost - 1]
    accepted_cells = np.floor(np.column_stack((x, y)) / 60).astype(int)
    seen = np.array([tuple(c) in {tuple(a) for a in xy[seq]} for c in accepted_cells])
    fig, ax = plt.subplots(1, 2, figsize=(9.0, 5.1), sharex=True, sharey=True, layout="constrained")
    scatter = ax[0].scatter(
        x[good],
        y[good],
        c=INTERCEPT - SLOPE * o3n2(flux[parent][good]),
        s=7,
        cmap="viridis",
        vmin=8.20,
        vmax=8.65,
        alpha=0.8,
        lw=0,
    )
    fig.colorbar(scatter, ax=ax[0], shrink=0.72, label="Oxygen proxy (dex)")
    for i, (cx, cy) in enumerate(xy):
        ax[1].add_patch(
            Rectangle(
                (cx * 60, cy * 60),
                60,
                60,
                facecolor="#dcebe6" if i in seq else "none",
                edgecolor="#aebabc",
                lw=0.7,
                zorder=0,
            )
        )
    ax[1].scatter(x[~seen], y[~seen], color="#b6c0c6", s=3, lw=0, label="Hidden")
    ax[1].scatter(x[seen], y[seen], color="#217769", s=3, lw=0, label="Visited")
    ax[1].legend(frameon=False, fontsize=9, loc="lower left")
    ax[0].set_title(
        f"Full selected sample\n{good.sum():,} regions, D = {record['reference']:.4f} dex",
        fontsize=11,
    )
    ax[1].set_title(
        f"One radial allocation\n{cost} of {len(xy)} fields, estimated D = {est:.4f} dex",
        fontsize=11,
    )
    for a in ax:
        a.set_aspect("equal", adjustable="box")
        a.set_xlabel("East offset (arcsec)")
    ax[0].set_ylabel("North offset (arcsec)")
    ax[0].invert_xaxis()
    fig.suptitle("NGC 628 seen through the PHANGS–MUSE catalogue", fontsize=15)
    fig.savefig(out / "ngc628.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, default=DATA)
    p.add_argument("--out", type=Path, default=DATA)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    mix_figure(a.source_dir, a.out)
    decision_figure(a.source_dir, a.out)
    example_figure(a.source_dir, a.out)
