"""Figure 6 - Orientation of the aromatic rings of PHE, TYR and TRP analogs.

2D frequency maps of the ring orientation angles theta1 (top row, reds) and
theta2 (bottom row, blues) as a function of the folded depth |z| of the
analog in the POPC bilayer. Dashed vertical lines mark the region
boundaries (9.5, 19.5 and 30 A).

Inputs : figures/data/aromatics_orientation/freq_angle_sc{f,y,w}.dat
Output : figures/plot/Figure6.png (600 dpi)
Run    : python Figure6.py   (from figures/scripts)

The submitted PNG is reproduced pixel-for-pixel with matplotlib 3.10.7 (pip
wheel, FreeType 2.6.1); other matplotlib/FreeType versions shift the text and
the tight bounding box by a few pixels.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

ROOT = Path(__file__).resolve().parents[2]
INPUT_DIR = ROOT / "figures" / "data" / "aromatics_orientation"
OUTPUT = ROOT / "figures" / "plot" / "Figure6.png"

FONT_GAP = 1


def custom_colormap(base_cmap="Reds", white_ratio=0.1):
    base = matplotlib.colormaps[base_cmap].resampled(256)
    colors = base(np.linspace(0, 1, 256))
    colors[: int(256 * white_ratio)] = np.array([1, 1, 1, 1])
    return ListedColormap(colors)


def plot_groups(aas, labels, output):
    n = len(aas)
    fig, axes = plt.subplots(2, n, figsize=(n * 3.5, 2 * 2),
                             sharex=True, sharey=True,
                             gridspec_kw={"wspace": 0.05, "hspace": 0})

    for j, aa in enumerate(aas):
        df = pd.read_csv(INPUT_DIR / f"freq_angle_{aa}.dat", sep="\t")
        df["z_center"] = df["z_center"].abs()
        df = (df.groupby(["angle_type", "z_center", "theta_center"], as_index=False)
              ["count"].mean())

        for i, angle in enumerate(["theta1", "theta2"]):
            ax = axes[i, j]
            sub = df[df["angle_type"] == angle].copy()
            sub["frequency"] = sub["count"] / sub["count"].sum()

            pivot = (sub.pivot(index="theta_center", columns="z_center", values="frequency")
                     .fillna(0).sort_index().sort_index(axis=1))
            total = pivot.values.sum()
            if total > 0:
                pivot = pivot / total

            X, Y = np.meshgrid(pivot.columns.values, pivot.index.values)
            cmap = custom_colormap("Reds") if angle == "theta1" else custom_colormap("Blues")
            im = ax.contourf(X, Y, pivot.values, cmap=cmap)

            ax.set_xlim(0, 35)
            for z_line in [9.5, 19.5, 30]:
                ax.axvline(x=z_line, color="gray", linestyle="--", linewidth=0.8,
                           alpha=0.5, zorder=10)

            if i == 0:
                ax.set_title(labels[j].upper(), pad=6, fontsize=12 - FONT_GAP)
            if j == 0:
                ax.set_ylabel("θ$_1$ (°)" if i == 0 else "θ$_2$ (°)", fontsize=12 - FONT_GAP)
            if i == 1:
                ax.set_xlabel("z (Å)", fontsize=12 - FONT_GAP)
            if j == n - 1:
                cax = ax.inset_axes([1.05, 0.05, 0.04, 0.9], transform=ax.transAxes)
                cbar = fig.colorbar(im, cax=cax)
                cbar.set_ticks([im.get_clim()[0], im.get_clim()[1]])
                cbar.set_ticklabels(["", ""], fontsize=10 - FONT_GAP)
                cbar.ax.tick_params(labelsize=12 - FONT_GAP)
                cbar.set_label("Frequency", rotation=90, fontsize=12 - FONT_GAP)

    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=600, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    plot_groups(["scf", "scy", "scw"], labels=["PHE", "TYR", "TRP"], output=OUTPUT)
    print(f"Saved {OUTPUT}")
