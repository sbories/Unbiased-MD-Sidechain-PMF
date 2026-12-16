"""Supporting Figure S3: area compressibility modulus K_A with each side-chain analog.

K_A = k_B T <A> / <dA^2> (T = 303.15 K), with A = L_x L_y the projected bilayer area
from the 200 section-end box snapshots (1 ns spacing) of each 200-ns block. Black
circles: 0.2 M; red squares: 0.1 M. Error bars are SEs (s / sqrt(9), ddof = 1) over
the nine block values (400-1000 ns of three independent simulations). Dashed line
and red band: pure POPC mean and SE; green band: +/-10 % of the POPC value over its
SE; blue band: experimental range 180-330 mN/m (Binder 2001).

Inputs : figures/data/SUPP_membrane_parm/area_per_lipid/<system>-apl.dat
         (box lengths x-1..3, y-1..3 per 1-ns section 401-1000).
Output : figures/plot/FigureS3.pdf
Run    : python FigureS3.py   (from figures/scripts)
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "figures" / "data" / "SUPP_membrane_parm" / "area_per_lipid"
OUTPUT = ROOT / "figures" / "plot" / "FigureS3.pdf"

MAIN_ANALOGS = (
    "sca", "scv", "scl", "sci", "scc", "scm", "scs", "sct", "scn", "scq",
    "scf", "scy", "scw", "scp", "glyd", "sche", "schd", "scdn", "scen",
    "sckn", "scrn", "schp", "scd", "sce", "sccm", "scym", "sck", "scr",
)
VARIANTS = ("scv", "scl", "sci", "scm", "scf", "scy", "scw", "scrn")
CONDITIONS = ("popc", *[a for m in MAIN_ANALOGS for a in ((m, m + "-1") if m in VARIANTS else (m,))])
SHORT = {
    "sca": "A", "scv": "V", "scl": "L", "sci": "I", "scc": "C$^{0}$", "scm": "M",
    "scs": "S", "sct": "T", "scn": "N", "scq": "Q", "scf": "F", "scy": "Y$^{0}$",
    "scw": "W", "scp": "P", "glyd": "GLYD", "sche": "HSE$^{0}$", "schd": "HSD$^{0}$",
    "scdn": "D$^{0}$", "scen": "E$^{0}$", "sckn": "K$^{0}$", "scrn": "R$^{0}$",
    "schp": "HSP$^{+}$", "scd": "D$^{-}$", "sce": "E$^{-}$", "sccm": "C$^{-}$",
    "scym": "Y$^{-}$", "sck": "K$^{+}$", "scr": "R$^{+}$",
}
CATEGORY_RANGES = ((0, 3), (4, 5), (6, 9), (10, 12), (13, 14), (15, 20), (21, 27))
ROTATED = {"glyd", "sche", "schd", "schp"}
X = {analog: i for i, analog in enumerate(MAIN_ANALOGS)}
N_MAIN = len(MAIN_ANALOGS)
OFFSET_01M = 0.28


BOLTZMANN = 1.380649e-23  # J/K
TEMPERATURE = 303.15  # K
TO_MN_PER_M = 1e23  # J/Å^2 -> mN/m
PERIODS = ((401, 600), (601, 800), (801, 1000))


def area_compressibility(x: np.ndarray, y: np.ndarray) -> float:
    area = np.asarray(x, dtype=float) * np.asarray(y, dtype=float)
    return BOLTZMANN * TEMPERATURE * area.mean() / area.var(ddof=0) * TO_MN_PER_M


def block_values(system: str) -> np.ndarray:
    """K_A (mN/m) of the nine 200-ns blocks, ordered (trajectory, period)."""
    table = pd.read_csv(DATA / f"{system}-apl.dat", sep=r"\s+")
    selected = table.loc[table["#section"].between(401, 1000)]
    if not np.array_equal(selected["#section"], np.arange(401, 1001)):
        raise ValueError(f"{system}: expected every box-size section from 401 to 1000.")
    values = np.empty((3, 3))
    for i in range(3):
        for j, (start, end) in enumerate(PERIODS):
            block = selected.loc[selected["#section"].between(start, end)]
            values[i, j] = area_compressibility(block[f"x-{i + 1}"], block[f"y-{i + 1}"])
    return values.reshape(9, 1)


def mean_se(values: np.ndarray) -> tuple[float, float]:
    values = np.asarray(values, dtype=float).reshape(len(values), -1)
    return values.mean(axis=0)[0], (values.std(axis=0, ddof=1) / np.sqrt(len(values)))[0]


def scalar_table() -> pd.DataFrame:
    rows = [(c, *mean_se(block_values(c))) for c in CONDITIONS]
    return pd.DataFrame(rows, columns=["condition", "mean", "se"]).set_index("condition")


def backgrounds(ax: plt.Axes) -> None:
    for i, (start, end) in enumerate(CATEGORY_RANGES):
        if i % 2:
            ax.axvspan(start - 0.5, end + 0.5, color="lightgray", alpha=0.3, zorder=0)


def top_labels(ax: plt.Axes, heights: dict, pad: float, fontsize: int = 11) -> None:
    for code, height in heights.items():
        if code in ROTATED:
            ax.text(X[code] - 0.4, height + pad, SHORT[code], ha="left", va="bottom",
                    fontsize=fontsize, fontweight="bold", rotation=45)
        else:
            ax.text(X[code], height + pad, SHORT[code], ha="center", va="bottom",
                    fontsize=fontsize, fontweight="bold")


def scalar_figure(data: pd.DataFrame, ylabel: str, path: Path, experimental=None) -> None:
    ref, ref_se = data.loc["popc", ["mean", "se"]]
    fig, ax = plt.subplots(figsize=(12, 3.4))
    backgrounds(ax)
    span = [-0.5, N_MAIN - 0.5]
    if experimental:
        ax.fill_between(span, [experimental[0]] * 2, [experimental[1]] * 2, color="blue",
                        alpha=0.08, zorder=1)
    # 10 % range around every value inside the POPC mean +/- SE.
    tolerance = (0.9 * (ref - ref_se), 1.1 * (ref + ref_se))
    ax.fill_between(span, [tolerance[0]] * 2, [tolerance[1]] * 2, color="green", alpha=0.1, zorder=1)
    ax.fill_between(span, [ref - ref_se] * 2, [ref + ref_se] * 2, color="red", alpha=0.2, zorder=1)
    ax.axhline(ref, color="r", linestyle="--", linewidth=2, zorder=2)
    heights = {}
    for code in MAIN_ANALOGS:
        mean, half = data.loc[code, ["mean", "se"]]
        ax.errorbar(X[code], mean, half, color="k", fmt="o", markersize=5, linewidth=1,
                    capsize=2, zorder=3)
        top = mean + half
        if code in VARIANTS:
            m1, h1 = data.loc[code + "-1", ["mean", "se"]]
            ax.plot([X[code], X[code] + OFFSET_01M], [mean, m1], color="grey", linestyle=":",
                    linewidth=1, alpha=0.6, zorder=4)
            ax.errorbar(X[code] + OFFSET_01M, m1, h1, color="firebrick", fmt="s", markersize=5,
                        linewidth=1, capsize=2, zorder=5)
            top = max(top, m1 + h1)
        heights[code] = top
    values = data.drop(index="popc")
    low = min((values["mean"] - values["se"]).min(), tolerance[0],
              experimental[0] if experimental else np.inf)
    high = max((values["mean"] + values["se"]).max(), tolerance[1],
               experimental[1] if experimental else -np.inf)
    pad = 0.03 * (high - low)
    top_labels(ax, heights, pad)
    ax.set_ylim(low - 2 * pad, high + 0.32 * (high - low))
    handles = [
        Line2D([], [], color="k", marker="o", linestyle="none", markersize=5, label="0.2 M"),
        Line2D([], [], color="firebrick", marker="s", linestyle="none", markersize=5, label="0.1 M"),
        Line2D([], [], color="r", linestyle="--", label="POPC"),
        Patch(color="red", alpha=0.2, label="POPC SE"),
        Patch(color="green", alpha=0.1, label="$\\pm$10% range"),
    ]
    if experimental:
        handles.append(Patch(color="blue", alpha=0.08, label="Experimental range"))
    ax.legend(handles=handles, loc="upper right", fontsize=9, ncol=len(handles), framealpha=0.9)
    ax.set_xlabel("Side-chain analog", fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_xlim(*span)
    ax.set_xticks(np.arange(N_MAIN), [])
    ax.grid(axis="y", alpha=0.3, zorder=1)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    table = scalar_table()
    scalar_figure(table, "$K_A$ (mN/m)", OUTPUT, experimental=(180, 330))
    print(f"POPC: {table.loc['popc', 'mean']:.3f} +/- {table.loc['popc', 'se']:.3f} mN/m")
    print("Saved", OUTPUT)


if __name__ == "__main__":
    main()
