"""Supporting Figure S4: deuterium order parameter profiles of pure POPC.

-S_CD versus carbon index for the oleoyl (18:1, chain2) and palmitoyl (16:0,
chain3) chains of the analog-free POPC bilayer. Lines are the mean over nine
200-ns blocks (400-1000 ns of three independent simulations); error bars are
SEs (s / sqrt(9), ddof = 1).

Inputs : figures/data/SUPP_membrane_parm/order_parameter/popc-chain2.dat, popc-chain3.dat
         (columns Carbon, SCD_traj<i>_<period> for the nine blocks).
Output : figures/plot/FigureS4.pdf
Run    : python FigureS4.py   (from figures/scripts)
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "figures" / "data" / "SUPP_membrane_parm" / "order_parameter"
OUTPUT = ROOT / "figures" / "plot" / "FigureS4.pdf"
PERIODS = ("401-600", "601-800", "801-1000")


def order_blocks(system: str, chain: str) -> tuple[np.ndarray, np.ndarray]:
    """Carbon indices and block profiles, shape (9, n_carbons), ordered (trajectory, period)."""
    table = pd.read_csv(DATA / f"{system}-{chain}.dat", sep=r"\s+")
    columns = [f"SCD_traj{i}_{period}" for i in range(1, 4) for period in PERIODS]
    carbons = table["Carbon"].to_numpy()
    if len(carbons) < 2 or not (np.diff(carbons) > 0).all():
        raise ValueError(f"{system}/{chain}: carbon indices must be strictly increasing.")
    return carbons, table[columns].to_numpy().T


def mean_se(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float).reshape(len(values), -1)
    return values.mean(axis=0), values.std(axis=0, ddof=1) / np.sqrt(len(values))


def main() -> None:
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    fig, ax = plt.subplots(figsize=(5, 3))
    for chain, name, color in (("chain2", "Chain 18:1", colors[0]), ("chain3", "Chain 16:0", colors[1])):
        carbons, blocks = order_blocks("popc", chain)
        mean, se = mean_se(blocks)
        ax.errorbar(carbons, mean, se, fmt="-", color=color, linewidth=2, capsize=2, label=name)
        print(f"{chain}: max SE = {se.max():.2e}")
    ax.legend(loc="upper right")
    ax.set_xlabel("Carbon index")
    ax.set_ylabel("$-S_{CD}$")
    fig.tight_layout()
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, bbox_inches="tight")
    plt.close(fig)
    print("Saved", OUTPUT)


if __name__ == "__main__":
    main()
