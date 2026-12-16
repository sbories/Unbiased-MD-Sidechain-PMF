"""Figure 2, panel (b) - Density profiles of the POPC bilayer system.

Mass density (g/cm^3) along the bilayer normal z of the whole system (Total)
and of water, phosphate (PO4), choline, acyl chains, carbonyl and glycerol
groups; error bars are the SE over the nine 200-ns blocks (dens_mean, se
columns). The panel is assembled by hand with the snapshot of panel (a) in
figures/draw/Figure-1-2.pages to give the submitted Figure 2.

Inputs : figures/data/densityProfile-popc/popc-{total,water,phosphate,choline,
         chains,carbonyl,glycerol}.dat
Output : figures/draw/Figure1-2/Figure2_b.png (transparent background)
Run    : python Figure2.py [--glycerol FILE]   (from figures/scripts)

The glycerol curve of the submitted figure was plotted from popc-glycerol.dat
(glycerol group only, peak ~0.37 g/cm^3 at |z| = 16.5 A), NOT from
popc-glycerol-carbonyl.dat (glycerol + carbonyl, peak 0.60 g/cm^3). If
popc-glycerol.dat is absent, the glycerol curve is omitted with a warning;
another file can be given with --glycerol.
"""
import argparse
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
INPUT_DIR = ROOT / "figures" / "data" / "densityProfile-popc"
OUTPUT = ROOT / "figures" / "draw" / "Figure1-2" / "Figure2_b.png"

PROFILES = [("total", "Total"), ("water", "Water"), ("phosphate", "PO$_4$"),
            ("choline", "Choline"), ("chains", "Chains"), ("carbonyl", "Carbonyl"),
            ("glycerol", "Glycerol")]


def main(glycerol_file):
    files = {p: INPUT_DIR / f"popc-{p}.dat" for p, _ in PROFILES}
    files["glycerol"] = glycerol_file

    plt.figure(figsize=(5, 3))
    labels = []
    for p, label in PROFILES:
        if not files[p].is_file():
            warnings.warn(f"{files[p]} not found: '{label}' profile omitted.")
            continue
        dfdens = pd.read_table(files[p], sep=r"\s+")
        x, y, e = dfdens["z"], dfdens["dens_mean"], dfdens["se"]
        if p == "total":
            plt.errorbar(x, y, e, color="k", linewidth=2)
            m = max(dfdens["dens_mean"])
        else:
            plt.errorbar(x, y, e, linewidth=2)
        labels.append(label)

    plt.legend(labels, loc=[0.8, 0.12], prop={"size": 9})
    plt.xlim(-40, 40)
    plt.ylim(0, m + 0.1)
    plt.grid(axis="x")
    plt.xlabel(r"z ($\AA$)", style="normal", size=12)
    plt.ylabel("Density (g/cm³)", style="normal", size=12)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUTPUT, bbox_inches="tight", transparent=True)
    print(f"Saved {OUTPUT}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--glycerol", type=Path, default=INPUT_DIR / "popc-glycerol.dat",
                        help="density profile file used for the 'Glycerol' curve")
    main(parser.parse_args().glycerol)
