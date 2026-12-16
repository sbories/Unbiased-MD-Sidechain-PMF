"""Supporting Figure S16: computed vs experimental hydrophobicity scales.

ALA-referenced computed transfer free energies (pooled-count Boltzmann
regional free energies relative to bulk water, 40-50 A, then to ALA) compared
with four experimental scales: (A) Moon & Fleming OmpLA (bilayer centre,
0-5 A), (B) Wimley & White interface (15-24 A), (C) Hessa et al. translocon
(0-5 A) and (D) Wimley, Creamer & White octanol (15-24 A). Error bars on the
computed values are block-bootstrap standard errors (10 000 draws, analog and
ALA blocks resampled independently, sqrt(9/8) correction); the black line is
y = x and the red line the least-squares fit.

Inputs:
    figures/data/distribution_data/raw_data/<aa>/<aa>_contacts_{1,2,3}.dat
    figures/data/SUPP_hydrophobicity/{wat_dlpc_data,bilayer_wat_data,
        translocon_wat_dat,oct_wat_data}.dat
Output:
    figures/plot/FigureS16.png

Run from figures/scripts:  python FigureS16.py
"""
from __future__ import annotations

import hashlib
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import Bbox

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "figures" / "data" / "distribution_data" / "raw_data"
SCALES_DIR = ROOT / "figures" / "data" / "SUPP_hydrophobicity"
OUTPUT = ROOT / "figures" / "plot" / "FigureS16.png"

KT = 0.008314 * 303.15
Z = np.arange(0.5, 50, 1)
WATER = Z >= 40
DRAWS = 10000
LABELS = dict(zip(
    ["sca", "scv", "scl", "sci", "scc", "scm", "scf", "scy", "scw", "scn", "scq",
     "scs", "sct", "glyd", "scp", "sche", "schd", "schp", "scrn", "scr", "sckn",
     "sck", "sccm", "scym", "scdn", "scd", "scen", "sce"],
    ["ALA", "VAL", "LEU", "ILE", "CYS⁰", "MET", "PHE", "TYR⁰", "TRP", "ASN", "GLN",
     "SER", "THR", "GLYD", "PRO", "HSE⁰", "HSD⁰", "HSP⁺", "ARG⁰", "ARG⁺", "LYS⁰",
     "LYS⁺", "CYS⁻", "TYR⁻", "ASP⁰", "ASP⁻", "GLU⁰", "GLU⁻"],
))
HYDROPHOBICITY_CODES = {
    "ALA": ("A", "sca"), "VAL": ("V", "scv"), "LEU": ("L", "scl"),
    "ILE": ("I", "sci"), "PRO": ("P", "scp"), "HIS": ("H", "sche"),
    "TRP": ("W", "scw"), "TYR": ("Y", "scy"), "MET": ("M", "scm"),
    "CYS": ("C", "scc"), "PHE": ("F", "scf"), "SER": ("S", "scs"),
    "THR": ("T", "sct"), "LYS": ("K", "sck"), "ARG": ("R", "scr"),
    "GLU": ("E", "sce"), "ASP": ("D", "scd"), "GLN": ("Q", "scq"),
    "ASN": ("N", "scn"),
}


@dataclass(frozen=True)
class HydrophobicityScale:
    panel: str
    filename: str
    ph: float
    factor: float  # kcal -> kJ, with sign so that positive = unfavourable transfer
    region: tuple[float, float]
    overrides: tuple[tuple[str, str], ...] = ()


HYDROPHOBICITY_SCALES = (
    HydrophobicityScale("A", "wat_dlpc_data.dat", 3.8, 4.184, (0, 5),
                        (("LYS", "sckn"), ("ARG", "scrn"), ("ASP", "scdn"), ("GLU", "scen"))),
    HydrophobicityScale("B", "bilayer_wat_data.dat", 8, -4.184, (15, 24)),
    HydrophobicityScale("C", "translocon_wat_dat.dat", 7, 4.184, (0, 5)),
    HydrophobicityScale("D", "oct_wat_data.dat", 9, -4.184, (15, 24), (("CYS", "sccm"),)),
)
TEXT = {
    "A": ("Moon & Fleming", r"$\Delta\Delta G^{\mathrm{exp}}_{\mathrm{OmpLA}}$ (kJ/mol)",
          r"$\Delta\Delta \mathrm{PMF}_{\mathrm{center}}$ (kJ/mol)"),
    "B": ("Wimley & White", r"$\Delta\Delta G^{\mathrm{exp}}_{\mathrm{WLXLL}}$ (kJ/mol)",
          r"$\Delta\Delta \mathrm{PMF}_{\mathrm{interface}}$ (kJ/mol)"),
    "C": ("Hessa et al.", r"$\Delta\Delta G^{\mathrm{exp}}_{\mathrm{translocon}}$ (kJ/mol)",
          r"$\Delta\Delta \mathrm{PMF}_{\mathrm{center}}$ (kJ/mol)"),
    "D": ("Wimley, Creamer & White", r"$\Delta\Delta G^{\mathrm{exp}}_{\mathrm{octanol}}$ (kJ/mol)",
          r"$\Delta\Delta \mathrm{PMF}_{\mathrm{interface}}$ (kJ/mol)"),
}


def bootstrap_seed(code: str) -> int:
    return 2026 + int(hashlib.sha256(code.encode()).hexdigest()[:6], 16)


_COUNTS: dict[str, np.ndarray] = {}


def load_counts(code: str) -> np.ndarray:
    """Exact |z| counts of all molecules, shape (9 blocks, 50 bins).

    Blocks are ordered as three consecutive 200-ns blocks (20 000 frames) per
    replica; both leaflets are pooled.
    """
    if code in _COUNTS:
        return _COUNTS[code]
    counts = np.zeros((3, 3, len(Z)), dtype=np.int64)
    for replica in range(3):
        path = RAW / code / f"{code}_contacts_{replica + 1}.dat"
        rows = 0
        frame_counts = np.zeros(60000, dtype=np.int64)
        for chunk in pd.read_csv(path, sep=r"\s+", usecols=["#frame", "z"],
                                 dtype={"#frame": "int64", "z": "float64"}, chunksize=250000):
            frame = chunk["#frame"].to_numpy()
            z = chunk["z"].to_numpy()
            if (frame < 0).any() or (frame >= 60000).any() or not np.isfinite(z).all():
                raise ValueError(f"Invalid frame or position: {path}")
            rows += len(chunk)
            frame_counts += np.bincount(frame, minlength=60000)
            valid = np.abs(z) < 50
            flat = (frame[valid] // 20000) * 50 + np.floor(np.abs(z[valid])).astype(np.int64)
            counts[replica] += np.bincount(flat, minlength=150).reshape(3, len(Z))
        if rows != 26 * 60000 or np.any(frame_counts != 26):
            raise ValueError(f"Incomplete or duplicated frames in {path}: {rows} rows.")
    _COUNTS[code] = counts.reshape(9, len(Z))
    return _COUNTS[code]


def depth_region(bounds: tuple[float, float]) -> np.ndarray:
    lower, upper = bounds
    return (Z >= lower) & (Z < upper)


def regional_free_energy(counts: np.ndarray, bounds: tuple[float, float]) -> np.ndarray:
    """Boltzmann-sum regional energy relative to water, on the uniform 1 A grid."""
    numerator = counts[..., depth_region(bounds)].sum(axis=-1)
    denominator = counts[..., WATER].sum(axis=-1)
    valid = (numerator > 0) & (denominator > 0)
    ratio = np.full_like(numerator, np.nan)
    np.divide(numerator, denominator, out=ratio, where=valid)
    return -KT * np.log(ratio)


def pooled_regional_difference(blocks, reference, bounds, draws, seed, reference_seed):
    """Pool before logarithms; independently resample analog and ALA blocks."""
    value = float(regional_free_energy(blocks.sum(0), bounds)
                  - regional_free_energy(reference.sum(0), bounds))
    if not np.isfinite(value):
        raise ValueError("The observed region or water reference is unsampled.")
    weights = np.random.default_rng(seed).multinomial(9, np.full(9, 1 / 9), size=draws)
    reference_weights = np.random.default_rng(reference_seed).multinomial(
        9, np.full(9, 1 / 9), size=draws)
    sampled = (regional_free_energy(weights @ blocks, bounds)
               - regional_free_energy(reference_weights @ reference, bounds))
    defined = np.isfinite(sampled)
    if defined.sum() < 100:
        raise ValueError("Too few defined regional bootstrap draws.")
    return value, float(sampled[defined].std(ddof=1) * np.sqrt(9 / 8))


def label_hydrophobicity_points(ax, data: pd.DataFrame, reserved) -> None:
    """Place one-letter labels on a spiral, avoiding markers and other text."""
    renderer = ax.figure.canvas.get_renderer()
    bounds = ax.get_window_extent(renderer)
    occupied = [text.get_window_extent(renderer).expanded(1.05, 1.1) for text in reserved]
    markers = [Bbox.from_bounds(x - 3, y - 3, 6, 6)
               for x, y in ax.transData.transform(data[["x", "y"]].to_numpy(dtype=float))]
    for point in data.itertuples(index=False):
        annotation = ax.annotate(point.label, (point.x, point.y), xytext=(0, 0),
                                 textcoords="offset points", ha="center", va="center", fontsize=11)
        annotation.set_in_layout(False)
        placed = False
        max_radius = int(np.hypot(bounds.width, bounds.height) * 72 / ax.figure.dpi)
        for radius in range(9, max_radius + 1, 9):
            for angle in (45, 0, 90, 315, 135, 270, 180, 225):
                dx, dy = radius * np.cos(np.deg2rad(angle)), radius * np.sin(np.deg2rad(angle))
                annotation.set_position((dx, dy))
                box = annotation.get_window_extent(renderer).expanded(1.15, 1.15)
                if (bounds.contains(box.x0, box.y0) and bounds.contains(box.x1, box.y1)
                        and not any(box.overlaps(other) for other in occupied + markers)):
                    occupied.append(box)
                    if radius > 9:
                        connector = ax.annotate(
                            "", (point.x, point.y), xytext=(dx, dy), textcoords="offset points",
                            arrowprops=dict(arrowstyle="-", color="0.55", lw=0.5,
                                            shrinkA=5, shrinkB=3))
                        connector.set_in_layout(False)
                    placed = True
                    break
            if placed:
                break
        if not placed:
            raise ValueError(f"No non-overlapping label position for {point.label}.")


def main() -> None:
    plt.rcParams.update({
        "font.size": 11, "axes.titlesize": 15, "axes.labelsize": 11,
        "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 11,
        "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
        "axes.formatter.use_locale": False,
    })
    alanine = load_counts("sca").astype(float)
    fig, axes = plt.subplots(2, 2, figsize=(10, 8.4))
    stats, panels = [], []
    for ax, scale in zip(axes.flat, HYDROPHOBICITY_SCALES):
        exp = pd.read_csv(SCALES_DIR / scale.filename, sep=r"\s+", comment="#",
                          names=["residue", "pH", "value", "uncertainty"])
        exp = exp.loc[exp.pH == scale.ph].set_index("residue")
        ala_v, ala_e = exp.loc["ALA", ["value", "uncertainty"]].astype(float)
        overrides = dict(scale.overrides)
        data, excluded = [], []
        for residue, (letter, code0) in HYDROPHOBICITY_CODES.items():
            code = overrides.get(residue, code0)
            blocks = load_counts(code).astype(float)
            sel = depth_region(scale.region)
            rep = blocks.reshape(3, 3, len(Z)).sum(1)
            # skip analogs whose region or water reference is sampled in < 2 replicas
            if (rep[:, sel].sum(1) > 0).sum() < 2 or (rep[:, WATER].sum(1) > 0).sum() < 2:
                excluded.append(LABELS[code])
                continue
            value, se = pooled_regional_difference(blocks, alanine, scale.region, DRAWS,
                                                   bootstrap_seed(code), bootstrap_seed("sca"))
            v, e = exp.loc[residue, ["value", "uncertainty"]].astype(float)
            label = letter + ("⁰" if code in {"sckn", "scrn", "scdn", "scen"}
                              else (LABELS[code][-1] if LABELS[code][-1] in "⁺⁻" else ""))
            data.append({"label": label, "x": scale.factor * (v - ala_v),
                         "xerr": 0.0 if residue == "ALA" else abs(scale.factor) * np.hypot(e, ala_e),
                         "y": value, "yerr": se})
        d = pd.DataFrame(data)
        x, y = d.x.to_numpy(), d.y.to_numpy()
        slope, intercept = np.polyfit(x, y, 1)
        r = float(np.corrcoef(x, y)[0, 1])
        stats.append({"panel": scale.panel, "scale": TEXT[scale.panel][0], "R": r, "n": len(d),
                      "slope": slope, "intercept": intercept, "excluded": ";".join(excluded)})
        low = float(min((x - d.xerr).min(), (y - d.yerr).min()))
        high = float(max((x + d.xerr).max(), (y + d.yerr).max()))
        pad = 0.08 * (high - low)
        lim = (low - pad, high + pad)
        ax.plot(lim, lim, color="black", lw=1)
        g = np.linspace(*lim, 100)
        ax.plot(g, slope * g + intercept, color="C3", lw=1.2)
        ax.errorbar(x, y, xerr=d.xerr, yerr=d.yerr, fmt="o", color="C0", ecolor="0.65",
                    markersize=4, capsize=1.5, elinewidth=0.8)
        summary = ax.text(0.97, 0.03, f"y = {slope:.2f}x {intercept:+.2f}\nR = {r:.2f}; n = {len(d)}",
                          transform=ax.transAxes, ha="right", va="bottom", fontsize=10,
                          bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
        name, xl, yl = TEXT[scale.panel]
        ax.text(0.03, 0.97, name, transform=ax.transAxes, ha="left", va="top", fontsize=10,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="black"))
        ax.text(-0.13, 1.03, scale.panel, transform=ax.transAxes, fontsize=14, fontweight="bold")
        ax.set(xlim=lim, ylim=lim, xlabel=xl, ylabel=yl)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.grid(alpha=0.15)
        panels.append((ax, d, summary))

    fig.tight_layout(pad=0.8)
    fig.canvas.draw()
    for ax, d, summary in panels:
        label_hydrophobicity_points(ax, d, [summary, *[t for t in ax.texts if t is not summary]])
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=400, bbox_inches="tight")
    table = pd.DataFrame(stats).to_string(index=False)
    print(table.encode(sys.stdout.encoding or "utf-8", "replace").decode(sys.stdout.encoding or "utf-8"))


if __name__ == "__main__":
    main()
