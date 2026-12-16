"""Supporting Figure S6: deviation of the density-profile shapes caused by each analog.

Each block density profile rho(z) (phosphate, lipid chains, water) is rescaled by
the block-mean P-P half-thickness h, p(u) = h * rho(u h) with u = 2 z / D_P-P, on a
grid u shared by all 37 systems (native resolution, no extrapolation), and
normalised to unit integral. The deviation from pure POPC is the total-variation
distance 100 * 1/2 int |<p>_analog - <p>_POPC| du (trapezoidal weights), shown at
0.2 M (filled bars) and 0.1 M (hatched bars). Means are over nine 200-ns blocks
(400-1000 ns of three independent simulations). Error bars are bootstrap SEs: the
blocks of the analog system and of POPC are resampled independently (10 000
whole-block resamples, seed 2026, one POPC draw shared by all analogs); the
studentized 95 % bound (U - L) is converted to an SE as (U - L) / (2 * critical).
Dashed line: 10 %.

Inputs : figures/data/SUPP_membrane_parm/densityProfiles/<system>-{phosphate,chains,water}.dat
         figures/data/SUPP_membrane_parm/thickness/<system>-thickness.dat
Output : figures/plot/FigureS6.pdf
Run    : python FigureS6.py   (from figures/scripts)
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
DATA = ROOT / "figures" / "data" / "SUPP_membrane_parm"
OUTPUT = ROOT / "figures" / "plot" / "FigureS6.pdf"
REPLICATES = 10_000
SEED = 2026
PERIODS = ("401-600", "601-800", "801-1000")

MAIN_ANALOGS = (
    "sca", "scv", "scl", "sci", "scc", "scm", "scs", "sct", "scn", "scq",
    "scf", "scy", "scw", "scp", "glyd", "sche", "schd", "scdn", "scen",
    "sckn", "scrn", "schp", "scd", "sce", "sccm", "scym", "sck", "scr",
)
VARIANTS = ("scv", "scl", "sci", "scm", "scf", "scy", "scw", "scrn")
ANALOGS = tuple(a for m in MAIN_ANALOGS for a in ((m, m + "-1") if m in VARIANTS else (m,)))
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


def block_thickness(system: str) -> np.ndarray:
    """Mean P-P thickness per block, shape (trajectory, period) = (3, 3)."""
    table = pd.read_csv(DATA / "thickness" / f"{system}-thickness.dat", sep=r"\s+")
    if not np.array_equal(table["#frame"], np.arange(60000)):
        raise ValueError(f"{system}: expected 60000 thickness frames for 400-1000 ns.")
    values = table[[f"thickness-{i}" for i in range(1, 4)]].to_numpy().reshape(600, 100, 3).mean(axis=1)
    return values.reshape(3, 200, 3).mean(axis=1).T


def density_blocks(system: str, profile: str) -> tuple[np.ndarray, np.ndarray]:
    """z grid and block density profiles, shape (trajectory, period, n_z)."""
    table = pd.read_csv(DATA / "densityProfiles" / f"{system}-{profile}.dat", sep=r"\s+")
    columns = [f"dens_traj{i}_{period}" for i in range(1, 4) for period in PERIODS]
    z = table["z"].to_numpy()
    if len(z) < 2 or not (np.diff(z) > 0).all():
        raise ValueError(f"{system}/{profile}: z must be strictly increasing.")
    return z, table[columns].to_numpy().T.reshape(3, 3, len(z))


def shape_grid(profiles: dict, thickness: dict) -> np.ndarray:
    """Common u = 2z/D grid at native resolution inside every block's support."""
    lo, hi, step = -np.inf, np.inf, 0.0
    for system, (z, _) in profiles.items():
        half = thickness[system] / 2
        lo = max(lo, np.max(z[0] / half))
        hi = min(hi, np.min(z[-1] / half))
        step = max(step, np.max(np.diff(z)) / half.min())
    if not lo < 0 < hi:
        raise ValueError("Density profiles do not share a thickness-normalized domain.")
    return np.linspace(lo, hi, int(np.floor((hi - lo) / step)) + 1)


def block_shapes(z: np.ndarray, density: np.ndarray, thickness: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Unit-integral thickness-rescaled profiles, shape (9, n_u), ordered (trajectory, period)."""
    half = thickness / 2
    transformed = np.array([[half[i, j] * np.interp(u * half[i, j], z, density[i, j])
                             for j in range(3)] for i in range(3)])
    integral = np.trapezoid(transformed, u, axis=-1)
    return (transformed / integral[:, :, None]).reshape(9, -1)


# ---- whole-block studentized bootstrap of the global effect ----------------------------
def integration_weights(coordinate: np.ndarray) -> np.ndarray:
    gaps = np.diff(coordinate)
    return np.concatenate(([gaps[0] / 2], (gaps[:-1] + gaps[1:]) / 2, [gaps[-1] / 2]))


def bootstrap_counts(n: int, replicates: int, rng: np.random.Generator) -> np.ndarray:
    return rng.multinomial(n, np.full(n, 1 / n), size=replicates)


def mean_bootstrap_errors(values: np.ndarray, counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = len(values)
    centered = values - values.mean(axis=0)
    error = counts @ centered / n
    variance = np.maximum(0, counts @ (centered**2) / n - error**2) * n / (n - 1)
    variance[(counts > 0).sum(axis=1) == 1] = 0
    return error, variance / n


def studentized_ratio(error: np.ndarray, scale: np.ndarray) -> np.ndarray:
    statistic = np.zeros_like(error)
    np.divide(error, scale, out=statistic, where=scale > 0)
    statistic[(scale == 0) & (error > 0)] = np.inf
    return statistic


def effect_pivot(analog, control, coordinate, analog_counts, control_counts):
    """Total-variation shape distance and its bootstrap pivot."""
    w = integration_weights(coordinate)
    if not np.allclose(analog @ w, 1) or not np.allclose(control @ w, 1):
        raise ValueError("Every input shape must have unit integral.")
    numerator = np.abs(analog.mean(axis=0) - control.mean(axis=0)) @ w
    variance_a = analog.var(axis=0, ddof=1) / len(analog)
    variance_c = control.var(axis=0, ddof=1) / len(control)
    scale_d = np.sqrt(variance_a + variance_c) @ w
    error_a, bootstrap_variance_a = mean_bootstrap_errors(analog, analog_counts)
    error_c, bootstrap_variance_c = mean_bootstrap_errors(control, control_counts)
    pivot = studentized_ratio(np.abs(error_a - error_c) @ w,
                              np.sqrt(bootstrap_variance_a + bootstrap_variance_c) @ w)
    if scale_d == 0:
        pivot[:] = 0
    info = {"numerator": numerator, "difference_scale": scale_d, "uninformative": scale_d == 0}
    return info, pivot


def effect_bounds(info: dict, critical: float) -> tuple[float, float]:
    """Triangle-inequality propagation of the joint mean-error radius."""
    if info["uninformative"] or not np.isfinite(critical):
        return 0.0, 1.0
    radius_d = critical * info["difference_scale"]
    low_n = max(0.0, info["numerator"] - radius_d)
    high_n = info["numerator"] + radius_d
    return low_n / 2, min(1.0, high_n / 2)


def deviation_table(profiles: tuple[str, ...]) -> pd.DataFrame:
    systems = ("popc", *ANALOGS)
    thickness = {system: block_thickness(system) for system in systems}
    rng = np.random.default_rng(SEED)
    control_counts = bootstrap_counts(9, REPLICATES, rng)
    analog_counts = {a: bootstrap_counts(9, REPLICATES, rng) for a in sorted(ANALOGS)}
    rows = []
    for profile in profiles:
        raw = {system: density_blocks(system, profile) for system in systems}
        u = shape_grid(raw, thickness)
        shapes = {system: block_shapes(z, density, thickness[system], u)
                  for system, (z, density) in raw.items()}
        for analog in ANALOGS:
            info, pivot = effect_pivot(shapes[analog], shapes["popc"], u,
                                       analog_counts[analog], control_counts)
            critical = float(np.quantile(pivot, 0.95, method="inverted_cdf"))
            lower, upper = effect_bounds(info, critical)
            estimate = info["numerator"] / 2 * 100
            se = (upper * 100 - lower * 100) / (2 * critical)
            rows.append({"analog": analog, "observable": profile + "_shape", "estimate_percent": estimate,
                         "se_percent": se, "lower_percent": estimate - se, "upper_percent": estimate + se})
    return pd.DataFrame(rows)


# ---- plotting ----------------------------------------------------------------------------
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


def deviation_figure(table: pd.DataFrame, observables, names, colors, ylabel: str, path: Path) -> None:
    data = table.set_index(["analog", "observable"])
    width = 0.8 / len(observables)
    offsets = (np.arange(len(observables)) - (len(observables) - 1) / 2) * width
    fig, ax = plt.subplots(figsize=(12, 3.6))
    backgrounds(ax)
    heights = {code: 0.0 for code in MAIN_ANALOGS}
    for observable, name, color, offset in zip(observables, names, colors, offsets):
        for code in MAIN_ANALOGS:
            est, lo, hi = data.loc[(code, observable), ["estimate_percent", "lower_percent", "upper_percent"]]
            x = X[code] + offset
            ax.bar(x, est, width, color=color, edgecolor="grey", linewidth=0.3, zorder=2)
            ax.errorbar(x, est, [[est - lo], [hi - est]], fmt="none", color="black", capsize=2,
                        linewidth=1, zorder=4)
            heights[code] = max(heights[code], hi)
            if code in VARIANTS:
                e1, l1, h1 = data.loc[(code + "-1", observable),
                                      ["estimate_percent", "lower_percent", "upper_percent"]]
                ax.bar(x + 0.02, e1, width - 0.04, facecolor="white", edgecolor="darkred",
                       linewidth=0.8, hatch="///", alpha=0.5, zorder=5)
                ax.errorbar(x + 0.02, e1, [[e1 - l1], [h1 - e1]], fmt="none", color="maroon",
                            capsize=2, linewidth=1, zorder=6)
                heights[code] = max(heights[code], h1)
    ax.axhline(10, color="r", linestyle="--", linewidth=1.5, zorder=3)
    high = max(max(heights.values()), 10)
    top_labels(ax, heights, 0.03 * high, fontsize=12)
    handles = [Patch(facecolor=c, edgecolor="grey", label=n) for n, c in zip(names, colors)]
    handles += [Patch(facecolor="white", edgecolor="darkred", hatch="///", alpha=0.5, label="0.1 M"),
                Line2D([], [], color="r", linestyle="--", label="10%")]
    ax.legend(handles=handles, loc="upper left", fontsize=10, ncol=len(handles), framealpha=0.9)
    ax.set_ylim(0, high * 1.4)
    ax.set_xlim(-0.5, N_MAIN - 0.5)
    ax.set_xticks(np.arange(N_MAIN), [])
    ax.set_xlabel("Side-chain analog", fontsize=14)
    ax.set_ylabel(ylabel, fontsize=13)
    ax.grid(axis="y", alpha=0.3, zorder=1)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    table = deviation_table(("phosphate", "chains", "water"))
    observables = ("phosphate_shape", "chains_shape", "water_shape")
    deviation_figure(table, observables, ("PO$_4$", "Chains", "Water"),
                     ("#e67e22", "#9b59b6", "#3498db"), "Density-profile\nshape deviation (%)", OUTPUT)
    for observable in observables:
        top = table.loc[table.loc[table.observable == observable, "estimate_percent"].idxmax()]
        print(f"{observable}: max {top.analog} {top.estimate_percent:.2f} +/- {top.se_percent:.2f} %")
    print("Saved", OUTPUT)


if __name__ == "__main__":
    main()
