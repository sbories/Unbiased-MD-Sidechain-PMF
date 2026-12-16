"""Figure S10 - Density-derived versus umbrella-sampling PMFs.

For CYS0, SER, TYR0, ASP-, LEU, TRP and ARG+: pooled-count PMF from the
unbiased 0.2 M simulations (blue), from the 0.1 M simulations when available
(orange; LEU 0.1 M is aligned on the bilayer minimum of the 0.2 M profile since
it barely visits bulk water) and the umbrella-sampling PMF (purple, dashed).
Bands: 68 % block-bootstrap percentile intervals (nine 200-ns blocks, 10 000
resamples) for density-derived PMFs; +/- SE over three blocks for US.
Membrane-partitioning analogs are computed relative to their bilayer minimum
(0-20 A) and shifted to bulk water (40-50 A) by -Delta.

Inputs : figures/data/distribution_data/total/<aa>[-1]/trajectory{1,2,3}.dat
         figures/data/distribution_data/raw_data_summary.dat (block depths; raw_data/<aa>/<aa>_contacts_<traj>.dat,
         unzipped from raw_data/<aa>.zip, is read only for analogs missing from it)
         figures/data/SUPP_umbrella_sampling/pmf/<aa>/pmf-us-<aa>.dat
Output : figures/plot/FigureS10.png
Run    : cd figures/scripts ; python FigureS10.py
"""
import os
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DIST_ROOT = ROOT / "figures" / "data" / "distribution_data"
RAW_DIR = DIST_ROOT / "raw_data"
US_DIR = ROOT / "figures" / "data" / "SUPP_umbrella_sampling" / "pmf"
SAVE_DIR = ROOT / "figures" / "plot"

# ------------------------------------------------------------------
# Counting helpers (from supp_files/method_script/4-pmf_calculation_counting/pmf-from-distribution.py)
# ------------------------------------------------------------------
n_trajectories = 3
n_batches = 3


def read_raw_summary(path):
    """residu, traj -> number of molecule-frames (rows) in the raw data."""
    table = {}
    if os.path.isfile(path):
        with open(path) as fh:
            next(fh)
            for line in fh:
                parts = line.split()
                if len(parts) >= 3:
                    table[(parts[0], int(parts[1]))] = int(parts[2])
    return table


def block_depth(analog, traj, raw_summary, raw_data_dir):
    """Number of molecule-frames in one 200 ns block (histogram total before normalisation)."""
    n_lines = raw_summary.get((analog, traj))
    if n_lines is None:
        # Only needed when the analog is missing from raw_data_summary.dat
        raw = os.path.join(raw_data_dir, analog, f"{analog}_contacts_{traj}.dat")
        if not os.path.isfile(raw):
            raise FileNotFoundError(
                f"{analog} traj {traj} is missing from raw_data_summary.dat and {raw} is not available: "
                f"unzip raw_data/{analog}.zip into raw_data/{analog}/ (or add the entry to raw_data_summary.dat).")
        with open(raw, "rb") as fh:
            n_lines = sum(1 for _ in fh) - 1
    if n_lines % n_batches:
        raise ValueError(f"{analog} traj {traj}: {n_lines} rows not divisible into {n_batches} blocks")
    return n_lines // n_batches


def density_to_counts(density, n_total, label):
    """Recover the integer histogram counts from a normalised histogram."""
    raw = np.asarray(density, dtype=float) * n_total
    counts = np.rint(raw)
    resid = np.max(np.abs(raw - counts))
    if resid > 0.45 or abs(counts.sum() - n_total) > 0.01 * n_total:
        print(f"WARNING: {label}: counts not recovered exactly "
              f"(max rounding residual {resid:.2f}, sum {counts.sum():.0f} vs N {n_total}).")
    return counts


def fold_counts(z, counts, z_pos):
    """Sum the +z and -z counts of the same |z| bin onto the z_pos grid."""
    sym = np.zeros(len(z_pos))
    idx = np.array([np.argmin(np.abs(z_pos - abs(zi))) for zi in z])
    np.add.at(sym, idx, counts)
    return sym


# ------------------------------------------------------------------
# Pooled-count PMFs (main-text Methods)
# ------------------------------------------------------------------
RAW_SUMMARY = read_raw_summary(str(DIST_ROOT / "raw_data_summary.dat"))

kT = 0.008314 * 303.15
WATER_WINDOW = (40.0, 50.0)
MEMBRANE_WINDOW = (0.0, 20.0)
MEMBRANE_REF = {"SCA", "SCV", "SCL", "SCI", "SCC", "SCM", "SCF", "SCY", "SCW"}
N_BOOT, SEED = 10000, 2025

LABELS = {
    "SCA": "ALA", "SCV": "VAL", "SCL": "LEU", "SCI": "ILE", "SCM": "MET", "SCC": "CYS$^0$",
    "SCS": "SER", "SCT": "THR", "SCN": "ASN", "SCQ": "GLN", "SCF": "PHE", "SCY": "TYR$^0$",
    "SCW": "TRP", "SCP": "PRO", "GLYD": "GLYD", "SCDN": "ASP$^0$", "SCEN": "GLU$^0$",
    "SCHE": "HSE$^0$", "SCHD": "HSD$^0$", "SCKN": "LYS$^0$", "SCRN": "ARG$^0$",
    "SCD": "ASP$^-$", "SCE": "GLU$^-$", "SCCM": "CYS$^-$", "SCYM": "TYR$^-$",
    "SCHP": "HSP$^+$", "SCK": "LYS$^+$", "SCR": "ARG$^+$",
}


def _G(N):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(N > 0, -kT * np.log(N), np.nan)


def block_counts(acid, mode="total"):
    """Folded |z| grid and exact integer counts of the 9 blocks, shape (9, K).

    `acid` may carry the '-1' suffix of the 0.1 M systems.
    """
    a = acid.lower()
    traj_data, all_abs_z = {}, set()
    for traj in range(1, n_trajectories + 1):
        arr = np.loadtxt(DIST_ROOT / mode / a / f"trajectory{traj}.dat", skiprows=1)
        traj_data[traj] = (arr[:, 0], arr[:, 1:])
        all_abs_z.update(np.abs(arr[:, 0]).tolist())
    z = np.array(sorted(all_abs_z))
    if z[-1] < 50:
        z = np.concatenate([z, np.arange(z[-1] + 1.0, 51.0, 1.0)])
    blocks = []
    for traj, (zz, dens) in traj_data.items():
        n_b = block_depth(a, traj, RAW_SUMMARY, str(RAW_DIR))
        for b in range(n_batches):
            c = density_to_counts(dens[:, b], n_b, f"{a} traj {traj} block {b + 1}")
            blocks.append(fold_counts(zz, c, z))
    return z, np.array(blocks)


def masks(z):
    w = (z >= WATER_WINDOW[0]) & (z <= WATER_WINDOW[1])
    m = (z >= MEMBRANE_WINDOW[0]) & (z <= MEMBRANE_WINDOW[1])
    return w, m


def profile_from_counts(z, N, membrane_ref):
    """Profile of pooled counts N (..., K) relative to its reference, and Delta.

    The water-referenced PMF is rel - Delta (Delta = 0 for water-referenced analogs).
    """
    w, m = masks(z)
    water = _G(N[..., w].mean(axis=-1))
    ref = _G(N[..., m].max(axis=-1)) if membrane_ref else water
    rel = _G(N) - np.asarray(ref)[..., None]
    delta = np.asarray(water - ref)
    return rel, delta


def pooled_pmf(acid, seed=SEED, n_boot=N_BOOT, mode="total", membrane_ref=None):
    """Pooled-count PMF referenced to bulk water with its 68 % bootstrap interval.

    Returns a DataFrame (z, mean, rel, err_lo, err_hi) restricted to bins
    populated in >= 2 blocks, and a dict with Delta and its 68 % interval.
    """
    base = acid.split("-")[0].upper()
    if membrane_ref is None:
        membrane_ref = base in MEMBRANE_REF
    z, counts = block_counts(acid, mode)
    n = counts.shape[0]
    idx = np.random.default_rng(seed).integers(0, n, size=(n_boot, n))
    N, Nb = counts.sum(axis=0), counts[idx].sum(axis=1)
    rel, delta = profile_from_counts(z, N, membrane_ref)
    rel_b, delta_b = profile_from_counts(z, Nb, membrane_ref)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        lo, hi = np.nanpercentile(rel_b, [16, 84], axis=0)
        d_lo, d_hi = np.nanpercentile(delta_b, [16, 84])
    keep = ((counts > 0).sum(axis=0) >= 2) & np.isfinite(rel)
    df = pd.DataFrame({"z": z, "mean": rel - delta, "rel": rel,
                       "err_lo": np.clip(rel - lo, 0, None),
                       "err_hi": np.clip(hi - rel, 0, None)})[keep].reset_index(drop=True)
    w, _ = masks(z)
    info = {"delta": float(delta), "delta_lo": float(d_lo), "delta_hi": float(d_hi),
            "n_w": int((counts[:, w].sum(axis=1) > 0).sum()), "membrane_ref": membrane_ref}
    return df, info


def align_min_to(df, target):
    """Shift `df` so that its bilayer minimum (|z| <= 20 A) equals that of `target`."""
    m1 = df.loc[df.z <= MEMBRANE_WINDOW[1], "rel"].min()
    m2 = target.loc[target.z <= MEMBRANE_WINDOW[1], "mean"].min()
    out = df.copy()
    out["mean"] = out["rel"] - m1 + m2
    return out


def draw_pmf(ax, df, color, label=None, lw=1.2, band=True, ls="-"):
    """Draw a PMF with its 68 % band; missing bins are not bridged."""
    grid = np.arange(0.5, 50.5, 1.0)
    df = df[df.z <= 50]
    s = pd.DataFrame(index=grid, columns=["y", "lo", "hi"], dtype=float)
    z = df.z.to_numpy()
    if np.allclose(z % 1, 0.5):
        s.loc[z, "y"] = df["mean"].to_numpy()
        s.loc[z, "lo"] = (df["mean"] - df.err_lo).to_numpy()
        s.loc[z, "hi"] = (df["mean"] + df.err_hi).to_numpy()
        z, y, lo, hi = grid, s.y.to_numpy(), s.lo.to_numpy(), s.hi.to_numpy()
    else:
        y = df["mean"].to_numpy()
        lo, hi = y - df.err_lo.to_numpy(), y + df.err_hi.to_numpy()
    ax.plot(z, y, color=color, lw=lw, label=label, ls=ls)
    if band:
        ax.fill_between(z, lo, hi, color=color, alpha=0.22, lw=0)


# ------------------------------------------------------------------
# Figure
# ------------------------------------------------------------------
KCAL = 4.184
C02, C01, CUS = "tab:blue", "tab:orange", "#8e44ad"
MIN_ALIGN_01 = {"SCL", "SCM", "SCI"}   # 0.1 M systems that barely visit bulk water (n_w <= 1)
US = ["SCC", "SCS", "SCY", "SCD", "SCL", "SCW", "SCR"]

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8})


def style(ax, title):
    for xv in (9.5, 19.5, 30.0):
        ax.axvline(xv, ls="--", lw=0.7, color="gray", alpha=0.7, zorder=0)
    ax.axhline(0, color="k", lw=0.5, alpha=0.5)
    ax.set_xlim(0, 38)
    ax.xaxis.set_major_locator(ticker.MultipleLocator(10))
    ax.grid(True, ls="--", alpha=0.4, lw=0.3)
    ax.set_title(title, fontweight="bold")


def finish(fig, axes, n, name):
    for ax in axes.ravel()[n:]:
        ax.set_visible(False)
    handles = {}
    for ax in axes.ravel()[:n]:
        for h, l in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(l, h)
    fig.legend(list(handles.values()), list(handles), loc="upper center",
               ncol=len(handles), frameon=False)
    fig.supxlabel("|z| (\u00c5)")
    fig.supylabel("PMF (kJ/mol)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(SAVE_DIR / f"{name}.png", dpi=400, bbox_inches="tight")
    plt.close(fig)


def pmf_01(code):
    """0.1 M profile and its info, aligned to 0.2 M when water is not sampled."""
    d2, _ = pooled_pmf(code)
    d1, info = pooled_pmf(code + "-1")
    if code in MIN_ALIGN_01:
        d1 = align_min_to(d1, d2)
        info["aligned"] = True
    return d1, info


def load_us(code):
    a = np.loadtxt(US_DIR / code.lower() / f"pmf-us-{code.lower()}.dat", comments="#")
    nblk = int(a[0, 3])
    return pd.DataFrame({"z": a[:, 0], "mean": a[:, 1] * KCAL,
                         "err_lo": a[:, 2] * KCAL, "err_hi": a[:, 2] * KCAL}), nblk


def main():
    fig, axes = plt.subplots(4, 2, figsize=(10, 10.5), sharex=True)
    for ax, code in zip(axes.ravel(), US):
        d2, _ = pooled_pmf(code)
        draw_pmf(ax, d2, C02, "Density-derived, 0.2 M")
        if (DIST_ROOT / "total" / f"{code.lower()}-1").is_dir():
            d1, _ = pmf_01(code)
            draw_pmf(ax, d1, C01, "Density-derived, 0.1 M")
        us, _ = load_us(code)
        draw_pmf(ax, us, CUS, "Umbrella sampling", ls="--")
        style(ax, LABELS[code])
    finish(fig, axes, len(US), "FigureS10")
    print(f"Written {SAVE_DIR / 'FigureS10.png'}")


if __name__ == "__main__":
    main()
