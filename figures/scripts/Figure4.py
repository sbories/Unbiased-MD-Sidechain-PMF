"""Figure 4 - Pooled-count PMFs of analogs with different protonation states.

Rows: CYS0/CYS-, TYR0/TYR-, ASP-/ASP0, GLU-/GLU0, LYS+/LYS0, ARG+/ARG0 and
HSE0/HSD0/HSP+. PMFs are referenced to zero in bulk water (40 <= |z| <= 50 A);
CYS0 and TYR0 are computed relative to their bilayer minimum (0-20 A) and
shifted to bulk water by -Delta. HSP+, LYS0, ARG0, ASP0, GLU0, CYS- and TYR- are
shifted by the free energy of (de)protonation in water at pH 7 from the
experimental aqueous pKa (Platzer et al. 2014). Error bars: 68 % block-bootstrap
percentile intervals (nine 200-ns blocks, 10 000 resamples).

Inputs : figures/data/distribution_data/total/<aa>/trajectory{1,2,3}.dat
         figures/data/distribution_data/raw_data_summary.dat (block depths; raw_data/<aa>/<aa>_contacts_<traj>.dat,
         unzipped from raw_data/<aa>.zip, is read only for analogs missing from it)
Output : figures/plot/Figure4.png
Run    : cd figures/scripts ; python Figure4.py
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
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parents[2]
DIST_ROOT = ROOT / "figures" / "data" / "distribution_data"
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
# Pooled-count PMFs, as described in Methods (Potentials of Mean Force)
# ------------------------------------------------------------------
RAW_SUMMARY = read_raw_summary(str(DIST_ROOT / "raw_data_summary.dat"))

kT = 0.008314 * 303.15          # kJ/mol
WATER_WINDOW = (40.0, 50.0)     # bulk-water reference window
MEMBRANE_WINDOW = (0.0, 20.0)   # bilayer-minimum reference window
# Analogs that rarely visit bulk water: referenced to their bilayer minimum, then shifted by -Delta
MEMBRANE_REF = {'SCA', 'SCV', 'SCL', 'SCI', 'SCC', 'SCM', 'SCF', 'SCY', 'SCW'}
N_BOOT, SEED = 10000, 2025


def block_counts(acid, mode='total'):
    """Folded |z| grid and exact integer counts of the 9 blocks, shape (9, K)."""
    a = acid.lower()
    traj_data, all_abs_z = {}, set()
    for traj in range(1, n_trajectories + 1):
        arr = np.loadtxt(DIST_ROOT / mode / a / f'trajectory{traj}.dat', skiprows=1)
        traj_data[traj] = (arr[:, 0], arr[:, 1:])
        all_abs_z.update(np.abs(arr[:, 0]).tolist())
    z = np.array(sorted(all_abs_z))
    if z[-1] < 50:
        z = np.concatenate([z, np.arange(z[-1] + 1.0, 51.0, 1.0)])
    blocks = []
    for traj, (zz, dens) in traj_data.items():
        n_b = block_depth(a, traj, RAW_SUMMARY, str(DIST_ROOT / 'raw_data'))
        for b in range(n_batches):
            c = density_to_counts(dens[:, b], n_b, f'{a} traj {traj} block {b + 1}')
            blocks.append(fold_counts(zz, c, z))
    return z, np.array(blocks)


def _G(N):
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(N > 0, -kT * np.log(N), np.nan)


def pooled_pmf(acid):
    """
    Pooled-count PMF referenced to zero in bulk water, with its 68 % block-bootstrap interval.
    Water-referenced analogs: PMF = -kT ln[N(z)/<N>_w]; the interval includes the water-level uncertainty.
    MEMBRANE_REF analogs: PMF = -kT ln[N(z)/N_min] - Delta; the interval is bin-wise, relative to the
    bilayer minimum. Bins populated in fewer than two blocks are excluded.
    """
    z, counts = block_counts(acid)
    n = counts.shape[0]
    idx = np.random.default_rng(SEED).integers(0, n, size=(N_BOOT, n))
    N, Nb = counts.sum(axis=0), counts[idx].sum(axis=1)
    w = (z >= WATER_WINDOW[0]) & (z <= WATER_WINDOW[1])
    m = (z >= MEMBRANE_WINDOW[0]) & (z <= MEMBRANE_WINDOW[1])
    water = lambda M: _G(M[..., w].mean(axis=-1))
    ref = (lambda M: _G(M[..., m].max(axis=-1))) if acid in MEMBRANE_REF else water
    rel, rel_b = _G(N) - ref(N), _G(Nb) - ref(Nb)[:, None]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        lo, hi = np.nanpercentile(rel_b, [16, 84], axis=0)
    delta = water(N) - ref(N)  # 0 for water-referenced analogs
    keep = ((counts > 0).sum(axis=0) >= 2) & np.isfinite(rel)
    df = pd.DataFrame({'z': z, 'mean': rel - delta,
                       'err_lo': np.clip(rel - lo, 0, None), 'err_hi': np.clip(hi - rel, 0, None)})[keep]
    return df.reset_index(drop=True)


def free_energy(pKa, charge):
    R = 8.314 * 10**(-3)  # kJ/mol.K
    T = 303.15  # K
    pH = 7.0
    return -charge * R * T * np.log(10) * (pKa - pH)


def get_ref_per_acid(acid):
    # Platzer et al. (2014) pKa: ARG 13.9, LYS 10.34, ASP 3.86, GLU 4.34, HIS 6.45, CYS 8.49, TYR 9.76
    neutrals = ['SCHP', 'SCKN', 'SCRN', 'SCDN', 'SCEN', 'SCCM', 'SCYM']
    pKas = [6.45, 10.34, 13.9, 3.86, 4.34, 8.49, 9.76]
    charges = [1, -1, -1, 1, 1, -1, -1]
    if acid in neutrals:
        return free_energy(pKas[neutrals.index(acid)], charges[neutrals.index(acid)])
    return 0


# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
plt.rcParams.update({
    'font.size': 7,
    'axes.labelsize': 7,
    'axes.titlesize': 7,
    'xtick.labelsize': 6,
    'ytick.labelsize': 6,
    'legend.fontsize': 5,
    'lines.linewidth': 0.8,
    'axes.linewidth': 0.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.major.size': 2,
    'ytick.major.size': 2,
    'errorbar.capsize': 1,
})

fig_width = 8.26 / 2.54  # 8.26 cm in inches
custom_vgrid = [9.5, 19.5, 30]


def plot_combined_graphs(acid_list, label_list, name, height_per_unit=0.03, x_grid_interval=10, y_grid_interval=10):
    """Stacked PMF panels sharing the same y scale (inches per kJ/mol)."""
    n_plots = len(acid_list)

    y_limits = []
    for group_labels in label_list:
        if 'TYR$^0$' in group_labels:
            y_limits.append((-18, 42))
        elif 'LYS$^0$' in group_labels:
            y_limits.append((-6, 35))
        elif 'CYS$^0$' in group_labels:
            y_limits.append((-13, 41))
        elif 'ASP$^0$' in group_labels:
            y_limits.append((-3, 35))
        elif 'GLU$^0$' in group_labels:
            y_limits.append((-3, 33))
        elif 'HSP$^+$' in group_labels:
            y_limits.append((-3, 34))
        elif 'ARG$^0$' in group_labels:
            y_limits.append((-8, 68))
        else:
            y_limits.append((-25, 25))

    height_ratios = [(ymax - ymin) * height_per_unit for ymin, ymax in y_limits]
    total_height = sum(height_ratios) + 0.5

    fig = plt.figure(figsize=(fig_width, total_height))
    gs = GridSpec(n_plots, 1, figure=fig, height_ratios=height_ratios, hspace=0)
    plot_axes = [fig.add_subplot(gs[i, 0]) for i in range(n_plots)]

    for idx, (ax, group_acids, group_labels) in enumerate(zip(plot_axes, acid_list, label_list)):
        for acid, label in zip(group_acids, group_labels):
            data = pooled_pmf(acid)
            x, y = data['z'], data['mean'] + get_ref_per_acid(acid)
            e = [data['err_lo'], data['err_hi']]
            ax.errorbar(x, y, e, label=label, lw=0.8, capsize=1, capthick=0.4, elinewidth=0.4)

        for spine in ax.spines.values():
            spine.set_linewidth(0.5)
        ax.xaxis.set_major_locator(ticker.MultipleLocator(x_grid_interval))
        ax.yaxis.set_major_locator(ticker.MultipleLocator(y_grid_interval))
        for xv in custom_vgrid:
            ax.axvline(x=xv, linestyle='--', alpha=0.8, linewidth=0.8, color='gray', zorder=0)
        ax.yaxis.grid(True, which='major', linestyle='--', alpha=0.5, linewidth=0.3)
        ax.set_xlim(0, 35)
        ax.set_ylim(y_limits[idx])
        ax.legend(loc='upper right', ncols=len(group_labels), fontsize=6,
                  frameon=True, facecolor='white', edgecolor='none',
                  handlelength=1.5, handletextpad=0.4, columnspacing=1.0)
        ax.tick_params(axis='both', which='major', pad=2)
        if idx < n_plots - 1:
            ax.tick_params(labelbottom=False)

    for numeral, x_pos in [('I', 4.75), ('II', 14.5), ('III', 24.75), ('IV', 32.5)]:
        plot_axes[0].text(x_pos, 1.02, numeral, transform=plot_axes[0].get_xaxis_transform(),
                          ha='center', va='bottom', fontsize=7, fontweight='normal')

    plot_axes[-1].set_xlabel("z (\u00c5)")
    fig.text(0.02, 0.5, "PMF (kJ/mol)", va='center', rotation='vertical')

    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(SAVE_DIR / f'{name}.png', bbox_inches='tight', dpi=600)
    plt.close(fig)


groups = [['SCC', 'SCCM'], ['SCY', 'SCYM'], ['SCD', 'SCDN'], ['SCE', 'SCEN'],
          ['SCK', 'SCKN'], ['SCR', 'SCRN'], ['SCHE', 'SCHD', 'SCHP']]
labels = [['CYS$^0$', 'CYS$^-$'], ['TYR$^0$', 'TYR$^-$'], ['ASP$^-$', 'ASP$^0$'], ['GLU$^-$', 'GLU$^0$'],
          ['LYS$^+$', 'LYS$^0$'], ['ARG$^+$', 'ARG$^0$'], ['HSE$^0$', 'HSD$^0$', 'HSP$^+$']]

if __name__ == "__main__":
    plot_combined_graphs(groups, labels, 'Figure4', height_per_unit=0.025)
    print(f"Written {SAVE_DIR / 'Figure4.png'}")
