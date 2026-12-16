"""Figure 5 - Depth-dependent side-chain pKa profiles across the POPC bilayer.

pKa(z) = pH - dG(z) / (s kT ln 10), with dG(z) = PMF_charged(z) - PMF_neutral(z)
+ dG_w^exp, where dG_w^exp comes from the experimental aqueous pKa (Platzer et
al. 2014), pH = 7 and s = +1 (cationic) / -1 (anionic). Both PMFs are pooled-count
PMFs (nine 200-ns blocks, 0.2 M) referenced to bulk water (40 <= |z| <= 50 A);
CYS0 and TYR0 (membrane-partitioning analogs) are computed relative to their
bilayer minimum (0-20 A) and shifted to bulk water by -Delta. Error bars: 16th-84th
percentiles of 10 000 block resamples (each form resampled independently).
Depths where either form is empty or sampled in a single block are not shown.

Inputs : figures/data/distribution_data/total/<aa>/trajectory{1,2,3}.dat
         figures/data/distribution_data/raw_data_summary.dat (block depths; raw_data/<aa>/<aa>_contacts_<traj>.dat,
         unzipped from raw_data/<aa>.zip, is read only for analogs missing from it)
Output : figures/plot/Figure5.png
Run    : cd figures/scripts ; python Figure5.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "figures" / "data" / "distribution_data"
SAVE_DIR = ROOT / "figures" / "plot"

MODE = "total"
K_B, TEMPERATURE = 0.008314, 303.15          # PMF temperature
R, T_PKA, PH = 8.314e-3, 303.15, 7.0         # pKa conversion, same T as the PMFs
WATER_WINDOW = (40.0, 50.0)
MEMBRANE_WINDOW = (0.0, 20.0)
MEMBRANE_REF = {'SCA', 'SCV', 'SCL', 'SCI', 'SCC', 'SCM', 'SCF', 'SCY', 'SCW'}
GRID = np.arange(0.5, 50.0, 1.0)
N_BOOT, SEED = 10000, 2025
PAIRS = {"ARG": ("SCRN", "SCR", 1), "LYS": ("SCKN", "SCK", 1), "HIS": ("SCHE", "SCHP", 1),
         "ASP": ("SCDN", "SCD", -1), "GLU": ("SCEN", "SCE", -1), "CYS": ("SCC", "SCCM", -1),
         "TYR": ("SCY", "SCYM", -1)}             # name: (neutral, charged, charge of the charged form)
LIST_AA = ['ARG', 'LYS', 'TYR', 'CYS', 'HIS', 'GLU', 'ASP']
WATER = (GRID >= WATER_WINDOW[0]) & (GRID <= WATER_WINDOW[1])
MEMBRANE = (GRID >= MEMBRANE_WINDOW[0]) & (GRID <= MEMBRANE_WINDOW[1])


def read_summary(path):
    if path.is_file():
        return pd.read_csv(path, sep=r"\s+")
    return pd.DataFrame(columns=["residu", "traj", "n_lines"])


def sampling_depth(analog, trajectory, summary, data_dir):
    size = summary.loc[(summary.residu == analog) & (summary.traj == trajectory), "n_lines"]
    if size.empty:
        # Only needed when the analog is missing from raw_data_summary.dat
        raw_path = data_dir / "raw_data" / analog / f"{analog}_contacts_{trajectory}.dat"
        if not raw_path.is_file():
            raise FileNotFoundError(
                f"{analog} trajectory {trajectory} is missing from raw_data_summary.dat and {raw_path} is not "
                f"available: unzip raw_data/{analog}.zip into raw_data/{analog}/ (or add the entry to "
                f"raw_data_summary.dat).")
        with raw_path.open("rb") as fh:
            if not fh.readline().startswith(b"#"):
                raise ValueError(f"Expected a header in raw data: {raw_path}")
            n_lines = sum(1 for line in fh if line.strip())
    else:
        if len(size) != 1 or not np.isfinite(size.iloc[0]) or size.iloc[0] != int(size.iloc[0]):
            raise ValueError(f"Invalid sampling depth: {analog}, trajectory {trajectory}")
        n_lines = int(size.iloc[0])
    if n_lines <= 0 or n_lines % 3:
        raise ValueError(f"Invalid three-block sampling depth: {analog}, trajectory {trajectory}")
    return n_lines // 3


def signed_block_counts(analog, summary, data_dir):
    """Exact counts per block on the signed grid, split by leaflet.

    Returns plus, minus with shape (3 trajectories, 3 blocks, len(GRID)) for |z| < 50 A,
    and the molecule-frames per block (all native bins)."""
    plus = np.zeros((3, 3, len(GRID)))
    minus = np.zeros((3, 3, len(GRID)))
    depths = np.zeros(3)
    for t in (1, 2, 3):
        arr = np.loadtxt(data_dir / MODE / analog / f"trajectory{t}.dat", skiprows=1)
        if (arr.ndim != 2 or arr.shape[1] != 4 or not np.isfinite(arr).all()
                or (arr[:, 1:] < 0).any() or np.any(np.diff(arr[:, 0]) <= 0)):
            raise ValueError(f"Invalid distribution file: {analog}, trajectory {t}")
        depth = sampling_depth(analog, t, summary, data_dir)
        depths[t - 1] = depth
        z = arr[:, 0]
        keep = np.abs(z) < GRID[-1] + 0.5
        idx = np.searchsorted(GRID, np.abs(z[keep]))
        if np.any(idx >= len(GRID)) or not np.allclose(GRID[idx], np.abs(z[keep])):
            raise ValueError(f"{analog}: z bins are not centred on 0.5 + n A")
        side_plus = z[keep] > 0
        for b in range(3):
            unrounded = arr[:, b + 1] * depth
            counts = np.rint(unrounded)
            if np.max(np.abs(unrounded - counts)) > 0.45 or counts.sum() != depth:
                # 6-decimal normalized histograms can lose a few frames; tolerate <= 0.01% of the block.
                if np.max(np.abs(unrounded - counts)) > 0.5 or abs(counts.sum() - depth) > 1e-4 * depth:
                    raise ValueError(f"Cannot recover counts: {analog}, trajectory {t}, block {b + 1}")
                print(f"WARNING: {analog} trajectory {t} block {b + 1}: recovered {int(counts.sum())} of "
                      f"{int(depth)} molecule-frames (rounding of the stored histogram).")
            np.add.at(plus[t - 1, b], idx[side_plus], counts[keep][side_plus])
            np.add.at(minus[t - 1, b], idx[~side_plus], counts[keep][~side_plus])
    return plus, minus, depths


def pooled_pmf(counts, membrane_ref):
    """counts (..., 9, K) -> PMF referenced to bulk water.

    Water-referenced analogs: -kT ln[C(z) / <C>_40-50 A].
    MEMBRANE_REF analogs: -kT ln[C(z) / C_min] - Delta, with C_min the pooled count at the
    bilayer minimum (0-20 A) and Delta = -kT ln[<C>_40-50 A / C_min].
    +inf: empty bin, -inf: empty water, NaN: both empty."""
    pooled = counts.sum(axis=-2)
    water = pooled[..., WATER].mean(axis=-1, keepdims=True)
    ref = pooled[..., MEMBRANE].max(axis=-1, keepdims=True) if membrane_ref else water
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = -K_B * TEMPERATURE * np.log(pooled / ref)
        delta = -K_B * TEMPERATURE * np.log(water / ref) if membrane_ref else 0.0
        g = rel - delta
    g = np.where((pooled == 0) & (water > 0), np.inf, g)
    g = np.where((pooled > 0) & (water == 0), -np.inf, g)
    return np.where((pooled == 0) & (water == 0), np.nan, g)


def free_energy(pKa, charge):
    return -charge * R * T_PKA * np.log(10) * (pKa - PH)


def get_ref_per_acid(acid):
    """Free energy of (de)protonation in water at pH 7 (Platzer et al. 2014)."""
    neutrals = ['SCHE', 'SCHD', 'SCKN', 'SCRN', 'SCDN', 'SCEN', 'SCC', 'SCY']
    pKas = [6.45, 6.45, 10.34, 13.9, 3.86, 4.34, 8.49, 9.76]
    charges = [1, 1, 1, 1, -1, -1, -1, -1]
    return free_energy(pKas[neutrals.index(acid)], charges[neutrals.index(acid)]) if acid in neutrals else 0


def pKa_func(DG, charge):
    return -DG / (charge * R * T_PKA * np.log(10)) + PH


def main():
    summary_table = read_summary(DATA_DIR / "raw_data_summary.dat")

    blocks, idx = {}, {}
    for i, acid in enumerate(sorted({a for pair in PAIRS.values() for a in pair[:2]})):
        plus, minus, _ = signed_block_counts(acid.lower(), summary_table, DATA_DIR)
        blocks[acid] = (plus + minus).reshape(9, len(GRID))
        idx[acid] = np.random.default_rng([SEED, i]).integers(0, 9, size=(N_BOOT, 9))   # independent per analog

    def pmf(acid, sel=slice(None)):
        return pooled_pmf(blocks[acid][sel], acid in MEMBRANE_REF)

    curves = {}
    for name, (neutral, charged, charge) in PAIRS.items():
        correction = get_ref_per_acid(neutral)
        with np.errstate(invalid="ignore"):          # both forms unsampled: inf - inf -> NaN (excluded)
            dg = pmf(charged) - pmf(neutral) + correction
            dg_boot = pmf(charged, idx[charged]) - pmf(neutral, idx[neutral]) + correction
        pka, pka_boot = pKa_func(dg, charge), pKa_func(dg_boot, charge)
        lower = np.quantile(np.where(np.isnan(pka_boot), -np.inf, pka_boot), 0.16, axis=0, method="inverted_cdf")
        upper = np.quantile(np.where(np.isnan(pka_boot), np.inf, pka_boot), 0.84, axis=0, method="inverted_cdf")
        # Valid depth: both forms sampled in at least two different blocks (no empty bin, no single-block bin).
        blocks_with_counts = np.minimum((blocks[neutral] > 0).sum(axis=0), (blocks[charged] > 0).sum(axis=0))
        valid = (blocks_with_counts >= 2) & np.isfinite(pka)
        curves[name] = {"pka": pka, "lower": lower, "upper": upper, "valid": valid}
        print(f"{name}: valid from z = {GRID[valid].min():.1f} A; pKa there = {pka[valid][0]:.2f}; "
              f"bulk <pKa>_40-50 = {np.mean(pka[WATER & valid]):.2f}")

    color = plt.rcParams['axes.prop_cycle'].by_key()['color']
    fig = plt.figure(figsize=(4, 3))
    ax = plt.gca()
    for i, name in enumerate(LIST_AA):
        c = curves[name]
        v = c["valid"]
        yerr = np.vstack([c["pka"][v] - c["lower"][v], c["upper"][v] - c["pka"][v]])
        ax.errorbar(GRID[v], c["pka"][v], yerr=yerr, linewidth=1.5, color=color[i], elinewidth=0.4, capthick=0.4,
                    capsize=1)
        i_40 = int(np.argmin(np.abs(GRID - 40)))
        if v[i_40]:
            offset = -0.7 if name in ('ASP', 'TYR', 'CYS') else 0.2
            ax.text(35, c["pka"][i_40] + offset, name, weight="bold", color=color[i])
    for xv in [9.5, 19.5, 30]:
        ax.axvline(x=xv, linestyle='--', alpha=0.8, linewidth=1, color='gray', zorder=0)
    ax.yaxis.grid(True, which='major', linestyle='--', alpha=0.5, linewidth=0.3)
    for numeral, x_pos in [('I', 4.75), ('II', 14.5), ('III', 24.75), ('IV', 35)]:
        ax.text(x_pos, 1.03, numeral, transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=10)
    ax.set_xlim([0, 40])
    ax.set_ylim([3, 16])
    ax.set_xlabel(r'z ($\AA$)')
    ax.set_ylabel('pKa')
    SAVE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(SAVE_DIR / "Figure5.png", bbox_inches='tight', dpi=800)
    plt.close(fig)
    print(f"Written {SAVE_DIR / 'Figure5.png'}")


if __name__ == "__main__":
    main()
