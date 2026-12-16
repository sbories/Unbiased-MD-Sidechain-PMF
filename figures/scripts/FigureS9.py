"""Figure S9 - Autocorrelation of analog positions.

For each analog, replica and molecule, the folded depth |z|(t) over the
production window (400-1000 ns) is sampled every 0.1 ns, its mean is
subtracted and its normalized autocorrelation function (ACF) is computed by
FFT; ACFs are averaged over the molecules of each trajectory (molecules with
zero variance skipped), then over the three independent trajectories (band:
SE over trajectories). Panels group analogs by residue class; dotted line:
C = 1/e, dashed line: 200-ns block length. A per-analog summary (integrated
autocorrelation time, Sokal window c = 5; lags where C < 1/e and C < 0.1) is
printed to the console.

Inputs : figures/data/distribution_data/raw_data/<aa>/<aa>_contacts_<r>.dat
Output : figures/plot/FigureS9.png (400 dpi)
Run    : python FigureS9.py   (from figures/scripts)
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / "figures" / "data" / "distribution_data" / "raw_data"
OUTPUT = ROOT / "figures" / "plot" / "FigureS9.png"

LABELS = {
    "SCA": "ALA", "SCV": "VAL", "SCL": "LEU", "SCI": "ILE", "SCM": "MET", "SCC": "CYS$^0$",
    "SCS": "SER", "SCT": "THR", "SCN": "ASN", "SCQ": "GLN", "SCF": "PHE", "SCY": "TYR$^0$",
    "SCW": "TRP", "SCP": "PRO", "GLYD": "GLYD", "SCDN": "ASP$^0$", "SCEN": "GLU$^0$",
    "SCHE": "HSE$^0$", "SCHD": "HSD$^0$", "SCKN": "LYS$^0$", "SCRN": "ARG$^0$",
    "SCD": "ASP$^-$", "SCE": "GLU$^-$", "SCCM": "CYS$^-$", "SCYM": "TYR$^-$",
    "SCHP": "HSP$^+$", "SCK": "LYS$^+$", "SCR": "ARG$^+$",
}
GROUPS = [
    ("Aliphatic and sulfur-containing", ["SCA", "SCV", "SCL", "SCI", "SCM", "SCC"]),
    ("Polar", ["SCS", "SCT", "SCN", "SCQ"]),
    ("Aromatic", ["SCF", "SCY", "SCW"]),
    ("Backbone-related", ["SCP", "GLYD"]),
    ("Neutral titratable", ["SCDN", "SCEN", "SCHE", "SCHD", "SCKN", "SCRN"]),
    ("Charged", ["SCD", "SCE", "SCCM", "SCYM", "SCHP", "SCK", "SCR"]),
]

DT = 0.1                 # ns between retained samples
STRIDE = 10              # raw frames are 0.01 ns apart
MAXLAG = 3000            # 300 ns


def acf_replica(code, replica):
    """Sum over molecules of the normalized ACF of |z|, and number of molecules."""
    df = pd.read_csv(RAW_DIR / code / f"{code}_contacts_{replica}.dat", sep=r"\s+",
                     usecols=["#frame", "resid", "z"])
    df = df[df["#frame"] % STRIDE == 0]
    acf_sum, n = np.zeros(MAXLAG + 1), 0
    for _, g in df.groupby("resid"):
        x = np.abs(g.sort_values("#frame")["z"].to_numpy(float))
        x = x - x.mean()
        if x.std() == 0:
            continue
        f = np.fft.rfft(x, 2 * len(x))
        a = np.fft.irfft(f * np.conj(f))[: MAXLAG + 1]
        acf_sum += a / a[0]
        n += 1
    return acf_sum, n


def tau_int(acf, c=5.0):
    tau = 0.5
    for m in range(1, len(acf)):
        tau += acf[m]
        if m >= c * tau:
            break
    return tau * DT


def main():
    jobs = [(c.lower(), r) for c in LABELS for r in (1, 2, 3)]
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = dict(zip(jobs, ex.map(acf_replica, *zip(*jobs))))

    acfs, rows = {}, []
    lag = np.arange(MAXLAG + 1) * DT
    for code in LABELS:
        per_traj = np.array([res[(code.lower(), r)][0] / res[(code.lower(), r)][1] for r in (1, 2, 3)])
        acf = per_traj.mean(axis=0)
        se = per_traj.std(axis=0, ddof=1) / np.sqrt(3)
        acfs[code] = (acf, se)
        taus = np.array([tau_int(a) for a in per_traj])
        below = lambda v: float(lag[np.argmax(acf < v)]) if (acf < v).any() else np.nan
        rows.append({"analog": LABELS[code],
                     "n_molecules": sum(res[(code.lower(), r)][1] for r in (1, 2, 3)),
                     "tau_int_ns": tau_int(acf), "tau_int_traj_mean_ns": taus.mean(),
                     "tau_int_traj_se_ns": taus.std(ddof=1) / np.sqrt(3),
                     "lag_1_over_e_ns": below(np.exp(-1)), "lag_0.1_ns": below(0.1),
                     "acf_200ns": acf[2000], "acf_200ns_se": se[2000]})
    print(pd.DataFrame(rows).round(3).to_string(index=False))

    plt.rcParams.update({"font.size": 9})
    fig, axes = plt.subplots(3, 2, figsize=(10, 9), sharex=True, sharey=True)
    for ax, (title, members) in zip(axes.ravel(), GROUPS):
        for code in members:
            mean, se = acfs[code]
            line, = ax.plot(lag, mean, lw=1.2, label=LABELS[code])
            ax.fill_between(lag, mean - se, mean + se, color=line.get_color(), alpha=0.2, lw=0)
        ax.axhline(0, color="k", lw=0.5)
        ax.axhline(np.exp(-1), color="gray", ls=":", lw=0.8)
        ax.axvline(200, color="gray", ls="--", lw=0.8)
        ax.set_xlim(0, 300)
        ax.set_title(title, fontweight="bold")
        ax.grid(alpha=0.3, ls="--", lw=0.3)
        ax.legend(fontsize=7, ncol=2, frameon=False, loc="upper right")
    fig.supxlabel("Lag (ns)")
    fig.supylabel(r"Autocorrelation function of $|z|$")
    fig.tight_layout()
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=400, bbox_inches="tight")
    print(f"Saved {OUTPUT}")


if __name__ == "__main__":
    main()
