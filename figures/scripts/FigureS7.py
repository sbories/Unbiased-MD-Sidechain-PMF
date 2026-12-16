"""Figure S7 - Time evolution of depth-resolved populations for selected analogs.

LEU, CYS0, SER, TYR0, ARG+ and ASP- over the full 0-1000 ns of each of the
three independent simulations. For every 1-ns bin, the mean number of analog
molecules (out of 26) whose folded depth |z| lies in Region I (|z| < 9.5 A),
II (9.5-19.5 A), III (19.5-30 A) or IV (30-40 A) is shown per replica
(colour: region, linestyle: replica); molecules with |z| >= 40 A only enter
the denominator. Black lines are 50-ns backward-looking rolling means of the
three replicas pooled (plotted at the window centre). The dashed vertical line
at 400 ns separates equilibration (0-400 ns) and production (400-1000 ns).

Inputs : figures/data/SUPP_convergence/FigureS7_depth_populations.csv
         (compact per-ns region counts; see its '#' header for provenance)
Output : figures/plot/FigureS7.png (600 dpi)
Run    : python FigureS7.py   (from figures/scripts)

Rebuilding the compact table (only needed once, requires the local-only
per-nanosecond section files of the first 400 ns, which are not distributed):
    python FigureS7.py --rebuild-data --first-ns <dir> --frame-num <dir>
where <first-ns>/<code>/<code>_contacts_<r>.dat are the contact files of the
first 400 ns and <frame-num>/<code>/traj<r>.dat give the number of frames per
1-ns section. The 400-1000 ns part is read from
figures/data/distribution_data/raw_data/<code>/<code>_contacts_<r>.dat.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
RAW_DATA_DIR = ROOT / "figures" / "data" / "distribution_data" / "raw_data"
COUNTS_CSV = ROOT / "figures" / "data" / "SUPP_convergence" / "FigureS7_depth_populations.csv"
OUTPUT = ROOT / "figures" / "plot" / "FigureS7.png"

ANALOGS = {"scl": "LEU", "scc": "CYS", "scs": "SER", "scy": "TYR", "scr": "ARG$^+$", "scd": "ASP$^-$"}
REPLICAS = (1, 2, 3)
Z_LABELS = ("I: 0-9.5 A", "II: 9.5-19.5 A", "III: 19.5-30 A", "IV: 30-40 A")
REGION_COLUMNS = ("n_I", "n_II", "n_III", "n_IV")
Z_COLORS = ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")
TRAJ_STYLES = {1: "-", 2: "--", 3: ":"}
WINDOW_NS = 50
DURATION_FIRST_NS = 400
DURATION_TOTAL_NS = 1000
FRAME_NS_RAW = 0.01
MOLECULES_PER_SYSTEM = 26
CHUNK_ROWS = 250_000
RAW_ALPHA = 0.50
ROLLING_LINEWIDTH = 0.6


# --------------------------------------------------------------------------
# One-off derivation of the compact table (run only with --rebuild-data)
# --------------------------------------------------------------------------
CSV_HEADER = """\
# FigureS7_depth_populations.csv - per-nanosecond depth-region counts used by FigureS7.py
# Derived once with: python FigureS7.py --rebuild-data --first-ns <dir> --frame-num <dir>
# Sources (per analog code and replica r):
#   0-400 ns   : <first-ns>/<code>/<code>_contacts_<r>.dat (local-only, not distributed);
#                frame -> 1-ns section from <frame-num>/<code>/traj<r>.dat (section i, 1-based,
#                covers [i-1, i) ns and contains n_frames consecutive frames)
#   400-1000 ns: figures/data/distribution_data/raw_data/<code>/<code>_contacts_<r>.dat,
#                t = 400 + 0.01 * frame ns (100 frames per ns)
# Each contact-file row is one molecule (26 per frame) with its z coordinate (column 5, read as float32);
# the folded depth |z| is assigned to Region I (|z| < 9.5 A), II (9.5 <= |z| < 19.5), III (19.5 <= |z| < 30)
# or IV (30 <= |z| < 40). Rows with |z| >= 40 A count only in n_total.
# Columns: analog (code), replica (1-3), ns_bin (bin covers [ns_bin, ns_bin + 1) ns, 0-999),
#   n_I..n_IV = molecule-frame rows in each region, n_total = all molecule-frame rows in the bin.
# Mean residue count in region R for a bin = 26 * n_R / n_total (FigureS7.py).
"""


def _accumulate(region_sum, rows_ns, bin_ns, depth):
    inside = (bin_ns >= 0) & (bin_ns < region_sum.shape[0])
    if not inside.all():
        bin_ns = bin_ns[inside]
        depth = depth[inside]
    np.add.at(rows_ns, bin_ns, 1)
    region = np.select([depth < 9.5, depth < 19.5, depth < 30.0, depth < 40.0],
                       [0, 1, 2, 3], default=-1)
    keep = region >= 0
    np.add.at(region_sum, (bin_ns[keep], region[keep]), 1)


def _process_replica(code, replica, first_ns_dir, frame_num_dir):
    region_sum = np.zeros((DURATION_TOTAL_NS, len(Z_LABELS)), dtype=np.int64)
    rows_ns = np.zeros(DURATION_TOTAL_NS, dtype=np.int64)
    contacts_first = first_ns_dir / code / f"{code}_contacts_{replica}.dat"
    fn_path = frame_num_dir / code / f"traj{replica}.dat"
    if contacts_first.is_file() and fn_path.is_file():
        fn = pd.read_csv(fn_path, sep=r"\s+", comment="#", names=["section", "n_frames"])
        frame_to_section = np.repeat(fn["section"].to_numpy(dtype=np.int64),
                                     fn["n_frames"].to_numpy(dtype=np.int64))
        for chunk in pd.read_csv(contacts_first, sep=r"\s+", skiprows=1, usecols=[0, 4],
                                 names=["frame", "z"], dtype={"frame": "int32", "z": "float32"},
                                 chunksize=CHUNK_ROWS):
            frame = chunk["frame"].to_numpy()
            depth = np.abs(chunk["z"].to_numpy())
            in_range = frame < frame_to_section.size
            if not in_range.all():
                frame = frame[in_range]
                depth = depth[in_range]
            _accumulate(region_sum, rows_ns, frame_to_section[frame] - 1, depth)
    else:
        print(f"  warning: first-ns data missing for {code} replica {replica}")
    contacts_raw = RAW_DATA_DIR / code / f"{code}_contacts_{replica}.dat"
    if contacts_raw.is_file():
        for chunk in pd.read_csv(contacts_raw, sep=r"\s+", comment="#", skiprows=1, usecols=[0, 4],
                                 names=["frame", "z"], dtype={"frame": "int32", "z": "float32"},
                                 chunksize=CHUNK_ROWS):
            frame = chunk["frame"].to_numpy()
            depth = np.abs(chunk["z"].to_numpy())
            time_ns = DURATION_FIRST_NS + frame * FRAME_NS_RAW
            _accumulate(region_sum, rows_ns, np.floor(time_ns).astype(int), depth)
    else:
        print(f"  warning: raw data missing for {code} replica {replica}")
    return region_sum, rows_ns


def rebuild_data(first_ns_dir, frame_num_dir, out_csv=COUNTS_CSV):
    tables = []
    for code in ANALOGS:
        for replica in REPLICAS:
            print(f"  {code} replica {replica}")
            region_sum, rows_ns = _process_replica(code, replica, first_ns_dir, frame_num_dir)
            df = pd.DataFrame(region_sum, columns=list(REGION_COLUMNS))
            df.insert(0, "ns_bin", np.arange(DURATION_TOTAL_NS))
            df.insert(0, "replica", replica)
            df.insert(0, "analog", code)
            df["n_total"] = rows_ns
            tables.append(df)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        fh.write(CSV_HEADER)
        pd.concat(tables, ignore_index=True).to_csv(fh, index=False, lineterminator="\n")
    print(f"Wrote {out_csv}")


# --------------------------------------------------------------------------
# Figure (default: reads only the compact table)
# --------------------------------------------------------------------------
def load_counts(csv_path=COUNTS_CSV):
    df = pd.read_csv(csv_path, comment="#")
    data = {}
    for code in ANALOGS:
        data[code] = {}
        for replica in REPLICAS:
            sub = df[(df["analog"] == code) & (df["replica"] == replica)].sort_values("ns_bin")
            data[code][replica] = {
                "region_sum": sub[list(REGION_COLUMNS)].to_numpy(dtype=np.int64),
                "rows_ns": sub["n_total"].to_numpy(dtype=np.int64),
            }
    return data


def per_ns_counts(region_sum, rows_ns):
    with np.errstate(invalid="ignore", divide="ignore"):
        return MOLECULES_PER_SYSTEM * region_sum / np.where(rows_ns[:, None] > 0, rows_ns[:, None], np.nan)


def rolling_mean_curve(per_ns, window_ns):
    return pd.DataFrame(per_ns).rolling(window_ns, min_periods=window_ns).mean().to_numpy()


def build_figure(analog_data):
    time_ns_edges = np.arange(1, DURATION_TOTAL_NS + 1, dtype=float)
    time_ns_centered = time_ns_edges - WINDOW_NS / 2

    n_rows, n_cols = 3, 2
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(12, 2.2 * n_rows), sharex=True,
                             gridspec_kw={"hspace": 0.35, "wspace": 0.20})
    for ax, (code, label) in zip(axes.flatten(), ANALOGS.items()):
        replicas = analog_data[code]
        for replica in REPLICAS:
            per_ns = per_ns_counts(replicas[replica]["region_sum"], replicas[replica]["rows_ns"])
            for k in range(len(Z_LABELS)):
                ax.plot(time_ns_edges, per_ns[:, k], linestyle=TRAJ_STYLES[replica],
                        color=Z_COLORS[k], linewidth=0.9, alpha=RAW_ALPHA)
        pooled_region_sum = sum(replicas[r]["region_sum"] for r in REPLICAS)
        pooled_rows_ns = sum(replicas[r]["rows_ns"] for r in REPLICAS)
        pooled_curve = rolling_mean_curve(per_ns_counts(pooled_region_sum, pooled_rows_ns), WINDOW_NS)
        for k in range(len(Z_LABELS)):
            ax.plot(time_ns_centered, pooled_curve[:, k], color="black", linewidth=ROLLING_LINEWIDTH)
        ax.axvline(x=DURATION_FIRST_NS, color="black", linestyle="--", lw=0.5, alpha=0.4)
        ax.set_xlim(0, DURATION_TOTAL_NS)
        ax.set_title(label, fontsize=10, fontweight="bold")
        ax.grid(True, which="major", linestyle="--", alpha=0.4, linewidth=0.3)
        ax.tick_params(axis="both", labelsize=8)

    region_lines = [Line2D([0], [0], color=Z_COLORS[i], lw=1.8) for i in range(len(Z_LABELS))]
    traj_lines = [Line2D([0], [0], color="grey", linestyle=TRAJ_STYLES[t], lw=1.5) for t in REPLICAS]
    mean_handles = [Line2D([0], [0], color="black", lw=ROLLING_LINEWIDTH)]
    mean_labels = [f"{WINDOW_NS} ns rolling mean (3 replicas pooled)"]
    fig.legend(region_lines + traj_lines + mean_handles,
               list(Z_LABELS) + [f"Traj {t} (raw)" for t in REPLICAS] + mean_labels,
               fontsize=9, ncol=len(Z_LABELS), loc="upper center", bbox_to_anchor=(0.5, 1.00),
               frameon=True, fancybox=False, edgecolor="black", borderpad=0.6,
               columnspacing=1.4, handlelength=2.2)
    fig.text(0.5, 0.02, "Time (ns)", ha="center", fontsize=11)
    fig.text(0.06, 0.5, "Mean residue count", va="center", rotation="vertical", fontsize=11)
    plt.tight_layout(rect=[0.04, 0.03, 1, 0.91])
    return fig


def main():
    parser = argparse.ArgumentParser(description="Figure S7 (depth-resolved populations vs time).")
    parser.add_argument("--rebuild-data", action="store_true",
                        help="rebuild the compact CSV from the local-only first-400-ns files")
    parser.add_argument("--first-ns", type=Path, help="directory with <code>/<code>_contacts_<r>.dat (0-400 ns)")
    parser.add_argument("--frame-num", type=Path, help="directory with <code>/traj<r>.dat (frames per ns)")
    args = parser.parse_args()

    if args.rebuild_data:
        if args.first_ns is None or args.frame_num is None:
            parser.error("--rebuild-data requires --first-ns and --frame-num")
        rebuild_data(args.first_ns, args.frame_num)

    fig = build_figure(load_counts())
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=600, bbox_inches="tight")
    print(f"Saved {OUTPUT}")


if __name__ == "__main__":
    main()
