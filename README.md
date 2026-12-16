# Unbiased-MD-Sidechain-PMF

Data, simulation inputs and analysis scripts supporting the article:

> S. Bories and P. Lagüe, *Amino Acid Insertion Energetics in a POPC Bilayer from Unbiased Molecular Dynamics* (2026).

If you use these data or scripts, please cite the article above.

The complete molecular dynamics trajectories (three 1 µs replicas for each of the 37 systems) are archived on institutional computing resources and are available from the authors upon reasonable request. Everything needed to reproduce the figures and tables of the article from the extracted distributions is included here.

---

## Repository layout

```
figures/
  data/        source data for every figure and supplementary table
  scripts/     one script per plotted figure (FigureN.py, FigureSN.py) and PyMOL scripts
  plot/        figures produced by the scripts
  draw/        hand-assembled figures (Figures 1, 2, S8, S14, S15, TOC graphic) and their sources
  submitted/   figures exactly as submitted with the article (reference copies)
supp_files/
  input_systems/    initial PSF/PDB of every system (one folder per analog, plus pure POPC)
  output_systems/   final frames of every system
  parameter_files/  CHARMM and NAMD topology/parameter files (lipids and side-chain analogs)
  popc/             pure-POPC reference distributions and PMFs
  method_script/    simulation and analysis pipeline (see method_script/readme.md)
```

Analog codes: `sc<x>` is the side chain of residue `<x>` (one-letter code), e.g. `scl` = LEU; `glyd` = glycine dipeptide. Suffixes: `m` deprotonated (CYS⁻, TYR⁻), `n` neutral (ASP⁰, GLU⁰, LYS⁰, ARG⁰), `hd`/`he`/`hp` for HSD⁰/HSE⁰/HSP⁺. The suffix `-1` denotes the systems at 0.1 M (13 analog molecules) instead of 0.2 M (26 molecules).

---

## Raw data archives

The per-frame raw data are stored as zip archives (each below 100 MiB):

- `figures/data/distribution_data/raw_data/<aa>.zip`: per-frame analog positions and inter-analog contact counts (`<aa>_contacts_{1,2,3}.dat`).
- `figures/data/aromatics_orientation/raw_data/total/<AA>/atom_coordinates/traj<n>_<window>.zip`: ring-atom coordinates of PHE, TYR⁰ and TRP for each 200 ns window.
- `figures/data/aromatics_orientation/raw_data/total/<AA>/vector_orientations*.zip`: per-trajectory ring orientations.

Extract each archive in place (it recreates the `<aa>/`, `traj<n>/` or `vector_orientations/` folder next to it), for example:

```
cd figures/data/distribution_data/raw_data
for f in *.zip; do unzip -n "$f"; done
```

The block sizes of every system are listed in `figures/data/distribution_data/raw_data_summary.dat`, so the PMF figures (3, 4, 5, S10–S13) run without extracting the archives. Figures S9 and S16 read the per-frame data and require `distribution_data/raw_data/` to be extracted.

---

## Figures

Run each script from `figures/scripts/` (`python FigureN.py`). Outputs are written to `figures/plot/`, except Figure 2, whose density-profile panel is written to `figures/draw/Figure1-2/` and assembled by hand.

| Figure | Script | Main inputs (`figures/data/`) |
| --- | --- | --- |
| 1 | — (drawn, `draw/Figure-1-2.pages`) | — |
| 2 | `Figure2.py` (panel b) + `Pymol_scripts/Figure2/` | `densityProfile-popc/` |
| 3 | `Figure3.py` | `distribution_data/total/`, `raw_data_summary.dat` |
| 4 | `Figure4.py` | `distribution_data/total/`, `raw_data_summary.dat` |
| 5 | `Figure5.py` | `distribution_data/total/`, `raw_data_summary.dat` |
| 6 | `Figure6.py` | `aromatics_orientation/freq_angle_sc{f,y,w}.dat` |
| S1–S6 | `FigureS1.py` … `FigureS6.py` | `SUPP_membrane_parm/` |
| S7 | `FigureS7.py` | `SUPP_convergence/FigureS7_depth_populations.csv` |
| S8 | — (drawn, `draw/FigureS8.pages`, snapshots from `Pymol_scripts/Figure_snapshots/`) | `supp_files/output_systems/` |
| S9 | `FigureS9.py` | `distribution_data/raw_data/` (extracted) |
| S10 | `FigureS10.py` | `distribution_data/`, `SUPP_umbrella_sampling/pmf/` |
| S11 | `FigureS11.py` | `distribution_data/` (0.2 M and 0.1 M) |
| S12, S13 | `FigureS12.py`, `FigureS13.py` | `distribution_data/`, `SUPP_comparison/maccallum_kjmol/` |
| S14, S15 | — (drawn, `draw/FigureS14-S15.pages`) + `Pymol_scripts/FigureS14/`, `FigureS15/` | `aromatics_orientation/` |
| S16 | `FigureS16.py` | `distribution_data/raw_data/` (extracted), `SUPP_hydrophobicity/` |

Each script is self-contained and reproduces the corresponding figure of the article. The PMFs follow the method of the article: counts of the nine 200 ns blocks (three replicas × three consecutive blocks of the final 600 ns) are pooled before Boltzmann inversion; uncertainties are 68 % block-bootstrap percentile intervals (10 000 resamples); bins populated in fewer than two blocks are not shown; for ALA, VAL, LEU, ILE, CYS⁰, MET, PHE, TYR⁰ and TRP the PMF is computed relative to its minimum within the bilayer and shifted to bulk water (40–50 Å) by the offset −Δ.

`FigureS7.py --rebuild-data --first-ns <dir> --frame-num <dir>` regenerates `FigureS7_depth_populations.csv` from the per-frame data of the first 400 ns, which are not distributed (available on request).

## Supplementary tables

| Table (Supporting Information) | Data |
| --- | --- |
| POPC bilayer properties | `SUPP_membrane_parm/` (computed by `FigureS1.py`–`FigureS3.py`) |
| Computational requirements of the density-based and US protocols | `SUPP_computational_requirements/computational_requirements.csv` |
| Leaflet-symmetry residuals (density-derived PMFs) | `SUPP_convergence/leaflet_rms.csv` |
| Contact-free fraction per analog (0.2 M and 0.1 M) | `SUPP_monomer/monomer_rates_45A_9batches.dat` |
| Block-bootstrap comparison of PMFs at 0.1 and 0.2 M | `SUPP_concentration/conc_bootstrap_test.csv` |
| Insertion free energies of the membrane-referenced analogs | `SUPP_insertion_energies/insertion_free_energies.csv` |

## Data directories (`figures/data/`)

- `distribution_data/` — per-trajectory z-density distributions of the full population (`total/`) and of the contact-free subset (`monomer_4.5A/`), with raw per-frame data (`raw_data/`), block sizes (`raw_data_summary.dat`) and depth-dependent pKa values (`pKa_table_total.csv`).
- `pmf_data/` — per-analog PMF files of the earlier block-averaged estimator.
- `densityProfile-popc/` — POPC component mass-density profiles.
- `aromatics_orientation/` — 2D depth/angle histograms of PHE, TYR⁰ and TRP ring orientations and their raw data.
- `SUPP_membrane_parm/` — per-system thickness, area per lipid, order parameters and density profiles.
- `SUPP_umbrella_sampling/` — umbrella-sampling PMFs (seven analogs, three 50 ns blocks).
- `SUPP_comparison/` — PMFs of MacCallum et al., *Biophys. J.* 2008, 94, 3393–3404 (z in nm, kJ/mol), used for comparison only.
- `SUPP_hydrophobicity/` — experimental hydrophobicity scales (sources in each file header).
- `SUPP_convergence/`, `SUPP_concentration/`, `SUPP_monomer/`, `SUPP_insertion_energies/`, `SUPP_computational_requirements/` — data of the supplementary figures and tables listed above.

## Simulation inputs and pipeline (`supp_files/`)

`method_script/` contains the full workflow in five steps (system generation, trajectory analysis, distribution extraction, PMF calculation, post-processing including the umbrella-sampling protocol); see [supp_files/method_script/readme.md](supp_files/method_script/readme.md).

---

## Dependencies

### External tools

| Tool | Version | Used by | Purpose |
| --- | --- | --- | --- |
| NAMD | 2.14 / 3.0.1 / 3.0.2 | `method_script/1-system_generation/`, `5-postprocessing/SUPP_umbrella_sampling/` | MD simulations |
| VMD (with psfgen, Density Profile Tool, catdcd) | ≥ 1.9.4 | steps 1–3 | Trajectory processing, system building, density profiles |
| Packmol | 20.010 | `1-system_generation/build/packmol-POPC.sh` | Placement of analogs |
| CHARMM-GUI Membrane Builder | 3.7 | step 1 | POPC bilayer |
| PyMOL | 3.1.0 | `figures/scripts/Pymol_scripts/` | Molecular renderings |
| WHAM | 2.1.1 (optional) | `5-postprocessing/SUPP_umbrella_sampling/analysis/` | Umbrella-sampling free energies |

### Python

Figure scripts: Python 3.12 with numpy, pandas, matplotlib and scipy (tested with Python 3.12.10, numpy 2.5.2, pandas 3.0.5, matplotlib 3.11.1, scipy 1.18.1; the submitted Figure 6 was rendered with matplotlib 3.10.7 and differs by a few pixels of text placement with later versions).

Analysis pipeline (`supp_files/method_script/`): numpy, pandas, scipy, MDAnalysis 2.7.0 and polars 1.33.1 (`3-distribution_extraction/counting_script.ipynb`), and Jupyter for the notebooks.

## License

Code is distributed under the MIT license (see `LICENSE`). Third-party data and parameter files (CHARMM force-field files, CHARMM-GUI outputs, MacCallum et al. PMFs, experimental hydrophobicity scales) remain subject to the terms of their original sources and must be cited accordingly.
