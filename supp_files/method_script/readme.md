# Method Scripts

This directory contains all the scripts used to generate, analyze, and process the simulation data.
The workflow is divided into five sequential steps, each in its own subdirectory.

The complete production trajectories (three 1 µs replicas per system, stored as
`POPC-<AA>/trajectory{1,2,3}/section*.dcd` with the matching `popc-<aa>.psf`) are archived on
institutional computing resources and are available from the authors upon reasonable request.
Steps 1–3 therefore require those trajectories; steps 4–5 and all figure scripts run from the
data shipped in `figures/data/`.

The full list of dependencies (NAMD, VMD, catdcd, Packmol, Python packages, …) for both the pipeline below and the figure notebooks is given in the top-level [README.md](../../README.md#dependencies).

---

## 1-system_generation/

**Purpose:** Build the bilayer–solute systems (PSF/PDB files) for NAMD simulations.

**Entry point:** `build/run.sh`

`run.sh` loops over all amino acid analogs and calls `main.sh` for each one. `main.sh` orchestrates the full build in three steps:
1. Distribute solutes in the simulation box using `packmol-POPC.sh` (with solute PDB files from `solutes/`)
2. Combine solutes with the bilayer system using `psfgen.inp` (VMD/psfgen)
3. Generate the extra-bonds file using `extraBondsFile.py`

**Contents:**
- `build/` — Build scripts (`run.sh`, `main.sh`, `packmol-POPC.sh`, `psfgen.inp`, `extraBondsFile.py`, `update_step7.sh`)
- `solutes/` — PDB files for all amino acid side-chain analogs and associated topology/parameter files
- `charmm-gui.tgz` — Base POPC bilayer system from CHARMM-GUI

---

## 2-system_analysis/

**Purpose:** Analyze the MD trajectories: cell dimensions, membrane thickness, density profiles, lipid order parameters, and aromatic-ring orientations.

This step is split into two sibling pipelines:

### `membrane_parm_analysis/`

**Entry point:** `analysis-run.sh`

`analysis-run.sh` loops over all analogs and trajectories, substituting placeholders in `analysis_per_system.sh` and running it. `analysis_per_system.sh` performs:
1. Trajectory centering on the bilayer mid-plane (uses `indexNoWat.vmd`, `center.vmd`)
2. Cell-dimension extraction from per-section `.xsc` files (not shared)
3. Membrane thickness (uses `thickness.vmd`)
4. POPC component density profiles (uses `densityProfiles-popc.vmd` or `densityProfiles-water-total.vmd`)
5. Lipid acyl-chain deuterium order parameters (uses `orders-popc.vmd`)

When batch analysis is enabled (`batches=1`), the production window 401–1000 ns is split into the three 200 ns batches `401-600 / 601-800 / 801-1000`. Each batch produces its own centered DCD (`batch401-600.dcd`, `batch601-800.dcd`, `batch801-1000.dcd`) and the density / order-parameter outputs are tagged with the same suffix.

The density-profile VMD scripts depend on `density_profile.tcl` (VMD Density Profile Tool plugin, sourced at runtime).

### `aromatic_analysis/`

**Entry point:** `run.sh`

Computes the per-frame aromatic-ring atom coordinates (SCF, SCY, SCW) needed for the ring-orientation analysis. `run.sh` drives `get_trajectory.sh` (water/membrane stripping + bilayer centering, same recipe as step 3) and the post-processing scripts:

- `ring_orientation_analysis.py` — produces one `orientation_<aa>_traj{1,2,3}.csv` per trajectory (ring-normal and pair-vector angles vs Z, plus centroid depth) under `figures/data/aromatics_orientation/raw_data/total/<AA>/vector_orientations/`.
- `freq_angle_analysis.py` — averages a 2D depth/angle histogram over the 9 batches (3 trajectories × 3 frame windows) and writes `figures/data/aromatics_orientation/freq_angle_<aa>.dat`.
- `extract_top_angles.sh`, `Ring_xyz_preparation.ipynb` — auxiliary helpers used to prepare the input atom-coordinate files.

---

## 3-distribution_extraction/

**Purpose:** Extract per-frame solute positions from the centered trajectories and bin them into z-density distributions, identifying monomers from multimers via a contact cutoff.

**Entry point:** `counting_script.ipynb`

`counting_script.ipynb` is the master notebook that drives the whole step. It launches `get_trajectory.sh` for each analog/trajectory, which in turn:
1. Removes water/ions (`indexNoWat.vmd`)
2. Centers the bilayer (`center.vmd`)
3. Removes the membrane (`indexNoMemb.vmd`)
4. Writes the per-frame solute positions and per-frame contact counts at the 4.5 Å cutoff.

Once the raw contact files are produced, `raw_to_distribution.py` bins them into the per-trajectory z-density distributions consumed by step 4. Outputs land under `figures/data/distribution_data/{total,monomer_4.5A}/<aa>/trajectory{1,2,3}.dat`.

---

## 4-pmf_calculation_counting/

**Purpose:** Compute pooled-count potentials of mean force (PMFs) from the density distributions extracted in step 3.

**Entry point:** `pmf-from-distribution.py`

The exact counts of the nine 200-ns blocks (3 trajectories × 3 blocks) are recovered from the distributions and the block sizes in `figures/data/distribution_data/raw_data_summary.dat`, folded onto |z|, and summed before the logarithm (no pseudocount, no block discarded): PMF(z) = −kT ln[N(z) / ⟨N⟩₄₀₋₅₀]. Bins never visited are written as `nan`. The SE comes from a 10 000-replicate block bootstrap; replicates with no water count are excluded, and their defined fraction is reported (`boot_defined`, `a_defined`). See `parameter_choices.txt`.

**Manuscript estimator.** The PMFs shown in the article use the same pooled counts with three additions, implemented directly in the figure scripts (`figures/scripts/Figure3.py`, `Figure4.py`, `Figure5.py`, `FigureS10.py`–`FigureS13.py`): (i) uncertainties are 68 % block-bootstrap percentile intervals (16th–84th percentiles, 10 000 resamples, seed 2025); (ii) bins populated in fewer than two blocks are not shown; (iii) for ALA, VAL, LEU, ILE, CYS⁰, MET, PHE, TYR⁰ and TRP, the PMF is computed relative to its minimum within the bilayer (0–20 Å) and shifted to bulk water (40–50 Å) by −Δ, with Δ = −kT ln(⟨N⟩_w/⟨N⟩_ref). The resulting insertion free energies ΔG_ins = −Δ are tabulated in `figures/data/SUPP_insertion_energies/`.

---

## 5-postprocessing/

**Purpose:** Take the raw outputs of steps 1–4 and turn them into the artifacts that are actually shipped (the curated `figures/data/` tree). This step is the only one allowed to write outside `supp_files/method_script/`.

**Contents:**
- `SUPP_membrane_parm/` — Per-system extraction and aggregation scripts that turn the raw `analysis_per_system.sh` outputs into the canonical `figures/data/SUPP_membrane_parm/` tables.
  - `thickness/`, `area_per_lipid/`, `order_parameter/`, `densityProfiles/` each contain a `run.sh` driver and a `get_*.py` extractor that merge the three per-trajectory raw files into a single per-analog `<aa>-<param>.dat`. Each `run.sh` keeps the original local source path as the active `DIR=...` and exposes a commented reviewer-facing alternative pointing at `../../../../results/POPC-aa/POPC-$aa/`. The merged file is moved to `figures/data/SUPP_membrane_parm/<subdir>/`.
  - `compute_thickness.py`, `compute_apl.py`, `compute_acm.py`, `compute_density_deviation.py`, `compute_order_deviation.py` — top-level aggregators that read the per-analog tables under `figures/data/SUPP_membrane_parm/<subdir>/` and produce the `computed_*.csv` summary files used by the figure notebooks.
- `SUPP_umbrella_sampling/` — Independent umbrella-sampling PMF pipeline used to cross-check step 4. Split into `system_us/` (build + NAMD production) and `analysis/` (WHAM). Outputs: `figures/data/SUPP_umbrella_sampling/pmf/<analog>/pmf-us-<analog>.dat`.

  ### `system_us/`

  **Entry points:** `setup_all.sh` (build), then `launch_all.sh` (submit).

  - `setup_all.sh` — loops over the analogs listed in its `ANALOGS` array (shipped with SCC, SCS, SCY, SCD; edit it for LEU, TRP and ARG⁺) × 38 windows (1 Å spacing, two-solute / two-leaflet setup, MacCallum et al. 2008), calls `build_window.tcl`, then renders the `templates/` configs into `runs/<analog>/win<NN>/`.
  - `launch_all.sh` — submits every per-window `submit.sh` to SLURM, self-resubmitting to 250 ns.
  - `build/build_window.tcl` — psfgen script that inserts two analog copies into the CHARMM-GUI POPC bilayer, strips overlapping waters/ions (plus 2 counter-ions for charged SCD), tags `beta` (`1.0`/`2.0` = solutes, `3.0` = POPC P), and writes `system.psf`/`system.pdb`/`ref.pdb`.
  - `build/analog/` — analog PDBs (`sc{c,s,y,d}.pdb`) + `toppar-namd/top_all36_sidechains.str`.
  - `build/membrane/charmm-gui/` — base POPC bilayer (`namd/step5_input.{psf,pdb}`).
  - `templates/colvars.in` — two `distanceZ` colvars restraining each solute vs the POPC P center of mass at K = 3000 kJ/mol/nm² (7.17 kcal/mol/Å²); window-specific `Z1`/`Z2` are substituted by `setup_all.sh`.
  - `templates/submit.sh` — SLURM job script, self-resubmits until 250 ns of production.
  - `toppar/` — flat CHARMM36 directory referenced by every NAMD config.

  ### `analysis/`

  **Entry point:** `run.sh` (three-block pipeline used in the paper).

  - `run.sh` — for each analog under `../system_us/runs/` and each 50 ns block (`section101-150`, `151-200`, `201-250`), calls `extract_metadata.py` then `get_pmf.py`. Env overrides: `PYTHON`, `WHAM_BACKEND` (`python`/`grossfield`), `WHAM_BIN`, `EQUIL_PS`, `NBOOT`.
  - `extract_metadata.py` — reads `system.psf`/`system.pdb` + `out/section*.dcd`, computes `z_solute − z_reference` (minimum-image along Lz), writes `traj/win<NN>_s{1,2}.dat` + `metadata_s{1,2}.dat`.
  - `get_pmf.py` — runs WHAM per block (solutes 1 and 2 separately; solute 2 is mirrored and both are folded to |z|). Each folded block is independently zeroed by subtracting its arithmetic-mean PMF over |z| ≥ 30 Å (to the end of sampling), and the water-zeroed blocks are averaged. The SE comes from a block bootstrap of the independently water-zeroed blocks. Emits per-block `pmf_s{1,2}.dat` / `pmf-us-<analog>-<block>.dat`, `pmf-us-<analog>-untranslated.dat`, and the final `pmf-us-<analog>.dat` (`|z| (Å)`, `PMF (kcal/mol)`, `SE (kcal/mol)`, `n_blocks`; the reference details are written in the header).

US PMFs were computed for seven analogs (CYS⁰, SER, TYR⁰, ASP⁻, LEU, TRP, ARG⁺); their outputs are in `figures/data/SUPP_umbrella_sampling/pmf/`. `system_us/templates-scrn/` holds the NAMD templates for neutral arginine (SCRN), which additionally read `toppar/toppar_all36_prot_arg0.str`.

