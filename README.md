# dockmd — interactive docking + MD + analysis (JIIT HPC)

One interactive tool that takes a **protein** and one or more **ligands** and walks
through the whole study: docking (AutoDock Vina) → MD (GROMACS, GPU) → analysis
(CSV) → publication figures (300 dpi). It asks you a question at each step.

---

## New user quick start (first time on the JIIT HPC)

Everything below happens in **your own home directory**. You never touch anyone
else's folder.

**1. Log in** to the HPC login node (the same place you normally submit jobs).

**2. Get the tool** (a single file, `dockmd-1.0.tar.gz`, from whoever shared it
with you) and unpack it in your home:

```bash
cd ~
tar xzf dockmd-1.0.tar.gz
```

**3. Install** (one command, one time, ~10–20 min; needs ~6 GB of free home space):

```bash
bash dockmd/install.sh
source ~/.bashrc          # lets your shell find the new `dockmd` command
```

This copies the tool to `~/dockmd`, links the cluster's Vina, builds two conda
environments in `~/.conda/envs`, checks GROMACS and PBS, and creates the `dockmd`
command. Nothing is installed outside your home.

**4. Put your inputs in your own folder**, e.g.

```
~/my_study/protein.pdb
~/my_study/ligands/      (one or many: .sdf  .mol2  .pdb  .smi)
```

**5. Run it from anywhere:**

```bash
dockmd --workdir ~/my_study/run1
```

Answer the prompts. Stop any time with Ctrl-C; run the same command again to resume.

> You can also skip step 3's `source` and call it directly: `~/dockmd/run.sh --workdir ...`.
> If you run the tool without installing, it installs the requirements itself on first run.

---

## What it asks you, in order

1. **Requirements** — checks Vina, the conda envs, GROMACS and PBS; offers to install
   anything missing.
2. **Protein path** and **ligand path(s)** — see "Ligand input" below. It prepares
   the receptor and every ligand for docking.
3. **Binding site** — blind docking (whole protein), site coordinates, or residues.
   For residues, enter chain and number together, e.g. `A:25, B:25, A:27-30`
   (ranges allowed; a bare number like `84` means that residue on every chain).
   The box is centered on those residues; the tool lists the residues it found
   and warns about any that do not exist.
4. **Docking** — saves the **top 3 poses** per ligand, prints a table of binding
   energy and protein–ligand non-bonded energy, and writes `docking/ranking.csv`,
   the best pose per compound sorted best-first (your hit list).
5. **MD?** — if yes: production length (ns) and temperature. With more than one
   compound it shows the ranking and asks which to simulate: `all`, a number
   (top N by affinity), or specific names. It then finds the GROMACS GPU module,
   parameterizes the ligand, builds, equilibrates and runs MD on the GPU queue.
6. **Analysis?** — RMSD, RMSF, H-bonds, radius of gyration, SASA, PCA, non-bonded energy over
   the trajectory, MM/GBSA (+MM/PBSA). Every result is a CSV.
7. **Figures?** — 300 dpi PNGs.

## What you get (inside `--workdir`)

```
docking/summary.csv                         all ligands, top-3 poses, energies
docking/<lig>/top_poses/pose{1,2,3}.pdbqt + .sdf
md/<lig>/prod/md.xtc                        production trajectory
md/<lig>/analysis/rmsd.csv rmsf.csv gyrate.csv hbonds.csv nonbonded.csv
md/<lig>/analysis/sasa.csv                  protein / ligand / complex SASA (nm^2) and
                                            buried interface area = (Sp + Sl - Sc) / 2
md/<lig>/analysis/pca_projection.csv pca_variance.csv
md/<lig>/analysis/mmgbsa/mmgbsa_delta_per_frame.csv   binding energy terms, 30 frames
md/<lig>/analysis/mmgbsa/mmpbsa_delta_per_frame.csv
md/<lig>/analysis/mmgbsa/mmgbsa_summary.csv           mean, SD, SEM of every term
md/<lig>/analysis/mmgbsa/energy_per_frame.csv         raw gmx_MMPBSA output (stacked tables)
md/<lig>/analysis/figures/*.png             300 dpi
```

Pose table columns (kcal/mol): `affinity` (Vina score), `intermolecular` and
`protein_ligand_nonbonded` (Vina score-only breakdown), `torsional`.

---

## Ligand input (one compound or a whole library)

At the ligand prompt you can give a single file, a folder, or comma-separated paths.
Each input is flattened into one docking job per molecule:

| Input | Molecules |
|-------|-----------|
| `.sdf` / `.mol` | **one or many** — every molecule in the file is docked |
| `.smi` / `.smiles` | **one line per molecule**, format `SMILES [name]`; blank and `#` lines ignored |
| `.mol2`, `.pdb` | one molecule |
| a folder | every ligand file inside it |

- **A few compounds:** list the files, a folder, or a small `.smi`.
- **Virtual screening:** hand it one multi-molecule `.sdf` or a `.smi` with one line
  per compound. Each line's second column is the compound name (falls back to
  `<file>_<line>`); duplicate names get a numeric suffix. For screens (>25 compounds)
  it confirms before docking and defaults Vina exhaustiveness to 8 instead of 16.
- Compounds that fail 3D generation are skipped with a warning; the run continues.
- After docking, use `docking/ranking.csv` to pick hits, then at the MD step choose
  `top N` to carry only the best N forward into simulation.

3D coordinates are generated when missing (RDKit ETKDG). The ligand is used at its
supplied protonation/charge state — the tool does not re-protonate it for pH.

---

## What is already on the cluster vs. what gets installed

| Item | Source |
|---|---|
| AutoDock Vina 1.2.5 | **already installed system-wide** (`/usr/local/bin/vina`); setup links it to `~/bin/vina` (downloads only if absent) |
| GROMACS (CPU and GPU) | **already installed**; loaded with `module load gromacs/gpu/...` inside jobs |
| `gpcr_docking` conda env | installed by setup into `~/.conda/envs` (RDKit, Meeko, PDBFixer, OpenMM) |
| `md_tools` conda env | installed by setup into `~/.conda/envs` (AmberTools, acpype, MDAnalysis, gmx_MMPBSA) |

Requirements for the first install: internet on the login node (verified), ~6 GB
free in your home, and the ability to submit to the `gpu` and `workq` PBS queues.

## Cluster limits to know about

The `gpu` queue allows each user up to **12 CPUs, 64 GB, and 5 running jobs** in total.
The tool requests 4 CPUs / 32 GB / 1 GPU per MD job (the configuration already used
for your other GROMACS jobs), so up to three MD jobs per user can run at once. To use different queue names, set
`DOCKMD_GPU_QUEUE` / `DOCKMD_CPU_QUEUE` before running.

## Force field (MD)

- Protein: **AMBER99SB-ILDN** (bundled with GROMACS). Ligand: **GAFF2 / AM1-BCC** (acpype).
- TIP3P water, 0.15 M NaCl, dodecahedral box, Verlet cutoffs 1.0 nm, PME, LINCS on
  H-bonds, v-rescale thermostat, C-rescale barostat (isotropic), default 310 K, 2 fs.
- Trajectory frames: about 1000 per run (never denser than 1 ps).

This is a self-contained setup for **soluble** proteins.

## Membrane proteins

Docking works for any protein. The automatic MD build targets **soluble** proteins: a
membrane protein (for example ABCG2/ABCB1) needs a bilayer built around a correctly
oriented structure, which is not safe to automate blindly. Build the membrane system
first (OPM-oriented PDB + CHARMM-GUI, or the `ABCG2/md/build_abcb1_membrane.py`
route) and use this tool for docking, or run MD on your own system.

## Troubleshooting

- `./setup.sh --check` re-verifies everything without installing.
- Setup log: `~/.dockmd/setup.log`. A broken env can be rebuilt by deleting
  `~/.conda/envs/<name>` and re-running `setup.sh`.
- `[FAIL] queue 'gpu' not visible`: ask the HPC admin for GPU queue access.
- Job output files: `<workdir>/md/<lig>/md.out` and `analysis.out`.

## Caveats

- Vina scores are screening-grade; validate by redocking a known ligand.
- MM/GBSA / MM/PBSA give **relative** rankings, not absolute affinities.
- Blind docking uses a box covering the whole protein; a targeted site is more accurate.
- The receptor is rigid during docking.
