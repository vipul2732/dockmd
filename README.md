# dockmd: interactive docking + MD + analysis for PBS HPC clusters

One interactive tool that walks you through a docking and MD study, asking you a question
at each step. You do **not** have to run everything: the first question lets you start
from whatever you already have.

| You have... | Choose | What the tool does |
|---|---|---|
| a protein and ligand(s) to dock | **1. Full pipeline** | docking → MD → analysis → figures |
| docked protein–ligand complex(es) (one combined file, or protein + ligand files) | **2. MD + analysis** | MD → analysis → figures |
| finished GROMACS trajectories (`.tpr` + `.xtc`) | **3. Analysis only** | analysis → figures |

The stages, in order:

**docking** (AutoDock Vina, with a per-pose contact fingerprint and saved top-5
complexes) → **MD** (GROMACS, GPU) → **analysis** (CSV tables) →
**publication figures** (300 dpi)

Analyses: RMSD, RMSF, radius of gyration, SASA, H-bonds, typed protein–ligand contacts
(H-bond, hydrophobic, π–π, π–cation, salt bridge, with per-residue occupancy), PCA,
protein–ligand non-bonded energy over time, MM/GBSA and MM/PBSA.

Details for each starting point: [Three ways to start](#three-ways-to-start-you-do-not-have-to-run-everything).

Developed and tested on the JIIT HPC (PBS Pro, GROMACS GPU modules). Other PBS
clusters: see [Using another cluster](#using-another-cluster).

---

## Quick start (copy and paste)

Log in to your cluster's login node, then run these four commands **one at a time**:

```bash
git clone https://github.com/vipul2732/dockmd.git ~/dockmd     # 1. get the tool
bash ~/dockmd/install.sh                                         # 2. install (once, 10-20 min)
source ~/.bashrc                                                 # 3. activate the new command
dockmd --workdir ~/my_study/run1                                 # 4. start a study
```

Step 4 is interactive: the tool asks questions and you type short answers. New to
the terminal? Read [If you are new to the command line](#if-you-are-new-to-the-command-line),
then follow the [worked example](#worked-example-try-this-first) with the files in
`examples/`.

> **No git?** On the GitHub page click **Code → Download ZIP**, copy the ZIP to the
> cluster, then run `unzip dockmd-main.zip` and `bash dockmd-main/install.sh`.
> Everything else is identical. If you have the single file `dockmd-1.0.tar.gz`
> instead, unpack it in your home using the commands below, then continue with step 3:
>
> ```bash
> cd ~
> tar xzf dockmd-1.0.tar.gz
> bash dockmd/install.sh
> ```

Everything installs in **your own home directory** (about 6 GB). You never touch
anyone else's folder, and nothing is installed system-wide.

---

## If you are new to the command line

**You do not need to be a programmer. You need about ten commands.**

**What is the terminal?** The text window you get after logging in to the cluster
(with PuTTY, MobaXterm, or `ssh` from a Mac/Linux terminal). You type a command, press
**Enter**, and the cluster runs it.

**How to read the grey command boxes in this guide**
- Type or paste each line exactly, then press Enter. Do not type the `#` or anything
  after it: that is a comment for you.
- `~` means *your home folder* (for example `/home/yourname`).
- Press **Tab** while typing a file name and the terminal completes it for you.
- Press **Ctrl + C** to stop a running command. It is safe: the tool can resume.

**The commands you will use**

| You want to... | Type | Example |
|---|---|---|
| see where you are | `pwd` | `pwd` |
| list files in the current folder | `ls` | `ls ~/my_study` |
| make a folder | `mkdir -p NAME` | `mkdir -p ~/my_study/ligands` |
| go into a folder | `cd NAME` | `cd ~/my_study` |
| look at a small text file | `cat NAME` | `cat ~/my_study/ligands/library.smi` |
| edit or create a text file | `nano NAME` (save: Ctrl+O, Enter; exit: Ctrl+X) | `nano ~/my_study/ligands/library.smi` |
| see your cluster jobs | `qstat -u $USER` | `qstat -u $USER` |
| stop one of your jobs | `qdel JOBID` | `qdel 12345` |

**Getting your files onto the cluster.** Use a drag-and-drop program (MobaXterm's
side panel, WinSCP, or FileZilla), or from your own computer's terminal:

```bash
scp protein.pdb  yourname@CLUSTER_ADDRESS:~/my_study/        # copy a file up
scp -r ligands   yourname@CLUSTER_ADDRESS:~/my_study/        # copy a whole folder up
scp -r yourname@CLUSTER_ADDRESS:~/my_study/run1/md  .        # copy results down
```

**When the tool asks a question**, the answer you will usually want is shown in
`[square brackets]`. Press **Enter** to accept it. `[Y/n]` means "yes unless you type n".

---

## Preparing your inputs

Put everything for one study in its own folder, for example:

```
~/my_study/
    protein.pdb
    ligands/
        library.smi
```

**Protein.** Download from [rcsb.org](https://www.rcsb.org) (search the PDB ID, then
**Download Files → PDB Format**). The tool removes **everything that is not protein**
(water, bound ligands, and also ions and cofactors such as zinc or heme), adds
hydrogens at pH 7.4, and keeps the original residue numbers. It does **not** build
missing loops. If your protein needs a metal or cofactor to stay folded, this tool is
not suitable as is. For MD the protein should be a **soluble** protein (see
[Membrane proteins](#membrane-proteins)).

**Ligands.** Any of these works (one compound or thousands):

| Input | Molecules |
|-------|-----------|
| `.smi` / `.smiles` text file | **one per line**: `SMILES name` (lines starting with `#` ignored) |
| `.sdf` / `.mol` | **one or many**: every molecule in the file is docked |
| `.mol2`, `.pdb` | one molecule |
| a folder | every ligand file inside it |
| several paths separated by commas | all of them |

The easiest way to get a ligand is [PubChem](https://pubchem.ncbi.nlm.nih.gov): search
the compound and copy its **Isomeric SMILES**, or download the **3D SDF**. A SMILES file
looks like this (`examples/ligands/library.smi`):

```
# SMILES, then a name. One molecule per line.
CC(=O)Nc1ccc(O)cc1 paracetamol
CC(=O)Oc1ccccc1C(=O)O aspirin
```

3D coordinates are generated automatically if the file has none. The ligand is used at
the charge state you supply; the tool does **not** adjust protonation for pH.

**Binding-site residues (if you know them).** Residue numbers come from your paper, the
crystal structure, or a viewer: in PyMOL or ChimeraX, click a residue and its name and
number are shown (for example `ASP25`, chain `A`). If you do not know the site, choose
**blind docking** and the tool searches the whole protein.

---

## Worked example (try this first)

This uses HIV-1 protease (PDB 1HSG) and five small molecules, one of which, indinavir, is
a real inhibitor. The expected result: indinavir scores around **−10 kcal/mol** and the
other four around −5 to −6.5.

**1. Copy the example files** into your own study folder:

```bash
mkdir -p ~/my_study
cp -r ~/dockmd/examples/ligands ~/my_study/ligands
cp ~/dockmd/examples/protein_1HSG.pdb ~/my_study/protein.pdb
```

**2. Start the tool:**

```bash
dockmd --workdir ~/my_study/run1
```

**3. Answer the questions.** Below is the conversation. Lines starting with `>>>` show
what you type (`Enter` means just press Enter). The tool's own lines are shortened.

```text
Path to the protein structure (PDB): >>> ~/my_study/protein.pdb
Path to ligand file(s), library, or folder: >>> ~/my_study/ligands/library.smi
  5 ligand(s): indinavir, paracetamol, aspirin, caffeine, ibuprofen

Choose how to define the search box:
  1) blind docking (whole protein)
  2) binding-site coordinates (center x y z)
  3) binding-site residues (chain + residue numbers, e.g. A:25, B:84)
Enter 1, 2, or 3 [1]: >>> 3
binding-site residues: >>> A:25            (the catalytic Asp25 on chain A)
  using 1 residue(s): A:ASP25

exhaustiveness [16]: >>> Enter             (search effort; higher = slower, more thorough)
  ... docking runs (about 3 minutes for 5 compounds) ...

ligand           rank   affinity  P-L nonbond  Hbond  hphob  pi-pi  pi-cat  salt
indinavir           1     -10.36       -18.24      2     14      0      4     0
ibuprofen           1      -6.45        -8.15      1      9      0      0     0
...
Saved ranked hit list: ~/my_study/run1/docking/ranking.csv
Saved top-5 protein-ligand complexes: ~/my_study/run1/docking/top_complexes

Run MD simulation now? [Y/n]: >>> y        (type n to stop after docking)
Production length (ns) [100.0]: >>> 0.1    (a very short test; real studies use 50-100)
Temperature (K) [310.0]: >>> Enter
5 docked ligands, ranked by best affinity (kcal/mol):
    1. indinavir      -10.4
    2. ibuprofen       -6.5 ...
Simulate which? 'all', a number N (top N), or comma-separated names [top 3]: >>> top 1
  submitted 22272.jiit-master              (the MD job is now on the GPU queue)
Wait for MD jobs to finish? [Y/n]: >>> y

Run MD analysis (RMSD, RMSF, Rg, SASA, H-bonds, PCA, non-bonded, MM/GBSA)? [Y/n]: >>> y
Include MM/GBSA (and MM/PBSA)? [Y/n]: >>> y
Wait for analysis jobs to finish? [Y/n]: >>> y
Create publication-ready figures (300 dpi)? [Y/n]: >>> y
```

**Timing seen on the JIIT HPC** for this 0.1 ns example: docking about 3 minutes, MD about
40 minutes (most of it is setup and equilibration), analysis about 2 minutes. On a shared
GPU node, production MD ran at roughly 30 ns/day for this ~43,000-atom system, so a
100 ns run takes about three days.

**4. Look at the results** (all inside `~/my_study/run1/`):

```bash
cat ~/my_study/run1/docking/ranking.csv              # your ranked hit list
ls  ~/my_study/run1/md/indinavir/analysis/            # all analysis CSV tables
ls  ~/my_study/run1/md/indinavir/analysis/figures/    # the 300 dpi PNG figures
```

Copy the `figures` folder to your computer with `scp -r` (see above) or your
drag-and-drop program.

**Stopping and resuming.** You can press **Ctrl + C** at any time, and you can log out
while a job is queued or running (the jobs belong to the cluster, not to your terminal).
To carry on, run the **same command** again:

```bash
dockmd --workdir ~/my_study/run1
```

It remembers what is done and skips it. Check on jobs with `qstat -u $USER`.

---

## Three ways to start (you do not have to run everything)

You do **not** need to run the whole pipeline. Right after the requirements check, the
tool asks where you want to jump in, so you only provide what you already have:

```
What do you want to do?
  1. Full pipeline: docking -> MD -> analysis
  2. MD + analysis only: you already have docked complex(es)
  3. Analysis only: you already have GROMACS trajectory/ies
Enter 1, 2, or 3 [1]: >>> 2
```

| You have... | Choose | What it does for you |
|---|---|---|
| a protein and ligand(s) to dock | **1** | docking → MD → analysis → figures |
| a protein and **already docked** ligand pose(s) | **2** | MD → analysis → figures (no docking) |
| **finished MD trajectories** | **3** | analysis → figures only |

The command is the same in every case; only your answer to the first question changes:

```bash
dockmd --workdir ~/my_study/run2
```

### Option 2: you already have docked complexes (MD only)

First it asks whether you have **one combined complex file** or **separate files**:

```
Do you have a single combined complex file (protein + docked ligand together)? [y/N]:
```

**(a) One combined complex file** (answer `y`). Give a single `.pdb` that has the protein
and the docked ligand together. The tool splits it for you:

- It lists the non-protein residues it finds (ligand candidates) and, if there is more
  than one, asks which to simulate. Waters and common ions are ignored automatically.
- It then asks for the ligand's **SMILES**. A ligand in a PDB has no bond orders, so the
  SMILES lets the tool rebuild the correct chemistry (aromatic rings, double bonds,
  charge) onto the docked coordinates. Press Enter to let it guess from the 3D geometry
  instead (less reliable, so SMILES is recommended).

```
Enter 1, 2, or 3 [1]: >>> 2
Do you have a single combined complex file ...? [y/N]: >>> y
Path to the complex file (PDB with protein + docked ligand): >>> ~/my_study/complex.pdb
  found 1 non-protein residue(s) in the complex:
   1. LIG chain L #1 (92 atoms)
SMILES for LIG (Enter to skip): >>> CC(C)(C)NC(=O)[C@@H]1CN(Cc2cccnc2)CCN1...
```

**(b) Separate files** (answer `N`). Give the protein and the docked ligand pose(s) as
two inputs:

| It asks for | Accepted |
|---|---|
| Protein structure | a `.pdb` file |
| Docked ligand pose(s) | `.sdf`, `.mol2`, `.mol` or `.pdb`; one file, a folder, or comma-separated paths. A multi-molecule `.sdf` is fine — each molecule becomes its own MD system |

```
Do you have a single combined complex file ...? [y/N]: >>> n
Path to the protein structure (PDB): >>> ~/my_study/protein.pdb
Path to docked ligand pose file(s) or folder: >>> ~/my_study/poses/
  3 pose(s): compound_A, compound_B, compound_C
```

Either way, it then runs MD and analysis:

```
Run MD simulation now? [Y/n]: >>> y
Production length (ns) [100.0]: >>> 100
Temperature (K) [310.0]: >>> Enter
Simulate which? 'all', a number N (top N), or comma-separated names [all]: >>> all
```

Things to know:

- The ligand keeps its **docked 3D coordinates exactly**; the tool only adds hydrogens and
  works out the net charge. It does not re-dock or move the ligand.
- For a combined file, a **SMILES is strongly recommended** — `.pdb` stores no bond orders,
  so without it charged or aromatic ligands can be rebuilt incorrectly. If you have the
  ligand as an `.sdf`/`.mol2` (which do keep bond orders), using separate files is simplest.
- The protein preparation removes waters, ions and cofactors, so a complex that needs an
  essential cofactor or metal in the site will not keep it.
- With several ligands it asks which to simulate: `all`, a number, or names. There is no
  affinity ranking in this mode because nothing was docked.
- After MD it offers the same analysis and figures as the full pipeline.

### Option 3: you already have MD trajectories (analysis only)

For each system give the files below. Only the first two are required; each optional
file you add switches on more analysis:

| It asks for | Required? | What it enables |
|---|---|---|
| A name for the system | yes | used for the output folder |
| `.tpr` (run input) | **yes** | everything |
| `.xtc` (trajectory) | **yes** | everything |
| final structure `.gro` | optional | with the topology: the non-bonded energy rerun |
| topology `.top` | optional | with a `.gro`: non-bonded energy over time; on its own: **MM/GBSA and MM/PBSA** |
| ligand pose `.sdf` | optional | typed contacts: H-bond, hydrophobic, pi–pi, pi–cation, salt bridge, with the residues and **occupancy** |

Press **Enter** to skip an optional file. After each system it asks **"Add another
system?"**, so you can queue many trajectories in one go.

Example session:

```
Enter 1, 2, or 3 [1]: >>> 3
Name for this system (e.g. AKT1_RI19): >>> AKT1_RI19
  path to .tpr (run input): >>> ~/runs/akt1_ri19/prod.tpr
  path to .xtc (trajectory): >>> ~/runs/akt1_ri19/prod.xtc
  path to final structure .gro (Enter to skip): >>> ~/runs/akt1_ri19/prod.gro
  path to topology .top (Enter to skip): >>> ~/runs/akt1_ri19/topol.top
  path to ligand pose .sdf for contacts (Enter to skip): >>> ~/runs/akt1_ri19/ligand.sdf
Add another system? [y/N]: >>> n
Run MD analysis (RMSD, RMSF, Rg, SASA, H-bonds, contacts, PCA, non-bonded, MM/GBSA)? [Y/n]: >>> y
Include MM/GBSA (and MM/PBSA)? [Y/n]: >>> y
Wait for analysis jobs to finish? [Y/n]: >>> y
Create publication-ready figures (300 dpi)? [Y/n]: >>> y
```

What you get without the optional files: RMSD, RMSF, radius of gyration, SASA, protein–
ligand H-bond counts and PCA, plus the 300 dpi figures. The ligand is detected as
anything in the trajectory that is not protein, water or the standard ions (`NA`, `CL`),
so keep the trajectory to protein + ligand + solvent. Your original files are **copied**
into `<workdir>/analysis_runs/<name>/`, so nothing of yours is modified.

### Changing your mind

A `--workdir` remembers the choice you made, so running the same command again simply
resumes. To start a different kind of run (say, analysis after an MD-only run), use a
**new folder**:

```bash
dockmd --workdir ~/my_study/run3
```

## What it asks you, in order

1. **Requirements** - checks Vina, the conda environments, GROMACS and PBS; installs
   anything missing. Then it asks whether you want the full pipeline, MD-only, or
   analysis-only (see [Three ways to start](#three-ways-to-start-you-do-not-have-to-run-everything)).
2. **Protein and ligand paths** — prepares the receptor and every ligand for docking.
3. **Binding site** - blind docking, site coordinates, or residues. For residues enter
   chain and number together: `A:25, B:25, A:27-30` (ranges allowed; a bare number like
   `84` means that residue on every chain). The tool lists the residues it found and
   warns about any that do not exist.
4. **Docking** - keeps the **top 3 poses** per ligand; prints a table of binding energy,
   protein–ligand non-bonded energy and a count of each contact type (hydrogen bonds,
   hydrophobic, pi–pi, pi–cation, salt bridges); writes `docking/ranking.csv` (best pose
   per compound, best first); and saves the **top 5 compounds** as ready-to-view
   protein–ligand complex PDBs in `docking/top_complexes/`.
5. **MD?** - production length and temperature. With more than one compound it shows
   the ranking and asks which to simulate: `all`, a number (top N), or names. It then
   finds a GROMACS GPU module, parameterizes the ligand, builds the system, equilibrates
   and runs MD on the GPU queue.
6. **Analysis?** - RMSD, RMSF, radius of gyration, SASA, H-bonds, typed protein-ligand
   contacts (H-bond / hydrophobic / pi-pi / pi-cation / salt bridge, with the residues
   and how often each is present over the run), PCA, non-bonded energy over the
   trajectory, MM/GBSA (+MM/PBSA). Every result is a CSV.
7. **Figures?** - 300 dpi PNGs.

## What you get (inside `--workdir`)

```
docking/summary.csv                         all ligands, top-3 poses, energies + contacts
docking/ranking.csv                         best pose per ligand, best first
docking/top_complexes/<lig>_complex.pdb     top-5 receptor+ligand complexes (view/MD-ready)
docking/interactions_detail.csv             one row per contact: type, residue, atoms, distance
docking/<lig>/top_poses/pose{1,2,3}.pdbqt + .sdf
md/<lig>/prod/md.xtc                        production trajectory
md/<lig>/analysis/rmsd.csv rmsf.csv gyrate.csv hbonds.csv nonbonded.csv
md/<lig>/analysis/contacts_per_frame.csv     typed contacts (H-bond/hydrophobic/pi/salt) per frame
md/<lig>/analysis/contacts_occupancy.csv     each residue contact: type, atoms, % frames, mean distance
md/<lig>/analysis/sasa.csv                  protein / ligand / complex SASA (nm^2) and
                                            buried interface area = (Sp + Sl - Sc) / 2
md/<lig>/analysis/pca_projection.csv pca_variance.csv
md/<lig>/analysis/mmgbsa/mmgbsa_delta_per_frame.csv   binding energy terms, 30 frames
md/<lig>/analysis/mmgbsa/mmpbsa_delta_per_frame.csv
md/<lig>/analysis/mmgbsa/mmgbsa_summary.csv           mean, SD, SEM of every term
md/<lig>/analysis/mmgbsa/energy_per_frame.csv         raw gmx_MMPBSA output (stacked tables)
md/<lig>/analysis/figures/*.png             300 dpi
```

**Docking table columns**: `affinity` (kcal/mol) is the Vina score (more negative =
stronger predicted binding); `intermolecular` and `protein_ligand_nonbonded` (kcal/mol)
come from a Vina score-only breakdown; `torsional` (kcal/mol) is the ligand flexibility
penalty. The next columns are **counts** of each non-bonded contact the pose makes with
the protein — `h_bonds`, `hydrophobic`, `pi_pi`, `pi_cation`, `salt_bridge` — detected
geometrically (PLIP-like cutoffs). Each type also has a `..._residues` column naming
the residues involved as `chain:residue(protein atom-ligand atom distance)`, for example
`A:ASP25(OD2-O45 2.9A)`; `interacting_residues` is the combined list of residues.
Hydrophobic contacts are counted once per residue (closest carbon pair). The console
prints these residue lists for the best poses, and `docking/interactions_detail.csv`
(plus `docking/<lig>/interactions.csv` for all kept poses) has one row per contact.
These are reported for every pose before any MD, so you can judge *how* and *with
which residues* a compound binds, not just how strongly.

## Virtual screening (many compounds)

Give the tool one multi-molecule `.sdf`, or a `.smi` with one line per compound. Each
line's second column becomes the compound name (otherwise `<file>_<line>`); duplicate
names get a numeric suffix. For screens (more than 25 compounds) it asks you to confirm
and defaults Vina exhaustiveness to 8 instead of 16. Compounds that fail 3D generation
are skipped with a warning. After docking, open `docking/ranking.csv`, then at the MD
step answer `top N` to carry only the best N compounds into simulation.

---

## What is already on the cluster vs. what gets installed

| Item | Source |
|---|---|
| AutoDock Vina 1.2.5 | linked from the system copy if present (`/usr/local/bin/vina`); downloaded to `~/bin` otherwise |
| GROMACS (GPU) | **must already exist** as a module (`module load gromacs/gpu/...`) |
| `gpcr_docking` conda env | installed into `~/.conda/envs` (RDKit, Meeko, PDBFixer, OpenMM) |
| `md_tools` conda env | installed into `~/.conda/envs` (AmberTools, acpype, MDAnalysis, gmx_MMPBSA) |

The installer downloads a small package manager (micromamba) from GitHub, falling back
to the conda-forge channel if GitHub is unreachable. You need internet on the login
node, about 6 GB of free home space, and permission to submit to a GPU queue and a CPU
queue.

## Cluster limits to know about

On the JIIT HPC the `gpu` queue allows each user 12 CPUs, 64 GB and 5 running jobs in
total. The tool requests 4 CPUs / 32 GB / 1 GPU per MD job, so up to three MD jobs per
user can run at once. Jobs wait in the queue when the GPU node is busy.

## Force field (MD)

- Protein: **AMBER99SB-ILDN** (bundled with GROMACS). Ligand: **GAFF2 / AM1-BCC** (acpype).
- TIP3P water, 0.15 M NaCl, dodecahedral box, Verlet cutoffs 1.0 nm, PME, LINCS on
  H-bonds, v-rescale thermostat, C-rescale barostat (isotropic), default 310 K, 2 fs.
- Trajectory frames: about 1000 per run (never denser than 1 ps).

## Membrane proteins

Docking works for any protein. The automatic MD build targets **soluble** proteins: a
membrane protein (for example an ABC transporter) needs a bilayer built around a
correctly oriented structure, which is not safe to automate blindly. Build the membrane
system first (an OPM-oriented PDB plus CHARMM-GUI, for example), and use this tool for
docking, or run MD on your own system.

## Using another cluster

The defaults match the JIIT HPC. On another PBS cluster set these before running:

```bash
export DOCKMD_GROMACS_MODULE="gromacs/2023.2-gpu"   # your GPU GROMACS module name
export DOCKMD_GPU_QUEUE="gpu"                        # your GPU queue
export DOCKMD_CPU_QUEUE="batch"                      # your CPU queue
```

Slurm is not supported yet: the job scripts use PBS (`qsub`, `qstat`).

## Troubleshooting

| Problem | What to do |
|---|---|
| `dockmd: command not found` | run `source ~/.bashrc`, or log out and in again |
| Install stopped half-way | run `bash ~/dockmd/install.sh` again; it resumes |
| `[FAIL] queue 'gpu' not visible` | ask the cluster admin for GPU queue access |
| MD job waits a long time | normal on a busy cluster; check `qstat -u $USER` |
| A step failed | read `~/my_study/run1/md/<ligand>/md.out` (MD) or `analysis.out` (analysis) |
| Want to re-check the install | `bash ~/dockmd/setup.sh --check` |
| A conda environment is broken | delete it (`rm -rf ~/.conda/envs/NAME`) and run `bash ~/dockmd/setup.sh` |

The install log is `~/.dockmd/setup.log`. Always keep `--workdir` under your home
directory: folders such as `/tmp` are invisible to the compute nodes, and the tool warns
you if you try.

## Keep in mind

- Vina scores are screening-grade; validate by redocking a known ligand.
- MM/GBSA and MM/PBSA give **relative** rankings, not absolute affinities, and need
  production runs much longer than the example given here (keep at least a 100 ns simulation).
- Blind docking covers the whole protein; a targeted site is more accurate.
- The receptor is rigid during docking.
- Ligand protonation is not adjusted for pH.

## License

MIT. See [LICENSE](LICENSE).
