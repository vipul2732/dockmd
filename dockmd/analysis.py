"""Trajectory analysis: RMSD, RMSF, Rg, SASA, H-bonds, PCA, non-bonded energy, MM/GBSA.

Outputs are CSV files under <system>/analysis. GROMACS tools handle PBC/fit,
H-bonds, and the non-bonded rerun; MDAnalysis handles RMSD/RMSF/Rg/PCA; gmx_MMPBSA
handles MM/GBSA (and MM/PBSA) on 30 evenly spaced frames.
"""

from __future__ import annotations

from pathlib import Path

from . import util
from .environ import CPU_QUEUE, GPU_QUEUE

MD_ENV_BIN = util.HOME / ".conda" / "envs" / "md_tools" / "bin"


METRICS_PY = r'''
"""RMSD, RMSF, Rg, PCA via MDAnalysis; also writes 30 frames for MM/GBSA."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
from MDAnalysis.analysis.pca import PCA

sysdir = Path(sys.argv[1])
out = sysdir / "analysis"; out.mkdir(exist_ok=True)
tpr = str(sysdir / "prod" / "md.tpr")
xtc = str(out / "complex_fit.xtc")

u = mda.Universe(tpr, xtc)
prot = u.select_atoms("protein")
backbone = u.select_atoms("protein and backbone")
# the ligand's residue name comes from acpype (often MOL), so select it as
# "everything that is not protein, water or ions"
LIG_SEL = "not protein and not resname SOL HOH WAT NA CL"
ligand = u.select_atoms(LIG_SEL)
if len(ligand) == 0:
    raise SystemExit("ligand atoms not found in the trajectory topology")

# RMSD (backbone + ligand), fitted on backbone
R = rms.RMSD(u, u, select="protein and backbone", groupselections=[LIG_SEL])
R.run()
cols = {"time_ns": R.results.rmsd[:, 1] / 1000.0,
        "backbone_rmsd_A": R.results.rmsd[:, 2]}
if len(ligand):
    cols["ligand_rmsd_A"] = R.results.rmsd[:, 3]
pd.DataFrame(cols).to_csv(out / "rmsd.csv", index=False)

# RMSF per residue (CA), on an averaged reference
aligner = align.AlignTraj(u, u, select="protein and name CA", in_memory=True).run()
ca = u.select_atoms("protein and name CA")
rf = rms.RMSF(ca).run()
pd.DataFrame({"resid": ca.resids, "resname": ca.resnames,
             "rmsf_A": rf.results.rmsf}).to_csv(out / "rmsf.csv", index=False)

# Radius of gyration over time
rg_t, rg_v = [], []
for ts in u.trajectory:
    rg_t.append(u.trajectory.time / 1000.0)
    rg_v.append(prot.radius_of_gyration())
pd.DataFrame({"time_ns": rg_t, "rg_A": rg_v}).to_csv(out / "gyrate.csv", index=False)

# PCA on protein CA
pca = PCA(u, select="protein and name CA", align=True).run()
n = min(3, pca.results.p_components.shape[1])
proj = pca.transform(ca, n_components=n)
dfp = pd.DataFrame(proj, columns=[f"PC{i+1}" for i in range(n)])
dfp.insert(0, "frame", np.arange(len(dfp)))
dfp.to_csv(out / "pca_projection.csv", index=False)
var = pca.results.variance[:n] / pca.results.variance.sum()
pd.DataFrame({"component": [f"PC{i+1}" for i in range(n)],
             "explained_variance_ratio": var}).to_csv(
    out / "pca_variance.csv", index=False)

# 30 evenly spaced frames for MM/GBSA
nfr = len(u.trajectory)
pick = [int(round(i * (nfr - 1) / 29)) for i in range(30)] if nfr >= 30 else list(range(nfr))
with mda.Writer(str(out / "mmpbsa_frames.xtc"), n_atoms=u.atoms.n_atoms) as w:
    for i, ts in enumerate(u.trajectory):
        if i in pick:
            w.write(u.atoms)
print("metrics written:", nfr, "frames")
'''


MKNDX_PY = r'''
"""Write a named index file (no fragile group numbers)."""
import sys
from pathlib import Path
import MDAnalysis as mda

sysdir = Path(sys.argv[1])
# topology from the .tpr, coordinates from the final .gro (needed to write groups)
u = mda.Universe(str(sysdir / "prod" / "md.tpr"), str(sysdir / "prod" / "md.gro"))
ndx = str(sysdir / "analysis" / "index.ndx")
LIG_SEL = "not protein and not resname SOL HOH WAT NA CL"
if len(u.select_atoms(LIG_SEL)) == 0:
    raise SystemExit("ligand atoms not found in prod/md.tpr")
groups = {
    "System": u.atoms,
    "Protein": u.select_atoms("protein"),
    "Backbone": u.select_atoms("protein and backbone"),
    "LIG": u.select_atoms(LIG_SEL),
    "Protein_LIG": u.select_atoms("protein or (" + LIG_SEL + ")"),
}
first = True
for name, ag in groups.items():
    if len(ag) == 0:
        continue
    ag.write(ndx, name=name, mode="w" if first else "a")
    first = False
print("wrote", ndx)
'''


SASA_CSV_PY = r'''
"""Combine the three gmx sasa outputs into analysis/sasa.csv.

interface_area_nm2 = (SASA_protein + SASA_ligand - SASA_complex) / 2
  = surface buried when the ligand binds (each side counted once).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

an = Path(sys.argv[1])

def load(name):
    f = an / ("sasa_" + name + ".xvg")
    if not f.exists():
        raise SystemExit("missing " + str(f))
    rows = [l.split() for l in f.read_text().splitlines() if l and l[0] not in "#@"]
    arr = np.array([[float(x) for x in r[:2]] for r in rows])
    return arr[:, 0], arr[:, 1]

t, prot = load("protein")
_, lig = load("ligand")
_, com = load("complex")
df = pd.DataFrame({"time_ns": t, "protein_sasa_nm2": prot, "ligand_sasa_nm2": lig,
                   "complex_sasa_nm2": com,
                   "interface_area_nm2": (prot + lig - com) / 2.0})
df.round(4).to_csv(an / "sasa.csv", index=False)
print("wrote", an / "sasa.csv", len(df), "frames")
'''


MMCSV_PY = r'''
"""Split gmx_MMPBSA's stacked energy_per_frame.csv into clean tables.

Writes (in the given folder):
  mmgbsa_delta_per_frame.csv / mmpbsa_delta_per_frame.csv  (binding energy terms per frame)
  mmgbsa_summary.csv                                        (mean, SD, SEM per term, both methods)
"""
import sys
from io import StringIO
from pathlib import Path
import pandas as pd

d = Path(sys.argv[1])
src = d / "energy_per_frame.csv"
if not src.exists():
    raise SystemExit("no energy_per_frame.csv in " + str(d))

method = None
cur = None
tables = {}
for line in src.read_text().splitlines():
    s = line.strip()
    if s.startswith("GENERALIZED BORN"):
        method, cur = "mmgbsa", None
    elif s.startswith("POISSON BOLTZMANN"):
        method, cur = "mmpbsa", None
    elif s.endswith("Energy Terms"):
        cur = []
        tables[(method, s.split()[0].lower())] = cur
    elif not s:
        cur = None
    elif cur is not None:
        cur.append(s)

summary = []
for (m, term), rows in tables.items():
    if term != "delta" or not rows:
        continue
    df = pd.read_csv(StringIO("\n".join(rows)))
    df = df.rename(columns={"Frame #": "frame"})
    df.to_csv(d / (m + "_delta_per_frame.csv"), index=False)
    for col in df.columns[1:]:
        v = df[col].astype(float)
        summary.append({"method": m.upper(), "term": col,
                        "mean_kcal_mol": v.mean(), "sd": v.std(ddof=1) if len(v) > 1 else 0.0,
                        "sem": v.sem() if len(v) > 1 else 0.0, "n_frames": len(v)})
pd.DataFrame(summary).round(3).to_csv(d / "mmgbsa_summary.csv", index=False)
print("wrote MM/GBSA tables:", sorted(p.name for p in d.glob("mm*_delta_per_frame.csv")) + ["mmgbsa_summary.csv"])
'''


def write_metrics(sysdir: Path) -> None:
    (sysdir / "metrics.py").write_text(METRICS_PY)
    (sysdir / "mkndx.py").write_text(MKNDX_PY)
    (sysdir / "mmcsv.py").write_text(MMCSV_PY)
    (sysdir / "sasa_csv.py").write_text(SASA_CSV_PY)


def write_analysis_pbs(sysdir: Path, gmx: dict, md_env_py: str,
                       do_mmgbsa: bool = True) -> Path:
    pbs = sysdir / "analysis.pbs"
    mmgbsa_block = _MMGBSA_BLOCK if do_mmgbsa else "echo 'MM/GBSA skipped'\n"
    pbs.write_text(f"""#!/bin/bash
#PBS -N dockmd_an
#PBS -q {CPU_QUEUE}
#PBS -l select=1:ncpus=8:mem=32gb
#PBS -l walltime=24:00:00
#PBS -j oe
set -eo pipefail
cd "{sysdir}"
module load {gmx['gcc']}
module load {gmx['module']}
export LD_LIBRARY_PATH={gmx['cuda_lib']}:${{LD_LIBRARY_PATH:-}}
GMX="$(command -v gmx_mpi || command -v gmx || true)"
[[ -n "$GMX" ]] || {{ echo "gmx_mpi/gmx not found after loading {gmx['module']}"; exit 1; }}
echo "using GROMACS: $GMX"
PY="{md_env_py}"
mkdir -p "$HOME/bin_gmx"; ln -sf "$GMX" "$HOME/bin_gmx/gmx"
export PATH="$HOME/bin_gmx:$PATH:$(dirname "$PY")"   # module mpirun must win for GROMACS
export AMBERHOME="$(dirname "$(dirname "$PY")")"
mkdir -p analysis

TPR=prod/md.tpr
XTC=prod/md.xtc
NDX=analysis/index.ndx

# named index groups (System, Protein, Backbone, LIG, Protein_LIG) via MDAnalysis
"$PY" mkndx.py "{sysdir}"

# PBC fix + backbone fit
printf "Protein\\nSystem\\n" | $GMX trjconv -s "$TPR" -f "$XTC" -n "$NDX" \\
  -pbc mol -center -ur compact -o analysis/complex_mol.xtc
printf "Backbone\\nSystem\\n" | $GMX trjconv -s "$TPR" -f analysis/complex_mol.xtc -n "$NDX" \\
  -fit rot+trans -o analysis/complex_fit.xtc
rm -f analysis/complex_mol.xtc

# RMSD / RMSF / Rg / PCA + 30 MM/GBSA frames (MDAnalysis)
"$PY" metrics.py "{sysdir}"

# H-bonds protein<->ligand
printf "Protein\\nLIG\\n" | $GMX hbond -s "$TPR" -f analysis/complex_fit.xtc -n "$NDX" \\
  -num analysis/hbnum.xvg -tu ns || true

# SASA of protein, ligand and complex (probe 0.14 nm) -> sasa.csv with interface area
for PAIR in Protein:protein LIG:ligand Protein_LIG:complex; do
  G="${{PAIR%%:*}}"; N="${{PAIR##*:}}"
  printf "$G\\n$G\\n" | $GMX sasa -s "$TPR" -f analysis/complex_fit.xtc -n "$NDX" \\
    -o analysis/sasa_$N.xvg -tu ns || true
done
"$PY" sasa_csv.py analysis || echo "could not build sasa.csv"

# Non-bonded protein-ligand energy over the whole trajectory (zero-step rerun)
cat > analysis/rerun.mdp <<EOF
integrator   = md
dt           = 0.002
nsteps       = 0
cutoff-scheme= Verlet
nstlist      = 20
rlist        = 1.0
vdwtype      = cutoff
rvdw         = 1.0
coulombtype  = PME
rcoulomb     = 1.0
constraints  = h-bonds
nstenergy    = 1
energygrps   = Protein LIG
EOF
$GMX grompp -f analysis/rerun.mdp -c npt.gro -p topol.top -n "$NDX" \\
  -o analysis/rerun.tpr -maxwarn 3
mpirun -np 1 --bind-to none $GMX mdrun -s analysis/rerun.tpr -rerun prod/md.xtc \\
  -deffnm analysis/rerun -ntomp 8 -nb cpu -pme cpu
printf "Coul-SR:Protein-LIG\\nLJ-SR:Protein-LIG\\n" | $GMX energy -f analysis/rerun.edr \\
  -o analysis/nonbonded.xvg

# Convert the xvg outputs to CSV
"$PY" - "{sysdir}" <<'PYEOF'
import sys, glob
from pathlib import Path
out = Path(sys.argv[1]) / "analysis"
def xvg_to_csv(xvg, csv, headers):
    if not Path(xvg).exists():
        return
    rows = []
    for line in Path(xvg).read_text().splitlines():
        if line and not line[0] in "#@":
            rows.append(line.split())
    with open(csv, "w") as fh:
        fh.write(",".join(headers) + "\\n")
        for r in rows:
            fh.write(",".join(r[:len(headers)]) + "\\n")
xvg_to_csv(out/"hbnum.xvg", out/"hbonds.csv", ["time_ns","n_hbonds","pairs_within_0.35nm"])
xvg_to_csv(out/"nonbonded.xvg", out/"nonbonded.csv", ["time_ps","coulomb_kJ_mol","lj_kJ_mol"])
print("xvg -> csv done")
PYEOF

{mmgbsa_block}
echo "ANALYSIS FINISHED {sysdir.name}"
""")
    return pbs


_MMGBSA_BLOCK = r"""
# MM/GBSA (and MM/PBSA) on 30 frames; receptor=Protein, ligand=LIG
mkdir -p analysis/mmgbsa
cat > analysis/mmgbsa/mmpbsa.in <<EOF
&general
  startframe=1, endframe=30, interval=1, verbose=1, keep_files=0,
/
&gb
  igb=5, saltcon=0.150,
/
&pb
  istrng=0.150,
/
EOF
cd analysis/mmgbsa
# gmx_MMPBSA uses the md_tools MPI + AmberTools; keep that PATH change local
( export PATH="$HOME/bin_gmx:$(dirname "$PY"):$PATH"
  mpirun --oversubscribe -np 8 gmx_MMPBSA -O -i mmpbsa.in \
    -cs ../../$TPR -ci ../index.ndx -cg Protein LIG \
    -ct ../mmpbsa_frames.xtc -cp ../../topol.top \
    -o FINAL_RESULTS.dat -eo energy_per_frame.csv -nogui ) || \
  echo "gmx_MMPBSA failed; check analysis/mmgbsa for logs"
cd ../..
"$PY" mmcsv.py analysis/mmgbsa || echo "could not build MM/GBSA CSV tables"
"""


def build(sysdir: Path, gmx: dict, do_mmgbsa: bool = True) -> Path:
    write_metrics(sysdir)
    md_env_py = str(MD_ENV_BIN / "python")
    gmx = dict(gmx)
    gmx.setdefault("gcc", "gcc/12.2.0")
    gmx.setdefault("cuda_lib",
                   "/cm/shared/apps/cuda12.2/toolkit/12.2.2/targets/x86_64-linux/lib")
    return write_analysis_pbs(sysdir, gmx, md_env_py, do_mmgbsa=do_mmgbsa)
