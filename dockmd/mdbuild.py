"""Generate the MD system build + run scripts for one protein-ligand complex.

Force field: AMBER99SB-ILDN for the protein (bundled with GROMACS) and
GAFF2/AM1-BCC for the ligand (acpype). This pairing is self-contained and needs
no external force-field download, so it works for any globular protein.

Membrane proteins need a pre-oriented/pre-built bilayer; this module targets
soluble complexes. See README for the membrane route.

Everything heavy (acpype, pdb2gmx, solvate, grompp, mdrun) runs inside one PBS
GPU job so the login node stays idle.
"""

from __future__ import annotations

import shutil
from pathlib import Path

from . import util
from .environ import CPU_QUEUE, GPU_QUEUE

MD_ENV_BIN = util.HOME / ".conda" / "envs" / "md_tools" / "bin"


# --------------------------------------------------------------------------- #
# mdp files
# --------------------------------------------------------------------------- #
def _common_block() -> str:
    return (
        "cutoff-scheme           = Verlet\n"
        "nstlist                 = 20\n"
        "rlist                   = 1.0\n"
        "vdwtype                 = cutoff\n"
        "rvdw                    = 1.0\n"
        "coulombtype             = PME\n"
        "rcoulomb                = 1.0\n"
        "constraints             = h-bonds\n"
        "constraint_algorithm    = LINCS\n"
    )


def write_mdps(sysdir: Path, temperature: float, prod_ns: float) -> None:
    nsteps_prod = int(round(prod_ns * 1000 / 0.002))  # 2 fs steps
    # ~1000 frames per run, but never denser than every 1 ps (500 steps)
    frame_steps = max(500, int(round(nsteps_prod / 1000 / 500.0)) * 500)
    (sysdir / "em.mdp").write_text(
        "integrator              = steep\n"
        "emtol                   = 1000.0\n"
        "emstep                  = 0.01\n"
        "nsteps                  = 50000\n" + _common_block()
    )
    (sysdir / "nvt.mdp").write_text(
        "define                  = -DPOSRES\n"
        "integrator              = md\n"
        "dt                      = 0.001\n"
        "nsteps                  = 100000\n"
        "nstxout-compressed      = 5000\n"
        "nstenergy               = 500\n"
        "nstlog                  = 500\n" + _common_block() +
        "tcoupl                  = v-rescale\n"
        "tc-grps                 = Protein Non-Protein\n"
        "tau_t                   = 0.1 0.1\n"
        f"ref_t                   = {temperature} {temperature}\n"
        "pcoupl                  = no\n"
        "gen_vel                 = yes\n"
        f"gen_temp                = {temperature}\n"
        "gen_seed                = 42\n"
        "continuation            = no\n"
    )
    (sysdir / "npt.mdp").write_text(
        "define                  = -DPOSRES\n"
        "integrator              = md\n"
        "dt                      = 0.002\n"
        "nsteps                  = 250000\n"
        "nstxout-compressed      = 5000\n"
        "nstenergy               = 500\n"
        "nstlog                  = 500\n" + _common_block() +
        "tcoupl                  = v-rescale\n"
        "tc-grps                 = Protein Non-Protein\n"
        "tau_t                   = 0.1 0.1\n"
        f"ref_t                   = {temperature} {temperature}\n"
        "pcoupl                  = C-rescale\n"
        "pcoupltype              = isotropic\n"
        "tau_p                   = 2.0\n"
        "ref_p                   = 1.0\n"
        "compressibility         = 4.5e-5\n"
        "refcoord-scaling        = com\n"
        "gen_vel                 = no\n"
        "continuation            = yes\n"
    )
    (sysdir / "md.mdp").write_text(
        "integrator              = md\n"
        "dt                      = 0.002\n"
        f"nsteps                  = {nsteps_prod}\n"
        f"nstxout-compressed      = {frame_steps}\n"
        f"nstenergy               = {frame_steps}\n"
        f"nstlog                  = {frame_steps}\n" + _common_block() +
        "tcoupl                  = v-rescale\n"
        "tc-grps                 = Protein Non-Protein\n"
        "tau_t                   = 0.1 0.1\n"
        f"ref_t                   = {temperature} {temperature}\n"
        "pcoupl                  = C-rescale\n"
        "pcoupltype              = isotropic\n"
        "tau_p                   = 2.0\n"
        "ref_p                   = 1.0\n"
        "compressibility         = 4.5e-5\n"
        "gen_vel                 = yes\n"
        f"gen_temp                = {temperature}\n"
        "gen_seed                = -1\n"
        "continuation            = no\n"
    )


# --------------------------------------------------------------------------- #
# assemble.py (runs inside the job, md_tools python)
# --------------------------------------------------------------------------- #
ASSEMBLE_PY = r'''
"""Parameterize the ligand with acpype and merge it into the protein topology."""
import os, re, shutil, subprocess, sys
from pathlib import Path

sysdir = Path(sys.argv[1])
pose_sdf = Path(sys.argv[2])
formal_charge = int(sys.argv[3])
os.chdir(sysdir)

# 1. Ligand parameters (GAFF2 / AM1-BCC)
if not Path("LIG.acpype/LIG_GMX.itp").exists():
    envbin = Path(sys.executable).parent          # md_tools/bin
    env = dict(os.environ)
    env["PATH"] = str(envbin) + os.pathsep + env.get("PATH", "")
    subprocess.run([str(envbin / "acpype"), "-i", str(pose_sdf), "-b", "LIG",
                    "-n", str(formal_charge), "-a", "gaff2", "-c", "bcc"],
                   check=True, env=env)
lig_itp = Path("LIG.acpype/LIG_GMX.itp").read_text().splitlines(keepends=True)

# split [ atomtypes ] from the rest
atomtypes, rest, cur = [], [], None
for line in lig_itp:
    s = line.strip()
    if s.startswith("[") and s.endswith("]"):
        cur = s.strip("[] ").strip()
    if cur == "atomtypes":
        atomtypes.append(line)
    else:
        rest.append(line)
Path("lig_atomtypes.itp").write_text("".join(atomtypes))
# add position restraints hook
rest_text = "".join(rest).rstrip() + '\n\n#ifdef POSRES_LIG\n#include "posre_lig.itp"\n#endif\n'
Path("lig.itp").write_text(rest_text)

# position restraints on ligand heavy atoms
heavy = []
in_atoms = False
for line in rest:
    s = line.strip()
    if s.startswith("["):
        in_atoms = s.strip("[] ").strip() == "atoms"
        continue
    if in_atoms and s and not s.startswith(";"):
        parts = s.split()
        if len(parts) >= 8 and float(parts[7]) > 2.0:
            heavy.append(int(parts[0]))
with open("posre_lig.itp", "w") as fh:
    fh.write("[ position_restraints ]\n")
    for a in heavy:
        fh.write(f"{a:6d}    1  1000  1000  1000\n")

# 2. Merge coordinates: protein conf.gro + ligand LIG_GMX.gro -> complex.gro
def read_gro(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    return lines[0], lines[2:2+n], lines[2+n]

_, prot_atoms, _ = read_gro("protein.gro")
_, lig_atoms, box = read_gro("LIG.acpype/LIG_GMX.gro")
atoms = prot_atoms + lig_atoms
with open("complex.gro", "w") as fh:
    fh.write("protein-ligand complex\n")
    fh.write(f"{len(atoms)}\n")
    for i, a in enumerate(atoms, 1):
        # renumber atom index (columns 15-20)
        fh.write(a[:15] + f"{i % 100000:5d}" + a[20:] + "\n")
    fh.write(box + "\n")

# 3. Edit topol.top: atomtypes near the top, lig.itp before [ system ], LIG molecule
top = Path("topol.top").read_text().splitlines(keepends=True)
out, inserted_at, inserted_lig = [], False, False
for line in top:
    if (not inserted_at) and line.strip().startswith('#include') and 'forcefield.itp' in line:
        out.append(line)
        out.append('#include "lig_atomtypes.itp"\n')
        inserted_at = True
        continue
    if (not inserted_lig) and line.strip().lower().startswith('[ system ]'):
        out.append('; Include ligand topology\n#include "lig.itp"\n\n')
        inserted_lig = True
    out.append(line)
text = "".join(out)
# append ligand to [ molecules ]
lig_name = "LIG"
for line in rest:
    s = line.strip()
    if s and not s.startswith(";") and not s.startswith("["):
        # first data line after [ moleculetype ]
        pass
# find the molecule name declared in lig.itp
m = re.search(r"\[\s*moleculetype\s*\]\s*\n(?:\s*;.*\n)*\s*(\S+)", "".join(rest))
if m:
    lig_name = m.group(1)
if not text.rstrip().endswith(f"{lig_name}"):
    text = text.rstrip() + f"\n{lig_name}                 1\n"
Path("topol.top").write_text(text)
print("assembled complex.gro and topol.top; ligand =", lig_name)
'''


def write_assemble(sysdir: Path) -> None:
    (sysdir / "assemble.py").write_text(ASSEMBLE_PY)


# --------------------------------------------------------------------------- #
# PBS: build + equilibrate + produce
# --------------------------------------------------------------------------- #
def write_md_pbs(sysdir: Path, gmx: dict, md_env_py: str,
                 receptor_pdb: Path, pose_sdf: Path, formal_charge: int) -> Path:
    pbs = sysdir / "md.pbs"
    pbs.write_text(f"""#!/bin/bash
#PBS -N dockmd
#PBS -q {GPU_QUEUE}
#PBS -l select=1:ncpus=4:mem=32gb:ngpus=1
#PBS -l walltime=300:00:00
#PBS -j oe
set -euo pipefail
cd "{sysdir}"
module load {gmx['gcc']}
module load {gmx['module']}
export LD_LIBRARY_PATH={gmx['cuda_lib']}:${{LD_LIBRARY_PATH:-}}
GMX="$(command -v gmx_mpi || command -v gmx || true)"
[[ -n "$GMX" ]] || {{ echo "gmx_mpi/gmx not found after loading {gmx['module']}"; exit 1; }}
echo "using GROMACS: $GMX"
PY="{md_env_py}"
export PATH="$PATH:$(dirname "$PY")"

finished() {{ grep -q "Finished mdrun" "$1" 2>/dev/null; }}

# 1. protein topology (AMBER99SB-ILDN + TIP3P)
if [[ ! -f protein.gro ]]; then
  $GMX pdb2gmx -f "{receptor_pdb}" -o protein.gro -p topol.top -i posre.itp \\
    -ff amber99sb-ildn -water tip3p -ignh
fi

# 2. ligand params + merge
if [[ ! -f complex.gro ]]; then
  "$PY" assemble.py "{sysdir}" "{pose_sdf}" {formal_charge}
fi

# 3. box, solvate, neutralize (0.15 M NaCl)
if [[ ! -f system.gro ]]; then
  $GMX editconf -f complex.gro -o box.gro -c -d 1.2 -bt dodecahedron
  $GMX solvate -cp box.gro -cs spc216.gro -p topol.top -o solv.gro
  cat > ions.mdp <<EOF
integrator = steep
nsteps     = 0
EOF
  $GMX grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 2
  printf "SOL\\n" | $GMX genion -s ions.tpr -o system.gro -p topol.top \\
    -neutral -conc 0.15 -pname NA -nname CL
fi

# 4. minimize
if ! finished em.log; then
  $GMX grompp -f em.mdp -c system.gro -p topol.top -o em.tpr -maxwarn 2
  mpirun -np 1 --bind-to none $GMX mdrun -deffnm em -ntomp 4 -nb gpu -pin on -tunepme no
fi

# 5. NVT then NPT (position-restrained)
if ! finished nvt.log; then
  $GMX grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 2
  mpirun -np 1 --bind-to none $GMX mdrun -deffnm nvt -ntomp 4 -nb gpu -pin on -tunepme no
fi
if ! finished npt.log; then
  $GMX grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 2
  mpirun -np 1 --bind-to none $GMX mdrun -deffnm npt -ntomp 4 -nb gpu -update cpu -pin on -tunepme no
fi

# 6. production
mkdir -p prod
$GMX grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o prod/md.tpr -maxwarn 2
EXTRA=()
[[ -f prod/md.cpt ]] && EXTRA+=(-cpi prod/md.cpt)
mpirun -np 1 --bind-to none $GMX mdrun -deffnm prod/md \\
  -ntomp 4 -nb gpu -pme gpu -update cpu -pin on -tunepme no -cpt 15 "${{EXTRA[@]}}"
echo "MD FINISHED {sysdir.name}"
""")
    return pbs


def build(sysdir: Path, receptor_pdb: Path, pose_sdf: Path, formal_charge: int,
          temperature: float, prod_ns: float, gmx: dict) -> Path:
    sysdir.mkdir(parents=True, exist_ok=True)
    # keep the docked pose beside the system so the analysis job can perceive the
    # ligand chemistry (donors/acceptors/aromatic rings) for contact analysis
    try:
        shutil.copyfile(pose_sdf, sysdir / "ligand_pose.sdf")
    except OSError:
        pass
    write_mdps(sysdir, temperature, prod_ns)
    write_assemble(sysdir)
    md_env_py = str(MD_ENV_BIN / "python")
    gmx = dict(gmx)
    gmx.setdefault("gcc", "gcc/12.2.0")
    gmx.setdefault("cuda_lib",
                   "/cm/shared/apps/cuda12.2/toolkit/12.2.2/targets/x86_64-linux/lib")
    return write_md_pbs(sysdir, gmx, md_env_py, receptor_pdb, pose_sdf, formal_charge)
