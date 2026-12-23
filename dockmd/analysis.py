"""Trajectory analysis: RMSD, RMSF, Rg, SASA, H-bonds, PCA, non-bonded energy, MM/GBSA.

Outputs are CSV files under <system>/analysis. GROMACS tools handle PBC/fit,
H-bonds, and the non-bonded rerun; MDAnalysis handles RMSD/RMSF/Rg/PCA; gmx_MMPBSA
handles MM/GBSA (and MM/PBSA) on 30 evenly spaced frames. A typed protein-ligand
contact analysis (H-bond, hydrophobic, pi-pi, pi-cation, salt bridge) runs over
the trajectory and reports each contact's residue and occupancy.
"""

from __future__ import annotations

from pathlib import Path

from . import util
from .environ import CPU_QUEUE, GPU_QUEUE

MD_ENV_BIN = util.HOME / ".conda" / "envs" / "md_tools" / "bin"
# gpcr_docking has RDKit; used only to perceive the ligand chemistry once
GP_ENV_BIN = util.HOME / ".conda" / "envs" / "gpcr_docking" / "bin"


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
# topology from the .tpr; coordinates from the final .gro if present, else the
# trajectory (analysis-only runs may not ship a .gro)
gro = sysdir / "prod" / "md.gro"
coords = str(gro) if gro.exists() else str(sysdir / "prod" / "md.xtc")
u = mda.Universe(str(sysdir / "prod" / "md.tpr"), coords)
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


LIGROLES_PY = r'''
"""Perceive the ligand chemistry once (RDKit) -> analysis/ligand_roles.json.

The atom indices are 0-based in the SDF order, which equals the order of the
ligand atoms in the MD topology (acpype preserves input order), so the contact
script can map them straight onto the trajectory.
"""
import sys, json
from pathlib import Path
from rdkit import Chem

sysdir = Path(sys.argv[1])
out = sysdir / "analysis"; out.mkdir(exist_ok=True)
roles = {"n_atoms": 0, "elements": [], "donors": [], "acceptors": [],
         "hphob": [], "rings": [], "cations": [], "anions": []}
mol = None
try:
    supplier = Chem.SDMolSupplier(str(sysdir / "ligand_pose.sdf"), removeHs=False)
    mol = supplier[0] if len(supplier) else None
except Exception as e:
    print("ligand perception failed:", e)
if mol is not None:
    roles["n_atoms"] = mol.GetNumAtoms()
    roles["elements"] = [a.GetSymbol().upper() for a in mol.GetAtoms()]
    for atom in mol.GetAtoms():
        i = atom.GetIdx(); sym = atom.GetSymbol()
        hs = [n.GetIdx() for n in atom.GetNeighbors() if n.GetSymbol() == "H"]
        if sym in ("N", "O"):
            if hs:
                roles["donors"].append([i, hs])
            if sym == "O" or (sym == "N" and not hs) or atom.GetIsAromatic():
                roles["acceptors"].append(i)
        if sym == "C":
            polar = any(n.GetSymbol() in ("N", "O") for n in atom.GetNeighbors())
            if not polar:
                roles["hphob"].append(i)
        q = atom.GetFormalCharge()
        if q > 0:
            roles["cations"].append(i)
        elif q < 0:
            roles["anions"].append(i)
    for ring in mol.GetRingInfo().AtomRings():
        if all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in ring):
            roles["rings"].append(list(ring))
(out / "ligand_roles.json").write_text(json.dumps(roles))
print("ligand roles:", {k: (len(v) if isinstance(v, list) else v)
                         for k, v in roles.items()})
'''


CONTACTS_PY = r'''
"""Typed protein-ligand contacts along the trajectory (MDAnalysis).

Reuses the geometric criteria from the docking fingerprint (H-bond, hydrophobic,
pi-pi, pi-cation, salt bridge) but applies them to every sampled MD frame, then
reports how often each residue contact is present (occupancy).

Outputs:
  analysis/contacts_per_frame.csv   per-frame count of each interaction type
  analysis/contacts_occupancy.csv   residue, atoms, % frames present, mean distance
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import MDAnalysis as mda

HB, HP, PP, PC, SB = 3.5, 4.0, 5.5, 6.0, 4.0
AROMATIC_RING = {
    "PHE": ["CG","CD1","CD2","CE1","CE2","CZ"],
    "TYR": ["CG","CD1","CD2","CE1","CE2","CZ"],
    "HIS": ["CG","ND1","CD2","CE1","NE2"], "HID": ["CG","ND1","CD2","CE1","NE2"],
    "HIE": ["CG","ND1","CD2","CE1","NE2"], "HIP": ["CG","ND1","CD2","CE1","NE2"],
    "TRP": ["CD2","CE2","CE3","CZ2","CZ3","CH2"],
}
CATION_ATOMS = {"LYS": ["NZ"], "ARG": ["NE","NH1","NH2"], "HIP": ["ND1","NE2"]}
ANION_ATOMS = {"ASP": ["OD1","OD2"], "GLU": ["OE1","OE2"]}

sysdir = Path(sys.argv[1]); out = sysdir / "analysis"
rfile = out / "ligand_roles.json"
if not rfile.exists():
    raise SystemExit("no ligand_roles.json; contact analysis skipped")
roles = json.loads(rfile.read_text())

u = mda.Universe(str(sysdir / "prod" / "md.tpr"), str(out / "complex_fit.xtc"))
LIG_SEL = "not protein and not resname SOL HOH WAT NA CL"
lig = u.select_atoms(LIG_SEL)
prot = u.select_atoms("protein")
if len(lig) == 0 or len(prot) == 0:
    raise SystemExit("protein or ligand not found in trajectory")
if roles["n_atoms"] and len(lig) != roles["n_atoms"]:
    print("warning: ligand atom count mismatch (%d traj vs %d sdf); "
          "contact analysis skipped" % (len(lig), roles["n_atoms"]))
    raise SystemExit(0)

def elem_of(mass):
    if mass < 1.5: return "H"
    if 11 < mass < 13.5: return "C"
    if 13.5 < mass < 15.5: return "N"
    if 15.5 < mass < 17.5: return "O"
    if 31 < mass < 33.5: return "S"
    return "?"

# the roles indices assume the MD ligand order matches the SDF order (acpype
# preserves it); verify element-by-element and skip if anything disagrees
if roles.get("elements"):
    traj_el = [elem_of(a.mass) for a in lig]
    mism = sum(1 for e1, e2 in zip(traj_el, roles["elements"])
               if e1 != "?" and e1 != e2)
    if mism:
        print("warning: ligand atom order mismatch (%d atoms differ); "
              "contact analysis skipped" % mism)
        raise SystemExit(0)

lig_ix = lig.indices  # local -> global atom index
def L(i): return int(lig_ix[i])
lig_donors = [(L(h), [L(x) for x in hs]) for h, hs in roles["donors"]]
lig_acceptors = [L(i) for i in roles["acceptors"]]
lig_hphob = [L(i) for i in roles["hphob"]]
lig_rings = [[L(i) for i in r] for r in roles["rings"]]
lig_cat = [L(i) for i in roles["cations"]]
lig_ani = [L(i) for i in roles["anions"]]
lig_lab = {}
for k, a in enumerate(lig):
    lig_lab[int(a.index)] = elem_of(a.mass) + str(k + 1)

# receptor features (indices fixed; coordinates read per frame)
rec_donors, rec_acc, rec_hphob, rec_rings, rec_cat, rec_ani = [], [], [], [], [], []
for res in prot.residues:
    seg = (res.segid or "").strip()
    # drop auto-generated segids (seg_0_system1, SYSTEM, ...); keep real chain ids
    if seg.lower().startswith("seg_") or seg.upper() in ("", "SYSTEM", "SYST", "0"):
        seg = ""
    tag = (seg + ":" if seg else "") + "%s%d" % (res.resname, res.resid)
    name2idx = {a.name: int(a.index) for a in res.atoms}
    for a in res.atoms:
        e = elem_of(a.mass)
        if e in ("N", "O"):
            hidx = [int(b.index) for b in a.bonded_atoms if b.mass < 1.5]
            if hidx:
                rec_donors.append((int(a.index), hidx, tag, a.name))
            if e == "O" or not hidx:
                rec_acc.append((int(a.index), tag, a.name))
        if e == "C":
            if not any(elem_of(b.mass) in ("N", "O") for b in a.bonded_atoms):
                rec_hphob.append((int(a.index), tag, a.name))
    rn = AROMATIC_RING.get(res.resname)
    if rn and all(n in name2idx for n in rn):
        rec_rings.append(([name2idx[n] for n in rn], tag))
    for n in CATION_ATOMS.get(res.resname, []):
        if n in name2idx: rec_cat.append((name2idx[n], tag, n))
    for n in ANION_ATOMS.get(res.resname, []):
        if n in name2idx: rec_ani.append((name2idx[n], tag, n))

def angle_ok(d, h, a):
    v1, v2 = d - h, a - h
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 == 0 or n2 == 0: return True
    c = float(np.dot(v1, v2) / (n1 * n2))
    return np.degrees(np.arccos(max(-1.0, min(1.0, c)))) >= 120.0

def ring_centre(P, idxs): return P[idxs].mean(axis=0)

nfr = len(u.trajectory)
stride = max(1, nfr // 200)
per_frame = []
occ = {}  # key -> [count, dist_sum]
def bump(key, dist):
    e = occ.setdefault(key, [0, 0.0]); e[0] += 1; e[1] += dist

n_used = 0
for ts in u.trajectory[::stride]:
    P = u.atoms.positions
    n_used += 1
    seen = {"h_bond": set(), "hydrophobic": set(), "pi_pi": set(),
            "pi_cation": set(), "salt_bridge": set()}
    # hydrogen bonds
    for d, hs in lig_donors:
        for a, tag, aname in rec_acc:
            dist = np.linalg.norm(P[d] - P[a])
            if dist <= HB and any(angle_ok(P[d], P[h], P[a]) for h in hs):
                k = ("h_bond", tag, aname, lig_lab[d]); bump(k, dist); seen["h_bond"].add(k)
    for d, hs, tag, dname in rec_donors:
        for a in lig_acceptors:
            dist = np.linalg.norm(P[d] - P[a])
            if dist <= HB and any(angle_ok(P[d], P[h], P[a]) for h in hs):
                k = ("h_bond", tag, dname, lig_lab[a]); bump(k, dist); seen["h_bond"].add(k)
    # hydrophobic: closest carbon pair per residue this frame
    closest = {}
    for lc in lig_hphob:
        for rc, tag, rname in rec_hphob:
            dist = np.linalg.norm(P[lc] - P[rc])
            if dist <= HP and (tag not in closest or dist < closest[tag]):
                closest[tag] = dist
    for tag, dist in closest.items():
        k = ("hydrophobic", tag, "-", "-"); bump(k, dist); seen["hydrophobic"].add(k)
    # pi-pi
    for lr in lig_rings:
        lc = ring_centre(P, lr)
        for ridx, tag in rec_rings:
            dist = np.linalg.norm(lc - ring_centre(P, ridx))
            if dist <= PP:
                k = ("pi_pi", tag, "ring", "ring"); bump(k, dist); seen["pi_pi"].add(k)
    # pi-cation (ligand ring / receptor cation, and ligand cation / receptor ring)
    for lr in lig_rings:
        lc = ring_centre(P, lr)
        for c, tag, cname in rec_cat:
            dist = np.linalg.norm(lc - P[c])
            if dist <= PC:
                k = ("pi_cation", tag, cname, "ring"); bump(k, dist); seen["pi_cation"].add(k)
    for c in lig_cat:
        for ridx, tag in rec_rings:
            dist = np.linalg.norm(P[c] - ring_centre(P, ridx))
            if dist <= PC:
                k = ("pi_cation", tag, "ring", lig_lab[c]); bump(k, dist); seen["pi_cation"].add(k)
    # salt bridges
    for lc in lig_cat:
        for a, tag, aname in rec_ani:
            dist = np.linalg.norm(P[lc] - P[a])
            if dist <= SB:
                k = ("salt_bridge", tag, aname, lig_lab[lc]); bump(k, dist); seen["salt_bridge"].add(k)
    for la in lig_ani:
        for c, tag, cname in rec_cat:
            dist = np.linalg.norm(P[la] - P[c])
            if dist <= SB:
                k = ("salt_bridge", tag, cname, lig_lab[la]); bump(k, dist); seen["salt_bridge"].add(k)
    per_frame.append({"time_ns": u.trajectory.time / 1000.0,
                      "h_bonds": len(seen["h_bond"]),
                      "hydrophobic": len(seen["hydrophobic"]),
                      "pi_pi": len(seen["pi_pi"]),
                      "pi_cation": len(seen["pi_cation"]),
                      "salt_bridge": len(seen["salt_bridge"])})

pd.DataFrame(per_frame).round(4).to_csv(out / "contacts_per_frame.csv", index=False)
rows = []
for (typ, tag, pa, la), (cnt, dsum) in occ.items():
    rows.append({"type": typ, "residue": tag, "protein_atom": pa, "ligand_atom": la,
                 "occupancy_percent": round(100.0 * cnt / max(1, n_used), 1),
                 "mean_distance_A": round(dsum / cnt, 2)})
df = pd.DataFrame(rows)
if len(df):
    df = df.sort_values(["type", "occupancy_percent"], ascending=[True, False])
df.to_csv(out / "contacts_occupancy.csv", index=False)
print("contacts over %d frames; %d residue-contacts" % (n_used, len(rows)))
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
    (sysdir / "ligand_roles.py").write_text(LIGROLES_PY)
    (sysdir / "contacts.py").write_text(CONTACTS_PY)


def write_analysis_pbs(sysdir: Path, gmx: dict, md_env_py: str, gp_env_py: str,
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

# Typed protein-ligand contacts over the trajectory (H-bond, hydrophobic,
# pi-pi, pi-cation, salt bridge) with per-residue occupancy
"{gp_env_py}" ligand_roles.py "{sysdir}" || echo "ligand perception failed; contact analysis skipped"
"$PY" contacts.py "{sysdir}" || echo "contact-type analysis failed"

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
# needs the topology and a compatible structure; skipped if either is missing
RERUN_STRUCT=""
[[ -f npt.gro ]] && RERUN_STRUCT=npt.gro
[[ -z "$RERUN_STRUCT" && -f prod/md.gro ]] && RERUN_STRUCT=prod/md.gro
if [[ -f topol.top && -n "$RERUN_STRUCT" ]]; then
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
$GMX grompp -f analysis/rerun.mdp -c "$RERUN_STRUCT" -p topol.top -n "$NDX" \\
  -o analysis/rerun.tpr -maxwarn 3
mpirun -np 1 --bind-to none $GMX mdrun -s analysis/rerun.tpr -rerun prod/md.xtc \\
  -deffnm analysis/rerun -ntomp 8 -nb cpu -pme cpu
printf "Coul-SR:Protein-LIG\\nLJ-SR:Protein-LIG\\n" | $GMX energy -f analysis/rerun.edr \\
  -o analysis/nonbonded.xvg
else
  echo "no topology/structure; skipping non-bonded rerun"
fi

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
    gp_env_py = str(GP_ENV_BIN / "python")
    gmx = dict(gmx)
    gmx.setdefault("gcc", "gcc/12.2.0")
    gmx.setdefault("cuda_lib",
                   "/cm/shared/apps/cuda12.2/toolkit/12.2.2/targets/x86_64-linux/lib")
    return write_analysis_pbs(sysdir, gmx, md_env_py, gp_env_py, do_mmgbsa=do_mmgbsa)
