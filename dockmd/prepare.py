"""Receptor and ligand preparation, run inside the gpcr_docking env.

Receptor: PDBFixer adds missing atoms + hydrogens at pH 7.4, then Meeko writes
the rigid-receptor PDBQT. Ligand: RDKit reads the file, embeds a 3D conformer if
needed, protonates, and Meeko writes the ligand PDBQT.
"""

from __future__ import annotations

from pathlib import Path

from . import util

ENV_BIN = util.HOME / ".conda" / "envs" / "gpcr_docking" / "bin"


def _py() -> str:
    return str(ENV_BIN / "python")


def _disulfide_template(pdb: Path, cutoff: float = 2.3) -> str:
    """Meeko --set_template string (e.g. 'A:42,97=CYX') for disulfide cysteines.

    Cysteines whose SG atoms are within `cutoff` A are bonded; PDBFixer has already
    removed their HG, so Meeko must match them to the CYX template.
    """
    sg = []
    for line in pdb.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "SG" \
                and line[17:20].strip() in ("CYS", "CYX"):
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                sg.append((line[21:22].strip() or "A", int(line[22:26]), xyz))
            except ValueError:
                continue
    chains: dict[str, set[int]] = {}
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            d = sum((a - b) ** 2 for a, b in zip(sg[i][2], sg[j][2])) ** 0.5
            if d <= cutoff:
                for k in (i, j):
                    chains.setdefault(sg[k][0], set()).add(sg[k][1])
    return ",".join(f"{c}:{','.join(str(n) for n in sorted(r))}=CYX"
                    for c, r in sorted(chains.items()))


_API_FALLBACK = r"""
from pathlib import Path
from meeko import PDBQTWriterLegacy, Polymer
from meeko.cli.mk_prepare_receptor import parse_cmdline_res_assign
pdb, out, template = {pdb!r}, {out!r}, {template!r}
polymer = Polymer.from_pdb_string(
    Path(pdb).read_text(),
    set_template=parse_cmdline_res_assign(template) if template else {{}},
    forgive_extra_bonds=True)
rigid, flexible = PDBQTWriterLegacy.write_from_polymer(polymer)
Path(out).write_text(rigid)
print('receptor written via Meeko API; flexible residues:', bool(flexible))
"""


def prepare_receptor(receptor_in: Path, outdir: Path, ph: float = 7.4) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    fixed = outdir / "receptor_H.pdb"
    pdbqt = outdir / "receptor.pdbqt"
    log = outdir / "prepare.log"
    script = outdir / "_fix_receptor.py"
    script.write_text(
        "from pdbfixer import PDBFixer\n"
        "from openmm.app import PDBFile\n"
        f"f = PDBFixer(filename={str(receptor_in)!r})\n"
        "f.removeHeterogens(keepWater=False)\n"
        "f.findMissingResidues(); f.missingResidues = {}\n"
        "f.findMissingAtoms(); f.addMissingAtoms(seed=42)\n"
        f"f.addMissingHydrogens({ph})\n"
        f"PDBFile.writeFile(f.topology, f.positions, open({str(fixed)!r}, 'w'), keepIds=True)\n"
    )
    util.run([_py(), str(script)], log=log)

    template = _disulfide_template(fixed)
    if template:
        util.say(f"  disulfide cysteines detected -> CYX template: {template}")
    # 1) Meeko CLI (same form that works in the GPCR project)
    cmd = [_py(), str(ENV_BIN / "mk_prepare_receptor.py"), "--read_pdb", str(fixed),
           "-p", str(pdbqt), "--forgive_extra_bonds"]
    if template:
        cmd += ["--set_template", template]
    util.run(cmd, check=False, log=log)
    # 2) fall back to the Meeko Python API if the CLI did not produce a file
    if not pdbqt.exists() or pdbqt.stat().st_size == 0:
        util.warn("Meeko CLI failed; retrying with the Python API")
        api = outdir / "_receptor_api.py"
        api.write_text(_API_FALLBACK.format(pdb=str(fixed), out=str(pdbqt), template=template))
        util.run([_py(), str(api)], check=False, log=log)
    if not pdbqt.exists() or pdbqt.stat().st_size == 0:
        util.die(f"receptor PDBQT could not be written. See {log}\n"
                 "Common causes: unusual residues/ligands left in the PDB, or missing atoms. "
                 "Try cleaning the PDB (single protein chain set, no ligands).")
    util.say(f"  receptor ready: {pdbqt}")
    return {"receptor_H": str(fixed), "receptor_pdbqt": str(pdbqt)}


_MULTI_EXT = (".sdf", ".mol")
_SMI_EXT = (".smi", ".smiles")


def _clean_name(raw: str, fallback: str) -> str:
    """Turn a molecule title into a safe directory/topology name."""
    name = "".join(c if (c.isalnum() or c in "._-") else "_"
                   for c in (raw or "").strip())
    name = name.strip("._-")
    return name or fallback


def _enumerate_file(path: Path) -> list[dict]:
    """List the ligand entries contained in one input file.

    A .sdf/.mol may hold many molecules; a .smi/.smiles may hold one
    'SMILES [name]' per line. Everything else is a single ligand.
    """
    low = path.name.lower()
    if low.endswith(_SMI_EXT):
        entries = []
        for i, line in enumerate(path.read_text().splitlines(), start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            name = _clean_name(parts[1] if len(parts) > 1 else "",
                               f"{path.stem}_{i}")
            entries.append({"kind": "smiles", "smiles": parts[0],
                            "name": name, "src": str(path)})
        return entries
    if low.endswith(_MULTI_EXT):
        from rdkit import Chem
        suppl = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=False)
        entries = []
        for idx, mol in enumerate(suppl):
            title = (mol.GetProp("_Name") if mol is not None and mol.HasProp("_Name")
                     else "")
            name = _clean_name(title, f"{path.stem}_{idx + 1}")
            entries.append({"kind": "sdf_index", "src": str(path),
                            "index": idx, "name": name})
        if len(entries) <= 1:
            return [{"kind": "file", "src": str(path),
                     "name": entries[0]["name"] if entries else path.stem}]
        return entries
    return [{"kind": "file", "src": str(path), "name": _clean_name("", path.stem)}]


def expand_ligands(paths: list[Path]) -> list[dict]:
    """Flatten the given files into one entry per molecule, with unique names."""
    entries: list[dict] = []
    for p in paths:
        entries.extend(_enumerate_file(p))
    seen: dict[str, int] = {}
    for e in entries:
        base = e["name"]
        if base in seen:
            seen[base] += 1
            e["name"] = f"{base}_{seen[base]}"
        else:
            seen[base] = 1
    return entries


def prepare_ligand(entry: dict, outdir: Path, make_pdbqt: bool = True) -> dict:
    """Write a 3D ligand SDF (and, for docking, a Meeko PDBQT).

    For a docked pose (make_pdbqt=False) the existing 3D coordinates are kept as
    is; no PDBQT is produced because MD does not need one.
    """
    import json
    outdir.mkdir(parents=True, exist_ok=True)
    name = entry["name"]
    sdf = outdir / "ligand.sdf"
    script = outdir / "_fix_ligand.py"
    script.write_text(_LIGAND_PREP.format(entry_json=json.dumps(entry),
                                          sdf=str(sdf), name=name))
    log = outdir / "prepare.log"
    if util.run([_py(), str(script)], check=False, log=log).returncode != 0 \
            or not sdf.exists():
        raise ValueError(f"could not build 3D structure (see {log})")
    result = {"name": name, "ligand_sdf": str(sdf)}
    if make_pdbqt:
        pdbqt = outdir / "ligand.pdbqt"
        mk = str(ENV_BIN / "mk_prepare_ligand.py")
        util.run([_py(), mk, "-i", str(sdf), "-o", str(pdbqt)], check=False, log=log)
        if not pdbqt.exists():
            raise ValueError(f"Meeko did not write a PDBQT (see {log})")
        result["ligand_pdbqt"] = str(pdbqt)
    util.say(f"  ligand ready: {name}" + (f" -> {result.get('ligand_pdbqt')}"
                                          if make_pdbqt else " (pose kept for MD)"))
    return result


_LIGAND_PREP = r"""
import json
from rdkit import Chem
from rdkit.Chem import AllChem

entry = json.loads({entry_json!r})
out = {sdf!r}
name = {name!r}
kind = entry["kind"]
src = entry.get("src", "")

if kind == "smiles":
    mol = Chem.MolFromSmiles(entry["smiles"])
elif kind == "sdf_index":
    mol = Chem.SDMolSupplier(src, removeHs=False, sanitize=True)[entry["index"]]
else:
    low = src.lower()
    if low.endswith('.sdf') or low.endswith('.mol'):
        mol = Chem.SDMolSupplier(src, removeHs=False, sanitize=True)[0]
    elif low.endswith('.mol2'):
        mol = Chem.MolFromMol2File(src, removeHs=False, sanitize=True)
    elif low.endswith('.pdb'):
        mol = Chem.MolFromPDBFile(src, removeHs=False, sanitize=True)
    elif low.endswith('.smi') or low.endswith('.smiles'):
        mol = Chem.MolFromSmiles(open(src).read().split()[0])
    else:
        mol = Chem.MolFromMolFile(src, removeHs=False, sanitize=True)
if mol is None:
    raise SystemExit('could not read ligand: ' + name)

mol = Chem.AddHs(mol, addCoords=True)
has_conf = mol.GetNumConformers() > 0
if not has_conf or mol.GetConformer().Is3D() is False:
    params = AllChem.ETKDGv3(); params.randomSeed = 42
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise SystemExit('3D embedding failed for ' + name)
    AllChem.MMFFOptimizeMolecule(mol, maxIters=500)

mol.SetProp('_Name', name)
w = Chem.SDWriter(out); w.write(mol); w.close()
print('ligand heavy atoms:', mol.GetNumHeavyAtoms(),
      'formal charge:', Chem.GetFormalCharge(mol))
"""


_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "MSE", "SEC",
    "PYL", "ACE", "NME", "NMA",
}
_SOLV_ION = {
    "HOH", "WAT", "H2O", "TIP3", "SPC", "NA", "CL", "K", "MG", "ZN", "CA",
    "MN", "FE", "CU", "NI", "CO", "SO4", "PO4", "CL-", "NA+", "K+", "BR",
    "IOD", "NAG", "EDO", "GOL", "DMS",
}


def complex_ligand_residues(pdb: Path) -> list[dict]:
    """List non-protein, non-solvent residues in a complex (candidate ligands)."""
    seen: dict = {}
    for line in Path(pdb).read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue
        rn = line[17:20].strip()
        if rn in _AA or rn in _SOLV_ION:
            continue
        key = (rn, (line[21].strip() or " "), line[22:26].strip())
        seen[key] = seen.get(key, 0) + 1
    return [{"resname": k[0], "chain": k[1], "resseq": k[2], "n_atoms": v}
            for k, v in seen.items()]


def write_protein_only(pdb: Path, out: Path) -> None:
    """Write just the amino-acid residues (drops ligand, water, ions)."""
    keep = []
    for line in Path(pdb).read_text().splitlines():
        tag = line[:6].strip()
        if tag in ("ATOM", "HETATM"):
            if line[17:20].strip() in _AA:
                keep.append(line)
        elif tag == "TER":
            keep.append(line)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text("\n".join(keep) + "\nEND\n")


def write_ligand_only(pdb: Path, sel: dict, out: Path) -> None:
    """Write just the atoms of one residue (the chosen ligand) to a PDB."""
    keep = []
    for line in Path(pdb).read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue
        if (line[17:20].strip() == sel["resname"]
                and (line[21].strip() or " ") == sel["chain"]
                and line[22:26].strip() == sel["resseq"]):
            keep.append(line)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text("\n".join(keep) + "\nEND\n")


_LIGAND_FROM_PDB = r"""
from rdkit import Chem
from rdkit.Chem import AllChem

lig_pdb, out, name, smiles = {lig_pdb!r}, {sdf!r}, {name!r}, {smiles!r}
mol = Chem.MolFromPDBFile(lig_pdb, removeHs=True, sanitize=True)
if mol is None:
    mol = Chem.MolFromPDBFile(lig_pdb, removeHs=True, sanitize=False)
if mol is None:
    raise SystemExit('could not read ligand atoms from the complex')

if smiles:
    tmpl = Chem.MolFromSmiles(smiles)
    if tmpl is None:
        raise SystemExit('could not parse the SMILES you gave')
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(tmpl, mol)
    except Exception as e:
        raise SystemExit('SMILES does not match the ligand atoms in the complex: '
                         + str(e))
else:
    try:
        from rdkit.Chem import rdDetermineBonds
        rdDetermineBonds.DetermineBondOrders(mol, charge=0)
    except Exception as e:
        print('warning: bond perception without a template may be wrong:', e)

try:
    Chem.SanitizeMol(mol)
except Exception as e:
    print('warning: sanitize issue:', e)
mol = Chem.AddHs(mol, addCoords=True)
mol.SetProp('_Name', name)
w = Chem.SDWriter(out); w.write(mol); w.close()
print('ligand heavy atoms:', mol.GetNumHeavyAtoms(),
      'formal charge:', Chem.GetFormalCharge(mol))
"""


def prepare_ligand_from_pdb(lig_pdb: Path, outdir: Path, name: str,
                            smiles: str | None = None) -> dict:
    """Rebuild a docked ligand (coords kept) from PDB atoms, using a SMILES
    template when available to recover bond orders."""
    outdir.mkdir(parents=True, exist_ok=True)
    sdf = outdir / "ligand.sdf"
    script = outdir / "_lig_from_pdb.py"
    script.write_text(_LIGAND_FROM_PDB.format(
        lig_pdb=str(lig_pdb), sdf=str(sdf), name=name, smiles=smiles or ""))
    log = outdir / "prepare.log"
    if util.run([_py(), str(script)], check=False, log=log).returncode != 0 \
            or not sdf.exists():
        raise ValueError(f"could not rebuild ligand from the complex (see {log})")
    util.say(f"  ligand ready from complex: {name} (pose kept for MD)")
    return {"name": name, "ligand_sdf": str(sdf)}


def ligand_formal_charge(sdf: Path) -> int:
    script = sdf.parent / "_charge.py"
    script.write_text(
        "from rdkit import Chem\n"
        f"m = Chem.SDMolSupplier({str(sdf)!r}, removeHs=False)[0]\n"
        "print(Chem.GetFormalCharge(m))\n"
    )
    proc = util.run([_py(), str(script)], capture=True)
    try:
        return int(proc.stdout.strip().splitlines()[-1])
    except Exception:
        return 0
