"""Run AutoDock Vina, keep the top 3 poses, and tabulate their energies.

For each pose we report the Vina affinity (from the output REMARK), the
score-only breakdown (intermolecular protein-ligand non-bonded energy and the
torsional term), and a geometric interaction fingerprint (hydrogen bonds,
hydrophobic contacts, pi-pi, pi-cation, salt bridges) so the kind of contacts
is visible before any MD. The top-3 poses are written as separate PDBQT files
and exported to SDF for later MD; the top compounds by affinity are also saved
as ready-to-view protein-ligand complex PDBs.
"""

from __future__ import annotations

import re
from pathlib import Path

from . import box as boxmod
from . import interactions as ixn
from . import util

ENV_BIN = util.HOME / ".conda" / "envs" / "gpcr_docking" / "bin"
VINA = str(util.HOME / "bin" / "vina")


def run_vina(vina_config: Path, out_pdbqt: Path, log: Path) -> None:
    util.run([VINA, "--config", str(vina_config), "--out", str(out_pdbqt)],
             log=log)
    if not out_pdbqt.exists():
        util.die(f"vina produced no output: {out_pdbqt}")


def split_models(out_pdbqt: Path) -> list[dict]:
    """Split a multi-MODEL PDBQT into per-pose blocks with their affinities."""
    poses = []
    block, affinity = [], None
    for line in out_pdbqt.read_text().splitlines(keepends=True):
        if line.startswith("MODEL"):
            block, affinity = [], None
            continue  # drop MODEL tag: vina --score_only rejects it
        if line.startswith("ENDMDL"):
            poses.append({"affinity": affinity, "text": "".join(block)})
            continue
        if line.startswith("REMARK VINA RESULT"):
            parts = line.split()
            try:
                affinity = float(parts[3])
            except (IndexError, ValueError):
                affinity = None
        block.append(line)
    if not poses:  # single-model output with no MODEL tags
        text = out_pdbqt.read_text()
        m = re.search(r"REMARK VINA RESULT:\s*([-\d.]+)", text)
        poses.append({"affinity": float(m.group(1)) if m else None, "text": text})
    return poses


def score_only(receptor_pdbqt: Path, ligand_pdbqt: Path, center, size) -> dict:
    cmd = [
        VINA, "--receptor", str(receptor_pdbqt), "--ligand", str(ligand_pdbqt),
        "--score_only",
        "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{size[0]:.3f}", "--size_y", f"{size[1]:.3f}",
        "--size_z", f"{size[2]:.3f}",
    ]
    proc = util.run(cmd, capture=True, check=False)
    text = proc.stdout
    def grab(pat):
        m = re.search(pat, text)
        return float(m.group(1)) if m else None
    return {
        "affinity_score_only": grab(r"Estimated Free Energy of Binding\s*:\s*([-\d.]+)"),
        "intermolecular_kcal": grab(r"Final Intermolecular Energy\s*:\s*([-\d.]+)"),
        "ligand_receptor_kcal": grab(r"Ligand - Receptor\s*:\s*([-\d.]+)"),
        "torsional_kcal": grab(r"Torsional Free Energy\s*:\s*([-\d.]+)"),
    }


def pdbqt_to_sdf(pose_pdbqt: Path, sdf: Path) -> None:
    """Export a docked pose to SDF via Meeko (preferred) or Open Babel."""
    export = ENV_BIN / "mk_export.py"
    py = str(ENV_BIN / "python")
    if export.exists():
        util.run([py, str(export), str(pose_pdbqt), "-s", str(sdf)],
                 check=False, capture=True)
        if sdf.exists() and sdf.stat().st_size > 0:
            return
    obabel = str(ENV_BIN / "obabel")
    util.run([obabel, str(pose_pdbqt), "-O", str(sdf)], check=False, capture=True)


BOX_MARGIN = 10.0   # A added to the ligand's longest dimension


def ligand_extent(sdf: Path) -> float:
    """Longest interatomic distance in the prepared 3D ligand (A)."""
    try:
        import numpy as np
        from rdkit import Chem
        mol = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
        xyz = mol.GetConformer().GetPositions()
        return float(np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2).max())
    except Exception:
        return 0.0


def fit_box_to_ligand(size, ligand_sdf: Path | None):
    """Grow every box edge so the ligand can fit and turn inside it."""
    if ligand_sdf is None:
        return list(size), None
    need = ligand_extent(ligand_sdf) + BOX_MARGIN
    grown = [max(float(s), need) for s in size]
    return grown, (need if need > min(float(s) for s in size) else None)


def dock_ligand(name: str, receptor_pdbqt: Path, ligand_pdbqt: Path,
                center, size, outdir: Path, top_n: int = 3,
                exhaustiveness: int = 16, ligand_sdf: Path | None = None,
                receptor_pdb: Path | None = None) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    size, grown_to = fit_box_to_ligand(size, ligand_sdf)
    if grown_to:
        util.say(f"  {name}: box edges enlarged to fit the ligand "
                 f"(>= {grown_to:.1f} A); final box {[round(x, 1) for x in size]}")
    cfg = outdir / "vina.txt"
    boxmod.write_vina_config(cfg, receptor_pdbqt, ligand_pdbqt, center, size,
                             exhaustiveness=exhaustiveness)
    out_pdbqt = outdir / "vina_out.pdbqt"
    run_vina(cfg, out_pdbqt, outdir / "vina.log")

    poses = split_models(out_pdbqt)
    poses = [p for p in poses if p["affinity"] is not None]
    poses.sort(key=lambda p: p["affinity"])
    rows = []
    posedir = outdir / "top_poses"
    posedir.mkdir(exist_ok=True)
    detail: list[dict] = []
    for rank, pose in enumerate(poses[:top_n], start=1):
        pose_file = posedir / f"pose{rank}.pdbqt"
        pose_file.write_text(pose["text"])
        sdf = posedir / f"pose{rank}.sdf"
        pdbqt_to_sdf(pose_file, sdf)
        breakdown = score_only(receptor_pdbqt, pose_file, center, size)
        contacts = (ixn.analyze(receptor_pdb, sdf)
                    if receptor_pdb is not None else dict(ixn.EMPTY, contacts=[]))
        for c in contacts["contacts"]:
            detail.append({"ligand": name, "rank": rank, **c})
        rows.append({
            "ligand": name,
            "rank": rank,
            "affinity_kcal_mol": pose["affinity"],
            "intermolecular_kcal_mol": breakdown["intermolecular_kcal"],
            "protein_ligand_nonbonded_kcal_mol": breakdown["ligand_receptor_kcal"],
            "torsional_kcal_mol": breakdown["torsional_kcal"],
            "h_bonds": contacts["h_bonds"],
            "hydrophobic": contacts["hydrophobic"],
            "pi_pi": contacts["pi_pi"],
            "pi_cation": contacts["pi_cation"],
            "salt_bridge": contacts["salt_bridge"],
            "h_bond_residues": contacts["h_bond_residues"],
            "hydrophobic_residues": contacts["hydrophobic_residues"],
            "pi_pi_residues": contacts["pi_pi_residues"],
            "pi_cation_residues": contacts["pi_cation_residues"],
            "salt_bridge_residues": contacts["salt_bridge_residues"],
            "interacting_residues": contacts["interacting_residues"],
            "pose_pdbqt": str(pose_file),
            "pose_sdf": str(sdf),
        })
    _write_table(outdir / "poses_table.csv", rows)
    _write_detail(outdir / "interactions.csv", detail)
    util.say(f"  {name}: {len(poses)} poses; kept top {len(rows)}")
    return {"name": name, "table": str(outdir / "poses_table.csv"), "rows": rows,
            "center": [float(c) for c in center], "size": [float(s) for s in size]}


def _write_table(path: Path, rows: list[dict]) -> None:
    cols = ["ligand", "rank", "affinity_kcal_mol", "intermolecular_kcal_mol",
            "protein_ligand_nonbonded_kcal_mol", "torsional_kcal_mol",
            "h_bonds", "hydrophobic", "pi_pi", "pi_cation", "salt_bridge",
            "h_bond_residues", "hydrophobic_residues", "pi_pi_residues",
            "pi_cation_residues", "salt_bridge_residues",
            "interacting_residues", "pose_pdbqt", "pose_sdf"]
    with path.open("w") as fh:
        fh.write(",".join(cols) + "\n")
        for r in rows:
            fh.write(",".join(_fmt(r.get(c)) for c in cols) + "\n")


def _fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.3f}"
    return str(v)


def print_table(rows: list[dict]) -> None:
    hdr = (f"{'ligand':<16}{'rank':>5}{'affinity':>11}{'P-L nonbond':>13}"
           f"{'Hbond':>7}{'hphob':>7}{'pi-pi':>7}{'pi-cat':>7}{'salt':>7}")
    util.say(hdr)
    util.say("-" * len(hdr))
    for r in rows:
        util.say(
            f"{r['ligand']:<16}{r['rank']:>5}"
            f"{_num(r['affinity_kcal_mol']):>11}"
            f"{_num(r['protein_ligand_nonbonded_kcal_mol']):>13}"
            f"{_cnt(r.get('h_bonds')):>7}{_cnt(r.get('hydrophobic')):>7}"
            f"{_cnt(r.get('pi_pi')):>7}{_cnt(r.get('pi_cation')):>7}"
            f"{_cnt(r.get('salt_bridge')):>7}"
        )
    util.say("(affinity/non-bonded in kcal/mol; other columns are contact counts)")


def _num(v) -> str:
    return f"{v:.2f}" if isinstance(v, (int, float)) else "-"


def _cnt(v) -> str:
    return str(v) if isinstance(v, int) else "-"


DETAIL_COLS = ["ligand", "rank", "type", "residue", "protein_atom",
               "ligand_atom", "distance_A"]


def _write_detail(path: Path, detail: list[dict]) -> None:
    """One line per individual contact (residue, atoms, distance)."""
    with path.open("w") as fh:
        fh.write(",".join(DETAIL_COLS) + "\n")
        for d in detail:
            fh.write(",".join([
                str(d["ligand"]), str(d["rank"]), d["type"], d["residue"],
                d["protein_atom"], d["ligand_atom"], f"{d['distance']:.2f}"]) + "\n")


def write_detail_summary(results: list[dict], path: Path) -> None:
    """Combine every ligand's rank-1 contacts into one file."""
    lines = []
    for res in results:
        per_lig = Path(res["table"]).parent / "interactions.csv"
        if not per_lig.exists():
            continue
        for ln in per_lig.read_text().splitlines()[1:]:
            parts = ln.split(",")
            if len(parts) > 1 and parts[1] == "1":
                lines.append(ln)
    path.write_text(",".join(DETAIL_COLS) + "\n" + "\n".join(lines) + ("\n" if lines else ""))


def print_contacts(rows: list[dict]) -> None:
    """For each (best) pose, list which residues make which kind of contact."""
    util.say("\nContacts of the best pose (residue, protein atom - ligand atom, distance):")
    for r in rows:
        util.say(f"  {r['ligand']}")
        shown = False
        for key, label in ixn.TYPES:
            text = r.get(f"{key}_residues")
            if text:
                shown = True
                util.say(f"    {label:<12}{text.replace(';', '  ')}")
        if not shown:
            util.say("    (no contacts detected)")


def _ligand_pdb_block(pose_sdf: Path) -> str | None:
    """Render a docked pose as PDB HETATM lines (resname LIG, chain L)."""
    try:
        from rdkit import Chem
        supplier = Chem.SDMolSupplier(str(pose_sdf), removeHs=False)
        mol = supplier[0] if len(supplier) else None
        if mol is None:
            return None
        block = Chem.MolToPDBBlock(mol)
    except Exception:
        return None
    out = []
    for line in block.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            line = "HETATM" + line[6:]
            line = line[:17] + "LIG" + line[20:21] + "L" + line[22:]
            out.append(line)
    return "\n".join(out) + "\n" if out else None


def save_top_complexes(receptor_pdb: Path, best_rows: list[dict],
                       outdir: Path, top_n: int = 5) -> list[str]:
    """Write receptor+ligand complex PDBs for the top-N compounds by affinity."""
    outdir.mkdir(parents=True, exist_ok=True)
    rec_lines = [ln for ln in Path(receptor_pdb).read_text().splitlines()
                 if ln.startswith(("ATOM", "HETATM", "TER"))]
    rec_text = "\n".join(rec_lines) + "\nTER\n"
    written = []
    for row in best_rows[:top_n]:
        lig_block = _ligand_pdb_block(Path(row["pose_sdf"]))
        if lig_block is None:
            util.warn(f"  could not render complex for {row['ligand']}")
            continue
        out = outdir / f"{row['ligand']}_complex.pdb"
        out.write_text(rec_text + lig_block + "END\n")
        written.append(str(out))
    if written:
        util.say(f"  saved {len(written)} protein-ligand complex(es) to {outdir}")
    return written
