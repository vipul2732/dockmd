"""Geometric protein-ligand interaction fingerprint for a docked pose.

This runs before MD so the affinity table can report *what kind* of contacts a
pose makes, not just an energy. It uses only RDKit + numpy (already in the
docking env), so there is no extra dependency to install.

Interaction types and the distance cutoffs used (PLIP-like heuristics):
  * hydrogen bonds   donor...acceptor heavy-heavy <= 3.5 A (angle >= 120 deg
                     when the donor hydrogen is present)
  * hydrophobic      nonpolar C...C <= 4.0 A (counted once per residue)
  * pi-pi stacking   aromatic ring centroids <= 5.5 A
  * pi-cation        cationic group <= 6.0 A from an aromatic ring centroid
  * salt bridge      oppositely charged groups <= 4.0 A

Everything degrades gracefully: if the pose cannot be read, an empty result is
returned and docking continues.
"""

from __future__ import annotations

from pathlib import Path

HB_DIST = 3.5
HPHOB_DIST = 4.0
PIPI_DIST = 5.5
PICAT_DIST = 6.0
SALT_DIST = 4.0

# aromatic ring atom names per residue (six-membered ring where there is a choice)
AROMATIC_RING = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HID": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HIE": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HIP": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
}
CATION_ATOMS = {
    "LYS": ["NZ"],
    "ARG": ["NE", "NH1", "NH2"],
    "HIP": ["ND1", "NE2"],
}
ANION_ATOMS = {
    "ASP": ["OD1", "OD2"],
    "GLU": ["OE1", "OE2"],
}

EMPTY = {
    "h_bonds": None,
    "hydrophobic": None,
    "pi_pi": None,
    "pi_cation": None,
    "salt_bridge": None,
    "interacting_residues": None,
}


def _resid(rec) -> str:
    return f"{rec['chain']}:{rec['resname']}{rec['resi']}"


def _read_receptor(pdb: Path):
    """Parse a hydrogen-containing protein PDB into per-atom records."""
    atoms = []
    for line in pdb.read_text().splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        resname = line[17:20].strip()
        if resname in ("HOH", "WAT", "SOL"):
            continue
        name = line[12:16].strip()
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        element = line[76:78].strip() or name[0]
        atoms.append({
            "name": name, "resname": resname, "resi": line[22:26].strip(),
            "chain": (line[21].strip() or "A"), "element": element.upper(),
            "xyz": (x, y, z),
        })
    return atoms


def _ligand_features(sdf: Path):
    """Donors, acceptors, aromatic-ring centroids, hydrophobic C, charges."""
    import numpy as np
    from rdkit import Chem

    mol = None
    if sdf.suffix.lower() == ".sdf":
        supplier = Chem.SDMolSupplier(str(sdf), removeHs=False)
        mol = supplier[0] if len(supplier) else None
    if mol is None:
        return None
    conf = mol.GetConformer()
    pos = conf.GetPositions()

    donors, acceptors, hphob, cations, anions = [], [], [], [], []
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        sym = atom.GetSymbol()
        hs = [n.GetIdx() for n in atom.GetNeighbors() if n.GetSymbol() == "H"]
        if sym in ("N", "O"):
            if hs:
                donors.append((pos[i], [pos[h] for h in hs]))
            if sym == "O" or (sym == "N" and not hs) or atom.GetIsAromatic():
                acceptors.append(pos[i])
        if sym == "C":
            polar = any(n.GetSymbol() in ("N", "O") for n in atom.GetNeighbors())
            if not polar:
                hphob.append(pos[i])
        q = atom.GetFormalCharge()
        if q > 0:
            cations.append(pos[i])
        elif q < 0:
            anions.append(pos[i])

    rings = []
    ri = mol.GetRingInfo()
    for ring in ri.AtomRings():
        if all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in ring):
            rings.append(np.array([pos[a] for a in ring]).mean(axis=0))

    return {
        "donors": donors, "acceptors": [np.asarray(a) for a in acceptors],
        "hphob": [np.asarray(a) for a in hphob], "rings": rings,
        "cations": [np.asarray(a) for a in cations],
        "anions": [np.asarray(a) for a in anions],
    }


def _receptor_features(atoms):
    """Group receptor atoms by residue and extract interaction features."""
    import numpy as np

    by_res = {}
    for a in atoms:
        by_res.setdefault((a["chain"], a["resname"], a["resi"]), []).append(a)

    donors, acceptors, hphob, rings, cations, anions = [], [], [], [], [], []
    for (chain, resname, resi), recs in by_res.items():
        tag = f"{chain}:{resname}{resi}"
        coords = {r["name"]: np.asarray(r["xyz"]) for r in recs}
        hyd = [np.asarray(r["xyz"]) for r in recs if r["element"] == "H"]
        for r in recs:
            xyz = np.asarray(r["xyz"])
            el = r["element"]
            if el in ("N", "O"):
                attached_h = [h for h in hyd if np.linalg.norm(h - xyz) < 1.3]
                if attached_h:
                    donors.append((xyz, attached_h, tag))
                if el == "O" or not attached_h:
                    acceptors.append((xyz, tag))
            if el == "C":
                hphob.append((xyz, tag))
        ring_names = AROMATIC_RING.get(resname)
        if ring_names and all(n in coords for n in ring_names):
            rings.append((np.mean([coords[n] for n in ring_names], axis=0), tag))
        for n in CATION_ATOMS.get(resname, []):
            if n in coords:
                cations.append((coords[n], tag))
        for n in ANION_ATOMS.get(resname, []):
            if n in coords:
                anions.append((coords[n], tag))
    return {"donors": donors, "acceptors": acceptors, "hphob": hphob,
            "rings": rings, "cations": cations, "anions": anions}


def analyze(receptor_pdb: Path, pose_sdf: Path) -> dict:
    """Return interaction-type counts and the set of contacted residues."""
    try:
        import numpy as np  # noqa: F401
        lig = _ligand_features(Path(pose_sdf))
        if lig is None:
            return dict(EMPTY)
        rec = _receptor_features(_read_receptor(Path(receptor_pdb)))
    except Exception:
        return dict(EMPTY)

    import numpy as np

    residues: set[str] = set()

    def angle_ok(d, h, a):
        v1, v2 = d - h, a - h
        n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
        if n1 == 0 or n2 == 0:
            return True
        cos = float(np.dot(v1, v2) / (n1 * n2))
        return np.degrees(np.arccos(max(-1.0, min(1.0, cos)))) >= 120.0

    hbonds = 0
    # ligand donor -> receptor acceptor
    for d, hs in lig["donors"]:
        for a, tag in rec["acceptors"]:
            if np.linalg.norm(d - a) <= HB_DIST and any(angle_ok(d, h, a) for h in hs):
                hbonds += 1
                residues.add(tag)
                break
    # receptor donor -> ligand acceptor
    for d, hs, tag in rec["donors"]:
        for a in lig["acceptors"]:
            if np.linalg.norm(d - a) <= HB_DIST and any(angle_ok(d, h, a) for h in hs):
                hbonds += 1
                residues.add(tag)
                break

    hphob_res: set[str] = set()
    for lc in lig["hphob"]:
        for rc, tag in rec["hphob"]:
            if np.linalg.norm(lc - rc) <= HPHOB_DIST:
                hphob_res.add(tag)
    residues |= hphob_res

    pipi = 0
    for lring in lig["rings"]:
        for rring, tag in rec["rings"]:
            if np.linalg.norm(lring - rring) <= PIPI_DIST:
                pipi += 1
                residues.add(tag)

    picat = 0
    for lring in lig["rings"]:
        for c, tag in rec["cations"]:
            if np.linalg.norm(lring - c) <= PICAT_DIST:
                picat += 1
                residues.add(tag)
    for c in lig["cations"]:
        for rring, tag in rec["rings"]:
            if np.linalg.norm(c - rring) <= PICAT_DIST:
                picat += 1
                residues.add(tag)

    salt = 0
    for lc in lig["cations"]:
        for a, tag in rec["anions"]:
            if np.linalg.norm(lc - a) <= SALT_DIST:
                salt += 1
                residues.add(tag)
    for la in lig["anions"]:
        for c, tag in rec["cations"]:
            if np.linalg.norm(la - c) <= SALT_DIST:
                salt += 1
                residues.add(tag)

    return {
        "h_bonds": hbonds,
        "hydrophobic": len(hphob_res),
        "pi_pi": pipi,
        "pi_cation": picat,
        "salt_bridge": salt,
        "interacting_residues": ";".join(sorted(residues)),
    }
