"""Geometric protein-ligand interaction fingerprint for a docked pose.

This runs before MD so the affinity table can report *what kind* of contacts a
pose makes, and *with which residues*, not just an energy. It uses only RDKit +
numpy (already in the docking env), so there is no extra dependency to install.

Interaction types and the distance cutoffs used (PLIP-like heuristics):
  * hydrogen bonds   donor...acceptor heavy-heavy <= 3.5 A (angle >= 120 deg
                     when the donor hydrogen is present)
  * hydrophobic      nonpolar C...C <= 4.0 A (closest pair kept per residue)
  * pi-pi stacking   aromatic ring centroids <= 5.5 A
  * pi-cation        cationic group <= 6.0 A from an aromatic ring centroid
  * salt bridge      oppositely charged groups <= 4.0 A

`analyze` returns, for each type, a count and a text list of the residues
involved. Every individual contact (residue, protein atom, ligand atom,
distance) is also returned under "contacts" for the detail CSV.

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

# (key, label) in display order; key is the CSV column stem
TYPES = [
    ("h_bond", "H-bond"),
    ("hydrophobic", "hydrophobic"),
    ("pi_pi", "pi-pi"),
    ("pi_cation", "pi-cation"),
    ("salt_bridge", "salt bridge"),
]

EMPTY = {
    "h_bonds": None, "hydrophobic": None, "pi_pi": None,
    "pi_cation": None, "salt_bridge": None,
    "h_bond_residues": None, "hydrophobic_residues": None,
    "pi_pi_residues": None, "pi_cation_residues": None,
    "salt_bridge_residues": None,
    "interacting_residues": None,
    "contacts": [],
}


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
    """Donors, acceptors, aromatic rings, hydrophobic C, charges (with labels)."""
    import numpy as np
    from rdkit import Chem

    mol = None
    if sdf.suffix.lower() == ".sdf":
        supplier = Chem.SDMolSupplier(str(sdf), removeHs=False)
        mol = supplier[0] if len(supplier) else None
    if mol is None:
        return None
    pos = mol.GetConformer().GetPositions()

    def lab(i):
        return f"{mol.GetAtomWithIdx(i).GetSymbol()}{i + 1}"

    donors, acceptors, hphob, cations, anions = [], [], [], [], []
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        sym = atom.GetSymbol()
        hs = [n.GetIdx() for n in atom.GetNeighbors() if n.GetSymbol() == "H"]
        if sym in ("N", "O"):
            if hs:
                donors.append((pos[i], [pos[h] for h in hs], lab(i)))
            if sym == "O" or (sym == "N" and not hs) or atom.GetIsAromatic():
                acceptors.append((np.asarray(pos[i]), lab(i)))
        if sym == "C":
            polar = any(n.GetSymbol() in ("N", "O") for n in atom.GetNeighbors())
            if not polar:
                hphob.append((np.asarray(pos[i]), lab(i)))
        q = atom.GetFormalCharge()
        if q > 0:
            cations.append((np.asarray(pos[i]), lab(i)))
        elif q < 0:
            anions.append((np.asarray(pos[i]), lab(i)))

    rings = []
    for ring in mol.GetRingInfo().AtomRings():
        if all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in ring):
            centre = np.array([pos[a] for a in ring]).mean(axis=0)
            rings.append((centre, "ring(" + "/".join(lab(a) for a in ring[:3]) + "..)"))

    return {"donors": donors, "acceptors": acceptors, "hphob": hphob,
            "rings": rings, "cations": cations, "anions": anions}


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
                    donors.append((xyz, attached_h, tag, r["name"]))
                if el == "O" or not attached_h:
                    acceptors.append((xyz, tag, r["name"]))
            if el == "C":
                hphob.append((xyz, tag, r["name"]))
        ring_names = AROMATIC_RING.get(resname)
        if ring_names and all(n in coords for n in ring_names):
            rings.append((np.mean([coords[n] for n in ring_names], axis=0), tag, "ring"))
        for n in CATION_ATOMS.get(resname, []):
            if n in coords:
                cations.append((coords[n], tag, n))
        for n in ANION_ATOMS.get(resname, []):
            if n in coords:
                anions.append((coords[n], tag, n))
    return {"donors": donors, "acceptors": acceptors, "hphob": hphob,
            "rings": rings, "cations": cations, "anions": anions}


def _fmt_contact(c: dict) -> str:
    return f"{c['residue']}({c['protein_atom']}-{c['ligand_atom']} {c['distance']:.1f}A)"


def analyze(receptor_pdb: Path, pose_sdf: Path) -> dict:
    """Return per-type counts, per-type residue lists and every contact."""
    try:
        import numpy as np  # noqa: F401
        lig = _ligand_features(Path(pose_sdf))
        if lig is None:
            return dict(EMPTY, contacts=[])
        rec = _receptor_features(_read_receptor(Path(receptor_pdb)))
    except Exception:
        return dict(EMPTY, contacts=[])

    import numpy as np

    contacts: list[dict] = []

    def add(kind, residue, patom, latom, dist):
        contacts.append({"type": kind, "residue": residue, "protein_atom": patom,
                         "ligand_atom": latom, "distance": float(dist)})

    def angle_ok(d, h, a):
        v1, v2 = d - h, a - h
        n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
        if n1 == 0 or n2 == 0:
            return True
        cos = float(np.dot(v1, v2) / (n1 * n2))
        return np.degrees(np.arccos(max(-1.0, min(1.0, cos)))) >= 120.0

    # hydrogen bonds: ligand donor -> receptor acceptor, and the reverse
    for d, hs, dlab in lig["donors"]:
        for a, tag, aname in rec["acceptors"]:
            dist = np.linalg.norm(d - a)
            if dist <= HB_DIST and any(angle_ok(d, h, a) for h in hs):
                add("h_bond", tag, aname, dlab, dist)
    for d, hs, tag, dname in rec["donors"]:
        for a, alab in lig["acceptors"]:
            dist = np.linalg.norm(d - a)
            if dist <= HB_DIST and any(angle_ok(d, h, a) for h in hs):
                add("h_bond", tag, dname, alab, dist)

    # hydrophobic: keep the closest carbon pair for each residue
    closest: dict[str, tuple] = {}
    for lc, llab in lig["hphob"]:
        for rc, tag, rname in rec["hphob"]:
            dist = np.linalg.norm(lc - rc)
            if dist <= HPHOB_DIST and (tag not in closest or dist < closest[tag][0]):
                closest[tag] = (dist, rname, llab)
    for tag, (dist, rname, llab) in closest.items():
        add("hydrophobic", tag, rname, llab, dist)

    # pi-pi
    for lc, llab in lig["rings"]:
        for rc, tag, rname in rec["rings"]:
            dist = np.linalg.norm(lc - rc)
            if dist <= PIPI_DIST:
                add("pi_pi", tag, rname, llab, dist)

    # pi-cation (ligand ring / receptor cation, and ligand cation / receptor ring)
    for lc, llab in lig["rings"]:
        for c, tag, cname in rec["cations"]:
            dist = np.linalg.norm(lc - c)
            if dist <= PICAT_DIST:
                add("pi_cation", tag, cname, llab, dist)
    for c, clab in lig["cations"]:
        for rc, tag, rname in rec["rings"]:
            dist = np.linalg.norm(c - rc)
            if dist <= PICAT_DIST:
                add("pi_cation", tag, rname, clab, dist)

    # salt bridges
    for lc, llab in lig["cations"]:
        for a, tag, aname in rec["anions"]:
            dist = np.linalg.norm(lc - a)
            if dist <= SALT_DIST:
                add("salt_bridge", tag, aname, llab, dist)
    for la, llab in lig["anions"]:
        for c, tag, cname in rec["cations"]:
            dist = np.linalg.norm(la - c)
            if dist <= SALT_DIST:
                add("salt_bridge", tag, cname, llab, dist)

    out: dict = {"contacts": contacts}
    for key, _ in TYPES:
        sel = sorted((c for c in contacts if c["type"] == key),
                     key=lambda c: (c["residue"], c["distance"]))
        out[f"{key}_residues"] = ";".join(_fmt_contact(c) for c in sel)
    out["h_bonds"] = sum(c["type"] == "h_bond" for c in contacts)
    out["hydrophobic"] = sum(c["type"] == "hydrophobic" for c in contacts)
    out["pi_pi"] = sum(c["type"] == "pi_pi" for c in contacts)
    out["pi_cation"] = sum(c["type"] == "pi_cation" for c in contacts)
    out["salt_bridge"] = sum(c["type"] == "salt_bridge" for c in contacts)
    out["interacting_residues"] = ";".join(sorted({c["residue"] for c in contacts}))
    return out
