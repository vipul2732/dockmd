"""Docking box definition: blind (whole receptor) or targeted (site).

Targeted site can be given as explicit center coordinates or as a list of
residues (chain + number, e.g. A:25, B:27-30); the box then centers on those
residues' atoms.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np


def _read_pdb_atoms(pdb: Path):
    coords, resseq, chains, names = [], [], [], []
    for line in pdb.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            try:
                x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            except ValueError:
                continue
            coords.append((x, y, z))
            try:
                resseq.append(int(line[22:26]))
            except ValueError:
                resseq.append(-1)
            chains.append(line[21:22].strip())
            names.append(line[12:16].strip())
    return (np.array(coords, dtype=float), np.array(resseq, dtype=int),
            np.array(chains), np.array(names))


def _box_from_coords(coords: np.ndarray, padding: float, minimum: float):
    center = coords.mean(axis=0)
    extent = coords.max(axis=0) - coords.min(axis=0)
    size = np.maximum(extent + 2.0 * padding, minimum)
    return center, size


def blind_box(receptor_pdb: Path, padding: float = 4.0):
    """Whole-protein box: covers every receptor atom plus a margin."""
    coords, *_ = _read_pdb_atoms(receptor_pdb)
    if coords.size == 0:
        raise ValueError(f"no atoms in {receptor_pdb}")
    center, size = _box_from_coords(coords, padding, minimum=0.0)
    # Vina caps very large boxes; warn is handled by the caller.
    return center, size


def site_box_from_center(cx: float, cy: float, cz: float,
                         sx: float = 24.0, sy: float = 24.0, sz: float = 24.0):
    return np.array([cx, cy, cz], float), np.array([sx, sy, sz], float)


_SPEC = re.compile(r"^(?:([A-Za-z0-9]+):|([A-Za-z]))?(\d+)(?:-(\d+))?$")


def parse_residue_spec(text: str) -> list[tuple[str | None, int, int]]:
    """Parse 'A:25, B:25, A:27-30, 84' into [(chain|None, first, last), ...].

    Accepted per item: CHAIN:NUM, CHAINNUM (single-letter chain), NUM (any chain),
    each optionally a range NUM-NUM. Separators: comma, space or semicolon.
    """
    specs = []
    for tok in re.split(r"[,\s;]+", text.strip()):
        if not tok:
            continue
        m = _SPEC.match(tok)
        if not m:
            raise ValueError(f"cannot read '{tok}'; use forms like A:25, B:27-30 or 84")
        chain = m.group(1) or m.group(2)
        first = int(m.group(3))
        last = int(m.group(4)) if m.group(4) else first
        if last < first:
            first, last = last, first
        specs.append((chain, first, last))
    if not specs:
        raise ValueError("no residues given")
    return specs


def site_box_from_residues(receptor_pdb: Path, specs, padding: float = 6.0,
                           minimum: float = 18.0):
    """Box centered on the listed residues.

    `specs` is the output of parse_residue_spec. Returns (center, size, found,
    missing): `found` lists 'A:ASP25'-style labels, `missing` the requested
    items that matched no atoms.
    """
    coords, resseq, chains, _ = _read_pdb_atoms(receptor_pdb)
    resnames = []
    for line in receptor_pdb.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            resnames.append(line[17:20].strip())
    resnames = np.array(resnames)
    mask = np.zeros(len(coords), dtype=bool)
    missing = []
    for chain, first, last in specs:
        sel = (resseq >= first) & (resseq <= last)
        if chain:
            sel &= (chains == chain)
        if not sel.any():
            label = f"{chain + ':' if chain else ''}{first}" + \
                    (f"-{last}" if last != first else "")
            missing.append(label)
        mask |= sel
    picked = coords[mask]
    if picked.size == 0:
        have = ", ".join(sorted({c or "?" for c in chains}))
        raise ValueError("none of the requested residues exist in the protein "
                         f"(chains present: {have})")
    seen = []
    for c, n, name in zip(chains[mask], resseq[mask], resnames[mask]):
        label = f"{c or '?'}:{name}{n}"
        if label not in seen:
            seen.append(label)
    center, size = _box_from_coords(picked, padding, minimum)
    return center, size, seen, missing


def write_vina_config(path: Path, receptor_pdbqt: Path, ligand_pdbqt: Path,
                      center, size, exhaustiveness=16, num_modes=9,
                      energy_range=3, cpu=8, seed=42):
    path.write_text(
        f"receptor = {receptor_pdbqt}\n"
        f"ligand = {ligand_pdbqt}\n"
        f"center_x = {center[0]:.3f}\n"
        f"center_y = {center[1]:.3f}\n"
        f"center_z = {center[2]:.3f}\n"
        f"size_x = {size[0]:.3f}\n"
        f"size_y = {size[1]:.3f}\n"
        f"size_z = {size[2]:.3f}\n"
        f"exhaustiveness = {exhaustiveness}\n"
        f"num_modes = {num_modes}\n"
        f"energy_range = {energy_range}\n"
        f"cpu = {cpu}\n"
        f"seed = {seed}\n"
        f"scoring = vina\n"
    )
