"""Render 300 dpi publication figures from the analysis CSVs.

Runs with the md_tools python (matplotlib + pandas). One PNG per metric plus a
combined panel. Missing CSVs are skipped quietly.
"""

from __future__ import annotations

from pathlib import Path

from . import util

MD_ENV_PY = str(util.HOME / ".conda" / "envs" / "md_tools" / "bin" / "python")

PLOT_PY = r'''
import sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

an = Path(sys.argv[1]) / "analysis"
fig_dir = an / "figures"; fig_dir.mkdir(exist_ok=True)
DPI = 300
plt.rcParams.update({"font.size": 12, "axes.linewidth": 1.0,
                     "savefig.bbox": "tight"})

def save(fig, name):
    fig.savefig(fig_dir / name, dpi=DPI)
    plt.close(fig)
    print("wrote", fig_dir / name)

# RMSD
p = an / "rmsd.csv"
if p.exists():
    df = pd.read_csv(p)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(df["time_ns"], df["backbone_rmsd_A"], label="backbone", lw=1.2)
    if "ligand_rmsd_A" in df:
        ax.plot(df["time_ns"], df["ligand_rmsd_A"], label="ligand", lw=1.2)
    ax.set_xlabel("Time (ns)"); ax.set_ylabel(u"RMSD (\u00c5)")
    ax.legend(frameon=False); save(fig, "rmsd.png")

# RMSF
p = an / "rmsf.csv"
if p.exists():
    df = pd.read_csv(p)
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(df["resid"], df["rmsf_A"], lw=1.0, color="C3")
    ax.set_xlabel("Residue"); ax.set_ylabel(u"RMSF (\u00c5)")
    save(fig, "rmsf.png")

# Rg
p = an / "gyrate.csv"
if p.exists():
    df = pd.read_csv(p)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(df["time_ns"], df["rg_A"], lw=1.2, color="C2")
    ax.set_xlabel("Time (ns)"); ax.set_ylabel(u"Rg (\u00c5)")
    save(fig, "radius_of_gyration.png")

# H-bonds
p = an / "hbonds.csv"
if p.exists():
    df = pd.read_csv(p)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(df["time_ns"], df["n_hbonds"], lw=1.0, color="C0")
    ax.set_xlabel("Time (ns)"); ax.set_ylabel("Protein-ligand H-bonds")
    save(fig, "hbonds.png")

# Non-bonded energy
p = an / "nonbonded.csv"
if p.exists():
    df = pd.read_csv(p)
    t = df["time_ps"] / 1000.0
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(t, df["coulomb_kJ_mol"], label="Coulomb-SR", lw=1.0)
    ax.plot(t, df["lj_kJ_mol"], label="LJ-SR", lw=1.0)
    ax.set_xlabel("Time (ns)"); ax.set_ylabel("Energy (kJ/mol)")
    ax.legend(frameon=False); save(fig, "nonbonded_energy.png")

# PCA
p = an / "pca_projection.csv"
if p.exists():
    df = pd.read_csv(p)
    if {"PC1", "PC2"}.issubset(df.columns):
        fig, ax = plt.subplots(figsize=(5, 5))
        s = ax.scatter(df["PC1"], df["PC2"], c=df["frame"], cmap="viridis", s=8)
        ax.set_xlabel(u"PC1 (\u00c5)"); ax.set_ylabel(u"PC2 (\u00c5)")
        fig.colorbar(s, ax=ax, label="Frame")
        save(fig, "pca.png")

# SASA: protein (left); ligand and buried interface area (right)
p = an / "sasa.csv"
if p.exists():
    df = pd.read_csv(p)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
    a1.plot(df["time_ns"], df["protein_sasa_nm2"], lw=1.2, color="C0")
    a1.set_xlabel("Time (ns)"); a1.set_ylabel(u"Protein SASA (nm\u00b2)")
    a2.plot(df["time_ns"], df["ligand_sasa_nm2"], lw=1.2, color="C1", label="ligand SASA")
    a2.plot(df["time_ns"], df["interface_area_nm2"], lw=1.2, color="C4",
            label="buried interface")
    a2.set_xlabel("Time (ns)"); a2.set_ylabel(u"Area (nm\u00b2)")
    a2.legend(frameon=False)
    fig.tight_layout()
    save(fig, "sasa.png")

# MM/GBSA (and MM/PBSA) binding free energy per frame
try:
    fig, ax = plt.subplots(figsize=(6, 4))
    drawn = False
    for name, label in (("mmgbsa", "MM/GBSA"), ("mmpbsa", "MM/PBSA")):
        f = an / "mmgbsa" / (name + "_delta_per_frame.csv")
        if f.exists():
            df = pd.read_csv(f)
            if "TOTAL" in df.columns:
                line, = ax.plot(df["frame"], df["TOTAL"], marker="o", ms=3, lw=1.0, label=label)
                ax.axhline(df["TOTAL"].mean(), ls="--", lw=0.8, color=line.get_color())
                drawn = True
    if drawn:
        ax.set_xlabel("Frame"); ax.set_ylabel(u"\u0394G binding (kcal/mol)")
        ax.legend(frameon=False)
        save(fig, "mmgbsa.png")
    else:
        plt.close(fig)
except Exception as e:
    print("mmgbsa plot skipped:", e)
print("plots done")
'''


def render(sysdir: Path) -> None:
    script = sysdir / "make_plots.py"
    script.write_text(PLOT_PY)
    util.run([MD_ENV_PY, str(script), str(sysdir)], check=False)
    util.say(f"  figures in {sysdir / 'analysis' / 'figures'}")
