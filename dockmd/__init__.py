"""dockmd: interactive docking + MD + analysis pipeline for the JIIT HPC.

A single interactive tool that prepares a protein and ligand(s), docks them with
AutoDock Vina, runs GROMACS MD on the GPU queue, computes the standard analyses,
and renders 300 dpi figures. See dockmd.cli for the entry point.
"""

__version__ = "1.0.0"
