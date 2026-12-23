"""Interactive orchestrator: setup -> dock -> MD -> analysis -> figures.

Each stage records progress in <workdir>/state.json, so a session can be
stopped (Ctrl-C while a PBS job runs) and resumed by re-running the tool with the
same --workdir.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from . import analysis as analysis_mod
from . import environ
from . import mdbuild
from . import plots as plotmod
from . import prepare
from . import util


def _collect_ligands(raw: str) -> list[Path]:
    paths: list[Path] = []
    for token in raw.split(","):
        token = token.strip()
        if not token:
            continue
        p = Path(token).expanduser().resolve()
        if p.is_dir():
            for ext in ("*.sdf", "*.mol2", "*.mol", "*.pdb", "*.smi"):
                paths.extend(sorted(p.glob(ext)))
        elif p.exists():
            paths.append(p)
        else:
            util.warn(f"ligand not found: {p}")
    return paths


def stage_setup(state: dict) -> dict:
    env = environ.summary()
    state["env"] = env
    return state


def stage_mode(state: dict) -> dict:
    if state.get("mode"):
        return state
    util.head("What do you want to do?")
    util.say("  1. Full pipeline: docking -> MD -> analysis")
    util.say("       (you have a protein and ligand(s) to dock)")
    util.say("  2. MD + analysis only: you already have docked complex(es)")
    util.say("       (you have a protein and docked ligand pose(s))")
    util.say("  3. Analysis only: you already have GROMACS trajectory/ies")
    util.say("       (you have a .tpr and .xtc, and ideally a topology)")
    choice = util.ask("Enter 1, 2, or 3", "1").strip()
    state["mode"] = {"1": "full", "2": "md", "3": "analysis"}.get(choice, "full")
    util.say(f"  mode: {state['mode']}")
    return state


def _inputs_md_from_complex(workdir: Path, state: dict) -> dict:
    cx = util.ask_path("Path to the complex file (PDB with protein + docked ligand)")
    cands = prepare.complex_ligand_residues(cx)
    if not cands:
        util.die("no ligand found in the complex (only protein/water/ions). "
                 "Check the file, or provide separate protein and ligand files.")
    util.say(f"  found {len(cands)} non-protein residue(s) in the complex:")
    for i, c in enumerate(cands, 1):
        util.say(f"   {i}. {c['resname']} chain {c['chain']} #{c['resseq']} "
                 f"({c['n_atoms']} atoms)")
    if len(cands) == 1:
        chosen = cands
    else:
        raw = util.ask("Which to simulate as the ligand? number(s) "
                       "comma-separated, or 'all'", "1").strip().lower()
        if raw == "all":
            chosen = cands
        else:
            picks = {p.strip() for p in raw.split(",")}
            chosen = [cands[i - 1] for i in range(1, len(cands) + 1)
                      if str(i) in picks]
        if not chosen:
            util.die("no valid selection")

    split = workdir / "complex_split"
    prot_pdb = split / "protein.pdb"
    prepare.write_protein_only(cx, prot_pdb)
    util.head("Preparing receptor and ligand(s) from the complex")
    rec = prepare.prepare_receptor(prot_pdb, workdir / "receptor")
    state["receptor_input"] = str(cx)
    state["receptor"] = rec

    util.say("A ligand taken from a PDB has no bond orders. Giving its SMILES "
             "(recommended) lets the tool rebuild the correct chemistry; press "
             "Enter to let it guess from the 3D geometry.")
    lig_states = []
    used: dict = {}
    for c in chosen:
        base = prepare._clean_name(f"{c['resname']}_{c['chain']}{c['resseq']}",
                                   c["resname"])
        name = base if base not in used else f"{base}_{used[base] + 1}"
        used[base] = used.get(base, 0) + 1
        lig_pdb = split / f"{name}.pdb"
        prepare.write_ligand_only(cx, c, lig_pdb)
        smi = util.ask(f"SMILES for {c['resname']} (Enter to skip)", "").strip()
        try:
            info = prepare.prepare_ligand_from_pdb(
                lig_pdb, workdir / "ligands" / name, name, smiles=smi or None)
        except ValueError as exc:
            util.warn(f"skipping {name}: {exc}")
            continue
        info["source"] = str(cx)
        info["formal_charge"] = prepare.ligand_formal_charge(Path(info["ligand_sdf"]))
        lig_states.append(info)
    if not lig_states:
        util.die("no ligand could be prepared from the complex")
    state["ligands"] = lig_states
    return state


def stage_inputs_md(workdir: Path, state: dict) -> dict:
    util.head("Inputs (MD from docked poses)")
    if util.ask_yesno("Do you have a single combined complex file "
                      "(protein + docked ligand together)?", False):
        return _inputs_md_from_complex(workdir, state)
    util.say("Provide the protein and the docked ligand pose(s) as SEPARATE files.")
    util.say("The pose must keep its docked 3D coordinates: .sdf .mol2 .mol .pdb")
    util.say("(a multi-molecule .sdf is fine; each molecule becomes one MD system).")
    receptor = util.ask_path("Path to the protein structure (PDB)")
    poses_raw = util.ask("Path to docked ligand pose file(s) or folder")
    paths = _collect_ligands(poses_raw)
    if not paths:
        util.die("no ligand pose files found")
    entries = prepare.expand_ligands(paths)
    if not entries:
        util.die("no ligand poses found in the given input")
    util.say(f"  receptor: {receptor}")
    preview = ", ".join(e["name"] for e in entries[:8])
    more = f" (+{len(entries) - 8} more)" if len(entries) > 8 else ""
    util.say(f"  {len(entries)} pose(s): {preview}{more}")

    util.head("Preparing receptor and ligand pose(s)")
    rec = prepare.prepare_receptor(receptor, workdir / "receptor")
    state["receptor_input"] = str(receptor)
    state["receptor"] = rec
    lig_states = []
    for e in entries:
        try:
            info = prepare.prepare_ligand(e, workdir / "ligands" / e["name"],
                                          make_pdbqt=False)
        except ValueError as exc:
            util.warn(f"skipping {e['name']}: {exc}")
            continue
        info["source"] = e.get("src", "")
        info["formal_charge"] = prepare.ligand_formal_charge(Path(info["ligand_sdf"]))
        lig_states.append(info)
    if not lig_states:
        util.die("no ligand poses could be prepared")
    state["ligands"] = lig_states
    return state


def stage_inputs_analysis(workdir: Path, state: dict) -> dict:
    import shutil
    util.head("Inputs (analysis of existing GROMACS trajectory)")
    util.say("For each system you need a run input (.tpr) and a trajectory (.xtc).")
    util.say("A final structure (.gro) and the topology (.top) enable the")
    util.say("non-bonded-energy rerun and MM/GBSA; a ligand .sdf enables typed")
    util.say("contact analysis. You can analyse several systems one after another.")
    systems: dict = {}
    while True:
        name = util.ask("Name for this system (e.g. AKT1_RI19)").strip()
        name = "".join(c if (c.isalnum() or c in "._-") else "_" for c in name) or \
            f"system{len(systems) + 1}"
        tpr = util.ask_path("  path to .tpr (run input)")
        xtc = util.ask_path("  path to .xtc (trajectory)")
        gro_raw = util.ask("  path to final structure .gro (Enter to skip)", "")
        top_raw = util.ask("  path to topology .top (Enter to skip)", "")
        lig_raw = util.ask("  path to ligand pose .sdf for contacts (Enter to skip)", "")

        sysdir = workdir / "analysis_runs" / name
        (sysdir / "prod").mkdir(parents=True, exist_ok=True)
        shutil.copyfile(tpr, sysdir / "prod" / "md.tpr")
        shutil.copyfile(xtc, sysdir / "prod" / "md.xtc")
        has_top = False
        if top_raw.strip():
            shutil.copyfile(Path(top_raw).expanduser(), sysdir / "topol.top")
            has_top = True
        gro_src = Path(gro_raw).expanduser() if gro_raw.strip() else None
        if gro_src and gro_src.exists():
            shutil.copyfile(gro_src, sysdir / "prod" / "md.gro")
            shutil.copyfile(gro_src, sysdir / "npt.gro")
        if lig_raw.strip() and Path(lig_raw).expanduser().exists():
            shutil.copyfile(Path(lig_raw).expanduser(), sysdir / "ligand_pose.sdf")
        systems[name] = {"sysdir": str(sysdir), "has_top": has_top}
        util.say(f"  added system '{name}' -> {sysdir}")
        if not util.ask_yesno("Add another system?", False):
            break
    if not systems:
        util.die("no systems provided")
    state["analysis_inputs"] = systems
    return state


def stage_inputs(workdir: Path, state: dict) -> dict:
    util.head("Inputs")
    receptor = util.ask_path("Path to the protein structure (PDB)")
    util.say("Ligand input can be:")
    util.say("  - a single file: .sdf .mol .mol2 .pdb .smi")
    util.say("  - a library in one file: a multi-molecule .sdf/.mol, or a")
    util.say("    .smi with one 'SMILES name' per line (for virtual screening)")
    util.say("  - a folder of ligand files, or comma-separated paths")
    ligands_raw = util.ask("Path to ligand file(s), library, or folder")
    paths = _collect_ligands(ligands_raw)
    if not paths:
        util.die("no ligand files found")
    entries = prepare.expand_ligands(paths)
    if not entries:
        util.die("no ligands found in the given input")
    util.say(f"  receptor: {receptor}")
    preview = ", ".join(e["name"] for e in entries[:8])
    more = f" (+{len(entries) - 8} more)" if len(entries) > 8 else ""
    util.say(f"  {len(entries)} ligand(s): {preview}{more}")
    if len(entries) > 25 and not util.ask_yesno(
            f"That is {len(entries)} compounds (a screen). Prepare and dock all?",
            True):
        util.die("aborted by user")

    util.head("Preparing receptor and ligands")
    rec = prepare.prepare_receptor(receptor, workdir / "receptor")
    state["receptor_input"] = str(receptor)
    state["receptor"] = rec
    lig_states = []
    for e in entries:
        try:
            info = prepare.prepare_ligand(e, workdir / "ligands" / e["name"])
        except ValueError as exc:
            util.warn(f"skipping {e['name']}: {exc}")
            continue
        info["source"] = e.get("src", "smiles")
        info["formal_charge"] = prepare.ligand_formal_charge(Path(info["ligand_sdf"]))
        lig_states.append(info)
    if not lig_states:
        util.die("no ligands could be prepared")
    state["ligands"] = lig_states
    return state


def stage_box(state: dict) -> dict:
    import numpy as np
    from . import box as boxmod
    util.head("Binding site")
    receptor_pdb = Path(state["receptor"]["receptor_H"])
    util.say("Choose how to define the search box:")
    util.say("  1) blind docking (whole protein)")
    util.say("  2) binding-site coordinates (center x y z)")
    util.say("  3) binding-site residues (chain + residue numbers, e.g. A:25, B:84)")
    choice = util.ask("Enter 1, 2, or 3", "1")
    if choice == "2":
        cx = util.ask_float("center_x")
        cy = util.ask_float("center_y")
        cz = util.ask_float("center_z")
        s = util.ask_float("box size per side (A)", 24.0)
        center, size = boxmod.site_box_from_center(cx, cy, cz, s, s, s)
        mode = "site_center"
    elif choice == "3":
        _, _, chains, _ = boxmod._read_pdb_atoms(receptor_pdb)
        util.say("Enter binding-site residues as CHAIN:NUMBER, separated by commas.")
        util.say("  examples:  A:25, B:25, A:27-30     (a range is allowed)")
        util.say("             84, 86                  (no chain = that number on every chain)")
        util.say("  chains in your protein: " + ", ".join(sorted({c or '?' for c in chains})))
        while True:
            raw = util.ask("binding-site residues")
            try:
                specs = boxmod.parse_residue_spec(raw)
                center, size, found, missing = boxmod.site_box_from_residues(
                    receptor_pdb, specs)
                break
            except ValueError as exc:
                util.warn(str(exc))
                if util.ASSUME_YES:
                    util.die("invalid binding-site residues")
        util.say(f"  using {len(found)} residue(s): " + ", ".join(found))
        if missing:
            util.warn("not found (ignored): " + ", ".join(missing))
        mode = "site_residues"
    else:
        center, size = boxmod.blind_box(receptor_pdb)
        mode = "blind"
        if float(np.max(size)) > 60:
            util.warn(f"blind box is large ({size.round(1)} A); consider higher "
                      "exhaustiveness or a targeted site for accuracy")
    state["box"] = {"mode": mode,
                    "center": [float(c) for c in center],
                    "size": [float(s) for s in size]}
    util.say(f"  box mode={mode} center={np.round(center,2)} size={np.round(size,2)}")
    return state


def stage_dock(workdir: Path, state: dict) -> dict:
    from . import docking as dockmod
    util.head("Docking (AutoDock Vina)")
    center = state["box"]["center"]
    size = state["box"]["size"]
    rec_pdbqt = Path(state["receptor"]["receptor_pdbqt"])
    rec_pdb = Path(state["receptor"]["receptor_H"])
    n_lig = len(state["ligands"])
    # a large screen with exhaustiveness 16 is slow; default lower, still ask
    default_exh = "8" if n_lig > 25 else "16"
    exhaust = int(float(util.ask("exhaustiveness", default_exh)))
    all_rows = []
    results = []
    for lig in state["ligands"]:
        res = dockmod.dock_ligand(
            lig["name"], rec_pdbqt, Path(lig["ligand_pdbqt"]),
            center, size, workdir / "docking" / lig["name"],
            top_n=3, exhaustiveness=exhaust,
            ligand_sdf=Path(lig["ligand_sdf"]), receptor_pdb=rec_pdb)
        results.append(res)
        all_rows.extend(res["rows"])
    # combined summary (all kept poses) + ranked hit list (best pose per ligand)
    summary = workdir / "docking" / "summary.csv"
    dockmod._write_table(summary, all_rows)
    best_rows = [r["rows"][0] for r in results if r["rows"]]
    best_rows.sort(key=lambda row: float(row["affinity_kcal_mol"]))
    ranking = workdir / "docking" / "ranking.csv"
    dockmod._write_table(ranking, best_rows)
    complexes = dockmod.save_top_complexes(
        rec_pdb, best_rows, workdir / "docking" / "top_complexes", top_n=5)
    util.head("Docking results")
    if n_lig > 15:
        util.say("Top 15 compounds by best affinity (kcal/mol):")
        dockmod.print_table(best_rows[:15])
    else:
        dockmod.print_table(all_rows)
    dockmod.print_contacts(best_rows[:5])
    detail = workdir / "docking" / "interactions_detail.csv"
    dockmod.write_detail_summary(results, detail)
    util.say(f"\nSaved per-pose table: {summary}")
    util.say(f"Saved ranked hit list: {ranking}")
    util.say(f"Saved contact details (rank-1 poses): {detail}")
    if complexes:
        util.say(f"Saved top-{len(complexes)} protein-ligand complexes: "
                 f"{workdir / 'docking' / 'top_complexes'}")
    state["docking"] = {"summary": str(summary), "ranking": str(ranking),
                        "results": results, "top_complexes": complexes}
    return state


def _select_ligands_for_md(state: dict) -> list[dict]:
    ligs = state["ligands"]
    names = [lig["name"] for lig in ligs]
    if len(names) == 1:
        return ligs
    # best affinity per ligand, for ranking (most negative = best)
    best = {}
    for r in state.get("docking", {}).get("results", []):
        if r["rows"]:
            best[r["name"]] = float(r["rows"][0]["affinity_kcal_mol"])
    if best:
        ranked = sorted(names, key=lambda n: best.get(n, 0.0))
        util.say(f"{len(names)} docked ligands, ranked by best affinity (kcal/mol):")
        for i, n in enumerate(ranked[:15], 1):
            util.say(f"  {i:>3}. {n:<24} {best.get(n, 0.0):.1f}")
    else:
        ranked = names
        util.say(f"{len(names)} ligand pose(s) ready for MD:")
        for i, n in enumerate(ranked[:15], 1):
            util.say(f"  {i:>3}. {n}")
    if len(ranked) > 15:
        util.say(f"      ... and {len(ranked) - 15} more")
    raw = util.ask(
        "Simulate which? 'all', a number N (top N), or comma-separated names",
        "top 3" if best else "all").strip().lower()
    if raw == "all":
        chosen = set(names)
    elif raw.startswith("top") and raw.split()[-1].isdigit():
        chosen = set(ranked[:int(raw.split()[-1])])
    elif raw.isdigit():
        chosen = set(ranked[:int(raw)])
    else:
        want = {x.strip() for x in raw.split(",")}
        chosen = {n for n in names if n.lower() in want}
    sel = [lig for lig in ligs if lig["name"] in chosen]
    if not sel:
        util.warn("no match; defaulting to the single best compound")
        sel = [lig for lig in ligs if lig["name"] == ranked[0]]
    util.say("  will simulate: " + ", ".join(lig["name"] for lig in sel))
    return sel


def stage_md(workdir: Path, state: dict) -> dict:
    if not util.ask_yesno("Run MD simulation now?", True):
        return state
    if not util.have_pbs():
        util.warn("PBS not available; cannot submit MD jobs from here.")
        return state
    gmx = state["env"]["gromacs"] or environ.find_gromacs_gpu()
    ns = util.ask_float("Production length (ns)", 100.0)
    temp = util.ask_float("Temperature (K)", 310.0)
    chosen = _select_ligands_for_md(state)
    receptor_pdb = Path(state["receptor"]["receptor_H"])
    md_jobs = state.setdefault("md_jobs", {})
    for lig in chosen:
        # docked rank-1 pose (full pipeline) or the supplied pose (MD-only mode)
        results = state.get("docking", {}).get("results")
        if results:
            res = next(r for r in results if r["name"] == lig["name"])
            pose_sdf = Path(res["rows"][0]["pose_sdf"])
        else:
            pose_sdf = Path(lig["ligand_sdf"])
        sysdir = workdir / "md" / lig["name"]
        pbs = mdbuild.build(sysdir, receptor_pdb, pose_sdf,
                            int(lig["formal_charge"]), temp, ns, gmx)
        util.say(f"  built MD system for {lig['name']}: {sysdir}")
        job = util.qsub(pbs, name=f"md_{lig['name']}"[:14],
                        out=sysdir / "md.out")
        md_jobs[lig["name"]] = {"job": job, "sysdir": str(sysdir),
                                "ns": ns, "temperature": temp}
    util.save_state(workdir, state)
    if util.ask_yesno("Wait for MD jobs to finish? (safe to Ctrl-C and resume)", True):
        for name, info in md_jobs.items():
            util.say(f"  waiting for MD of {name} ...")
            util.qwait(info["job"])
    return state


def stage_analysis(workdir: Path, state: dict) -> dict:
    # systems to analyse: freshly-run MD (full/md modes) or user-supplied ones
    if state.get("md_jobs"):
        systems = {n: {"sysdir": Path(i["sysdir"]), "has_top": True}
                   for n, i in state["md_jobs"].items()}
    elif state.get("analysis_inputs"):
        systems = {n: {"sysdir": Path(i["sysdir"]), "has_top": i.get("has_top", False)}
                   for n, i in state["analysis_inputs"].items()}
    else:
        return state
    if not util.ask_yesno(
        "Run MD analysis (RMSD, RMSF, Rg, SASA, H-bonds, contacts, PCA, non-bonded, MM/GBSA)?",
        True):
        return state
    if not util.have_pbs():
        util.warn("PBS not available; cannot submit analysis jobs from here.")
        return state
    gmx = state["env"]["gromacs"] or environ.find_gromacs_gpu()
    any_top = any(s["has_top"] for s in systems.values())
    do_mmgbsa = (util.ask_yesno("Include MM/GBSA (and MM/PBSA)?", True)
                 if any_top else False)
    an_jobs = state.setdefault("analysis_jobs", {})
    for name, info in systems.items():
        sysdir = info["sysdir"]
        if not (sysdir / "prod" / "md.xtc").exists():
            util.warn(f"{name}: prod/md.xtc not found; MD may not have finished. Skipping.")
            continue
        pbs = analysis_mod.build(sysdir, gmx, do_mmgbsa=do_mmgbsa and info["has_top"])
        job = util.qsub(pbs, name=f"an_{name}"[:14], out=sysdir / "analysis.out")
        an_jobs[name] = {"job": job, "sysdir": str(sysdir)}
    util.save_state(workdir, state)
    if util.ask_yesno("Wait for analysis jobs to finish?", True):
        for name, info in an_jobs.items():
            util.say(f"  waiting for analysis of {name} ...")
            util.qwait(info["job"])
    return state


def stage_plots(state: dict) -> dict:
    if not state.get("analysis_jobs"):
        return state
    if not util.ask_yesno("Create publication-ready figures (300 dpi)?", True):
        return state
    for name, info in state["analysis_jobs"].items():
        sysdir = Path(info["sysdir"])
        util.say(f"  plotting {name} ...")
        plotmod.render(sysdir)
    return state


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="dockmd",
        description="Interactive docking + MD + analysis pipeline (JIIT HPC).")
    ap.add_argument("--workdir", default="dockmd_run",
                    help="working directory for this run (default: dockmd_run)")
    ap.add_argument("--yes", action="store_true",
                    help="accept all defaults (non-interactive where possible)")
    ap.add_argument("--setup-only", action="store_true",
                    help="only check/install requirements, then exit")
    args = ap.parse_args(argv)

    util.ASSUME_YES = args.yes
    workdir = Path(args.workdir).expanduser().resolve()
    # PBS jobs run on compute nodes; node-local folders are invisible to them
    local_roots = ("/tmp", "/var/tmp", "/dev/shm")
    if util.have_pbs() and (str(workdir).startswith(local_roots)
                            or str(util.HOME).startswith(local_roots)):
        util.warn(f"{workdir} (or your home) is on node-local storage; compute "
                  "nodes cannot see it, so MD/analysis jobs would fail instantly.")
        if not util.ask_yesno("Continue anyway (docking only will still work)?", False):
            util.die("choose a --workdir under your home directory, e.g. ~/my_study/run1")
    workdir.mkdir(parents=True, exist_ok=True)
    util.head(f"dockmd  (workdir: {workdir})")

    state = util.load_state(workdir)
    if state:
        util.say("Found an existing run in this workdir; continuing where possible.")

    state = stage_setup(state); util.save_state(workdir, state)
    if args.setup_only:
        util.say("Setup complete.")
        return 0

    state = stage_mode(state); util.save_state(workdir, state)
    mode = state.get("mode", "full")

    if mode == "analysis":
        if "analysis_inputs" not in state:
            state = stage_inputs_analysis(workdir, state); util.save_state(workdir, state)
        state = stage_analysis(workdir, state); util.save_state(workdir, state)
        state = stage_plots(state); util.save_state(workdir, state)
    else:
        if "ligands" not in state:
            if mode == "md":
                state = stage_inputs_md(workdir, state)
            else:
                state = stage_inputs(workdir, state)
            util.save_state(workdir, state)
        if mode == "full":
            if "box" not in state:
                state = stage_box(state); util.save_state(workdir, state)
            if "docking" not in state:
                state = stage_dock(workdir, state); util.save_state(workdir, state)
        state = stage_md(workdir, state); util.save_state(workdir, state)
        state = stage_analysis(workdir, state); util.save_state(workdir, state)
        state = stage_plots(state); util.save_state(workdir, state)

    util.head("Done")
    util.say(f"All outputs are under: {workdir}")
    return 0
