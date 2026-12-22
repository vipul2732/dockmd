"""Requirement checks. setup.sh is the single source of truth for installing.

- Vina -> ~/bin/vina
- conda envs `gpcr_docking` and `md_tools` -> ~/.conda/envs/
- GROMACS GPU -> discovered from `module avail`, with a known fallback path.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

from . import util

SETUP_SH = Path(__file__).resolve().parent.parent / "setup.sh"

GPU_QUEUE = os.environ.get("DOCKMD_GPU_QUEUE", "gpu")
CPU_QUEUE = os.environ.get("DOCKMD_CPU_QUEUE", "workq")


PREFERRED_MODULE = "gromacs/gpu/2023.2_gpu"   # validated on this cluster


def find_gromacs_gpu() -> dict:
    """Return {'module','gcc','cuda_lib'} for a GPU GROMACS build.

    Uses $DOCKMD_GROMACS_MODULE if set, else the validated 2023.2_gpu module if it
    exists, else the newest gromacs/gpu/* module. The gmx_mpi binary itself is
    resolved from PATH *after* `module load` inside each job, so the binary always
    matches the loaded module.
    """
    info = {
        "module": PREFERRED_MODULE,
        "gcc": "gcc/12.2.0",
        "cuda_lib": "/cm/shared/apps/cuda12.2/toolkit/12.2.2/targets/x86_64-linux/lib",
    }
    forced = os.environ.get("DOCKMD_GROMACS_MODULE")
    try:
        proc = subprocess.run(
            "source /etc/profile.d/modules.sh 2>/dev/null; module avail 2>&1",
            shell=True, capture_output=True, text=True, executable="/bin/bash")
        text = proc.stdout + proc.stderr
        mods = sorted({tok for tok in text.replace("(default)", "").split()
                       if tok.startswith("gromacs/gpu/")})
        if mods:
            util.say(f"  GROMACS GPU modules found: {', '.join(mods)}")
            if forced:
                info["module"] = forced
            elif PREFERRED_MODULE in mods:
                info["module"] = PREFERRED_MODULE
            else:
                info["module"] = mods[-1]
    except Exception as exc:
        util.warn(f"module avail failed ({exc}); using {info['module']}")
    util.say(f"  using GROMACS module: {info['module']}")
    return info


def summary() -> dict:
    util.head("Checking requirements")
    proc = util.run(["bash", str(SETUP_SH), "--check"], check=False)
    if proc.returncode != 0:
        if util.ask_yesno("Install what is missing now?", True):
            proc = util.run(["bash", str(SETUP_SH)], check=False)
        if proc.returncode != 0:
            util.die("requirements are not satisfied; fix the [FAIL] items above "
                     "and re-run")
    gmx = find_gromacs_gpu() if util.have_pbs() else {}
    if not util.have_pbs():
        util.warn("PBS (qsub) not found; MD and analysis cannot be submitted here.")
    return {"gromacs": gmx}
