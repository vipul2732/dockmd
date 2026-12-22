#!/bin/bash
# One-time (idempotent) setup for dockmd. Pure bash: needs no Python.
#
#   ./setup.sh           install anything missing, then verify
#   ./setup.sh --check   verify only; install nothing
#
# Installs into YOUR OWN home directory:
#   ~/bin/vina                      AutoDock Vina 1.2.5
#   ~/bin/micromamba                fast conda-compatible installer (cluster conda is too old)
#   ~/.conda/envs/gpcr_docking      docking prep  (RDKit, Meeko, PDBFixer, OpenMM)
#   ~/.conda/envs/md_tools          MD tools (AmberTools, acpype, MDAnalysis, gmx_MMPBSA)
# GROMACS is already installed cluster-wide and is loaded through `module`.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VINA_URL="https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64"
ENV_ROOT="$HOME/.conda/envs"
LOG_DIR="$HOME/.dockmd"; mkdir -p "$LOG_DIR"
LOG="$LOG_DIR/setup.log"
CHECK_ONLY=0
[[ "${1:-}" == "--check" ]] && CHECK_ONLY=1

FAILED=0
ok()   { printf "  [ OK ] %s\n" "$*"; }
bad()  { printf "  [FAIL] %s\n" "$*"; FAILED=1; }
info() { printf "  ...    %s\n" "$*"; }
step() { printf "\n== %s ==\n" "$*"; }

# ----------------------------------------------------------------------------
step "1/4  AutoDock Vina"
VINA="$HOME/bin/vina"
if [[ -x "$VINA" ]]; then
  ok "found $VINA ($("$VINA" --version 2>&1 | head -1))"
elif [[ $CHECK_ONLY -eq 1 ]]; then
  bad "missing $VINA (run ./setup.sh to install)"
else
  mkdir -p "$HOME/bin"
  if SYS_VINA="$(command -v vina 2>/dev/null)" && [[ -n "$SYS_VINA" ]]; then
    ln -sf "$SYS_VINA" "$VINA"; info "linked existing vina: $SYS_VINA"
  else
    info "downloading Vina 1.2.5 (~4 MB)"
    TMP="$HOME/bin/.vina.download"
    if command -v wget >/dev/null; then wget -q -O "$TMP" "$VINA_URL"
    else curl -sL -o "$TMP" "$VINA_URL"; fi
    if [[ -s "$TMP" && $(stat -c %s "$TMP") -gt 1000000 ]]; then
      mv "$TMP" "$VINA"; chmod +x "$VINA"
    else
      rm -f "$TMP"
      bad "download failed. Get it manually from: $VINA_URL  and save as $VINA (chmod +x)"
    fi
  fi
  [[ -x "$VINA" ]] && ok "installed $VINA ($("$VINA" --version 2>&1 | head -1))"
fi

# ----------------------------------------------------------------------------
step "2/4  Conda environments via micromamba (~3 GB each; first time ~5-15 min)"
# The cluster's shared conda is v4.10 (2021): its classic solver stalls on large
# conda-forge specs. micromamba is a single static binary with a fast solver.
MM_URL="https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64"
MM="$(command -v micromamba 2>/dev/null || true)"
[[ -z "$MM" && -x "$HOME/bin/micromamba" ]] && MM="$HOME/bin/micromamba"
if [[ -z "$MM" ]]; then
  if [[ $CHECK_ONLY -eq 1 ]]; then
    info "micromamba not installed yet (setup.sh will fetch it)"
  else
    info "downloading micromamba (~19 MB)"
    mkdir -p "$HOME/bin"
    TMP="$HOME/bin/.micromamba.download"
    fetch() { if command -v curl >/dev/null; then curl -sSL -m 120 -o "$1" "$2"; else wget -q -O "$1" "$2"; fi; }
    rm -f "$TMP"
    # source 1: GitHub release (single binary)
    fetch "$TMP" "$MM_URL" 2>/dev/null || true
    if [[ ! -s "$TMP" || $(stat -c %s "$TMP") -lt 5000000 ]]; then
      # source 2: the conda-forge channel package (GitHub is sometimes unreachable)
      info "GitHub download failed; trying the conda-forge channel"
      rm -f "$TMP"
      PKG_URL="https://conda.anaconda.org/conda-forge/linux-64/micromamba-1.5.8-0.tar.bz2"
      XD="$(mktemp -d)"
      if fetch "$XD/mm.tar.bz2" "$PKG_URL" 2>/dev/null \
         && tar -xjf "$XD/mm.tar.bz2" -C "$XD" bin/micromamba 2>/dev/null; then
        mv "$XD/bin/micromamba" "$TMP"
      fi
      rm -rf "$XD"
    fi
    if [[ -s "$TMP" && $(stat -c %s "$TMP") -gt 5000000 ]]; then
      mv "$TMP" "$HOME/bin/micromamba"; chmod +x "$HOME/bin/micromamba"; MM="$HOME/bin/micromamba"
      ok "installed micromamba ($("$MM" --version))"
    else
      rm -f "$TMP"; bad "micromamba download failed; get it from $MM_URL and save as ~/bin/micromamba (chmod +x)"
    fi
  fi
fi
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/.micromamba}"

make_env() {   # name  yml  "python-import-check"  "extra-binaries"  ["post-install command"]
  local name="$1" yml="$2" imports="$3" bins="$4" post="${5:-}"
  local prefix="$ENV_ROOT/$name"
  if [[ ! -x "$prefix/bin/python" ]]; then
    if [[ $CHECK_ONLY -eq 1 ]]; then bad "env $name missing (run ./setup.sh to create it)"; return; fi
    [[ -z "$MM" ]] && { bad "cannot create $name without micromamba"; return; }
    info "creating $name (log: $LOG)"
    mkdir -p "$ENV_ROOT"
    if ! "$MM" create -y -p "$prefix" -f "$yml" >>"$LOG" 2>&1; then
      bad "creating $name failed; see $LOG"; tail -n 15 "$LOG" | sed 's/^/         /'
      rm -rf "$prefix"; return
    fi
  fi
  if [[ -n "$post" && $CHECK_ONLY -eq 0 ]] && ! "$prefix/bin/python" -c "$imports" >>"$LOG" 2>&1; then
    info "$name: running post-install step"
    ( cd "$prefix" && eval "$post" ) >>"$LOG" 2>&1 || true
  fi
  if "$prefix/bin/python" -c "$imports" >>"$LOG" 2>&1; then
    local missing=""
    for b in $bins; do [[ -x "$prefix/bin/$b" ]] || missing="$missing $b"; done
    if [[ -n "$missing" ]]; then bad "$name: missing tools:$missing"; else ok "$name ready ($prefix)"; fi
  else
    bad "$name exists but a Python import failed; see $LOG (delete $prefix and re-run to rebuild)"
  fi
}

make_env gpcr_docking "$HERE/envs/gpcr_docking.yml" \
  "import rdkit, meeko, pdbfixer, openmm, gemmi, numpy, pandas, scipy" \
  "mk_prepare_ligand.py mk_prepare_receptor.py obabel"
make_env md_tools "$HERE/envs/md_tools.yml" \
  "import MDAnalysis, pandas, matplotlib, parmed, GMXMMPBSA" \
  "acpype antechamber tleap gmx_MMPBSA" \
  '"$prefix/bin/python" -m pip install --no-deps gmx_MMPBSA==1.6.5'

# ----------------------------------------------------------------------------
step "3/4  GROMACS (GPU) module"
if ! type module >/dev/null 2>&1; then
  for f in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /usr/share/modules/init/bash; do
    # shellcheck disable=SC1090
    [[ -f "$f" ]] && { source "$f"; break; }
  done
fi
if type module >/dev/null 2>&1; then
  GMODS="$(module avail 2>&1 | tr ' ' '\n' | grep -E '^gromacs/gpu/' | sort -u | tr '\n' ' ')"
  if [[ -n "$GMODS" ]]; then ok "GPU modules: $GMODS"; else bad "no gromacs/gpu/* module found (ask the HPC admin)"; fi
else
  bad "'module' command unavailable in this shell"
fi

# ----------------------------------------------------------------------------
step "4/4  PBS scheduler"
if command -v qsub >/dev/null && command -v qstat >/dev/null; then
  ok "qsub/qstat available"
  if qstat -Q gpu >/dev/null 2>&1; then ok "queue 'gpu' exists"; else bad "queue 'gpu' not visible to you (ask admin for access)"; fi
else
  bad "qsub not found: run this on the HPC login node"
fi

echo
if [[ $FAILED -eq 0 ]]; then
  echo "All requirements OK."
  echo "Next:  ./run.sh --workdir my_study"
  exit 0
else
  echo "Some checks failed (see [FAIL] above). Fix them and re-run ./setup.sh"
  exit 1
fi
