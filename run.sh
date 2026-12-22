#!/bin/bash
# Launch the interactive dockmd pipeline.
#   ./run.sh [--workdir DIR] [--yes]        (or just:  dockmd --workdir DIR)
# On a first run (anything missing) it installs the requirements automatically.
set -euo pipefail
HERE="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"

DOCK_PY="$HOME/.conda/envs/gpcr_docking/bin/python"
MD_PY="$HOME/.conda/envs/md_tools/bin/python"

if [[ ! -x "$HOME/bin/vina" || ! -x "$DOCK_PY" || ! -x "$MD_PY" ]]; then
  echo "First run: installing requirements (one time, ~10-20 min)..."
  bash "$HERE/setup.sh" || { echo "Setup incomplete; fix the [FAIL] items and re-run."; exit 1; }
fi

PYTHONPATH="$HERE" exec "$DOCK_PY" -m dockmd "$@"
