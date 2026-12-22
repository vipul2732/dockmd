#!/bin/bash
# dockmd installer. Run it as YOURSELF on the HPC login node.
#
#   git clone https://github.com/vipul2732/dockmd.git ~/dockmd
#   bash ~/dockmd/install.sh
#
# (or: tar xzf dockmd-1.0.tar.gz && bash dockmd/install.sh)
#
# What it does (everything stays in your own home directory):
#   1. copies the tool to ~/dockmd
#   2. installs Vina + the two conda environments (setup.sh)
#   3. creates the `dockmd` command in ~/bin and puts ~/bin on your PATH
set -euo pipefail

SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEST="${DOCKMD_HOME:-$HOME/dockmd}"

echo "== Installing dockmd into $DEST =="
if [[ "$SRC" != "$DEST" ]]; then
  mkdir -p "$DEST"
  # copy code, excluding caches and any previous run output
  (cd "$SRC" && tar --exclude='__pycache__' --exclude='*.pyc' --exclude='dockmd_run' -cf - .) \
    | (cd "$DEST" && tar -xf -)
fi
chmod +x "$DEST"/*.sh

# launcher: `dockmd` works from any directory
mkdir -p "$HOME/bin"
cat > "$HOME/bin/dockmd" <<EOF
#!/bin/bash
exec "$DEST/run.sh" "\$@"
EOF
chmod +x "$HOME/bin/dockmd"

# make sure ~/bin is on PATH for future logins
case ":$PATH:" in
  *":$HOME/bin:"*) ;;
  *)
    if ! grep -q '# dockmd PATH' "$HOME/.bashrc" 2>/dev/null; then
      printf '\n# dockmd PATH\nexport PATH="$HOME/bin:$PATH"\n' >> "$HOME/.bashrc"
    fi
    export PATH="$HOME/bin:$PATH"
    echo "  added ~/bin to PATH in ~/.bashrc (run 'source ~/.bashrc' or log in again)"
    ;;
esac

# install Vina + conda envs, verify GROMACS/PBS
bash "$DEST/setup.sh"
RC=$?

echo
echo "Installed. To start a study from ANY directory:"
echo "    dockmd --workdir my_study"
exit $RC
