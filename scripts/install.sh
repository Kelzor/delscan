#!/bin/bash
# Install this checkout into the ACTIVE conda/mamba environment as a snapshot (not editable), and
# record which commit it came from so `delscan --version` can say exactly which code a run used.
#
#   mamba env create -f environment.yml      # once
#   mamba activate delscan
#   bash scripts/install.sh                  # after every `git pull` you want to run
#
# Set PYTHON to install into a specific interpreter instead of the active one.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
PY=${PYTHON:-python}

if [ -d "$HERE/.git" ] && [ -n "$(git -C "$HERE" status --porcelain)" ]; then
  echo "The working tree has uncommitted changes; refusing to install a snapshot that no commit can reproduce:" >&2
  git -C "$HERE" status --short >&2
  exit 1
fi

"$PY" -m pip install --no-deps --no-build-isolation --force-reinstall "$HERE"
PREFIX=$("$PY" -c 'import sys; print(sys.prefix)')
mkdir -p "$PREFIX/share/delscan"
{
  echo "commit: $(git -C "$HERE" rev-parse HEAD 2>/dev/null || echo unknown)"
  echo "describe: $(git -C "$HERE" describe --tags --always 2>/dev/null || echo unknown)"
  echo "installed: $(date -Is)"
  echo "source: $HERE"
} > "$PREFIX/share/delscan/installed-from.txt"
"$PY" -m delscan --version
