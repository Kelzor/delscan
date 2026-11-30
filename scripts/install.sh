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

# Build from a clean copy of the commit in a local temporary directory, not in place: building in the
# checkout fails on some network filesystems (setuptools cannot delete its own build directory), and a
# copy of HEAD guarantees the installed code is exactly the recorded commit.
SRC=$(mktemp -d "${TMPDIR:-/tmp}/delscan-install.XXXXXX")
trap 'rm -rf "$SRC"' EXIT
if [ -d "$HERE/.git" ]; then git -C "$HERE" archive HEAD | tar -x -C "$SRC"; else cp -R "$HERE/." "$SRC/"; fi
"$PY" -m pip install --no-deps --no-build-isolation --force-reinstall "$SRC"
PREFIX=$("$PY" -c 'import sys; print(sys.prefix)')
mkdir -p "$PREFIX/share/delscan"
{
  echo "commit: $(git -C "$HERE" rev-parse HEAD 2>/dev/null || echo unknown)"
  echo "describe: $(git -C "$HERE" describe --tags --always 2>/dev/null || echo unknown)"
  echo "installed: $(date -Is)"
  echo "source: $HERE"
} > "$PREFIX/share/delscan/installed-from.txt"
"$PY" -m delscan --version
