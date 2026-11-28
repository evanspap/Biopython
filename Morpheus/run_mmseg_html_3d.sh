#!/usr/bin/env bash
# Run from WSL. Override MMSEG_PYTHON if your analysis venv is elsewhere.
# Examples: bash run_mmseg_html_3d.sh --protein AK2 --dry-run
#           bash run_mmseg_html_3d.sh --all
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${MMSEG_PYTHON:-$HOME/.venvs/mmseg-overlap-v2/bin/python}"
if [[ ! -x "$PYTHON_BIN" ]]; then
    echo "Analysis Python not found: $PYTHON_BIN" >&2
    echo 'Set MMSEG_PYTHON to the Python executable in your existing analysis environment.' >&2
    exit 1
fi
exec "$PYTHON_BIN" "$SCRIPT_DIR/batch_pocket_overlap_html_3d.py" "$@"
