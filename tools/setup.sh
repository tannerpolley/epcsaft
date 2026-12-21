#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
uv sync --python 3.13 --all-packages --no-install-workspace --locked --inexact
bash data/tools/restore_feos.sh
bash tools/quiet "packets" .venv/bin/python data/tools/validate_packets.py
exec bash tools/build-engine.sh "$@"
