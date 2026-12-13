#!/usr/bin/env bash
# Verify a public wheel in a slim Python image matching its ABI. Run the locked
# Python suite on supported workspace interpreters (3.13+).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
wheel="$(realpath "$1")"
# The suite's locked test environment (pytest, pyomo, ...), installed by the host's uv.
scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT
requirements="$scratch/requirements.txt"
uv export --locked --no-emit-workspace --no-hashes --all-packages --extra structure --quiet >"$requirements"
case "${wheel##*/}" in
    *-cp312-cp312-*) image=python:3.12-slim-trixie ;;
    *-cp313-cp313-*) image=python:3.13-slim@sha256:70729b46c69b4f1e97c4822c1af3df53a1476cf5ddc6c087c0c10bc3a5678c2f ;;
    *-cp314-cp314-*) image=python:3.14-slim-trixie ;;
    *) echo "Unsupported wheel ABI: $wheel" >&2; exit 1 ;;
esac
python3 data/tools/qualification_inputs.py restore "$scratch/inputs"
git archive HEAD | docker run --rm -i -v "$wheel:/wheel/${wheel##*/}:ro" -v "$requirements:/requirements.txt:ro" \
    -v "$scratch/inputs:/test-inputs:ro" \
    -v "$(command -v uv):/usr/local/bin/uv:ro" \
    "$image" bash -euo pipefail -c '
mkdir /src && tar -x -C /src && cd /src/engine
if [[ $(python -c "import sys; print(sys.version_info.minor)") == 12 ]]; then
    # The repository test environment requires 3.13+. Verify installation and ABI on 3.12.
    uv pip install -q --system pyelftools /wheel/*.whl
    exec python ../tools/verify-installed-wheel.py --wheel /wheel/*.whl
fi
uv pip install -q --system -r /requirements.txt /wheel/*.whl
python ../tools/verify-installed-wheel.py --wheel /wheel/*.whl
cp -r /test-inputs/. /src/
python -m pytest -q -p no:cacheprovider'
