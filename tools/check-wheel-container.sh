#!/usr/bin/env bash
# Verify a public wheel in a slim Python image matching its ABI. Run the locked
# Python suite on supported workspace interpreters (3.13+).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
wheel="$(realpath "$1")"
if [[ $# == 3 || $# == 4 ]]; then
    evidence_dir=${4:-wheel-evidence}
    mkdir -p "$evidence_dir"
    baseline=$2 archive=$(realpath "$3")
    case "${wheel##*/}" in
        *-cp312-cp312-*) abi=cp312 digest=5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016 ;;
        *-cp313-cp313-*) abi=cp313 digest=168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7 ;;
        *-cp314-cp314-*) abi=cp314 digest=03d49e06b761277805c529646a538515c22d7b1e2240fc62b704b0e027a2ae2e ;;
        *) echo "Unsupported wheel ABI: $wheel" >&2; exit 1 ;;
    esac
    # Neither runtime inherits the build prefix, venv or loader search path.
    for runtime in baseline trixie; do
        image=$baseline
        if [[ $runtime == trixie ]]; then image="python:3.${abi#cp3}-slim-trixie@sha256:$digest"; fi
        docker run --rm -v "$wheel:/wheel/${wheel##*/}:ro" -v "$archive:/candidate.tar.gz:ro" \
            "$image" bash -euo pipefail -c '
                if ! command -v readelf >/dev/null; then
                    apt-get update -qq && apt-get install -y -qq --no-install-recommends binutils
                fi
                unset LD_LIBRARY_PATH PYTHONPATH
                if [[ $1 == baseline ]]; then
                    [[ $(getconf GNU_LIBC_VERSION) == "glibc 2.28" ]]
                    export PATH="/opt/python/$2-$2/bin:$PATH"
                fi
                getconf GNU_LIBC_VERSION
                uname -m
                python -m venv /test
                export PATH="/test/bin:$PATH"
                python --version
                mkdir /src && tar -xzf /candidate.tar.gz -C /src --strip-components=1
                cd /src/engine
                python -m pip install --only-binary=:all: pyelftools==0.33 /wheel/*.whl
                python ../tools/verify-installed-wheel.py --wheel /wheel/*.whl
                python -m pip install --only-binary=:all: pytest==9.1.1 idaes-pse==2.12.0 pyomo==6.10.1
                python -m pip check
                python -m pytest -q -p no:cacheprovider tests/test_release_compatibility.py::test_frozen_property_v5 \
                    tests/test_release_compatibility.py::test_frozen_equilibrium_v9
            ' bash "$runtime" "$abi" 2>&1 | tee "$evidence_dir/$runtime.log"
    done
    exit 0
fi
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
# Use the qualification action's verified tools (or the local IDAES install).
# Mount only the two consumers' files, outside all discovery paths until pytest.
mounts=()
if [[ ${wheel##*/} != *-cp312-cp312-* ]]; then
    bin="${IDAES_DATA:-$HOME/.idaes}/bin"
    for tool in ipopt libpynumero_ASL.so; do
        [[ -f "$bin/$tool" ]] || { echo "Missing external IDAES tool: $bin/$tool" >&2; exit 1; }
        mounts+=(--mount "type=bind,src=$bin/$tool,dst=/opt/idaes/bin/$tool,readonly")
    done
fi
python3 data/tools/qualification_inputs.py restore "$scratch/inputs"
git archive HEAD | docker run --rm -i -v "$wheel:/wheel/${wheel##*/}:ro" -v "$requirements:/requirements.txt:ro" \
    -v "$scratch/inputs:/test-inputs:ro" \
    -v "$(command -v uv):/usr/local/bin/uv:ro" "${mounts[@]}" \
    "$image" bash -euo pipefail -c '
mkdir /src && tar -x -C /src && cd /src/engine
apt-get update -qq && apt-get install -y -qq --no-install-recommends binutils
if [[ $(python -c "import sys; print(sys.version_info.minor)") == 12 ]]; then
    # The repository test environment requires 3.13+. Verify installation and ABI on 3.12.
    python -m pip install -q pyelftools /wheel/*.whl
    exec python ../tools/verify-installed-wheel.py --wheel /wheel/*.whl
fi
uv pip install -q --system -r /requirements.txt
python -m pip install --no-deps /wheel/*.whl
python ../tools/verify-installed-wheel.py --wheel /wheel/*.whl
cp -r /test-inputs/. /src/
# Install external Ipopt runtime libraries only after clean wheel verification.
apt-get update -qq
apt-get install -y -qq --no-install-recommends libblas3 liblapack3 libgfortran5 libgomp1
export IDAES_DATA=/opt/idaes PYOMO_CONFIG_DIR=/opt/idaes PATH="/opt/idaes/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m pytest -q -p no:cacheprovider'
