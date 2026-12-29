# Installation

The Engine performs the thermodynamic calculations in Rust; Python declares
inputs and reads results. The notebooks read parameter packets and observation
files under `data/` and `engine/tests/cases/` of the source release. Run the notebooks
from the root of the unpacked source archive of the same
[release](https://github.com/tannerpolley/epcsaft/releases).
The [water-state notebook](examples/parameters-and-water-state.ipynb) checks
an installation with a native pressure closure.

## Conda package

Install release 0.3.0 from the `tannerwpolley` channel when available.
Conda is the recommended route. The 0.2.2 wheel requires glibc 2.39 or newer
on x86-64 Linux. The 0.3.0 Linux wheels target `manylinux_2_28` (glibc 2.28
or newer) on x86-64 and ARM64. Run `python -m pip install epcsaft` to
install a compatible wheel when available.
PyPI also carries the source distribution.

The table separates release 0.2.2 from the targets under qualification.
Each target covers CPython 3.12, 3.13 and 3.14. A candidate entry is a
build target only. Check the matching release assets for availability
and the wheel tags for the minimum macOS version.

| System | Published binaries in 0.2.2 | Candidate wheel target | Candidate Conda target |
|---|---|---|---|
| Linux x86-64 | Wheel (glibc ≥ 2.39), Conda | `manylinux_2_28_x86_64` | `linux-64` |
| Linux ARM64 | None | `manylinux_2_28_aarch64` | — |
| Windows x86-64 | Conda | `win_amd64` | `win-64` |
| macOS Apple silicon | None | `macosx_arm64` | `osx-arm64` |
| macOS Intel | None | `macosx_x86_64` | `osx-64` |

Replace `python=3.13` below with `python=3.12` or `python=3.14` to choose
another supported version:

```bash
conda create -n epcsaft -c conda-forge -c tannerwpolley python=3.13 epcsaft=0.3.0
conda activate epcsaft
python -c 'import epcsaft; print(epcsaft.__file__)'
```

Current builds include the Python interface, PyO3 extension, standalone Rust
ASL adapter and third-party notices. The Engine uses `pounce-rs` 0.20.0
(EPL-2.0) for nonlinear optimization. Published release `0.2.2` includes the FeOs Gross–Sadowski 2001 and
2002 packets in Conda packages only (wheels do not carry the packet tree).
Builds from this source tree include 21 packets. They cover the FeOs Gross–Sadowski 2001 and 2002
pure-component packets, the 2002 binary interaction packet, dipolar fluids in
`feos-gross-vrabec-2006/1`, quadrupolar fluids in `feos-gross-2005/1`, both NASA Glenn
ideal-gas packet versions, the NASA CEA condensed thermochemistry packet,
12 USGS PHREEQC packets for 14 minerals including `phreeqc-halite/1`, and
`iapws-2009-ice-ih/1`. The 13 solid packets require an explicit choice of
liquid model. Held electrolyte parameters are excluded.
The same selection ships in wheels, Conda packages, and the Python source
distribution. For other available EOS packets, download the matching source archive
and pass its `data/packets` directory to
`Parameters.from_packets`; see [packet selection](guide/parameters-and-models.md#installed-and-downloaded-packets).
Each packet states its own use terms.

Start with [first calculations](quickstart.md). Saturation and flash use the
installed packets. The NaCl example gives the download command for its packet.

## Build from source

On Linux, install Python 3.13, `uv`, a system linker and Rust 1.96.1
with Cargo. The toolchain is pinned in `engine/rust-toolchain.toml`.
The PEP 517/660 backend uses `maturin==1.16.0` and the locked Cargo graph.
The first build needs network access for dependencies.
Run these commands from the unpacked source root.

```bash
bash tools/setup.sh
.venv/bin/python -c 'import epcsaft; print(epcsaft.__file__)'
```

Activate the environment with `source .venv/bin/activate` before interactive
Python or Jupyter work. After native changes, run `bash tools/setup.sh`
again or use `uv pip install --no-deps -e engine`. Imports use the last built
images. See the
[Engine build instructions](https://github.com/tannerpolley/epcsaft/blob/main/engine/README.md#build-and-installation).

## Optional process calculations

Ordinary state and equilibrium calculations need neither IDAES nor Pyomo.
The locked source environment includes the pinned Python packages used by the
[process-model examples](guide/process-models.md). The
[methane ASL notebook](examples/methane-asl-properties.ipynb) calls the installed
Engine property library without an external Ipopt executable. The
[IDAES settler notebook](examples/idaes-two-liquid-settler.ipynb) additionally
needs upstream IDAES solver tools. Obtain them directly from upstream and
follow the [external-tool boundary and acknowledgement](contributing.md#optional-process-example-tools).

## Check the calculation you installed

Continue with the [quickstart](quickstart.md). Check units, source selection,
branch and achieved residuals before interpreting a value. The
[parameter rules](theory/algorithms.md#alg-parameters) and
[density algorithm](theory/algorithms.md#alg-density) define these operations;
the [Python model reference](api/eos.rst) gives the call signatures.
