# ePC-SAFT

ePC-SAFT is an electrolyte equation-of-state engine for fluid properties,
phase and reaction equilibrium, and parameter estimation. It exposes its
native calculations and exact derivatives through Python.

## Installation

Install the prebuilt Conda package with Python 3.13:

```sh
conda create -n epcsaft -c conda-forge -c tannerwpolley python=3.13 epcsaft
```

See [GitHub Releases](https://github.com/tannerpolley/epcsaft/releases) for
source archives and any wheels attached to a release.

Release 0.3.0 targets Linux x86-64 and ARM64 (`manylinux_2_28`, glibc 2.28
or newer), Windows x86-64, and macOS on Apple silicon and Intel.
`python -m pip install epcsaft` selects a public release wheel for CPython
3.12, 3.13 or 3.14 when available. PyPI also carries the source distribution.
Building this source distribution requires Python 3.12 or later, Rust 1.96.1,
Cargo and a system linker. The PEP 517/660 backend uses `maturin==1.16.0`
and the locked Cargo graph to build the PyO3 extension and standalone ASL
adapter. The Engine uses `pounce-rs` 0.20.0 (EPL-2.0) for nonlinear optimization.
See the
[installation guide](https://tannerpolley.github.io/epcsaft/installation.html)
and [Engine build instructions](https://github.com/tannerpolley/epcsaft/blob/main/engine/README.md#build-and-installation)
for details.

## License and source

The Engine is licensed under [BSD-3-Clause](https://github.com/tannerpolley/epcsaft/blob/main/engine/LICENSE).
See the [third-party notices](https://github.com/tannerpolley/epcsaft/blob/main/NOTICE)
and the matching
[Corresponding Source downloads](https://github.com/tannerpolley/epcsaft/releases).
