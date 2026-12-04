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

On x86-64 Linux with glibc 2.39 or newer (including Ubuntu 24.04+),
`python -m pip install epcsaft` selects a public release wheel for CPython
3.12, 3.13 or 3.14 when available. PyPI also carries the source distribution.
Building it on Linux requires Python
3.12 or later, a C and C++17 toolchain, Ninja, CMake, pkg-config, static-only
Ipopt 3.14.20, Eigen 3.4.x, and Ceres 2.2.x. Set `PKG_CONFIG_PATH` to the
Ipopt pkg-config directory before installing. Meson downloads the
checksum-pinned CppAD and HiGHS sources during configuration. See the
[installation guide](https://tannerpolley.github.io/epcsaft/installation.html)
and [Engine build instructions](https://github.com/tannerpolley/epcsaft/blob/main/engine/README.md#build-and-installation)
for details.

## License and source

The Engine is licensed under GPL-3.0-only with a [section 7 additional
permission for linking with EPL-licensed Ipopt](https://github.com/tannerpolley/epcsaft/blob/main/engine/LICENSE).
See the [third-party notices](https://github.com/tannerpolley/epcsaft/blob/main/NOTICE)
and the matching
[Corresponding Source downloads](https://github.com/tannerpolley/epcsaft/releases).
