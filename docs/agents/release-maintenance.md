# Release maintenance

## Public release

1. Open a version-bump PR with `python3 tools/check-release-versions.py --set <version>`.
   Run the checker again without arguments, then merge the PR into main.
2. Rehearse the [release workflow](../../.github/workflows/release.yml)
   with `dry_run` on the candidate branch. Inspect the private draft
   `dry-run-v<version>-<commit>` and the retained test evidence. This run
   cannot tag, publish to GitHub, PyPI or Anaconda.org, or deploy the site.
   Check the companion against these exact artifacts under
   [#476 D7](https://github.com/tannerpolley/epcsaft/issues/476#issuecomment-7666881468)
   before claiming joint support. Record actual installations separately
   from the [target matrix](../site/installation.md#conda-package).
3. Dispatch the production workflow on main. Review the new draft assets,
   their digests and the documentation build. Edit the notes as needed.
   Approve the release environment to tag the reviewed commit and publish
   the draft. Selected upload jobs recheck the staged file digests, then
   send the tested packages to their registries and deploy the checked site.
   Verify the Zenodo version DOI and record it in the release notes. Keep
   the concept DOI in CITATION.cff. Use the source set's rendered recipe for
   conda-forge submission.

## Archive and upload contract

The candidate is one Git archive, `epcsaft-<version>.tar.gz`, identified by
its embedded commit and SHA-256. Use that archive for the four Conda builds,
the five wheel runners and both calls to
[qualification.yml](../../.github/workflows/qualification.yml).
The `scope: linux-release` call starts alongside the builds and uses a
separate wheel for the Linux full suite and frozen consumer replay.
After the Conda and Python builds finish, the `scope: conda` call with
`prebuilt: true` tests each of the twelve built Conda packages and compares
it against the matching release wheel. Apple Silicon qualifies all three
Python versions on one runner with separate test environments, output
directories and evidence artifacts. Intel uses one runner per Python version.

Keep the separately tested PyPI source distribution in `python-dist`.
It shares the Git archive's filename but has its own digest and contents.

- The [Intel macOS Conda build](../../.github/workflows/conda-packages.yml)
  uses two Intel runners. One builds 3.12 and the other builds 3.13 followed
  by 3.14 with warm Cargo and rattler caches. A Linux job combines their
  logs, verifies all three packages and publishes the platform artifacts.
- The [Python build](../../.github/workflows/python-distributions.yml)
  uses one runner per platform. Each of the five runners builds CPython
  3.12, 3.13 and 3.14 wheels with the pinned Rust toolchain
  and `engine/tools/build_backend.py`. On Intel macOS, the wheel
  job first builds `epcsaft-asl` with standard flags. It then builds an
  `epcsaft-py` rlib with `extension-module`, maturin's macOS
  `CARGO_ENCODED_RUSTFLAGS` and `PYO3_PYTHON` from `uv python find 3.13`.
  Only this temporary binding build uses optimization level 0 and 16
  codegen units. Its dependencies retain their release settings and the
  features selected by PyO3. All three wheels build in parallel with
  normal release settings. Python 3.13 uses the cached Cargo target
  directory and 3.12 and 3.14 each use
  a temporary copy. Verify each wheel in a fresh
  environment and retain its evidence separately. Keep the
  fifteen wheel artifacts separate until their target keys match. Supply
  extra corresponding sources under `wheel-sources/` by archive basename.
  Identical copies can share a cache entry. Conflicting bytes fail assembly.
- Run `tools/audit_wheel.py` on each wheel and verify fresh installations with
  `tools/verify-installed-wheel.py --wheel <wheel>`. Check that only the PyO3
  extension and standalone ASL image ship as Engine binaries. Inspect ELF,
  PE and Mach-O dependencies, licenses, packet bytes and
  corresponding sources on the assembly host. Require a complete
  `wheels.json` keyed by `version/ABI/platform` both inside the source set
  and beside it. The draft also includes every wheel and its SHA-256
  sidecar, both source archives, their `SHA256SUMS` and `release.json`.
  The latter retains the top-level cp313 Linux x86-64 pointer, lists
  every wheel and Conda package, and records the distinct sdist digest.
- Each `conda-packages-<platform>` artifact holds three packages,
  `packages.json` and `SHA256SUMS`. Check platform, Python variant,
  version, commit, archive and package hashes before review. Upload only
  the twelve checked packages. PyPI receives only the fifteen checked
  wheels and one sdist after strict Twine checks.
- For a standalone [tag upload](../../.github/workflows/publish-pypi.yml),
  select a published version tag. Its peeled commit and reviewed archive
  must agree with the release record. The same build matrix runs again.
  A rebuilt wheel that differs from the published source-set inventory,
  or a changed sdist digest, blocks upload. Investigate differences
  before retrying. Historical releases without this inventory cannot
  use this path.

## One-time publication setup

Restrict the GitHub release environment to main and require tannerpolley as
reviewer. Configure the pypi environment for main and version tags with no
additional reviewer. Register tannerpolley/epcsaft, workflow release.yml and
environment pypi as the PyPI Trusted Publisher. Register publish-pypi.yml with
the same environment to enable standalone tag-bound uploads. Configure the
ANACONDA_API_TOKEN repository secret for the selected Anaconda.org owner and
enable GitHub Actions as the Pages source. Enable the repository in Zenodo.

The ASL record wire formats `epcsaft.asl.equilibrium.v9` and
`epcsaft.asl.property.v5` are frozen. Preserve the meaning and evaluation of
existing records. A breaking schema or evaluation change requires an explicit
version bump.

## Local main wheels

After merges, `tools/refresh-main-wheel` compares the retained build selected by
`EPCSAFT_PREVIOUS_PREPARED` with the candidate. Set `EPCSAFT_NUMERICAL_EVIDENCE`
to existing evidence paths. The tool checks the wheel in a clean container,
retains it in `build/wheels/main-<short8>/` and updates `build/wheels/main-current/`.
The [downstream guide](../../downstream/README.md) describes public release pins.
