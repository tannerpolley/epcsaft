# Private release maintenance

`tools/refresh-main-wheel` distributes private development wheels and requires
a private repository. Public source releases do not use that tool.

The public repository is the release source. Update the version in
`pyproject.toml`, `engine/meson.build`, `CITATION.cff`, `.zenodo.json`,
`packaging/conda-forge/recipe.yaml`, the install lines in `README.md` and
`docs/site/installation.md`, and `uv.lock`. Commit the candidate, then run
`git archive --format=tar --prefix=epcsaft-<version>/ <commit> | gzip -n`.
[.gitattributes](../../.gitattributes) owns the export exclusions. Use the
candidate archive from the [qualification workflow](../../.github/workflows/qualification.yml)
for publication so the qualified and shipped bytes are identical.
Ignored local files are never
inputs to `git archive`; verify that no CC BY-NC packet or analysis input is
tracked or exported. Check each exported packet's `license_or_use_basis` and
run `data/tools/validate_packets.py` in the extracted tree with the locked
Python development dependencies. Packet locks and the
parameter index already describe the public tree; do not regenerate them unless
validation demonstrates a mismatch. Check the archive for secrets, HSL binaries,
journal PDFs and personal paths before publication.

Release 0.2 targets Linux and Windows ([#446](https://github.com/tannerpolley/epcsaft/issues/446)).
macOS qualification remains available by manual dispatch. Intel macOS work is
tracked under [#3](https://github.com/tannerpolley/epcsaft/issues/3), which
absorbed [#365](https://github.com/tannerpolley/epcsaft/issues/365).

The ASL record wire formats `epcsaft.asl.equilibrium.v9` and
`epcsaft.asl.property.v5` are frozen. Preserve the meaning and evaluation of
existing records. A breaking schema or evaluation change requires an explicit
version bump.

Retain the archive, candidate revision, membership/exclusion report and checks
under the task's `build/issue-<number>/`. Build and test the conda recipe against
that local archive with its SHA-256, outside the home directory. Prepare the
corresponding-source set with the archive, exact dependency sources, Boost
headers, notices, patch and recipe, and verify its inner and outer checksums.
The committed recipe keeps the previous published archive hash until the new
asset exists; the local test recipe and source-set recipe use the candidate hash.
After publication, a follow-up PR sets the committed recipe hash to the
published archive's SHA-256.
Tags, uploads, releases and Windows probe branches require release authority.

After merges, `tools/refresh-main-wheel` compares retained previous/candidate
prepared environments before packaging main. Select the retained baseline with
`EPCSAFT_PREVIOUS_PREPARED`; the candidate defaults to main’s prepared build tree.
The tool first pushes `main` to `engine-main` in the release repository so the tagged commit exists there.
Set `EPCSAFT_NUMERICAL_EVIDENCE` to space-separated existing evidence paths.
Wheels are `auditwheel`-repaired `manylinux_2_39` wheels carrying hidden static Ipopt
and MUMPS and bundled shared dependencies. Before retaining one it runs
`tools/check-wheel-container.sh`, which refuses
any HSL member and runs `verify-installed-wheel.py` and the Python suite in a
digest-pinned `python:3.13-slim` container without those host libraries.
It retains the wheel in `build/wheels/main-<short-commit>/`, verifies a draft's
uploaded bytes and full commit tag, then publishes the private prerelease
`main-<full-commit>` with `latest=false`; a different identity stops without
replacement. `build/wheels/main-current/` is updated after confirmed publication.
The [downstream guide](../../downstream/README.md) owns retries, authenticated
download and file pins.
