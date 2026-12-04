# Release maintenance

## Public release

1. Run `python3 tools/check-release-versions.py --set <version>`, then run the
   same script without arguments to check the metadata. Meson and the Python
   package read the release version from `engine/VERSION`. The private
   workspace version stays fixed. Commit the release candidate.
2. Dispatch [qualification](../../.github/workflows/qualification.yml) on the
   candidate ref and verify the run uses the candidate commit. The default
   `both` selection runs Linux release tests and Windows conda qualification
   against the same source archive. Linux builds the candidate wheel, runs
   Python and native tests, and checks the wheel with the pinned
   `epcsaft-pse` revision. Update the pin when qualifying a new wrapper
   revision. Use the test result to confirm the wrapper version or
   compatibility range stated in the release notes.
3. Download the green run's candidate archive and retain it with the candidate
   revision, archive membership and qualification results under
   `build/issue-<number>/`. Qualification creates the archive with
   `git archive --format=tar --prefix=epcsaft-<version>/ <commit> | gzip -n` and
   validates packets with the locked development dependencies.
   [.gitattributes](../../.gitattributes) owns the export exclusions. Check packet
   `license_or_use_basis` entries and inspect the archive for CC BY-NC data,
   secrets, HSL binaries, journal PDFs and personal paths.
4. Prepare `epcsaft-<version>-source-set.tar.gz` with the qualified source
   archive, exact dependency sources, Boost headers, notices and recipe.
   Include the pinned Ceres and MUMPS tarballs from the build scripts. For each
   wheel ABI, read the Debian package versions from its auditwheel SBOM. With
   Ubuntu noble deb-src enabled, fetch the matching source packages, including
   the gcc-14 .dsc, original tarball and Ubuntu changes for libgfortran5, and
   lapack for libblas3/liblapack3. On the build image use
   `dpkg-query -W -f='${source:Package}=${source:Version}\n' libgfortran5 liblapack3 libblas3`
   and `apt-get source --download-only <source-package>=<exact-version>`.
   Keep each .dsc beside its listed source files in the release source set.
   Use the candidate archive hash in the included recipe. Verify checksums
   inside the source set and create `SHA256SUMS` for the two release archives.
5. After qualification is green, tag that exact commit `v<version>`. The tag
   also triggers qualification. Attach the tagged run’s linux-release-wheel
   artifact contents (wheel, checksum and release.json). Confirm release.json’s
   commit with `gh api "repos/tannerpolley/epcsaft/commits/refs/tags/$tag" --jq .sha`. Attach the qualified source archive, the
   corresponding-source archive and `SHA256SUMS` to the draft GitHub release
   before publishing it or dispatching the PyPI workflow for that tag.
   The PyPI upload waits for verification of every wheel’s auditwheel SBOM
   against the attached source set. The gate matches the Debian package
   versions to the gcc-14 and lapack descriptors and checks the size and
   SHA-256 of each source file they list.
6. Update `release_sha256` in the committed conda recipe to the published source
   archive's SHA-256 in a follow-up PR. Dispatch
   [conda-packages](../../.github/workflows/conda-packages.yml) on the ref that
   contains that hash, once for `linux-64` and once for `win-64`. The workflow
   builds and tests the package variants and retains each platform's packages
   and checksums. Set `upload_to_anaconda` to publish the tested packages with
   the repository's `ANACONDA_API_TOKEN`. The default owner is `tannerwpolley`.
   Use a recipe ref with the split Meson build in its pinned source archive.
   For v0.2.1, use the earlier recipe ref that built that release.
7. Publish and verify the versioned Zenodo software record using the qualified
   source archive and the release metadata in `.zenodo.json`. Record the
   version DOI in the release notes and retain the concept DOI in
   `CITATION.cff`. Link the corresponding-source archive for the distributed
   binaries.

Tags, uploads, releases and Windows probe branches require release authority.

Release 0.2 targets Linux and Windows ([#446](https://github.com/tannerpolley/epcsaft/issues/446)).
macOS qualification remains available by manual dispatch. Intel macOS work is
tracked under [#3](https://github.com/tannerpolley/epcsaft/issues/3), which
absorbed [#365](https://github.com/tannerpolley/epcsaft/issues/365).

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
