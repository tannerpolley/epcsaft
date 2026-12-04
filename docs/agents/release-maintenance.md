# Release maintenance

`tools/refresh-main-wheel` distributes private development wheels and requires
a private repository. Public source releases do not use that tool.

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
   archive, exact dependency sources, Boost headers, notices, patch and recipe.
   Use the candidate archive hash in the included recipe. Verify checksums
   inside the source set and create `SHA256SUMS` for the two release archives.
5. After qualification is green, tag that exact commit `v<version>`. The tag
   also triggers qualification. Attach the qualified source archive, the
   corresponding-source archive and `SHA256SUMS` to the GitHub release so the
   published source archive matches the tested bytes.
6. Update `release_sha256` in the committed conda recipe to the published source
   archive's SHA-256 in a follow-up PR. Dispatch
   [conda-packages](../../.github/workflows/conda-packages.yml) on the ref that
   contains that hash, once for `linux-64` and once for `win-64`. The workflow
   builds and tests the package variants and retains each platform's packages
   and checksums. Set `upload_to_anaconda` to publish the tested packages with
   the repository's `ANACONDA_API_TOKEN`. The default owner is `tannerwpolley`.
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

## Private development wheels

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
