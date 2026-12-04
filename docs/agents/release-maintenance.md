# Release maintenance

## Public release

1. Open a version-bump PR with `python3 tools/check-release-versions.py --set <version>`.
   Run the checker again without arguments, then merge the PR into main.
2. Dispatch the [release workflow](../../.github/workflows/release.yml) on main.
   It qualifies the candidate on Linux and Windows, builds the conda packages,
   sdist and three Python wheels, matches their SBOMs to the corresponding
   source, and checks the documentation. A successful run creates a draft
   GitHub release. For a rehearsal, select `dry_run` and inspect the separate
   draft named `dry-run-v<version>-<commit>`.
3. Review the draft assets and edit the notes as needed. Approve the release
   environment to tag the candidate commit and publish the draft. The selected
   publication jobs upload the tested packages and deploy the checked site.
   Verify the Zenodo version DOI and record it in the release notes. Keep the
   concept DOI in CITATION.cff. Use the source set's rendered recipe for
   conda-forge submission.

## One-time publication setup

Restrict the GitHub release environment to main and require tannerpolley as
reviewer. Configure the pypi environment for main and version tags with no
additional reviewer. Register tannerpolley/epcsaft, workflow release.yml and
environment pypi as the PyPI Trusted Publisher. Register publish-pypi.yml with
the same environment to enable standalone tag-bound uploads. Configure the
ANACONDA_API_TOKEN repository secret for the selected Anaconda.org owner and
enable GitHub Actions as the Pages source. Enable the repository in Zenodo.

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
