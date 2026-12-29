# Downstream workspaces

The three official applications consume the Engine. Each application's own thread
owns its repository; the Engine asks for application work or evidence by opening an
issue in that repository and edits no application repository. Engine agents may read
application source in independent clones under this directory. The owner's
2026-09-21 instruction leaves the main local application checkouts outside
`downstream/` unchanged.

| Downstream consumer | GitHub repository | Role or migration requirements |
|---|---|---|
| Amine-Thermodynamics | [repository](https://github.com/tannerpolley/Amine-Thermodynamics) | `docs/coordination/greenfield-migration.md` |
| MEA-Absorption-Column | [repository](https://github.com/tannerpolley/MEA-Absorption-Column) | `docs/coordination/greenfield-migration.md` |
| Lithium_Extraction | [repository](https://github.com/tannerpolley/Lithium_Extraction) | `docs/coordination/greenfield-migration.md` |
| epcsaft-pse | [repository](https://github.com/tannerpolley/epcsaft-pse) | Public Pyomo/IDAES/WaterTAP/PrOMMiS interface package that consumes the Engine wheel. |

The Engine tracks only this guide, not application source, Git repositories,
environments or build caches. There are no submodules or runtime sibling-source
imports. A fresh Engine worktree therefore contains the guide; when reading needs
application source, clone its GitHub repository into `downstream/<application>`.

The original `codex/greenfield-migration-draft` clones contain retained local edits.
Preserve them and their `copy-provenance.json` record. Their `origin` remotes point
to the main local application checkouts; do not fetch, pull or push those remotes.
Their `github` remote is the GitHub repository; fetch it to read current application `main`.
A fresh direct GitHub clone can use its normal `origin` remote. Do not reset a
retained draft to make it match a newer base.

Read the selected application's `AGENTS.md`, `docs/scientific/CONTEXT.md` and
migration requirements before work. GitHub issues own the live scope, authorization,
dependencies and execution queue; the Engine's
[scientific context](../docs/scientific/CONTEXT.md) owns shared responsibilities.
An input-requirements checkpoint does not authorize numerical-kernel implementation,
application adoption or qualification.

All numerical work consumes one explicitly identified, non-editable Engine wheel.
Download the selected public release wheel, checksum and release record before
running `uv sync --locked`. Set `tag` to the application's adopted version.

```bash
wheel_dir="build/engine-wheels/$tag"
mkdir -p "$wheel_dir"
gh release download "$tag" --repo tannerpolley/epcsaft --dir "$wheel_dir" \
    --pattern '*.whl' --pattern '*.whl.sha256' --pattern release.json
(cd "$wheel_dir" && sha256sum --check --strict ./*.whl.sha256)
commit=$(gh api "repos/tannerpolley/epcsaft/commits/refs/tags/$tag" --jq .sha)
test "$commit" = "$(jq -r .commit "$wheel_dir/release.json")"
```

The commits endpoint resolves annotated tags to their commit. Compare the wheel
name and SHA-256 to the release record and the application's retained pin.

Pin the exact saved filename in the application's `pyproject.toml`, for example:

```toml
[project]
dependencies = ["epcsaft"]

[tool.uv.sources]
epcsaft = { path = "build/engine-wheels/v<version>/epcsaft-<version>-cp313-cp313-manylinux_2_28_x86_64.whl" }
```

The 0.3.0 Linux wheels target glibc 2.28 or newer on x86-64 and ARM64.

Each application's own thread edits its dependency declaration, regenerates its
lock with `uv lock`, and runs its existing acceptance checks. Subsequent setup
obtains and verifies this exact file before `uv sync --locked`; it does not compile
the Engine. Keep the wheel after installation because `epcsaft.provenance()` reads
and hashes its `file:` installation source. Record the release tag, full commit,
local path and SHA-256 in the application's existing numerical evidence, with
its inputs and claim limits. Never pin `~/.cache/epcsaft` or an Engine task's
scratch directory.
