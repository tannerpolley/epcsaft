# Build and check commands

[Gates](workflow.md#gates) owns check selection and timing gates.

## Environment

Each checkout or extracted source tree owns its `.venv`. `uv.lock` locks Python
dependencies and `engine/rust/Cargo.lock` locks Rust dependencies. Land
declarations and lock changes together. Rerun setup for Python changes.

Run Cargo from `engine/rust/` so `rust-toolchain.toml` selects Rust 1.96.1
with the minimal profile, `rustfmt` and `clippy`.

- `bash tools/setup.sh --native`: internal Engine work; locked environment and
  `build/engine-meson/shared`, no Python extension.
- `bash tools/setup.sh`: the lead's downstream batch; editable `engine/`
  (imports rebuild native changes).

Setup rebuilds after a compiler or HiGHS change; after another system library
upgrade, remove `build/engine-meson/shared` first. `epcsaft.provenance()`
identifies the loaded Engine.

Checks need `clang-format-18` and the locked Ruff; native reuse needs
`clang++-18` and `libclang1-18`; `check-pr-native` needs `clang-18`,
`clang++-18`, `clang-tidy-18`, `run-clang-tidy-18`, `file` and `nm`.

## Build

Use `tools/build-engine.sh` or `tools/native-run`; never `meson install`.
`tools/locked-ninja` takes its job cap from `tools/build-jobs` (free memory and
CPU allowance); new Ninja trees link one target at a time.

- `EPCSAFT_BUILD_JOBS`: requested maximum for unlocked builds.
- `EPCSAFT_LOCKED_BUILD_JOBS`: maximum for the single build holding
  `EPCSAFT_GLOBAL_NINJA_LOCK`.
- Worktrees share `ccache`: `max_size >= 25G`, `hash_dir = false`,
  `compiler_check = content`, `CCACHE_NOHASHDIR=1`, `CCACHE_BASEDIR` = tree root.

## Check

- Run `bash tools/check-rust.sh` from the repository root after native setup
  for the Rust workspace checks and live comparison with the C++ oracle.
- `bash tools/check-affected.sh [base]`: source checks and affected C++ cases,
  with a `clang-18` pre-check of changed native files. `--all` for source
  archives; `--python` adds PR-tier Python tests and linked-image checks.
  `EPCSAFT_VERBOSE=1` prints full build logs.
- `bash engine/tools/run-native-tests.sh [name...]`: no names runs the fast
  suites (`contributions`, `properties`, `diagnostics`, `specification`,
  `surface_example`, `regression`). `check-affected.sh --python` regenerates the
  `regression` fixture `mea_capped_addition.inc` when its inputs change and fails
  if it differs.
- `tools/check-pr-native`: instrumented native checks.
- Revision comparisons need a Git checkout with history; setup and status also
  work from an extracted source tree.

`tools/native-run` rebuilds one program in the checkout's Meson directory and
runs it without Python (running `setup.sh --native` first if needed):

```bash
tools/native-run equilibrium_checks --list        # test ids, arguments, aliases
tools/native-run equilibrium_checks caloric-admission
tools/native-run equilibrium/Automatic_fast/e5-neutral   # Meson test name
```

Find a case by claim prefix (`grep -n '"e5-9/' engine/tests/native/*.cpp`).
Case families are separate units (e.g. `equilibrium_e5_checks.cpp`);
`<program>.cpp` holds only the registry.

`tools/native-isolated` builds in a temporary detached worktree:

```bash
tools/native-isolated falsify equilibrium_checks E2-2 plant.diff  # passes only if the planted case fails
tools/native-isolated compare regression_checks ionic-addition origin/main  # rows at 1e-10
```

Test tiers: Python `pytest.mark.release` or `pytest.mark.application`
(`pytest.param` for single rows); native `Release` or `Application` beside
`Automatic_fast` and `Explicit`.
[Release qualification](../../.github/workflows/qualification.yml) runs pytest
unfiltered and `bash engine/tools/run-native-tests.sh '*'`. See
[automatic and on-demand checks](../site/contributing.md#automatic-and-on-demand-checks).

## Public source archive

From the unpacked root:

```bash
bash tools/setup.sh
env -C engine ../.venv/bin/python -m pytest --collect-only -q
env -C engine ../.venv/bin/python -m pytest -q -rs tests/equilibrium/test_neutral_coexistence.py tests/eos/test_neutral_properties.py tests/eos/test_nacl_cross_check.py
tools/native-run properties_checks TemperatureLaws
```

The archive keeps all 99 cross-check requests; the 52 C3 requests need the
private NaCl model, and tests needing excluded inputs skip. Release
qualification restores those inputs; a partial restore must supply every locked
Held packet and derivative.

## Documentation

`nice -n 10 bash tools/build-docs.sh` writes `build/docs/html`
(`EPCSAFT_NOTEBOOK_EXECUTION=force` re-runs notebooks). Process examples need
the [optional IDAES extensions](../site/contributing.md#optional-process-example-tools);
keep their HSL-containing files out of the repository, builds and uploads.
