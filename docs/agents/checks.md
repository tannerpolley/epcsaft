# Build and check commands

[Gates](workflow.md#gates) owns check selection and timing gates.

## Environment

Each checkout or extracted source tree owns its `.venv`. `uv.lock` locks Python
dependencies and `engine/rust/Cargo.lock` locks Rust dependencies. Land
declarations and lock changes together. Run `bash tools/setup.sh` at the root to install the
locked dependencies, restore and check packets, and install the editable Engine.
Run Cargo from `engine/rust/` so `engine/rust-toolchain.toml` selects Rust
1.96.1 with the minimal profile, rustfmt and Clippy.

## Build

`engine/tools/build_backend.py` owns PEP 517/660 builds with
`maturin==1.16.0`. After changing Rust or build inputs, repeat setup or run
`uv pip install --no-deps -e engine`. Imports do not rebuild native code.
`bash tools/build-engine.sh --wheel <empty-directory>` creates a wheel.
`bash tools/setup.sh --install-wheel` prepares a wheel installation for analysis.
`epcsaft.provenance()` identifies the loaded Engine.

## Check

- `bash tools/check-rust.sh` checks locked metadata, formatting, Clippy,
  workspace tests, doctests, crate architecture and dependency policy.
- `bash tools/check-affected.sh [base]` selects checks for changed inputs.
  Use `--all` for source archives and `--python` for Python tests.
- For a focused native check, run `cargo test --locked -p epcsaft-eq <filter>`
  from `engine/rust/`, choosing the crate that owns the calculation.
- `env -C engine ../.venv/bin/python -m pytest -q` runs the full Python suite,
  including tests marked `release` and `application`.
- `python3 engine/tools/sync_equation_registry.py --check` verifies the equation index.
- Use `tools/audit_wheel.py` for binary and dependency inspection and
  `tools/verify-installed-wheel.py --wheel <wheel>` for a fresh installation.

See [release qualification](../../.github/workflows/qualification.yml) and
[automatic and on-demand checks](../site/contributing.md#automatic-and-on-demand-checks).

## Public source archive

From the unpacked root:

```bash
bash tools/setup.sh
env -C engine ../.venv/bin/python -m pytest --collect-only -q
env -C engine ../.venv/bin/python -m pytest -q -rs tests/equilibrium/test_neutral_coexistence.py tests/eos/test_neutral_properties.py tests/eos/test_nacl_cross_check.py
bash tools/check-rust.sh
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
