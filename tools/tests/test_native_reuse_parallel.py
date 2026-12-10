"""Compare libclang worker results and cached mutation scans with fresh serial scans."""

import ctypes.util
import json
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import native_reuse


pytestmark = pytest.mark.skipif(
    not shutil.which("clang++-18") or not ctypes.util.find_library("clang-18"),
    reason="requires Clang and libclang 18",
)


def test_parallel_scan_keeps_compile_database_order(tmp_path, monkeypatch):
    native = tmp_path / "engine/native"
    native.mkdir(parents=True)
    first, second = native / "z.cpp", native / "a.cpp"
    for path, other in ((first, "last"), (second, "first")):
        path.write_text(
            f"namespace epcsaft {{ struct State {{}}; void shared(State&); void {other}(State&); }}\n"
        )
    (native.parent / "meson.build").write_text("'native/a.cpp', 'native/z.cpp'\n")
    (tmp_path / "compile_commands.json").write_text(json.dumps([
        {"directory": str(native), "file": path.name, "arguments": ["c++", "-c", path.name]}
        for path in (first, second, first)
    ]))
    commands = native_reuse.production_commands(tmp_path, tmp_path)
    assert [command[1] for command in commands] == [first, second]

    check_output = native_reuse.subprocess.check_output

    def two_workers(args, **kwargs):
        if Path(args[0]).name == "build-jobs":
            return "2\n"
        return check_output(args, **kwargs)

    monkeypatch.setattr(native_reuse.subprocess, "check_output", two_workers)
    serial = native_reuse.scan(tmp_path, commands, jobs=1)
    parallel = native_reuse.scan(tmp_path, commands, jobs=2)
    assert parallel == serial
    assert [(site.owner.partition(" [")[0], site.file) for site in serial] == [
        ("epcsaft::first", "a.cpp"), ("epcsaft::last", "z.cpp"), ("epcsaft::shared", "z.cpp")
    ]

    errors = {path: f"#error {path.stem}\n".encode() for path in (first, second)}
    with pytest.raises(RuntimeError, match="could not inspect engine/native/z.cpp") as serial_error:
        native_reuse.scan(tmp_path, commands, errors, jobs=1)
    with pytest.raises(RuntimeError) as parallel_error:
        native_reuse.scan(tmp_path, commands, errors, jobs=2)
    assert str(parallel_error.value) == str(serial_error.value)


def test_cached_mutation_only_reparses_affected_units(tmp_path, monkeypatch):
    native = tmp_path / "engine/native"
    native.mkdir(parents=True)
    header = native / "state.hpp"
    header.write_text("#pragma once\nnamespace epcsaft { struct State {}; }\n")
    (native / "nested.hpp").write_text('#include "state.hpp"\n')
    direct, indirect, independent = [native / f"{name}.cpp" for name in ("direct", "indirect", "independent")]
    direct.write_text('#include "state.hpp"\n')
    indirect.write_text('#include "nested.hpp"\n')
    independent.write_text("// no dependencies\n")
    commands = [(native, path, ()) for path in (direct, indirect, independent)]
    extract = native_reuse.extract_units
    baseline = dict(zip(commands, extract(tmp_path, commands, {}, 1, track_inclusions=True), strict=True))
    parsed = []

    def observe(root, pending, overlays, jobs, **kwargs):
        parsed.extend(command[1] for command in pending)
        yield from extract(root, pending, overlays, jobs, **kwargs)

    monkeypatch.setattr(native_reuse, "extract_units", observe)
    for path, readers, affected in (
        (direct, "void read_source(State&);", [direct]),
        (header, "void read_header(State&);", [direct, indirect]),
    ):
        overlays = {path: (path.read_text() + f"namespace epcsaft {{ {readers} }}\n").encode()}
        cached = native_reuse.scan(tmp_path, commands, overlays, jobs=1, baseline=baseline)
        assert parsed == affected
        assert cached == native_reuse.scan(tmp_path, commands, overlays, jobs=1)
        assert len(cached) == 1 and cached[0].file == path.name
        parsed.clear()
