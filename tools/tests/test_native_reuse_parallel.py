"""Compare libclang worker results and cached mutation scans with fresh serial scans."""

import ctypes.util
import json
import shutil
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import native_reuse


pytestmark = pytest.mark.skipif(
    not shutil.which("clang++-18") or not ctypes.util.find_library("clang-18"),
    reason="requires Clang and libclang 18",
)


@pytest.fixture(autouse=True)
def disable_disk_cache(monkeypatch):
    monkeypatch.setenv("EPCSAFT_NATIVE_REUSE_CACHE", "off")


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


def test_parallel_scan_diagnostics_order_fast_fail_and_clean_exit(tmp_path):
    tools_dir = Path(__file__).resolve().parents[1]
    helper = tmp_path / "fake_extract_helper.py"
    helper.write_text(
        "import time\n"
        "import native_reuse\n"
        "def fake_extract(root, resource, overlays, exported_readers, track_inclusions, command):\n"
        "    name = command[1].name\n"
        "    if name == 'first_slow_err.cpp':\n"
        "        time.sleep(0.3)\n"
        "        raise RuntimeError('error-first')\n"
        "    if name == 'second_fast_err.cpp':\n"
        "        raise RuntimeError('error-second')\n"
        "    if name == 'fail_now.cpp':\n"
        "        raise RuntimeError('immediate-fail')\n"
        "    if name == 'stall.cpp':\n"
        "        time.sleep(30.0)\n"
        "    return native_reuse.UnitFacts()\n"
    )
    script = f"""
import sys, time
from pathlib import Path
import native_reuse
import fake_extract_helper

def fake_check_output(args, **kwargs):
    if Path(args[0]).name == "build-jobs":
        return "2\\n"
    return "/unused\\n"

native_reuse.subprocess.check_output = fake_check_output
native_reuse.extract_unit = fake_extract_helper.fake_extract
root = Path({str(tmp_path)!r})

# 1. Delayed first error still beats earlier second error (matches serial order).
cmds = [(root, root / "first_slow_err.cpp", ()), (root, root / "second_fast_err.cpp", ())]
try:
    list(native_reuse.extract_units(root, cmds, {{}}, jobs=2, timeout=10.0))
    raise AssertionError("expected RuntimeError")
except RuntimeError as err:
    assert str(err) == "error-first", str(err)

# 2. First unit fails while second stalls: fails fast without waiting on stall.
t0 = time.monotonic()
cmds = [(root, root / "fail_now.cpp", ()), (root, root / "stall.cpp", ())]
try:
    list(native_reuse.extract_units(root, cmds, {{}}, jobs=2, timeout=10.0))
    raise AssertionError("expected RuntimeError")
except RuntimeError as err:
    assert str(err) == "immediate-fail", str(err)
assert time.monotonic() - t0 < 5.0

# 3. Stalled worker hits timeout, reports earlier completed error, and exits cleanly.
t0 = time.monotonic()
cmds = [(root, root / "stall.cpp", ()), (root, root / "second_fast_err.cpp", ())]
try:
    list(native_reuse.extract_units(root, cmds, {{}}, jobs=2, timeout=0.5))
    raise AssertionError("expected TimeoutError")
except TimeoutError as err:
    assert "error-second" in str(err), str(err)
assert time.monotonic() - t0 < 5.0
print("OK")
"""
    import os
    import subprocess
    env = {**os.environ, "PYTHONPATH": f"{tools_dir}:{tmp_path}"}
    run = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=env, timeout=15)
    assert run.returncode == 0, run.stderr
    assert run.stdout.strip() == "OK"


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
