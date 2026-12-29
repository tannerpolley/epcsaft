"""Exercise wheel retention and publication in disposable canonical checkouts."""

import hashlib
import json
import os
import select
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

fcntl = pytest.importorskip("fcntl")
TOOLS = Path(__file__).resolve().parents[1]
CURRENT = Path("build/wheels/main-current")
REFRESH = [sys.executable, "-c", """
import runpy, sys
from pathlib import Path
sys.path.insert(0, "tools")
import timing_lock
timing_lock.PATH = Path("timing.lock")
runpy.run_path("tools/refresh-main-wheel", run_name="__main__")
"""]
CONFLICT = "wheel/release conflict:"
UNCLEAN = "the canonical main checkout must be clean:"


def git(*args):
    return subprocess.check_output(["git", *args], text=True).strip()


@pytest.fixture
def checkout(monkeypatch):
    with tempfile.TemporaryDirectory() as directory, monkeypatch.context() as env:
        env.chdir(directory)
        for key in os.environ.copy():
            if key.startswith("GIT_"):
                env.delenv(key)
        env.setenv("GIT_CONFIG_GLOBAL", os.devnull)
        env.setenv("EPCSAFT_NUMERICAL_EVIDENCE", "evidence")
        env.setenv("BUILD_CHANGE", "")
        git("init", "-b", "main")
        git("config", "user.name", "Wheel Test")
        git("config", "user.email", "wheel@example.org")
        Path(".gitignore").write_text("build/\n.venv/\n__pycache__/\ntiming.lock\n")
        Path("input").touch()
        Path("evidence").touch()
        Path(".venv/bin").mkdir(parents=True)
        Path(".venv/bin/python").symlink_to(sys.executable)
        tools = Path("tools")
        tools.mkdir()
        for name in ("refresh-main-wheel", "host_state.py", "timing_lock.py"):
            shutil.copy2(TOOLS / name, tools)
        (tools / "setup.sh").write_text("exit 0\n")
        (tools / "check-wheel-container.sh").write_text('test -f "$1"\n')
        (tools / "engine_identity.py").write_text("""
import json, subprocess
head = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
print(json.dumps({"source_revision": head, "toolchain": {}}))
""")
        (tools / "build-engine.sh").write_text("""
set -eu
wheel="$2/epcsaft-test.whl"
.venv/bin/python - "$wheel" <<'END'
import sys, zipfile
with zipfile.ZipFile(sys.argv[1], "w") as archive:
    archive.writestr("epcsaft-test.dist-info/WHEEL", "Tag: py3-none-any")
END
case "$BUILD_CHANGE" in
    advance) echo changed > input; git commit -qam advance ;;
    dirty) echo changed > input ;;
    switch) git switch -qc other ;;
    unexpected) exit 1 ;;
esac
echo "$wheel"
""")
        git("add", ".")
        git("commit", "-qm", "initial")
        yield Path("build/wheels") / ("main-" + git("rev-parse", "--short=8", "HEAD"))


def refresh():
    return subprocess.run(REFRESH, capture_output=True, text=True, timeout=10)


def test_clean_build(checkout):
    commit = git("rev-parse", "HEAD")
    result = refresh()
    assert result.returncode == 0, result.stderr
    record = json.loads((checkout / "release.json").read_text())
    assert record["commit"] == commit
    wheel = checkout / record["wheel"]
    digest = hashlib.sha256(wheel.read_bytes()).hexdigest()
    assert record["sha256"] == digest
    assert (checkout / (wheel.name + ".sha256")).read_text() == f"{digest}  {wheel.name}\n"
    assert (CURRENT / wheel.name).read_bytes() == wheel.read_bytes()
    assert f"main {commit}, sha256 {digest}" in (CURRENT / "README").read_text()


@pytest.fixture
def cached(checkout, monkeypatch):
    result = refresh()
    assert result.returncode == 0, result.stderr
    shutil.rmtree(CURRENT)
    monkeypatch.setenv("BUILD_CHANGE", "unexpected")
    return checkout / "release.json"


def test_clean_reuse(cached):
    original = cached.read_bytes()
    result = refresh()
    assert result.returncode == 0, result.stderr
    assert cached.read_bytes() == original
    record = json.loads(original)
    assert record["commit"] in (CURRENT / "README").read_text()
    assert (CURRENT / record["wheel"]).is_file()


@pytest.mark.parametrize("change, diagnostic", [("advance", CONFLICT), ("dirty", UNCLEAN), ("switch", UNCLEAN)])
def test_change_during_build(checkout, monkeypatch, change, diagnostic):
    monkeypatch.setenv("BUILD_CHANGE", change)
    result = refresh()
    assert result.returncode != 0
    assert diagnostic in result.stderr
    assert not (checkout / "release.json").exists()
    assert not list(checkout.rglob("*.whl"))
    assert not CURRENT.exists()


@pytest.mark.skipif(sys.platform != "linux", reason="the timing gate is Linux-only")
@pytest.mark.parametrize("advance, diagnostic", [(True, CONFLICT), (False, UNCLEAN)])
def test_change_while_waiting_for_cached_wheel(cached, advance, diagnostic):
    lock = Path("timing.lock").resolve()
    with lock.open("w") as gate:
        fcntl.flock(gate, fcntl.LOCK_EX)
        with subprocess.Popen(REFRESH, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
            try:
                assert select.select([process.stdout], [], [], 10)[0]
                assert process.stdout.readline().strip() == f"waiting for {lock}"
                Path("input").write_text("changed")
                if advance:
                    git("commit", "-qam", "advance")
            finally:
                fcntl.flock(gate, fcntl.LOCK_UN)
            _, stderr = process.communicate(timeout=10)
    assert process.returncode != 0
    assert diagnostic in stderr
    assert not CURRENT.exists()
