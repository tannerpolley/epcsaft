"""Build tooling (#592): the Clang 18 pre-check, the quiet step wrapper and the local ccache settings."""
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]

# PR #578: a lambda capturing a structured binding in C++17, which GCC accepts silently.
CAPTURE = """inline double span() {
    const double domain[2] = {1.0, 2.0};
    const auto [lower, upper] = domain;
    auto width = [&]() { return upper - lower; };
    return width();
}
"""
FIXED = CAPTURE.replace("const auto [lower, upper] = domain;", "const double lower = domain[0], upper = domain[1];")


def checkout(root, *tools):
    (root / "tools").mkdir(parents=True)
    for name in tools:
        shutil.copy2(TOOLS / name, root / "tools" / name)
    return root


def run(args, **env):
    clean = {k: v for k, v in os.environ.items()
             if not k.startswith(("CCACHE_", "EPCSAFT_", "AGENT_NINJA_")) and k != "CI"}
    return subprocess.run([str(a) for a in args], env={**clean, **env}, capture_output=True, text=True, timeout=120, check=False)


@pytest.fixture
def native(tmp_path):
    """A checkout with two units: a.cpp includes value.hpp, b.cpp does not and does not compile."""
    if not shutil.which("clang++-18"):
        pytest.skip("clang++-18 is not installed")
    root = checkout(tmp_path / "repo", "check-clang-syntax.py", "locked-ninja", "build-jobs")
    source, build = root / "engine/native", root / "build"
    source.mkdir(parents=True)
    build.mkdir()
    (source / "value.hpp").write_text(CAPTURE)
    (source / "a.cpp").write_text('#include "value.hpp"\ndouble a() { return span(); }\n')
    (source / "b.cpp").write_text("this is not C++\n")
    (build / "build.ninja").write_text("")
    (build / "compile_commands.json").write_text(json.dumps([
        {"directory": str(build), "file": f"../engine/native/{name}.cpp", "output": f"{name}.o",
         "command": f"ccache g++ -I../engine/native -std=c++17 -Wall -MD -MQ {name}.o -MF {name}.o.d "
                    f"-o {name}.o -c ../engine/native/{name}.cpp"}
        for name in "ab"]))

    def check(*changed, **env):
        return run(["python3", root / "tools/check-clang-syntax.py", build, *changed], **env)

    return root, build, check


@pytest.mark.parametrize("changed", ["engine/native/a.cpp", "engine/native/value.hpp"])
def test_clang_rejects_what_gcc_accepts(native, changed):
    root, _, check = native
    gcc = run(["g++", "-std=c++17", "-Wall", "-fsyntax-only", root / "engine/native/a.cpp"])
    assert gcc.returncode == 0, gcc.stderr
    result = check(changed, "README.md")
    assert result.returncode == 1
    assert "captured structured bindings" in result.stderr
    assert "1 of 1 unit(s) failed" in result.stderr


def test_clang_passing_and_skipped_runs_print_one_line(native):
    root, _, check = native
    assert check("engine/native/a.cpp", EPCSAFT_SKIP_CLANG_SYNTAX="1").stdout.startswith("clang-18 syntax: skipped")
    (root / "engine/native/value.hpp").write_text(FIXED)
    result = check("engine/native/value.hpp")
    assert (result.returncode, result.stdout, result.stderr) == (0, "clang-18 syntax: 1 unit(s) ok\n", "")


def test_clang_extension_fails_only_on_changed_lines(native):
    """With --base, a use already in the tree passes; touching its declaration or adding one fails."""
    root, _, check = native
    git = ["git", "-C", root, "-c", "user.name=t", "-c", "user.email=t@t"]
    for args in (["init", "-q"], ["add", "engine"], ["commit", "-qm", "base"]):
        assert run([*git, *args]).returncode == 0
    header = root / "engine/native/value.hpp"
    header.write_text(CAPTURE + "// unrelated edit\n")
    result = check("--base", "HEAD", "engine/native/value.hpp")
    assert (result.returncode, result.stdout) == (0, "clang-18 syntax: 1 unit(s) ok\n"), result.stderr
    # Only the declaration changes, as in PR #578: the warning's note points at it.
    header.write_text(CAPTURE.replace("[lower, upper] = domain;", "[lower, upper] = domain;  // edited"))
    assert check("--base", "HEAD", "engine/native/value.hpp").returncode == 1
    # An untracked file has every line changed.
    header.write_text(FIXED)
    (root / "engine/native/new.hpp").write_text(CAPTURE.replace("span", "other"))
    (root / "engine/native/a.cpp").write_text('#include "new.hpp"\ndouble a() { return other(); }\n')
    assert check("--base", "HEAD", "engine/native/new.hpp").returncode == 1


def test_clang_uses_merge_base_when_base_branch_advances(native):
    """Advancing main on a pre-existing extension line must not cause false failures on a PR branch."""
    root, _, check = native
    header = root / "engine/native/value.hpp"
    source = root / "engine/native/a.cpp"
    git_env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}
    assert run(["git", "-C", root, "init", "-q", "-b", "main"]).returncode == 0
    assert run(["git", "-C", root, "add", "engine"]).returncode == 0
    assert run(["git", "-C", root, "commit", "-q", "-m", "base"], **git_env).returncode == 0
    # Fork PR branch and touch only an unrelated function in a.cpp.
    assert run(["git", "-C", root, "checkout", "-q", "-b", "pr"]).returncode == 0
    source.write_text('#include "value.hpp"\ndouble a() { return span(); }\ndouble b() { return 2.0; }\n')
    assert run(["git", "-C", root, "commit", "-qam", "pr edit"], **git_env).returncode == 0
    # Advance main by touching the pre-existing structured-binding line in value.hpp.
    assert run(["git", "-C", root, "checkout", "-q", "main"]).returncode == 0
    header.write_text(CAPTURE.replace("[lower, upper] = domain;", "[lower, upper] = domain;  // main comment"))
    assert run(["git", "-C", root, "commit", "-qam", "main advances"], **git_env).returncode == 0
    main_sha = run(["git", "-C", root, "rev-parse", "main"]).stdout.strip()
    assert run(["git", "-C", root, "checkout", "-q", "pr"]).returncode == 0
    # Checking PR against advanced main resolves merge-base(main, HEAD), so main's edit does not fail PR.
    ok = check("--base", main_sha, "engine/native/a.cpp")
    assert ok.returncode == 0, ok.stdout + ok.stderr
    # Missing --base value exits cleanly with an error instead of IndexError.
    bad_cli = check("--base")
    assert bad_cli.returncode != 0 and "IndexError" not in bad_cli.stderr


def test_clang_resolves_headers_from_the_ninja_log(native):
    """An angle include is invisible to the quoted-include scan, so only the dependency log finds a.cpp."""
    root, build, check = native
    (root / "engine/native/a.cpp").write_text("#include <value.hpp>\ndouble a() { return span(); }\n")
    (build / "build.ninja").write_text(
        "rule cxx\n  command = g++ -std=c++17 -I../engine/native -MD -MF $out.d -c $in -o $out\n"
        "  depfile = $out.d\n  deps = gcc\nbuild a.o: cxx ../engine/native/a.cpp\n")
    built = run([shutil.which("ninja"), "-C", build], AGENT_NINJA_HOST_LOCKED="1")  # a fixture build takes no host lock
    assert built.returncode == 0, built.stdout + built.stderr
    result = check("engine/native/value.hpp")
    assert result.returncode == 1 and "1 of 1 unit(s) failed" in result.stderr, result.stdout + result.stderr


def test_quiet_step_output():
    quiet = TOOLS / "quiet"
    noisy = ["bash", "-c", "echo one; echo two >&2; echo '12 passed'; exit ${1:-0}", "step"]
    passed = run([quiet, "pytest", *noisy])
    assert (passed.returncode, passed.stdout, passed.stderr) == (0, "", "pytest: 12 passed\n")
    silent = run([quiet, "", *noisy])
    assert (silent.returncode, silent.stdout, silent.stderr) == (0, "", "")
    failed = run([quiet, "pytest", *noisy, "7"])
    assert (failed.returncode, failed.stdout, failed.stderr) == (7, "", "one\ntwo\n12 passed\n")
    verbose = run([quiet, "pytest", *noisy], EPCSAFT_VERBOSE="1")
    assert (verbose.stdout, verbose.stderr) == ("one\n12 passed\n", "two\n")
    # A step ended by a timeout still shows what it had printed.
    ended = run(["timeout", "1", quiet, "hang", "bash", "-c", "echo started; sleep 5"])
    assert ended.returncode == 124 and "started" in ended.stderr


@pytest.mark.parametrize("before, ci, after", [
    ("5G", "", "25.0 GiB"), ("26G", "", "25.0 GiB"), ("30G", "", "30.0 GB"), ("0", "", "0"), ("5G", "true", "5.0 GB"),
])
def test_setup_ccache_settings(tmp_path, before, ci, after):
    if not shutil.which("ccache"):
        pytest.skip("ccache is not installed")
    root = checkout(tmp_path / "repo", "setup.sh", "quiet")
    for name in ("bin/uv", ".venv/bin/python", "data/tools/restore_feos.sh", "tools/build-engine.sh"):
        stub = root / name
        stub.parent.mkdir(parents=True, exist_ok=True)
        stub.write_text("#!/usr/bin/env bash\n")
        stub.chmod(0o755)
    config = tmp_path / "ccache.conf"
    config.write_text(f"max_size = {before}\n")
    env = {"CCACHE_CONFIGPATH": str(config), "PATH": f"{root}/bin:{os.environ['PATH']}", "CI": ci}
    result = run(["bash", root / "tools/setup.sh"], **env)
    assert result.returncode == 0, result.stderr
    read = {key: run(["ccache", "--get-config", key], CCACHE_CONFIGPATH=str(config)).stdout.strip()
            for key in ("max_size", "hash_dir", "compiler_check")}
    assert read["max_size"] == after
    if not ci:
        assert (read["hash_dir"], read["compiler_check"]) == ("false", "content")
