"""Exercise publication retries with a bare Git origin and a local release API stub."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from runpy import run_path

import pytest
import yaml


def test_retry_after_tag_push(tmp_path: Path) -> None:
    def git(*args: str) -> str:
        return subprocess.check_output(["git", *args], cwd=tmp_path, text=True).strip()

    git("init", "--bare", "-q", "origin.git")
    git("init", "-q")
    git("config", "user.name", "tester")
    git("config", "user.email", "tester@example.test")
    git("remote", "add", "origin", str(tmp_path / "origin.git"))
    git("commit", "-q", "--allow-empty", "-m", "candidate")
    commit = git("rev-parse", "HEAD")
    ref = "refs/tags/v0.2.2"

    gh = tmp_path / "gh"
    gh.write_text("""#!/bin/bash
set -eu
case "$*" in
  "api repos/owner/repo/releases/1")
    jq -n --arg sha "$GITHUB_SHA" --argjson draft "$DRAFT" \
      '{draft:$draft, tag_name:"v0.2.2", target_commitish:$sha}' ;;
  "api --paginate repos/owner/repo/releases/1/assets")
    jq -n '[range(0;30) | {name:("asset-"+tostring),digest:"sha256:first"}]'
    jq -n '[{name:"last",digest:("sha256:"+env.LAST)}]' ;;
  "api -X PATCH repos/owner/repo/releases/1 -F draft=false --jq .html_url")
    echo patch >> calls
    exit "$PATCH_STATUS" ;;
  *) exit 42 ;;
esac
""")
    gh.chmod(0o755)
    script = Path(__file__).resolve().parents[1] / "publish-release.sh"

    listing = sorted([f"first  asset-{i}\n" for i in range(30)] + ["second  last\n"])

    def publish(draft: bool = True, patch_status: int = 0, last: str = "second") -> int:
        env = dict(
            os.environ,
            PATH=f"{tmp_path}:{os.environ['PATH']}",
            GITHUB_SHA=commit,
            GITHUB_REPOSITORY="owner/repo",
            VERSION="0.2.2",
            RELEASE_ID="1",
            DIGEST=hashlib.sha256("".join(listing).encode()).hexdigest(),
            LAST=last,
            DRAFT=str(draft).lower(),
            PATCH_STATUS=str(patch_status),
        )
        return subprocess.run(["bash", script], cwd=tmp_path, env=env, check=False).returncode

    assert publish(last="changed") != 0
    assert not git("ls-remote", "--refs", "origin", ref)
    assert publish(patch_status=22) == 22
    remote_tag = git("ls-remote", "--refs", "origin", ref)
    assert remote_tag and git("cat-file", "-t", ref) == "tag"
    assert publish() == 0
    assert git("ls-remote", "--refs", "origin", ref) == remote_tag

    assert publish(draft=False) != 0
    git("commit", "-q", "--allow-empty", "-m", "different commit")
    commit = git("rev-parse", "HEAD")
    assert publish() != 0
    assert (tmp_path / "calls").read_text().splitlines() == ["patch", "patch"]


def test_private_qualification_inputs(tmp_path: Path) -> None:
    root = Path(__file__).resolve().parents[2]
    script = root / "data/tools/qualification_inputs.py"
    private = Path("data/packets/held-2014-strategy2/2/parameters/parameters.json")
    retained = Path("data/packets/figiel-2025-chloride-activity-refit/1/packet.toml")
    archive = subprocess.check_output(["git", "archive", "HEAD"], cwd=root)
    subprocess.run(["tar", "-x", "-C", tmp_path], input=archive, check=True)
    assert (tmp_path / retained).is_file() and not (tmp_path / private).exists()
    assert (tmp_path / "tools/report.py").is_file()
    assert not (tmp_path / "tools/report").is_symlink()
    fixtures = tmp_path / "engine/tests/packets.py"
    assert run_path(str(fixtures))["PUBLIC_ARCHIVE"]
    cases = json.loads((tmp_path / "engine/tests/cases/competitor-cross-check/inputs/cases.json").read_bytes())
    assert set(cases["models"]) == {"C1", "C2", "C4", "C5"}
    assert len({q["id"] for q in cases["requests"]}) == 99
    check = [sys.executable, script, "check", tmp_path]
    subprocess.run(check, check=True)
    validate = [sys.executable, tmp_path / "data/tools/validate_packets.py"]
    subprocess.run(validate, check=True, stdout=subprocess.DEVNULL)
    # A renamed copy evades both export-ignore and packet manifest checks.
    copy = tmp_path / "unlisted.json"
    copy.write_bytes((root / private).read_bytes())
    refusal = subprocess.run(check, check=False, capture_output=True, text=True)
    assert refusal.returncode and "unlisted.json" in refusal.stderr
    copy.unlink()
    # A single copied source line is smaller than the private file and defeats whole-file checks.
    model = json.loads((root / "engine/tests/cases/competitor-cross-check/inputs/held-2014.json").read_bytes())
    copy = tmp_path / "engine/tests/parameters.py"
    copy.write_text(f'("component/chloride-anion/segment_diameter", active, {model["components"][2]["sigma"]})')
    refusal = subprocess.run(check, check=False, capture_output=True, text=True)
    assert refusal.returncode and copy.name in refusal.stderr
    copy.unlink()
    subprocess.run([sys.executable, script, "restore", tmp_path], check=True)
    assert (tmp_path / private).read_bytes() == (root / private).read_bytes()
    assert not run_path(str(fixtures))["PUBLIC_ARCHIVE"]
    subprocess.run(validate, check=True, stdout=subprocess.DEVNULL)
    refusal = subprocess.run(check, check=False, capture_output=True, text=True)
    assert refusal.returncode and "held-2014-strategy2" in refusal.stderr
    # Losing only the older version leaves the current component index unchanged.
    (tmp_path / "data/packets/held-2014-strategy2/1").rename(tmp_path / "missing-version")
    refusal = subprocess.run(validate, check=False, capture_output=True, text=True)
    assert refusal.returncode and "Missing locked packet held-2014-strategy2/1" in refusal.stdout


GITHUB = Path(__file__).resolve().parents[2] / ".github"


def workflow(name):
    return yaml.safe_load((GITHUB / "workflows" / (name + ".yml")).read_text())


def test_branch_protection_and_path_selection(tmp_path):
    jobs = workflow("ci")["jobs"]
    assert {jobs[key].get("name", key) for key in jobs["ci-gate"]["needs"]} == {
        "paths", "Build and test", "Equilibrium corpora", "Native lint and sanitizers"
    }
    selector = next(step["run"] for step in jobs["paths"]["steps"] if step.get("id") == "paths")
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    git = ["git", "-c", "user.name=runner", "-c", "user.email=test@example.org", "commit", "-qm"]
    subprocess.run([*git, "initial", "--allow-empty"], cwd=tmp_path, check=True)
    for path, expected in [
        ("README.md", set()), ("engine/rust/Cargo.lock", {"rust", "engine"}),
        ("engine/rust-toolchain.toml", {"rust", "engine"}),
        ("engine/tools/build_backend.py", {"rust", "engine"}),
        ("engine/src/epcsaft/eos.py", {"engine"}),
    ]:
        file = tmp_path / path
        file.parent.mkdir(parents=True, exist_ok=True)
        file.touch()
        subprocess.run(["git", "add", path], cwd=tmp_path, check=True)
        subprocess.run([*git, path], cwd=tmp_path, check=True)
        output = tmp_path / "output"
        output.write_text("")
        env = dict(os.environ, BASE="HEAD^", GITHUB_OUTPUT=str(output), RUNNER_TEMP=str(tmp_path))
        subprocess.run(["bash", "-eo", "pipefail", "-c", selector], cwd=tmp_path, env=env, check=True)
        selections = dict(line.split("=") for line in output.read_text().splitlines())
        assert {key for key, value in selections.items() if value == "true"} == expected
        assert selections["rust"] in {"true", "false"} and selections["engine"] in {"true", "false"}


@pytest.mark.parametrize("selected, result, passes", [("true", "skipped", False), ("true", "failure", False),
                                                      ("true", "success", True), ("false", "skipped", True), ("", "skipped", False), ("false", "cancelled", False)])
def test_ci_gate_requires_every_selected_job(selected, result, passes):
    script = workflow("ci")["jobs"]["ci-gate"]["steps"][0]["run"]
    for job in ("BUILD_RESULT", "RUST_RESULT", "CORPORA_RESULT"):
        env = dict(os.environ, PATHS_RESULT="success", ENGINE=selected, RUST=selected,
                   BUILD_RESULT="success", RUST_RESULT="success", CORPORA_RESULT="success")
        env[job] = result
        assert (subprocess.run(["bash", "-euc", script], env=env).returncode == 0) == passes


def test_corpora_comparator_transition(tmp_path):
    job = workflow("ci")["jobs"]["corpora"]
    frozen = "0c707ccb13c3b8fee9b5277e6d104c4872b834d1"
    assert job["env"]["FROZEN"] == frozen
    steps = job["steps"]
    legacy, = [s for s in steps if s.get("uses", "").endswith("/linux-engine")]
    assert legacy["uses"] == "./base/.github/actions/linux-engine" and legacy["if"] == "env.BASE == env.FROZEN"
    assert [s["with"]["side"] for s in steps if s.get("uses", "").endswith("/corpus")] == ["base", "head"]
    compare, = [s["run"] for s in steps if "check-equilibrium-corpora" in s.get("run", "")]
    for side in ("head", "base"):
        runner = tmp_path / side / "tools/check-equilibrium-corpora"
        runner.parent.mkdir(parents=True)
        runner.write_text('#!/bin/bash\nprintf "%s\\n" "$0" "$@"\n')
        runner.chmod(0o755)
    for base, side in [(frozen, "base"), ("a" * 40, "head"), ("b" * 40, None)]:
        env = dict(os.environ, BASE=base, FROZEN=frozen, HEAD_SHA="b" * 40, RUNNER_TEMP=str(tmp_path))
        result = subprocess.run(["bash", "-euc", compare], cwd=tmp_path, env=env, text=True, capture_output=True)
        if side is None:
            assert result.returncode and not result.stdout
        else:
            assert result.returncode == 0
            assert result.stdout.splitlines() == [f"{side}/tools/check-equilibrium-corpora", str(tmp_path / "base-python"),
                                                  str(tmp_path / "head-python"), "--out", str(tmp_path / "build/pr-corpora/comparison")]
    assert steps[-1]["if"] == "always()"


def test_release_matrix_and_rebuild_contract():
    jobs = workflow("python-distributions")["jobs"]
    wheels = jobs["wheels"]
    matrix = wheels["strategy"]["matrix"]
    assert set(matrix) == {"platform"}
    assert wheels["env"]["PYTHONS"].split() == ["3.12", "3.13", "3.14"]
    assert set(matrix["platform"]) == {"manylinux_2_28_x86_64", "manylinux_2_28_aarch64",
                                      "win_amd64", "macosx_arm64", "macosx_x86_64"}
    commands = "\n".join(step.get("run", "") for step in wheels["steps"])
    order = ["git get-tar-commit-id", "SOURCE_DATE_EPOCH", "EPCSAFT_LINUX_DISTRIBUTION=1", "uv build",
             "tools/wheel_staging.py", "tools/audit_wheel.py", "pip install --no-index", "tools/verify-installed-wheel.py"]
    assert [commands.index(x) for x in order] == sorted(commands.index(x) for x in order)
    for name in ("release", "publish-pypi"):
        build, = [j for j in workflow(name)["jobs"].values() if j.get("uses") == "./.github/workflows/python-distributions.yml"]
        assert {"commit", "version", "archive_sha256"} <= build["with"].keys()
    release = workflow("release")["jobs"]
    assert set(release["conda"]["strategy"]["matrix"]["platform"]) == {"linux-64", "win-64", "osx-arm64", "osx-64"}
    assert {"linux-release", "qualify"} <= set(release["stage"]["needs"])
    assert release["linux-release"]["needs"] == "candidate"
    assert release["linux-release"]["with"]["scope"] == "linux-release"
    assert set(release["qualify"]["needs"]) == {"candidate", "conda", "pypi-build"}
    assert release["qualify"]["with"]["scope"] == "conda"
    assert release["qualify"]["with"]["prebuilt"] is True
    for name, job in release.items():
        if name.startswith("publish-") or name == "deploy-docs":
            assert "!inputs.dry_run" in job["if"]


def test_corpus_archive_and_cache_identity(tmp_path):
    """Exercise the actual preparation steps without building a native wheel."""
    steps = yaml.safe_load((GITHUB / "actions/corpus/action.yml").read_text())["runs"]["steps"]
    select, install = [step["run"] for step in steps if "run" in step]
    repo = tmp_path / "checkout"
    (repo / "engine").mkdir(parents=True)
    (repo / "engine/rust-toolchain.toml").write_text('[toolchain]\nchannel = "1.96.1"\n')
    (repo / "tools").mkdir()
    (repo / "tools/setup.sh").write_text("""set -eu
test "$1" = --wheel
test "$EPCSAFT_LINUX_DISTRIBUTION" = 1
mkdir -p "$2" .venv/bin
printf wheel > "$2/epcsaft-test.whl"
cat >.venv/bin/python <<'PYTHON'
#!/bin/bash
if [[ $1 == -m ]]; then
  test "$2 $3" = "pip install"
else
  test "$EPCSAFT_SOURCE_ROOT" = "$PWD"
fi
PYTHON
chmod +x .venv/bin/python
""")
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "-c", "user.name=runner", "-c", "user.email=test@example.org", "commit", "-qm", "fixture"],
                   cwd=repo, check=True)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip()
    for name in ("rustup", "uv"):
        (tmp_path / name).symlink_to("/bin/true")
    output = tmp_path / "github-output"
    env = dict(os.environ, PATH=f"{tmp_path}:{os.environ['PATH']}", SIDE="base", FROZEN="false",
               ImageOS="ubuntu24", ImageVersion="test", RUNNER_ARCH="X64", REVISION=revision,
               RUNNER_TEMP=str(tmp_path), GITHUB_WORKSPACE=str(tmp_path), GITHUB_OUTPUT=str(output))
    subprocess.run(["bash", "-euc", select], cwd=repo, env=env, check=True)
    fields = dict(line.split("=", 1) for line in output.read_text().splitlines())
    root = Path(fields["root"])
    digest = hashlib.sha256((tmp_path / "base.tar").read_bytes()).hexdigest()
    assert root != repo
    assert json.loads((root / "source-identity.json").read_text()) == {"revision": revision, "sha256": digest}
    assert revision in fields["key"] and digest in fields["key"] and "cp313" in fields["key"]

    def prepare(hit, identity=fields["key"]):
        return subprocess.run(["bash", "-euo", "pipefail", "-c", install], cwd=root,
                              env=dict(env, HIT=hit, IDENTITY=identity), capture_output=True).returncode

    assert prepare("false") == prepare("true") == 0
    assert prepare("true", "different-revision") != 0
    (tmp_path / "base-wheel/epcsaft-test.whl").write_bytes(b"tampered")
    assert prepare("true") != 0


def test_release_cargo_caches():
    for workflow_name, job, prefix, paths in (
        ("python-distributions", "wheels", "cargo-wheels-v2-${{ matrix.platform }}-", ["epcsaft-cargo-target"]),
        ("conda-packages", "build", "cargo-conda-v2-${{ inputs.platform || 'win-64' }}-",
         ["epcsaft-cargo/target", "epcsaft-cargo/home/registry/cache"]),
    ):
        steps = workflow(workflow_name)["jobs"][job]["steps"]
        cache, = (step for step in steps if step.get("with", {}).get("key", "").startswith(prefix))
        assert cache["uses"] == "actions/cache@caa296126883cff596d87d8935842f9db880ef25"
        assert cache["with"]["path"].splitlines() == ["${{ runner.temp }}/" + path for path in paths]
        assert "restore-keys" not in cache["with"]
        inputs = (
            "'engine/rust-toolchain.toml', 'engine/rust/Cargo.lock', 'engine/VERSION.txt', 'engine/asl.def', "
            "'engine/rust/Cargo.toml', 'engine/rust/crates/**/*.rs', 'engine/rust/crates/**/Cargo.toml', "
            "'engine/rust/crates/**/*.h', 'engine/rust/crates/**/*.map', 'engine/rust/crates/**/*.def'"
        )
        if job == "build":
            assert cache["if"] == "inputs.platform != 'linux-64'"
            inputs += ", 'packaging/conda-forge/variants*.yaml'"
        assert cache["with"]["key"] == prefix + "${{ hashFiles(" + inputs + ") }}"


# All three Intel wheel builds must overlap even when one ABI fails.
PARALLEL_BARRIER = """
if [[ $PLATFORM == macosx_x86_64 ]]; then
    touch "started-$version"
    for i in {1..100}; do
        if [[ -f started-3.12 && -f started-3.13 && -f started-3.14 ]]; then break; fi
        sleep 0.05
    done
    test -f started-3.12 && test -f started-3.13 && test -f started-3.14 || exit 99
fi
"""


def test_intel_conda_recipes(tmp_path):
    steps = workflow("conda-packages")["jobs"]["build"]["steps"]
    script, = (step["run"] for step in steps if step.get("name") == "Render build recipe")
    recipes = tmp_path / "packaging/conda-forge"
    recipes.mkdir(parents=True)
    root = Path(__file__).resolve().parents[2]
    (tmp_path / "engine").mkdir()
    (tmp_path / "engine/VERSION.txt").write_text("1.0")
    (tmp_path / "SHA256SUMS").write_text("a" * 64 + "  epcsaft-1.0.tar.gz")
    env = dict(os.environ, RUNNER_TEMP=str(tmp_path), RUNNER_OS="macOS", PLATFORM="osx-64",
               MODE="release", PYTHON=sys.executable, ROOT=str(root))
    stubs = """
gh() { :; }
uv() { shift 5; "$PYTHON" "$ROOT/$@"; }
"""
    subprocess.run(["bash", "-c", stubs + script], cwd=tmp_path, env=env, check=True)
    recipe = yaml.safe_load((recipes / "build-recipe.yaml").read_text())
    build_env = recipe["build"]["script"]["env"]
    assert build_env["CARGO_HOME"] == (tmp_path / "epcsaft-cargo/home").as_posix()
    assert build_env["CARGO_TARGET_DIR"] == (tmp_path / "epcsaft-cargo/target").as_posix()
    assert not (recipes / "build-recipe-3.14.yaml").exists()


@pytest.mark.parametrize("shard,fail", [
    ("all", ""), ("py312", ""), ("py312", "3.12"),
    ("py313-314", ""), ("py313-314", "3.13"), ("py313-314", "3.14"),
])
def test_macos_conda_build(tmp_path, shard, fail):
    job = workflow("conda-packages")["jobs"]["build"]
    assert job["strategy"]["fail-fast"] is False
    assert job["strategy"]["matrix"]["shard"] == (
        """${{ fromJSON(inputs.platform == 'osx-64' && '["py312","py313-314"]' || '["all"]') }}"""
    )
    step, = (s for s in job["steps"] if s.get("name") == "Build and test macOS packages")
    assert step["env"]["SHARD"] == "${{ matrix.shard }}"
    (tmp_path / "stub").write_text("""#!/bin/bash -e
while (( $# )); do
    case "$1" in
        --recipe) recipe=$2 ;;
        --output-dir) out=$2 ;;
        --variant) variant=$2 ;;
        --target-platform) platform=$2 ;;
    esac
    shift
done
version=${variant:7:4}
echo "${variant:-all} $recipe $out $platform"
mkdir -p "$RUNNER_TEMP/epcsaft-cargo/target/wheels"
if [[ $version == 3.14 ]]; then test -f "$out/$platform/3.13.conda"; fi
if [[ -n $FAIL && $version == "$FAIL" ]]; then exit 42; fi
mkdir -p "$out/$platform"
touch "$out/$platform/${version:-all}.conda"
""")
    platform = "osx-arm64" if shard == "all" else "osx-64"
    env = dict(os.environ, RUNNER_TEMP=str(tmp_path), PLATFORM=platform, FAIL=fail, SHARD=shard)
    script = "curl() { cp stub rattler-build; }\n" + step["run"]
    result = subprocess.run(["bash", "-c", script], cwd=tmp_path, env=env)
    assert result.returncode == (42 if fail else 0)
    variants = {"all": ["all"], "py312": ["python=3.12.* *_cpython"],
                "py313-314": ["python=3.13.* *_cp313", "python=3.14.* *_cp314"]}[shard]
    if fail == "3.13":
        variants = variants[:1]
    assert (tmp_path / "build.log").read_text().splitlines() == [
        f"{variant} packaging/conda-forge/build-recipe.yaml out {platform}" for variant in variants
    ]
    assert not (tmp_path / "epcsaft-cargo/target/wheels").exists()


def test_intel_conda_assembly(tmp_path):
    jobs = workflow("conda-packages")["jobs"]
    steps = jobs["build"]["steps"]
    shard, = (s for s in steps if s.get("with", {}).get("name") == "conda-shard-osx-64-${{ matrix.shard }}")
    assert shard["with"]["path"].splitlines() == ["out/osx-64/*.conda", "build.log"]
    assert "always() && matrix.shard != 'all'" in shard["if"]
    for step in steps[steps.index(shard) + 1:]:
        assert "matrix.shard == 'all'" in step["if"]
    job = jobs["assemble"]
    assert job["needs"] == "build" and job["runs-on"] == "ubuntu-24.04"
    assert job["if"] == "inputs.platform == 'osx-64'"
    paths = {s["with"]["name"]: s["with"]["path"] for s in job["steps"] if "path" in s.get("with", {})}
    for name, versions in [("py312", ["3.12"]), ("py313-314", ["3.13", "3.14"])]:
        folder = tmp_path / paths[f"conda-shard-osx-64-{name}"]
        (folder / "out/osx-64").mkdir(parents=True)
        (folder / "build.log").write_text(name + "\n")
        for version in versions:
            (folder / f"out/osx-64/{version}.conda").touch()
    script, = (s["run"] for s in job["steps"] if "package_evidence.py" in s.get("run", ""))
    stubs = 'curl() { touch rattler-build; }\nuv() { echo "$@"; }\n'
    result = subprocess.run(["bash", "-c", stubs + script], cwd=tmp_path, check=True, capture_output=True, text=True)
    assert result.stdout.endswith("out/osx-64 packaging/conda-forge/build-recipe.yaml --python 3.12 3.13 3.14\n")
    assert (tmp_path / "build.log").read_text() == "py312\npy313-314\n"
    assert {p.stem for p in (tmp_path / "out/osx-64").glob("*.conda")} == {"3.12", "3.13", "3.14"}
    assert paths["conda-packages-osx-64"].splitlines() == [
        "out/osx-64/*.conda", "out/osx-64/SHA256SUMS", "out/osx-64/packages.json"]
    assert paths["conda-evidence-osx-64"].splitlines() == ["build.log", "out/osx-64/SHA256SUMS"]
    assert job["steps"][-1]["if"] == "inputs.upload_to_anaconda"


@pytest.mark.parametrize("platform,fail", [
    ("macosx_arm64", ""), ("macosx_arm64", "3.13"), ("manylinux_2_28_x86_64", ""),
    ("macosx_x86_64", ""), ("macosx_x86_64", "3.12"),
    ("macosx_x86_64", "3.13"), ("macosx_x86_64", "3.14"),
])
def test_wheel_loop(tmp_path, platform, fail):
    runner = "macOS" if platform.startswith("macosx") else "Linux"
    wheels = workflow("python-distributions")["jobs"]["wheels"]
    script, = (step["run"] for step in wheels["steps"] if "uv build" in step.get("run", ""))
    (tmp_path / "source/engine").mkdir(parents=True)
    (tmp_path / "rustc").symlink_to("/bin/true")
    cargo = tmp_path / "cargo"
    cargo.write_text("""#!/bin/bash -e
if [[ $1 == -V ]]; then exit 0; fi
test "$PWD" = "$RUNNER_TEMP/source/engine"
test "$MACOSX_DEPLOYMENT_TARGET" = 10.12
mkdir -p "$CARGO_TARGET_DIR"
case "$*" in
  "build --manifest-path rust/Cargo.toml -p epcsaft-asl --locked --release")
    test -z "${CARGO_ENCODED_RUSTFLAGS-}"
    mkdir "$CARGO_TARGET_DIR/warm-asl"
    ;;
  "rustc --manifest-path rust/Cargo.toml -p epcsaft-py --lib --features extension-module --crate-type rlib --locked --release "\
"--config profile.release.package.epcsaft-py.opt-level=0 --config profile.release.package.epcsaft-py.codegen-units=16")
    test "$PYO3_PYTHON" = "$RUNNER_TEMP/python3.13"
    test "${CARGO_ENCODED_RUSTFLAGS-}" = $'-C\\x1flink-arg=-undefined\\x1f-C\\x1flink-arg=dynamic_lookup'
    test -d "$CARGO_TARGET_DIR/warm-asl"
    mkdir "$CARGO_TARGET_DIR/warm-pyo3"
    ;;
  *)
    echo "unexpected cargo args: $*" >&2
    exit 98
    ;;
esac
""")
    cargo.chmod(0o755)
    uv = tmp_path / "uv"
    uv.write_text("""#!/bin/bash -e
case "$1" in
  python)
    test "$*" = "python find 3.13"
    echo "$RUNNER_TEMP/python3.13" ;;
  build)
    version=$3
    echo "building $3 $MACOSX_DEPLOYMENT_TARGET $CARGO_TARGET_DIR"
    mkdir -p "$CARGO_TARGET_DIR/wheels"
    if [[ $PLATFORM != macosx_x86_64 && $3 == 3.12 ]]; then
        mkdir "$CARGO_TARGET_DIR/warm-asl" "$CARGO_TARGET_DIR/warm-pyo3"
    fi
    test -d "$CARGO_TARGET_DIR/warm-asl"
    test -d "$CARGO_TARGET_DIR/warm-pyo3"
""" + PARALLEL_BARRIER + """
    if [[ $3 == "$FAIL" ]]; then exit 42; fi
    abi=cp${3/./}
    touch "$6/epcsaft-1-$abi-$abi-test.whl" ;;
  venv)
    mkdir -p "$5/bin"
    echo '#!/bin/bash' > "$5/bin/python"
    echo 'echo "$0 $*"' >> "$5/bin/python"
    chmod +x "$5/bin/python" ;;
  *) exit 1 ;;
esac
""")
    uv.chmod(0o755)
    target = tmp_path / "epcsaft-cargo-target"
    env = dict(os.environ, **wheels["env"], RUNNER_OS=runner, FAIL=fail, PATH=f"{tmp_path}:{os.environ['PATH']}",
               PLATFORM=platform, CARGO_TARGET_DIR=str(target), RUNNER_TEMP=str(tmp_path), MACOSX_DEPLOYMENT_TARGET="")
    if runner == "Linux":
        (tmp_path / "tools").symlink_to(Path(__file__).resolve().parents[1])
        env["ARCHIVE"] = "candidate.tar.gz"
        (tmp_path / env["ARCHIVE"]).touch()
        docker = tmp_path / "docker"
        docker.write_text('#!/bin/bash\necho "${@: -2}"\n')
        docker.chmod(0o755)
    result = subprocess.run(["bash", "-eo", "pipefail", "-c", script], env=env, cwd=tmp_path)
    assert result.returncode == (42 if fail else 0)
    assert not (target / "wheels").exists()
    assert not list(tmp_path.glob("epcsaft-cargo-target-*"))
    intel = platform == "macosx_x86_64"
    deployment = {"macosx_arm64": "11.0", "macosx_x86_64": "10.12"}.get(platform, "")
    for version in wheels["env"]["PYTHONS"].split():
        root = tmp_path / "wheels" / version
        if fail and not intel and version == "3.14":
            assert not root.exists()
            continue
        log = (root / "evidence/build.log").read_text()
        expected = f"{target}-{version}" if intel and version != "3.13" else str(target)
        assert log.splitlines()[0] == f"building {version} {deployment} {expected}"
        if version == fail:
            continue
        abi = "cp" + version.replace(".", "")
        wheel = root / "upload/dist" / f"epcsaft-1-{abi}-{abi}-test.whl"
        if runner == "Linux":
            assert not (tmp_path / "wheel-evidence").exists()
            for runtime in ("baseline", "trixie"):
                assert (root / "evidence" / f"{runtime}.log").read_text().strip() == f"{runtime} {abi}"
        assert list((root / "upload/dist").iterdir()) == [wheel]
        assert f"wheels/{version}/verify/bin/python tools/verify-installed-wheel.py --wheel {wheel.relative_to(tmp_path)}" in log


def test_standalone_qualification(tmp_path):
    config = workflow("qualification")
    triggers = config[True]  # PyYAML reads 'on' as a boolean.
    assert triggers["push"]["tags"] and "workflow_dispatch" in triggers
    assert not {"scope", "prebuilt"} & triggers["workflow_dispatch"]["inputs"].keys()
    inputs = triggers["workflow_call"]["inputs"]
    assert inputs["scope"]["default"] == "all" and inputs["prebuilt"]["default"] is False
    assert "inputs.scope || 'all'" in config["concurrency"]["group"]
    jobs = config["jobs"]
    assert jobs["linux-release"]["if"].startswith("inputs.scope != 'conda' && (")
    job = jobs["qualification"]
    assert job["if"] == (
        "inputs.scope != 'linux-release' && !(inputs.prebuilt && inputs.platform == 'osx-arm64' "
        "&& (!inputs.python || inputs.python == 'all'))"
    )
    platforms = job["strategy"]["matrix"]["platform"]
    assert """inputs.prebuilt && (!inputs.python || inputs.python == 'all') && '["linux-64","win-64","osx-64"]'""" in platforms
    assert """|| '["linux-64","win-64","osx-arm64","osx-64"]'""" in platforms
    assert job["env"]["PREBUILT"] == "${{ inputs.prebuilt || false }}"
    script, = (s["run"] for s in job["steps"] if s.get("name") == "Prepare qualification recipe")
    script = script.replace("${{ matrix.platform }}", "linux-64").replace("${{ needs.source.outputs.digest }}", "digest")
    result = subprocess.run(["bash", "-ec", 'uv() { echo "$@"; }\n' + script],
                            env=dict(os.environ, PREBUILT="false", GITHUB_ENV=str(tmp_path / "env")),
                            capture_output=True, text=True, check=True)
    assert "qualification/recipe.py" in result.stdout and "--conda-dir" not in result.stdout


@pytest.mark.parametrize("fail", ["", "test", "build", "evidence"])
def test_prebuilt_arm_qualification(tmp_path, fail):
    job = workflow("qualification")["jobs"]["qualification-osx-arm64"]
    assert job["needs"] == "source" and job["runs-on"] == "macos-15"
    assert job["if"] == (
        "inputs.scope != 'linux-release' && inputs.prebuilt && (!inputs.platform || inputs.platform == 'all' "
        "|| inputs.platform == 'osx-arm64') && (!inputs.python || inputs.python == 'all')"
    )
    artifacts = {s["with"]["name"]: s for s in job["steps"] if "name" in s.get("with", {})}
    assert artifacts["conda-packages-osx-arm64"]["with"]["path"] == "packages"
    script, = (s["run"] for s in job["steps"] if "qualification/recipe.py" in s.get("run", ""))
    stubs = """
git() { echo revision; }
curl() { cp stub rattler-build; }
uv() {
    case "$*" in
        *qualification/recipe.py*)
            [[ ! -e out && "$*" == *"--conda-dir packages --wheel-dir wheels/$py/dist --platform osx-arm64 --python $py" ]] || return 2
            mkdir -p out/osx-arm64
            touch "out/osx-arm64/$py.conda"
            ;;
        *package_evidence.py*)
            [[ "$*" == *"out/osx-arm64 packaging/conda-forge/build-recipe.yaml --python $py" ]] || return 2
            echo "$py" > out/osx-arm64/SHA256SUMS
            if [[ $FAIL == evidence && $py == 3.13 ]]; then return 1; fi
            ;;
    esac
}
"""
    (tmp_path / "stub").write_text("""#!/bin/bash -e
echo "$*" >> "$EPCSAFT_QUALIFICATION_EVIDENCE/calls"
if [[ $1 == "$FAIL" && $EPCSAFT_QUALIFICATION_EVIDENCE == */3.13/evidence ]]; then exit 42; fi
""")
    result = subprocess.run(["bash", "-c", stubs + script], cwd=tmp_path,
                            env=dict(os.environ, FAIL=fail, DIGEST="digest"))
    assert result.returncode == (1 if fail else 0)
    for py, abi in [("3.12", "cpython"), ("3.13", "cp313"), ("3.14", "cp314")]:
        assert artifacts[f"dist-wheel-{py}-macosx_arm64"]["with"]["path"] == f"wheels/{py}"
        upload = artifacts[f"qualification-osx-arm64-py{py}"]
        assert "always()" in upload["if"]
        assert upload["with"]["path"].splitlines() == [
            f"results/{py}/evidence", f"results/{py}/out/osx-arm64/*.conda",
            f"results/{py}/out/osx-arm64/SHA256SUMS", f"results/{py}/out/osx-arm64/packages.json",
        ]
        folder = tmp_path / "results" / py
        calls = (folder / "evidence/calls").read_text().splitlines()
        assert calls[0] == f"test --package-file out/osx-arm64/{py}.conda -c conda-forge"
        if fail == "test" and py == "3.13":
            assert len(calls) == 1
        else:
            assert f"--variant python={py}.* *_{abi} " in calls[1]
        assert (folder / "out/osx-arm64/SHA256SUMS").read_text().strip() == py
