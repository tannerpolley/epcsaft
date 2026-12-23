"""Offline rehearsal of the actual artifact layout and both publication gates."""

import hashlib
import json
import os
import shutil
import subprocess
from importlib import import_module
from pathlib import Path

import pytest
import yaml
from test_build_source_set import tarball
from test_wheel_inventory import COMMIT, ROOT, VERSION, candidate  # noqa: F401

release = import_module("release_assembly")
PLATFORMS = ("manylinux_2_28_x86_64", "manylinux_2_28_aarch64", "win_amd64", "macosx_arm64", "macosx_x86_64")
CONDA = ("linux-64", "win-64", "osx-arm64", "osx-64")
PYTHONS = ("3.12", "3.13", "3.14")
ARCHIVE = f"epcsaft-{VERSION}.tar.gz"


def jobs(workflow):
    return yaml.safe_load((ROOT / f".github/workflows/{workflow}.yml").read_text())["jobs"]


def conda_images(platform, python):
    abi = python.replace(".", "")
    if platform == "win-64":
        core, asl = f"_core.cp{abi}-win_amd64.pyd", "epcsaft_asl.dll"
    elif platform == "linux-64":
        core, asl = f"_core.cpython-{abi}-x86_64-linux-gnu.so", "libepcsaft_asl.so"
    else:
        core, asl = f"_core.cpython-{abi}-darwin.so", "libepcsaft_asl.dylib"
    return {f"epcsaft/{name}": hashlib.sha256(f"{platform}/{python}/{name}".encode()).hexdigest()
            for name in (asl, core)}


def conda_inputs(inputs, digest):
    for platform in CONDA:
        folder = inputs / f"conda-packages-{platform}"
        folder.mkdir(parents=True)
        rows = []
        for python in PYTHONS:
            package = folder / f"epcsaft-{VERSION}-py{python.replace('.', '')}habc_0.conda"
            package.write_text(platform + python)
            rows.append({"filename": package.name, "sha256": release.sha(package), "revision": COMMIT,
                         "archive_sha256": digest, "platform": platform, "python": python, "version": VERSION,
                         "images": conda_images(platform, python)})
        (folder / "packages.json").write_text(json.dumps(rows))
        (folder / "SHA256SUMS").write_text("".join(f"{r['sha256']}  {r['filename']}\n" for r in rows))


def test_assembly_and_standalone_replay(tmp_path, candidate, monkeypatch):  # noqa: F811
    monkeypatch.chdir(tmp_path)
    inputs = Path("inputs")
    archive = tmp_path / ARCHIVE
    digest = release.sha(archive)
    (inputs / "candidate-source").mkdir(parents=True)
    shutil.copyfile(archive, inputs / "candidate-source" / ARCHIVE)
    (inputs / "dist-sdist").mkdir()
    sdist = inputs / "dist-sdist" / ARCHIVE
    tarball(sdist, {f"epcsaft-{VERSION}/PKG-INFO": b"sdist"})
    cache = tmp_path / "cache"
    for platform in reversed(PLATFORMS):
        for python in PYTHONS:
            folder = inputs / f"dist-wheel-{python}-{platform}"
            (folder / "dist").mkdir(parents=True)
            wheel = candidate(platform.replace("macosx_", "macosx_11_0_"), "cp" + python.replace(".", ""))
            wheel.rename(folder / "dist" / wheel.name)
            shutil.copytree(cache, folder / "wheel-sources")

    with pytest.raises(ValueError, match="candidate archive commit"):
        release.assemble(inputs, VERSION, "a" * 40, digest, "")
    with pytest.raises(ValueError, match="candidate archive SHA-256"):
        release.assemble(inputs, VERSION, COMMIT, "0" * 64, "")
    cell = inputs / "dist-wheel-3.12-win_amd64"
    cell.rename("missing")
    with pytest.raises(ValueError, match="missing .*win_amd64"):
        release.collect(inputs, VERSION, Path("missing-cache"))
    Path("missing").rename(cell)
    wheel, = (cell / "dist").iterdir()
    duplicate = wheel.with_name("copy.whl")
    shutil.copyfile(wheel, duplicate)
    with pytest.raises(ValueError, match="expected one wheel"):
        release.collect(inputs, VERSION, Path("duplicate-cache"))
    duplicate.unlink()
    other, = (inputs / "dist-wheel-3.14-win_amd64/dist").iterdir()
    wheel.rename("saved")
    shutil.copyfile(other, cell / "dist" / other.name)
    with pytest.raises(ValueError, match="does not match"):
        release.collect(inputs, VERSION, Path("wrong-cache"))
    (cell / "dist" / other.name).unlink()
    Path("saved").rename(wheel)
    shared = cell / "wheel-sources/example-1.0.0.crate"
    shared.write_bytes(b"changed")
    with pytest.raises(ValueError, match="conflicting source"):
        release.collect(inputs, VERSION, Path("conflict-cache"))
    shutil.copyfile(cache / shared.name, shared)

    release.assemble(inputs, VERSION, COMMIT, digest, "")
    dist = Path("dist")
    assert len(list(dist.iterdir())) == 16 and (dist / ARCHIVE).read_bytes() == sdist.read_bytes()
    (inputs / "python-dist").symlink_to(dist.resolve())
    (inputs / "release-source-set").symlink_to(Path("bundle").resolve())
    conda_inputs(inputs, digest)
    witness = inputs / "linux-release-wheel/release.json"
    witness.parent.mkdir()
    tag = f"v{VERSION}"
    witness.write_text(json.dumps({"commit": COMMIT, "tag": tag, "toolchain": {"compiler": "host"}}))
    with pytest.raises(ValueError, match="qualification"):
        release.stage(inputs, VERSION, COMMIT, digest, "dry-run-other")
    sums = Path("bundle/SHA256SUMS")
    complete = sums.read_bytes()
    sums.write_bytes(complete.splitlines(keepends=True)[0])
    with pytest.raises(ValueError, match="outer SHA256SUMS"):
        release.stage(inputs, VERSION, COMMIT, digest, tag)
    sums.write_bytes(complete)
    release.stage(inputs, VERSION, COMMIT, digest, tag)
    assets = Path("assets")
    rows = json.loads((assets / "wheels.json").read_text())
    record = json.loads((assets / "release.json").read_text())
    assert len(rows) == len(record["wheels"]) == 15 and len(record["conda"]) == 12
    for package in record["conda"]:
        assert package["images"] == conda_images(package["platform"], package["python"])
    legacy = rows[f"{VERSION}/cp313/manylinux_2_28_x86_64"]
    assert record["wheel"] == legacy["wheel"] and record["sha256"] == legacy["sha256"]
    assert record["sdist_sha256"] != record["archive_sha256"] == digest
    assert len(list(assets.iterdir())) == 35
    for path in assets.glob("*.whl"):
        sha = hashlib.sha256(path.read_bytes()).hexdigest()
        assert (assets / (path.name + ".sha256")).read_text() == f"{sha}  {path.name}\n"

    shutil.copyfile(assets / "release.json", "bundle/release.json")
    dist.rename("tested")
    Path("source-cache").rename("first-cache")
    release.assemble(inputs, VERSION, COMMIT, digest, tag)
    assert {p.name: release.sha(p) for p in dist.iterdir()} == {p.name: release.sha(p) for p in Path("tested").iterdir()}
    sdist.write_bytes(b"other build")
    Path("source-cache").rename("second-cache")
    with pytest.raises(ValueError, match="differs from reviewed release"):
        release.assemble(inputs, VERSION, COMMIT, digest, tag)


@pytest.mark.parametrize("fault", ["absent", "digest", "missing-asl", "legacy"])
def test_reject_invalid_conda_images(tmp_path, fault):
    digest = "a" * 64
    conda_inputs(tmp_path, digest)
    manifest = tmp_path / "conda-packages-linux-64/packages.json"
    rows = json.loads(manifest.read_text())
    images = rows[0]["images"]
    asl = "epcsaft/libepcsaft_asl.so"
    if fault == "absent":
        del rows[0]["images"]
    elif fault == "digest":
        images[asl] = "A" * 64
    elif fault == "missing-asl":
        del images[asl]
    else:
        images["epcsaft/libepcsaft.so"] = images.pop(asl)
    manifest.write_text(json.dumps(rows))
    with pytest.raises(ValueError, match="image SHA-256|native members"):
        release.conda_packages(tmp_path, VERSION, COMMIT, digest)


def test_conda_staging_and_exact_upload(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    inputs = Path("inputs")
    digest = "a" * 64
    conda_inputs(inputs, digest)
    folder = inputs / "conda-packages-osx-64"
    manifest = folder / "packages.json"
    rows = json.loads(manifest.read_text())
    package = folder / rows[0]["filename"]

    def stage():
        return release.conda_packages(inputs, VERSION, COMMIT, digest)

    for field, bad in (("platform", "linux-64"), ("revision", "a" * 40), ("archive_sha256", "b" * 64),
                       ("python", "3.14"), ("filename", rows[1]["filename"])):
        manifest.write_text(json.dumps([rows[0] | {field: bad}, *rows[1:]]))
        with pytest.raises(ValueError):
            stage()
    manifest.write_text(json.dumps(rows))
    sums = folder / "SHA256SUMS"
    sums.rename("saved-sums")
    with pytest.raises(ValueError, match="missing .*SHA256SUMS"):
        stage()
    sums.write_text("other hashes")
    with pytest.raises(ValueError, match="SHA256SUMS mismatch"):
        stage()
    Path("saved-sums").replace(sums)
    assert len(stage()) == 12

    # Run the actual upload step with offline curl and rattler stubs.
    script = jobs("release")
    check = script["stage"]["steps"][-2]["run"].splitlines()[-1]
    subprocess.run(["bash", "-ec", check], check=True, env=dict(os.environ, GITHUB_OUTPUT="outputs"))
    fingerprint = Path("outputs").read_text().strip().split("=")[1]
    stub = Path("curl")
    stub.write_text("#!/bin/bash\ncp fake-rattler rattler-build\n")
    stub.chmod(0o755)
    Path("fake-rattler").write_text('#!/bin/bash\nprintf "%s\\n" "$@" > uploaded\n')
    env = dict(os.environ, PATH=f"{tmp_path}:{os.environ['PATH']}", DIGEST=fingerprint,
               OWNER="fixture", ANACONDA_API_TOKEN="test")
    upload = script["publish-conda"]["steps"][-1]["run"]
    subprocess.run(["bash", "-ec", upload], env=env, check=True)
    assert Path("uploaded").read_text().splitlines()[6:] == sorted(map(str, inputs.glob("*/*.conda")))
    Path("uploaded").unlink()
    package.write_bytes(b"changed")
    with pytest.raises(ValueError, match="digest mismatch"):
        stage()
    assert subprocess.run(["bash", "-ec", upload], env=env, check=False).returncode != 0
    assert not Path("uploaded").exists()
    package.unlink()
    with pytest.raises(ValueError, match="missing .*conda"):
        stage()


def test_reviewed_workflow_and_shared_matrix():
    candidate_jobs = jobs("release")
    tag_jobs = jobs("publish-pypi")
    shared = jobs("python-distributions")
    assert candidate_jobs["pypi-build"]["uses"] == tag_jobs["build"]["uses"] == "./.github/workflows/python-distributions.yml"
    assert all("environment" not in job and "id-token" not in job.get("permissions", {}) for job in shared.values())
    matrix = shared["wheels"]["strategy"]["matrix"]
    uploads = [step["with"] for step in shared["wheels"]["steps"]
               if step.get("uses", "").startswith("actions/upload-artifact@")]
    actual = [(upload["name"].replace("${{ matrix.platform }}", platform), upload["path"])
              for upload in uploads for platform in matrix["platform"]]
    expected = [(f"{prefix}-{python}-{platform}", f"wheels/{python}/{folder}/")
                for python in release.PYTHONS.values() for platform in release.PLATFORMS
                for prefix, folder in (("dist-wheel", "upload"), ("wheel-evidence", "evidence"))]
    assert sorted(actual) == sorted(expected)
    conda = candidate_jobs["conda"]
    assert sorted(conda["strategy"]["matrix"]["platform"]) == sorted(CONDA)
    assert conda["with"]["source_mode"] == "archive" and not conda["with"].get("upload_to_anaconda")
    qualify = candidate_jobs["qualify"]["with"]
    assert qualify["platform"] == qualify["python"] == "all"
    for name in ("commit", "archive_sha256", "candidate_artifact"):
        assert qualify[name] == conda["with"][name]
    assert candidate_jobs["docs-build"]["with"]["deploy"] is False
    assert candidate_jobs["publish-release"]["environment"] == "release"
    assert "draft-release" in candidate_jobs["publish-release"]["needs"]
    assert "!inputs.dry_run" in candidate_jobs["publish-release"]["if"]
    for name in ("publish-pypi", "publish-conda", "deploy-docs"):
        assert "publish-release" in candidate_jobs[name]["needs"]
        assert "!inputs.dry_run" in candidate_jobs[name]["if"]


def test_rehearsal_cannot_select_a_public_tag(tmp_path):
    workflow = jobs("release")
    source = next(step["run"] for step in workflow["candidate"]["steps"] if step.get("id") == "source")
    # Execute the workflow's real ref and tag guards, stopping before any API call.
    prefix = source.split("gh api", 1)[0]
    env = dict(os.environ, GITHUB_REF="refs/heads/test", GITHUB_REF_TYPE="branch", GITHUB_SHA=COMMIT,
               GITHUB_OUTPUT=str(tmp_path / "outputs"), DRY_RUN="false")
    assert subprocess.run(["bash", "-ec", prefix], env=env, cwd=ROOT, check=False).returncode != 0
    subprocess.run(["bash", "-ec", prefix], env=env | {"DRY_RUN": "true"}, cwd=ROOT, check=True)
    tag = (tmp_path / "outputs").read_text().strip().removeprefix("tag=")
    assert tag == f"dry-run-v{VERSION}-{COMMIT}"
    draft = workflow["draft-release"]["steps"][-1]["run"]
    assert "--draft" in next(line for line in draft.splitlines() if "gh release create" in line)
    guard = jobs("publish-pypi")["tag"]["steps"][0]["run"]
    assert subprocess.run(["bash", "-ec", guard], env=env | {"TAG": tag}, check=False).returncode != 0
    subprocess.run(["bash", "-ec", guard], env=env | {"TAG": f"v{VERSION}"}, check=True)


def test_both_trusted_publishers_reject_modified_uploads(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    dist = Path("dist")
    dist.mkdir()
    for index in range(15):
        (dist / f"package-{index}.whl").write_text(str(index))
    (dist / ARCHIVE).write_bytes(b"sdist")
    job = jobs("python-distributions")["assemble"]
    check = next(step["run"] for step in job["steps"] if step.get("id") == "check")
    subprocess.run(["bash", "-ec", check.splitlines()[-1]], check=True, env=dict(os.environ, GITHUB_OUTPUT="outputs"))
    digest = Path("outputs").read_text().strip().split("=")[1]
    for publisher in (jobs("release")["publish-pypi"], jobs("publish-pypi")["publish"]):
        assert publisher["permissions"]["id-token"] == "write"
        assert publisher["environment"] == "pypi" or publisher["environment"]["name"] == "pypi"
        download, gate, upload = publisher["steps"]
        assert download["with"] == {"name": "python-dist", "path": "dist"}
        assert upload["uses"].startswith("pypa/gh-action-pypi-publish@")
        env = dict(os.environ, DIGEST=digest)
        subprocess.run(["bash", "-ec", gate["run"]], env=env, check=True)
        (dist / ARCHIVE).write_bytes(b"changed")
        assert subprocess.run(["bash", "-ec", gate["run"]], env=env, check=False).returncode != 0
        (dist / ARCHIVE).write_bytes(b"sdist")
