import hashlib
import json
import subprocess
import sys
from importlib import metadata
from pathlib import Path
from unittest.mock import Mock, call

import pytest

import epcsaft


@pytest.fixture
def dist(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> Mock:
    dist = Mock(spec=metadata.Distribution)
    dist.read_text.side_effect = {"direct_url.json": None, "RECORD": None}.__getitem__
    monkeypatch.setattr(metadata, "distribution", Mock(return_value=dist))
    monkeypatch.setattr(sys, "prefix", str(tmp_path))
    return dist


@pytest.mark.parametrize("changes", ["", " M rust/crates/epcsaft-eq/src/lib.rs\n"])
def test_editable_provenance(dist: Mock, monkeypatch: pytest.MonkeyPatch, changes: str) -> None:
    dist.read_text.side_effect = {"direct_url.json": json.dumps({"dir_info": {"editable": True}})}.__getitem__
    commit = "a" * 40
    git_run = Mock(side_effect=[Mock(stdout=commit + "\n"), Mock(stdout=changes)])
    monkeypatch.setattr(subprocess, "run", git_run)

    assert epcsaft.provenance() == (commit, not changes)
    git = ["git", "-C", str(Path(epcsaft.__file__).resolve().parents[2])]
    assert git_run.call_args_list == [
        call([*git, "rev-parse", "HEAD"], capture_output=True, text=True, check=True),
        call([*git, "status", "--porcelain", "--", "."], capture_output=True, text=True, check=True),
    ]


def test_local_wheel_provenance(dist: Mock, tmp_path: Path) -> None:
    wheel = tmp_path / "local engine.whl"
    wheel.write_bytes(b"current wheel")
    direct_url = json.dumps(
        {"url": wheel.as_uri(), "archive_info": {"hashes": {"sha256": "0" * 64}}}
    )
    dist.read_text.side_effect = {"direct_url.json": direct_url}.__getitem__

    assert epcsaft.provenance() == (wheel.resolve(), hashlib.sha256(b"current wheel").hexdigest())


def test_windows_wheel_url(dist: Mock, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    wheel = tmp_path / "local %20.whl"
    wheel.write_bytes(b"wheel")
    path = "/C:/local%20%2520.whl"
    convert = Mock(return_value=str(wheel))
    monkeypatch.setattr("urllib.request.url2pathname", convert)
    dist.read_text.side_effect = {"direct_url.json": json.dumps({"url": f"file://{path}"})}.__getitem__

    assert epcsaft.provenance() == (wheel.resolve(), hashlib.sha256(b"wheel").hexdigest())
    convert.assert_called_once_with(path)


def test_remote_archive_provenance(dist: Mock) -> None:
    url = "https://example.invalid/epcsaft.tar.gz"
    sha256 = "b" * 64
    direct_url = json.dumps({"url": url, "archive_info": {"hashes": {"sha256": sha256}}})
    dist.read_text.side_effect = {"direct_url.json": direct_url}.__getitem__

    assert epcsaft.provenance() == (url, sha256)


@pytest.mark.parametrize("origin", ["conda", "installed"])
def test_installed_provenance(dist: Mock, tmp_path: Path, origin: str) -> None:
    conda_meta = tmp_path / "conda-meta"
    conda_meta.mkdir()
    record_version = epcsaft.__version__ if origin == "conda" else "0.0.0"
    (conda_meta / f"epcsaft-{record_version}-py313_0.json").touch()
    record = "epcsaft-été.dist-info/RECORD,,\n"
    dist.read_text.side_effect = {"direct_url.json": None, "RECORD": record}.__getitem__

    assert epcsaft.provenance() == (
        f"{origin}:{epcsaft.__version__}",
        hashlib.sha256(record.encode("utf-8")).hexdigest(),
    )


def test_missing_record_hashes_native_extension(
    dist: Mock, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    core = tmp_path / "_core.so"
    core.write_bytes(b"native extension")
    monkeypatch.setattr(epcsaft._core, "__file__", str(core))

    assert epcsaft.provenance() == (f"installed:{epcsaft.__version__}", hashlib.sha256(core.read_bytes()).hexdigest())
    assert dist.read_text.call_args_list == [call("direct_url.json"), call("RECORD")]


@pytest.mark.parametrize(("filename", "exists"), [("engine.tar.gz", True), ("missing.whl", False)])
def test_local_archive_without_wheel_uses_installed_provenance(
    dist: Mock, tmp_path: Path, filename: str, exists: bool
) -> None:
    path = tmp_path / filename
    if exists:
        path.write_bytes(b"source archive")
    direct_url = json.dumps(
        {"url": path.as_uri(), "archive_info": {"hashes": {"sha256": "0" * 64}}}
    )
    record = "epcsaft-0.0.0.dist-info/RECORD,,\n"
    dist.read_text.side_effect = {"direct_url.json": direct_url, "RECORD": record}.__getitem__

    assert epcsaft.provenance() == (f"installed:{epcsaft.__version__}", hashlib.sha256(record.encode()).hexdigest())


@pytest.mark.parametrize(
    "archive",
    [
        {},
        {"archive_info": "invalid"},
        {"archive_info": {"hashes": None}},
        {"archive_info": {"hashes": {"sha512": "0" * 128}}},
        {"archive_info": {"hashes": {"sha256": 123}}},
    ],
    ids=["no-archive-info", "invalid-archive-info", "invalid-hashes", "other-hash", "invalid-sha256"],
)
def test_remote_archive_without_sha256_uses_installed_provenance(dist: Mock, archive: dict[str, object]) -> None:
    direct_url = json.dumps({"url": "https://example.invalid/engine.tar.gz", **archive})
    record = "epcsaft-0.0.0.dist-info/RECORD,,\n"
    dist.read_text.side_effect = {"direct_url.json": direct_url, "RECORD": record}.__getitem__

    assert epcsaft.provenance() == (f"installed:{epcsaft.__version__}", hashlib.sha256(record.encode()).hexdigest())
