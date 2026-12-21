"""Exercise the candidate verifier with real RECORDs and small native loader tables."""
import json
import struct
import sys
from importlib import import_module, metadata
from pathlib import Path
from types import ModuleType, SimpleNamespace
from zipfile import ZipFile

import pytest

fixtures = import_module("test_wheel_inventory")
verify = import_module("verify-installed-wheel")
audit = import_module("audit_wheel")
identity = import_module("engine_identity")
native = import_module("wheel_native")
linux = "manylinux_2_28_x86_64"
core = "epcsaft/_core.cpython-313-x86_64-linux-gnu.so"
asl = "epcsaft/libepcsaft_asl.so"
info = "epcsaft-1.0.0.dist-info"


def test_windows_rust_system_dependencies():
    assert native.system_library("bcryptprimitives.dll", "win_amd64", "cp313")
    assert not native.system_library("bcryptprimitives_extra.dll", "win_amd64", "cp313")
    assert not native.system_library("libgomp.dll", "win_amd64", "cp313")


def archive_at(root: Path, files: dict[str, bytes], platform: str = linux,
               marker: str = "Generator: maturin 1.9") -> Path:
    tag = f"cp313-cp313-{platform}"
    wheel = root / f"epcsaft-1.0.0-{tag}.whl"
    payload = {
        f"{info}/WHEEL": f"{marker}\nTag: {tag}\n".encode(),
        f"{info}/METADATA": b"Name: epcsaft\nVersion: 1.0.0\n",
        "epcsaft/__init__.py": b"",
        "epcsaft/equilibrium.py": b"",
        **files,
    }
    rows = [f"{key},{verify.record_hash(data)},{len(data)}" for key, data in payload.items()]
    payload[f"{info}/RECORD"] = ("\n".join([*rows, f"{info}/RECORD,,"]) + "\n").encode()
    with ZipFile(wheel, "w") as archive:
        for name, data in payload.items():
            archive.writestr(name, data)
    return wheel


def elf_output(tool: str, *args: str) -> str:
    if tool == "readelf":
        return "(FLAGS_1) Flags: NODELETE"
    if "--defined-only" in args:
        return "T funcadd_ASL" if args[-1].endswith("asl.so") else "T PyInit__core"
    return ""


@pytest.fixture
def installed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, list[Path]]:
    wheel = archive_at(tmp_path, {core: fixtures.elf(62, []), asl: fixtures.elf(62, ["libm.so.6"])})
    with ZipFile(wheel) as archive:
        archive.extractall(tmp_path)
    direct = {"url": wheel.as_uri(), "archive_info": {"hashes": {"sha256": identity.digest(wheel)}}}
    (tmp_path / info / "direct_url.json").write_text(json.dumps(direct))
    distribution = metadata.PathDistribution(tmp_path / info)
    monkeypatch.setattr(metadata, "distributions", lambda: [distribution])
    monkeypatch.setattr(metadata, "distribution", lambda name: distribution)
    for name, path in [("epcsaft", "epcsaft/__init__.py"), ("epcsaft.equilibrium", "epcsaft/equilibrium.py"),
                       ("epcsaft._core", core)]:
        module = SimpleNamespace(__file__=str(tmp_path / path))
        if name == "epcsaft._core":
            module.__backend__ = "rust"
            for entry in verify.NATIVE_ENTRYPOINTS:
                setattr(module, entry, int)
        monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.setitem(sys.modules, "check-installed-packets", SimpleNamespace(check_installed=lambda: None))
    images = [tmp_path / core]
    monkeypatch.setattr(verify.ctypes, "CDLL", lambda path: images.append(Path(path)))
    monkeypatch.setattr(identity, "loaded_images", lambda: images)
    monkeypatch.setattr(identity, "_mapped", lambda path, mappings: path)
    monkeypatch.setattr(identity, "ASL", Path(asl).name)
    monkeypatch.delenv("EPCSAFT_SOURCE_ROOT", raising=False)
    monkeypatch.delenv("EPCSAFT_BUILD_DIR", raising=False)
    monkeypatch.setattr(audit, "run", elf_output)
    return wheel, images


def test_historical_install(installed: tuple[Path, list[Path]]) -> None:
    wheel, images = installed
    files = {core: fixtures.elf(62, ["libepcsaft_native.so"]), asl: fixtures.elf(62, []),
             "epcsaft/libepcsaft_native.so": fixtures.elf(62, [])}
    wheel = archive_at(wheel.parent, files, "manylinux_2_39_x86_64", marker="Generator: meson-python")
    (wheel.parent / info / "direct_url.json").write_text(json.dumps({"url": wheel.as_uri()}))
    with ZipFile(wheel) as archive:
        archive.extractall(wheel.parent)
    verify.verify(wheel, public=False)
    assert images == [wheel.parent / core]


@pytest.mark.parametrize("missing", [True, False])
def test_wheel_record(installed: tuple[Path, list[Path]], missing: bool) -> None:
    wheel, _ = installed
    with ZipFile(wheel) as archive:
        files = {name: archive.read(name) for name in archive.namelist()}
    key = f"{info}/RECORD"
    if missing:
        files[key] = b"".join(row for row in files[key].splitlines(True) if not row.startswith(asl.encode()))
    else:
        files[key] = files[key].replace(asl.encode() + b",sha256=", asl.encode() + b",")
    with ZipFile(wheel, "w") as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    with pytest.raises(ValueError, match="missing wheel RECORD" if missing else "incorrect RECORD"):
        verify.verify(wheel)


def test_candidate_installed(installed: tuple[Path, list[Path]]) -> None:
    wheel, images = installed
    verify.verify(wheel)
    assert images == [wheel.parent / core, wheel.parent / asl]


def test_core_import_dependencies(installed: tuple[Path, list[Path]], monkeypatch: pytest.MonkeyPatch) -> None:
    wheel, images = installed
    images.append(Path("/system/libblas.so"))

    def load_module(name: str) -> ModuleType:
        if name == "epcsaft._core":
            images.append(Path("/system/libipopt.so"))
        return import_module(name)

    monkeypatch.setattr(verify, "import_module", load_module)
    with pytest.raises(SystemExit, match="loaded images differ.*libipopt") as error:
        verify.verify(wheel)
    assert "libblas" not in str(error.value)


@pytest.mark.parametrize(("fault", "message"), [
    ("swap", "differs from .* RECORD"), ("missing", "installed RECORD"), ("digest", "installed RECORD"),
    ("wrong wheel", "direct_url SHA256"), ("alternate", "mixed Rust Engine"),
    ("extra row", "unexpected native"), ("extra file", "absent from"), ("extra image", "loaded images differ"),
])
def test_install_fault(installed: tuple[Path, list[Path]], fault: str, message: str) -> None:
    wheel, images = installed
    root = wheel.parent
    record = root / info / "RECORD"
    if fault == "swap":
        (root / asl).write_bytes(bytes((root / asl).stat().st_size))
    elif fault == "missing":
        record.write_text("".join(row for row in record.read_text().splitlines(True) if not row.startswith(asl)))
    elif fault == "digest":
        record.write_text(record.read_text().replace(asl + ",sha256=", asl + ","))
    elif fault == "wrong wheel":
        with ZipFile(wheel, "a") as archive:
            archive.comment = b"different artifact"
    elif fault == "alternate":
        images.append(root / "outside" / Path(asl).name)
    elif fault == "extra row":
        record.write_text(record.read_text() + "other.dll,,\n")
    elif fault == "extra file":
        (root / "epcsaft/other.dll").touch()
    else:
        images.append(root / "outside" / Path(core).name)
    with pytest.raises((SystemExit, RuntimeError), match=message):
        verify.verify(wheel)


@pytest.mark.parametrize("marker", ["Generator: meson-python", "Backend: cpp"])
def test_reject_legacy_metadata(tmp_path: Path, marker: str) -> None:
    with ZipFile(archive_at(tmp_path, {}, marker=marker)) as archive, pytest.raises(RuntimeError, match="inconsistent"):
        native.native_inventory(archive, linux, "cp313")


@pytest.mark.parametrize(("marker", "message"), [
    ("Generator: maturin\nBackend: cpp", "inconsistent"),
    ("Backend: rust\nBackend: cpp", "ambiguous"), ("", "missing Engine"),
])
def test_backend_must_be_positive(tmp_path: Path, marker: str, message: str) -> None:
    files = {core: fixtures.elf(62, []), asl: fixtures.elf(62, [])}
    with ZipFile(archive_at(tmp_path, files, marker=marker)) as archive, pytest.raises(
        (ValueError, RuntimeError), match=message
    ):
        native.native_inventory(archive, linux, "cp313")


@pytest.mark.parametrize("name", ["libepcsaft_native.so", "libepcsaft_ipopt_lock.so", "hidden.dat"])
def test_extra_image(tmp_path: Path, name: str) -> None:
    files = dict.fromkeys([core, asl, "epcsaft/" + name], fixtures.elf(62, []))
    with ZipFile(archive_at(tmp_path, files)) as archive, pytest.raises(ValueError, match="unexpected Rust"):
        native.native_inventory(archive, linux, "cp313")


@pytest.mark.parametrize(("fault", "message"), [
    ("arch", "architecture"), ("flags", "NODELETE"), ("export", "sole export funcadd_ASL"),
    ("init", "sole export PyInit__core"), ("Py_Initialize", "references Python"),
    ("_Z3foov", "C\\+\\+ symbols"), ("libstdc++.so.6", "forbidden dependency"),
    ("libgomp.so.1", "forbidden dependency"), ("libopenblas.so", "forbidden dependency"),
])
def test_elf_proof(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fault: str, message: str) -> None:
    def run(tool: str, *args: str) -> str:
        output = elf_output(tool, *args)
        if fault == "flags" and tool == "readelf":
            return "(FLAGS_1) NOW"
        if (fault == "export" and "funcadd_ASL" in output) or (fault == "init" and "PyInit" in output):
            return output + "\nT leak"
        if "--undefined-only" in args and fault in {"Py_Initialize", "_Z3foov"}:
            return "U " + fault
        return output

    monkeypatch.setattr(audit, "run", run)
    files = {core: fixtures.elf(62, []), asl: fixtures.elf(183 if fault == "arch" else 62,
                                                          [fault] if fault.startswith("lib") else [])}
    with ZipFile(archive_at(tmp_path, files, marker="Backend: rust")) as archive, pytest.raises(
        ValueError, match=message
    ):
        native.native_inventory(archive, linux, "cp313")


def test_macos_self_ids(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def run(tool: str, option: str, path: str) -> str:
        name = Path(path).name
        return {"-L": f"image:\n@rpath/{name} (compatibility version 0)\n/usr/lib/libSystem.B.dylib",
                "-D": f"image:\n@rpath/{name}", "-guj": "",
                "-gUj": "_PyInit__core" if name.startswith("_core") else "_funcadd_ASL"}[option]

    monkeypatch.setattr(audit, "run", run)
    files = dict.fromkeys(["epcsaft/_core.cpython-313-darwin.so", "epcsaft/libepcsaft_asl.dylib"],
                          fixtures.macho(0x100000C, []))
    with ZipFile(archive_at(tmp_path, files, "macosx_14_0_arm64")) as archive:
        assert set(native.native_inventory(archive, "macosx_arm64", "cp313")) == set(files)


def test_pe_delayed_python(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # IMAGE_DIRECTORY_ENTRY_DELAY_IMPORT points to a descriptor with RVA-based fields.
    data = bytearray(fixtures.pe(0x8664, ["python313.dll"]))
    struct.pack_into("<II", data, 208, 0, 0)
    struct.pack_into("<II", data, 200 + 13 * 8, 4096, 64)
    struct.pack_into("<8I", data, 512, 1, 4352, 0, 4224, 4224, 0, 0, 0)
    files = {"epcsaft/_core.cp313-win_amd64.pyd": fixtures.pe(0x8664, []), "epcsaft/epcsaft_asl.dll": bytes(data)}
    monkeypatch.setattr(audit, "windows_tables", lambda path: ([], ["PyInit__core"], ""))
    with ZipFile(archive_at(tmp_path, files, "win_amd64")) as archive, pytest.raises(ValueError, match="references Python"):
        native.native_inventory(archive, "win_amd64", "cp313")


def test_native_images_read_once(installed, monkeypatch):
    wheel, _ = installed
    opened = []
    original = ZipFile.open

    def track(archive, name, *args, **kwargs):
        if name in (core, asl):
            opened.append(name)
        return original(archive, name, *args, **kwargs)

    monkeypatch.setattr(ZipFile, "open", track)
    verify.verify(wheel)
    assert sorted(opened) == sorted([core, asl])

@pytest.mark.parametrize(("platform", "machine"), [("linux_x86_64", 62), ("linux_aarch64", 183)])
def test_local_wheels(tmp_path, monkeypatch, platform, machine):
    monkeypatch.setattr(audit, "run", elf_output)
    extension = core.replace("x86_64", platform.removeprefix("linux_"))
    files = {extension: fixtures.elf(machine, []), asl: fixtures.elf(machine, [])}
    with ZipFile(archive_at(tmp_path, files, platform)) as archive:
        assert set(native.native_inventory(archive, platform, "cp313")) == set(files)
    with ZipFile(archive_at(tmp_path, {extension: files[extension]}, platform)) as archive, pytest.raises(
        ValueError, match="missing Engine native"
    ):
        native.native_inventory(archive, platform, "cp313")
