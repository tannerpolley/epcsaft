"""Candidate installation evidence and offline dependency/ABI checks."""
import base64
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from importlib import import_module, metadata
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
identity = import_module("engine_identity")

audit = import_module("audit_wheel")


@pytest.fixture
def installed(tmp_path, monkeypatch):
    monkeypatch.setattr(identity, "_IMAGE_CACHE", tmp_path / "private" / "comparison")
    package = tmp_path / "epcsaft"
    package.mkdir()
    info = tmp_path / "epcsaft-1.dist-info"
    info.mkdir()
    (info / "METADATA").write_bytes(b"Name: epcsaft\nVersion: 1\n")
    (info / "WHEEL").write_bytes(b"Generator: maturin (1.9)\n")
    core = package / "_core.so"
    asl = package / identity.ASL
    init = package / "__init__.py"
    wheel = tmp_path / "epcsaft-1-cp313-cp313-manylinux_2_28_x86_64.whl"
    rows = []
    with ZipFile(wheel, "w") as archive:
        for image in (init, core, asl):
            image.write_bytes(image.name.encode())
            name = "epcsaft/" + image.name
            archive.write(image, name)
            sha = base64.urlsafe_b64encode(hashlib.sha256(image.read_bytes()).digest()).decode().rstrip("=")
            rows.append(f"{name},sha256={sha},{image.stat().st_size}")
    (info / "RECORD").write_text("\n".join(rows), encoding="utf-8")
    direct = {"url": wheel.as_uri(), "archive_info": {"hashes": {"sha256": identity.digest(wheel)}}}
    (info / "direct_url.json").write_text(json.dumps(direct), encoding="utf-8")
    monkeypatch.delenv("EPCSAFT_BUILD_DIR", raising=False)
    monkeypatch.delenv("EPCSAFT_SOURCE_ROOT", raising=False)
    monkeypatch.setattr(metadata, "distribution", lambda name: metadata.PathDistribution(info))
    monkeypatch.setitem(sys.modules, "epcsaft", SimpleNamespace(__file__=str(init)))
    monkeypatch.setitem(sys.modules, "epcsaft._core", SimpleNamespace(__file__=str(core), __backend__="rust"))
    modules = [core]
    monkeypatch.setattr(identity, "loaded_images", lambda: modules)
    monkeypatch.setattr(identity, "_mapped", lambda path, mappings: path)
    return info, modules, asl, wheel


def test_maturin_identity(installed):
    _, modules, asl, wheel = installed
    result = identity.loaded_identity()
    assert result == identity.loaded_identity()
    assert result["backend"] == "rust"
    assert result["native_library"] == result["extension"] == str(modules[0])
    assert result["asl_library_sha256"] == identity.digest(asl)
    assert result["wheel_sha256"] == identity.digest(wheel)


def test_capture_reads_each_file_once_and_reuses_verified_archive(
    installed, monkeypatch
):
    _, modules, asl, wheel = installed
    hashed = []
    opened = []
    digest = identity.digest

    def track_hash(path):
        hashed.append(path)
        return digest(path)

    def track_archive(path):
        opened.append(path)
        return ZipFile(path)

    monkeypatch.setattr(identity, "digest", track_hash)
    monkeypatch.setattr(identity, "ZipFile", track_archive)
    for _ in range(2):
        hashed.clear()
        identity.loaded_identity()
        assert sorted(hashed) == sorted(
            [asl.with_name("__init__.py"), modules[0], asl, wheel]
        )
    assert opened == [wheel]


@pytest.mark.parametrize(
    "fault", ["member", "duplicate", "missing_row", "installed", "rehashed"]
)
def test_tampering_after_capture(installed, fault):
    info, _, asl, wheel = installed
    identity.loaded_identity()
    name = "epcsaft/" + asl.name
    if fault in ("member", "duplicate"):
        with ZipFile(wheel) as archive:
            members = {key: archive.read(key) for key in archive.namelist()}
        if fault == "member":
            members[name] = bytes(len(members[name]))
        with ZipFile(wheel, "w") as archive:
            for key, data in members.items():
                archive.writestr(key, data)
            if fault == "duplicate":
                with pytest.warns(UserWarning, match="Duplicate name"):
                    archive.writestr(name, members[name])
        direct = info / "direct_url.json"
        record = json.loads(direct.read_text(encoding="utf-8"))
        record["archive_info"]["hashes"]["sha256"] = identity.digest(wheel)
        direct.write_text(json.dumps(record), encoding="utf-8")
        message = "Rust wheel image mismatch"
    else:
        message = "missing or mismatched Rust RECORD entry"
        if fault in ("installed", "rehashed"):
            asl.write_bytes(bytes(asl.stat().st_size))
            if fault == "rehashed":
                record = info / "RECORD"
                rows = record.read_text(encoding="utf-8").splitlines()
                sha = (
                    base64.urlsafe_b64encode(hashlib.sha256(asl.read_bytes()).digest())
                    .decode()
                    .rstrip("=")
                )
                rows[-1] = f"{name},sha256={sha},{asl.stat().st_size}"
                record.write_text("\n".join(rows), encoding="utf-8")
                message = "Rust wheel image mismatch"
        else:
            record = info / "RECORD"
            rows = record.read_text(encoding="utf-8").splitlines()
            record.write_text("\n".join(rows[:-1]), encoding="utf-8")
    with pytest.raises(RuntimeError, match=message):
        identity.loaded_identity()


@pytest.mark.parametrize("fault", ["metadata", "marker", "missing"])
def test_backend_must_agree(installed, monkeypatch, fault):
    info, _, _, _ = installed
    module = sys.modules["epcsaft._core"]
    if fault == "metadata":
        (info / "WHEEL").write_bytes(b"Generator: meson-python\n")
    elif fault == "marker":
        monkeypatch.setattr(module, "__backend__", "rust-candidate")
    else:
        monkeypatch.delattr(module, "__backend__")
    with pytest.raises(RuntimeError, match="backend"):
        identity.loaded_identity()


def test_prepared_requires_source_archive(installed, monkeypatch):
    result = identity.loaded_identity()
    result["source_revision"] = "a" * 40
    monkeypatch.setattr(subprocess, "check_output", lambda *args, **kwargs: json.dumps(result))
    with pytest.raises(ValueError, match="source archive"):
        identity.prepared(sys.executable)
    result["source_archive_sha256"] = "b" * 64
    assert identity.prepared(sys.executable)[2]["wheel_sha256"] == result["wheel_sha256"]


@pytest.mark.parametrize("fault", ["swapped", "record", "wheel", "legacy", "alternate"])
def test_mixed_install_refused(installed, fault):
    info, modules, asl, wheel = installed
    if fault == "swapped":
        asl.write_bytes(b"wrong")
    elif fault == "record":
        (info / "RECORD").unlink()
    elif fault == "wheel":
        wheel.write_bytes(b"wrong")
    else:
        modules.append(info / (identity.NATIVE if fault == "legacy" else identity.ASL))
    with pytest.raises(RuntimeError, match="RECORD|wheel|mixed"):
        identity.loaded_identity()


@pytest.mark.parametrize("dep", ["libgfortran.so.5", "libipopt.so", "libquadmath.so", "libdmumps.so",
                                 "libceres.so", "libhighs.so", "libepcsaft_native.so", "libstdc++.so.6"])
def test_dependency_rejection(tmp_path, monkeypatch, dep):
    image = tmp_path / "libepcsaft_asl.so"
    image.touch()
    monkeypatch.setattr(audit, "run", lambda tool, *args: (
        f"(NEEDED) Shared library: [{dep}]\n(FLAGS_1) Flags: NODELETE" if tool == "readelf"
        else "0000 T funcadd_ASL" if "--defined-only" in args else ""))
    with pytest.raises(ValueError, match="forbidden dependency"):
        audit.audit_image(image, "manylinux_2_28_x86_64", "cp313")


@pytest.mark.parametrize("tool", ["otool", "dumpbin", "llvm-objdump"])
def test_foreign_export_tables(tmp_path, monkeypatch, tool):
    mac = tool == "otool"
    image = tmp_path / ("libepcsaft_asl.dylib" if mac else "epcsaft_asl.dll")
    image.touch()
    monkeypatch.setattr(shutil, "which", lambda name: tool if tool == "dumpbin" else None)
    outputs = {
        "-L": "image:\n\t@rpath/libepcsaft_asl.dylib (compatibility version 1)\n"
              "\t/usr/lib/libSystem.B.dylib (compatibility version 1)",
        "-D": "image:\n@rpath/libepcsaft_asl.dylib\n",
        "-gUj": "_funcadd_ASL", "-guj": "_malloc",
        "/imports": "    KERNEL32.dll", "/exports": "    1    0 00001000 funcadd_ASL",
        "llvm-objdump": "DLL Name: KERNEL32.dll\nExport Table:\n DLL name: epcsaft_asl.dll\nOrdinal RVA Name\n1 0x1000 funcadd_ASL",
    }
    monkeypatch.setattr(audit, "run", lambda command, *args: outputs.get(args[0], outputs.get(command, outputs.get(args[-2]))))
    target = "macosx_arm64" if mac else "win_amd64"
    audit.audit_image(image, target, "cp313")
    key = "-gUj" if mac else "/exports" if tool == "dumpbin" else tool
    outputs[key] = outputs[key].replace("funcadd_ASL", "wrong")
    with pytest.raises(ValueError, match="sole export"):
        audit.audit_image(image, target, "cp313")


@pytest.mark.skipif(not sys.platform.startswith("linux") or not shutil.which("cc"), reason="ELF fixture")
@pytest.mark.parametrize("fault", ["NODELETE", "sole export", "Python", None])
def test_real_elf(tmp_path, fault):
    image = tmp_path / "libepcsaft_asl.so"
    source = "void funcadd_ASL(void) {}"
    if fault == "sole export":
        source += "void extra(void) {}"
    elif fault == "Python":
        source = "extern void Py_Initialize(void); void funcadd_ASL(void) {Py_Initialize();}"
    flags = ["cc", "-x", "c", "-shared", "-fPIC", "-"]
    if fault != "NODELETE":
        flags.append("-Wl,-z,nodelete")
    subprocess.run([*flags, "-o", image], input=source, text=True, check=True)
    if fault:
        with pytest.raises(ValueError, match=fault):
            audit.audit(image)
        return
    core = tmp_path / "_core.so"
    subprocess.run([*flags, "-o", core], input="void PyInit__core(void) {}", text=True, check=True)
    fixture = import_module("test_wheel_verification_rust")

    def build(arch, **extras):
        files = {fixture.core.replace("x86_64", arch): core.read_bytes(), fixture.asl: image.read_bytes(), **extras}
        return fixture.archive_at(tmp_path, files, f"manylinux_2_28_{arch}")

    subprocess.run([sys.executable, audit.__file__, build(platform.machine())], check=True)
    wrong = "aarch64" if platform.machine() == "x86_64" else "x86_64"
    with pytest.raises(ValueError, match="architecture"):
        audit.audit(build(wrong))
    with pytest.raises(ValueError, match="unexpected Rust"):
        audit.audit(build(platform.machine(), **{"extra.bin": core.read_bytes()}))


def test_macos_core_dylib_self_id_allowed(tmp_path, monkeypatch):
    image = tmp_path / "_core.cpython-313-darwin.so"
    image.touch()
    outputs = {
        "-L": "image:\n\t@rpath/_core.cpython-313-darwin.so (compatibility version 0)\n"
              "\t/usr/lib/libSystem.B.dylib (compatibility version 1)",
        "-D": "image:\n@rpath/_core.cpython-313-darwin.so\n",
        "-gUj": "_PyInit__core",
        "-guj": "_PyModule_Create2",
    }
    monkeypatch.setattr(audit, "run", lambda command, *args: outputs[args[0]])
    audit.audit_image(image, "macosx_15_0_arm64", "cp313")


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX private bytecode cache")
def test_private_comparison_cache(installed, monkeypatch):
    _, _, _, wheel = installed
    cache = identity._IMAGE_CACHE
    monkeypatch.setattr(sys, "dont_write_bytecode", False)
    opened = []

    def track_archive(path):
        opened.append(path)
        return ZipFile(path)

    monkeypatch.setattr(identity, "ZipFile", track_archive)
    result = identity.loaded_identity()
    identity._verify_wheel_images.cache_clear()
    assert identity.loaded_identity() == result
    assert opened == [wheel]
    cache.write_bytes(bytes(32))
    identity._verify_wheel_images.cache_clear()
    assert identity.loaded_identity() == result
    assert opened == [wheel, wheel]
    cache.chmod(0o666)
    identity._verify_wheel_images.cache_clear()
    assert identity.loaded_identity() == result
    assert opened == [wheel, wheel, wheel]


def test_editable_fingerprint(installed, monkeypatch, tmp_path):
    """A PEP 660 RECORD can contain only a .pth. The backend receipt authenticates the source images."""
    info, modules, asl, _ = installed
    monkeypatch.syspath_prepend(str(TOOLS.parent / "engine/tools"))
    backend = import_module("build_backend")
    source = tmp_path / "checkout"
    root = source / "engine"
    package = root / "src/epcsaft"
    package.parent.mkdir(parents=True)
    asl.parent.rename(package)
    modules[0] = package / modules[0].name
    for name, path in (("epcsaft", package / "__init__.py"), ("epcsaft._core", modules[0])):
        monkeypatch.setattr(sys.modules[name], "__file__", str(path))
    (info / "RECORD").write_text("epcsaft.pth,,\n")
    direct = {"url": root.as_uri(), "dir_info": {"editable": True}}
    (info / "direct_url.json").write_text(json.dumps(direct))
    (source / "uv.lock").write_text("workspace")
    (root / "rust").mkdir()
    (root / "rust/Cargo.toml").write_text("[workspace]\nmembers=[]")
    for rel in backend.sources(root):
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            path.write_text("test input")
    (root / "rust-toolchain.toml").write_bytes((backend.ENGINE / "rust-toolchain.toml").read_bytes())
    git = ["git", "-C", str(source), "-c", "user.email=test@example.com", "-c", "user.name=test"]
    for args in (["init", "-q"], ["add", "."], ["commit", "-qm", "fixture"]):
        subprocess.run([*git, *args], check=True)
    compiler = subprocess.check_output(["rustc", "-vV"], cwd=root, text=True)
    target = next(line.split()[1] for line in compiler.splitlines() if line.startswith("host:"))
    receipt = backend.fingerprint(root, compiler, target)
    receipt["images"] = {p.name: identity.digest(p) for p in (modules[0], package / asl.name)}
    path = package / "_editable_build.json"
    path.write_text(json.dumps(receipt))
    result = identity.loaded_identity()
    identity.verify_identity(result)
    assert result["prepared_stage"] == "editable" and result["native_library"] == str(modules[0])
    for field in ("target", "rustc", "commit", "diff_sha256", "cargo_lock_sha256", "uv_lock_sha256", "profile", "features"):
        path.write_text(json.dumps(receipt | {field: "wrong"}))
        with pytest.raises(RuntimeError, match="stale editable"):
            identity.loaded_identity()
    path.write_text(json.dumps(receipt))
    for changed in (modules[0], package / asl.name, root / "tools/build_backend.py", source / "uv.lock"):
        original = changed.read_bytes()
        changed.write_bytes(b"changed")
        with pytest.raises(RuntimeError, match="stale editable"):
            identity.loaded_identity()
        changed.write_bytes(original)
    monkeypatch.setenv("EPCSAFT_SOURCE_ROOT", str(tmp_path))
    (tmp_path / "source-identity.json").write_text(json.dumps({"revision": "a" * 40, "sha256": "a" * 64}))
    with pytest.raises(RuntimeError, match="one checkout"):
        identity.loaded_identity()


def test_prepared_conda_requires_one_matching_record(installed):
    record = {"name": "epcsaft", "sha256": "a" * 64}
    result = identity.loaded_identity() | {
        "source_revision": "a" * 40, "source_archive_sha256": "b" * 64,
        "wheel": None, "wheel_sha256": None, "direct_url": {}, "conda_package": [record],
    }
    identity.verify_identity(result)
    for bad in ([], [record, record], [{"name": "epcsaft-pse", "sha256": "a" * 64}], [record | {"sha256": "invalid"}]):
        with pytest.raises(ValueError, match="package digest"):
            identity.verify_identity(result | {"conda_package": bad})
