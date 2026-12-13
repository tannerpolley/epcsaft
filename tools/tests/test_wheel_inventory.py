"""Small binary loader tables, with an extra library reachable only through ASL."""
import hashlib
import json
import struct
import sys
import tarfile
import tomllib
from importlib import import_module
from pathlib import Path
from zipfile import ZipFile

import pytest
from test_build_source_set import builder, tarball

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_wheel_sources import inventory, verify
from wheel_compliance import ROOT, STATIC, verify_record
from wheel_native import native_inventory
from stage_bundled_packets import stage

collector = import_module("collect-wheel-licenses")
installer = import_module("verify-installed-wheel")
VERSION = (ROOT / "engine/VERSION.txt").read_text().strip()
INFO = f"epcsaft-{VERSION}.dist-info"
COMMIT = "b" * 40


def elf(machine, imports):
    # ELF64 with .dynamic linked to the string table containing DT_NEEDED names.
    strings = b"\0.shstrtab\0.dynamic\0"
    dynamic = b""
    for name in imports:
        dynamic += struct.pack("<QQ", 1, len(strings))
        strings += name.encode() + b"\0"
    dynamic += bytes(16)
    header = struct.pack("<16sHHIQQQIHHHHHH", b"\x7fELF\x02\x01\x01", 3, machine, 1, 0, 0, 64, 0, 64, 0, 0, 64, 3, 1)
    sections = bytes(64) + struct.pack("<IIQQQQIIQQ", 1, 3, 0, 0, 256, len(strings), 0, 0, 1, 0)
    sections += struct.pack("<IIQQQQIIQQ", 11, 6, 0, 0, 256 + len(strings), len(dynamic), 1, 0, 8, 16)
    return header + sections + strings + dynamic


def macho(machine, imports):
    commands = b""
    for name in imports:
        string = ("@loader_path/" + name).encode() + b"\0"
        string += bytes(-len(string) % 8)
        commands += struct.pack("<6I", 12, 24 + len(string), 24, 0, 0, 0) + string
    return struct.pack("<8I", 0xFEEDFACF, machine, 0, 6, len(imports), len(commands), 0, 0) + commands


def pe(machine, imports):
    # PE32+ DLL, one .idata section, each import descriptor names one ordinal.
    data = bytearray(1024)
    data[:2] = b"MZ"
    struct.pack_into("<I", data, 60, 64)
    struct.pack_into("<4sHHIIIHH", data, 64, b"PE\0\0", machine, 1, 0, 0, 0, 240, 0x2022)
    struct.pack_into("<H", data, 88, 0x20B)
    struct.pack_into("<II", data, 120, 4096, 512)
    struct.pack_into("<I", data, 196, 16)
    struct.pack_into("<8sIIII", data, 328, b".idata", 512, 4096, 512, 512)
    if imports:
        struct.pack_into("<II", data, 208, 4096, 20 * (len(imports) + 1))
    for i, name in enumerate(imports):
        thunk = 4096 + 128 + 16 * i
        struct.pack_into("<5I", data, 512 + i * 20, thunk, 0, 0, 4352 + 64 * i, thunk)
        struct.pack_into("<Q", data, 640 + 16 * i, 2**63 + 1)
        struct.pack_into("<64s", data, 768 + 64 * i, name.encode())
    return bytes(data)


def binaries(platform, abi="cp313"):
    if platform.startswith("manylinux"):
        machine = platform.split("_", 3)[3]
        emit, cpu, prefix, ext = elf, 62 if machine == "x86_64" else 183, "lib", ".so"
        core = f"_core.cpython-{abi[2:]}-{machine}-linux-gnu.so"
    elif platform.startswith("macosx"):
        emit, cpu, prefix, ext = macho, 0x100000C if platform.endswith("arm64") else 0x1000007, "lib", ".dylib"
        core = f"_core.cpython-{abi[2:]}-darwin.so"
    else:
        emit, cpu, prefix, ext = pe, 0x8664, "", ".dll"
        core = f"_core.{abi}-win_amd64.pyd"
    native, asl, lock = [f"{prefix}epcsaft_{part}{ext}" for part in ("native", "asl", "ipopt_lock")]
    dep = "blas-aaa123" + ext + (".3" if ext == ".so" else "")
    return {
        "epcsaft/" + core: emit(cpu, [native]),
        "epcsaft/" + native: emit(cpu, [lock]),
        "epcsaft/" + lock: emit(cpu, []),
        "epcsaft/" + asl: emit(cpu, [lock, dep]),
        "epcsaft/" + dep: emit(cpu, ["PSAPI.DLL"] if platform == "win_amd64" else []),
    }


@pytest.mark.parametrize("platform", ["manylinux_2_28_aarch64", "manylinux_2_28_x86_64", "win_amd64",
                                      "macosx_arm64", "macosx_x86_64"])
def test_loader_graph(tmp_path, platform):
    files = binaries(platform)

    def inspect():
        with ZipFile(tmp_path / "fixture.zip", "w") as z:
            for path, data in files.items():
                z.writestr(path, data)
        with ZipFile(tmp_path / "fixture.zip") as z:
            return native_inventory(z, platform, "cp313")

    records = inspect()
    dep = next(path for path in files if "blas-" in path)
    asl = next(path for path in files if "asl" in path)
    assert any(s.endswith(Path(dep).name) for s in records[asl]["needed"])
    files.pop(dep)
    with pytest.raises(ValueError, match="asl.*requires missing.*blas"):
        inspect()
    files[dep] = (pe if platform == "win_amd64" else macho if platform.startswith("macosx") else elf)(0, [])
    with pytest.raises(ValueError, match="architecture"):
        inspect()


@pytest.fixture
def candidate(tmp_path, monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1704067200")
    archive = tmp_path / f"epcsaft-{VERSION}.tar.gz"
    tarball(archive, {f"epcsaft-{VERSION}/engine/VERSION.txt": VERSION.encode()}, commit=COMMIT)
    cache = tmp_path / "cache"
    cache.mkdir()
    shared = cache / "blas.tar.gz"
    tarball(shared, {"blas/source.f": b"end"})
    licenses = tmp_path / "licenses"
    licenses.mkdir()
    for name in STATIC | {"blas"}:
        (licenses / name).write_text(f"notice for {name}")
    stage(tmp_path / "epcsaft/data")
    project = tomllib.loads((ROOT / "engine/pyproject.toml").read_text())["project"]

    def repair(platform="manylinux_2_28_x86_64", abi="cp313", *, stale=False, omit_boost=False):
        boost = licenses / "Boost"
        if not omit_boost and platform.split(".")[0].endswith(("_aarch64", "_arm64", "win_amd64")):
            boost.write_text("Boost Software License - Version 1.0")
        else:
            boost.unlink(missing_ok=True)
        tag = f"{abi}-{abi}-{platform}"
        path = tmp_path / f"epcsaft-{VERSION}-{tag}.whl"
        provenance = {}
        with ZipFile(path, "w") as z:
            tags = "".join(f"Tag: {abi}-{abi}-{part}\n" for part in platform.split("."))
            z.writestr(f"{INFO}/WHEEL", f"Wheel-Version: 1.0\n{tags}")
            headers = "".join(f"License-File: {name}\n" for name in project["license-files"])
            z.writestr(f"{INFO}/METADATA", f"Name: epcsaft\nVersion: {VERSION}\nLicense-Expression: {project['license']}\n"
                       f"{headers}\nDescription")
            for name in project["license-files"]:
                z.write(ROOT / "engine" / name, f"{INFO}/licenses/{name}")
            for file in (tmp_path / "epcsaft/data").rglob("*"):
                if file.is_file():
                    z.write(file, file.relative_to(tmp_path))
            for name, content in binaries(platform.split(".")[0], abi).items():
                z.writestr(name, content)
                source = shared if "blas-" in name else archive
                provenance[name] = dict(origin="fixture", sha256=hashlib.sha256(content).hexdigest(),
                                        license="third-party/blas" if source == shared else "LICENSE",
                                        source=source.name, source_sha256=builder.sha(source))
        if stale:
            provenance[name]["sha256"] = "0" * 64
        inputs = tmp_path / "input.json"
        inputs.write_text(json.dumps(dict(commit=COMMIT, toolchain="fixture compiler", members=provenance)))
        collector.collect(path, inventory=inputs, licenses_dir=licenses)
        return path

    return repair


@pytest.mark.parametrize("platform", ["manylinux_2_28_aarch64", "macosx_11_0_arm64", "win_amd64"])
def test_missing_boost_notice(candidate, platform):
    with pytest.raises(ValueError, match="missing License-File headers: .*third-party/Boost"):
        candidate(platform, omit_boost=True)


def test_matrix(candidate):
    wheels = [candidate(platform, abi) for platform in ("manylinux_2_28_x86_64", "manylinux_2_28_aarch64",
              "win_amd64", "macosx_11_0_arm64", "macosx_10_15_x86_64") for abi in ("cp312", "cp313", "cp314")]
    rows = inventory(wheels[::-1], complete=True)
    intel = rows[f"{VERSION}/cp314/macosx_x86_64"]
    assert len(rows) == 15 and intel["tags"] == ["cp314-cp314-macosx_10_15_x86_64"]
    assert intel["sha256"] == hashlib.sha256(wheels[-1].read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="duplicate wheel target"):
        inventory([wheels[-1], candidate("macosx_11_0_x86_64", "cp314")])


def test_compressed_linux_tags_and_stale_repair(candidate):
    with pytest.raises(ValueError, match="repaired binary SHA-256"):
        candidate(stale=True)
    wheel = candidate("manylinux_2_28_x86_64.manylinux_2_27_x86_64")
    key = f"{VERSION}/cp313/manylinux_2_28_x86_64"
    assert len(inventory([wheel])[key]["tags"]) == 2
    with pytest.raises(ValueError, match="duplicate wheel target"):
        inventory([wheel, candidate()])
    with pytest.raises(ValueError, match="incomplete wheel matrix"):
        inventory([wheel], complete=True)


def test_corresponding_source(candidate, tmp_path, monkeypatch):
    wheel = candidate()
    archive = tmp_path / f"epcsaft-{VERSION}.tar.gz"
    cache = tmp_path / "cache"
    tarball(cache / "HiGHS-test.tar.gz", {"highs/extern/pdqsort/license.txt": b"pdq",
                                          "highs/highs/io/filereaderlp/LICENSE": b"lp"})
    tarball(cache / "nanobind-test.tar.gz", {"nb/LICENSE": b"nb",
                                             "nb/ext/robin_map/include/tsl/robin_map.h": b"/* license */"})
    pins = {f.name: ("offline", builder.sha(f)) for f in cache.glob("*-test.tar.gz")}
    monkeypatch.setattr(builder, "pins", lambda root: pins)
    output = tmp_path / "release"
    builder.build(archive, COMMIT, [wheel], output, 123456, None, cache)
    bundle = output / f"epcsaft-{VERSION}-source-set.tar.gz"
    records = verify(bundle, [wheel])
    assert json.loads((output / "wheels.json").read_text()) == records
    with tarfile.open(bundle) as tar:
        members = {entry.name: tar.extractfile(entry).read() for entry in tar if entry.isfile()}
    assert b"--target-platform osx-arm64" in members["source-set/README.md"]
    assert b"--target-platform osx-64" in members["source-set/README.md"]
    for source in ("blas.tar.gz", archive.name):
        tarball(bundle, {**members, f"source-set/{source}": b"changed"})
        with pytest.raises(ValueError, match="incorrect SHA-256"):
            verify(bundle, [wheel])
    del members["source-set/blas.tar.gz"]
    tarball(bundle, members)
    with pytest.raises(ValueError, match="missing corresponding source"):
        verify(bundle, [wheel])


def test_tag_record_and_install(candidate, tmp_path, monkeypatch):
    wheel = candidate()
    other = tmp_path / wheel.name.replace("cp313", "cp314")
    other.write_bytes(wheel.read_bytes())
    with pytest.raises(ValueError, match="WHEEL tags"):
        inventory([other])
    installed = tmp_path / "installed"
    with ZipFile(wheel) as z:
        z.extractall(installed)
        files = {name: z.read(name) for name in z.namelist()}
    (installed / INFO / "direct_url.json").write_text(json.dumps({"url": wheel.as_uri()}))
    distribution = installer.metadata.PathDistribution(installed / INFO)
    monkeypatch.setattr(installer.metadata, "distributions", lambda: [distribution])
    dep = next(name for name in files if "blas-" in name)
    installed_record = installed / INFO / "RECORD"
    original = installed_record.read_text()
    installed_record.write_text(original.replace(dep, "wrong"))
    with pytest.raises(SystemExit, match="installed RECORD"):
        installer.verify(wheel)
    installed_record.write_text(original)
    (installed / dep).write_bytes(bytes(len(files[dep])))
    with pytest.raises(SystemExit, match="differs from .* RECORD"):
        installer.verify(wheel)
    files[dep] = b"changed"
    with ZipFile(wheel, "w") as z:
        for name, data in files.items():
            z.writestr(name, data)
    with ZipFile(wheel) as z, pytest.raises(ValueError, match="incorrect RECORD entry"):
        verify_record(z)


def test_rehashed_packet_and_missing_license(candidate, tmp_path):
    (tmp_path / "licenses/blas").unlink()
    with pytest.raises(ValueError, match="license or source"):
        candidate()
    (tmp_path / "licenses/blas").write_bytes(b"restored")
    (tmp_path / "epcsaft/data/packet-locks.json").write_text("{}")
    with pytest.raises(ValueError, match="digest .* differs from allowlist"):
        candidate()
