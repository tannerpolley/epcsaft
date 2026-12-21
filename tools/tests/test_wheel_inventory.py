"""Small binary loader tables, with an offline release archive and a locked crate."""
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
import wheel_compliance
from check_wheel_sources import inventory, verify
from stage_bundled_packets import stage
from wheel_compliance import ROOT, verify_record
from wheel_staging import stage as stage_wheel

audit = import_module("audit_wheel")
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
    if platform.startswith(("manylinux", "linux_")):
        arch = "aarch64" if platform.endswith("aarch64") else "x86_64"
        data = elf(183 if arch == "aarch64" else 62, ["libm.so.6"])
        return {f"epcsaft/_core.cpython-{abi[2:]}-{arch}-linux-gnu.so": data,
                "epcsaft/libepcsaft_asl.so": data}
    if platform == "win_amd64":
        return {f"epcsaft/_core.{abi}-win_amd64.pyd": pe(0x8664, [f"python{abi[2:]}.dll"]),
                "epcsaft/epcsaft_asl.dll": pe(0x8664, ["kernel32.dll"])}
    data = macho(0x100000C if platform.endswith("arm64") else 0x1000007, [])
    return {f"epcsaft/_core.cpython-{abi[2:]}-darwin.so": data, "epcsaft/libepcsaft_asl.dylib": data}


@pytest.fixture
def candidate(tmp_path, monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1704067200")
    # The loader tables are real. Supply the OS-specific symbol tool output.
    def symbols(tool, *args):
        name = Path(args[-1]).name
        export = "PyInit__core" if name.startswith("_core") else "funcadd_ASL"
        if tool == "readelf":
            return "(FLAGS_1) Flags: NODELETE"
        if tool == "nm":
            return "T " + export if "--defined-only" in args else "_" + export if "-gUj" in args else ""
        if tool == "otool":
            return "image:"
        raise AssertionError(tool)

    monkeypatch.setattr(audit, "run", symbols)
    monkeypatch.setattr(audit, "windows_tables", lambda path: (
        [], ["PyInit__core" if path.endswith(".pyd") else "funcadd_ASL"], ""))
    cache = tmp_path / "cache"
    cache.mkdir()
    crate = cache / "example-1.0.0.crate"
    tarball(crate, {"example-1.0.0/LICENSE": b"BSD-3-Clause"})
    checkout = tmp_path / "checkout"
    (checkout / "engine/rust").mkdir(parents=True)
    for name in ("LICENSE", "NOTICE", "packaging", "engine/data", "engine/rust/crates", "engine/VERSION.txt",
                 "engine/rust-toolchain.toml", "engine/pyproject.toml"):
        (checkout / name).symlink_to(ROOT / name, target_is_directory=(ROOT / name).is_dir())
    (checkout / "engine/rust/Cargo.lock").write_text(
        'version = 4\n[[package]]\nname = "example"\nversion = "1.0.0"\n'
        'source = "registry+https://github.com/rust-lang/crates.io-index"\n'
        f'checksum = "{builder.sha(crate)}"\n')
    monkeypatch.setattr(wheel_compliance, "ROOT", checkout)
    monkeypatch.setattr(builder, "ROOT", checkout)
    archive = tmp_path / f"epcsaft-{VERSION}.tar.gz"
    tarball(archive, {f"epcsaft-{VERSION}/engine/{file}": (checkout / "engine" / file).read_bytes()
                      for file in ("VERSION.txt", "rust/Cargo.lock", "rust-toolchain.toml")}, commit=COMMIT)
    stage(tmp_path / "epcsaft/data")
    project = tomllib.loads((ROOT / "engine/pyproject.toml").read_text())["project"]

    def repair(platform="manylinux_2_28_x86_64", abi="cp313", *, raw=False, bad_license=False):
        tag = f"{abi}-{abi}-{platform}"
        path = tmp_path / f"epcsaft-{VERSION}-{tag}.whl"
        with ZipFile(path, "w") as z:
            tags = "".join(f"Tag: {abi}-{abi}-{part}\n" for part in platform.split("."))
            z.writestr(f"{INFO}/WHEEL", f"Wheel-Version: 1.0\nGenerator: maturin\n{tags}")
            headers = "".join(f"License-File: {name}\n" for name in project["license-files"])
            z.writestr(f"{INFO}/METADATA", f"Name: epcsaft\nVersion: {VERSION}\nLicense-Expression: {project['license']}\n"
                       f"{headers}\nDescription")
            z.writestr(f"{INFO}/sboms/epcsaft-py.cyclonedx.json", '{"metadata":{}}')
            for name in project["license-files"]:
                data = (ROOT / "engine" / name).read_bytes()
                z.writestr(f"{INFO}/licenses/{name}", b"bad" if bad_license and name == "NOTICE" else data)
            for file in (tmp_path / "epcsaft/data").rglob("*"):
                if file.is_file():
                    z.write(file, file.relative_to(tmp_path))
            for name, content in binaries(platform.split(".")[0], abi).items():
                z.writestr(name, content)
        if not raw:
            stage_wheel(path, archive, COMMIT, "rustc fixture")
        return path

    return repair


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
    wheel = candidate("manylinux_2_28_x86_64.manylinux_2_27_x86_64")
    key = f"{VERSION}/cp313/manylinux_2_28_x86_64"
    assert len(inventory([wheel])[key]["tags"]) == 2
    with pytest.raises(ValueError, match="duplicate wheel target"):
        inventory([wheel, candidate()])
    with pytest.raises(ValueError, match="incomplete wheel matrix"):
        inventory([wheel], complete=True)


def test_corresponding_source(candidate, tmp_path):
    wheel = candidate()
    archive = tmp_path / f"epcsaft-{VERSION}.tar.gz"
    cache = tmp_path / "cache"
    output = tmp_path / "out"
    def build():
        builder.build(archive, COMMIT, [wheel], output, 1704067200, cache)

    build()
    bundle = output / f"epcsaft-{VERSION}-source-set.tar.gz"
    before = bundle.read_bytes()
    build()
    assert bundle.read_bytes() == before
    with tarfile.open(bundle) as tar:
        files = {m.name: tar.extractfile(m).read() for m in tar if m.isfile()}
    for name, message in (("example-1.0.0.crate", "incorrect SHA-256"), ("Cargo.lock", "differs"),
                          ("candidate-revision.txt", "revision"), ("SHA256SUMS", "SHA256SUMS")):
        tarball(bundle, files | {"source-set/" + name: b"tampered"})
        with pytest.raises(ValueError, match=message):
            verify(bundle, [wheel])
    (cache / "example-1.0.0.crate").write_bytes(b"bad")
    with pytest.raises(ValueError, match="incorrect SHA-256"):
        build()
    with archive.open("ab") as stream:
        stream.write(b"tamper")
    with pytest.raises(ValueError, match="wheel source SHA-256"):
        build()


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
    (installed / INFO / "direct_url.json").write_text(json.dumps({"url": wheel.as_uri(), "archive_info": {"hashes": {"sha256": builder.sha(wheel)}}}))
    distribution = installer.metadata.PathDistribution(installed / INFO)
    monkeypatch.setattr(installer.metadata, "distributions", lambda: [distribution])
    dep = next(name for name in files if name.endswith("_asl.so"))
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
    with pytest.raises(ValueError, match="NOTICE differs"):
        candidate(bad_license=True)
    (tmp_path / "epcsaft/data/packet-locks.json").write_text("{}")
    with pytest.raises(ValueError, match="digest .* differs from allowlist"):
        candidate()
