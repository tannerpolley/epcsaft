"""Mac-only requirements beyond the cross-platform wheel inventory."""

import hashlib
import sys
from pathlib import Path

import pytest
from packaging.version import Version

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from repair_macos import check_loader, check_target, dependencies
from wheel_macos import DECIMAL_PROBE


def test_deployment_probe_uses_engine_decimal_parser():
    assert 'include "core/decimal_parse.hpp"' in DECIMAL_PROBE
    assert "std::chars_format::fixed" in DECIMAL_PROBE
    assert "core::parse_decimal_double(" in DECIMAL_PROBE
    assert "std::from_chars" not in DECIMAL_PROBE


@pytest.mark.parametrize("arch", ["arm64", "x86_64"])
def test_repaired_floor_includes_runtime_and_interpreter(arch):
    target = {"abi": "cp314", "platform": f"macosx_{arch}", "tags": [f"cp314-cp314-macosx_15_0_{arch}"]}
    check_target(target, [Version("13.0"), Version("15.0")], arch, "cp314", "13.0")
    with pytest.raises(ValueError, match="deployment tag"):
        check_target(target, [Version("15.1")], arch, "cp314", "13.0")
    with pytest.raises(ValueError, match="deployment tag"):
        check_target(target, [Version("13.0")], arch, "cp314", "16.0")
    with pytest.raises(ValueError, match="wrong ABI or platform"):
        check_target(target, [Version("15.0")], arch, "cp312", "13.0")


def test_edited_install_names_cannot_search_the_build_prefix():
    name = "epcsaft/libepcsaft_asl.dylib"
    identifier = "@loader_path/libepcsaft_asl.dylib"
    needed = ["/usr/lib/libSystem.B.dylib", "@loader_path/libepcsaft_ipopt_lock.dylib"]
    check_loader(name, identifier, (), needed)
    for old_id, rpaths in (("/build/libepcsaft_asl.dylib", ()), (identifier, ("/build/lib",))):
        with pytest.raises(ValueError, match="install ID or rpaths"):
            check_loader(name, old_id, rpaths, needed)
    for dependency in ("@rpath/libipopt.3.dylib", "/opt/homebrew/lib/libipopt.3.dylib", "libipopt.3.dylib"):
        with pytest.raises(ValueError, match="unresolved install name"):
            check_loader(name, identifier, (), [dependency])


def test_only_copied_gcc_runtimes_get_their_corresponding_source(tmp_path):
    (tmp_path / "Ipopt-releases-3.14.20.tar.gz").write_bytes(b"solver")
    (tmp_path / "gcc-darwin-15.3.0.tar.gz").write_bytes(b"patched GCC")
    gcc = tmp_path / "gcc"
    gcc.mkdir()
    runtime = gcc / "libgfortran.5.dylib"
    runtime.touch()
    rows = dependencies(tmp_path, "libipopt.3.dylib", [runtime], gcc)
    assert rows["epcsaft/libipopt.3.dylib"]["source_sha256"] == hashlib.sha256(b"solver").hexdigest()
    row = rows["epcsaft/.dylibs/libgfortran.5.dylib"]
    assert row["source_sha256"] == hashlib.sha256(b"patched GCC").hexdigest()
    assert row["license"] == "third-party/GCC"
    for unexpected in [tmp_path / runtime.name, gcc / "libother.dylib"]:
        with pytest.raises(ValueError, match="unknown runtime origin"):
            dependencies(tmp_path, "libipopt.3.dylib", [unexpected], gcc)
