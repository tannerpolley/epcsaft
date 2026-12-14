"""Mac-only requirements beyond the cross-platform wheel inventory."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest
from packaging.version import Version

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from repair_macos import check_loader, check_target, dependencies
from wheel_macos import DECIMAL_PROBE, parse_formula_provenance, verify_gcc_tap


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


_UPSTREAM_SHA = "fa59c1beef8995f27c4d71c1df227587189315d3e6faff1bb4306e61b0c530eb"
_BOTTLE_SHA = "6b2ef487a9bbe2f0f3aac11938fd4faf345447afa366f8511072b6be28f42342"
_OTHER_BOTTLE_SHA = "3414427989c7601d4294bdfac3690877ce230aeb920a047e3b6ae9d2273e6870"
_MANIFEST_SHA = "f1753b003082b0655c9ad6df93e681e53cf2cda27811b918479afa6c3a70f373"


def _sample_formula(*, include_bottle: bool, revision: int = 0, patch_file: str = "Patches/gcc/gcc-15.3.0.diff",
                    bottle_sha: str = _BOTTLE_SHA) -> str:
    rev_line = f"  revision {revision}\n" if revision else ""
    bottle = (
        "  bottle do\n"
        "    rebuild 1\n"
        f'    manifest_sha256 "{_MANIFEST_SHA}"\n'
        f'    sha256 arm64_sequoia: "{bottle_sha}"\n'
        "  end\n\n"
    ) if include_bottle else ""
    return (
        "class GccAT15 < Formula\n"
        '  url "https://ftpmirror.gnu.org/gcc/gcc-15.3.0/gcc-15.3.0.tar.xz"\n'
        f'  sha256 "{_UPSTREAM_SHA}"\n'
        f"{rev_line}\n"
        f"{bottle}"
        "  patch do\n"
        "    on_macos do\n"
        f'      file "{patch_file}"\n'
        "    end\n"
        "  end\n"
        "end\n"
    )


def _write_gcc_prefix(prefix: Path, *, tap_git_head: object, formula_text: str, bottle_sha: str | None) -> None:
    (prefix / ".brew").mkdir(parents=True, exist_ok=True)
    (prefix / ".brew/gcc@15.rb").write_text(formula_text, encoding="utf-8")
    (prefix / "INSTALL_RECEIPT.json").write_text(
        json.dumps({"source": {"tap": "homebrew/core", "tap_git_head": tap_git_head}}),
        encoding="utf-8",
    )
    sbom_path = prefix / "sbom.spdx.json"
    if bottle_sha is None:
        sbom_path.unlink(missing_ok=True)
    else:
        sbom_path.write_text(
            json.dumps({
                "packages": [
                    {
                        "SPDXID": "SPDXRef-Bottle-gcc.40.15",
                        "checksums": [{"algorithm": "SHA256", "checksumValue": bottle_sha}],
                    }
                ]
            }),
            encoding="utf-8",
        )


def _init_core_tap(repo: Path, *, formula_text: str, patch_file: str = "Patches/gcc/gcc-15.3.0.diff") -> str:
    (repo / "Formula/g").mkdir(parents=True, exist_ok=True)
    (repo / "Formula/g/gcc@15.rb").write_text(formula_text, encoding="utf-8")
    patch_path = repo / patch_file
    patch_path.parent.mkdir(parents=True, exist_ok=True)
    patch_path.write_text("--- a/gcc\n+++ b/gcc\n", encoding="utf-8")
    if not (repo / ".git").exists():
        subprocess.run(["git", "init", "-q", str(repo)], check=True)
        subprocess.run(["git", "-C", str(repo), "config", "user.email", "test@example.com"], check=True)
        subprocess.run(["git", "-C", str(repo), "config", "user.name", "Test"], check=True)
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-q", "-m", "update gcc@15"], check=True)
    return subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"], check=True, text=True, capture_output=True
    ).stdout.strip()


def test_parse_formula_provenance_excludes_manifest_sha256():
    prov = parse_formula_provenance(_sample_formula(include_bottle=True))
    assert prov.upstream_sha256 == _UPSTREAM_SHA
    assert prov.revision == 0
    assert prov.patch_files == ("Patches/gcc/gcc-15.3.0.diff",)
    assert prov.bottle_sha256s == frozenset({_BOTTLE_SHA})


def test_verify_gcc_tap_handles_pinned_and_null_receipts(tmp_path):
    origin = tmp_path / "origin"
    head1 = _init_core_tap(origin, formula_text=_sample_formula(include_bottle=True))
    head2 = _init_core_tap(
        origin,
        formula_text=_sample_formula(include_bottle=True, revision=1, bottle_sha=_OTHER_BOTTLE_SHA),
    )
    tap = tmp_path / "homebrew-core"
    subprocess.run(["git", "clone", "-q", "--depth=1", f"file://{origin}", str(tap)], check=True)
    assert subprocess.run(["git", "-C", str(tap), "rev-parse", "HEAD"], check=True, text=True, capture_output=True).stdout.strip() == head2

    gcc_prefix = tmp_path / "gcc"
    # Non-null tap_git_head: fetches and checks out exact tap revision even when local tap is ahead.
    _write_gcc_prefix(
        gcc_prefix,
        tap_git_head=head1,
        formula_text=_sample_formula(include_bottle=False),
        bottle_sha=_BOTTLE_SHA,
    )
    verify_gcc_tap(gcc_prefix, tap)
    assert subprocess.run(["git", "-C", str(tap), "rev-parse", "HEAD"], check=True, text=True, capture_output=True).stdout.strip() == head1

    # Null tap_git_head (API-installed bottle): passes when formula and SBOM bottle SHA match.
    _write_gcc_prefix(
        gcc_prefix,
        tap_git_head=None,
        formula_text=_sample_formula(include_bottle=False),
        bottle_sha=_BOTTLE_SHA,
    )
    verify_gcc_tap(gcc_prefix, tap)

    # Null tap_git_head with wrong bottle SHA (e.g. patch/rebuild changed) fails closed.
    _write_gcc_prefix(
        gcc_prefix,
        tap_git_head=None,
        formula_text=_sample_formula(include_bottle=False),
        bottle_sha=_OTHER_BOTTLE_SHA,
    )
    with pytest.raises(ValueError, match="not listed in homebrew/core formula"):
        verify_gcc_tap(gcc_prefix, tap)

    # Null tap_git_head without SBOM bottle SHA fails closed.
    _write_gcc_prefix(
        gcc_prefix,
        tap_git_head=None,
        formula_text=_sample_formula(include_bottle=False),
        bottle_sha=None,
    )
    with pytest.raises(ValueError, match="no bottle SHA-256"):
        verify_gcc_tap(gcc_prefix, tap)

    # Malformed non-null tap_git_head fails closed.
    _write_gcc_prefix(
        gcc_prefix,
        tap_git_head="not-a-sha",
        formula_text=_sample_formula(include_bottle=False),
        bottle_sha=_BOTTLE_SHA,
    )
    with pytest.raises(ValueError, match="invalid gcc@15 tap_git_head"):
        verify_gcc_tap(gcc_prefix, tap)

    # Mismatching patch file between installed keg and tap fails closed.
    _write_gcc_prefix(
        gcc_prefix,
        tap_git_head=None,
        formula_text=_sample_formula(include_bottle=False, patch_file="Patches/gcc/gcc-15.3.0-other.diff"),
        bottle_sha=_BOTTLE_SHA,
    )
    with pytest.raises(ValueError, match="differs from homebrew/core tap"):
        verify_gcc_tap(gcc_prefix, tap)


def test_build_wheel_macos_strips_brew_home_before_archiving():
    script = (Path(__file__).resolve().parents[1] / "build-wheel-macos.sh").read_text(encoding="utf-8")
    strip_pos = script.index('rm -rf "$gcc_source/.brew_home"')
    tar_pos = script.index("gtar --format=gnu --sort=name")
    assert strip_pos < tar_pos
    assert "COPYFILE_DISABLE=1 LC_ALL=C gtar" in script
