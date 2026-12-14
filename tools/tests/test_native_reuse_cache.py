"""Verify per-TU libclang disk caching and per-layer classification TSV ledgers."""

from __future__ import annotations

import csv
import ctypes.util
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import native_exports
import native_reuse

CLANG_READY = bool(shutil.which("clang++-18") and ctypes.util.find_library("clang-18"))
needs_clang = pytest.mark.skipif(not CLANG_READY, reason="requires Clang and libclang 18")


def _make_repo(root: Path, build: Path | None = None) -> tuple[Path, Path, dict[str, Path]]:
    native = root / "engine/native"
    (native / "core").mkdir(parents=True)
    (native / "properties").mkdir(parents=True)
    build_dir = build or (root / "build/shared")
    build_dir.mkdir(parents=True, exist_ok=True)
    ext_inc = root / ".venv/include"
    ext_inc.mkdir(parents=True, exist_ok=True)

    base_hpp = native / "core/base.hpp"
    base_hpp.write_text("#pragma once\nnamespace epcsaft { struct State { double p; }; }\n")

    mid_hpp = native / "properties/mid.hpp"
    mid_hpp.write_text('#pragma once\n#include "../core/base.hpp"\n')

    gen_hpp = build_dir / "generated_table.hpp"
    gen_hpp.write_text("#pragma once\ninline constexpr int TABLE_VER = 1;\n")

    venv_hpp = ext_inc / "ext_helper.hpp"
    venv_hpp.write_text("#pragma once\ninline constexpr int EXT_VER = 1;\n")

    tu_a = native / "core/a.cpp"
    tu_a.write_text(
        '#include "base.hpp"\n'
        '#include "generated_table.hpp"\n'
        '#include <ext_helper.hpp>\n'
        "namespace epcsaft { void read_a(const State&) {} }\n"
    )

    tu_b = native / "properties/b.cpp"
    tu_b.write_text(
        '#include "mid.hpp"\n'
        "namespace epcsaft { void read_b(const State&) {} }\n"
    )

    tu_c = native / "core/c.cpp"
    tu_c.write_text("namespace epcsaft { int plain() { return 0; } }\n")

    files = {
        "base_hpp": base_hpp,
        "mid_hpp": mid_hpp,
        "gen_hpp": gen_hpp,
        "venv_hpp": venv_hpp,
        "tu_a": tu_a,
        "tu_b": tu_b,
        "tu_c": tu_c,
    }
    return native, build_dir, files


def _commands_for(root: Path, build_dir: Path, files: dict[str, Path], extra_flags: tuple[str, ...] = ()):
    common = (
        "-std=c++20",
        f"-I{build_dir}",
        f"-isystem{root / '.venv/include'}",
        *extra_flags,
    )
    return [
        (build_dir, files["tu_a"], common),
        (build_dir, files["tu_b"], common),
        (build_dir, files["tu_c"], common),
    ]


@needs_clang
def test_cold_and_warm_scan_and_invalidation(tmp_path, monkeypatch):
    cache_dir = tmp_path / "cache"
    monkeypatch.setenv("EPCSAFT_NATIVE_REUSE_CACHE", str(cache_dir))

    repo = tmp_path / "repo"
    _, build_dir, files = _make_repo(repo)
    commands = _commands_for(repo, build_dir, files)

    parsed: list[Path] = []
    real_extract_unit = native_reuse.extract_unit

    def spy_extract_unit(root, resource, overlays, exported_readers, track_inclusions, command):
        parsed.append(command[1])
        return real_extract_unit(root, resource, overlays, exported_readers, track_inclusions, command)

    monkeypatch.setattr(native_reuse, "extract_unit", spy_extract_unit)

    # Cold scan parses all 3 TUs and populates cache.
    cold_sites = native_reuse.scan(repo, commands, jobs=1)
    assert parsed == [files["tu_a"], files["tu_b"], files["tu_c"]]
    assert len(list(cache_dir.glob("*.pkl"))) == 3
    parsed.clear()

    # Warm scan hits cache for all 3 TUs (0 parses) and returns identical Sites.
    warm_sites = native_reuse.scan(repo, commands, jobs=1)
    assert parsed == []
    assert warm_sites == cold_sites

    # Corrupting one cache entry triggers a clean miss and reparse without crashing.
    first_pkl = min(cache_dir.glob("*.pkl"))
    first_pkl.write_bytes(b"truncated-corrupt-pickle")
    recovered_sites = native_reuse.scan(repo, commands, jobs=1)
    assert len(parsed) == 1
    assert recovered_sites == cold_sites
    parsed.clear()

    # (a) TU .cpp edit invalidates only that TU.
    files["tu_a"].write_text(
        files["tu_a"].read_text() + "namespace epcsaft { void read_a2(const State&) {} }\n"
    )
    sites_after_cpp = native_reuse.scan(repo, commands, jobs=1)
    assert parsed == [files["tu_a"]]
    assert len(sites_after_cpp) == len(cold_sites) + 1
    parsed.clear()

    # Repeat warm scan after edit: 0 parses.
    assert native_reuse.scan(repo, commands, jobs=1) == sites_after_cpp
    assert parsed == []

    # (b1) Directly included header edit (mid.hpp -> only tu_b reparses).
    files["mid_hpp"].write_text(
        files["mid_hpp"].read_text() + "namespace epcsaft { void read_mid(const State&); }\n"
    )
    sites_after_mid = native_reuse.scan(repo, commands, jobs=1)
    assert parsed == [files["tu_b"]]
    assert any("read_mid" in s.owner for s in sites_after_mid)
    parsed.clear()

    # (b2) Transitively included header edit (base.hpp -> tu_a direct and tu_b transitive reparse; tu_c stays cached).
    files["base_hpp"].write_text(
        "#pragma once\n"
        "namespace epcsaft { struct State { double p; int tag; }; void read_base(const State&); }\n"
    )
    sites_after_base = native_reuse.scan(repo, commands, jobs=1)
    assert parsed == [files["tu_a"], files["tu_b"]]
    assert any("read_base" in s.owner for s in sites_after_base)
    parsed.clear()

    # (c) Compile flag change invalidates TUs whose flags changed.
    flagged_commands = _commands_for(repo, build_dir, files, extra_flags=("-DEXTRA_FLAG=1",))
    sites_flagged = native_reuse.scan(repo, flagged_commands, jobs=1)
    assert parsed == [files["tu_a"], files["tu_b"], files["tu_c"]]
    assert sites_flagged == sites_after_base
    parsed.clear()

    # (d) exported_readers change invalidates cache key and reparses.
    class FakeExports:
        def __init__(self, readers):
            self.readers = set(readers)
            self.merged = []

        def merge(self, command, unit):
            self.merged.append((command[1].name, dict(unit.export_owners)))

    exp1 = FakeExports({"epcsaft::read_a"})
    native_reuse.scan(repo, flagged_commands, exports=exp1, jobs=1)
    assert parsed == [files["tu_a"], files["tu_b"], files["tu_c"]]
    assert any(owners for name, owners in exp1.merged if name == "a.cpp")
    parsed.clear()

    # Warm hit with identical exported_readers preserves export_owners without reparsing.
    exp1_warm = FakeExports({"epcsaft::read_a"})
    native_reuse.scan(repo, flagged_commands, exports=exp1_warm, jobs=1)
    assert parsed == []
    assert exp1_warm.merged == exp1.merged

    # Changing exported_readers triggers reparse.
    exp2 = FakeExports({"epcsaft::read_a", "epcsaft::read_b"})
    native_reuse.scan(repo, flagged_commands, exports=exp2, jobs=1)
    assert parsed == [files["tu_a"], files["tu_b"], files["tu_c"]]
    assert any(owners for name, owners in exp2.merged if name == "b.cpp")
    parsed.clear()

    # Overlays bypass disk cache completely (neither hits nor pollutes).
    overlay = {files["tu_c"]: b"namespace epcsaft { struct State {}; void read_overlay(const State&); }\n"}
    before_pkls = {p.name: p.stat().st_mtime_ns for p in cache_dir.glob("*.pkl")}
    overlay_sites = native_reuse.scan(repo, flagged_commands, overlays=overlay, jobs=1)
    assert parsed == [files["tu_a"], files["tu_b"], files["tu_c"]]
    assert any("read_overlay" in s.owner for s in overlay_sites)
    assert {p.name: p.stat().st_mtime_ns for p in cache_dir.glob("*.pkl")} == before_pkls
    parsed.clear()

    # Disabling cache via EPCSAFT_NATIVE_REUSE_CACHE=off forces fresh parse.
    monkeypatch.setenv("EPCSAFT_NATIVE_REUSE_CACHE", "off")
    native_reuse.scan(repo, flagged_commands, jobs=1)
    assert parsed == [files["tu_a"], files["tu_b"], files["tu_c"]]


@needs_clang
def test_cross_worktree_cache_sharing_and_template_export_restore(tmp_path, monkeypatch):
    cache_dir = tmp_path / "shared-cache"
    monkeypatch.setenv("EPCSAFT_NATIVE_REUSE_CACHE", str(cache_dir))

    wt1 = tmp_path / "worktree_alpha/epcsaft"
    wt2 = tmp_path / "worktree_beta/epcsaft"
    _, build1, files1 = _make_repo(wt1)
    _, build2, files2 = _make_repo(wt2)

    # Add an exported function template to exercise export_templates path relativization across worktrees.
    tpl_code = (
        '#include "base.hpp"\n'
        "namespace epcsaft {\n"
        "template<class T> void tpl_reader(const State&, T) {}\n"
        "template void tpl_reader(const State&, int);\n"
        "}\n"
    )
    files1["tu_a"].write_text(tpl_code)
    files2["tu_a"].write_text(tpl_code)

    cmds1 = _commands_for(wt1, build1, files1)
    cmds2 = _commands_for(wt2, build2, files2)

    image2 = wt2 / "libtest.so"
    subprocess.run(
        ["clang++-18", "-shared", "-fPIC", "-std=c++20", str(files2["tu_a"]), "-o", str(image2)],
        check=True,
    )

    parsed: list[Path] = []
    real_extract_unit = native_reuse.extract_unit

    def spy_extract_unit(root, resource, overlays, exported_readers, track_inclusions, command):
        parsed.append(command[1])
        return real_extract_unit(root, resource, overlays, exported_readers, track_inclusions, command)

    monkeypatch.setattr(native_reuse, "extract_unit", spy_extract_unit)

    # Cold scan in worktree 1 populates cache.
    sites1 = native_reuse.scan(wt1, cmds1, jobs=1)
    assert len(parsed) == 3
    parsed.clear()

    # Second worktree at a completely different root path hits shared cache with 0 reparses!
    sites2 = native_reuse.scan(wt2, cmds2, jobs=1)
    assert parsed == []
    assert sites2 == sites1

    # Now test cross-worktree cache hit with NativeExports template resolution!
    ledger_dir = wt2 / "classifications"
    native_reuse.classify(ledger_dir, sites2, update=True)
    for tsv in ledger_dir.glob("*.tsv"):
        rows = list(csv.reader(tsv.open(newline=""), delimiter="\t"))
        with tsv.open("w", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(rows[0])
            for row in rows[1:]:
                writer.writerow((*row[:4], "confined", "test confined reader"))

    exports1 = native_exports.NativeExports(image2, ledger_dir)
    native_reuse.scan(wt1, cmds1, exports=exports1, jobs=1)
    assert len(parsed) == 3
    parsed.clear()

    exports2 = native_exports.NativeExports(image2, ledger_dir)
    native_reuse.scan(wt2, cmds2, exports=exports2, jobs=1)
    assert parsed == []
    findings = exports2.findings()
    assert any("exported confined reader:" in f and "tpl_reader" in f for f in findings), findings


def test_per_layer_ledger_split_and_single_file_compat(tmp_path):
    sites = [
        native_reuse.Site("reader", "epcsaft::core_fn [void (const epcsaft::State &)]", "parameter 1: const epcsaft::State &", "core/a.hpp", 10),
        native_reuse.Site("reader", "epcsaft::eq_fn [void (const epcsaft::State &)]", "parameter 1: const epcsaft::State &", "equilibrium/b.cpp", 20),
        # Multi-layer key: appears in both regression and properties -> must assign to properties (lower rank in ARCHITECTURE.yaml).
        native_reuse.Site("member", "epcsaft::SharedOwner", "state: epcsaft::State", "regression/r.hpp", 5),
        native_reuse.Site("member", "epcsaft::SharedOwner", "state: epcsaft::State", "properties/p.hpp", 8),
    ]

    # 1. Single-file backward compatibility (including flat paths without layer prefix).
    flat_site = native_reuse.Site("reader", "epcsaft::flat [void (const epcsaft::State &)]", "parameter 1: const epcsaft::State &", "flat.cpp", 1)
    single_tsv = tmp_path / "single.tsv"
    native_reuse.classify(single_tsv, [flat_site], update=True)
    with single_tsv.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(native_reuse.LEDGER_COLUMNS)
        writer.writerow((*flat_site.key, 1, "confined", "single-file check"))
    assert native_reuse.classify(single_tsv, [flat_site]) == []
    assert len(native_reuse.ledger_rows(single_tsv)) == 1

    # 2. Directory update=True creates per-layer TSVs, assigns multi-layer key to lowest layer, and removes obsolete TSVs.
    ledger_dir = tmp_path / "classifications"
    ledger_dir.mkdir()
    obsolete = ledger_dir / "bindings.tsv"
    with obsolete.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(native_reuse.LEDGER_COLUMNS)
        writer.writerow(("reader", "epcsaft::old", "parameter 1: int", 1, "confined", "obsolete"))

    native_reuse.classify(ledger_dir, sites, update=True)
    assert not obsolete.exists()
    assert sorted(p.name for p in ledger_dir.glob("*.tsv")) == ["core.tsv", "equilibrium.tsv", "properties.tsv"]

    # Populate valid dispositions and reasons, then re-run update=True to confirm preservation.
    for tsv in sorted(ledger_dir.glob("*.tsv")):
        rows = list(csv.reader(tsv.open(newline=""), delimiter="\t"))
        with tsv.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(rows[0])
            for row in rows[1:]:
                writer.writerow((*row[:4], "confined", f"owned by {tsv.stem}"))

    assert native_reuse.classify(ledger_dir, sites) == []
    assert native_reuse.classify(ledger_dir, sites, update=True) == []
    loaded = native_reuse.ledger_rows(ledger_dir)
    assert len(loaded) == 3
    assert loaded[("member", "epcsaft::SharedOwner", "state: epcsaft::State")] == ("2", "confined", "owned by properties")

    # 3. Reject wrong-layer placement when checking (update=False).
    eq_tsv = ledger_dir / "equilibrium.tsv"
    core_tsv = ledger_dir / "core.tsv"
    eq_rows = list(csv.reader(eq_tsv.open(newline=""), delimiter="\t"))
    moved_row = eq_rows[1]
    eq_tsv.unlink()
    with core_tsv.open("a", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(moved_row)

    errors = native_reuse.classify(ledger_dir, sites)
    assert len(errors) == 1 and errors[0].startswith("wrong layer file:"), errors
    assert "core.tsv != equilibrium.tsv" in errors[0]

    # Running update=True heals wrong-layer placement automatically.
    assert native_reuse.classify(ledger_dir, sites, update=True) == []
    assert native_reuse.classify(ledger_dir, sites) == []

    # 4. Reject duplicate keys across different layer TSV files.
    with (ledger_dir / "equilibrium.tsv").open("a", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow((*sites[0].key, 1, "confined", "duplicate across files"))
    with pytest.raises(ValueError, match="malformed or duplicate classification"):
        native_reuse.ledger_rows(ledger_dir)
