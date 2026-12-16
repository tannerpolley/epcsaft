"""Check the generated tables against the original Meson header."""

import hashlib
import re
import struct
import subprocess
import sys
from pathlib import Path

ENGINE = Path(__file__).resolve().parents[1] / "engine"


def test_superancillary_tables(tmp_path: Path) -> None:
    cpp = tmp_path / "table.hpp"
    rust = tmp_path / "table.rs"
    subprocess.run(
        [
            sys.executable,
            ENGINE / "tools/pcsaft_superancillary_table.py",
            ENGINE / "data/superancillary/pcsaft.json",
            cpp,
            "--rust-out",
            rust,
        ],
        check=True,
    )
    # Meson generates this header at build time. Pin its original LF bytes.
    header = cpp.read_text()
    assert hashlib.sha256(header.encode()).hexdigest() == (
        "f0ceaa32abe435a0ee87fb6d5139e113fb866feb0e2e0046353dac5837016fd5"
    )
    subprocess.run(
        ["rustc", "--edition=2024", "--crate-type", "lib", rust, "--out-dir", tmp_path],
        cwd=ENGINE / "rust",
        check=True,
    )
    module = rust.read_text()
    for table in ("segments", "nodes", "w_edges", "lower_temperature"):
        source = header.split(f"double {table}[]", 1)[1].split("};", 1)[0]
        emitted = (
            module.split(f"static {table.upper()}:", 1)[1]
            .split(" = ", 1)[1]
            .split(";", 1)[0]
        )
        expected = re.findall(r"-?0x[\da-f.]+p[+-]\d+", source)
        actual = re.findall(r"f64::from_bits\(0x([\da-f]{16})\)", emitted)
        assert expected
        assert actual == [
            struct.pack(">d", float.fromhex(value)).hex() for value in expected
        ]
    offsets = header.split("offsets[] = {", 1)[1].split("}", 1)[0]
    indices = module.split("static OFFSETS:", 1)[1].split(" = ", 1)[1]
    assert re.findall(r"\d+", indices) == offsets.split(",")
