"""Check the generated tables against the retained NIST data."""

import json
import re
import struct
import subprocess
import sys
from itertools import accumulate
from pathlib import Path

ENGINE = Path(__file__).resolve().parents[2] / "engine"


def test_superancillary_tables(tmp_path: Path) -> None:
    rust = tmp_path / "table.rs"
    subprocess.run(
        [
            sys.executable,
            ENGINE / "tools/pcsaft_superancillary_table.py",
            ENGINE / "data/superancillary/pcsaft.json",
            "--rust-out",
            rust,
        ],
        check=True,
    )
    subprocess.run(
        ["rustc", "--edition=2024", "--crate-type", "lib", rust, "--out-dir", tmp_path],
        cwd=ENGINE / "rust",
        check=True,
    )
    module = rust.read_text()
    data = json.loads((ENGINE / "data/superancillary/pcsaft.json").read_bytes())
    groups = [data["Ttilde_crit"], *(group for interval in data["intervals"]
              for phase in ("liquid", "vapor") for group in interval[phase])]
    tables = {
        "segments": [v for group in groups for row in group for v in (row["xmin"], row["xmax"], *row["coef"])],
        "nodes": [v for interval in data["intervals"] for v in interval["wnodes"]],
        "w_edges": data["w_edges"],
        "lower_temperature": data["Ttilde_min_coefficients"],
    }
    for table, expected in tables.items():
        emitted = (
            module.split(f"static {table.upper()}:", 1)[1]
            .split(" = ", 1)[1]
            .split(";", 1)[0]
        )
        actual = re.findall(r"f64::from_bits\(0x([\da-f]{16})\)", emitted)
        assert expected
        assert actual == [
            struct.pack(">d", value).hex() for value in expected
        ]
    indices = module.split("static OFFSETS:", 1)[1].split(" = ", 1)[1]
    assert list(map(int, re.findall(r"\d+", indices))) == list(accumulate(map(len, groups), initial=0))
