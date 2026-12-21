"""Compile the retained PC-SAFT source data to bit-exact Rust arrays; no evaluation logic."""

import argparse
import json
import struct
import subprocess
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("source", type=Path)
parser.add_argument("--rust-out", type=Path, required=True)
args = parser.parse_args()

doc = json.loads(args.source.read_text())
assert len(doc["intervals"]) == 10 and len(doc["w_edges"]) == 11
assert len(doc["Ttilde_crit"]) == 11
assert len(doc["Ttilde_min_coefficients"]) == 2
assert doc["w_edges"][0] == 1 / 64 and doc["w_edges"][-1] == 1.0
assert all(a < b for a, b in zip(doc["w_edges"], doc["w_edges"][1:]))
segments: list[list[float]] = []
offsets = []
nodes = []


def collection(values, lower, upper):
    assert values[0]["xmin"] == lower and values[-1]["xmax"] == upper
    assert all(a["xmax"] == b["xmin"] for a, b in zip(values, values[1:]))
    assert all(len(v["coef"]) == 17 and v["xmin"] < v["xmax"] for v in values)
    offsets.append(len(segments))
    segments.extend([[v["xmin"], v["xmax"], *v["coef"]] for v in values])


assert doc["Ttilde_crit"][0]["xmin"] <= 1 / 64
collection(doc["Ttilde_crit"], doc["Ttilde_crit"][0]["xmin"], 1.0)
for i, interval in enumerate(doc["intervals"]):
    assert interval["wnodes"][0] == doc["w_edges"][i + 1]
    assert interval["wnodes"][-1] == doc["w_edges"][i]
    assert all(a > b for a, b in zip(interval["wnodes"], interval["wnodes"][1:]))
    assert len(interval["wnodes"]) == 17
    nodes.append(interval["wnodes"])
    for phase in ("liquid", "vapor"):
        assert len(interval[phase]) == 17
        for values in interval[phase]:
            collection(values, 0.0, 1.0)
offsets.append(len(segments))


def rust_array(name: str, rows: list[list[float]]) -> str:
    lines = [f"pub static {name.upper()}: [[f64; {len(rows[0])}]; {len(rows)}] = ["]
    for row in rows:
        lines.append("    [")
        lines.extend(
            f"        f64::from_bits(0x{struct.pack('>d', v).hex()})," for v in row
        )
        lines.append("    ],")
    return "\n".join(lines) + "\n];\n"


notice = "// Generated from engine/data/superancillary/pcsaft.json; NIST notice accompanies that file.\n"
tables = {
    "segments": segments,
    "nodes": nodes,
    "w_edges": [doc["w_edges"]],
    "lower_temperature": [doc["Ttilde_min_coefficients"]],
}
text = notice + "#![forbid(unsafe_code)]\n\n"
text += "".join(rust_array(name, rows) for name, rows in tables.items())
text += f"pub static OFFSETS: [usize; {len(offsets)}] = [\n"
text += ", ".join(map(str, offsets)) + ","
args.rust_out.write_text(text + "\n];\n")
subprocess.run(
    ["rustfmt", "--edition", "2024", args.rust_out.resolve()],
    check=True,
    cwd=Path(__file__).resolve().parents[1] / "rust",
)
