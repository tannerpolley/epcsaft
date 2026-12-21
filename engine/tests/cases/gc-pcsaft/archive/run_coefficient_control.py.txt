"""Reproduce the controlled FeOs universal-coefficient and Debye diagnostic (#468 A6).

Compiles ``coefficient_control_probe.cpp`` in a temporary directory against three copies
of the native headers: baseline Engine tables, FeOs 0.10.3 extended dispersion/dipole
tables, and FeOs tables plus the ``1e-19`` J*A^3/D^2 Debye factor. Production headers
are never modified.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import subprocess
import sys
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any

COMMIT = "af84e3f9da2fac2d102d449cd07cbbb48237617b"
FEOS_RAW = f"https://raw.githubusercontent.com/feos-org/feos/{COMMIT}/crates/feos/src/gc_pcsaft/eos"


def _load_feos_source(filename: str, source_dir: Path | None) -> str:
    if source_dir is not None:
        return (source_dir / filename).read_text(encoding="utf-8")
    with urllib.request.urlopen(f"{FEOS_RAW}/{filename}") as response:  # noqa: S310
        return bytes(response.read()).decode("utf-8")


def _write_variant_header(
    contributions: Path,
    out_header: Path,
    *,
    dispersion_rs: str | None,
    polar_rs: str | None,
    match_debye: bool,
) -> None:
    multipole = (contributions / "multipole.hpp").read_text(encoding="utf-8")
    helmholtz = (contributions / "helmholtz.hpp").read_text(encoding="utf-8")
    if dispersion_rs is not None and polar_rs is not None:
        for key in ("A0", "A1", "A2", "B0", "B1", "B2"):
            match = re.search(rf"const {key}.*?= \[(.*?)\];", dispersion_rs, re.S)
            if match is None:
                raise RuntimeError(f"missing {key} table in FeOs dispersion.rs")
            body = match.group(1)
            helmholtz = re.sub(
                rf"(double, 7> {key} = \{{).*?\}};",
                rf"\g<1>{body}}};",
                helmholtz,
                flags=re.S,
            )
        for key in "ABC":
            match = re.search(rf"const {key}D: .*?= \[(.*?)\];", polar_rs, re.S)
            if match is None:
                raise RuntimeError(f"missing {key}D table in FeOs polar.rs")
            body = match.group(1).replace("0.0; 3", "0.,0.,0.")
            raw = [[cell.strip() for cell in row.split(",")] for row in re.findall(r"\[([^]]+)\]", body)]
            if len(raw) == 4:
                raw.append(["0."] * 3)
            table = ",\n".join("{" + ",".join(col) + "}" for col in zip(*raw, strict=True))
            multipole = re.sub(
                rf"(DIPOLE_{key} = \{{\{{).*?\}}\}};",
                rf"\g<1>{table}}}}};",
                multipole,
                flags=re.S,
            )
    if match_debye:
        multipole = multipole.replace("Fixed(DEBYE_SQUARED_J_ANGSTROM3)", "Fixed(1e-19)")
    helmholtz = helmholtz.replace('#include "contributions/multipole.hpp"', multipole)
    out_header.write_text(helmholtz, encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument("--feos-source-dir", type=Path, default=None)
    parser.add_argument("--cxx", default="c++")
    args = parser.parse_args(argv)

    repo = args.repo_root.resolve()
    sys.path.insert(0, str(repo))
    from data.tools.estimate_gc_pcsaft import estimate_parameters  # type: ignore[import-not-found]
    from epcsaft import Mixture, Parameters, Pure

    cases_dir = repo / "engine" / "tests" / "cases" / "gc-pcsaft"
    manifest = json.loads((cases_dir / "manifest.json").read_text(encoding="utf-8"))
    table = manifest["packet"].split("/")[0]
    declarations: dict[str, Any] = manifest["declarations"]
    bulk_rows = list(csv.DictReader((cases_dir / "bulk.csv").open(encoding="utf-8")))

    def build_doc(names: list[str]) -> dict[str, Any]:
        specs: dict[str, Any] = {}
        for name in names:
            groups, edges = declarations[name]
            counts = Counter(groups)
            order = list(counts)
            bonds = Counter(tuple(sorted((groups[i], groups[j]), key=order.index)) for i, j in edges)
            specs[name] = {
                "group_counts": dict(counts),
                "bonds": [[a, b, n] for (a, b), n in bonds.items()],
                "phi": 1,
            }
        return dict(estimate_parameters(table, "rehner2023", specs, root=repo / "data"))

    payload_lines: list[str] = []
    for row in bulk_rows:
        names = row["components"].split("|")
        doc = build_doc(names)
        groups = doc["groups"]
        x = [float(row["x1"])] if len(names) == 1 else [0.5, 0.5]
        payload_lines.append(" ".join(map(str, [len(names), len(groups["rows"]), row["rho"], *x])))
        for entry in groups["rows"]:
            payload_lines.append(
                " ".join(
                    map(
                        str,
                        [
                            names.index(entry["component_id"]),
                            entry["m"],
                            entry["sigma_angstrom"],
                            entry["epsilon_over_k"],
                            entry["dipole_debye"],
                        ],
                    )
                )
            )
        payload_lines.append(" ".join(str(pair["k_ij"]) for pair in groups["pairs"]))
    stdin_text = "\n".join(payload_lines) + "\n"

    dispersion_rs = _load_feos_source("dispersion.rs", args.feos_source_dir)
    polar_rs = _load_feos_source("polar.rs", args.feos_source_dir)
    probe_cpp = Path(__file__).with_name("coefficient_control_probe.cpp")
    native_dir = repo / "engine" / "native"

    with tempfile.TemporaryDirectory(prefix="epcsaft-gc-control-") as tmp:
        work = Path(tmp)
        outputs: dict[str, list[list[float]]] = {}
        for label, use_feos, match_debye in (
            ("engine", False, False),
            ("long", True, False),
            ("matched", True, True),
        ):
            variant_dir = work / label
            variant_dir.mkdir()
            _write_variant_header(
                native_dir / "contributions",
                variant_dir / "control_helmholtz.hpp",
                dispersion_rs=dispersion_rs if use_feos else None,
                polar_rs=polar_rs if use_feos else None,
                match_debye=match_debye,
            )
            exe = variant_dir / "probe"
            subprocess.run(
                [args.cxx, "-std=c++20", "-O2", f"-I{variant_dir}", f"-I{native_dir}", str(probe_cpp), "-o", str(exe)],
                check=True,
            )
            text = subprocess.check_output([str(exe)], input=stdin_text, text=True)
            outputs[label] = [[float(tok) for tok in line.split()] for line in text.splitlines()]

    results: list[dict[str, Any]] = []
    for row, base, long_vals, matched_vals in zip(
        bulk_rows, outputs["engine"], outputs["long"], outputs["matched"], strict=True
    ):
        names = row["components"].split("|")
        x = [1.0] if len(names) == 1 else [0.5, 0.5]
        params = Parameters.from_mapping(build_doc(names))
        eos_model: Pure | Mixture = Pure(params) if len(names) == 1 else Mixture(params)
        state = eos_model.state(300.0, rho=float(row["rho"]), x=x)
        z_base = state.compressibility_factor
        assert state.log_fugacity_coefficient is not None
        out: dict[str, Any] = {"components": row["components"], "state": row["state"]}
        for label, vals in (("engine", base), ("long", long_vals), ("matched", matched_vals)):
            z_variant = z_base + sum(vals[:2]) - sum(base[:2])
            out[f"{label}_Z"] = z_variant
            for idx, ln_phi in enumerate(state.log_fugacity_coefficient):
                assert ln_phi is not None
                out[f"{label}_ln_phi_{idx + 1}"] = ln_phi + vals[idx + 2] - base[idx + 2] - math.log(z_variant / z_base)
            out.setdefault(f"{label}_ln_phi_2", "")
        out["dZ_dispersion"] = long_vals[0] - base[0]
        out["dZ_dipole"] = long_vals[1] - base[1]
        out["dZ_debye"] = matched_vals[1] - long_vals[1]
        results.append(out)

    with (cases_dir / "coefficient-control.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
