"""Generate frozen FeOs 0.10.3 heterosegmented GC-PC-SAFT reference tables (#468 G4).

Run from the repository root with a Python environment providing pinned ``feos==0.10.3``
and ``si_units`` (or pass ``--site-dir`` pointing to unpacked wheel directories).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

COMMIT = "af84e3f9da2fac2d102d449cd07cbbb48237617b"
PACKET_REL = "feos-rehner2023-hetero/1"


def _chain(*names: str) -> tuple[list[str], list[list[int]]]:
    return list(names), [[i, i + 1] for i in range(len(names) - 1)]


DECLARATIONS: dict[str, tuple[list[str], list[list[int]]]] = {
    "hexane": _chain("CH3", "CH2", "CH2", "CH2", "CH2", "CH3"),
    "isobutane": (["CH3", ">CH", "CH3", "CH3"], [[0, 1], [1, 2], [1, 3]]),
    "acetone": _chain("CH3", ">C=O", "CH3"),
    "ethyl-acetate": _chain("CH3", "COO", "CH2", "CH3"),
    "dimethyl-ether": _chain("CH3", "OCH3"),
    "1-propanol": _chain("CH3", "CH2", "CH2", "OH"),
    "propane": _chain("CH3", "CH2", "CH3"),
}

BINARIES: list[tuple[str, str]] = [
    ("1-propanol", "hexane"),
    ("acetone", "hexane"),
    ("ethyl-acetate", "1-propanol"),
]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument("--site-dir", action="append", type=Path, default=[])
    args = parser.parse_args(argv)

    for site in args.site_dir:
        sys.path.insert(0, str(site))

    import feos as f  # type: ignore[import-not-found]
    import numpy as np
    import si_units as u  # type: ignore[import-not-found]

    repo = args.repo_root.resolve()
    packet_dir = repo / "data" / "packets" / PACKET_REL
    params_dir = packet_dir / "parameters"
    dest = repo / "engine" / "tests" / "cases" / "gc-pcsaft"
    dest.mkdir(parents=True, exist_ok=True)

    def load_records(name: str) -> list[dict[str, Any]]:
        return list(json.loads((params_dir / f"{name}.json").read_text(encoding="utf-8"))["records"])

    segments = [f.SegmentRecord.from_json_str(json.dumps(r)) for r in load_records("groups")]
    binaries = [f.BinarySegmentRecord(**r) for r in load_records("binary")]

    def chemical(name: str, groups: list[str], bonds: list[list[int]]) -> Any:
        return f.ChemicalRecord(f.Identifier(name=name), groups, bonds)

    def build_eos(records: list[Any]) -> Any:
        return f.EquationOfState.gc_pcsaft(f.GcParameters.from_segments(records, segments, binaries))

    temperature = 300.0 * u.KELVIN
    mol_m3 = u.MOL / u.METER**3

    bulk: list[dict[str, Any]] = []
    bubbles: list[dict[str, Any]] = []
    pressures: list[dict[str, Any]] = []
    failures: list[list[Any]] = []

    def row_values(state: Any, names: tuple[str, ...], kind: str) -> dict[str, Any]:
        contrib = {k: float(v / (u.JOULE / u.MOL)) for k, v in state.residual_molar_helmholtz_energy_contributions()}
        ln_phi = state.ln_phi()
        return {
            "components": "|".join(names),
            "state": kind,
            "x1": float(state.molefracs[0]),
            "rho": float(state.density / mol_m3),
            "hs": contrib["Hard Sphere"],
            "bond": contrib["Hard Chain"],
            "dispersion": contrib["Dispersion"],
            "association": contrib.get("Association", 0.0),
            "dipole": contrib.get("Dipole", 0.0),
            "Z": float(state.compressibility()),
            "ln_phi_1": float(ln_phi[0]),
            "ln_phi_2": float(ln_phi[1]) if len(names) == 2 else "",
        }

    systems: list[tuple[str, ...]] = [(name,) for name in DECLARATIONS] + list(BINARIES)
    for names in systems:
        eos = build_eos([chemical(name, *DECLARATIONS[name]) for name in names])
        composition = np.array([1.0] if len(names) == 1 else [0.5, 0.5])
        if len(names) == 1 and names[0] in ("propane", "1-propanol"):
            state = f.State(eos, temperature, density=1.5 * mol_m3, composition=composition)
            pcs = {k: float(v / u.PASCAL) for k, v in state.pressure_contributions()}
            pressures.append(
                {
                    "component": names[0],
                    "rho": 1.5,
                    "bond": pcs["Hard Chain"],
                    "dispersion": pcs["Dispersion"],
                }
            )
        if names == ("propane",):
            continue
        for kind, kwargs in (
            ("dilute", {"density": 100.0 * mol_m3}),
            ("liquid", {"pressure": u.BAR, "density_initialization": "liquid"}),
        ):
            try:
                bulk.append(row_values(f.State(eos, temperature, composition=composition, **kwargs), names, kind))
            except Exception as exc:  # noqa: BLE001
                failures.append([list(names), kind, str(exc)])
        if len(names) == 2:
            for x1 in (0.25, 0.5, 0.75):
                try:
                    vle = f.PhaseEquilibrium.bubble_point(eos, temperature, np.array([x1, 1.0 - x1]))
                    bubbles.append(
                        {
                            "components": "|".join(names),
                            "x1": x1,
                            "P": float(vle.vapor.pressure() / u.PASCAL),
                            "y1": float(vle.vapor.molefracs[0]),
                            "y2": float(vle.vapor.molefracs[1]),
                            "rho_l": float(vle.liquid.density / mol_m3),
                            "rho_v": float(vle.vapor.density / mol_m3),
                        }
                    )
                except Exception as exc:  # noqa: BLE001
                    failures.append([list(names), x1, str(exc)])

    cap_rows: list[dict[str, Any]] = [
        {"identifier": name, "molarweight": 50.0, "m": m, "sigma": s, "epsilon_k": eps, "mu": mu}
        for name, m, s, eps, mu in (("short", 1.0, 3.4, 210.0, 1.2), ("long", 4.0, 3.8, 240.0, 1.6))
    ]
    cap_eos = f.EquationOfState.gc_pcsaft(
        f.GcParameters.from_segments(
            [chemical(r["identifier"], [r["identifier"]], []) for r in cap_rows],
            [f.SegmentRecord(**r) for r in cap_rows],
        )
    )
    cap_state = f.State(cap_eos, temperature, density=1000.0 * mol_m3, composition=np.array([0.4, 0.6]))

    _write_csv(dest / "cap.csv", [row_values(cap_state, ("short", "long"), "mixed-cap")])
    _write_csv(dest / "bulk.csv", bulk)
    _write_csv(dest / "bubbles.csv", bubbles)
    _write_csv(dest / "pressure.csv", pressures)

    manifest_path = dest / "manifest.json"
    existing = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else {}
    existing.update(
        feos=f.__version__,
        commit=COMMIT,
        wheel_extension_sha256=_sha256(Path(f.feos.__file__)),
        generator_script=str(Path(__file__).resolve().relative_to(repo)),
        generator_sha256=_sha256(Path(__file__).resolve()),
        packet=PACKET_REL,
        packet_hashes={
            str(path.relative_to(packet_dir)): _sha256(path)
            for path in (packet_dir / "packet.toml", *sorted(params_dir.glob("*.json")))
        },
        temperature_K=300,
        phi=1,
        gas_constant=float(u.RGAS / (u.JOULE / u.MOL / u.KELVIN)),
        units={
            "rho": "mol/m^3",
            "energy": "J/mol",
            "pressure": "Pa",
            "ln_phi": "natural logarithm",
            "Z": "dimensionless",
        },
        declarations={k: [v[0], v[1]] for k, v in DECLARATIONS.items()},
        cap_rows=cap_rows,
        failures=failures,
    )
    manifest_path.write_text(json.dumps(existing, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
