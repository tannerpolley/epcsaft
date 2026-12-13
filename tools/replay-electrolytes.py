"""Local #474 replay. See replay-electrolytes.md for the private input contract."""

import argparse
import csv
import json
import math
import runpy
import sys
import tomllib
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import epcsaft
from epcsaft import Mixture, Parameters, _core
from epcsaft import equilibrium as eq
from epcsaft.parameters import parameter_document

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "data/tools"))
from validate_packets import packet_fingerprint, sha256

REFIT = "held-2014-nacl-temperature-refit/1"
HELD = "held-2014-strategy2/2"
PRESSURE = 100000.0
LINE_LIMIT = 0.005  # Held reproduction, notebook.qmd, Tolerances
SOLVED = 1e-10  # CODING_STANDARDS.md, same-Engine equivalence


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def reference(model, temperature):
    return model.reference(
        temperature, PRESSURE, solvent_fractions=(1, 0, 0), ions=model.component_ids[1:], stoichiometry=(1, 1)
    )


def refit(packets, fit, ppb, retained, salt_mass, output):
    components = ("water", "sodium-cation", "chloride-anion")
    mixture = Mixture(Parameters.from_packets(packets, [(REFIT, components)]))
    water = 1 / mixture.parameters.molar_masses[0]  # mol per kg of water
    source = {(float(r["temperature_K"]), float(r["molality_mol_kg"])): r for r in read_csv(ppb)}
    history = [json.loads(line) for line in retained.read_text().splitlines()]
    previous = {
        (r["temperature_K"], r["molality_mol_kg"]): r["calculated"]
        for r in history
        if r["quantity"] == "activity" and r["role"] in ("training", "holdout")
    }
    densities = {
        (r["temperature_K"], r["molality_mol_kg"]): r["refit_kg_m3"] / 1000
        for r in history
        if r["quantity"] == "density"
    }
    rows = []
    references = {}
    for r in read_csv(fit):
        t, m = float(r["temperature_K"]), float(r["molality_mol_kg"])
        if t not in references:
            references[t] = reference(mixture, t)
        activity = references[t].activity(m)
        feed = eq.Molalities(dict.fromkeys(components[1:], m), solvent=["water"], solvent_mass_kg=1.0)
        x = eq.feed_composition(mixture, feed)
        state = mixture.state(t, P=PRESSURE, x=x, phase="liquid")
        density = state.molar_density * (1 + m * salt_mass) / (water + 2 * m) / 1000
        gamma = activity.mean_ionic_molality_scale
        table = source[t, m]
        rows.append(
            {
                "role": r["role"],
                "temperature_K": t,
                "molality_mol_kg": m,
                "gamma": gamma,
                "gamma_fit": float(r["gamma_pm_m"]),
                "gamma_ppb": float(table["gamma_pm_m"]),
                "phi": activity.osmotic_coefficient,
                "phi_ppb": float(table["phi_1"]),
                "rho_g_cm3": density,
                "rho_g_cm3_ppb": float(table["rho_g_per_cm3"]),
                "gamma_retained": previous[t, m],
                "rho_g_cm3_retained": densities.get((t, m)),
                "pressure_residual_Pa": state.pressure - PRESSURE,
                "exceeded_domains": " ".join(
                    f"{v.domain_id}/{v.variable}={v.value} {v.side} {v.bound}" for v in state.domain_violations or []
                ),
            }
        )
    write_csv(output / "refit.csv", rows)
    checks = [r for r in rows if r["rho_g_cm3_retained"] is not None]
    summary = {
        "fit_table_differences": sum(r["gamma_fit"] != r["gamma_ppb"] for r in rows),
        "density_checks": len(checks),
        "density_equivalent": len(checks) == 3 and all(
            math.isclose(r["rho_g_cm3"], r["rho_g_cm3_retained"], rel_tol=SOLVED) for r in checks
        ),
    }
    for role in ("training", "holdout"):
        group = [r for r in rows if r["role"] == role]
        metrics = summary[role] = {"rows": len(group)}
        for key, target in (
            ("gamma", "gamma_fit"),
            ("gamma", "gamma_ppb"),
            ("phi", "phi_ppb"),
            ("rho_g_cm3", "rho_g_cm3_ppb"),
        ):
            metrics[target] = {
                "mard_percent": 100 * fmean(abs(r[key] / r[target] - 1) for r in group),
                "max_abs": max(abs(r[key] - r[target]) for r in group),
            }
        metrics["max_abs_gamma_vs_retained"] = max(abs(r["gamma"] - r["gamma_retained"]) for r in group)
        metrics["gamma_equivalent"] = all(
            math.isclose(r["gamma"], r["gamma_retained"], rel_tol=SOLVED) for r in group
        )
    return summary


def figure_two(packets, lines, dielectric, model, output):
    series = defaultdict(list)
    for row in read_csv(lines):
        if row["figure"] == "figure-2":
            series[row["series"]].append(row)
    rows, summary = [], {}
    for name, points in series.items():
        salt, temperature, _ = name.split()
        t = float(temperature)
        ion = {"KCl": "K+", "NaCl": "Na+"}[salt]
        cation = model["IONS"][ion]["component_id"]
        k = model["water_ion_kij"](ion, t)
        components = ("water", cation, "chloride-anion")
        doc = parameter_document(packets, [(HELD, components)], k_ij={(cation, "water"): k})
        water = next(c for c in doc["correlations"] if c["family"] == "relative_permittivity")
        water["constant"]["value"]["magnitude"] = dielectric[temperature]
        ref = reference(Mixture(Parameters.from_mapping(doc)), t)
        group = []
        for point in points:
            m = float(point["molality_mol_kg"])
            phi = ref.activity(m).osmotic_coefficient
            line = float(point["osmotic_paper_line"])
            retained = float(point["osmotic_engine"])
            group.append(
                {
                    "salt": salt,
                    "temperature_K": t,
                    "molality_mol_kg": m,
                    "phi": phi,
                    "phi_line": line,
                    "delta_phi": phi - line,
                    "phi_retained": retained,
                    "within_limit": abs(phi - line) <= LINE_LIMIT,
                }
            )
        rows.extend(group)
        worst = max(group, key=lambda r: abs(r["delta_phi"]))
        summary[name] = {
            "rows": len(group),
            "water_permittivity": dielectric[temperature],
            "k_ion_water": k,
            "max_abs": abs(worst["delta_phi"]),
            "worst_molality_mol_kg": worst["molality_mol_kg"],
            "misses": sum(not r["within_limit"] for r in group),
            "max_abs_vs_retained": max(abs(r["phi"] - r["phi_retained"]) for r in group),
            "phi_equivalent": all(math.isclose(r["phi"], r["phi_retained"], rel_tol=SOLVED) for r in group),
        }
        if salt == "KCl":
            # Archer Table 7 is a separate comparison outside the digitized line grid.
            summary[name]["phi_at_1_mol_kg"] = ref.activity(1.0).osmotic_coefficient
    write_csv(output / "figure-2.csv", rows)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("packets", "validation", "ppb", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    locks = json.loads((ROOT / "data/packet-locks.json").read_text())["packets"]
    fingerprints = {}
    for packet in (REFIT, HELD):
        fingerprints[packet] = packet_fingerprint(args.packets / packet)
        lock = next(r for r in locks if r["packet_path"] == "data/packets/" + packet)
        if fingerprints[packet] != lock["packet_fingerprint"]:
            raise ValueError(f"{packet}: packet lock mismatch")

    origin = tomllib.loads((args.packets / REFIT / "provenance/source-origin.toml").read_text())
    a8 = next(r for r in origin["sources"] if r["source_id"] == "pitzer-peiper-busey-1984-table-a8")
    paths = args.validation / "validation_paths.py"
    paths_sha = "7128320aed814a15948311e4a1597d6e11cd528081c83605395a0ae315a242f2"
    if sha256(paths) != paths_sha:
        raise ValueError(f"{paths}: input SHA-256 mismatch")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(args.validation))
    from validation_paths import pinned_source

    fit = pinned_source(a8["retained_path"])
    solubility = args.validation / "benchmarks/2026-nacl-solubility/scripts/run.py"
    retained = args.validation / "benchmarks/2026-nacl-solubility/results/sodium-water-law/comparison.jsonl"
    held = args.validation / "fits/2014-held"
    lines = held / "results/figure-line-comparison.csv"
    identity = held / "results/run-identity.json"
    declaration = held / "scripts/model.py"
    inputs = {
        fit: a8["sha256"],
        args.ppb: "89a0fec7e8bb10342518244d487c7a1a8259a4c49118818817ab1daa84a5c390",
        retained: "c82e98e1c74a50dcc4bb041141373b11640faad297195a23e0f461d9d4c31836",
        lines: "0e2edadb07ba7b7d1f543ac36ecf73aca1bb3c15cb1b32076f952abc22a1543a",
        identity: "17412abead1e5b4d33ce0a73702624a6382a05d4ef50e8758e0731306e794d17",
        declaration: "aaf70fb519b97b047db4d4b379de14084506e7bfff61dfcf1d812a08376032b4",
        held / "inputs/held-2014-ions.csv": "0c26e2b2b16df070c050e117a9fbdddbeb4771075f0fbff332d9b6e4f374dbea",
        held / "inputs/held-2014-table-1.csv": "6b5a0610dfa9b2cb422635269afbb24232a239d762ef9c771299ea9bc79a6463",
        held / "inputs/held-2014-table-3.csv": "ffefe72590bcfbe31e309c1ed587f89bb5dcc7adeac18249e67433ee816b6a6e",
        held / "inputs/held-2014-table-4.csv": "d859f7aeffb8a528b10dbbce5b68b3efffc13a38115324c828140bad6db338f0",
        solubility: "afc34315144a29bf78960ee796e7d7c19a0433fb906b94b930ec0077e52287a3",
    }
    for path, digest in inputs.items():
        if sha256(path) != digest:
            raise ValueError(f"{path}: input SHA-256 mismatch")
    inputs[paths] = paths_sha
    salt_mass = runpy.run_path(str(solubility))["MS"]
    model = runpy.run_path(str(declaration))
    dielectric = json.loads(identity.read_text())["water_permittivity"]
    args.out.mkdir(parents=True)
    result = {
        "engine": epcsaft.provenance(),
        "extension_sha256": sha256(Path(_core.__file__)),
        "packets": fingerprints,
        "inputs": {str(p): h for p, h in inputs.items()},
        "pressure_Pa": PRESSURE,
        "relative_tolerance": SOLVED,
        "figure_limit": LINE_LIMIT,
        "refit": refit(args.packets, fit, args.ppb, retained, salt_mass, args.out),
        "figure_two": figure_two(args.packets, lines, dielectric, model, args.out),
    }
    report = json.dumps(result, indent=2, allow_nan=False)
    (args.out / "summary.json").write_text(report + "\n")
    print(report)
    return int(
        not result["refit"]["density_equivalent"]
        or any(not result["refit"][role]["gamma_equivalent"] for role in ("training", "holdout"))
        or any(group["misses"] or not group["phi_equivalent"] for group in result["figure_two"].values())
    )


if __name__ == "__main__":
    sys.exit(main())
