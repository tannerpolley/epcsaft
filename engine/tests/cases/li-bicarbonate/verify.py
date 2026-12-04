"""Replay Wang and record native pressure/temperature probes and analytical Jacobian checks."""

import csv
import json
from statistics import mean
from epcsaft import ParameterError
from model import HERE, eq, case
from study import run


def verify(interaction):
    wang = []
    with (HERE / "wang.csv").open() as stream:
        for row in csv.DictReader(stream):
            model, problem = case(
                float(row["temperature_k"]),
                float(row["pressure_pa"]),
                reactive=False,
                carbonate=0.65,
                nacl=float(row["nacl_mol_kg"]),
            )
            result = run(model, problem)
            predicted = result["lihco3_g_kg"] / (2 * 67.956)
            measured = float(row["li2co3_mol_kg"])
            wang.append(
                dict(
                    locator=row["locator"],
                    series=row["series"],
                    result=result,
                    error_pct=100 * (predicted / measured - 1),
                    replay_difference_g_kg=73.89
                    * (predicted - float(row["li2co3_prediction_mol_kg"])),
                )
            )
    probes = []
    for k in (None, interaction):
        for t, bar, salt in (
            (20, 1, 0),
            (20, 5, 0),
            (25, 5, 0),
            (25, 10.4, 0),
            (85, 1, 0),
            (90, 1, 0),
            (25, 5, 0.1),
        ):
            model, problem = case(
                t + 273.15, bar * 1e5, nacl=salt, kcl=salt, interaction=k
            )
            r = eq.solve_equilibrium(model, problem)
            entry = dict(
                temp_C=t,
                total_bar=bar,
                nacl_kcl_each=salt,
                k_ij=k or 0.0,
                **run(model, problem),
            )
            if r.success:
                compiled = eq.compile_problem(model, problem)
                checks = compiled.jacobian_difference(r.coordinates, 1e-6, 1e-6, 10.0)
                entry.update(
                    jacobian_entries=len(checks),
                    entries_passed=sum(c.status == "passed" for c in checks),
                    maximum_ratio=max(c.ratio for c in checks),
                )
            probes.append(entry)
    # A dry pure-CO2 reservoir fixes the chemical potential of CO2. Wet-stage
    # predictions above instead solve the vapor water fraction at total P.
    reservoir = []
    for t in (15, 20, 25, 85, 90, 95):
        for bar in (0.1, 1.0, 5.0, 10.0):
            model, problem = case(
                t + 273.15, bar * 1e5, interaction=interaction, dry_gas=True
            )
            try:
                rec = run(model, problem)
            except ParameterError as exc:
                rec = dict(success=False, message=str(exc))
            reservoir.append(dict(temp_C=t, pure_co2_bar=bar, **rec))
            if t in (15, 95):
                model, problem = case(
                    t + 273.15,
                    bar * 1e5,
                    interaction=interaction,
                    dry_gas=True,
                    extended_temperature=True,
                )
                reservoir.append(
                    dict(
                        temp_C=t,
                        pure_co2_bar=bar,
                        extended_temperature=True,
                        **run(model, problem),
                    )
                )
    return dict(
        reservoir=reservoir,
        wang=wang,
        wang_aard_pct=mean(abs(r["error_pct"]) for r in wang),
        probes=probes,
    )


if __name__ == "__main__":
    (k,) = json.loads((HERE / "results.json").read_text())["k_ij"]
    (HERE / "verification.json").write_text(json.dumps(verify(k), indent=2) + "\n")
