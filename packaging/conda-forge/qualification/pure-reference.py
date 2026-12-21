"""Check both near-critical propane density estimates against independent binary128 roots."""

import csv
import json
import sys
from decimal import Decimal
from pathlib import Path

import epcsaft
from epcsaft import equilibrium as eq

source = Path(__file__).parent / "comparison-source"
parameters = epcsaft.Parameters.from_packets(
    source / "data/packets", [("gross-2001-propane/3", ["propane"])]
)
model = epcsaft.Pure(parameters)
with Path(__file__).with_name("binary128-roots.csv").open(encoding="utf-8") as stream:
    roots = {
        float(r["T_K"]): r for r in csv.DictReader(stream) if r["method"] == "binary128"
    }

rows = []
for temperature in (375.13, 375.139):
    problem = eq.Problem(
        T=temperature,
        P=eq.Free(),
        row_tolerance=1e-12,
        feed=eq.Amounts({"propane": 1}),
        phases=[
            eq.Phase("L", kind="liquid"),
            eq.Phase("V", kind="vapor", amount=eq.Pinned(0)),
        ],
    )
    with epcsaft.trace(diagnostics=True):
        state = eq.solve_equilibrium(model, problem)
    assert state.success and state.numerical_estimates is not None, state.message
    for index, name in enumerate(("rho_L", "rho_V")):
        density = state.molar_densities[index]
        reference = Decimal(roots[temperature][name])
        error = abs((Decimal(density) / reference).ln())
        radius = state.numerical_estimates.densities[index].chart
        rows.append(
            dict(
                T=temperature,
                phase=name,
                value=density,
                reference=str(reference),
                log_error=str(error),
                radius=radius,
                enclosed=error <= Decimal(radius),
                target_met=error <= Decimal("1e-10"),
            )
        )
    (Path(sys.argv[1]) / "pure-complete.json").write_text(
        json.dumps(rows, indent=2), encoding="utf-8"
    )
assert len(rows) == 4 and all(row["enclosed"] and row["target_met"] for row in rows), (
    rows
)
