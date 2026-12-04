"""Transfer all cold-liquid species into the hot stage with two epcsaft-pse blocks."""

from pathlib import Path
from shutil import which

import pyomo.environ as pe
from epcsaft_pse import EpcsaftBlock
from model import HERE, C, GAS, LI, W, case
import json


def solve(interaction=None):
    model, cold = case(293.15, 5e5, interaction=interaction)
    _, hot = case(363.15, 1e5, interaction=interaction)
    ids = model.component_ids
    feed = {i: 0.0 for i in ids}
    feed.update({W: 1 / model.parameters.molar_masses[0], LI: 4.0, C: 2.0, GAS: 3.0})
    m = pe.ConcreteModel()
    m.cold = EpcsaftBlock(
        model=model,
        mode="equilibrium",
        problem=cold,
        basis="mol",
        composition=feed,
        counter_ion=LI,
        identity_component=W,
        state={"temperature": cold.T, "pressure": cold.P},
        outputs={("phase_comp_amount", ("L", i)): None for i in ids},
    )
    m.cold.initialize()
    filtrate = {i: m.cold.outputs["phase_comp_amount", ("L", i)] for i in ids}
    m.hot = EpcsaftBlock(
        model=model,
        mode="equilibrium",
        problem=hot,
        basis="mol",
        composition=filtrate,
        counter_ion=LI,
        identity_component=W,
        state={"temperature": hot.T, "pressure": hot.P},
        outputs={("solid_amount", "Li2CO3"): None},
    )
    m.hot.initialize()
    crystals = m.hot.outputs["solid_amount", "Li2CO3"]
    crystals.set_value(0.8 * pe.value(crystals))
    solver = pe.SolverFactory(
        "ipopt", executable=which("ipopt") or str(Path.home() / ".idaes/bin/ipopt")
    )
    result = solver.solve(m, options={"linear_solver": "mumps", "tol": 1e-9})
    pe.assert_optimal_termination(result)
    return pe.value(crystals)


if __name__ == "__main__":
    (k,) = json.loads((HERE / "results.json").read_text())["k_ij"]
    print({"baseline_hot_crystals_mol": solve(), "fitted_hot_crystals_mol": solve(k)})
