"""Run native equilibrium and fit one unlike-ion interaction to Hounjet Table S1."""

import csv
import json
from math import inf, log, sqrt
from statistics import mean, stdev

from epcsaft import Mixture, equilibrium as eq, regression as reg
from model import HERE, B, LI, W, case

MW_BICARBONATE = 67.956  # g/mol LiHCO3 equivalents


def run(model, problem):
    r = eq.solve_equilibrium(model, problem)
    rec = dict(
        success=r.success,
        message=r.message,
        solid=list(r.solid_amounts),
        fluid=list(r.amounts),
        fractions=list(r.mole_fractions),
        densities=list(r.molar_densities),
        residuals=list(r.classified_residuals),
    )
    if r.success:
        ids = model.parameters.component_ids
        x = r.mole_fractions
        water_mass = x[ids.index(W)] * model.parameters.molar_masses[ids.index(W)]
        li = x[ids.index(LI)]
        mass = sum(
            a * b
            for a, b in zip(
                r.phase_mole_fractions(0), model.parameters.molar_masses, strict=True
            )
        )
        rec.update(
            gravimetric_g_kg=li * MW_BICARBONATE / (mass - li * 0.036945),
            lce_g_l=li * r.molar_densities[0] * 0.036945,
            lihco3_g_kg=li * MW_BICARBONATE / water_mass,
        )
    return rec


def study():
    with (HERE / "hounjet.csv").open() as f:
        data = [
            row
            for row in csv.DictReader(f)
            if row["temperature_K"] == "295" and row["co2_kPa"] != "0"
        ]
    states = [case(295.0, 1000 * float(row["co2_kPa"]), dry_gas=True) for row in data]
    model, state = states[0]
    params = model.parameters
    samples = [[float(row[f"replicate_{i}"]) for i in range(1, 4)] for row in data]
    # Table S1 derives its denominator from wet filtrate minus dried Li2CO3.
    # Convert the reported equivalents to mol Li per kg of total solution.
    mol_per_kg = [v / (MW_BICARBONATE + 0.036945 * v) for v in samples[0]]
    common = dict(observed=1.0, scale=1.0, form="difference", phase="L")
    li_fraction = reg.observation(
        params, "mole_fraction", state, species=[LI], **common
    )
    molar_density = reg.observation(
        params, "phase_density", state, mass_basis=False, **common
    )
    density = reg.observation(params, "phase_density", state, mass_basis=True, **common)
    logs = [log(v) for v in mol_per_kg]
    obs = [
        reg.log_linear(
            [(1.0, li_fraction), (1.0, molar_density), (-1.0, density)],
            observed=v,
            form="difference",
            scale=stdev(logs),
        )
        for v in logs
    ]
    baseline = [run(m, p) for m, p in states]
    coord = reg.coordinate(
        params, [("k_ij", (LI, B), 1.0)], origin=0.0, scale=1.0, bounds=(-inf, 1.0)
    )
    fit = reg.fit(
        params,
        [coord],
        obs,
        controls=reg.FitControls(
            maximum_iterations=100, maximum_elapsed_time_seconds=120, workers=1
        ),
    )
    cov = fit.covariance
    summary = dict(
        baseline=baseline,
        fit_status=str(fit.status),
        fit_message=fit.message,
        k_ij=list(fit.physical),
        covariance=list(cov.physical),
        covariance_status=str(cov.status),
        variance_factor=cov.variance_factor,
        active_bounds=list(cov.active_bounds),
    )
    if fit.usable:
        candidate = Mixture(reg.fitted_parameters(params, fit))
        summary["fitted"] = [run(candidate, p) for _, p in states]
        for key in ("baseline", "fitted"):
            for rec, group in zip(summary[key], samples, strict=True):
                rec["aard_triplicate_pct"] = 100 * mean(
                    abs(rec["gravimetric_g_kg"] / v - 1) for v in group
                )
        if cov.physical and cov.variance_factor is not None:
            summary["k_standard_error"] = sqrt(cov.physical[0] * cov.variance_factor)
    return summary


if __name__ == "__main__":
    result = study()
    (HERE / "results.json").write_text(json.dumps(result, indent=2) + "\n")
