import csv
import hashlib
import math
from pathlib import Path
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K, Mixture, Parameters, Stop
from tests.native_inputs import packet_metadata, same
from tests.packets import PACKETS, parameters_json

# Issue #372, lead decision A, adopts the Figiel, Yu & Held 2025 SI S2 screening value.
# The limit is 10% mean absolute relative deviation in molality-scale γ± per aqueous
# 1:1 salt against Hamer–Wu at 298.15 K through 2 mol/kg.
HAMER_WU_GAMMA_AARD_LIMIT = 0.10

REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
HAMER_WU_PACKET = REPOSITORY_ROOT / "data/packets/hamer-wu-1972-aqueous-alkali-halides/1"
HAMER_WU_OBSERVATIONS = HAMER_WU_PACKET / "observations/hamer-wu-1972-aqueous-alkali-halides.csv"
HAMER_WU_SOURCE = HAMER_WU_PACKET / "sources/hamer-wu-1972-aqueous-alkali-halides.yaml"
FIGIEL_DIGITIZED = (
    REPOSITORY_ROOT
    / "engine/tests/cases/2025-figiel/figures/figure-05/source/libr-model-digitized.csv"
)
HAMER_WU_TABLES = {"LiCl": 9, "LiBr": 10, "NaCl": 16, "NaBr": 17, "KCl": 28, "KBr": 29}
HAMER_WU_IONS = {
    "LiCl": ("lithium-cation", "chloride-anion"),
    "LiBr": ("lithium-cation", "bromide-anion"),
    "KCl": ("potassium-cation", "chloride-anion"),
    "KBr": ("potassium-cation", "bromide-anion"),
}
HAMER_WU_MOLALITIES = (0.001, 0.01, 0.1, 0.5, 1.0, 2.0)
TEMPERATURE_K, PRESSURE_PA = 298.15, 100000.0


def test_solvent_activity_transport() -> None:
    from dataclasses import replace
    from epcsaft import ActiveParameter, ParameterError, ParameterFamily, PropertyActionStatus, Pure

    components = ("water", "sodium-cation", "magnesium-cation", "chloride-anion")
    parameters = Parameters.from_json(parameters_json("figiel-2025-chloride-activity-refit", 2), components=components)
    model = Mixture(parameters, active_parameters=[ActiveParameter(ParameterFamily.DispersionEnergyOverK, [0])])
    ref = model.reference(298.15, 1e5, solvent_fractions=(1,0,0,0))
    amounts = (1/parameters.molar_masses[0], 0, 1, 2)
    result = ref.solvent_activity(x=tuple(n/sum(amounts) for n in amounts))
    # Frozen pre-extension one-salt helper witness, reconstructed natively from Phi and its column.
    assert result.solvent_activity == pytest.approx(0.93687139131454011, abs=1e-10)
    assert result.solvent_activity_parameter_derivative == pytest.approx([-6.6051908626038093e-05], abs=1e-10)
    assert result.parameter_status == [PropertyActionStatus.Available]
    assert replace(ref, T=300).solvent_activity(x=(1,0,0,0)).cause == "SolventReferenceMismatch"
    with pytest.raises(ParameterError, match="IonicReferenceUnavailable"):
        ref.activity(1)
    with pytest.raises(ParameterError, match="both ions"):
        model.reference(298.15,1e5,solvent_fractions=(1,0,0,0),ions=("sodium-cation","chloride-anion"))
    for x in ((0.9,0.1,0,0), (1.1,0,0,-0.1), (0.9,0,0,0), (float("nan"),0,0,0)):
        with pytest.raises(ParameterError):
            ref.solvent_activity(x=x)
    from epcsaft import _core

    from tests.native_inputs import mea_mapping

    background_components = ("water", "protonated-monoethanolamine", "carbamate-anion", "hydronium-cation", "hydroxide-anion")
    background = Mixture(Parameters.from_mapping(mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 4)),
                                                components=background_components))
    with pytest.raises(_core.IonicReferenceBackground):
        background.reference(298.15, 1e5, solvent_fractions=(0.8, 0, 0, 0.1, 0.1),
                             ions=background_components[1:3], stoichiometry=(1, 1))
    water = Pure(Parameters.from_json(parameters_json("figiel-2025-chloride-activity-refit",2),components=("water",)))
    pure = water.reference(298.15,1e5,solvent_fractions=(1,)).solvent_activity(x=(1,))
    assert pure.solvent_activity == 1 and pure.osmotic_cause == "OsmoticUndefinedPureSolvent"
    assert pure.osmotic_coefficient == Stop.converged_to_floor and pure.osmotic_parameter_derivative == []


def _file_identity(path: Path) -> dict[str, Any]:
    return {
        "path": str(path.relative_to(REPOSITORY_ROOT)),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "size_bytes": path.stat().st_size,
    }


def _parameter_inputs(
    packet_id: str, version: int, components: tuple[str, ...]
) -> tuple[Parameters, dict[str, Any]]:
    path = parameters_json(packet_id, version)
    return Parameters.from_json(path, components=components), packet_metadata(path, components)


def _hamer_wu_reference(salt: str) -> dict[str, Any]:
    return {
        "source_id": "hamer-wu-1972",
        "citation": (
            "Hamer and Wu, Osmotic Coefficients and Mean Activity Coefficients "
            "of Uni-univalent Electrolytes in Water at 25 C (1972)"
        ),
        "doi": "10.1063/1.3253108",
        "domain": "aqueous-alkali-halides-298.15-k",
        "classification": "critically evaluated reference data",
        "conditions": "298.15 K, 1 bar, water",
        "quantity": "stoichiometric mean ionic activity coefficient on the molality scale",
        "units": "formula-unit molality in mol/kg; gamma_pm_m dimensionless",
        "uncertainty": "not reported",
        "source_table": HAMER_WU_TABLES[salt],
        "owner_files": {
            "packet": _file_identity(HAMER_WU_PACKET / "packet.toml"),
            "observations": _file_identity(HAMER_WU_OBSERVATIONS),
            "source_metadata": _file_identity(HAMER_WU_SOURCE),
        },
    }


def _figiel_model_reference() -> dict[str, Any]:
    return {
        "source_id": "figiel-yu-held-2025",
        "citation": (
            "Figiel, Yu, and Held, Predicting Thermodynamic Properties of Ions "
            "in Single Solvents and in Mixed Solvents Using a Modified Born Term "
            "within the ePC-SAFT Framework (2025)"
        ),
        "doi": "10.1021/acs.iecr.5c00475",
        "domain": "figiel-298-k-1-bar",
        "conditions": "298.15 K, 1 bar, LiBr in water",
        "quantity": "published LiBr model curve, molality-scale mean ionic activity coefficient",
        "units": "formula-unit molality in mol/kg; gamma_pm_m dimensionless",
        "classification": "published-model digitization",
        "uncertainty": "per-point digitization uncertainty retained",
        "figure": "Figure 5, right panel, orange LiBr model line",
        "comparison_scope": "curve reproduction; equation matching is not established",
        "equation_matching_established": False,
        "owner_files": {
            "digitized_curve": _file_identity(FIGIEL_DIGITIZED),
        },
    }


def _csv_rows(path: Path) -> list[dict[str, Any]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return [
            {key: value if key == "salt" else float(value) for key, value in row.items()}
            for row in csv.DictReader(stream)
        ]


_AQUEOUS_ACTIVITY_GROUPS: dict[str, list[dict[str, Any]]] = {}
for _row in _csv_rows(HAMER_WU_OBSERVATIONS):
    if _row["salt"] in HAMER_WU_IONS and _row["molality_mol_kg"] in HAMER_WU_MOLALITIES:
        _AQUEOUS_ACTIVITY_GROUPS.setdefault(str(_row["salt"]), []).append(_row)
_PUBLISHED_MODEL_ROWS = _csv_rows(FIGIEL_DIGITIZED)


def test_aqueous_activity_reproduces_source_rows(evidence: Any) -> None:
    for salt, salt_rows in _AQUEOUS_ACTIVITY_GROUPS.items():
        assert len(salt_rows) == len(HAMER_WU_MOLALITIES)
        cation, anion = HAMER_WU_IONS[salt]
        components = ("water", cation, anion)
        temperature, pressure = TEMPERATURE_K, PRESSURE_PA
        solvent_fractions: tuple[float, float, float] = (1.0, 0.0, 0.0)
        ions: tuple[str, str] = (cation, anion)
        stoichiometry: tuple[int, int] = (1, 1)
        invocation: dict[str, Any] = {
            "temperature_K": temperature,
            "pressure_Pa": pressure,
            "components": list(components),
            "solvent_fractions": list(solvent_fractions),
            "ions": list(ions),
            "stoichiometry": list(stoichiometry),
        }
        parameters, parameter_metadata = _parameter_inputs(
            "figiel-2025-reference-electrolytes", 3, components
        )
        reference = Mixture(parameters).reference(
            temperature,
            pressure,
            solvent_fractions=solvent_fractions,
            ions=ions,
            stoichiometry=stoichiometry,
        )
        deviations: list[float] = []
        for row in salt_rows:
            molality = row["molality_mol_kg"]
            calculated = reference.activity(molality).mean_ionic_molality_scale
            measured = row["gamma_pm_m"]
            evidence.observe(
                f"activity_row/{salt}/{len(deviations)}",
                model=float(calculated),
                reference=measured,
                unit="1",
                inputs={
                    **invocation,
                    "salt": salt,
                    "molality_mol_kg": float(molality),
                    "_parameters": parameter_metadata,
                    "_reference": _hamer_wu_reference(salt),
                },
                comparison_group_id=f"activity/{salt}/gamma",
                point_id=f"molality-{len(deviations)}",
            )
            assert math.isfinite(calculated) and calculated > 0.0
            deviations.append(abs(calculated / measured - 1.0))
            print(salt, row["molality_mol_kg"], measured, calculated, deviations[-1])
        aard = sum(deviations) / len(deviations)
        evidence.compare(
            f"activity_aard/{salt}",
            model=aard,
            reference=HAMER_WU_GAMMA_AARD_LIMIT,
            unit="1",
            inputs={
                **invocation,
                "salt": salt,
                "rows": len(salt_rows),
                "molality_mol_kg": [float(row["molality_mol_kg"]) for row in salt_rows],
                "_parameters": parameter_metadata,
                "_reference": _hamer_wu_reference(salt),
            },
            comparison_group_id=f"activity/{salt}/aard",
            point_id="aggregate",
        )
        assert aard <= HAMER_WU_GAMMA_AARD_LIMIT, f"{salt}: {deviations}"


def test_published_model_curve_reproduces_source(evidence: Any) -> None:
    """Class-3 published-model reproduction; not solver numerical accuracy.

    The retained digitization bar compares model curves only.
    """
    rows = _PUBLISHED_MODEL_ROWS
    assert len(rows) == 27
    components = ("water", "lithium-cation", "bromide-anion")
    temperature, pressure = TEMPERATURE_K, PRESSURE_PA
    solvent_fractions: tuple[float, float, float] = (1.0, 0.0, 0.0)
    ions: tuple[str, str] = ("lithium-cation", "bromide-anion")
    stoichiometry: tuple[int, int] = (1, 1)
    invocation: dict[str, Any] = {
        "temperature_K": temperature,
        "pressure_Pa": pressure,
        "components": list(components),
        "solvent_fractions": list(solvent_fractions),
        "ions": list(ions),
        "stoichiometry": list(stoichiometry),
    }
    parameters, parameter_metadata = _parameter_inputs(
        "figiel-2025-reference-electrolytes", 3, components
    )
    reference = Mixture(parameters).reference(
        temperature,
        pressure,
        solvent_fractions=solvent_fractions,
        ions=ions,
        stoichiometry=stoichiometry,
    )
    deviations: list[float] = []
    uncertainty_ratios: list[float] = []
    for row in rows:
        calculated = reference.activity(row["molality_mol_kg"]).mean_ionic_molality_scale
        published = row["gamma_pm_m"]
        uncertainty = row["digitization_uncertainty"]
        deviation = abs(calculated / published - 1.0)
        deviations.append(deviation)
        uncertainty_ratios.append(abs(calculated - published) / uncertainty)
        evidence.observe(
            f"published_row/{len(deviations) - 1}",
            model=float(calculated),
            reference=float(published),
            unit="1",
            inputs={
                **invocation,
                "molality_mol_kg": float(row["molality_mol_kg"]),
                "digitization_uncertainty": float(uncertainty),
                "_parameters": parameter_metadata,
                "_reference": _figiel_model_reference(),
            },
            comparison_group_id="published-curve/gamma",
            point_id=f"molality-{len(deviations) - 1}",
        )
        print(row["molality_mol_kg"], published, calculated, uncertainty_ratios[-1])
    actual = sum(deviations) / len(deviations)
    expected = sum(
        row["digitization_uncertainty"] / row["gamma_pm_m"]
        for row in rows
    ) / len(rows)
    evidence.compare(
        "published_curve_aard",
        model=actual,
        reference=expected,
        unit="1",
        inputs={
            **invocation,
            "rows": len(rows),
            "uncertainty_basis": "digitization uncertainty",
            "_parameters": parameter_metadata,
            "_reference": _figiel_model_reference(),
        },
        comparison_group_id="published-curve/aard",
        point_id="aggregate",
    )
    assert actual <= expected


def test_trace_osmotic_debye_limit_and_reporting_floor() -> None:
    # #214, Held packet 3: numerical Debye asymptote, not physical validation.
    path = parameters_json("held-cameretti-sadowski-2008", 3)
    mixture = Mixture(Parameters.from_json(path, components=["water", "sodium-cation", "chloride-anion"]))
    reference = mixture.reference(298.15, 100000.0, solvent_fractions=[1, 0, 0],
                                  ions=("sodium-cation", "chloride-anion"), stoichiometry=(1, 1))
    # Limiting law 1 - phi = A sqrt(m) / 3 from the model's own water density and
    # permittivity; at 1e-6 mol/kg the next Debye-Hueckel term, about 1.5 kappa a,
    # is 1.5e-3 of it, so 3e-3 bounds it twice over. An independent closed form, so its CODATA 2018 constants stay typed.
    pure = mixture.state(298.15, P=100000.0, x=[1, 0, 0], phase="liquid")
    e, eps0, kb, na, mw = 1.602176634e-19, 8.8541878128e-12, 1.380649e-23, 6.02214076e23, 0.0180153
    eps = eps0 * pure.bulk_relative_permittivity
    a = e * e / (8 * math.pi * eps * kb * 298.15) * math.sqrt(
        2 * e * e * na * pure.molar_density * mw / (eps * kb * 298.15)
    )
    phi = reference.activity(1e-6).osmotic_coefficient
    assert isinstance(phi, float)
    limit = a * math.sqrt(1e-6) / 3
    assert abs((1 - phi) - limit) <= 3e-3 * limit
    assert isinstance(reference.activity(1e-8).osmotic_coefficient, float)
    # Kept refusal (#353): below the #214 floor, ln a_w rounding in phi (8.9e-6 at 1e-9 mol/kg) rivals 1 - phi (1.2e-5).
    for molality in (1e-9, 1e-10, 1e-12):
        activity = reference.activity(molality)
        assert activity.osmotic_coefficient == Stop.converged_to_floor
        assert math.isfinite(activity.mean_ionic_molality_scale)


def test_electrolyte_exact_columns_and_debye_limit() -> None:
    """#219: physical columns, zero reference columns and the NaCl Debye limit."""
    from epcsaft import _core, regression as r

    p = Parameters.from_json(
        parameters_json("figiel-2025-reference-electrolytes", 4),
        components=("water", "sodium-cation", "chloride-anion"),
    )
    cs = [
        r.coordinate(p, [("k_ij", pair, 1)], origin=0, scale=1)
        for pair in (("sodium-cation", "water"), ("sodium-cation", "chloride-anion"))
    ]
    cs += [
        r.coordinate(
            p, [("ion_suppression_coefficient", "sodium-cation", 1), ("ion_suppression_coefficient", "chloride-anion", 1)], origin=0, scale=1
        )
    ]
    cs += [
        r.coordinate(p, [(family, ion, 1)], origin=0, scale=1)
        for family, ion in (
            ("born_diameter", "sodium-cation"),
            ("debye_huckel_diameter", "chloride-anion"),
            ("packing_diameter", "chloride-anion"),
        )
    ]
    chart = r.CoordinateSet()
    chart.coordinates = cs
    model = Mixture(p, active_parameters=chart.active())
    u = [-0.3, 0.8, 7.01, 3.445, 2.42528, 2.42528]
    observations = [
        r.electrolyte(
            p,
            kind,
            298.15,
            1e5,
            {"water": 1},
            ions=("sodium-cation", "chloride-anion"),
            stoichiometry=(1, 1),
            molality=m,
            observed=1,
            form="difference",
            scale=1,
        )
        for m in (0.1, 1, 4.5)
        for kind in ("mean_ionic_activity_coefficient", "osmotic_coefficient")
    ]
    energy = r.electrolyte(
        p,
        "solvation_gibbs_energy",
        298.15,
        1e5,
        {"water": 1},
        ions=("sodium-cation", "chloride-anion"),
        stoichiometry=(1, 1),
        molality=0,
        species="sodium-cation",
        observed=-381930,
        form="difference",
        scale=1,
    )
    observations.append(energy)
    raw = [r.differentiate(model, ob).value for ob in observations]
    tie = chart.tie()
    for c in range(len(cs)):
        exact = [sum(value for value, j in zip(g, tie) if j == c) for g in raw]
        step = 1e-4 * max(abs(u[c]), 1)
        plus, minus = list(u), list(u)
        plus[c] += step
        minus[c] -= step
        high = _core.observations_at(p._native, cs, plus, [], observations, [0] * len(observations))
        low = _core.observations_at(p._native, cs, minus, [], observations, [0] * len(observations))
        for i, value in enumerate(exact):
            delta = 298.15 * GAS_CONSTANT_J_PER_MOL_K * 1e-7 if i == len(observations) - 1 else 1e-7
            cd = (high[i].observed - low[i].observed) / (2 * step)
            assert abs(value - cd) <= 2e-5 * max(abs(v) for v in exact) + delta
    assert abs(raw[-1][1] / (298.15 * GAS_CONSTANT_J_PER_MOL_K)) <= 1e-9
    assert (
        abs(sum(raw[-1][i] for i, j in enumerate(tie) if j == 2) / (298.15 * GAS_CONSTANT_J_PER_MOL_K))
        <= 1e-9
    )
    epsilon = r.electrolyte(
        p,
        "bulk_relative_permittivity",
        298.15,
        1e5,
        {"water": 0.96, "sodium-cation": 0.02, "chloride-anion": 0.02},
        ions=("sodium-cation", "chloride-anion"),
        stoichiometry=(1, 1),
        molality=0,
        observed=1,
        form="difference",
        scale=1,
    )
    prediction = r.predict(model, epsilon)
    assert prediction.value is not None
    g = r.differentiate(model, epsilon).value
    expected = -prediction.value * 0.04 / (1 + 7.01 * 0.04)
    assert abs(sum(v for v, j in zip(g, tie) if j == 2) - expected) <= 1e-12 * abs(expected)
    # Limiting columns: same five families as F4(a), with the Na DH diameter.
    cs[4] = r.coordinate(p, [("debye_huckel_diameter", "sodium-cation", 1)], origin=0, scale=1)
    chart.coordinates = cs[:5]
    model = Mixture(p, active_parameters=chart.active())
    tie = chart.tie()
    limits = []
    for m in (1e-5, 1e-6):
        observations[0].molality = m
        g = r.differentiate(model, observations[0]).value
        limits.append([sum(v for v, j in zip(g, tie) if j == c) / m for c in range(5)])
    for fine, coarse in zip(limits[1], limits[0]):
        assert abs(fine - coarse) <= 0.01 * abs(coarse)


def test_reference_column_is_the_derivative_of_its_limit(evidence: Any) -> None:
    """#594 F6: the ion reference's water epsilon/k column equals a Richardson (h, h/2) central difference of its
    rebuilt-model log fugacities, h = 1e-3 epsilon; a column left on the 1e-12 rung misses by 4.1e-7 (Na+)."""
    import json
    from epcsaft import ActiveParameter, ParameterFamily

    components = ("water", "sodium-cation", "chloride-anion")
    path = parameters_json("held-2014-strategy2", 1)
    document = json.loads(path.read_text())
    water = next(c for c in document["components"] if c["component_id"] == "water")["coefficients"]
    energy = next(c for c in water if c["family"] == "dispersion_energy_over_k")["value"]
    epsilon = energy["magnitude"]

    def reference(value: float) -> Any:
        energy["magnitude"] = value
        model = Mixture(Parameters.from_mapping(document, components=components),
                        active_parameters=[ActiveParameter(ParameterFamily.DispersionEnergyOverK, [0])])
        return model.reference(298.15, 101325.0, solvent_fractions=(1, 0, 0), ions=components[1:],
                               stoichiometry=(1, 1))._native

    def central(h: float) -> list[float]:
        high, low = reference(epsilon + h).log_fugacity, reference(epsilon - h).log_fugacity
        return [(a - b) / (2 * h) for a, b in zip(high, low)]

    h = 1e-3 * epsilon
    coarse, fine = central(h), central(h / 2)
    from epcsaft import PropertyActionStatus

    column = reference(epsilon).parameter_derivative[0]
    assert all(c.status == PropertyActionStatus.Available and c.action is not None for c in column)
    assert all(c.diagnostics.site_rank > 0 and c.diagnostics.association_residual <= 1e-10 for c in column)
    for ion, exact, d1, d2 in zip(components[1:], column, coarse, fine):
        same(evidence, f"reference-column/{ion}", exact.action, (4 * d2 - d1) / 3, atol=0.0, rtol=1e-8,
             **packet_metadata(path, components), T=298.15, P=101325.0, step=h)


def test_electrolyte_density_columns_and_debye_density_limit() -> None:
    """#219 F1a density topology and F4(b), from the pressure-closed density owner."""
    from epcsaft import _core, regression as r

    components = ("water", "sodium-cation", "chloride-anion")
    selection = REPOSITORY_ROOT / "engine/tests/cases/dielectric-alternatives/inputs/selections/density-temperature.json"
    p = Parameters.from_json(selection, components=components)
    cs = [r.coordinate(p, [("dispersion_energy_over_k", "water", 1)], origin=0, scale=1)]
    chart = r.CoordinateSet()
    chart.coordinates = cs
    model = Mixture(p, active_parameters=chart.active())
    ob = r.electrolyte(p, "bulk_relative_permittivity", 298.15, 1e5,
        {"water": .96, "sodium-cation": .02, "chloride-anion": .02}, ions=components[1:],
        stoichiometry=(1, 1), molality=0, observed=1, form="difference", scale=1)
    column = r.differentiate(model, ob).value[0]
    step = 353.95*1e-4
    high = _core.observations_at(p._native, cs, [353.95 + step], [], [ob], [0])[0].observed
    low = _core.observations_at(p._native, cs, [353.95 - step], [], [ob], [0])[0].observed
    cd = (high - low) / (2 * step)
    assert column != 0 and abs(column - cd) <= 1e-6 * abs(cd)
    p = Parameters.from_json(
        parameters_json("figiel-2025-reference-electrolytes", 4), components=components
    )
    cs = [r.coordinate(p, [("dispersion_energy_over_k", "water", 1)], origin=0, scale=1)]
    chart.coordinates = cs
    model = Mixture(p, active_parameters=chart.active())
    pure = model.state(298.15, P=1e5, x=(1, 0, 0), phase="liquid")
    density = r.density(
        p,
        298.15,
        1e5,
        {"water": 1},
        phase="liquid",
        observed=1,
        form="difference",
        scale=1,
        mass_basis=False,
    )
    drho = r.differentiate(model, density).value[0]
    # Debye limiting law: an independent closed form, so its CODATA 2018 constants stay typed.
    e, eps0, kb, na, mw = 1.602176634e-19, 8.8541878128e-12, 1.380649e-23, 6.02214076e23, 0.0180153
    eps = eps0 * pure.bulk_relative_permittivity
    a = (
        e
        * e
        / (8 * math.pi * eps * kb * 298.15)
        * math.sqrt(2 * e * e * na * pure.molar_density * mw / (eps * kb * 298.15))
    )
    expected = -0.5 * a * drho / pure.molar_density
    columns = []
    for m in (1e-5, 1e-6):
        gamma = r.electrolyte(
            p,
            "mean_ionic_activity_coefficient",
            298.15,
            1e5,
            {"water": 1},
            ions=components[1:],
            stoichiometry=(1, 1),
            molality=m,
            observed=1,
            form="difference",
            scale=1,
        )
        columns.append(r.differentiate(model, gamma).value[0] / math.sqrt(m))
    assert abs(columns[1] - expected) <= 0.01 * abs(expected)
    assert abs(columns[1] - expected) < abs(columns[0] - expected)


def test_henry_constant_matches_clapeyron(evidence: Any) -> None:
    """#566: fugacity-based H^px = lim f/x of methane in liquid ethane, 200 K and 1 MPa, Gross 2001 /3 parameters.

    Clapeyron 0.6.29 values from the retained #566 comparator henry-reference.json (SHA-256 d4daa4ef...a150):
    raw L = ln(rho/rho0) + mu_res/RT on the liquid root at each molality, its terminal limit and the exact-zero insertion.
    """
    from epcsaft.equilibrium import NeutralReferenceStatus

    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane")))
    clapeyron_rungs = {1e-6: 8.013550838967435, 1e-8: 8.013550854734689, 1e-10: 8.013550854892356,
                       1e-12: 8.013550854893948, 1e-14: 8.01355085489396}
    inputs = {"T_K": 200.0, "P_Pa": 1e6, "solvent": "ethane", "solute": "methane", "packet": "gross-2001-methane-ethane/3"}
    for molality, reference in clapeyron_rungs.items():
        x = molality / (1.0 / 0.03007 + molality)
        state = model.state(200.0, P=1e6, x=(x, 1.0 - x), phase="liquid")
        potential = state.residual_chemical_potential_over_rt[0]
        assert potential is not None
        same(evidence, f"henry/rung/{molality}", math.log(state.molar_density) + potential, reference, 1e-10, 0.0,
             inputs={**inputs, "molality_mol_kg": molality})
    (henry,) = model.reference(200.0, 1e6, solvent_fractions=(0.0, 1.0)).henry_constants(solutes=["methane"])
    assert henry.status == NeutralReferenceStatus.Available and henry.component_index == 0, henry.message
    # Clapeyron's terminal-limit value, 5024641.690506341 Pa, agrees with its zero-insertion value to 1e-9 Pa.
    same(evidence, "henry/zero_insertion", henry.henry_constant_px, 5024641.69050634, 0.0, 1e-10, inputs=inputs)
    assert henry.gamma_infinity is None and henry.log_gamma_infinity is None
    assert henry.pure_liquid.cause
    # A charged probe remains unavailable even in a neutral solvent.
    figiel = Mixture(Parameters.from_json(parameters_json("figiel-yu-held-2025", 3),
                                          components=("water", "sodium-cation", "chloride-anion")))
    (refused,) = figiel.reference(298.15, 1e5, solvent_fractions=(1.0, 0.0, 0.0)).henry_constants(solutes=["sodium-cation"])
    assert refused.status == NeutralReferenceStatus.NonNeutralDeclaration and refused.henry_constant_px is None


@pytest.mark.parametrize("molality", [1e-13, 1e-6])
def test_sechenov_resolution_under_solvent_permutation(molality: float, evidence: Any) -> None:
    from epcsaft import SechenovStatus

    path = parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7)
    rows = []
    for solvents, blend in [(("water", "ethanol"), (0.9, 0.1)), (("ethanol", "water"), (0.1, 0.9))]:
        ions = ("sodium-cation", "chloride-anion")
        model = Mixture(Parameters.from_json(path, components=(*solvents, "isobutanol", *ions)))
        ref = model.reference(293.15, 1e5, solvent_fractions=(*blend, 0, 0, 0), ions=ions, stoichiometry=(1, 1))
        (row,) = ref.sechenov(solutes=["isobutanol"], molality=molality)
        zero, salt = row.salt_free.log_henry_pm, row.brine.log_henry_pm
        assert zero is not None and salt is not None and math.isfinite(zero) and math.isfinite(salt)
        assert row.candidate is not None and math.isfinite(row.candidate)
        assert row.uncertainty is not None and math.isfinite(row.uncertainty) and row.uncertainty > 0
        evidence.observe(solvents[0], molality=molality, salt_free=zero, brine=salt,
                         candidate=row.candidate, uncertainty=row.uncertainty, status=str(row.status))
        assert abs(row.candidate - (salt - zero) / math.log(10) / molality) <= row.uncertainty
        if molality == 1e-13:
            assert row.status == SechenovStatus.Unresolved and row.coefficient is None
            assert abs(row.candidate) <= row.uncertainty
        else:
            assert row.status == SechenovStatus.Available and row.coefficient == row.candidate
            assert row.candidate > row.uncertainty
        rows.append((row.candidate, row.uncertainty))
    (a, ea), (b, eb) = rows
    assert abs(a - b) <= ea + eb


def test_henry_and_sechenov_on_a_fixed_solvent_blend(evidence: Any) -> None:
    """Dilute f/x and f/m independently on one mole of solvent, retaining the salt loading."""
    from epcsaft import ParameterError

    ids = ("water", "ethanol", "isobutanol", "sodium-cation", "chloride-anion")
    path = parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7)
    model = Mixture(Parameters.from_json(path, components=ids))
    t, p = 293.15, 1e5
    solvent = (0.9, 0.1, 0, 0, 0)
    ref = model.reference(t, p, solvent_fractions=solvent, ions=ids[3:], stoichiometry=(1, 1))
    probe = [ids[2]]
    molality = 0.8
    (secant,) = ref.sechenov(solutes=probe, molality=molality)
    assert secant.salt_free.molality == 0 and secant.brine.molality == molality
    pure = model.state(t, P=p, x=(0, 0, 1, 0, 0), phase="liquid")
    assert pure.log_fugacity_coefficient and pure.log_fugacity_coefficient[2] is not None
    denominator = pure.log_fugacity_coefficient[2]
    limits = []
    for name, blend, loading in (("water", (1., 0.), 0.), ("mixed", solvent[:2], 0.), ("brine", solvent[:2], molality)):
        kg = sum(blend[i] * model.parameters.molar_masses[i] for i in (0, 1))
        salt = loading * kg
        amounts = (*blend, 0., salt, salt)
        b = [n / sum(amounts) for n in amounts]
        (row,) = ref.henry_constants(solutes=probe, background=b)
        assert row.henry_constant_px is not None, row.message
        assert row.gamma_infinity is not None and row.log_gamma_infinity is not None, row.pure_liquid.cause
        if name == "mixed":
            assert row.henry_constant_px == ref.henry_constants(solutes=probe)[0].henry_constant_px
            salt_free = Mixture(Parameters.from_json(path, components=ids[:3]))
            (neutral,) = salt_free.reference(t, p, solvent_fractions=solvent[:3]).henry_constants(solutes=probe)
            same(evidence, "no_ion_slots/H_px", neutral.henry_constant_px, row.henry_constant_px, 0., 1e-10)
        same(evidence, name + "/gamma", p * math.exp(denominator) * row.gamma_infinity,
             row.henry_constant_px, 0., 1e-10)
        previous = math.inf
        for n_probe in (1e-5, 1e-8, 1e-12):
            n = (*blend, n_probe, salt, salt)
            x = [amount / sum(n) for amount in n]
            state = model.state(t, P=p, x=x, phase="liquid")
            assert state.fugacity and state.fugacity[2] is not None
            assert state.log_fugacity_coefficient and state.log_fugacity_coefficient[2] is not None
            log_phi = state.log_fugacity_coefficient[2]
            px = p * math.exp(log_phi)
            pm = state.fugacity[2] / (n_probe / kg)
            evidence.observe(name + "/insertion", n=n, x=x, kg=kg, H_px=px, H_pm=pm, log_phi=log_phi)
            error = abs(px - row.henry_constant_px)
            assert error < previous
            previous = error
        same(evidence, name + "/H_px", row.henry_constant_px, px, 0., 1e-10)
        same(evidence, name + "/ln_gamma", row.log_gamma_infinity, log_phi - denominator, 1e-12, 1e-10)
        if name != "water":
            limits.append(pm)
            endpoint = secant.brine if loading else secant.salt_free
            same(evidence, name + "/ln_H_pm", endpoint.log_henry_pm, math.log(pm), 1e-12, 1e-10)
    zero, brine = limits
    assert brine > zero and secant.coefficient is not None
    same(evidence, "salting_out/forward", secant.coefficient, math.log10(brine / zero) / molality, 0., 1e-10)
    same(evidence, "salting_out/reverse", -secant.coefficient, math.log10(zero / brine) / molality, 0., 1e-10)
    with pytest.raises(ParameterError, match="molality"):
        ref.sechenov(solutes=probe, molality=0)
    for bad in ((0.9, 0, 0, 0.1, 0), (0.85, 0.1, 0, 0, 0), (0.8, 0.1, 0.1, 0, 0)):
        with pytest.raises(ParameterError):
            ref.henry_constants(solutes=probe, background=bad)


@pytest.mark.parametrize("temperature", [273.15, 373.15])
def test_nacl_temperature_refit_binary_selection(temperature: float, evidence: Any) -> None:
    """The local binary selection must preserve both laws away from their reference temperatures."""
    from epcsaft import DomainWarning

    ions = ("sodium-cation", "chloride-anion")
    packet = "held-2014-nacl-temperature-refit"
    direct = Parameters.from_json(parameters_json(packet, 1), components=("water", *ions))
    selected = Parameters.from_packets(PACKETS, [(f"{packet}/1", ("water", *reversed(ions)))])
    results = []
    for parameters in (direct, selected):
        # The retained 298.15 K chloride citations coexist with the NaCl fit interval.
        with pytest.warns(DomainWarning, match="held-2014-chlorides-298-15-k-1-bar"):
            ref = Mixture(parameters).reference(temperature, PRESSURE_PA, solvent_fractions=(1, 0, 0),
                                                ions=ions, stoichiometry=(1, 1))
            activity = ref.activity(6.)
        assert isinstance(activity.osmotic_coefficient, float)
        results.append((activity.mean_ionic_molality_scale, activity.osmotic_coefficient))
    for quantity, expected, actual in zip(("gamma_m", "phi"), *results, strict=True):
        same(evidence, f"{packet}/1/{temperature}/{quantity}", actual, expected, 0., 1e-10)


def test_nacl_activity_is_identical_in_held_chloride_refit() -> None:
    """#376: refitting Mg and Ca preserves the NaCl activity at identical inputs."""
    components = ("water", "sodium-cation", "chloride-anion")
    results = []
    for packet, version in (("held-2014-strategy2", 2), ("held-2014-chloride-activity-refit", 1)):
        p = Parameters.from_json(parameters_json(packet, version), components=components)
        ref = Mixture(p).reference(
            TEMPERATURE_K, PRESSURE_PA, solvent_fractions=(1, 0, 0),
            ions=components[1:], stoichiometry=(1, 1),
        )
        activity = ref.activity(4.5)
        assert isinstance(activity.osmotic_coefficient, float)
        results.append((activity.osmotic_coefficient.hex(), activity.mean_ionic_molality_scale.hex()))
    assert results[0] == results[1]


@pytest.mark.release
@pytest.mark.parametrize(
    ("version", "cation", "expected"),
    [
        pytest.param(1, "magnesium-cation", (2.6947685461172513, 8.21117557969963), id="1-MgCl2"),
        pytest.param(1, "calcium-cation", (2.3273364591282912, 3.937923652246863), id="1-CaCl2"),
        # #380 selected fits; the excluded 30 Å fits give gamma 8.599469 (Mg) and 4.052181 (Ca).
        pytest.param(2, "magnesium-cation", (2.74728797726845, 8.596997002677629), id="2-MgCl2"),
        pytest.param(2, "calcium-cation", (2.3492934983768055, 4.015338964111415), id="2-CaCl2"),
    ],
)
def test_held_chloride_refit_activity(
    version: int, cation: str, expected: tuple[float, float], evidence: Any,
) -> None:
    # #376 training-MgCl2.csv and training-CaCl2.csv, candidate column at 4.5 mol/kg; #380 minimax for version 2.
    # Apply the #372 solved-state equivalence tolerance to the retained predictions.
    molality = 4.5
    components = ("water", cation, "chloride-anion")
    p, metadata = _parameter_inputs("held-2014-chloride-activity-refit", version, components)
    reference = Mixture(p).reference(
        TEMPERATURE_K, PRESSURE_PA, solvent_fractions=(1, 0, 0),
        ions=components[1:], stoichiometry=(1, 2),
    )
    activity = reference.activity(molality)
    assert isinstance(activity.osmotic_coefficient, float)
    actual = (activity.osmotic_coefficient, activity.mean_ionic_molality_scale)
    rtol = 1e-8
    for name, value, target in zip(("osmotic_coefficient", "mean_ionic_molality_scale"), actual, expected, strict=True):
        evidence.compare(
            f"held-chloride-refit/{version}/{cation}/{name}", model=value, reference=target,
            criterion={"atol": 0.0, "rtol": rtol}, molality_mol_kg=molality,
            temperature_K=TEMPERATURE_K, pressure_Pa=PRESSURE_PA, **metadata,
        )
    assert actual == pytest.approx(expected, rel=rtol, abs=0.0)


def test_held_chloride_refit_calcium_density(evidence: Any) -> None:
    # Issue #380, selected CaCl2 density row at 4.5 mol/kg water.
    molality = 4.5
    components = ("water", "calcium-cation", "chloride-anion")
    parameters, metadata = _parameter_inputs("held-2014-chloride-activity-refit", 2, components)
    water_moles = 1.0 / parameters.molar_masses[0]
    total_moles = water_moles + 3 * molality
    x = (water_moles / total_moles, molality / total_moles, 2 * molality / total_moles)
    state = Mixture(parameters).state(TEMPERATURE_K, P=PRESSURE_PA, x=x, phase="liquid")
    salt_molar_mass = (40.078 + 2 * 35.453) / 1000  # kg/mol, issue #380 density basis
    density = state.molar_density * (1.0 + molality * salt_molar_mass) / total_moles
    expected = 1339.356
    evidence.compare(
        "held-chloride-refit/2/calcium-chloride/density-kg-m3",
        model=density, reference=expected, criterion={"atol": 0.0005, "rtol": 0.0},
        molality_mol_kg=molality, temperature_K=TEMPERATURE_K, pressure_Pa=PRESSURE_PA,
        **metadata,
    )
    assert round(density, 3) == expected


def test_named_aqueous_ph_convention() -> None:
    from epcsaft import ParameterError, PropertyActionStatus
    from tests.native_inputs import mea_mapping

    ids = ("water", "hydronium-cation", "hydroxide-anion")
    inputs = mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 4))
    model = Mixture(Parameters.from_mapping(inputs, components=ids))
    ref = model.reference(313.15, 1e5, solvent_fractions=(1., 0., 0.), ions=ids[1:], stoichiometry=(1, 1))
    x = (0.99996, 0.00002, 0.00002)
    result = ref.aqueous_ph(x=x, hydrogen_ion=ids[1], aqueous_solvent=ids[0], standard_molality=1., gauge="eos")
    assert result.status == PropertyActionStatus.Available and result.ph is not None
    assert result.activity is not None and 0 < result.activity < 1
    absent = ref.aqueous_ph(x=(1., 0., 0.), hydrogen_ion=ids[1], aqueous_solvent=ids[0],
                            standard_molality=1., gauge="eos")
    assert absent.activity == 0 and absent.ph is None and absent.cause
    missing = model.reference(313.15, 1e5, solvent_fractions=(1., 0., 0.)).aqueous_ph(
        x=x, hydrogen_ion=ids[1], aqueous_solvent=ids[0], standard_molality=1., gauge="eos",
    )
    assert missing.ph is None and "reference" in missing.cause
    with pytest.raises(ParameterError, match="gauge"):
        ref.aqueous_ph(x=x, hydrogen_ion=ids[1], aqueous_solvent=ids[0], standard_molality=1., gauge="")
    with pytest.raises(ParameterError, match="monovalent"):
        ref.aqueous_ph(x=x, hydrogen_ion=ids[2], aqueous_solvent=ids[0], standard_molality=1., gauge="eos")


def test_mixed_solvent_apparent_properties_without_ideal_records() -> None:
    from epcsaft import PropertyActionStatus

    ids = ("water", "ethanol", "sodium-cation", "chloride-anion")
    model = Mixture(Parameters.from_json(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=ids))
    ref = model.reference(293.15, 1e5, solvent_fractions=(0.9, 0.1, 0., 0.), ions=ids[2:], stoichiometry=(1, 1))
    result = ref.apparent_properties(background_moles=(9., 1., 0., 0.), increment_mol=0.1, final_increment_mol=0.05)
    assert result.isobaric_heat_capacity.status == result.enthalpy.status == PropertyActionStatus.MissingThermochemistry
    assert result.relative_enthalpy.status == result.volume.status == PropertyActionStatus.Available
    assert result.dilution_enthalpy is not None
    scaled = ref.apparent_properties(background_moles=(18., 2., 0., 0.), increment_mol=0.2, final_increment_mol=0.1)
    assert scaled.dilution_enthalpy is not None
    assert result.dilution_enthalpy.value is not None and scaled.dilution_enthalpy.value is not None
    assert scaled.dilution_enthalpy.value == pytest.approx(result.dilution_enthalpy.value, rel=1e-10)
    tiny = ref.apparent_properties(background_moles=(9., 1., 0., 0.), increment_mol=1e-18)
    assert tiny.volume.status == PropertyActionStatus.CentralPropertyUnavailable
    assert tiny.volume.value is not None and tiny.volume.subtraction_error is not None and tiny.volume.cause


def test_apparent_resolution_in_mixed_solvent_brine(evidence: Any) -> None:
    from epcsaft import PropertyActionStatus

    ids = ("water", "ethanol", "sodium-cation", "chloride-anion")
    model = Mixture(Parameters.from_json(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=ids))
    ref = model.reference(293.15, 1e5, solvent_fractions=(0.9, 0.1, 0., 0.), ions=ids[2:], stoichiometry=(1, 1))

    def partial_volume(brine: tuple[float, ...]) -> float:
        state = model.state(293.15, P=1e5, x=[n / sum(brine) for n in brine], phase="liquid", derived_properties=True)
        partials = state.partial_molar_volume
        assert partials and partials[2] is not None and partials[3] is not None
        return partials[2] + partials[3]

    brine = (63., 7., 1.75, 1.75)
    limit = partial_volume(brine)
    assert math.isfinite(limit) and limit > 0
    for xi in (7e-7, 1.24345e-14):
        result = ref.apparent_properties(background_moles=brine, increment_mol=xi)
        assert result.background.state is not None and result.solution.state is not None
        v = result.volume
        assert v.value is not None and v.subtraction_error is not None
        evidence.observe(f"volume/{xi}", estimate=v.value, error=v.subtraction_error, partial_sum=limit)
        assert math.isfinite(v.subtraction_error) and abs(v.value - limit) <= v.subtraction_error
        if xi == 7e-7:
            assert v.status == PropertyActionStatus.Available and v.value > v.subtraction_error
        else:
            assert v.status == PropertyActionStatus.CentralPropertyUnavailable and v.cause
            assert abs(v.value) <= v.subtraction_error

    brine = (9., 1., 0.1, 0.1)
    previous = None
    for xi in (1e-4, 1e-5, 1e-6, 1e-12):
        result = ref.apparent_properties(background_moles=brine, increment_mol=xi)
        q = result.relative_enthalpy
        assert q.value is not None and q.subtraction_error is not None
        assert math.isfinite(q.value) and math.isfinite(q.subtraction_error)
        evidence.observe(f"relative-enthalpy/{xi}", estimate=q.value, error=q.subtraction_error)
        if xi == 1e-12:
            assert q.status == PropertyActionStatus.CentralPropertyUnavailable and q.cause
            assert abs(q.value) <= q.subtraction_error
            v = result.volume
            assert v.status == PropertyActionStatus.Available and v.value is not None and v.subtraction_error is not None
            assert abs(v.value - partial_volume(brine)) <= v.subtraction_error < v.value
        else:
            assert q.status == PropertyActionStatus.Available and q.value < -q.subtraction_error
            if previous is not None:
                # On unchanged support L approaches zero linearly with the formula increment.
                assert abs(q.value - previous[0] / 10) <= q.subtraction_error + previous[1] / 10
            previous = q.value, q.subtraction_error


def test_apparent_heat_capacity_resolution_in_mixed_solvent_brine(evidence: Any) -> None:
    from epcsaft import IdealPolynomial, PropertyActionStatus
    from tests.native_inputs import record

    ids = ("water", "ethanol", "sodium-cation", "chloride-anion")
    parameters = Parameters.from_json(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=ids)
    form = IdealPolynomial([30., 0.], 300., 1000., 50.)
    thermal = record(form, form)
    thermal.component_intervals = [[], [], *thermal.component_intervals]
    model = Mixture(parameters, thermochemistry=thermal)
    ref = model.reference(293.15, 1e5, solvent_fractions=(0.9, 0.1, 0., 0.), ions=ids[2:], stoichiometry=(1, 1))
    brine = (9., 1., 0.1, 0.1)
    state = model.state(293.15, P=1e5, x=[n / sum(brine) for n in brine], phase="liquid",
                        partial_heat_capacities=True)
    partials = state.partial_molar_isobaric_heat_capacity
    assert partials and partials[2] is not None and partials[3] is not None
    limit = partials[2] + partials[3]
    assert math.isfinite(limit) and limit > 0

    previous = None
    for xi in (1e-4, 1e-5, 1e-6, 1.13e-14):
        result = ref.apparent_properties(background_moles=brine, increment_mol=xi)
        assert result.background.state is not None and result.solution.state is not None
        cp = result.isobaric_heat_capacity
        assert cp.value is not None and cp.subtraction_error is not None
        assert math.isfinite(cp.value) and math.isfinite(cp.subtraction_error) and cp.subtraction_error >= 0
        evidence.observe(f"cp/{xi}", estimate=cp.value, error=cp.subtraction_error, partial_sum=limit,
                         status=str(cp.status), cause=cp.cause)
        deviation = cp.value - limit
        if xi == 1.13e-14:
            assert abs(deviation) <= cp.subtraction_error
            if cp.value <= cp.subtraction_error:
                assert cp.status == PropertyActionStatus.CentralPropertyUnavailable and cp.cause
            continue
        assert cp.status == PropertyActionStatus.Available and cp.value > cp.subtraction_error
        # On fixed support the leading deviation is linear until endpoint noise obscures it.
        if xi in (1e-4, 1e-5):
            assert deviation > cp.subtraction_error
        if previous is not None:
            assert abs(deviation - previous[0] / 10) <= cp.subtraction_error + previous[1] / 10
        previous = deviation, cp.subtraction_error
