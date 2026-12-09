"""Exact formula conservation and native admission of generated reactions."""

from dataclasses import replace

import pytest

from epcsaft.equilibrium import Reaction, compile_problem, generate_reaction_basis
from tests.native_inputs import MEA, nominally_unloaded_mea_liquid


def test_fractional_coefficients_become_primitive_integers() -> None:
    formulas = {"H2": {"H": 2}, "O2": {"O": 2}, "H2O": {"H": 2, "O": 1}, "H2O2": {"H": 2, "O": 2}}
    charges = dict.fromkeys(formulas, 0)
    basis = generate_reaction_basis(formulas, charges, ["O2", "H2"])
    assert basis == [
        {"H2": -2, "O2": -1, "H2O": 2},
        {"H2": -1, "O2": -1, "H2O2": 1},
    ]
    assert all(type(nu) is int for reaction in basis for nu in reaction.values())
    assert generate_reaction_basis({"H2": formulas["H2"]}, {"H2": 0}, ["H2"]) == []


def test_water_dissociation_with_redundant_charge_row() -> None:
    formulas = {"H2O": {"H": 2, "O": 1}, "H+": {"H": 1}, "OH-": {"O": 1, "H": 1}}
    assert generate_reaction_basis(formulas, {"H2O": 0, "H+": 1, "OH-": -1}, ["H2O", "H+"]) == [
        {"H2O": -1, "H+": 1, "OH-": 1},
    ]


def test_charge_can_supply_an_independent_row() -> None:
    formulas = {"Na": {"Na": 1}, "Na+": {"Na": 1}, "Cl": {"Cl": 1}, "Cl-": {"Cl": 1}}
    charges = {"Na": 0, "Na+": 1, "Cl": 0, "Cl-": -1}
    assert generate_reaction_basis(formulas, charges, ["Cl", "Na", "Na+"]) == [
        {"Na": -1, "Na+": 1, "Cl": -1, "Cl-": 1},
    ]


def test_dependent_primary_species_are_named() -> None:
    formulas = {"H2": {"H": 2}, "H": {"H": 1}, "O2": {"O": 2}}
    charges = dict.fromkeys(formulas, 0)
    with pytest.raises(ValueError, match=r"'H2'.*'H'"):
        generate_reaction_basis(formulas, charges, ["H2", "H"])
    with pytest.raises(ValueError, match=r"dependent primary species .*'H2'.*'H'"):
        generate_reaction_basis(formulas, charges, ["H2", "H", "O2"])


def test_zero_element_and_charge_species_are_rejected() -> None:
    with pytest.raises(ValueError, match=r"'argon'"):
        generate_reaction_basis({"H2": {"H": 2}, "argon": {}}, {"H2": 0, "argon": 0}, ["H2"])
    with pytest.raises(ValueError, match=r"'argon'"):
        generate_reaction_basis({"H2": {"H": 2}, "argon": {"Ar": 0}}, {"H2": 0, "argon": 0}, ["H2"])


def test_mea_basis_matches_native_rank_and_preserves_reference_moieties() -> None:
    # Atom counts from the molecular formulas in the nine-species MEA declaration.
    formulas = dict(zip(MEA, (
        {"C": 1, "O": 2}, {"C": 2, "H": 7, "N": 1, "O": 1}, {"H": 2, "O": 1},
        {"C": 2, "H": 8, "N": 1, "O": 1}, {"C": 3, "H": 6, "N": 1, "O": 3},
        {"C": 1, "H": 1, "O": 3}, {"C": 1, "O": 3}, {"H": 3, "O": 1}, {"H": 1, "O": 1},
    ), strict=True))
    charges = dict(zip(MEA, (0, 0, 0, 1, -1, -1, -2, 1, -1), strict=True))
    primary = (*MEA[:3], "hydronium-cation")
    basis = generate_reaction_basis(formulas, charges, primary)
    assert len(basis) == len(MEA) - 4 == 5
    for reaction in basis:
        for element in ("C", "H", "N", "O"):
            assert sum(nu * formulas[name].get(element, 0) for name, nu in reaction.items()) == 0
        assert sum(nu * charges[name] for name, nu in reaction.items()) == 0
        # Retained MEA and CO2 inventories (N and C - 2N, respectively).
        mea = sum(reaction.get(name, 0) for name in ("monoethanolamine", "protonated-monoethanolamine", "carbamate-anion"))
        co2 = sum(reaction.get(name, 0) for name in ("carbon-dioxide", "carbamate-anion", "bicarbonate-anion", "carbonate-anion"))
        assert (mea, co2) == (0, 0)

    model, reference = nominally_unloaded_mea_liquid()
    # Unit K on the density basis is a manufactured target for compilation only.
    generated = replace(reference, neutral_reference=None,
                        reactions=[Reaction(reaction, equilibrium_constant=1.0) for reaction in basis])
    for declaration in (generated, reference):
        compiled = compile_problem(model, declaration)
        rank = next(record.rank for record in compiled.rank_records
                    if record.basis == "reaction_stoichiometry_absolute_svd")
        assert rank == len(basis)
