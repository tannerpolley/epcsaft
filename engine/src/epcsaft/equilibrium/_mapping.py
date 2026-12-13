"""Read named equilibrium declarations without compiling or solving them."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import cast

from .. import _core
from .._declarations import array as _array, mapping as _mapping, set_fields as _set_fields
from .problem import (
    _TARGETS, Amounts, Discover, Feed, Free, MassFractions, Molalities,
    MoleFractions, NeutralReference, Phase, Pinned, Problem, Reaction,
)


def problem_from_mapping(mapping: Mapping[str, object]) -> Problem:
    allowed = {
        "phases", "T", "P", "feed", "prescribed_liquid_composition", "reactions", "standard_gibbs_j_per_mol",
        "topology_declared", "row_tolerance", "neutral_reference", *_TARGETS,
    }
    if unknown := set(mapping) - allowed:
        raise _core.ParameterError(f"unknown Problem key {', '.join(sorted(map(str, unknown)))}")
    phases = mapping.get("phases")
    if not isinstance(phases, Discover):
        phases = Discover() if phases == "discover" else tuple(map(_phase_from_mapping, _records(phases, "phases")))
    prescribed, feed = (mapping.get(key) for key in ("prescribed_liquid_composition", "feed"))
    feed = _feed_from_mapping(feed) if prescribed is None or feed is not None else None
    reactions = tuple(map(_reaction_from_mapping, _records(mapping.get("reactions", ()), "reactions")))
    topology = mapping.get("topology_declared")
    if not isinstance(topology, bool | None):
        raise _core.ParameterError(f"topology_declared must be a bool, got {topology!r}")
    return _set_fields(
        Problem(
            phases=phases, T=_intensive_from_mapping(mapping.get("T"), "T"), P=_intensive_from_mapping(mapping.get("P"), "P"),
            feed=feed, reactions=reactions, topology_declared=topology,
            prescribed_liquid_composition=None if prescribed is None else cast(Mapping[str, float], _record(prescribed, "prescribed_liquid_composition")),
            standard_gibbs_j_per_mol=tuple(cast(Sequence[float], mapping.get("standard_gibbs_j_per_mol", ()))),
            neutral_reference=_neutral_reference_from_mapping(mapping.get("neutral_reference")),
        ),
        **{name: mapping[name] for name in (*_TARGETS, "row_tolerance") if name in mapping},
    )


def _records(value: object, name: str) -> Sequence[Mapping[str, object]]:
    return tuple(_record(item, name) for item in _array(value, name, sequence=True))


def _record(value: object, name: str) -> Mapping[str, object]:
    return _mapping(value, name, entries=True)


def _neutral_reference_from_mapping(value: object) -> NeutralReference | None:
    if value is None or isinstance(value, NeutralReference):
        return value
    record = _record(value, "neutral_reference")
    solvent, ratios = record.get("solvent"), record.get("solute_molality_ratios")
    if not isinstance(solvent, str) or not isinstance(ratios, Mapping) or "standard_molality_mol_per_kg" not in record:
        raise _core.ParameterError("neutral_reference requires solvent, solute_molality_ratios and standard_molality_mol_per_kg")
    return NeutralReference(solvent=solvent, solute_molality_ratios=ratios,
                            standard_molality_mol_per_kg=cast(float, record["standard_molality_mol_per_kg"]),
                            species_reference=cast(Mapping[str, _core.SpeciesReference] | None, record.get("species_reference")))


def _reaction_reference_from_mapping(value: object) -> _core.ReactionReference | None:
    if value is None or isinstance(value, _core.ReactionReference):
        return value
    record = _record(value, "reaction reference")
    basis = record.get("source_basis")
    if isinstance(basis, str):
        basis = getattr(_core.ReferenceSourceBasis, basis, None)
    if not isinstance(basis, _core.ReferenceSourceBasis):
        raise _core.ParameterError("reaction reference requires an explicit source_basis")
    return _core.ReactionReference(basis, cast(float | None, record.get("reference_pressure_pa")))


def _phase_from_mapping(value: Mapping[str, object]) -> Phase:
    amount_value = {"status": "free"} if value.get("amount") is None else value.get("amount")  # omitted: free
    if not isinstance(amount_value, Mapping):
        raise _core.ParameterError(f"phase {value.get('name')} amount must be a mapping, got {amount_value!r}")
    status, guess = amount_value.get("status"), amount_value.get("guess")
    if status == "pinned" and amount_value.get("value") is not None:
        amount: Free | Pinned = Pinned(float(amount_value["value"]))
    elif status == "free":
        amount = Free(None if guess is None else float(guess))
    else:
        raise _core.ParameterError(f"pinned amount of phase {value.get('name')} requires a value" if status == "pinned" else f"unknown amount status {status}")
    return Phase(
        str(value.get("name", "")),
        support=cast(Sequence[str] | None, value.get("support")),
        amount=amount,
        kind=cast(str | None, value.get("kind")),
        composition_guess=cast(Sequence[float], value.get("composition_guess", ())),
        packing_guess=cast(float | None, value.get("packing_guess")),
    )


def _intensive_from_mapping(value: object, name: str) -> float | Free:
    if isinstance(value, Mapping) and value.get("free") is True:
        guess = value.get("guess")
        return Free(None if guess is None else float(guess))
    if isinstance(value, Mapping):
        value = value.get("value")  # a fixed intensive value is never defaulted
    if isinstance(value, (int, float)):
        return float(value)
    raise _core.ParameterError(f"missing {name} value")


def _feed_from_mapping(value: object) -> Feed:
    record = _record(value, "feed")
    values = cast(Mapping[str, float], record.get("values"))
    basis = record.get("basis")
    constructors = {"mole_fractions": MoleFractions, "amounts": Amounts, "mass_fractions": MassFractions}
    if isinstance(basis, str) and basis in constructors:
        return constructors[basis](values)
    if basis == "molalities":
        if "solvent_mass_kg" not in record:
            raise _core.ParameterError("missing solvent_mass_kg")
        return Molalities(
            values,
            solvent=cast(Sequence[str], record.get("solvent", ())),
            solvent_mass_kg=cast(float, record["solvent_mass_kg"]),
        )
    raise _core.ParameterError(f"unknown feed basis {basis}; expected mole_fractions/amounts/mass_fractions/molalities")


def _reaction_from_mapping(value: Mapping[str, object]) -> Reaction:
    if (stoichiometry := value.get("stoichiometry")) is None:
        raise _core.ParameterError("reaction stoichiometry is required")
    return Reaction(
        cast(Mapping[str, float], stoichiometry), name=str(value.get("name", "")),
        reference=_reaction_reference_from_mapping(value.get("reference")),
        equilibrium_constant=cast(float | None, value.get("equilibrium_constant")),
        affinity_j_per_mol=cast(float | None, value.get("affinity_j_per_mol")),
        correlation=cast(_core.ReactionLogPolynomial | None, value.get("correlation")),
    )
