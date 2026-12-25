"""Read named equilibrium declarations without compiling or solving them."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Set
from dataclasses import fields
from numbers import Real
from typing import Any, cast

from .. import _core
from .._declarations import array, mapping, set_fields
from .._units import TARGET_UNITS, si, values
from .problem import (
    Fugacity, PartialPressure, WaterActivity, PH, Redox, HalfReaction, LoadingRatio, Titrant,
    Amounts, Discover, Feed, Free, MassFractions, Molalities, MoleFractions,
    NeutralReference, Phase, Pinned, Saturated, Problem, Reaction, ReactionLogPolynomial,
    ReactionReference, Cage, CageHydrate, GuestOccupancy, Solid,
)


def _record(value: object, name: str, *keys: str) -> dict[str, Any]:
    record = dict(mapping(value, name))
    if keys and (unknown := record.keys() - set(keys)):
        raise _core.ParameterError(f"unknown {name} key {', '.join(sorted(map(str, unknown)))}")
    return record


def _choice[T](kind: type[T], value: object, name: str) -> T:
    if isinstance(value, str):
        value = getattr(kind, value, None)
    if not isinstance(value, kind):
        raise _core.ParameterError(f"invalid {name}, expected a {kind.__name__} member")
    return value


def problem_from_mapping(declaration: Mapping[str, object]) -> Problem:
    # Pass keywords through the typed constructors for defaults and unknown-key checks.
    data = _record(declaration, "Problem", *(field.name for field in fields(Problem)))
    try:
        for key in ("T", "P"):
            data[key] = _intensive(data.get(key), key)
        if not isinstance(data.get("topology_declared"), bool | None):
            raise _core.ParameterError("topology_declared must be a bool or None")
        if not isinstance(data.get("azeotrope", False), bool):
            raise _core.ParameterError("azeotrope must be a bool")
        for key in (*TARGET_UNITS, "row_tolerance"):
            if data.get(key) is not None:
                _scalar(data[key], key)
        if isinstance(data.get("standard_gibbs_j_per_mol"), (Mapping, str, bytes)):
            raise _core.ParameterError("standard_gibbs_j_per_mol must be a sequence")
        phases = data.get("phases", ())
        if isinstance(phases, str) and phases == "discover":
            data["phases"] = Discover()
        elif isinstance(phases, Mapping):
            discovery = _record(phases, "discovery")
            if discovery.get("trials") is not None:
                discovery["trials"] = _phases(discovery["trials"])
            data["phases"] = Discover(**discovery)
        elif not isinstance(phases, Discover) and phases is not None:
            data["phases"] = _phases(phases)
        if (feed := data.get("feed")) is not None and not isinstance(feed, Feed):
            data["feed"] = _feed(feed)
        if (composition := data.get("prescribed_liquid_composition")) is not None:
            mapping(composition, "prescribed_liquid_composition")
        if (neutral := data.get("neutral_reference")) is not None and not isinstance(neutral, NeutralReference):
            data["neutral_reference"] = _neutral_reference(neutral)
        for key, cls in (("critical", _core.CriticalDeclaration), ("spinodal", _core.SpinodalDeclaration)):
            if (seed := data.get(key)) is not None and not isinstance(seed, cls):
                data[key] = _seed(seed, key, cls)
        if (condition := data.get("envelope")) is not None and not isinstance(condition, _core.EnvelopeCondition):
            record = _record(condition, "envelope", "kind", "component", "target")
            record["kind"] = _choice(_core.EnvelopeCoordinate, record["kind"], "envelope kind")
            record["target"] = _number(record["target"], "", "envelope target")
            if record["kind"] == _core.EnvelopeCoordinate.LogK or "component" in record:
                _scalar(record["component"], "envelope component")
            data["envelope"] = set_fields(_core.EnvelopeCondition(), **record)
        if data.get("reactions") is not None:
            data["reactions"] = [_reaction(item) for item in array(data["reactions"], "reactions")]
        if data.get("titrants") is not None:
            data["titrants"] = [_titrant(item) for item in array(data["titrants"], "titrants")]
        if data.get("solids") is not None:
            data["solids"] = [_solid(item) for item in array(data["solids"], "solids")]
        return Problem(**data)
    except (KeyError, TypeError) as error:
        raise _core.ParameterError(f"invalid Problem declaration: {error}") from error


def _seed[T](seed: object, key: str, cls: type[T]) -> T:
    keys = ["density_guess_mol_per_m3", "mode_guess"]
    if key == "spinodal":
        keys.append("density_nodes")
    record = _record(seed, key, *keys)
    if "density_guess_mol_per_m3" in record:
        record["density_guess_mol_per_m3"] = _number(record["density_guess_mol_per_m3"], "mol/m**3", "density_guess_mol_per_m3")
    for field, unit in (("mode_guess", ""), ("density_nodes", "mol/m**3")):
        if field in record:
            if isinstance(record[field], (Mapping, Set, str, bytes, bytearray)):
                raise _core.ParameterError(f"{field} must be an ordered numeric sequence")
            record[field] = [_scalar(item, field) for item in values(record[field], unit, field)]
    return set_fields(cls(), **record)


def _neutral_reference(neutral: object) -> NeutralReference:
    ref = _record(neutral, "neutral_reference")
    if not isinstance(ref["solvent"], str):
        raise _core.ParameterError("neutral_reference requires a solvent name")
    mapping(ref["solute_molality_ratios"], "solute_molality_ratios")
    if (choices := ref.get("species_reference")) is not None:
        ref["species_reference"] = {
            name: _choice(_core.SpeciesReference, choice, "species_reference")
            for name, choice in mapping(choices, "species_reference").items()
        }
    return NeutralReference(**ref)


def _scalar(value: object, name: str) -> float:
    if isinstance(value, bool) or not (isinstance(value, Real) or hasattr(value, "m_as")):
        raise _core.ParameterError(f"{name} requires a number or quantity")
    return cast(float, value)


def _number(value: object, unit: str, name: str) -> float:
    return cast(float, si(_scalar(value, name), unit, name))


def _intensive(value: object, name: str) -> float | Free:
    if isinstance(value, Free):
        return value
    if isinstance(value, Mapping):
        free = value.get("free", False)
        if not isinstance(free, bool):
            raise _core.ParameterError(f"{name}.free must be a bool")
        record = _record(value, name, "free", "guess" if free else "value")
        if free:
            guess = record.get("guess")
            return Free(None if guess is None else _scalar(guess, name))
        value = record.get("value")
    if value is None:
        raise _core.ParameterError(f"missing {name} value")
    return _scalar(value, name)


def _amount(value: object) -> Free | Pinned | Saturated:
    if value is None:
        return Free()
    if isinstance(value, Free | Pinned | Saturated):
        return value
    record = _record(value, "amount")
    status = record.pop("status", None)
    if status == "saturated":
        return Saturated(**record)
    if status == "free":
        return Free(**record)
    if status == "pinned":
        if record.get("value") is None:
            raise _core.ParameterError("pinned amount requires a value")
        _scalar(record["value"], "pinned amount")
        return Pinned(**record)
    raise _core.ParameterError(f"unknown amount status {status}")


def _phases(value: object) -> list[Phase]:
    phases = []
    for item in array(value, "phases"):
        if isinstance(item, Phase):
            phases.append(item)
            continue
        phase = _record(item, "phase")
        if phase.get("support") is not None:
            array(phase["support"], "support")
        if isinstance(phase.get("composition_guess"), (str, bytes)):
            raise _core.ParameterError("composition_guess requires a sequence or mapping")
        if "pressure_offset_pa" in phase:
            phase["pressure_offset_pa"] = _intensive(phase["pressure_offset_pa"], "pressure_offset_pa")
        if phase.get("volume_m3") is not None:
            _scalar(phase["volume_m3"], "volume_m3")
        if "confined_carriers" in phase:
            array(phase["confined_carriers"], "confined_carriers")
        phase["amount"] = _amount(phase.get("amount"))
        phases.append(Phase(**phase))
    return phases


def _feed(value: object) -> Feed:
    record = _record(value, "feed")
    basis = record.pop("basis", None)
    constructors: dict[str, type[Feed]] = {
        "mole_fractions": MoleFractions, "amounts": Amounts, "mass_fractions": MassFractions, "molalities": Molalities,
    }
    if not isinstance(basis, str) or basis not in constructors:
        raise _core.ParameterError(f"unknown feed basis {basis}; expected mole_fractions/amounts/mass_fractions/molalities")
    mapping(record["values"], "feed values")
    if "solvent" in record:
        array(record["solvent"], "solvent")
    return constructors[basis](**record)


def _chemistry(value: object, name: str) -> dict[str, Any]:
    record = _record(value, name)
    if (ref := record.get("reference")) is not None and not isinstance(ref, _core.ReactionReference):
        reference = _record(ref, "reaction reference")
        reference["source_basis"] = _choice(_core.ReferenceSourceBasis, reference.get("source_basis"), "source_basis")
        record["reference"] = ReactionReference(**reference)
    if (law := record.get("correlation")) is not None and not isinstance(law, _core.ReactionLogPolynomial):
        record["correlation"] = ReactionLogPolynomial(**_record(law, "correlation"))
    return record


def _titrant(value: object) -> Titrant:
    if isinstance(value, Titrant):
        return value
    record = _record(value, "titrant")
    mapping(record["direction"], "titrant direction")
    for key in ("lower_mol", "upper_mol", "seed_mol"):
        _scalar(record[key], key)
    kinds = {"fugacity": Fugacity, "partial_pressure": PartialPressure, "water_activity": WaterActivity,
             "ph": PH, "redox": Redox, "loading_ratio": LoadingRatio}
    if not isinstance(record["condition"], tuple(kinds.values())):
        c = _record(record["condition"], "open condition")
        kind = c.pop("kind")
        if kind not in kinds:
            raise _core.ParameterError(f"unknown open condition {kind!r}")
        for key in ("pa", "value", "pe", "eh_v"):
            if c.get(key) is not None:
                _scalar(c[key], key)
        if kind == "redox" and not isinstance(c["half_reaction"], HalfReaction):
            half = _chemistry(c["half_reaction"], "half reaction")
            mapping(half["stoichiometry"], "half-reaction stoichiometry")
            _scalar(half["nu_e"], "nu_e")
            c["half_reaction"] = HalfReaction(**half)
        if kind == "loading_ratio":
            for key in ("numerator", "denominator"):
                mapping(c[key], key)
        record["condition"] = kinds[kind](**c)
    return Titrant(**record)


def _reaction(value: object) -> Reaction:
    if isinstance(value, Reaction):
        return value
    record = _chemistry(value, "reaction")
    mapping(record["stoichiometry"], "reaction stoichiometry")
    return Reaction(**record)


def _guest(value: object) -> GuestOccupancy:
    if isinstance(value, GuestOccupancy):
        return value
    law = _record(value, "guest occupancy")
    kind = law.pop("kind", None)
    if kind == "Excluded" and not law:
        return GuestOccupancy.Excluded()
    if kind == "TwoParameter":
        return GuestOccupancy.TwoParameter(**law)
    raise _core.ParameterError("guest occupancy requires Excluded or TwoParameter")


def _solid(value: object) -> Solid:
    if isinstance(value, Solid):
        return value
    record = _chemistry(value, "solid")
    mapping(record["formula"], "solid formula")
    if record.get("reference") is None:
        raise _core.ParameterError("solid requires a reaction reference")
    record["amount"] = _amount(record.get("amount"))
    if "calorics" in record:
        record["calorics"] = [_interval(item) for item in array(record["calorics"], "calorics")]
    if (block := record.get("cage")) is not None and not isinstance(block, CageHydrate):
        sites = _record(block, "cage hydrate", "cages")
        cages = []
        for item in array(sites["cages"], "cages"):
            site = _record(item, "cage", "multiplicity_per_water", "guests")
            guests = mapping(site["guests"], "guests")
            cages.append(Cage(site["multiplicity_per_water"], {name: _guest(law) for name, law in guests.items()}))
        record["cage"] = CageHydrate(cages)
    return Solid(**record)


def _interval(value: object) -> _core.IdealInterval:
    if isinstance(value, _core.IdealInterval):
        return value
    interval = _record(value, "caloric interval", "lower", "upper", "lower_inclusive", "upper_inclusive", "correlation")
    for key in ("lower", "upper"):
        interval[key] = _number(interval[key], "K", key)
    if not isinstance(interval["correlation"], _core.IdealCorrelation):
        data = _record(interval["correlation"], "ideal correlation", "form", "source_pressure")
        form = data["form"]
        if isinstance(form, Mapping):
            form = _ideal_form(form)
        interval["correlation"] = _core.IdealCorrelation(form, _number(data["source_pressure"], "Pa", "source_pressure"))
    return _core.IdealInterval(**interval)


def _ideal_form(value: Mapping[str, object]) -> _core.IdealForm:
    data = _record(value, "caloric form")
    kind = data.pop("kind")
    coefficients = data.pop("coefficients")
    constructor: Callable[..., _core.IdealForm]
    cp = "J/(mol*K)"
    if kind == "shomate":
        units = [cp] * 5 + ["kJ/mol", cp, "kJ/mol"]
        data["formation_enthalpy"] = _number(data["formation_enthalpy"], "J/mol", "formation_enthalpy")
        constructor = _core.IdealShomate
    elif kind in ("polynomial", "dippr107"):
        units = ([f"J/(mol*K**{i + 1})" for i in range(len(coefficients))] if kind == "polynomial"
                 else [cp, cp, "K", cp, "K"])
        for field, unit in (("reference_temperature", "K"), ("reference_enthalpy", "J/mol"), ("reference_entropy", cp)):
            data[field] = _number(data[field], unit, field)
        constructor = _core.IdealPolynomial if kind == "polynomial" else _core.IdealDIPPR107
    elif kind in ("nasa7", "nasa9"):
        units = (["K**2", "K"] if kind == "nasa9" else []) + ["", "1/K", "1/K**2", "1/K**3", "1/K**4", "K", ""]
        constructor = _core.IdealNASA7 if kind == "nasa7" else _core.IdealNASA9
    else:
        raise _core.ParameterError(f"unknown caloric form {kind}")
    if isinstance(coefficients, (Mapping, Set, str, bytes)) or len(coefficients) != len(units):
        raise _core.ParameterError(f"{kind} requires {len(units)} coefficients")
    converted = [si(_scalar(c, "coefficient"), unit, "coefficient", increment=True)
                 for c, unit in zip(coefficients, units, strict=True)]
    return constructor(converted, **data)
