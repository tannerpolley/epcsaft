"""Python interfaces for a CAPE-OPEN Thermo 1.1-style property package."""

from __future__ import annotations

from collections.abc import Iterable, Iterator as _Iterator, Sequence
from contextlib import contextmanager as _contextmanager
from enum import IntEnum, IntFlag
from math import exp, isfinite
from numbers import Real
from typing import Any, NamedTuple, cast

from . import _core
from .eos import GAS_CONSTANT_J_PER_MOL_K, Mixture, Pure
from .equilibrium import Amounts, Discover, NeutralReference, Phase, Reaction, Solid
from .interfacial import planar_interface as _planar_interface
from .packet_lookup import _selected_packet_identifiers
from .parameters import Parameters, document_mapping
from .state_point import (
    STATE_INPUT_PAIRS, STATE_PROPERTY_DERIVATIVES, StatePoint, StatePointError, _DERIVATIVE_NAMES, _FIELDS,
    _CALORICS, _MOLAR_CALORIC_TOTALS, _MOLAR_TARGETS, _NAMES, _NO_OBSERVABLE, _PHASE_INPUTS, _Phase, _REASONS, _aggregation, _as_vector,
    _chemistry_fields, _identifier, _property_derivative_spec, _property_refusal, admit_state_input_pair,
)

type _Constant = str | float | int


class ECapeRoot(Exception):
    """Base of the CAPE-OPEN error hierarchy."""


class ECapeUser(ECapeRoot):
    """Error that can be reported to the client."""


class ECapeData(ECapeUser):
    """Error in supplied data."""


class ECapeBadArgument(ECapeData):
    """Error in a method argument."""


class ECapeInvalidArgument(ECapeBadArgument):
    """An argument does not meet the method's contract."""


class ECapeOutOfBounds(ECapeBadArgument):
    """An argument falls outside an accepted range."""


class ECapeImplementation(ECapeUser):
    """Error reporting a capability limit."""


class ECapeNoImpl(ECapeImplementation):
    """The method is unsupported."""


class ECapeLimitedImpl(ECapeImplementation):
    """The method does not support the requested operation."""


class ECapeComputation(ECapeUser):
    """Error in preparing or performing an operation."""


class ECapeFailedInitialisation(ECapeComputation):
    """An operation's prerequisites are missing or incompatible."""


class ECapeSolvingError(ECapeComputation):
    """The solve failed."""


class ECapeBadInvOrder(ECapeComputation):
    """The method was called out of order."""


class ECapeThrmPropertyNotAvailable(ECapeUser):
    """A requested property value is unavailable."""

    propVals: tuple[_Constant | None, ...] | None = None


class CapePhaseStatus(IntEnum):
    """Status of a present phase."""

    Cape_UnknownPhaseStatus = 0
    Cape_AtEquilibrium = 1
    Cape_Estimates = 2


class CapeCalculationCode(IntFlag):
    """Flags selecting fugacity coefficient outputs."""

    CAPE_NO_CALCULATION = 0
    CAPE_LOG_FUGACITY_COEFFICIENTS = 1
    CAPE_T_DERIVATIVE = 2
    CAPE_P_DERIVATIVE = 4
    CAPE_MOLE_NUMBERS_DERIVATIVES = 8


_MATERIAL_METHODS = (
    "ClearAllProps",
    "CreateMaterial",
    "CopyFromMaterial",
    "GetPresentPhases",
    "GetOverallProp",
    "GetOverallTPFraction",
    "GetSinglePhaseProp",
    "GetTPFraction",
    "GetTwoPhaseProp",
    "SetOverallProp",
    "SetPresentPhases",
    "SetSinglePhaseProp",
    "SetTwoPhaseProp",
)
_FORWARDED_GETTERS = (
    "GetTDependentPropList", "GetPDependentPropList", "GetTDependentProperty", "GetPDependentProperty",
    "GetCompoundList",
    "GetNumCompounds",
    "GetCompoundConstant",
    "GetConstPropList",
    "GetNumPhases",
    "GetPhaseList",
    "GetPhaseInfo",
    "GetUniversalConstantList",
    "GetUniversalConstant",
)
_STATE_INPUTS = tuple(name.casefold() for name in _PHASE_INPUTS if name != "phaseFraction")
_COMPOUND_VECTORS = (
    "fraction", "flow", "kvalue", "logkvalue", "fugacity", "fugacitycoefficient", "logfugacitycoefficient",
)
_EXTENSIVE_TARGETS = {f"epcsaft:{name}": name for name in _MOLAR_CALORIC_TOTALS.values()}
_SOLID_VALUES = ("solid_amounts", "solid_affinity_decades")
_SCALAR_PROPS = (
    "temperature", "pressure", "phasefraction", "totalflow",
    "enthalpy", "entropy", "internalenergy", "volume", "density",
    *_EXTENSIVE_TARGETS, "epcsaft:amounts", *(f"epcsaft:{name}" for name in _SOLID_VALUES),
)
_LN_PHI = "logFugacityCoefficient"
_AXES = (".Dtemperature", ".Dpressure")
_SINGLE_PHASE_PROPS = {
    name.casefold(): (name, _FIELDS.get(name.split(".")[0], (None, None, "Mole"))[2])
    for name in (*_FIELDS, *(prop + suffix for prop in (*_CALORICS, "volume", _LN_PHI)
                             for suffix in (*_AXES, ".Dmoles")))
}
_SINGLE_PHASE_PROPS.update({
    name.casefold(): (name, "Mass")
    for prop in (*_CALORICS, "density", "volume", "gibbsEnergy")
    for suffix in (("",) if prop == "gibbsEnergy" else ("", *_AXES))
    for name in (prop + ".Mass" + suffix,)
})
_TRANSPORT = {"viscosity": _core.PropertyObservable.Viscosity,
              "thermalConductivity": _core.PropertyObservable.ThermalConductivity}
_SINGLE_PHASE_PROPS.update({
    name.casefold(): (name, None) for prop in _TRANSPORT for suffix in ("", *_AXES, ".Dmoles")
    for name in (prop + suffix,)
})
_PAIR_PROPS = {name.casefold(): name for prop in ("kvalue", "logKvalue") for axis in ("", *_AXES)
               for name in (prop + axis,)}
_PAIR_PROPS["surfacetension"] = "surfaceTension"
_IDEAL = {"idealGasHeatCapacity": "ideal_isobaric_heat_capacity", "idealGasEnthalpy": "ideal_enthalpy",
          "idealGasEntropy": "ideal_entropy"}
_SATURATION = ("vaporPressure", "liquidDensity", "liquidVolume", "volumeOfLiquid", "heatOfVaporization")
_BOILING = "boilingPointTemperature"


def _pure_values(model: Mixture, component: str, props: Sequence[str], value: float) -> dict[str, float | None]:
    """Project only the requested component. Pure values need no active parameter directions."""
    i = model.component_ids.index(component)
    if model.parameters.charge_numbers[i]:
        return {}
    results: dict[str, float | None] = {}
    thermo = model._model.thermochemistry
    try:
        if len(model.component_ids) > 1:
            try:
                selected = Parameters.from_mapping(document_mapping(model.parameters), components=[component])
            except ValueError:
                return results
            if thermo is not None:
                refs = [thermo.formation_references[i]] if thermo.formation_references else []
                thermo = _core.ThermochemistryRecord(thermo.standard_pressure, [thermo.component_intervals[i]], refs)
            options = {r["name"]: r["value"] for r in model._model.solver_options if r["value"] != r["default"]}
            model = Pure(selected, thermochemistry=thermo, solver_options=options)
    except (_core.ParameterError, _core.EosError):
        return results
    if thermo is not None and _IDEAL.keys() & set(props):
        # The ideal entropy field is at the state's density. Set rho RT = P°.
        try:
            state = model.state(value, rho=thermo.standard_pressure / (GAS_CONSTANT_J_PER_MOL_K * value), x=(1.0,))
            results.update({name: getattr(state, field) for name, field in _IDEAL.items()})
        except (_core.ParameterError, _core.EosError):
            pass
    try:
        if _BOILING in props:
            sat = _core.pure_saturation_temperature(model._model, value)
            if sat.available:
                results[_BOILING] = sat.temperature_k
        elif set(props).intersection(_SATURATION):
            sat = _core.pure_saturation_pressure(model._model, value)
            if sat.available:
                rho = sat.liquid_density_mol_per_m3
                results.update(vaporPressure=sat.pressure_pa, liquidDensity=rho, liquidVolume=1.0 / rho, volumeOfLiquid=1.0 / rho)
                if "heatOfVaporization" in props:
                    # Ideal enthalpy cancels at common T, even without a caloric reference.
                    vapor = model.state(value, rho=sat.vapor_density_mol_per_m3, x=(1.0,))
                    liquid = model.state(value, rho=rho, x=(1.0,))
                    results["heatOfVaporization"] = vapor.residual_enthalpy - liquid.residual_enthalpy
    except (_core.ParameterError, _core.EosError):
        pass
    return results


type _Owner = str | tuple[str, str] | None
type _Values = tuple[float, ...]
type _IdentifierColumn = tuple[str | None, ...] | None
type _FlashSpec = tuple[str, str | None, object, object]
type _FlashPhase = Phase | tuple[Phase, ...] | Discover | None
type _PhaseDeclaration = Phase | Solid
_FLASH_IDENTIFIERS = (
    _NAMES.keys() | _EXTENSIVE_TARGETS.keys() | _REASONS.keys() | _DERIVATIVE_NAMES.keys()
    | {"flow", "totalflow", "ph", "poh", "dissociationconstant"}
    | {name.casefold() for pair in STATE_INPUT_PAIRS for name in pair}
)


@_contextmanager
def _material_errors(method: str, refusal: type[ECapeRoot] | None = None) -> _Iterator[None]:
    try:
        yield
    except ECapeRoot as error:
        raise (refusal or type(error))(f"{method}: {error}") from error


def _flash_specs(method: str, first: object, second: object, solution: object) -> tuple[_FlashSpec, ...]:
    if not isinstance(solution, str) or solution.casefold() not in ("unspecified", "normal", "retrograde"):
        raise ECapeInvalidArgument(f"{method}: invalid solutionType {solution!r}")
    specs = []
    for spec in (first, second):
        if not isinstance(spec, Sequence) or isinstance(spec, (str, bytes)) or len(spec) not in (3, 4):
            raise ECapeInvalidArgument(f"{method}: each specification requires three or four items")
        key, basis = MaterialObject._qualifiers(method, spec[0], spec[1])
        compound = spec[3] if len(spec) == 4 else None
        if compound is not None and not isinstance(compound, str):
            raise ECapeInvalidArgument(f"{method}: expected a single compound identifier")
        specs.append((key, basis, spec[2], compound))
    return tuple(specs)


def _check_density_branch(method: str, state: _core.State) -> None:
    if state.density_branch_mismatch:
        raise ECapeThrmPropertyNotAvailable(
            f"{method}: density_branch_mismatch ({state.requested_density_branch} to {state.returned_density_branch})"
        )


class _CompoundRow(NamedTuple):
    charge: int
    molecularWeight: float
    casRegistryNumber: str | None
    chemicalFormula: str | None
    iupacName: str | None
    SMILESformula: str | None


def _compound_rows(parameters: Parameters) -> dict[str, _CompoundRow]:
    selection = parameters.packet_selection
    identifiers = _selected_packet_identifiers(*selection) if selection else {}
    rows = {}
    for component, charge, mass in zip(
        parameters.component_ids, parameters.charge_numbers, parameters.molar_masses, strict=True
    ):
        rows[component] = _CompoundRow(charge, mass * 1000, *identifiers.get(component, (None, None, None, None)))
    return rows


def _identifier_column(values: Iterable[str | None]) -> _IdentifierColumn:
    column = tuple(values)
    return column if any(value is not None for value in column) else None


class MaterialObject:
    """Store supplied values and phase statuses on a package's configuration."""

    def __init__(self, package: PropertyPackage) -> None:
        self._package = package
        self._values: dict[tuple[_Owner, str], tuple[str | None, _Values]] = {}
        self._coexistence: dict[str, _Phase] = {}
        self._present: dict[str, CapePhaseStatus] = {}

    def __getattr__(self, name: str) -> Any:
        if name in _FORWARDED_GETTERS:
            return getattr(self._package, name)
        raise AttributeError(name)

    def _invalidate_coexistence(self) -> None:
        self._coexistence.clear()
        for key in tuple(self._values):
            if key[1] == "surfacetension":
                del self._values[key]

    def ClearAllProps(self) -> None:
        self._coexistence.clear()
        self._values.clear()
        self._present.clear()

    def CreateMaterial(self) -> MaterialObject:
        return MaterialObject(self._package)

    def CopyFromMaterial(self, source: object) -> None:
        if (
            not isinstance(source, MaterialObject)
            or source._package._component_ids != self._package._component_ids
            or source._package.GetPhaseList() != self._package.GetPhaseList()
        ):
            raise ECapeFailedInitialisation("CopyFromMaterial: incompatible material configuration")
        self._values = source._values.copy()
        self._present = source._present.copy()
        if source._package is self._package:
            self._coexistence = source._coexistence.copy()
        else:
            self._invalidate_coexistence()

    def GetPresentPhases(self) -> tuple[tuple[str, ...] | None, tuple[CapePhaseStatus, ...] | None]:
        return (tuple(self._present), tuple(self._present.values())) if self._present else (None, None)

    def SetPresentPhases(self, phaseLabels: Sequence[str] | None, phaseStatus: Sequence[int] | None) -> None:
        method = "SetPresentPhases"
        if phaseLabels is None or phaseStatus is None or isinstance(phaseLabels, str):
            raise ECapeInvalidArgument(f"{method}: expected phase labels and statuses")
        labels = tuple(self._package._phase(label, method).name for label in phaseLabels)
        if len(labels) != len(phaseStatus) or len(labels) != len(set(labels)):
            raise ECapeInvalidArgument(f"{method}: supply one status for each distinct phase")
        try:
            present = dict(zip(labels, map(CapePhaseStatus, phaseStatus), strict=True))
        except ValueError as error:
            raise ECapeInvalidArgument(f"{method}: invalid phase status") from error
        self._values = {
            key: value for key, value in self._values.items() if all(label in present for label in self._labels(key[0]))
        }
        self._present = present
        if any(present.get(label) != CapePhaseStatus.Cape_AtEquilibrium for label in self._coexistence):
            self._invalidate_coexistence()

    def GetOverallProp(self, property: str | None, basis: str | None) -> _Values:
        return self._get("GetOverallProp", None, property, basis)

    def SetOverallProp(self, property: str | None, basis: str | None, values: Sequence[float]) -> None:
        self._set("SetOverallProp", None, property, basis, values)

    def GetSinglePhaseProp(self, property: str | None, phaseLabel: str, basis: str | None) -> _Values:
        method = "GetSinglePhaseProp"
        return self._get(method, self._package._phase(phaseLabel, method).name, property, basis)

    def SetSinglePhaseProp(
        self, property: str | None, phaseLabel: str, basis: str | None, values: Sequence[float]
    ) -> None:
        method = "SetSinglePhaseProp"
        self._set(method, self._package._phase(phaseLabel, method).name, property, basis, values)

    def GetTwoPhaseProp(self, property: str | None, phaseLabels: Sequence[str] | None, basis: str | None) -> _Values:
        method = "GetTwoPhaseProp"
        return self._get(method, self._pair(phaseLabels, method), property, basis)

    def SetTwoPhaseProp(
        self, property: str | None, phaseLabels: Sequence[str] | None, basis: str | None, values: Sequence[float]
    ) -> None:
        method = "SetTwoPhaseProp"
        self._set(method, self._pair(phaseLabels, method), property, basis, values)

    def GetOverallTPFraction(self) -> tuple[float, float, _Values]:
        return self._tp_fraction("GetOverallTPFraction", None)

    def GetTPFraction(self, phaseLabel: str) -> tuple[float, float, _Values]:
        method = "GetTPFraction"
        return self._tp_fraction(method, self._package._phase(phaseLabel, method).name)

    def _tp_fraction(self, method: str, owner: str | None) -> tuple[float, float, _Values]:
        return (
            self._get(method, owner, "temperature", None)[0],
            self._get(method, owner, "pressure", None)[0],
            self._get(method, owner, "fraction", "mole"),
        )

    def _pair(self, labels: Sequence[str] | None, method: str) -> tuple[str, str]:
        if labels is None or isinstance(labels, str) or len(labels) != 2:
            raise ECapeInvalidArgument(f"{method}: expected two phase labels")
        return self._package._phase(labels[0], method).name, self._package._phase(labels[1], method).name

    @staticmethod
    def _labels(owner: _Owner) -> tuple[str, ...]:
        if isinstance(owner, tuple):
            return owner
        return () if owner is None else (owner,)

    @staticmethod
    def _qualifiers(method: str, prop: str | None, basis: str | None) -> tuple[str, str | None]:
        basis = basis.casefold() if isinstance(basis, str) else basis
        if not isinstance(prop, str) or not prop or basis not in (None, "mole", "mass"):
            raise ECapeInvalidArgument(f"{method}: invalid property or basis")
        return prop.casefold(), basis

    def _get(self, method: str, owner: _Owner, prop: str | None, basis: str | None) -> _Values:
        prop, basis = self._qualifiers(method, prop, basis)
        if any(label not in self._present for label in self._labels(owner)):
            raise ECapeFailedInitialisation(f"{method}: requested phase is not present")
        entry = self._values.get((owner, prop))
        if entry is None or entry[0] != basis or (
            isinstance(owner, str) and prop in ("fraction", "phasefraction")
            and isinstance(self._package._phase(owner, method), Solid)
        ):
            raise ECapeThrmPropertyNotAvailable(f"{method}: {prop} unavailable on the requested basis")
        return entry[1]

    def _set(self, method: str, owner: _Owner, prop: str | None, basis: str | None, values: Sequence[float]) -> None:
        prop, basis = self._qualifiers(method, prop, basis)
        if prop in _COMPOUND_VECTORS and len(values) != self._package.GetNumCompounds():
            raise ECapeInvalidArgument(f"{method}: expected one value per compound")
        if prop in _SCALAR_PROPS and len(values) != 1:
            raise ECapeInvalidArgument(f"{method}: expected one value for {prop}")
        stored = tuple(float(value) for value in values)
        if not all(map(isfinite, stored)):
            raise ECapeOutOfBounds(f"{method}: values must be finite")
        self._values[owner, prop] = basis, stored
        for label in self._labels(owner):
            self._present.setdefault(label, CapePhaseStatus.Cape_UnknownPhaseStatus)
        if (
            isinstance(owner, str)
            and prop in _STATE_INPUTS
            and self._present[owner] == CapePhaseStatus.Cape_AtEquilibrium
        ):
            self._invalidate_coexistence()
            self._present[owner] = CapePhaseStatus.Cape_UnknownPhaseStatus


class PropertyPackage:
    """Configure a package using an Engine model and phase declarations."""

    def __init__(
        self,
        model: Mixture,
        *,
        phases: Sequence[Phase],
        reactions: Sequence[Reaction] | None = None,
        solids: Sequence[Solid] | None = None,
        neutral_reference: NeutralReference | None = None,
        standard_gibbs_j_per_mol: Sequence[float] | None = None,
    ) -> None:
        self._model = model
        self._chemistry = _chemistry_fields(
            reactions=reactions, neutral_reference=neutral_reference, standard_gibbs_j_per_mol=standard_gibbs_j_per_mol,
        )
        self._material: object | None = None
        self._phases = {phase.name.casefold(): phase for phase in phases}
        self._solids = {solid.name.casefold(): solid for solid in solids or ()}
        if (
            len(self._phases) != len(phases) or len(self._solids) != len(solids or ())
            or self._phases.keys() & self._solids.keys()
        ):
            raise ECapeInvalidArgument("PropertyPackage: phase labels must be distinct")
        self._component_ids = model.component_ids
        self._compound_rows = _compound_rows(model.parameters)

    def SetMaterial(self, material: object) -> None:
        compound_list = getattr(material, "GetCompoundList", None)
        if not callable(compound_list) or not all(
            callable(getattr(material, name, None)) for name in _MATERIAL_METHODS
        ):
            raise ECapeInvalidArgument("SetMaterial: expected the material interface")
        compounds = compound_list()
        if not compounds or not compounds[0] or tuple(compounds[0]) != self._component_ids:
            raise ECapeInvalidArgument("SetMaterial: expected a material with the package's compound list")
        self._material = material

    def UnsetMaterial(self) -> None:
        self._material = None

    def _phase(self, label: str | None, method: str) -> _PhaseDeclaration:
        key = label.casefold() if isinstance(label, str) else ""
        phase = self._phases.get(key) or self._solids.get(key)
        if phase is None:
            raise ECapeInvalidArgument(f"{method}: unrecognised phase label {label!r}")
        return phase

    def GetNumPhases(self) -> int:
        return len(self._phases) + len(self._solids)

    def GetPhaseList(self) -> tuple[tuple[str, ...] | None, tuple[str, ...] | None, tuple[None, ...] | None]:
        phases: tuple[_PhaseDeclaration, ...] = (*self._phases.values(), *self._solids.values())
        labels = tuple(phase.name for phase in phases)
        states = tuple(_aggregation(phase) for phase in phases)
        return (labels, states, (None,) * len(labels)) if labels else (None, None, None)

    def GetPhaseInfo(self, phaseLabel: str, phaseAttribute: str | None) -> str | None:
        phase = self._phase(phaseLabel, "GetPhaseInfo")
        attribute = phaseAttribute.casefold() if phaseAttribute else None
        if attribute == "stateofaggregation":
            return _aggregation(phase)
        if attribute == "typeofsolid":
            return "PureSolid" if isinstance(phase, Solid) else None
        if attribute in ("keycompoundid", "excludedcompoundid", "densitydescription", "userdescription"):
            return None
        raise ECapeInvalidArgument(f"GetPhaseInfo: unrecognised phase attribute {phaseAttribute!r}")

    def GetUniversalConstantList(self) -> tuple[str, ...]:
        return ("molarGasConstant",)

    def GetUniversalConstant(self, constantId: str | None) -> float:
        if constantId is None or constantId.casefold() != self.GetUniversalConstantList()[0].casefold():
            raise ECapeInvalidArgument(f"GetUniversalConstant: unrecognised constant {constantId!r}")
        return GAS_CONSTANT_J_PER_MOL_K

    def GetNumCompounds(self) -> int:
        return len(self._component_ids)

    def GetCompoundList(self) -> tuple[
        tuple[str, ...], _IdentifierColumn, _IdentifierColumn, None, tuple[float, ...], _IdentifierColumn
    ]:
        rows = self._compound_rows.values()
        formulae = _identifier_column(row.chemicalFormula for row in rows)
        names = _identifier_column(row.iupacName for row in rows)
        molwts = tuple(row.molecularWeight for row in rows)
        casnos = _identifier_column(row.casRegistryNumber for row in rows)
        return self._component_ids, formulae, names, None, molwts, casnos

    def GetConstPropList(self) -> tuple[str, ...]:
        return _CompoundRow._fields

    def GetCompoundConstant(
        self, props: Sequence[str] | None, compIds: Sequence[str] | None
    ) -> tuple[_Constant, ...]:
        if props is None:
            raise ECapeInvalidArgument("GetCompoundConstant: property list is undefined")
        aliases = {compound.casefold(): compound for compound in self._compound_rows}
        compounds = self._component_ids if compIds is None else tuple(
            compound if compound in self._compound_rows else aliases.get(compound.casefold(), compound) for compound in compIds
        )
        if any(compound not in self._compound_rows for compound in compounds):
            raise ECapeInvalidArgument("GetCompoundConstant: unrecognised compound")
        columns = {name.casefold(): i for i, name in enumerate(_CompoundRow._fields)}
        properties = tuple(map(str.casefold, props))
        if any(prop not in columns for prop in properties):
            raise ECapeLimitedImpl("GetCompoundConstant: unsupported property")
        values = tuple(self._compound_rows[compound][columns[prop]] for prop in properties for compound in compounds)
        if None in values:
            error = ECapeThrmPropertyNotAvailable("GetCompoundConstant: requested property value unavailable")
            error.propVals = values
            raise error
        return cast(tuple[_Constant, ...], values)

    def GetTDependentPropList(self) -> tuple[str, ...]:
        return (*_SATURATION, *_IDEAL)

    def GetPDependentPropList(self) -> tuple[str, ...]:
        return (_BOILING,)

    def GetTDependentProperty(self, props: Sequence[str] | None, temperature: float, compIds: Sequence[str] | None) -> _Values:
        return self._dependent("GetTDependentProperty", self.GetTDependentPropList(), props, temperature, compIds)

    def GetPDependentProperty(self, props: Sequence[str] | None, pressure: float, compIds: Sequence[str] | None) -> _Values:
        return self._dependent("GetPDependentProperty", self.GetPDependentPropList(), props, pressure, compIds)

    def _dependent(self, method: str, offered: Sequence[str], props: Sequence[str] | None, value: float,
                   ids: Sequence[str] | None) -> _Values:
        if props is None or isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value) or value <= 0:
            raise ECapeInvalidArgument(f"{method}: expected properties and a positive finite input")
        aliases = {c.casefold(): c for c in self._component_ids}
        names = {p.casefold(): p for p in offered}
        try:
            compounds = self._component_ids if ids is None else tuple(aliases[c.casefold()] for c in ids)
        except (KeyError, AttributeError) as error:
            raise ECapeInvalidArgument(f"{method}: unrecognised compound") from error
        try:
            requested = tuple(names[p.casefold()] for p in props)
        except (KeyError, AttributeError) as error:
            raise ECapeLimitedImpl(f"{method}: unsupported property") from error
        rows = [_pure_values(self._model, c, requested, value) for c in compounds]
        values = tuple(v if (v := row.get(p)) is not None and isfinite(v) else None for p in requested for row in rows)
        if None in values:
            failure = ECapeThrmPropertyNotAvailable(f"{method}: requested property value unavailable")
            failure.propVals = values
            raise failure
        return cast(_Values, values)

    def GetSinglePhasePropList(self) -> tuple[str, ...]:
        return tuple(name for name, _ in _SINGLE_PHASE_PROPS.values())

    def CheckSinglePhasePropSpec(self, property: str | None, phaseLabel: str | None) -> bool:
        if property is None or phaseLabel is None:
            raise ECapeInvalidArgument("CheckSinglePhasePropSpec: expected a property and phase label")
        return (
            isinstance(phaseLabel, str) and phaseLabel.casefold() in self._phases
            and isinstance(property, str) and property.casefold() in _SINGLE_PHASE_PROPS
        )

    def GetTwoPhasePropList(self) -> tuple[str, ...]:
        return tuple(_PAIR_PROPS.values())

    def CheckTwoPhasePropSpec(self, property: str | None, phaseLabels: Sequence[str] | None) -> bool:
        if property is None or not isinstance(phaseLabels, Sequence) or isinstance(phaseLabels, (str, bytes)) or len(phaseLabels) != 2:
            raise ECapeInvalidArgument("CheckTwoPhasePropSpec: expected a property and two phase labels")
        labels = {label.casefold() for label in phaseLabels if isinstance(label, str)}
        return (isinstance(property, str) and property.casefold() in _PAIR_PROPS
                and len(labels) == 2 and labels <= self._phases.keys())

    def CalcTwoPhaseProp(self, props: Sequence[str] | None, phaseLabels: Sequence[str] | None) -> None:
        method = "CalcTwoPhaseProp"
        material = self._require_material(method)
        if props is None or phaseLabels is None or isinstance(phaseLabels, str) or len(phaseLabels) != 2:
            raise ECapeInvalidArgument(f"{method}: expected properties and two phase labels")
        phases = tuple(_as_fluid(self._phase(label, method), method) for label in phaseLabels)
        if phases[0] == phases[1]:
            raise ECapeInvalidArgument(f"{method}: expected distinct phases")
        try:
            names = tuple(_PAIR_PROPS[p.casefold()] for p in props)
        except (KeyError, AttributeError) as error:
            raise ECapeLimitedImpl(f"{method}: unsupported property") from error
        labels = tuple(phase.name for phase in phases)
        with _material_errors(method, ECapeFailedInitialisation):
            present, statuses = material.GetPresentPhases()
        if not {label.casefold() for label in labels} <= {label.casefold() for label in present or ()}:
            raise ECapeFailedInitialisation(f"{method}: missing phase")
        outputs: dict[str, _Values] = {}
        if "surfaceTension" in names:
            if self._chemistry or any(self._model.parameters.charge_numbers):
                raise ECapeThrmPropertyNotAvailable(f"{method}: neutral nonreacting phases required")
            if not isinstance(material, MaterialObject) or material._package is not self:
                raise ECapeFailedInitialisation(f"{method}: expected this package's equilibrium material")
            status = dict(zip(present or (), statuses or ()))
            indices = []
            for label in labels:
                view = material._coexistence.get(label)
                with _material_errors(method, ECapeFailedInitialisation):
                    endpoint = material.GetTPFraction(label)
                if (view is None or view._model is not self._model or view._index is None
                        or status.get(label) != CapePhaseStatus.Cape_AtEquilibrium
                        or endpoint != (view.temperature, view.pressure, view.fraction)):
                    raise ECapeFailedInitialisation(f"{method}: missing or stale equilibrium for {label}")
                indices.append(view._index)
            first_view = material._coexistence[labels[0]]
            assert first_view._result is not None
            try:
                interface = _planar_interface(self._model, first_view._result, compiled=first_view._compiled,
                                              phases=(indices[0], indices[1]), profile=False)
            except ValueError as error:
                # Native DGT distinguishes inadmissible inputs from unresolved numerical solves.
                if str(error).startswith(("planar interface: Unresolved", "planar interface: Linear", "planar interface: Eos")):
                    raise ECapeSolvingError(f"{method}: {error}") from error
                raise ECapeThrmPropertyNotAvailable(f"{method}: {error}") from error
            except RuntimeError as error:
                raise ECapeSolvingError(f"{method}: {error}") from error
            outputs["surfaceTension"] = (interface.sigma,)
        ratios_requested = tuple(name for name in names if name != "surfaceTension")
        if ratios_requested:
            outputs.update(self._ratios(method, material, phases, ratios_requested))
        with _material_errors(method):
            for name in names:
                material.SetTwoPhaseProp(name, labels, None, outputs[name])

    def _ratios(self, method: str, material: Any, phases: tuple[Phase, ...], names: tuple[str, ...]) -> dict[str, _Values]:
        axes = ("", *(axis for axis in _AXES if any(name.endswith(axis) for name in names)))
        first, second = (self._material_phase(method, material, phase, [_LN_PHI + axis for axis in axes]) for phase in phases)
        delta = {axis: tuple(b - a for a, b in zip(left, right, strict=True))
                 for axis, left, right in zip(axes, first, second, strict=True)}
        try:
            ratios = tuple(map(exp, delta[""])) if any(name.startswith("kvalue") for name in names) else ()
        except OverflowError as error:
            raise ECapeThrmPropertyNotAvailable(f"{method}: kvalue overflow") from error
        outputs = {}
        for name in names:
            prop, dot, axis = name.partition(".")
            values = delta[dot + axis]
            if prop == "kvalue":
                values = tuple(k * d for k, d in zip(ratios, values, strict=True)) if dot else ratios
            if not all(map(isfinite, values)):
                raise ECapeThrmPropertyNotAvailable(f"{method}: {name} unavailable")
            outputs[name] = values
        return outputs

    def _require_material(self, method: str) -> Any:
        if self._material is None:
            raise ECapeBadInvOrder(f"{method}: no material has been set")
        return self._material

    def _phase_values(
        self, method: str, phase: Phase, properties: Iterable[str], temperature: float, pressure: float,
        fraction: Sequence[float] | None, **chemistry: Any,
    ) -> tuple[_Values, ...]:
        try:
            point = StatePoint(
                self._model, phase=phase, temperature=temperature, pressure=pressure, fraction=fraction, **chemistry
            )
            if not point.success:
                assert point.result is not None
                raise ECapeSolvingError(f"{method}: {point.result.message}")
            view = point.phase(phase.name)
            state = view.state
            assert state is not None
            _check_density_branch(method, state)
            values = []
            for name in properties:
                value: Any
                base, mass, axis = name.partition(".Mass")
                prop, _, derivative = name.partition(".")
                if prop in _TRANSPORT:
                    value = _transport(view, prop, derivative)
                elif mass and axis:
                    derivative = view[("volume" if base == "density" else base) + axis]
                    if base == "density":
                        value = (None if derivative is None or state.molar_mass is None else
                                 -derivative * state.molar_density**2 * state.molar_mass)
                    else:
                        value = state._mass_specific(derivative)
                elif mass:
                    value = view.read(base, basis="Mass")
                else:
                    value = view[name]
                vector = (tuple(v for row in value for v in row) if name == _LN_PHI + ".Dmoles" else _as_vector(value))
                if any(item is None or not isfinite(item) for item in vector):
                    action = view.property_results.get(name)
                    if isinstance(action, _core.DensePressureActions):
                        action = [item for row in action.jacobian for item in row]
                    if isinstance(action, _core.State):
                        action = None
                    status = (
                        tuple(item.status for item in action) if isinstance(action, list) else
                        action.status if action is not None else (state.thermochemistry_status, state.unavailable_properties)
                    )
                    raise ECapeThrmPropertyNotAvailable(f"{method}: {name} unavailable; native status {status}")
                values.append(vector)
            return tuple(values)
        except (_core.EosError, _core.ParameterError) as error:
            raise ECapeSolvingError(f"{method}: {error}") from error
        except StatePointError as error:
            if method == "CalcTwoPhaseProp":
                raise ECapeThrmPropertyNotAvailable(f"{method}: {error}") from error
            raise ECapeLimitedImpl(f"{method}: {error}") from error

    def _phase_chemistry(self, phase: Phase) -> dict[str, Any]:
        reactions = self._chemistry.get("reactions") if phase.kind == "vapor" else None
        if not reactions:
            return self._chemistry
        charged = {c for c, z in zip(self._component_ids, self._model.parameters.charge_numbers, strict=True) if z}
        if not charged:
            return self._chemistry
        kept = tuple(r for r in reactions if not any(s in charged and v for s, v in r.stoichiometry.items()))
        return {**self._chemistry, "reactions": kept} if kept else {}

    def CalcSinglePhaseProp(self, props: Sequence[str] | None, phaseLabel: str | None) -> None:
        method = "CalcSinglePhaseProp"
        material = self._require_material(method)
        phase = _as_fluid(self._phase(phaseLabel, method), method)
        if props is None:
            raise ECapeInvalidArgument(f"{method}: property list is undefined")
        properties = []
        for prop in props:
            if not isinstance(prop, str):
                raise ECapeLimitedImpl(f"{method}: unsupported property {prop!r}")
            if (entry := _SINGLE_PHASE_PROPS.get(prop.casefold())) is not None:
                properties.append(entry)
                continue
            if "." in prop:
                _, _, reason = _property_derivative_spec(prop)
                raise ECapeLimitedImpl(f"{method}: {prop}: {reason or _NO_OBSERVABLE}")
            try:
                name = _identifier(prop)
            except StatePointError as error:
                raise ECapeLimitedImpl(f"{method}: {error}") from error
            # Keep the legacy refusals for reads newly available through StatePoint.
            reason = {"volume": "no native molar-volume state field", "gibbsEnergy": "no native state field"}.get(
                name, "not offered as a single-phase property"
            )
            raise ECapeLimitedImpl(f"{method}: {prop}: {reason}")
        if any(name.split(".")[0] in _TRANSPORT for name, _ in properties) and any(self._model.parameters.charge_numbers):
            raise ECapeThrmPropertyNotAvailable(f"{method}: charged transport unavailable")
        values = self._material_phase(method, material, phase, (name for name, _ in properties))
        with _material_errors(method):
            for (name, basis), value in zip(properties, values, strict=True):
                material.SetSinglePhaseProp(name.replace(".Mass", ""), phase.name, basis, value)

    def _material_phase(self, method: str, material: Any, phase: Phase, properties: Iterable[str]) -> tuple[_Values, ...]:
        try:
            if self._chemistry:
                labels, statuses = material.GetPresentPhases()
                status = next(
                    (s for n, s in zip(labels or (), statuses or (), strict=True) if n.casefold() == phase.name.casefold()),
                    None,
                )
                if status is not None and status != CapePhaseStatus.Cape_AtEquilibrium:
                    raise ECapeLimitedImpl(f"{method}: chemistry requires the phase to be at Cape_AtEquilibrium")
            inputs = material.GetTPFraction(phase.name)
        except (ECapeFailedInitialisation, ECapeInvalidArgument, ECapeThrmPropertyNotAvailable) as error:
            raise ECapeFailedInitialisation(f"{method}: {error}") from error
        if self._chemistry and status is None:
            raise ECapeFailedInitialisation(f"{method}: phase {phase.name!r} is not present")
        if inputs is None or len(inputs) != 3 or any(item is None for item in inputs):
            raise ECapeFailedInitialisation(f"{method}: the phase requires temperature, pressure and composition")
        temperature, pressure, fraction = inputs
        if len(fraction) != self.GetNumCompounds():
            raise ECapeFailedInitialisation(f"{method}: expected one mole fraction per compound")
        return self._phase_values(method, phase, properties, temperature, pressure, fraction, **self._phase_chemistry(phase))

    def CalcAndGetLnPhi(
        self, phaseLabel: str | None, temperature: float, pressure: float, moleNumbers: Sequence[float] | None, fFlags: int
    ) -> tuple[_Values | None, _Values | None, _Values | None, _Values | None]:
        method = "CalcAndGetLnPhi"
        self._require_material(method)
        phase = self._phase(phaseLabel, method)
        if not isinstance(fFlags, int) or isinstance(fFlags, bool) or not 0 <= fFlags <= 15:
            raise ECapeInvalidArgument(f"{method}: expected integer flags from 0 to 15")
        if moleNumbers is None or len(moleNumbers) != self.GetNumCompounds():
            raise ECapeFailedInitialisation(f"{method}: expected one mole fraction per compound")
        if not all(isinstance(v, Real) and not isinstance(v, bool) for v in moleNumbers):
            raise ECapeInvalidArgument(f"{method}: expected numerical mole amounts")
        if not fFlags:
            return None, None, None, None
        phase = _as_fluid(phase, method)
        names = (_LN_PHI, *(_LN_PHI + axis for axis in _AXES), _LN_PHI + ".Dmoles")
        requested = tuple(fFlags & flag for flag in (1, 2, 4, 8))
        properties = (name for name, flag in zip(names, requested, strict=True) if flag)
        feed = Amounts(dict(zip(self._component_ids, moleNumbers, strict=True)))
        values = iter(self._phase_values(method, phase, properties, temperature, pressure, None, feed=feed))
        ln_phi, dt, dp, dn = (next(values) if flag else None for flag in requested)
        return ln_phi, dt, dp, dn

    def _equilibrium_route(
        self, method: str, material: Any, specs: tuple[_FlashSpec, ...], solution: str,
    ) -> tuple[dict[str, Phase], dict[str, Solid], _FlashPhase, dict[str, str | None]]:
        for key, _, _, _ in specs:
            if key not in _FLASH_IDENTIFIERS and "mass" not in key and not key.startswith("specific"):
                raise ECapeInvalidArgument(f"{method}: unrecognised identifier {key!r}")
        with _material_errors(method, ECapeFailedInitialisation):
            labels, _ = material.GetPresentPhases()
            present = {label: self._phase(label, method) for label in labels or ()}
        if not present:
            raise ECapeFailedInitialisation(f"{method}: no phases are present")
        fluids = {label: phase for label, phase in present.items() if isinstance(phase, Phase)}
        solids = {label: phase for label, phase in present.items() if isinstance(phase, Solid)}
        phases = tuple(fluids.values())
        if any(phase.support is not None for phase in phases):
            raise ECapeLimitedImpl(f"{method}: explicit phase support is unsupported in equilibrium")
        if solution.casefold() != "unspecified":
            raise ECapeLimitedImpl(f"{method}: solutionType {solution!r} is unsupported")
        names = tuple(_EXTENSIVE_TARGETS.get(key, _NAMES.get(key, key)) for key, *_ in specs)
        pair = set(names)
        if solids and (pair != {"temperature", "pressure"} or len(phases) != 1):
            raise ECapeLimitedImpl(f"{method}: solids require temperature, pressure and exactly one fluid phase")
        phase: _FlashPhase = phases
        if pair == {"temperature", "pressure"}:
            phase = phases[0] if len(phases) == 1 else Discover(trials=phases)
        elif "phaseFraction" in pair:
            phase = None
        sources: dict[str, str | None] = {}
        for name, (key, basis, label, compound) in zip(names, specs, strict=True):
            if basis == "mass" or compound:
                raise ECapeLimitedImpl(f"{method}: only Mole or undefined basis and no compound are supported")
            if key in _EXTENSIVE_TARGETS:
                if basis is not None:
                    raise ECapeLimitedImpl(f"{method}: {key} requires undefined basis")
            elif key not in _NAMES:
                derivative = _DERIVATIVE_NAMES.get(key, "")
                _, reason = STATE_PROPERTY_DERIVATIVES.get(derivative, (None, None))
                raise ECapeLimitedImpl(f"{method}: {name}: {reason or _property_refusal(key)}")
            if name == "phaseFraction":
                if sorted(_aggregation(p) for p in phases) != ["Liquid", "Vapor"]:
                    raise ECapeLimitedImpl(f"{method}: quality requires one Liquid and one Vapor")
                vapor = next(label for label, p in fluids.items() if p.kind == "vapor")
                if not isinstance(label, str) or label.casefold() != vapor.casefold():
                    raise ECapeLimitedImpl(f"{method}: phaseFraction must specify the present Vapor label")
                sources[name] = vapor
            elif isinstance(label, str) and label.casefold() == "overall":
                sources[name] = None
            else:
                raise ECapeLimitedImpl(f"{method}: {name} must be specified on Overall")
        try:
            admit_state_input_pair(names, model=self._model, phase=phase, chemistry=self._chemistry)
        except StatePointError as error:
            raise ECapeLimitedImpl(f"{method}: {error}") from error
        if self._chemistry and pair & {"volume", "density"}:
            raise ECapeLimitedImpl(f"{method}: volume pairs require a neutral nonreacting declaration")
        return fluids, solids, phase, sources

    def CheckEquilibriumSpec(self, specification1: object, specification2: object, solutionType: str) -> bool:
        """Check flash syntax and capability for the present phases."""
        method = "CheckEquilibriumSpec"
        material = self._require_material(method)
        specs = _flash_specs(method, specification1, specification2, solutionType)
        try:
            self._equilibrium_route(method, material, specs, solutionType)
        except (ECapeInvalidArgument, ECapeLimitedImpl, ECapeFailedInitialisation):
            return False
        return True

    def CalcEquilibrium(self, specification1: object, specification2: object, solutionType: str) -> None:
        """Flash the attached material and publish the phases at equilibrium."""
        method = "CalcEquilibrium"
        material = self._require_material(method)
        specs = _flash_specs(method, specification1, specification2, solutionType)
        present, solids, phase, sources = self._equilibrium_route(method, material, specs, solutionType)
        free = [name for name in ("temperature", "pressure") if name not in sources]
        with _material_errors(method, ECapeFailedInitialisation):
            fraction = material.GetOverallProp("fraction", "Mole")
            targets = {
                name: material.GetOverallProp(
                    f"epcsaft:{name}" if name in _MOLAR_CALORIC_TOTALS.values() else name,
                    "Mole" if name in _MOLAR_TARGETS or name == "density" else None,
                )
                if label is None else material.GetSinglePhaseProp(name, label, "Mole")
                for name, label in sources.items()
            }
            guesses = {}
            for name in free:
                try:
                    guess = material.GetOverallProp(name, None)
                except ECapeThrmPropertyNotAvailable:
                    continue
                if guess and guess[0] is not None:
                    guesses[f"{name}_guess"] = guess[0]
        if fraction is None or len(fraction) != self.GetNumCompounds() or None in fraction:
            raise ECapeFailedInitialisation(f"{method}: expected one Overall mole fraction per compound")
        for name, values in targets.items():
            if values is None or len(values) != 1 or values[0] is None:
                raise ECapeFailedInitialisation(f"{method}: {name} requires a defined scalar")
        try:
            point = StatePoint(
                self._model, fraction=fraction, phase=phase, solids=tuple(solids.values()),
                **self._chemistry, **guesses, **{name: values[0] for name, values in targets.items()},
            )
        except _core.EosError as error:
            raise ECapeSolvingError(f"{method}: {error}") from error
        except StatePointError as error:
            raise ECapeLimitedImpl(f"{method}: {error}") from error
        except ValueError as error:
            if str(error) == "caloric target outside declared coexistence interval":
                raise ECapeSolvingError(f"{method}: {error}") from error
            if isinstance(error, _core.ParameterError):
                raise ECapeFailedInitialisation(f"{method}: {error}") from error
            raise
        if not point.success:
            message = point.result.message if point.result is not None else "no solved phases"
            raise ECapeSolvingError(f"{method}: {message}")
        views = [view for view in point._phases.values() if view.stateOfAggregation != "Solid"]
        if len(views) == 1 and (state := views[0].state) is not None:
            _check_density_branch(method, state)
        by_kind = phase is None or isinstance(phase, Discover)
        matched = {}
        for view in views:
            for label, declaration in present.items():
                if label in matched:
                    continue
                matches = (view.stateOfAggregation in ("Unknown", _aggregation(declaration))
                           if by_kind else view._label == declaration.name)
                if matches:
                    matched[label] = view
                    break
            else:
                raise ECapeSolvingError(f"{method}: no present label for {view._label} ({view.stateOfAggregation})")
        phase_values = [row for label, view in matched.items() for row in view._material_values(label)]
        phase_values.extend((name, label, None, (point[name],)) for label in solids for name in ("temperature", "pressure"))
        overall_values = [(name, (point[name],)) for name in free]
        extensions: list[tuple[str, str, str | None, _Values]] = []
        if isinstance(material, MaterialObject):
            if self._chemistry:
                assert point.result is not None
                extensions.extend(
                    ("epcsaft:amounts", label, None, (view._amount(),))
                    for label, view in matched.items()
                )
            for name in _SOLID_VALUES if solids else ():
                extensions.extend(
                    (f"epcsaft:{name}", label, None, (value,))
                    for label, value in zip(solids, point[name], strict=True)
                )
        if not all(isfinite(value) for rows in (phase_values, overall_values, extensions) for row in rows for value in row[-1]):
            raise ECapeSolvingError(f"{method}: equilibrium returned a non-finite value")
        labels = (*matched, *solids)
        with _material_errors(method):
            for write in phase_values:
                material.SetSinglePhaseProp(*write)
            for name, values in overall_values:
                material.SetOverallProp(name, None, values)
            for write in extensions:
                material.SetSinglePhaseProp(*write)
            material.SetPresentPhases(labels, (CapePhaseStatus.Cape_AtEquilibrium,) * len(labels))

        if isinstance(material, MaterialObject) and material._package is self:
            # Each solved view holds its result, compiled system, phase index and original endpoint.
            material._coexistence = matched if (
                len(matched) >= 2 and not solids and not self._chemistry and not any(self._model.parameters.charge_numbers)
            ) else {}


def _transport(view: _Phase, prop: str, derivative: str) -> Any:
    x = view.fraction
    direction = _core.PressureActionDirection
    try:
        if not derivative:
            return view[prop]
        if derivative == "Dmoles":
            # At one total mole, adding dn_i moves x along e_i - x.
            directions = [direction(composition=[float(i == j) - xj for j, xj in enumerate(x)]) for i in range(len(x))]
        else:
            directions = [direction(float(derivative == "Dtemperature"), float(derivative == "Dpressure"), [0.] * len(x))]
        rows = [view._pressure_actions(_TRANSPORT[prop], [d])[0] for d in directions]
    except ValueError as error:
        raise ECapeThrmPropertyNotAvailable(f"CalcSinglePhaseProp: {error}") from error
    for row in rows:
        if row.action is None:
            raise ECapeThrmPropertyNotAvailable(f"CalcSinglePhaseProp: {prop}.{derivative}: {row.diagnostic}")
    return tuple(row.action for row in rows)


def _as_fluid(phase: _PhaseDeclaration, method: str) -> Phase:
    if isinstance(phase, Solid):
        raise ECapeLimitedImpl(f"{method}: phase properties are unavailable for a pure solid")
    return phase
