"""Python interfaces for a CAPE-OPEN Thermo 1.1-style property package."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from enum import IntEnum, IntFlag
from math import isfinite
from typing import Any, NamedTuple, cast

from . import _core
from .eos import GAS_CONSTANT_J_PER_MOL_K, Mixture
from .equilibrium import NeutralReference, Phase, Reaction, Solid
from .packet_lookup import find_packets
from .parameters import Parameters
from .state_point import STATE_PROPERTY_DERIVATIVES, StatePoint, StatePointError, _CALORICS, _FIELDS, _MOLAR_TARGETS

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
_STATE_INPUTS = ("temperature", "pressure", "fraction")
_COMPOUND_VECTORS = (
    "fraction", "flow", "kvalue", "logkvalue", "fugacity", "fugacitycoefficient", "logfugacitycoefficient",
)
_SCALAR_PROPS = (
    "temperature", "pressure", "phasefraction", "totalflow",
    "enthalpy", "entropy", "internalenergy", "volume", "density",
)
_SINGLE_PHASE_PROPS = {
    name.casefold(): (name, "Mole" if name.split(".")[0] in (*_MOLAR_TARGETS, *_CALORICS, "density") else None)
    for name in (*_FIELDS, *(key for key, (_, reason) in STATE_PROPERTY_DERIVATIVES.items() if reason is None))
}
type _Owner = str | tuple[str, str] | None
type _Values = tuple[float, ...]
type _IdentifierColumn = tuple[str | None, ...] | None


class _CompoundRow(NamedTuple):
    charge: int
    molecularWeight: float
    casRegistryNumber: str | None
    chemicalFormula: str | None
    iupacName: str | None
    SMILESformula: str | None


def _compound_rows(parameters: Parameters) -> dict[str, _CompoundRow]:
    root, packets = parameters.packet_selection or (None, ())
    supplying = {component: packet for packet, components in packets for component in components}
    rows = {}
    for component, charge, mass in zip(
        parameters.component_ids, parameters.charge_numbers, parameters.molar_masses, strict=True
    ):
        match = None
        if root is not None and root.is_dir() and (packet := supplying.get(component)) is not None:
            match = next((row for row in find_packets(component, root)
                          if row.packet == packet and row.component_id == component), None)
        identifiers = (match.cas, match.formula, match.iupac_name, match.smiles) if match else (None, None, None, None)
        rows[component] = _CompoundRow(charge, mass * 1000, *identifiers)
    return rows


def _identifier_column(values: Iterable[str | None]) -> _IdentifierColumn:
    column = tuple(values)
    return column if any(value is not None for value in column) else None


class MaterialObject:
    """Store supplied values and phase statuses on a package's configuration."""

    def __init__(self, package: PropertyPackage) -> None:
        self._package = package
        self._values: dict[tuple[_Owner, str], tuple[str | None, _Values]] = {}
        self._present: dict[str, CapePhaseStatus] = {}

    def __getattr__(self, name: str) -> Any:
        if name in _FORWARDED_GETTERS:
            return getattr(self._package, name)
        raise AttributeError(name)

    def ClearAllProps(self) -> None:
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
        if entry is None or entry[0] != basis:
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
        self._chemistry = {
            key: value for key, value in dict(
                reactions=reactions, solids=solids, neutral_reference=neutral_reference,
                standard_gibbs_j_per_mol=standard_gibbs_j_per_mol,
            ).items() if value is not None
        }
        self._material: object | None = None
        declarations: tuple[Phase | Solid, ...] = (*phases, *(solids or ()))
        self._phases: dict[str, Phase | Solid] = {phase.name.casefold(): phase for phase in declarations}
        if len(self._phases) != len(declarations):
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

    def _phase(self, label: str | None, method: str) -> Phase | Solid:
        phase = self._phases.get(label.casefold()) if isinstance(label, str) else None
        if phase is None:
            raise ECapeInvalidArgument(f"{method}: unrecognised phase label {label!r}")
        return phase

    def GetNumPhases(self) -> int:
        return len(self._phases)

    @staticmethod
    def _state_of_aggregation(phase: Phase | Solid) -> str:
        if isinstance(phase, Solid):
            return "Solid"
        return {"liquid": "Liquid", "vapor": "Vapor"}.get(phase.kind or "", "Unknown")

    def GetPhaseList(self) -> tuple[tuple[str, ...] | None, tuple[str, ...] | None, tuple[None, ...] | None]:
        labels = tuple(phase.name for phase in self._phases.values())
        states = tuple(self._state_of_aggregation(phase) for phase in self._phases.values())
        return (labels, states, (None,) * len(labels)) if labels else (None, None, None)

    def GetPhaseInfo(self, phaseLabel: str, phaseAttribute: str | None) -> str | None:
        phase = self._phase(phaseLabel, "GetPhaseInfo")
        attribute = phaseAttribute.casefold() if phaseAttribute else None
        if attribute == "stateofaggregation":
            return self._state_of_aggregation(phase)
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

    def GetTDependentPropList(self) -> tuple[str, ...] | None:
        return None

    def GetPDependentPropList(self) -> tuple[str, ...] | None:
        return None

    def GetTDependentProperty(self, props: Sequence[str], temperature: float, compIds: Sequence[str] | None) -> None:
        raise ECapeNoImpl("GetTDependentProperty: temperature-dependent pure-compound properties are unsupported")

    def GetPDependentProperty(self, props: Sequence[str], pressure: float, compIds: Sequence[str] | None) -> None:
        raise ECapeNoImpl("GetPDependentProperty: pressure-dependent pure-compound properties are unsupported")

    def GetSinglePhasePropList(self) -> tuple[str, ...]:
        return tuple(name for name, _ in _SINGLE_PHASE_PROPS.values())

    def CheckSinglePhasePropSpec(self, property: str | None, phaseLabel: str | None) -> bool:
        if property is None or phaseLabel is None:
            raise ECapeInvalidArgument("CheckSinglePhasePropSpec: expected a property and phase label")
        phase = self._phases.get(phaseLabel.casefold()) if isinstance(phaseLabel, str) else None
        return isinstance(phase, Phase) and isinstance(property, str) and property.casefold() in _SINGLE_PHASE_PROPS

    def GetTwoPhasePropList(self) -> tuple[str, ...] | None:
        return None

    def CheckTwoPhasePropSpec(self, property: str | None, phaseLabels: Sequence[str] | None) -> bool:
        if property is None or not isinstance(phaseLabels, Sequence) or isinstance(phaseLabels, (str, bytes)) or len(phaseLabels) != 2:
            raise ECapeInvalidArgument("CheckTwoPhasePropSpec: expected a property and two phase labels")
        return False

    def CalcTwoPhaseProp(self, props: Sequence[str] | None, phaseLabels: Sequence[str] | None) -> None:
        raise ECapeNoImpl("CalcTwoPhaseProp: two-phase properties are unsupported")

    def _require_material(self, method: str) -> Any:
        if self._material is None:
            raise ECapeBadInvOrder(f"{method}: no material has been set")
        return self._material

    def _phase_values(self, method: str, phase: Phase, properties: Iterable[str], **spec: Any) -> tuple[_Values, ...]:
        try:
            point = StatePoint(self._model, phase=phase, **spec)
            if not point.success:
                assert point.result is not None
                raise ECapeSolvingError(f"{method}: {point.result.message}")
            view = point.phase(phase.name)
            state = view.state
            assert state is not None
            if state.density_branch_mismatch:
                raise ECapeThrmPropertyNotAvailable(
                    f"{method}: density_branch_mismatch ({state.requested_density_branch} to {state.returned_density_branch})"
                )
            values = []
            for name in properties:
                try:
                    value = view[name]
                except StatePointError as error:
                    raise ECapeThrmPropertyNotAvailable(f"{method}: {error}") from error
                vector = tuple(value) if isinstance(value, (list, tuple)) else (value,)
                if any(item is None or not isfinite(item) for item in vector):
                    action = view.property_results.get(name)
                    status = (
                        tuple(item.status for item in action) if isinstance(action, list) else
                        action.status if action is not None else (state.thermochemistry_status, state.unavailable_properties)
                    )
                    raise ECapeThrmPropertyNotAvailable(f"{method}: {name} unavailable; native status {status}")
                values.append(vector)
            return tuple(values)
        except _core.ParameterError as error:
            raise ECapeFailedInitialisation(f"{method}: {error}") from error
        except _core.EosError as error:
            raise ECapeSolvingError(f"{method}: {error}") from error
        except StatePointError as error:
            raise ECapeLimitedImpl(f"{method}: {error}") from error

    def CalcSinglePhaseProp(self, props: Sequence[str] | None, phaseLabel: str | None) -> None:
        method = "CalcSinglePhaseProp"
        material = self._require_material(method)
        phase = self._phase(phaseLabel, method)
        if props is None:
            raise ECapeInvalidArgument(f"{method}: property list is undefined")
        keys = tuple(prop.casefold() if isinstance(prop, str) else "" for prop in props)
        if isinstance(phase, Solid) or any(key not in _SINGLE_PHASE_PROPS for key in keys):
            raise ECapeLimitedImpl(f"{method}: unsupported phase or property in {props!r}")
        chemistry = self._chemistry.copy()
        if chemistry:
            labels, statuses = material.GetPresentPhases()
            present = dict(zip((label.casefold() for label in labels or ()), statuses or (), strict=True))
            status = present.get(phase.name.casefold())
            if status is None:
                raise ECapeFailedInitialisation(f"{method}: phase {phase.name!r} is not present")
            if status != CapePhaseStatus.Cape_AtEquilibrium:
                raise ECapeLimitedImpl(f"{method}: chemistry requires a phase at equilibrium")
            if "solids" in chemistry:
                chemistry["solids"] = tuple(solid for solid in self._phases.values()
                                            if isinstance(solid, Solid) and solid.name.casefold() in present)
        try:
            inputs = material.GetTPFraction(phase.name)
        except (ECapeFailedInitialisation, ECapeThrmPropertyNotAvailable) as error:
            raise ECapeFailedInitialisation(f"{method}: {error}") from error
        if inputs is None or any(item is None for item in inputs):
            raise ECapeFailedInitialisation(f"{method}: the phase requires temperature, pressure and composition")
        temperature, pressure, fraction = inputs
        if len(fraction) != self.GetNumCompounds():
            raise ECapeFailedInitialisation(f"{method}: expected one mole fraction per compound")
        properties = tuple(_SINGLE_PHASE_PROPS[key] for key in keys)
        values = self._phase_values(method, phase, (name for name, _ in properties),
                                    temperature=temperature, pressure=pressure, fraction=fraction, **chemistry)
        for (name, basis), value in zip(properties, values, strict=True):
            material.SetSinglePhaseProp(name, phase.name, basis, value)

    def CalcAndGetLnPhi(
        self, phaseLabel: str | None, temperature: float, pressure: float, moleNumbers: Sequence[float] | None, fFlags: int
    ) -> tuple[_Values | None, _Values | None, _Values | None, None]:
        method = "CalcAndGetLnPhi"
        self._require_material(method)
        phase = self._phase(phaseLabel, method)
        if not isinstance(fFlags, int) or isinstance(fFlags, bool) or not 0 <= fFlags <= 15:
            raise ECapeInvalidArgument(f"{method}: expected integer flags from 0 to 15")
        if moleNumbers is None or len(moleNumbers) != self.GetNumCompounds():
            raise ECapeFailedInitialisation(f"{method}: expected one mole fraction per compound")
        if fFlags & CapeCalculationCode.CAPE_MOLE_NUMBERS_DERIVATIVES or isinstance(phase, Solid):
            raise ECapeLimitedImpl(f"{method}: unsupported phase or mole-number derivative")
        if not fFlags:
            return None, None, None, None
        names = ("logFugacityCoefficient", "logFugacityCoefficient.Dtemperature", "logFugacityCoefficient.Dpressure")
        requested = tuple(fFlags & flag for flag in (1, 2, 4))
        values = iter(self._phase_values(method, phase, (name for name, flag in zip(names, requested, strict=True) if flag),
                                         temperature=temperature, pressure=pressure, fraction=moleNumbers))
        ln_phi, d_temperature, d_pressure = (next(values) if flag else None for flag in requested)
        return ln_phi, d_temperature, d_pressure, None
