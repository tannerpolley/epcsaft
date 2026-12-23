"""Scalar state specifications and CAPE-OPEN property reads in base SI units."""

from __future__ import annotations

import re
from collections.abc import Collection, Mapping, Sequence
from dataclasses import replace
from enum import Enum, auto
from math import isfinite
from numbers import Real
from typing import Any

from . import _core, equilibrium as eq
from ._units import StatePointError as StatePointError, quantity, si, values
from .eos import CaloricBasis, CaloricQuantity, DensityBranch, Mixture, State
from .reference import Reference

type _Composition = Sequence[float] | Mapping[str, float]
type _PhaseSpec = str | eq.Phase | Sequence[str | eq.Phase] | eq.Discover
type _ObservableName = str | tuple[str, str | int] | tuple[str, str | int, str | int]
type _DirectionName = str | tuple[str, Any] | tuple[str, int, int]
type _PropertyAction = _core.PropertyActionResult | list[_core.PropertyActionResult]

# Each field pairs a native state name with its SI unit. On a Problem, total
# calorics instead use the corresponding native PhaseProperty observable.
# Native field, SI unit and CAPE-OPEN basis. Derivatives inherit their property's basis.
_FIELDS = {
    "density": ("molar_density", "mol/m**3", "Mole"),
    "compressibilityFactor": ("compressibility_factor", "", None),
    "compressibility": ("isothermal_compressibility", "1/Pa", None),
    "enthalpy": ("total_enthalpy", "J/mol", "Mole"),
    "entropy": ("total_entropy", "J/(mol*K)", "Mole"),
    "internalEnergy": ("total_internal_energy", "J/mol", "Mole"),
    "heatCapacityCp": ("total_isobaric_heat_capacity", "J/(mol*K)", "Mole"),
    "heatCapacityCv": ("total_isochoric_heat_capacity", "J/(mol*K)", "Mole"),
    "logFugacityCoefficient": ("log_fugacity_coefficient", "", None),
    "speedOfSound": ("speed_of_sound", "m/s", None),
    "jouleThomsonCoefficient": ("joule_thomson_coefficient", "K/Pa", None),
}
_BULK_FIELDS = {
    "viscosity": ("viscosity", "Pa*s", None),
    "thermalConductivity": ("thermal_conductivity", "W/(m*K)", None),
    "diffusionCoefficient": ("self_diffusion", "m**2/s", None),
    "volume": ("molar_volume", "m**3/mol", "Mole"),
    "gibbsEnergy": ("total_gibbs", "J/mol", "Mole"),
    "helmholtzEnergy": ("total_helmholtz", "J/mol", "Mole"),
    "residualGibbsEnergy": ("residual_gibbs", "J/mol", "Mole"),
    "fugacity": ("fugacity", "Pa", None),
    "fugacityCoefficient": ("fugacity_coefficient", "", None),
    "molecularWeight": ("molar_mass", "kg/mol", None),
    "isobaricExpansivity": ("isobaric_expansivity", "1/K", None),
}
_STATE_FIELDS = _FIELDS | _BULK_FIELDS
_MASS_FIELDS = {
    name: "mass_" + field for name, (field, _, basis) in _STATE_FIELDS.items() if basis == "Mole"
} | {"density": "mass_density", "volume": "mass_volume"}
_BASIS_CALORICS = {
    name + suffix: (quantity, caloric_basis, unit)
    for name, quantity, unit in (
        ("enthalpy", CaloricQuantity.Enthalpy, "J/mol"),
        ("entropy", CaloricQuantity.Entropy, "J/(mol*K)"),
        ("gibbsEnergy", CaloricQuantity.Gibbs, "J/mol"),
    )
    for suffix, caloric_basis in (("F", CaloricBasis.Formation), ("NF", CaloricBasis.NonFormation))
}
_FREE_ENERGY_INPUTS = {"gibbsEnergy": "enthalpy", "helmholtzEnergy": "internalEnergy"}
_PHASE_INPUTS = {"temperature": None, "pressure": None, "fraction": "Mole", "phaseFraction": "Mole"}
_SINGLE = {kind: (eq.Phase(kind[0], kind=kind.lower()),) for kind in ("Liquid", "Vapor")}
_BRANCH = {DensityBranch.Liquid: "Liquid", DensityBranch.Vapor: "Vapor", DensityBranch.Unspecified: "Unknown"}
_NAMES = {name.lower(): name for name in (*_STATE_FIELDS, *_PHASE_INPUTS, *_BASIS_CALORICS, "delta_h_vap")} | {
    "gibbsfreeenergy": "gibbsEnergy", "helmholtzfreeenergy": "helmholtzEnergy",
    "gibbsfreeenergyf": "gibbsEnergyF", "gibbsfreeenergynf": "gibbsEnergyNF",
}
_MOLAR_TARGETS = {
    "enthalpy": "enthalpy_j_per_mol",
    "entropy": "entropy_j_per_mol_k",
    "internalEnergy": "internal_energy_j_per_mol",
    "volume": "volume_m3_per_mol",
}
_MOLAR_CALORIC_TOTALS = {_MOLAR_TARGETS["enthalpy"]: "enthalpy_j", _MOLAR_TARGETS["entropy"]: "entropy_j_per_k"}
_CALORIC_INPUTS = {name: target for name, target in _MOLAR_TARGETS.items() if target in _MOLAR_CALORIC_TOTALS}
_CALORIC_INPUTS.update((name, name) for name in _MOLAR_CALORIC_TOTALS.values())
_PROPERTY = _core.PropertyObservable
_CALORICS = {
    name: getattr(_PROPERTY, field.title().replace("_", "")) for name, (field, _, _) in _FIELDS.items()
    if field.startswith("total_")
}
_RESPONSE_PROPERTIES = ("compressibilityFactor", "compressibility", "isobaricExpansivity", "speedOfSound", "jouleThomsonCoefficient")
_CHART_PROPERTIES = {
    **_CALORICS, "pressure": _PROPERTY.Pressure, "logFugacityCoefficient": _PROPERTY.LogFugacityCoefficient,
    **{name: getattr(_PROPERTY, _STATE_FIELDS[name][0].title().replace("_", "")) for name in _RESPONSE_PROPERTIES},
}
_VOLUME_PARTIALS = {
    "temperature": _PROPERTY.MolarVolumeTemperatureDerivative, "pressure": _PROPERTY.MolarVolumePressureDerivative,
}
_PARTIAL_MOLAR = {name: "partial_molar_" + field.removeprefix("total_") for name, (field, _, _) in _FIELDS.items() if name in _CALORICS}
_NO_OBSERVABLE = "no native derivative observable"
_COMPOSITION_CONSTRAINTS = "native composition directions keep total and charge fixed"

# Canonical CAPE-OPEN names map to (native observable or field, refusal reason).
STATE_PROPERTY_DERIVATIVES: Mapping[str, tuple[_core.PropertyObservable | str | None, str | None]] = {
    **{f"{name}.D{wrt}": (prop, None) for wrt in _VOLUME_PARTIALS
       for name, prop in {**_CHART_PROPERTIES, "volume": _VOLUME_PARTIALS[wrt]}.items()},
    **{f"{name}.Dmoles": (field, None) for name, field in _PARTIAL_MOLAR.items()},
    "volume.Dmoles": ("partial_molar_volume", None),
    "logFugacityCoefficient.Dmoles": (_PROPERTY.LogFugacityCoefficient, None),
    **{f"{name}.Dmoles": (None, _NO_OBSERVABLE) for name in _RESPONSE_PROPERTIES},
    **{f"{name}.DmolFraction": (None, _COMPOSITION_CONSTRAINTS) for name in _NAMES.values()},
}
_DERIVATIVE_NAMES = {name.lower(): name for name in STATE_PROPERTY_DERIVATIVES}
STATE_DERIVATIVE_PHASE_REFUSALS = {
    "Unknown": "an Unknown phase has no pressure chart",
    "Solid": "a stoichiometric solid has no CAPE-OPEN phase properties",
    "multiple": "select a phase",
}
_SELECTED_PHASE_OUTPUTS: dict[str, str] = {
    **{name: f"Phase{_CHART_PROPERTIES[name].name}" for name in (*_RESPONSE_PROPERTIES, "logFugacityCoefficient")},
    "phaseFraction": "PhaseFraction",
}
_EQUILIBRIUM_OUTPUTS = {
    **_SELECTED_PHASE_OUTPUTS,
    "temperature": "Temperature", "pressure": "Pressure", "fraction": "PhaseMoleFraction", "density": "PhaseMolarDensity",
}
_SYSTEM_TOTALS = {"enthalpy": "SystemEnthalpy", "entropy": "SystemEntropy", "internalEnergy": "SystemInternalEnergy",
                  "volume": "SystemVolume"}
_SYSTEM_NAMES = {value.lower(): value for value in _SYSTEM_TOTALS.values()}
_UNITS = {name: unit for name, (_, unit, _) in _STATE_FIELDS.items()} | dict(
    item.split("=")
    for item in (
        "temperature=K pressure=Pa fraction= phaseFraction= enthalpy_j=J entropy_j_per_k=J/K "
        "SystemEnthalpy=J SystemEntropy=J/K SystemInternalEnergy=J SystemVolume=m**3"
    ).split()
) | {name: unit for name, (_, _, unit) in _BASIS_CALORICS.items()} | {"delta_h_vap": "J/mol"}
_QUANTITY_UNITS = {key: _UNITS[name] for key, name in (_NAMES | _SYSTEM_NAMES).items()}
_EQUILIBRIUM_NATIVE = (
    "PhaseAmount", "PhaseVolume", "EquilibriumIsobaricHeatCapacity", "SolidAmount", "SolidSaturationIndex", *_SYSTEM_TOTALS.values(),
)
_INTENSIVE_DIRECTIONS = {"temperature": "temperature_k", "pressure": "pressure_pa"}
_QUALITY_DIRECTION_REFUSAL = "no native equilibrium direction for the pinned phase fraction"


class _PairRoute(Enum):
    TP = auto()
    TRHO = auto()
    QUALITY = auto()
    CALORIC = auto()
    FLASH = auto()
    TV = auto()
    UV = auto()


# Admitted rows give the route and an optional native target name. Refused rows give the reason.
_INPUT_ROUTES = (
    ("temperature pressure", _PairRoute.TP, ""),
    ("temperature density", _PairRoute.TRHO, ""),
    ("temperature phaseFraction", _PairRoute.QUALITY, ""),
    ("pressure phaseFraction", _PairRoute.QUALITY, ""),
    *((f"pressure {name}", _PairRoute.CALORIC, target) for name, target in _CALORIC_INPUTS.items()),
    *((pair, _PairRoute.FLASH, "") for pair in (
        "pressure volume", "pressure density", "pressure internalEnergy", "temperature enthalpy",
        "temperature entropy", "temperature internalEnergy", "enthalpy entropy",
    )),
    ("temperature volume", _PairRoute.TV, ""),
    ("internalEnergy volume", _PairRoute.UV, ""),
)
_PAIR_REFUSALS = (
    ("caloric targets cannot be paired with phaseFraction", ("phaseFraction enthalpy", "phaseFraction entropy")),
    ("entropy and internal energy do not form an admitted pair", ("entropy internalEnergy",)),
    ("density requires fixed temperature or pressure", ("density enthalpy", "density entropy", "phaseFraction density")),
)
STATE_INPUT_PAIRS: Mapping[frozenset[str], tuple[_PairRoute, str] | str] = {
    **{frozenset(pair.split()): (route, target) for pair, route, target in _INPUT_ROUTES},
    **{frozenset(pair.split()): reason for reason, pairs in _PAIR_REFUSALS for pair in pairs},
}
_REASONS = {
    name.lower(): reason
    for names, reason in (
        (
            "logFugacity kvalue logKvalue",
            "no native state field",
        ),
        ("activity activityCoefficient meanActivityCoefficient osmoticCoefficient", "requires a declared Reference from point.reference(...)"),
        ("surfaceTension", "interfacial transport requires a pair of coexisting phases"),
    )
    for name in names.split()
}


def _property_refusal(key: str) -> str:
    if "mass" in key or key.startswith("specific"):
        return "only the Mole basis is supported"
    return _REASONS.get(key, "no native state-point property route")


def _identifier(name: str) -> str:
    key = name.lower()
    if key not in _NAMES:
        raise StatePointError(f"{name}: {_property_refusal(key)}")
    return _NAMES[key]


def _property_derivative_spec(name: str) -> tuple[str, _core.PropertyObservable | str | None, str | None]:
    key = _DERIVATIVE_NAMES.get(name.lower(), name)
    observable, reason = STATE_PROPERTY_DERIVATIVES.get(key, (None, _NO_OBSERVABLE))
    return key, observable, reason


def _chemistry_fields(**fields: Any) -> dict[str, Any]:
    return {key: value for key, value in fields.items() if value is not None and (not isinstance(value, Sequence) or len(value) > 0)}


def _as_vector(value: Any) -> tuple[Any, ...]:
    return tuple(value) if isinstance(value, (tuple, list)) else (value,)


def _aggregation(declaration: eq.Phase | eq.Solid) -> str:
    if isinstance(declaration, eq.Solid):
        return "Solid"
    return {"liquid": "Liquid", "vapor": "Vapor"}.get(declaration.kind or "", "Unknown")


def _phases(phase: _PhaseSpec | None) -> eq.Discover | tuple[eq.Phase, ...]:
    if phase is None:
        return eq.Discover()
    if isinstance(phase, str) and phase in _SINGLE:
        return _SINGLE[phase]
    if isinstance(phase, eq.Discover):
        declarations = phase.trials or ()
    else:
        entries = (phase,) if isinstance(phase, (str, eq.Phase)) else phase
        if not isinstance(entries, Sequence):
            raise StatePointError(f"phase {entries!r}: expected a phase declaration")
        phases = []
        for i, item in enumerate(entries, 1):
            if isinstance(item, str) and (branch := _SINGLE.get(item)):
                base = branch[0]
                item = base if entries.count(item) == 1 else eq.Phase(f"{base.name}{i}", kind=base.kind)
            if not isinstance(item, eq.Phase):
                raise StatePointError(f"phase {item!r}: expected Liquid, Vapor, or a Phase")
            phases.append(item)
        if not phases:
            raise StatePointError("phase: declare at least one phase or use discovery")
        declarations = tuple(phases)
    for declared in declarations:
        if isinstance(declared.amount, eq.Pinned):
            raise StatePointError(f"phase {declared.name}: a pinned phase amount is not free")
    return phase if isinstance(phase, eq.Discover) else tuple(declarations)


def admit_state_input_pair(
    pair: Collection[str],
    *,
    model: Mixture,
    phase: _PhaseSpec | None = None,
    chemistry: Mapping[str, Any] | None = None,
    basis: str | None = None,
) -> tuple[_PairRoute, str, eq.Discover | tuple[eq.Phase, ...]]:
    """Check input names and declarations without reading values or solving.

    Return the route, native caloric target name if any, and admitted phases.
    For phase-fraction pairs, leave phase unspecified. The value selects the pin.
    """
    if basis is not None and basis.lower() != "mole":
        raise StatePointError(f"{basis}: only the Mole basis is supported")
    keys = frozenset(pair)
    entry = STATE_INPUT_PAIRS.get(keys)
    if entry is None and any("mass" in key.lower() for key in keys):
        raise StatePointError(f"{tuple(pair)}: only the Mole basis is supported")
    if len(pair) != 2 or len(keys) != 2:
        raise StatePointError(f"{tuple(pair)}: exactly two independent state inputs are required")
    if entry is None or isinstance(entry, str):
        raise StatePointError(f"{tuple(pair)}: {entry if entry is not None else 'unsupported state input pair'}")
    route, target = entry
    chemistry = chemistry or {}
    solids = chemistry.get("solids", ())
    if route is not _PairRoute.TP and solids:
        raise StatePointError(f"{tuple(pair)}: solids require fixed temperature and pressure")
    if route is _PairRoute.TRHO:
        if chemistry or phase is not None:
            raise StatePointError(
                "temperature, density: a homogeneous density input admits no chemistry or phase declaration"
            )
        return route, target, ()
    if route is _PairRoute.QUALITY:
        if phase is not None:
            raise StatePointError("phaseFraction: liquid and vapor are implied by the pair")
        return route, target, ()
    if route is not _PairRoute.TP and (phase is None or isinstance(phase, eq.Discover)):
        raise StatePointError(f"{tuple(pair)}: supply a phase declaration with phase=")
    declared = _phases(phase)
    if isinstance(declared, tuple):
        labels = [p.name for p in (*declared, *solids)]
        if len(set(labels)) != len(labels):
            raise StatePointError(f"phase labels must be distinct: {labels}")
    if route in (_PairRoute.FLASH, _PairRoute.TV, _PairRoute.UV):
        assert isinstance(declared, tuple)
        if chemistry.get("reactions") or any(model.parameters.charge_numbers):
            raise StatePointError(f"{tuple(pair)}: this pair requires a neutral nonreacting declaration")
        if route is _PairRoute.TV and len(declared) != 2:
            raise StatePointError(f"{tuple(pair)}: declare two fluid phases")
        if route is _PairRoute.UV and len(declared) > 2:
            raise StatePointError(f"{tuple(pair)}: declare one or two fluid phases")
    return route, target, declared


def _quality_phases(quality: float) -> tuple[eq.Phase, eq.Phase]:
    if not isinstance(quality, Real) or not 0.0 <= quality <= 1.0:
        raise StatePointError("phaseFraction: supply a vapor mole fraction between zero and one")
    if quality == 1.0:
        return eq.Phase("L", kind="liquid", amount=eq.Pinned(0.0)), _SINGLE["Vapor"][0]
    return _SINGLE["Liquid"][0], eq.Phase("V", kind="vapor", amount=eq.Pinned(quality))


class _Reads:
    def __getitem__(self, name: str) -> Any:
        return self.read(name)

    def read(self, name: str, *, basis: str | None = None) -> Any:
        """Read a property in SI units, using the Mole basis by default."""
        basis = "mole" if basis is None else basis.lower()
        if basis not in ("mole", "mass"):
            raise StatePointError(f"{name}: expected a Mole or Mass read basis")
        mass = basis == "mass"
        if mass and ("." in name or name.lower() in ("fraction", "phasefraction")):
            raise StatePointError(f"{name}: only the Mole read basis is supported for this property")
        return self._read(name, mass)

    def _read(self, name: str, mass: bool) -> Any:
        raise NotImplementedError

    def __getattr__(self, name: str) -> Any:
        if name.startswith("_"):
            raise AttributeError(name)
        return self[name]

    def diffusion(self, component: str, partner: str | None = None) -> float:
        """Self diffusion for one ID or Maxwell–Stefan diffusion for two IDs, in m²/s."""
        state = self.state
        value = None if state is None else state.diffusion(component, partner)
        if value is None:
            raise StatePointError("diffusion unavailable for this support or parameter record")
        return float(value)

    def quantity(self, name: str, *, basis: str | None = None) -> Any:
        """Read a property as a Pint quantity in its canonical SI unit."""
        base, _, derivative = name.lower().partition(".d")
        if (unit := _QUANTITY_UNITS.get(base)) is None:
            raise StatePointError(f"{name}: no state-point quantity unit")
        value = self.read(name, basis=basis)
        if basis is not None and basis.lower() == "mass" and _NAMES.get(base) in (*_MASS_FIELDS, *_BASIS_CALORICS, "delta_h_vap"):
            unit = unit.replace("mol", "kg")
        unit = f"({unit or '1'})/{_UNITS[derivative]}" if derivative in ("temperature", "pressure") else unit
        if base == "logfugacitycoefficient" and derivative == "moles":
            unit = "1/mol"
        return quantity(value, unit)


class _Phase(_Reads):
    """Property view of one phase at the time it was solved."""

    def __init__(self, model: Mixture, label: str, kind: str, state: State | None, temperature: float | None = None,
                 pressure: float | None = None, composition: Sequence[float] | None = None,
                 result: eq.EquilibriumResult | None = None, index: int | None = None,
                 compiled: _core.CompiledSystem | None = None, fraction: float | None = None,
                 amount_mol: float | None = None) -> None:
        self._amount_mol = amount_mol
        self._model, self._result, self._index, self._compiled = model, result, index, compiled
        self._label, self.stateOfAggregation, self.state = label, kind, state
        self._values = dict(temperature=temperature, pressure=pressure, fraction=composition, phaseFraction=fraction)
        self.property_results: dict[str, eq.SolvedStateActionResult | _PropertyAction | _core.DensePressureActions | State] = {}

    def _material_values(self, label: str) -> list[tuple[str, str, str | None, tuple[Any, ...]]]:
        return [(name, label, basis, _as_vector(self[name])) for name, basis in _PHASE_INPUTS.items()]

    def _amount(self) -> float:
        if self._result is None:
            if self._amount_mol is None:
                raise StatePointError("supply the phase amount in mol")
            return self._amount_mol
        assert self._index is not None
        return self._result.amounts[self._index]

    def _read(self, name: str, mass: bool) -> Any:
        if self.state is None:
            raise StatePointError(f"{name}: {STATE_DERIVATIVE_PHASE_REFUSALS['Solid']}")
        if "." in name:
            return self._property_derivative(name)
        key = _identifier(name)
        if key in self._values:
            return self._values[key]
        if key == "delta_h_vap":
            raise StatePointError(f"{name}: unpaired phase; select a coexistence result")
        if key in _BASIS_CALORICS:
            quantity, basis, _ = _BASIS_CALORICS[key]
            try:
                if self._result is not None:
                    assert self._compiled is not None and self._index is not None
                    return self._result.phase_caloric(self._compiled, self._index, quantity, basis, mass)
                return self.state.caloric_on_basis(quantity, basis, mass)
            except ValueError as exc:
                message = re.sub(r"\bspecies (\d+)\b",
                                 lambda match: f"species {self._model.component_ids[int(match[1])]}", str(exc))
                raise StatePointError(f"{name}: {message}") from exc
        if self._result is not None:
            if key in _CALORICS:
                assert self._index is not None
                observable = eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseProperty, self._index, 0, _CALORICS[key])
                value = self._observable(key, observable)
                return self.state._mass_specific(value) if mass else value
            if energy := _FREE_ENERGY_INPUTS.get(key):
                value = self.state._free_energy(self[energy], self["entropy"])
                return self.state._mass_specific(value) if mass else value
        field = _STATE_FIELDS[key][0]
        if key in ("viscosity", "thermalConductivity", "diffusionCoefficient"):
            value = getattr(self.state, field)
            if value is None:
                raise StatePointError(f"{name}: transport unavailable for this support or parameter record")
            return value
        return getattr(self.state, _MASS_FIELDS.get(key, field) if mass else field)

    def _pressure_actions(
        self, observable: _core.PropertyObservable, directions: Sequence[_core.PressureActionDirection]
    ) -> list[_core.PropertyActionResult]:
        assert self.state is not None
        kind = self.stateOfAggregation
        if kind == "Unknown":
            kind = _BRANCH[self.state.requested_density_branch]
        # Keep the pressure action on the root selected for this phase.
        return self._model.pressure_actions(
            self.temperature, self.pressure, x=self.fraction, phase=kind.lower(), anchor=self.state,
            observables=[observable], directions=directions,
        ).results

    def _property_derivative(self, name: str) -> Any:
        key, observable, reason = _property_derivative_spec(name)
        if observable is None:
            raise StatePointError(f"{name}: {reason}")
        if self.stateOfAggregation in STATE_DERIVATIVE_PHASE_REFUSALS:
            raise StatePointError(f"{name}: {STATE_DERIVATIVE_PHASE_REFUSALS[self.stateOfAggregation]}")
        if isinstance(observable, str):
            if key in ("heatCapacityCp.Dmoles", "heatCapacityCv.Dmoles"):
                assert self.state is not None
                # Both partials share the same pressure lift at the retained phase density.
                if key not in self.property_results:
                    state = self._model.state(self.temperature, rho=self.state.molar_density, x=self.fraction,
                                              partial_heat_capacities=True)
                    self.property_results["heatCapacityCp.Dmoles"] = self.property_results["heatCapacityCv.Dmoles"] = state
                return getattr(self.property_results[key], observable)
            return getattr(self.state, observable)
        wrt = key.split(".D")[1]
        if wrt == "moles":
            matrix = self._model.log_fugacity_amount_jacobian(
                self.temperature, self.pressure, x=self.fraction, phase=self.stateOfAggregation.lower(),
                amount_mol=self._amount(), anchor=self.state,
            )
            self.property_results[key] = matrix
            return [[item.action for item in row] for row in matrix.jacobian]
        result = self._chart_action(observable, wrt, pressure_chart=True)
        self.property_results[key] = result
        if isinstance(result, list):
            return [item.action for item in result]
        return result.value if observable in _VOLUME_PARTIALS.values() else result.action

    def _chart_action(
        self, prop: _core.PropertyObservable, wrt: _DirectionName, *, pressure_chart: bool
    ) -> _PropertyAction:
        assert self.state is not None
        if prop in _VOLUME_PARTIALS.values():
            return self._pressure_actions(prop, [])[0]
        fields: dict[str, Any] = {"composition": [0.0] * len(self._model.component_ids)}
        coordinates = {"temperature": "temperature", **({"pressure": "pressure"} if pressure_chart else {"density": "molar_density"})}
        match wrt:
            case str() if wrt.lower() in coordinates:
                fields[coordinates[wrt.lower()]] = 1.0
            case ("composition", composition):
                fields["composition"] = values(composition, "", "composition")
            case ("active_parameters", _core.ActiveParameter() as parameter):
                fields["parameter"] = [_core.ParameterActionDirection(parameter.family, parameter.indices, 1.0)]
            case _:
                raise StatePointError(f"{wrt}: no native direction on this state pair")
        if pressure_chart:
            results = self._pressure_actions(prop, [_core.PressureActionDirection(**fields)])
        else:
            results = self._model.density_actions(
                self.temperature, self.state.molar_density, x=self.fraction, observables=[prop],
                directions=[_core.DensityActionDirection(**fields)],
            ).results
        return results if prop == _PROPERTY.LogFugacityCoefficient else results[0]

    def _observable(self, key: str, observable: eq.SolvedStateObservable) -> float | None:
        result = self.property_results.get(key)
        if not isinstance(result, eq.SolvedStateActionResult):
            assert self._result is not None
            zero = eq.SolvedStateActionDirection(
                0.0, 0.0, [0.0] * len(self._model.component_ids), [0.0] * len(self._model.active_parameter_values)
            )
            self.property_results[key] = result = eq.derivative(self._model, self._result, observable, zero, compiled=self._compiled)
        return result.value


class StatePoint(_Reads):
    """Build or update a scalar thermodynamic point with Mole-basis inputs.

    Supply two SI inputs at construction or in update(). Composition persists
    across updates. Each pressure specification declares phases afresh.
    Pressure with volume, density or internal energy requires ``temperature_guess``.
    Temperature with enthalpy, entropy or internal energy requires ``pressure_guess``.
    Enthalpy with entropy requires both guesses. These pairs require declared
    neutral nonreacting fluid phases and complete ideal records for caloric inputs.
    Native equilibrium failures remain inspectable on result.
    Use read(name, basis="Mass") for a homogeneous mass-specific read.
    When multiple phases are present, select one with phase(label).
    """

    def __init__(
        self,
        model: Mixture,
        *,
        fraction: _Composition | None = None,
        feed: eq.Feed | None = None,
        reactions: Sequence[eq.Reaction] | None = None,
        titrants: Sequence[eq.Titrant] | None = None,
        solids: Sequence[eq.Solid] | None = None,
        neutral_reference: eq.NeutralReference | None = None,
        row_tolerance: float | None = None,
        standard_gibbs_j_per_mol: Sequence[float] | None = None,
        **spec: Any,
    ) -> None:
        self._model = model
        self._chemistry = _chemistry_fields(
            reactions=reactions, titrants=titrants, solids=solids, neutral_reference=neutral_reference,
            standard_gibbs_j_per_mol=standard_gibbs_j_per_mol, row_tolerance=row_tolerance,
        )
        if fraction is not None and feed is not None:
            raise StatePointError("composition: supply either fraction or feed")
        if fraction is not None:
            self._feed: eq.Feed | None = self._mole_fractions(fraction)
        elif isinstance(feed, eq.Feed):
            self._feed = eq.Feed(feed.basis, dict(feed.values), solvent_mass_kg=feed.solvent_mass_kg, solvent=feed.solvent)
        else:
            self._feed = feed
        self._composition: tuple[float, ...] | None = None
        self._feed_total: float | None = None
        self.result: eq.EquilibriumResult | None = None
        self._compiled: _core.CompiledSystem | None = None
        self._density_target: float | None = None
        self._phases: dict[str, _Phase] = {}
        self.property_results: dict[str, eq.SolvedStateActionResult] = {}
        if spec:
            self.update(**spec)

    def _mole_fractions(self, fraction: _Composition | None) -> eq.MoleFractions:
        if isinstance(fraction, Mapping):
            return eq.MoleFractions(dict(fraction))
        vector = self._model._composition(fraction)
        if len(vector) != len(self._model.component_ids):
            raise StatePointError(f"fraction: supply one mole fraction for each of {self._model.component_ids}")
        return eq.MoleFractions(dict(zip(self._model.component_ids, vector, strict=True)))

    def update(
        self,
        *,
        phase: _PhaseSpec | None = None,
        fraction: _Composition | None = None,
        basis: str | None = None,
        temperature_guess: Any = None,
        pressure_guess: Any = None,
        **pair: Any,
    ) -> None:
        """Replace the current specification using plain SI scalars or Pint quantities.

        Retain the native result. A raising refusal or native error leaves the previous state unchanged.
        """
        for key, value in pair.items():
            if type(value) not in (float, int) and key in _UNITS:
                pair[key] = si(value, _UNITS[key], key, error=StatePointError)
        guesses = {
            key: guess if guess is None or type(guess) in (float, int) else si(guess, _UNITS[key], f"{key}_guess", error=StatePointError)
            for key, guess in (("temperature", temperature_guess), ("pressure", pressure_guess))
        }
        route, target, declared = admit_state_input_pair(
            pair, model=self._model, phase=phase, chemistry=self._chemistry, basis=basis
        )
        if route is _PairRoute.TRHO and guesses["pressure"] is not None:
            raise StatePointError("pressure_guess: pressure is calculated directly for temperature, density")
        for key, guess in guesses.items():
            if guess is not None and key in pair:
                raise StatePointError(f"{key}_guess: {key} is fixed by {tuple(pair)}")
        if route is _PairRoute.QUALITY:
            declared = _quality_phases(pair["phaseFraction"])
        targets = {_MOLAR_TARGETS[key]: pair[key] for key in pair if key in _MOLAR_TARGETS}
        density_target = None
        if route is _PairRoute.FLASH:
            for key, guess in guesses.items():
                if key not in pair and guess is None:
                    raise StatePointError(f"{tuple(pair)}: supply {key}_guess for the free intensive")
            if "density" in pair:
                density_target = float(pair["density"])
                if not isfinite(density_target) or density_target <= 0:
                    raise StatePointError("density: expected a positive finite molar density")
                targets[_MOLAR_TARGETS["volume"]] = 1.0 / density_target
        if target:
            targets[target] = next(value for key, value in pair.items() if key != "pressure")
        feed = self._feed if fraction is None and self._feed is not None else self._mole_fractions(fraction)
        x = self._composition if fraction is None else None
        feed_total = self._feed_total if x is not None else None
        phases: dict[str, _Phase] = {}
        result = compiled = None
        single = declared[0] if route is _PairRoute.TP and isinstance(declared, tuple) and len(declared) == 1 else None
        if single is not None and (single.pressure_offset_pa != 0 or single.volume_m3 is not None or single.confined_carriers):
            single = None
        if route is _PairRoute.TRHO or (single is not None and not self._chemistry):
            T = pair["temperature"]
            # Native compilation admits any support and guesses attached to a Phase.
            if single is not None and not isinstance(phase, str):
                problem = eq.Problem(T=T, P=pair["pressure"], feed=feed, phases=(single,))
                declared_feed = eq.compile_problem(self._model, problem)
                state_x = tuple(declared_feed.feed_composition)
                feed_total = declared_feed.feed_total
            else:
                if x is None:
                    composition, feed_total = _core.feed_inventory(self._model._model, feed._native(self._model))
                    x = tuple(composition)
                state_x = x
            if single:
                state = self._model.state(T, P=pair["pressure"], phase=single.kind, x=state_x, derived_properties=True)
                label = single.name
            else:
                state = self._model.state(T, rho=pair["density"], x=state_x, derived_properties=True)
                label = "Unknown"
            phases[label] = _Phase(
                self._model, label, _BRANCH[state.returned_density_branch], state, T, pair.get("pressure", state.pressure), state_x,
                fraction=1.0, amount_mol=feed_total,
            )
        else:
            temperature, pressure = (pair[name] if name in pair else eq.Free(guess) for name, guess in guesses.items())
            problem = eq.Problem(T=temperature, P=pressure, feed=feed, phases=declared, **targets, **self._chemistry)
            prepared = None
            if problem.reactions:
                if route is _PairRoute.QUALITY and 0.0 < pair["phaseFraction"] < 1.0:
                    prepared = eq.compile_problem(self._model, problem)
                    if not prepared.conserves_total_moles:
                        raise StatePointError("phaseFraction: an interior value requires conserved total moles")
                elif target in _MOLAR_CALORIC_TOTALS:
                    # The native compiler exposes conservation on the corresponding extensive declaration.
                    total = _MOLAR_CALORIC_TOTALS[target]
                    extensive_targets: dict[str, Any] = {target: None, total: 0.0}
                    extensive = replace(problem, **extensive_targets)
                    if not eq.compile_problem(self._model, extensive).conserves_total_moles:
                        raise StatePointError(f"{tuple(pair)}: molar targets require conserved total moles. Use {total}=")
            result = eq.solve_equilibrium(self._model, problem, prepared=prepared)
            if result.success:
                assert result.declaration is not None
                compiled = prepared if prepared is not None else eq.compile_problem(self._model, result.declaration)
                phases = self._solved_phases(result, compiled, isinstance(declared, eq.Discover))
        self._feed, self._composition, self._phases, self.result, self._compiled = feed, x, phases, result, compiled
        self._feed_total = feed_total
        self._density_target = density_target
        self.property_results = {}

    def _solved_phases(self, result: eq.EquilibriumResult, compiled: _core.CompiledSystem, discovered: bool) -> dict[str, _Phase]:
        declaration = result.declaration
        assert declaration is not None and result.temperature is not None
        identified = result.identified_phase_states(compiled) if discovered else []
        phases = {}
        fluids = zip(declaration.phases, result.molar_densities, result.phase_fractions, result._local_pressures(), strict=True)
        for k, (fluid, density, share, pressure) in enumerate(fluids):
            composition = result.phase_mole_fractions(k)
            state = self._model.state(result.temperature, rho=density, x=composition, derived_properties=True)
            kind = _BRANCH[identified[k]] if discovered else ("Liquid" if fluid.kind == _core.PhaseKind.Liquid else "Vapor")
            phases[fluid.name] = _Phase(
                self._model, fluid.name, kind, state, result.temperature, pressure, tuple(composition),
                result, k, compiled, share,
            )
        for k, solid in enumerate(declaration.solids):
            phases[solid.name] = _Phase(self._model, solid.name, "Solid", None, result=result, index=k)
        return phases

    @property
    def success(self) -> bool:
        return self.result.success if self.result is not None else bool(self._phases)

    @property
    def phaseLabels(self) -> tuple[str, ...]:
        return tuple(self._phases)

    @property
    def stateOfAggregation(self) -> tuple[str, ...]:
        return tuple(view.stateOfAggregation for view in self._phases.values())

    def _require_state(self) -> None:
        if not self.success:
            raise StatePointError(self.result.message if self.result is not None else "supply a pair of state inputs")

    def phase(self, label: str) -> _Phase:
        """Read one phase by its declared or discovered label."""
        self._require_state()
        if label not in self._phases:
            raise StatePointError(f"phase {label!r}: available phases {self.phaseLabels}")
        return self._phases[label]

    def coexistence_enthalpy_gap(self, *, liquid: str | None = None, vapor: str | None = None,
                                basis: str | None = None) -> eq.CoexistenceEnthalpyGap:
        """Read the vapor minus liquid enthalpy, with both phase compositions and SI units."""
        basis = "mole" if basis is None else basis.lower()
        if basis not in ("mole", "mass"):
            raise StatePointError("delta_h_vap: expected a Mole or Mass read basis")
        if self.result is None:
            raise StatePointError("delta_h_vap: unpaired state; a liquid-vapor coexistence result is required")
        if self.result.topology_event == eq.TopologyEvent.PhasesCoalesced:
            raise StatePointError("delta_h_vap: coalesced phases have no coexistence enthalpy gap")
        if self._compiled is None:
            raise StatePointError(f"delta_h_vap: unqualified coexistence: {self.result.message}")
        indices = []
        for kind, label in (("Liquid", liquid), ("Vapor", vapor)):
            matches = [p._index for name, p in self._phases.items()
                       if p.stateOfAggregation == kind and (label is None or label == name)]
            if len(matches) != 1 or matches[0] is None:
                raise StatePointError(f"delta_h_vap: select one {kind.lower()} phase from {self.phaseLabels}")
            indices.append(matches[0])
        try:
            return self.result.coexistence_enthalpy_gap(self._compiled, *indices, mass=basis == "mass")
        except ValueError as exc:
            raise StatePointError(f"delta_h_vap: {exc}") from exc

    def reference(self, **kwargs: Any) -> Reference:
        """Call Mixture.reference at this point's resolved temperature and pressure."""
        self._require_state()
        temperature, pressure = self.temperature, self.pressure
        if temperature is None or pressure is None or not (isfinite(temperature) and isfinite(pressure)):
            raise StatePointError("reference: the point requires finite temperature and pressure")
        return self._model.reference(temperature, pressure, **kwargs)

    def boundary_actions(
        self, kind: eq.BoundaryKind, name: str, path: eq.BoundaryPath, observables: Sequence[_ObservableName] | None = None,
        *, location: eq.BoundaryLocation | None = None, **event_options: Any,
    ) -> eq.BoundaryActions:
        """Evaluate one-sided first actions at this point's pinned equilibrium.

        Use the observable names and phase labels of derivative. Pass side,
        adjacent branches or locator data as BoundaryEvent keyword arguments.
        The path describes external motion on the adjacent branches, which
        can include the intensive solved for at the pinned point.
        """
        if self.result is None or (declaration := self.result.declaration) is None:
            raise StatePointError("boundary_actions: a declared equilibrium result is required")
        event = eq.BoundaryEvent(kind, name, self.result, path, **event_options)
        reads = [self._equilibrium_observable(of, declaration) for of in (() if observables is None else observables)]
        return eq.boundary_actions(self._model, event, reads, location, compiled=self._compiled)

    def derivative(
        self, of: _ObservableName, wrt: _DirectionName
    ) -> eq.SolvedStateActionResult | _PropertyAction:
        """Read a native first action along this point's specification.

        Use a bare name for a scalar input. Homogeneous directions also accept
        ('composition', increments) and ('active_parameters', ActiveParameter).
        Equilibrium directions use ('feed_amounts_mol', component),
        ('active_parameters', index), or ('reaction_coefficients', reaction_index,
        coefficient_index). Observable tuples select a phase and, for fraction and
        logFugacityCoefficient, a component. Molar-volume partials are returned in the native value field.
        """
        result = self.result
        if result is not None and (declaration := result.declaration) is not None:
            observable = self._equilibrium_observable(of, declaration)
            return eq.derivative(
                self._model, result, observable, self._equilibrium_direction(wrt, declaration), compiled=self._compiled
            )
        self._require_state()
        name, *indices = (of,) if isinstance(of, str) else of
        key = _NAMES.get(name.lower(), name)
        if indices:
            raise StatePointError(f"{of}: homogeneous derivatives have no phase or component selector")
        phase = next(iter(self._phases.values()))
        assert phase.state is not None
        pressure_chart = phase.state.requested_density_branch != DensityBranch.Unspecified
        if pressure_chart and key == "volume":
            prop = _VOLUME_PARTIALS.get(wrt.lower()) if isinstance(wrt, str) else None
            if prop is None:
                raise StatePointError(f"{of}, {wrt}: no native molar-volume action for this direction")
        else:
            prop = _CHART_PROPERTIES.get(key)
            if prop is None:
                raise StatePointError(f"{of}: {_NO_OBSERVABLE} on this state pair")
        return phase._chart_action(prop, wrt, pressure_chart=pressure_chart)

    def _equilibrium_observable(
        self, of: _ObservableName, declaration: _core.EquilibriumProblem
    ) -> _ObservableName | eq.SolvedStateObservable:
        key, *indices = (of,) if isinstance(of, str) else of
        name = _NAMES.get(key.lower(), key)
        kind = _EQUILIBRIUM_OUTPUTS.get(name, name)
        if name in _CALORICS:
            kind = "PhaseProperty"
        elif name not in _EQUILIBRIUM_OUTPUTS and name not in _EQUILIBRIUM_NATIVE:
            raise StatePointError(f"{name}: no native equilibrium derivative observable")
        if not kind.startswith(("Phase", "Solid")):
            if indices:
                raise StatePointError(f"{name}: a system quantity takes no phase selector")
            return kind
        component = name in ("fraction", "logFugacityCoefficient")
        if component and len(indices) != 2:
            raise StatePointError(f"{name}: select a phase and a component")
        if not component and (len(indices) > 1 or (name in _SELECTED_PHASE_OUTPUTS and not indices)):
            raise StatePointError(f"{name}: select one phase")
        solid = kind.startswith("Solid")
        phases = {label: view._index for label, view in self._phases.items() if (view.stateOfAggregation == "Solid") == solid}
        if not self._phases:
            specs: Sequence[_core.SolidSpec | _core.PhaseSpec] = declaration.solids if solid else declaration.phases
            phases = {spec.name: index for index, spec in enumerate(specs)}
        selected = indices[0] if indices else next(iter(phases)) if len(phases) == 1 else None
        phase = phases.get(selected) if isinstance(selected, str) else selected
        if not isinstance(phase, int) or not 0 <= phase < len(phases):
            raise StatePointError(f"{name}: {STATE_DERIVATIVE_PHASE_REFUSALS['multiple']} from {list(phases)}")
        if kind == "PhaseProperty":
            return eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseProperty, phase, 0, _CALORICS[name])
        return (kind, phase, indices[1]) if component else (kind, phase)

    def _equilibrium_direction(
        self, wrt: _DirectionName, declaration: _core.EquilibriumProblem
    ) -> str | tuple[str, str | int] | eq.SolvedStateActionDirection:
        if isinstance(wrt, str) and wrt.lower() == "phasefraction":
            raise StatePointError(f"{wrt}: {_QUALITY_DIRECTION_REFUSAL}")
        if isinstance(wrt, tuple) and len(wrt) == 2 and wrt[0] in ("feed_amounts_mol", "active_parameters"):
            return wrt
        if isinstance(wrt, str):
            name = _NAMES.get(wrt.lower(), wrt)
            if name in _INTENSIVE_DIRECTIONS and not getattr(declaration, name).free:
                return _INTENSIVE_DIRECTIONS[name]
            if name == "density" and self._density_target is not None:
                return eq.SolvedStateActionDirection(
                    0.0, 0.0, [0.0] * len(self._model.component_ids), [0.0] * len(self._model.active_parameter_values),
                    volume_m3_per_mol=-(1.0 / self._density_target) / self._density_target,
                )
            target = _MOLAR_TARGETS.get(name, name)
            if target in (*_MOLAR_TARGETS.values(), *_MOLAR_CALORIC_TOTALS.values()):
                if getattr(declaration, target) is not None:
                    return target
                total = _MOLAR_CALORIC_TOTALS.get(target)
                if total and getattr(declaration, total) is not None:
                    # Only an unqualified alias follows the admitted target's basis.
                    return total if name in _MOLAR_TARGETS else target
        elif len(wrt) == 3 and wrt[0] == "reaction_coefficients":
            _, reaction, coefficient = wrt
            if 0 <= reaction < len(declaration.reactions) and 0 <= coefficient < 4:
                increments = [[0.0] * 4 for _ in declaration.reactions]
                increments[reaction][coefficient] = 1.0
                return eq.SolvedStateActionDirection(0.0, 0.0, [0.0] * len(self._model.component_ids),
                                                    [0.0] * len(self._model.active_parameter_values), increments)
        raise StatePointError(f"{wrt}: no native input direction on this equilibrium pair")

    def _read(self, name: str, mass: bool) -> Any:
        if name.lower() == "delta_h_vap":
            return self.coexistence_enthalpy_gap(basis="Mass" if mass else "Mole").value
        self._require_state()
        result, first = self.result, next(iter(self._phases.values()))
        if "." in name:
            if len(self._phases) != 1:
                raise StatePointError(f"{name}: {STATE_DERIVATIVE_PHASE_REFUSALS['multiple']} from {self.phaseLabels}")
            return first[name]
        if name in ("solid_amounts", "solid_affinity_decades") and result is not None:
            return getattr(result, name)
        system = _SYSTEM_NAMES.get(name.lower()) if result is not None else None
        key = "state" if name == "state" else (system or _identifier(name))
        if key == "phaseFraction":
            return (1.0,) if result is None else tuple(result.phase_fractions)
        if key == "temperature":
            return first["temperature"]
        if key == "pressure":
            # Single-phase offset states report their local phase pressure; multi-phase
            # compartments report the order-independent declared base pressure at the top
            # level while each `point.phase(label)` retains its local solved pressure.
            return result.pressure if result is not None and result.phase_count > 1 else first["pressure"]
        if result is not None:
            solid_present = any(eq.solid_activities(result))
            if mass and system:
                raise StatePointError(f"{name}: system totals use the absolute feed basis")
            if (molar := not mass and key in _SYSTEM_TOTALS) or system:
                if molar and solid_present:
                    raise StatePointError(f"{name}: the Mole basis counts fluid phases")
                assert self._compiled is not None
                kind = getattr(eq.SolvedStateObservableKind, system or _SYSTEM_TOTALS[key])
                self.property_results[key] = action = result.system_property(self._compiled, kind, molar=molar)
                return action.value if action.status == eq.SolvedStateActionStatus.Available else None
            if key == "fraction" and result.phase_count > 1:
                if self._chemistry.get("reactions") or solid_present:
                    return None
                if self._chemistry.get("titrants") and (solved := result.solved_feed_mol) is not None:
                    total = sum(solved)
                    return tuple(amount / total for amount in solved)
                return tuple(result.feed_composition)
            if result.phase_count > 1 or (solid_present and key != "fraction"):
                raise StatePointError(f"{name}: select a phase from {self.phaseLabels}")
        return first.state if key == "state" else first._read(key, mass)
