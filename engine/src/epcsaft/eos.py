"""Construct native Helmholtz fluid models and request state properties.

Temperatures use K, pressure Pa, molar density mol/m³ and mole fractions a
dimensionless molar basis. Total caloric state properties are molar and
require explicit ideal-gas thermochemistry; residual properties retain their
native reference. Exact physical directional actions follow ALG-ACTIONS.
Parameter names and array order come from ``Parameters``.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast

from . import _core
from ._declarations import set_fields as _set_fields
from .equilibrium.problem import _index, _vector
from .parameters import Parameters, _record_document
from .reference import Reference

if TYPE_CHECKING:
    from .equilibrium import Problem

State = _core.State
StateBatch = _core.StateBatch
Superancillary = _core.Superancillary
StateStatus = _core.StateStatus
DensityPressureClosure = _core.DensityPressureClosure
DensityPressureWitness = _core.DensityPressureWitness
VirialCoefficients = _core.VirialCoefficients
VirialParameterColumn = _core.VirialParameterColumn
VirialParameterStatus = _core.VirialParameterStatus
LogFugacityTerms = _core.LogFugacityTerms
VirialCoefficientActions = _core.VirialCoefficientActions
IdealPolynomial = _core.IdealPolynomial
IdealShomate = _core.IdealShomate
IdealNASA7 = _core.IdealNASA7
IdealNASA9 = _core.IdealNASA9
IdealDIPPR107 = _core.IdealDIPPR107
IdealCorrelation = _core.IdealCorrelation
IdealInterval = _core.IdealInterval
ThermochemistryRecord = _core.ThermochemistryRecord
ThermochemistryStatus = _core.ThermochemistryStatus
FormationReference = _core.FormationReference
CaloricBasis = _core.CaloricBasis
CaloricQuantity = _core.CaloricQuantity
DensityBranch = _core.DensityBranch
DensityDiagnostics = _core.DensityDiagnostics
DensityDiagnosticRequest = _core.DensityDiagnosticRequest
DensityPathologyReport = _core.DensityPathologyReport
DerivativeOrder = _core.DerivativeOrder
ParameterFamily = _core.ParameterFamily
ActiveParameter = _core.ActiveParameter
GAS_CONSTANT_J_PER_MOL_K = _core.GAS_CONSTANT_J_PER_MOL_K
PropertyObservable = _core.PropertyObservable
PropertyActionStatus = _core.PropertyActionStatus
DensityActionDirection = _core.DensityActionDirection
PressureActionDirection = _core.PressureActionDirection
ParameterActionDirection = _core.ParameterActionDirection
PropertyActionDiagnostics = _core.PropertyActionDiagnostics
PropertyActionResult = _core.PropertyActionResult
PropertyActionBatch = _core.PropertyActionBatch
DenseDensityActions = _core.DenseDensityActions
DensePressureActions = _core.DensePressureActions
ParameterError = _core.ParameterError
EosError = _core.EosError
DensityStructureError = _core.DensityStructureError


def property_asl_record(model: Mixture, require_phase_identity: bool | None = None, solids: Sequence[_core.SolidSpec] | None = None,
                        neutral_reference: _core.NeutralReferenceDeclaration | None = None) -> str:
    """Serialize a declared model for native ASL property callbacks.

    Parameters
    ----------
    model : Mixture
        Model whose parameters retain their source document; its thermochemistry and
        solver options are serialized with it.
    require_phase_identity : bool, default False
        Refuse unclassified pressure roots in the declared initial VLE domain; false admits them for single-phase endpoint diagnostics.
    solids : Sequence[SolidSpec], optional
        Pure solids, each with a ln K(T) correlation (a scalar K is refused); each adds one solid row.
    neutral_reference : NeutralReferenceDeclaration or None
        Source-basis neutral reference, required when solids are given.

    Returns
    -------
    str
        Native record string containing the parameter, thermochemistry and solid declarations.

    Raises
    ------
    ValueError
        The parameters retain no document, or carry the stored cause a fit could not be written into it.

    Notes
    -----
    Serialization supplies no state prediction. The native ASL adapter owns subsequent values and exact derivatives.
    """
    return _core.property_asl_record(_record_document(model.parameters), model._model, bool(require_phase_identity), solids or (),
                                     neutral_reference)



def ionic_reference_asl_record(
    model: Mixture,
    *,
    solvent_fractions: Sequence[float],
    ions: tuple[str, str],
    stoichiometry: tuple[int, int],
) -> str:
    """Serialize a fixed model and ion-free solvent for the ionic reference ASL callback.

    Call `epcsaft_ionic_reference(T, P, record, selector)` with T in K,
    P in Pa, and selector `"0"` or `"1"` in the declared ion order. It
    returns the selected infinite-dilution log fugacity coefficient and
    provides its exact T and P derivatives through second order.

    Supply normalized solvent mole fractions in model component order and
    positive stoichiometric counts for a charge-balanced ion pair. The
    callback uses the same liquid root and single-ion convention as
    :meth:`Mixture.reference` and the parameter document captured when the
    mixture was constructed. A solvent with any ionic content is refused.
    """
    first, second = ions
    if first not in model.component_ids or second not in model.component_ids:
        raise ParameterError(f"unknown ion component in {ions}")
    indices = (model.component_ids.index(first), model.component_ids.index(second))
    document = model._ionic_reference_document
    if isinstance(document, str):
        raise ValueError(document)
    return _core.ionic_reference_asl_record(
        document, model._model, solvent_fractions, indices, stoichiometry,
    )


def solid_calorics(intervals: Sequence[Mapping[str, Any]], source_pressure: float) -> list[_core.IdealInterval]:
    """Map a source Shomate solid record to the native caloric intervals."""
    result = []
    for i, item in enumerate(intervals):
        if item["form"] != "shomate":
            raise ValueError("expected Shomate solid calorics")
        coefficients = item["coefficients"]
        form = _core.IdealShomate(coefficients, coefficients[-1] * 1000.0)
        result.append(_core.IdealInterval(item["lower_K"], item["upper_K"], True, i == len(intervals) - 1,
                                          _core.IdealCorrelation(form, source_pressure)))
    return result


class ThermochemistryPacket:
    """Load source-labelled ideal-gas thermochemistry once.

    Attributes
    ----------
    species_ids : tuple of str
        Source species identifiers in packet order; no physical unit.

    Notes
    -----
    Input temperatures are K and standard pressure is Pa. Native preparation
    rescales the nine NASA9 coefficients by the source gas constant divided by
    the Engine gas constant (both J/(mol K)). NASA9 intervals are lower-inclusive
    and upper-exclusive except for the last interval, whose upper end is included.
    Dimensional heat-capacity polynomials retain open bounds and explicit anchors.
    ``select`` only copies and reorders the prepared records (ALG-CALORICS).
    """

    __slots__ = ("species_ids", "_record")

    def __init__(self, path: str | Path) -> None:
        """Read a NASA9 or centred-polynomial record file.

        Parameters
        ----------
        path : str or pathlib.Path
            Version 1 JSON file. ``nasa-glenn-nasa9-records`` uses coefficient
            order ``a1 a2 a3 a4 a5 a6 a7 b1 b2`` and a source gas constant
            in J/(mol K). ``ideal-gas-cp-polynomial-records`` uses dimensional
            molar Cp coefficients in ascending powers of T minus the reference
            temperature. Interval bounds use K and standard pressure Pa.
            An optional per-species ``formation_reference`` records the H and S
            curve bases, source state, anchor temperature, and signed F-minus-NF
            offsets in J/mol and J/(mol K).

        Raises
        ------
        ParameterError
            The form/version/order is unsupported, species identifiers repeat,
            or native thermochemistry admission refuses the records.
        OSError
            The file cannot be read.
        json.JSONDecodeError
            The file is not valid JSON. Missing required keys raise ``KeyError``.
        """
        document = json.loads(Path(path).read_text(encoding="utf-8"))
        form = (document.get("schema"), document.get("schema_version"), document.get("coefficient_order"))
        polynomial = form == ("ideal-gas-cp-polynomial-records", 1, "ascending-centred-powers")
        if not polynomial and form != ("nasa-glenn-nasa9-records", 1, "a1 a2 a3 a4 a5 a6 a7 b1 b2".split()):
            raise ParameterError("unsupported thermochemistry packet form or version")
        p0, species = document["standard_pressure_Pa"], document["species"]
        self.species_ids: tuple[str, ...] = tuple(item["species_id"] for item in species)
        if len(set(self.species_ids)) != len(self.species_ids):
            raise ParameterError("duplicate thermochemistry species")

        def interval(item: Any, last: bool) -> IdealInterval:
            coefficients = item["coefficients"]
            cp: IdealPolynomial | IdealNASA9
            if polynomial:
                cp = IdealPolynomial(coefficients, item["reference_temperature_K"],
                                     item["reference_enthalpy_J_per_mol"], item["reference_entropy_J_per_mol_K"])
            else:
                cp = IdealNASA9(coefficients)
            return IdealInterval(item["lower_K"], item["upper_K"], not polynomial, last and not polynomial,
                                 IdealCorrelation(cp, p0))

        groups = [[item] if polynomial else sorted(item["intervals"], key=lambda row: row["lower_K"]) for item in species]
        bases = {"Declared": CaloricBasis.Declared, "Formation": CaloricBasis.Formation, "NonFormation": CaloricBasis.NonFormation}
        references = []
        for item in species:
            metadata = item.get("formation_reference")
            references.append(None if metadata is None else FormationReference(
                bases[metadata.get("enthalpy_basis", "Declared")],
                bases[metadata.get("entropy_basis", "Declared")],
                metadata["reference_state"], metadata["reference_temperature_K"],
                metadata.get("enthalpy_offset_J_per_mol"), metadata.get("entropy_offset_J_per_mol_K"),
            ))
        record = ThermochemistryRecord(
            p0, [[interval(item, item is group[-1]) for item in group] for group in groups],
            references if any(ref is not None for ref in references) else [],
        )
        self._record = record if polynomial else _core.prepare_thermochemistry(record, document["gas_constant_J_per_mol_K"])

    def select(self, species_ids: Sequence[str]) -> ThermochemistryRecord:
        """Copy prepared thermochemistry into the requested species order.

        Parameters
        ----------
        species_ids : sequence of str
            Identifiers to select, in the consuming model's component order.

        Returns
        -------
        record : ThermochemistryRecord
            Ideal-gas intervals with bounds in K and standard pressure in Pa.

        Raises
        ------
        ParameterError
            Any identifier is absent from the packet.
        """
        if missing := [item for item in species_ids if item not in self.species_ids]:
            raise ParameterError(f"thermochemistry packet has no species {missing[0]}")
        prepared = self._record.component_intervals
        references = self._record.formation_references
        indices = [self.species_ids.index(i) for i in species_ids]
        return ThermochemistryRecord(self._record.standard_pressure, [prepared[i] for i in indices],
                                     [references[i] for i in indices] if references else [])


_BRANCHES = {None: DensityBranch.Unspecified, "vapor": DensityBranch.Vapor, "liquid": DensityBranch.Liquid}


def _branch(phase: str | None) -> _core.DensityBranch:
    if phase is None or isinstance(phase, str) and phase in _BRANCHES:
        return _BRANCHES[phase]
    raise ParameterError(f"unknown phase {phase}; expected liquid, vapor or None")


def _state_coordinate[T](rho: T | None, pressure: T | None) -> T:
    value = rho if pressure is None else pressure
    if value is None or (rho is not None and pressure is not None):
        raise ParameterError("exactly one of rho or P is required")
    return value


def _anchor_density(anchor: State | None) -> float | None:
    return anchor.molar_density if anchor else None


@dataclass(frozen=True, slots=True)
class ThermodynamicFactor:
    """Dimensionless fixed-T,P composition actions. Full rows follow row_ids, Γ uses axis_ids on both axes."""

    row_ids: tuple[str, ...]
    axis_ids: tuple[str, ...]
    dependent_ids: tuple[str, ...]
    basis: str
    chart: list[list[float]]
    gamma: list[list[float | None]]
    eos_gauge_rows: list[list[float | None]]
    neutral_actions: list[list[float | None]]
    row_status: list[list[_core.PropertyActionStatus]]
    neutral_status: list[list[_core.PropertyActionStatus]]
    domain_violations: list[_core.OutsideDomain] | None


class Mixture:
    """Evaluate a fluid mixture with an explicit mole-fraction composition.

    Attributes
    ----------
    parameters : epcsaft.parameters.Parameters
        Parameter declaration used to construct the model.
    component_ids : tuple of str
        Component order for all compositions and component result arrays.
    site_ids : tuple of tuple of str
        Association-site order as (component identifier, site identifier).

    Notes
    -----
    At least two components are required for ``Mixture`` itself. ``Pure``
    uses the same calculations at dimensionless mole fraction ``x = (1,)``.
    Native construction copies parameter, thermochemistry and solver inputs;
    subsequent caller edits do not redefine the constructed native model.
    An explicit x sequence needs one finite nonnegative entry per component and
    a sum of one within native tolerance; an empty sequence is refused. State
    and property-action requests also require electroneutrality.
    """

    __slots__ = ("_ionic_reference_document", "_model", "component_ids", "parameters", "site_ids")

    parameters: Parameters
    component_ids: tuple[str, ...]
    site_ids: tuple[tuple[str, str], ...]
    _model: _core.HelmholtzModel
    _ionic_reference_document: _core.ParameterDocument | str

    def __init__(
        self,
        parameters: Parameters,
        *,
        thermochemistry: ThermochemistryRecord | None = None,
        active_parameters: Sequence[ActiveParameter] | None = None,
        solver_options: Mapping[str, float] | None = None,
    ) -> None:
        """Construct the native Helmholtz model for the declared components.

        Parameters
        ----------
        parameters : epcsaft.parameters.Parameters
            Ordered physical parameter declaration; at least two components.
        thermochemistry : ThermochemistryRecord, optional
            Ideal-gas molar thermochemistry in component order, with temperature
            intervals in K and reference pressure in Pa. Required for total calorics.
        active_parameters : sequence of ActiveParameter, optional
            Native parameter coordinates whose exact derivatives are requested.
            Each coordinate retains the physical unit of its parameter family.
        solver_options : mapping of str to float, optional
            Native solver tolerances and work limits; each named option retains
            its native unit (ALG-TERMINATION).

        Raises
        ------
        ParameterError
            Fewer than two components, or native input admission fails.
        """
        if len(parameters.component_ids) < 2 and type(self) is Mixture:
            raise ParameterError("Mixture requires at least two components")
        self.parameters = parameters
        self.component_ids = parameters.component_ids
        self.site_ids = parameters.site_ids
        self._model = _core.HelmholtzModel(parameters._native, active_parameters or (), thermochemistry, solver_options, parameters._bounds)
        try:
            document = _record_document(parameters)
        except ValueError as refusal:
            self._ionic_reference_document = str(refusal)
        else:
            self._ionic_reference_document = _core.ParameterDocument(document)

    def outside_domains(self, x: Sequence[float], *, T: float | None = None,
                        P: float | None = None) -> list[_core.OutsideDomain]:
        """Report exceeded bounds at mole fractions x, temperature T in K and pressure P in Pa."""
        return _core.outside_domains(self.parameters._native, self.parameters._bounds, x, T, P)

    def states(
        self, T: Sequence[float], *, rho: float | Sequence[float] | None = None,
        P: float | Sequence[float] | None = None,
        x: Sequence[float] | Mapping[str, float] | Sequence[Sequence[float]] | None = None,
        phase: str | None = None, derived_properties: bool | None = None,
        partial_heat_capacities: bool | None = None, workers: int | None = None,
    ) -> StateBatch:
        """Evaluate independent homogeneous states in one native call.

        Parameters
        ----------
        T : sequence of float
            Row-aligned absolute temperatures in K.
        rho : float or sequence of float, optional
            Shared or row-aligned molar density in mol/m³. Specify rho or P.
        P : float or sequence of float, optional
            Shared or row-aligned pressure in Pa. Specify rho or P.
        x : sequence or mapping, optional
            Shared mole fractions or an N-by-C component-order matrix.
            Pure defaults to (1,); a mixture requires composition.
        phase : {'liquid', 'vapor', None}, optional
            Shared pressure-density branch, with no preceding-row anchor.
        derived_properties : bool, optional
            Request the scalar derived properties on every row.
        partial_heat_capacities : bool, optional
            Include derived properties and partial molar Cp and Cv on every row.
        workers : int, optional
            Number of native workers. Use zero for hardware concurrency or omit for one worker.

        Returns
        -------
        StateBatch
            Ordered stored States, property list columns in scalar SI units,
            and per-row exception categories, causes and numerical records.
            PressurePrecisionLimited retains a finite State and its signed density
            bracket. An unresolved pressure check can also retain a finite row.

        Raises
        ------
        ParameterError
            Structural inputs disagree, composition is missing, phase is unknown,
            or workers is negative.
        TypeError
            Numeric arrays cannot be converted to the declared shapes.

        Notes
        -----
        Physical refusals affect only their row. There is no implicit
        continuation or global phase-stability claim.
        """
        workers = 1 if workers is None else workers
        if workers < 0:
            raise ParameterError("workers must be nonnegative")
        value, branch = _state_coordinate(rho, P), _branch(phase)
        values = cast(Sequence[float], value) if hasattr(value, "__iter__") else (cast(float, value),)
        matrix = x is not None and not isinstance(x, Mapping) and len(x) > 0 and hasattr(x[0], "__iter__")
        composition = cast(Sequence[Sequence[float]], x) if matrix else (self._composition(cast(Any, x)),)
        return self._model.states(T, values, composition, P is not None, branch, bool(derived_properties),
                                  workers, bool(partial_heat_capacities))

    def virial_coefficients(
        self, T: float, x: Mapping[str, float] | Sequence[float] | None = None, *,
        fourth: bool | None = None, parameter_columns: bool | None = None,
    ) -> VirialCoefficients:
        """Return exact neutral-model B (m³/mol) and C (m⁶/mol²) at T in K.

        Set fourth to include D (m⁹/mol³). Set parameter_columns to obtain
        derivatives of B and C at fixed T, x and topology in active parameter
        order, per native family unit. Each column reports its own status.

        Composition follows component order or component identifiers. Charged
        declarations refuse even on an ion-free composition face.
        """
        return self._model.virial_coefficients(T, self._composition(x), bool(fourth), bool(parameter_columns))

    def log_fugacity_terms(self, T: float, rho: float, x: Mapping[str, float] | Sequence[float] | None = None) -> LogFugacityTerms:
        """Return each residual Helmholtz term's share of ln phi_i at T (K), rho (mol/m³) and x.

        Every field holds ``d(n a_k)/dn_i`` per component, dimensionless; ln phi_i is their sum
        minus ``log_compressibility_factor`` (ln Z, reported once). Charged components
        on an ion-free support are None, as in ``State.log_fugacity_coefficient``.
        """
        return self._model.log_fugacity_terms(T, rho, self._composition(x))

    def virial_coefficient_actions(
        self, T: float, x: Mapping[str, float] | Sequence[float] | None = None, *, temperature_direction: float | None = None,
        composition_direction: Mapping[str, float] | Sequence[float] | None = None,
    ) -> VirialCoefficientActions:
        """Return B and C with their exact derivatives along a direction in T (K) and x.

        `second_action` and `third_action` are dB and dC per unit of the direction:
        `temperature_direction=1` gives d/dT; a composition direction must sum to
        zero (fixed total) and `[1, -1]` gives d/dx of the first component of a binary.
        """
        direction = [] if composition_direction is None else self._composition(composition_direction)
        return self._model.virial_coefficient_actions(T, self._composition(x), temperature_direction or 0.0, direction)

    def state(
        self,
        T: float,
        *,
        rho: float | None = None,
        P: float | None = None,
        x: Sequence[float] | Mapping[str, float] | None = None,
        phase: str | None = None,
        anchor: State | None = None,
        derived_properties: bool | None = None,
        partial_heat_capacities: bool | None = None,
    ) -> State:
        """Evaluate a state at fixed molar density or solve density at fixed pressure.

        Parameters
        ----------
        T : float
            Absolute temperature in K.
        rho : float, optional
            Molar density in mol/m³; specify exactly one of ``rho`` and ``P``.
        P : float, optional
            Pressure in Pa for a native density solve.
        x : sequence of float or mapping of str to float, optional
            Dimensionless mole fractions in component order. Unnamed mapping
            components are zero; a mixture requires an explicit composition.
        phase : {'liquid', 'vapor', None}, optional
            Density branch for a pressure solve; ``None`` leaves it unspecified.
        anchor : State, optional
            Previous density (mol/m³) used as a pressure-solve anchor.
        derived_properties : bool, optional
            Request response functions and partial molar volume, enthalpy, entropy and internal energy.
        partial_heat_capacities : bool, optional
            Include derived properties and partial molar Cp and Cv in J/(mol K).
            Only this request needs third-order mixture derivatives.

        Returns
        -------
        state : State
            Native state: pressure in Pa, density in mol/m³, dimensionless residual
            Helmholtz energy divided by RT, and available molar calorics in J/mol
            or J/(mol K). Free energies and fugacities follow the native state
            chart. Explicit ``mass_*`` fields use the native mixture molar mass
            and require positive component masses on the occupied support.
            Use ``state.caloric_on_basis(quantity, basis, mass=False)`` for
            enthalpy, entropy or Gibbs energy on a declared formation or
            nonformation reference. Optional properties retain their
            availability diagnostics.

        Raises
        ------
        ParameterError
            Both/neither density and pressure are supplied, phase is unknown,
            composition is missing or names/physical inputs are inadmissible.
        DensityStructureError
            The requested pressure-density branch cannot be established.
        EosError
            Native thermodynamic evaluation fails.

        Notes
        -----
        For a density input, branch and anchor do not select a root. Density solves
        and their finite-search limits follow ALG-DENSITY. State availability does
        not establish global phase stability.
        """
        value, branch = _state_coordinate(rho, P), _branch(phase)
        composition, derived = self._composition(x), bool(derived_properties)
        capacities = bool(partial_heat_capacities)
        if P is None:
            return self._model.state(T, value, composition, derived, capacities)
        return self._model.state_at_pressure(T, value, composition, branch, _anchor_density(anchor), derived, capacities)

    def mixing_properties(
        self, T: float, P: float, *, phase: str, pure_phases: Sequence[str | None],
        quantities: Sequence[_core.MixingQuantity],
        x: Sequence[float] | Mapping[str, float] | None = None,
    ) -> _core.MixingProperties:
        """Evaluate selected excess and mixing properties at T in K and P in Pa.

        Supply mixture phase and component-order pure phases as "vapor" or
        "liquid". Only absent components may omit a phase with None. The pure
        branches must be stable among the siblings found by ALG-DENSITY.
        Results follow quantities in SI molar units. Inspect mixture and pure
        for the actual states, branch evidence and causes of missing references.
        """
        return _core.mixing_properties(self._model, T, P, self._composition(x), _branch(phase),
                                       [_branch(side) for side in pure_phases], quantities)

    def reference(
        self,
        T: float,
        P: float,
        *,
        solvent_fractions: Sequence[float],
        ions: tuple[str, str] | None = None,
        stoichiometry: tuple[int, int] | None = None,
    ) -> Reference:
        """Solve a solvent or electrolyte infinite-dilution reference at fixed T and P.

        Parameters
        ----------
        T : float
            Reference temperature in K.
        P : float
            Reference pressure in Pa.
        solvent_fractions : sequence of float
            Dimensionless solvent-only mole fractions in component order.
        ions : tuple of str, optional
            Two ion identifiers in the order used for returned ionic quantities.
        stoichiometry : tuple of int, optional
            Positive formula stoichiometric counts in ion order; required exactly
            when ``ions`` is supplied.

        Returns
        -------
        reference : Reference
            Immutable physical inputs and native reference fugacity coefficients.

        Raises
        ------
        ParameterError
            Only one of ions/stoichiometry is given, identifiers are unknown,
            ionic reference/composition inputs are invalid, or native model
            input admission, such as temperature or pressure, fails.
        EosError
            An ionic reference state or dilution limit cannot be evaluated.

        Notes
        -----
        Either path supports neutral Henry probes in the solvent blend or an
        explicit electroneutral background. A declared ionic formula also
        enables a Sechenov secant from that blend to a specified molality.
        An inadmissible solvent composition or numerical density failure returns
        a Reference with pure_solvent_log_fugacity set to None; its
        solvent_activity result retains the native status and cause.
        The ionic path evaluates the analytic infinite-dilution limit at the
        solvent state (ALG-REFERENCE). Input sequences are copied.
        """
        if (ions is None) != (stoichiometry is None):
            raise ParameterError("reference requires both ions and stoichiometry or neither")
        fractions = tuple(solvent_fractions)
        indices = formula = None
        if ions is None:
            native = _core.solvent_reference(self._model, T, P, fractions)
        else:
            if len(ions) < 2 or ions[0] not in self.component_ids or ions[1] not in self.component_ids:
                raise ParameterError(f"unknown ion component in {ions}")
            indices = (self.component_ids.index(ions[0]), self.component_ids.index(ions[1]))
            assert stoichiometry is not None
            formula = cast(tuple[int, int], tuple(stoichiometry))
            native = _core.infinite_dilution_reference(self._model, T, P, fractions, indices, formula)
        return Reference(self._model, self.component_ids, T, P, fractions, indices, formula, native)


    def density_actions(
        self,
        T: float,
        rho: float,
        *,
        x: Sequence[float] | None = None,
        observables: Sequence[PropertyObservable],
        directions: Sequence[DensityActionDirection],
    ) -> PropertyActionBatch:
        """Evaluate exact first through third directional property actions.

        Parameters
        ----------
        T : float
            Temperature in K.
        rho : float
            Molar density in mol/m³.
        x : sequence of float, optional
            Dimensionless mole fractions in component order; required for a mixture.
        observables : sequence of PropertyObservable
            Requested native properties in output order.
        directions : sequence of DensityActionDirection
            Zero to three physical directions (none returns values only): temperature in K, rho in mol/m³,
            composition dimensionless and parameters in native family units.
            Each composition increment must have one entry per component; a
            mixture refuses an empty increment and one component reads it as zero.

        Returns
        -------
        batch : PropertyActionBatch
            Values and directional contractions in each observable's unit:
            molar energy in J/mol and entropy/heat capacity in J/(mol K).
            LogFugacityCoefficient uses EOS pressure. Unavailable entries
            retain their native causes.

        Raises
        ------
        ParameterError
            Inputs, branch, composition or direction dimensions are inadmissible.
        EosError
            The native state evaluation fails.

        Notes
        -----
        Composition directions must preserve normalization and charge balance.
        Directions are physical increments, not dimensionless coordinate labels;
        contracted derivatives retain the observable unit. Higher mixed actions
        use the supplied directions together, rather than separate first actions
        (ALG-ACTIONS).
        """
        return self._model.density_actions(
            T, rho, self._composition(x), observables, self._directions(directions, "molar_density", DensityActionDirection)
        )

    def _directions[D: (DensityActionDirection, PressureActionDirection)](
        self, directions: Sequence[D], coordinate: str, constructor: type[D],
    ) -> Sequence[D]:
        if len(self.component_ids) != 1:
            return directions
        return [
            constructor(d.temperature, getattr(d, coordinate), d.composition or (0.0,), d.parameter) for d in directions
        ]

    def _pressure_action[R](
        self, function: Callable[..., R],
        T: float, P: float, x: Sequence[float] | None, phase: str, observables: Sequence[PropertyObservable],
        directions: Sequence[PressureActionDirection], anchor: State | None, **options: int,
    ) -> R:
        return function(T, P, self._composition(x), _branch(phase), observables,
                        self._directions(directions, "pressure", PressureActionDirection), _anchor_density(anchor), **options)


    def pressure_actions(
        self,
        T: float,
        P: float,
        *,
        x: Sequence[float] | None = None,
        phase: str,
        observables: Sequence[PropertyObservable],
        directions: Sequence[PressureActionDirection],
        anchor: State | None = None,
    ) -> PropertyActionBatch:
        """Evaluate exact first through third directional property actions.

        Parameters
        ----------
        T : float
            Temperature in K.
        P : float
            Pressure in Pa.
        x : sequence of float, optional
            Dimensionless mole fractions in component order; required for a mixture.
        observables : sequence of PropertyObservable
            Requested native properties in output order.
        directions : sequence of PressureActionDirection
            Zero to three physical directions (none returns values only): temperature in K, P in Pa,
            composition dimensionless and parameters in native family units.
            Each composition increment must have one entry per component; a
            mixture refuses an empty increment and one component reads it as zero.
        phase : {'liquid', 'vapor'}
            Branch retained by the pressure-closed derivative calculation.
        anchor : State, optional
            Density anchor in mol/m³ for that branch.

        Returns
        -------
        batch : PropertyActionBatch
            Values and directional contractions in each observable's unit:
            molar energy in J/mol, entropy/heat capacity in J/(mol K), and
            dimensionless natural ln(phi), with one fugacity result per component
            in component order. Unavailable entries retain their native causes.

        Raises
        ------
        ParameterError
            Inputs, branch, composition or direction dimensions are inadmissible.
        EosError
            The native state evaluation fails.

        Notes
        -----
        Composition directions must preserve normalization and charge balance.
        Directions are physical increments, not dimensionless coordinate labels;
        contracted derivatives retain the observable unit. Higher mixed actions
        use the supplied directions together, rather than separate first actions
        (ALG-ACTIONS).
        """
        return self._pressure_action(self._model.pressure_actions, T, P, x, phase, observables, directions, anchor)


    def pressure_first_actions(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str,
        observables: Sequence[PropertyObservable], directions: Sequence[PressureActionDirection],
        anchor: State | None = None, workers: int | None = None,
    ) -> list[PropertyActionBatch]:
        """Evaluate independent first actions at one pressure-closed state.

        Inputs and units follow ``pressure_actions``. Supply one or more directions.
        Each direction returns one batch in input order, with the same values,
        actions and availability as a singleton ``pressure_actions`` request.
        Use zero for hardware concurrency or omit the worker count for one worker.
        """
        workers = 1 if workers is None else workers
        if workers < 0:
            raise ParameterError("workers must be nonnegative")
        return self._pressure_action(
            self._model.pressure_first_actions, T, P, x, phase, observables, directions, anchor, workers=workers,
        )

    def density_derivatives(
        self, T: float, rho: float, *, x: Sequence[float] | None = None, observables: Sequence[PropertyObservable],
        axes: Sequence[DensityActionDirection], hessian: bool | None = None,
    ) -> DenseDensityActions:
        """Extract the Jacobian and optional Hessian in ordered density-chart directions.

        Read jacobian[row][axis] and hessian[row][axis][axis] as tagged action results.
        Rows and SI units follow density_actions. Composition axes preserve normalization and charge.
        """
        return self._model.density_derivatives(T, rho, self._composition(x), observables,
                                              self._directions(axes, "molar_density", DensityActionDirection), bool(hessian))

    def pressure_derivatives(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str, observables: Sequence[PropertyObservable],
        axes: Sequence[PressureActionDirection], hessian: bool | None = None, anchor: State | None = None,
    ) -> DensePressureActions:
        """Extract ordered Jacobian and optional Hessian entries on one pressure branch.

        The tagged entries follow density_derivatives with pressure_actions directions and units.
        """
        return self._model.pressure_derivatives(T, P, self._composition(x), _branch(phase), observables,
            self._directions(axes, "pressure", PressureActionDirection), bool(hessian), _anchor_density(anchor))

    def thermodynamic_factor(
        self, temperature: float, pressure: float, *, x: Sequence[float] | Mapping[str, float], phase: str,
        amount_mol: float, dependent: str | Sequence[str],
        neutral_combinations: Sequence[Mapping[str, float]] | None = None,
    ) -> ThermodynamicFactor:
        """Return Γ for one dependent species or neutral chart actions for two distinct charges.

        Each neutral combination is a species mapping. Its row contracts unweighted
        log activities in the given order. Ionic Γ alone is a formal EOS derivative.
        """
        ids = self.component_ids
        names = (dependent,) if isinstance(dependent, str) else tuple(dependent)
        result = self._model.thermodynamic_factor(temperature, pressure, self._composition(x), _branch(phase),
            amount_mol, [_index(ids, name) for name in names], [_vector(row, ids) for row in neutral_combinations or ()])
        return ThermodynamicFactor(ids, tuple(ids[i] for i in result.axes), names, result.basis, result.chart,
            result.gamma, result.eos_gauge_rows, result.neutral_actions, result.row_status, result.neutral_status,
            result.domain_violations)

    def log_fugacity_amount_jacobian(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str, amount_mol: float,
        anchor: State | None = None,
    ) -> DensePressureActions:
        """Return fixed-T,P derivatives of log phi by phase amounts in 1/mol, in component order.

        The EOS single-ion gauge applies when formal_ionic is true. Physical contractions
        require charge-neutral directions on both sides of the matrix.
        """
        return self._model.log_fugacity_amount_jacobian(T, P, self._composition(x), _branch(phase),
                                                        amount_mol, _anchor_density(anchor))

    def pressure_action_difference(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str,
        observables: Sequence[PropertyObservable], direction: PressureActionDirection,
        step: float, tau: float, kappa: float,
    ) -> list[_core.DifferenceCheck]:
        """Compare first-order ``pressure_actions`` with native central differences.

        Parameters
        ----------
        T, P, x, phase, observables
            As for ``pressure_actions``.
        direction : PressureActionDirection
            One direction: temperature in K, pressure in Pa and a composition
            increment whose entries sum to zero. A composition increment that
            does not sum to zero, or a nonzero parameter entry, is reported as
            ``unsupported_direction`` without evaluation.
        step : float
            Positive scalar multiplying ``direction``.
        tau, kappa : float
            Positive relative and roundoff-multiple allowances.

        Returns
        -------
        checks : list of DifferenceCheck
            One record per result: exact action A, D = (f(+h) - f(-h))/(2h),
            roundoff r, ``ratio = |D - A| / (tau |A| + kappa r)`` and ``status``
            ``passed``, ``failed``, ``nonfinite``, ``unsupported_direction``,
            ``neighbor_unavailable`` or ``branch_changed``.

        Notes
        -----
        Verification only (ALG-ACTIONS): neighbors are evaluated natively on the
        central root through its density anchor.
        """
        return self._model.pressure_action_difference(
            T, P, self._composition(x), _branch(phase), observables, direction, step, tau, kappa)

    def density_diagnostics(
        self, T: float, P: float, *, x: Sequence[float] | None = None, nodes: Sequence[float] | None = None,
        density_tolerance: float | None = None, log_tolerance: float | None = None,
        max_evaluations: int | None = None, max_seconds: float | None = None, adaptive: bool | None = None,
        finite_upper: float | None = None, evaluation_order: DerivativeOrder | None = None,
        finite_anchor: float | None = None,
    ) -> DensityDiagnostics:
        """Inspect pressure roots and mechanical turning points on a declared grid.

        Parameters
        ----------
        T : float
            Temperature in K.
        P : float
            Target pressure in Pa.
        x : sequence of float, optional
            Dimensionless mole fractions in component order; required for a mixture.
        nodes : sequence of float, optional
            At least two increasing positive densities in mol/m³, below the
            geometric density cap. The default geometric grid uses the
            ``DENSITY_DIAGNOSTIC_NODES`` node count and ``DENSITY_DIAGNOSTIC_LOWER``
            lower density in mol/m³. Its upper density is the geometric cap times
            ``DENSITY_UPPER_FRACTION``. These entries are available from ``epcsaft.tolerances()``.
        density_tolerance : float, optional
            Positive absolute density-bracket width in mol/m³. Default: the
            ``DENSITY_DIAGNOSTIC_ABSOLUTE_WIDTH`` entry of ``epcsaft.tolerances()``.
        log_tolerance : float, optional
            Positive dimensionless bracket width in natural log density ratio. Default: the
            ``DENSITY_DIAGNOSTIC_LOG_WIDTH`` entry of ``epcsaft.tolerances()``.
        max_evaluations : int, optional
            Positive maximum number of native pressure evaluations. Default: the
            ``DENSITY_DIAGNOSTIC_MAX_EVALUATIONS`` entry of ``epcsaft.tolerances()``.
        max_seconds : float, optional
            Positive wall-time budget in s. Default: the
            ``DENSITY_DIAGNOSTIC_MAX_SECONDS`` entry of ``epcsaft.tolerances()``.
        adaptive : bool, default True
            Enable native adaptive grid investigation.
        finite_upper : float, default 0.0
            Finite-domain upper density in mol/m³ when an anchor is supplied;
            otherwise unused.
        evaluation_order : DerivativeOrder, default PressureSlope
            Gradient, PressureSlope or Hessian for finite-domain evaluation.
        finite_anchor : float, optional
            Positive finite-domain anchor density in mol/m³, below the geometric cap
            and ``finite_upper``.

        Returns
        -------
        diagnostics : DensityDiagnostics
            Sampled pressure in Pa, densities and brackets in mol/m³, mechanical
            signs, work counts and native stop causes. Root residuals use Pa;
            spinodal residuals are pressure slopes divided by RT, dimensionless.

        Raises
        ------
        ParameterError
            The grid, budgets, composition, domain or derivative order is invalid.
        EosError
            Thermodynamic evaluation cannot be prepared.

        Notes
        -----
        Bracket refinement requires both absolute and natural-log width criteria.
        Partial results retain budget/domain causes; a finite scan is not a proof
        that no additional root exists (ALG-DENSITY).
        """
        fields = dict(
            nodes=nodes, density_tolerance=density_tolerance, log_tolerance=log_tolerance,
            max_evaluations=max_evaluations, max_seconds=max_seconds, adaptive=adaptive, finite_anchor=finite_anchor,
            finite_upper=finite_upper, evaluation_order=evaluation_order,
        )
        request = _set_fields(_core.DensityDiagnosticRequest(), **{name: value for name, value in fields.items() if value is not None})
        return self._model.density_diagnostics(T, P, self._composition(x), request)


    def molar_density_upper_bound(self, T: float, *, x: Sequence[float] | None = None) -> float:
        """Return the geometric packing limit for the declared composition.

        Parameters
        ----------
        T : float
            Temperature in K.
        x : sequence of float, optional
            Dimensionless mole fractions in component order; required for a mixture.

        Returns
        -------
        rho_cap : float
            Upper geometric density in mol/m³; not a stable-liquid density.

        Raises
        ------
        ParameterError
            Composition or temperature is inadmissible.
        """
        return self._model.molar_density_upper_bound(T, self._composition(x))

    def _composition(self, x: Sequence[float] | Mapping[str, float] | None) -> Sequence[float]:
        if x is not None:  # names absent from a mapping are zero, as in feeds
            return _vector(x, self.component_ids) if isinstance(x, Mapping) else x
        if len(self.component_ids) != 1:
            raise ParameterError("a mixture requires its composition x")
        return (1.0,)

    @property
    def active_parameter_values(self) -> list[float]:
        """Active parameter values in active order, each in its family's native unit."""
        return self._model.active_parameter_values

    def counters(self) -> _core.SweepCounters:
        """Read native work counts accumulated by this model.

        Returns
        -------
        counters : SweepCounters
            Dimensionless counts of native evaluations and solver work since reset.
        """
        return self._model.counters()

    def reset_counters(self) -> None:
        """Reset this model's accumulated native work counts to zero.

        Returns
        -------
        None
            Subsequent ``counters`` reports work accumulated after this call.
        """
        self._model.reset_counters()


class Pure(Mixture):
    """Evaluate one component at mole fraction one, including saturation declarations.

    Notes
    -----
    Exactly one component is required. Component names, sites and parameters
    are the inherited ``Mixture`` attributes. State, reference and work-count
    methods follow ``Mixture``; no explicit composition is needed for a state.
    Saturation returns a declaration for the native equilibrium driver.
    """

    __slots__ = ()

    def __init__(
        self,
        parameters: Parameters,
        *,
        thermochemistry: ThermochemistryRecord | None = None,
        active_parameters: Sequence[ActiveParameter] | None = None,
        solver_options: Mapping[str, float] | None = None,
    ) -> None:
        """Construct the one-component native Helmholtz model; inputs as for ``Mixture``."""
        if len(parameters.component_ids) != 1:
            raise ParameterError("Pure requires exactly one component")
        super().__init__(parameters, thermochemistry=thermochemistry, active_parameters=active_parameters, solver_options=solver_options)

    def density_pathology_report(
        self, temperature_nodes: Sequence[float], P: float, *,
        density_request: DensityDiagnosticRequest | None = None,
        critical_limits: _core.EquilibriumWorkLimits | None = None,
    ) -> DensityPathologyReport:
        """Inspect isotherm loops and critical candidates for this parameter set.

        Temperatures are strictly increasing in K. P is the positive pressure in
        Pa used to report raw crossings at each temperature. The spinodals depend
        only on temperature. Density work limits apply to each cut and critical
        limits apply across the native critical attempts. The report retains
        partial scans and refused candidates.
        """
        return _core.density_pathology_report(self._model, temperature_nodes, P,
            density_request if density_request is not None else DensityDiagnosticRequest(),
            critical_limits if critical_limits is not None else _core.EquilibriumWorkLimits())

    def saturation(self, T: float) -> Problem:
        """Declare isothermal liquid-vapor saturation without solving it.

        Parameters
        ----------
        T : float
            Fixed temperature in K.

        Returns
        -------
        problem : Problem
            One mol of this component, liquid ``L`` and incipient vapor ``V``
            pinned at zero mol, with pressure free in Pa.

        Notes
        -----
        Call ``solve_equilibrium`` to solve the returned problem. This declaration
        alone establishes neither existence nor stability of a saturation state.
        """
        from .equilibrium import Amounts, Phase, bubble_point

        return bubble_point(liquid=Phase("L", kind="liquid"), T=T, feed=Amounts({self.component_ids[0]: 1.0}))


    def build_superancillary(
        self, T_min: float, T_max: float | None = None, tolerance: float | None = None,
    ) -> Superancillary:
        """Build a caller-owned saturation interpolant from native equilibrium solves.

        Temperatures are in K. The relative error budget defaults to 1e-12
        and includes estimated reference uncertainty. With no upper temperature
        the build targets 0.999 times the model's solved critical temperature.
        The result reports its certified domain, sampled discrepancies, and
        stop reason. Its domain is absent if no interval passed. Queries
        beyond the certified domain return None, with a cause available from
        at_temperature and temperature_at_pressure.
        """
        return _core.build_superancillary(self._model, T_min, T_max, tolerance)
