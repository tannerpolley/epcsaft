"""Map state, reference and action requests to the constructed native model."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Self, cast

from . import _core
from ._core import (
    DenseDensityActions, DensePressureActions, DensityBranch, DensityDiagnostics, DerivativeOrder,
    LogFugacityTerms, ParameterError, PropertyActionBatch,
    PropertyObservable, ReferenceState, State, StateBatch, VirialCoefficientActions, VirialCoefficients,
)
from ._declarations import set_fields as _set_fields, supplied as _supplied
from ._units import parameter_unit, si, values as _values
from .equilibrium.problem import _index, _vector
from .parameters import Parameters
from .reference import Reference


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


def _anchor_density(anchor: State | ReferenceState | None) -> float | None:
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


class _StateInputs:
    __slots__ = ()

    parameters: Parameters
    component_ids: tuple[str, ...]
    _model: _core.HelmholtzModel

    def outside_domains(self, x: Sequence[float], *, T: float | None = None,
                        P: float | None = None) -> list[_core.OutsideDomain]:
        """Report exceeded bounds at mole fractions x, temperature T in K and pressure P in Pa."""
        return _core.outside_domains(self.parameters._native, self.parameters._bounds, _values(x, "", "x"),
                                     si(T, "K", "T"), si(P, "Pa", "P"))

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
        T = _values(T, "K", "T")
        value = _values(value, "mol/m**3", "rho") if P is None else _values(value, "Pa", "P")
        if x is not None and not isinstance(x, Mapping):
            x = _values(x, "", "x")
        values = cast(Sequence[float], value) if hasattr(value, "__iter__") else (cast(float, value),)
        if x is None or isinstance(x, Mapping):
            composition: Sequence[Sequence[float]] = (self._composition(x),)
        elif len(x) > 0 and hasattr(x[0], "__iter__"):
            composition = cast(Sequence[Sequence[float]], x)
        else:
            composition = (cast(Sequence[float], x),)
        batch = self._model.states(T, values, composition, P is not None, branch, bool(derived_properties),
                                   workers, bool(partial_heat_capacities))
        # Failed rows have no vectors from which to recover the native column widths.
        parameters = self.parameters._native
        components = parameters.component_count
        vars(batch)["_axis_widths"] = (components, parameters.site_count, components * len(self._model.active_parameter_values))
        return batch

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
        return self._model.virial_coefficients(si(T, "K", "T"), self._composition(x), bool(fourth), bool(parameter_columns))

    def log_fugacity_terms(self, T: float, rho: float, x: Mapping[str, float] | Sequence[float] | None = None) -> LogFugacityTerms:
        """Return each residual Helmholtz term's share of ln phi_i at T (K), rho (mol/m³) and x.

        Every field holds ``d(n a_k)/dn_i`` per component, dimensionless; ln phi_i is their sum
        minus ``log_compressibility_factor`` (ln Z, reported once). Charged components
        on an ion-free support are None, as in ``State.log_fugacity_coefficient``.
        """
        return self._model.log_fugacity_terms(si(T, "K", "T"), si(rho, "mol/m**3", "rho"), self._composition(x))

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
        dt = si(temperature_direction, "K", "temperature_direction", increment=True)
        return self._model.virial_coefficient_actions(si(T, "K", "T"), self._composition(x), 0.0 if dt is None else dt, direction)

    def state(
        self,
        T: float,
        *,
        rho: float | None = None,
        P: float | None = None,
        x: Sequence[float] | Mapping[str, float] | None = None,
        phase: str | None = None,
        anchor: State | ReferenceState | None = None,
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
        T = si(T, "K", "T")
        composition, derived = self._composition(x), bool(derived_properties)
        capacities = bool(partial_heat_capacities)
        if P is None:
            return self._model.state(T, si(value, "mol/m**3", "rho"), composition, derived, capacities)
        return self._model.state_at_pressure(T, si(value, "Pa", "P"), composition, branch, _anchor_density(anchor), derived, capacities)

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
        return _core.mixing_properties(self._model, si(T, "K", "T"), si(P, "Pa", "P"), self._composition(x), _branch(phase),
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
        T, P = si(T, "K", "T"), si(P, "Pa", "P")
        fractions = tuple(_values(solvent_fractions, "", "solvent_fractions"))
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
        directions: Sequence[_core.DensityActionDirection],
        phase: str | None = None,
        ion_diffusivities: tuple[str, Sequence[float | None]] | None = None,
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
        phase : str, optional
            Declare "liquid" for the independent-ion estimate at supplied density.
        ion_diffusivities : tuple, optional
            Source ID and self/tracer values in m²/s in model order (None for neutrals).
            Supply only data for this state and model. Independent-ion conductivity
            is in S/m. Its actions hold these point diffusivities fixed.

        Returns
        -------
        batch : PropertyActionBatch
            Values and directional contractions in each observable's unit:
            molar energy in J/mol and entropy/heat capacity in J/(mol K).
            Transport rows carry Pa s, W/(m K) or m²/s and identify their
            form. Self-diffusion expands in model order.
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
            si(T, "K", "T"), si(rho, "mol/m**3", "rho"), self._composition(x), observables,
            self._directions(directions, "molar_density", _core.DensityActionDirection),
            branch=_branch(phase), ion_diffusivities=ion_diffusivities,
        )

    def _directions[D: (_core.DensityActionDirection, _core.PressureActionDirection)](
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
        directions: Sequence[_core.PressureActionDirection], anchor: State | ReferenceState | None, **options: object,
    ) -> R:
        return function(si(T, "K", "T"), si(P, "Pa", "P"), self._composition(x), _branch(phase), observables,
                        self._directions(directions, "pressure", _core.PressureActionDirection), _anchor_density(anchor), **options)


    def pressure_actions(
        self,
        T: float,
        P: float,
        *,
        x: Sequence[float] | None = None,
        phase: str,
        observables: Sequence[PropertyObservable],
        directions: Sequence[_core.PressureActionDirection],
        anchor: State | ReferenceState | None = None,
        ion_diffusivities: tuple[str, Sequence[float | None]] | None = None,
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
        ion_diffusivities : tuple, optional
            Source ID and self/tracer values in m²/s in model order (None for neutrals).
            Supply only data for this state and model. Independent-ion conductivity
            is in S/m. Its actions hold these point diffusivities fixed.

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
        return self._pressure_action(self._model.pressure_actions, T, P, x, phase, observables, directions, anchor,
                                     ion_diffusivities=ion_diffusivities)


    def pressure_first_actions(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str,
        observables: Sequence[PropertyObservable], directions: Sequence[_core.PressureActionDirection],
        anchor: State | ReferenceState | None = None, workers: int | None = None,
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
        axes: Sequence[_core.DensityActionDirection], hessian: bool | None = None,
    ) -> DenseDensityActions:
        """Extract the Jacobian and optional Hessian in ordered density-chart directions.

        Read jacobian[row][axis] and hessian[row][axis][axis] as tagged action results.
        Rows and SI units follow density_actions. Composition axes preserve normalization and charge.
        """
        return self._model.density_derivatives(
            si(T, "K", "T"), si(rho, "mol/m**3", "rho"), self._composition(x), observables,
            self._directions(axes, "molar_density", _core.DensityActionDirection), bool(hessian),
        )

    def pressure_derivatives(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str, observables: Sequence[PropertyObservable],
        axes: Sequence[_core.PressureActionDirection], hessian: bool | None = None, anchor: State | ReferenceState | None = None,
    ) -> DensePressureActions:
        """Extract ordered Jacobian and optional Hessian entries on one pressure branch.

        The tagged entries follow density_derivatives with pressure_actions directions and units.
        """
        return self._model.pressure_derivatives(
            si(T, "K", "T"), si(P, "Pa", "P"), self._composition(x), _branch(phase), observables,
            self._directions(axes, "pressure", _core.PressureActionDirection), bool(hessian), _anchor_density(anchor),
        )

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
        result = self._model.thermodynamic_factor(
            si(temperature, "K", "temperature"), si(pressure, "Pa", "pressure"), self._composition(x), _branch(phase),
            si(amount_mol, "mol", "amount_mol"), [_index(ids, name) for name in names],
            [_vector(row, ids) for row in neutral_combinations or ()],
        )
        return ThermodynamicFactor(ids, tuple(ids[i] for i in result.axes), names, result.basis, result.chart,
            result.gamma, result.eos_gauge_rows, result.neutral_actions, result.row_status, result.neutral_status,
            result.domain_violations)

    def log_fugacity_amount_jacobian(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str, amount_mol: float,
        anchor: State | ReferenceState | None = None,
    ) -> DensePressureActions:
        """Return fixed-T,P derivatives of log phi by phase amounts in 1/mol, in component order.

        The EOS single-ion gauge applies when formal_ionic is true. Physical contractions
        require charge-neutral directions on both sides of the matrix.
        """
        return self._model.log_fugacity_amount_jacobian(
            si(T, "K", "T"), si(P, "Pa", "P"), self._composition(x), _branch(phase),
            si(amount_mol, "mol", "amount_mol"), _anchor_density(anchor),
        )

    def pressure_action_difference(
        self, T: float, P: float, *, x: Sequence[float] | None = None, phase: str,
        observables: Sequence[PropertyObservable], direction: _core.PressureActionDirection,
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
            si(T, "K", "T"), si(P, "Pa", "P"), self._composition(x), _branch(phase), observables, direction, step, tau, kappa)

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
        fields = _supplied(
            nodes=_values(nodes, "mol/m**3", "nodes"), density_tolerance=si(density_tolerance, "mol/m**3", "density_tolerance"),
            log_tolerance=si(log_tolerance, "", "log_tolerance"),
            max_evaluations=max_evaluations, max_seconds=si(max_seconds, "s", "max_seconds"), adaptive=adaptive,
            finite_anchor=si(finite_anchor, "mol/m**3", "finite_anchor"),
            finite_upper=si(finite_upper, "mol/m**3", "finite_upper"), evaluation_order=evaluation_order,
        )
        request = _set_fields(_core.DensityDiagnosticRequest(), **fields)
        return self._model.density_diagnostics(si(T, "K", "T"), si(P, "Pa", "P"), self._composition(x), request)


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
        return self._model.molar_density_upper_bound(si(T, "K", "T"), self._composition(x))

    def _composition(self, x: Sequence[float] | Mapping[str, float] | None) -> Sequence[float]:
        if x is not None:  # names absent from a mapping are zero, as in feeds
            return _vector(x, self.component_ids) if isinstance(x, Mapping) else cast(Sequence[float], _values(x, "", "x"))
        if len(self.component_ids) != 1:
            raise ParameterError("a mixture requires its composition x")
        return (1.0,)


class ParameterActionDirection(_core.ParameterActionDirection):
    """Physical increment in the parameter family's native unit."""

    def __new__(cls, family: _core.ParameterFamily, indices: Sequence[int], value: float, *,
                 parameters: Parameters | None = None) -> Self:
        if hasattr(value, "m_as"):
            value = si(value, parameter_unit(family, parameters, indices), "parameter", increment=True)
        return super().__new__(cls, family, indices, value)


class DensityActionDirection(_core.DensityActionDirection):
    """Density-chart increments in K, mol/m³ and dimensionless composition."""

    def __new__(cls, temperature: float | None = None, molar_density: float | None = None,
                 composition: Sequence[float] | None = None,
                 parameter: Sequence[_core.ParameterActionDirection] | None = None) -> Self:
        return super().__new__(cls, **_supplied(
            temperature=si(temperature, "K", "temperature", increment=True),
            molar_density=si(molar_density, "mol/m**3", "molar_density"),
            composition=_values(composition, "", "composition"), parameter=parameter,
        ))


class PressureActionDirection(_core.PressureActionDirection):
    """Pressure-chart increments in K, Pa and dimensionless composition."""

    def __new__(cls, temperature: float | None = None, pressure: float | None = None,
                 composition: Sequence[float] | None = None,
                 parameter: Sequence[_core.ParameterActionDirection] | None = None) -> Self:
        return super().__new__(cls, **_supplied(
            temperature=si(temperature, "K", "temperature", increment=True),
            pressure=si(pressure, "Pa", "pressure"),
            composition=_values(composition, "", "composition"), parameter=parameter,
        ))
