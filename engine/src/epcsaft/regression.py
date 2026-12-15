"""Declare parameter estimation and read native predictions and exact derivatives.

Names map to native component/site indices. All property evaluations,
equilibrium solves, coordinate transforms, hydration constraints and fitting
iterations run in the native owners (ALG-FIT). Temperatures use K, pressures
Pa and feed amounts mol. Observation units are stated by each constructor.
Difference residuals are ``(prediction-observed)/scale``; log-ratio residuals
are natural ``ln(prediction/observed)`` and accept no supplied scale.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any, Literal, overload

from . import _core, equilibrium as _equilibrium
from ._declarations import enum_members as _enum_members, set_fields as _set_fields
from ._log import logged
from ._units import parameter_unit, si, values
from ._core import (
    MinimaxRequest, MinimaxResult, MinimaxRow, ObservationEvaluation, HydrationHold, HoldResult, EvaluatedCoordinates, CheckMetric, CheckGroup, CheckResult,
    DenseAffineBlock, ConditionalInformation, ProjectedInformation, project_information,
    CoordinateTarget, Coordinate, CoordinateSet, FitControls, FitCovariance, FitLoss, FitResult, GaussianPrior, LossKind,
    Observation, PredictionUncertainty, ObservationKind,
    ObservationStatus, Prediction, PredictionGradient, RefusedOperation, ResidualForm, TrialFailure, reaction_log10_reciprocal,
    MeasuredInputKind, MeasuredInput, MeasurementGroup, MeasurementUncertainty, InputReconciliation,
    DifferentialEvolution, GlobalFitControls, GlobalFitResult, GlobalMinimum, GlobalPolish, GlobalSample, GlobalSampler,
    ParetoPoint, ParetoResult, EpsilonConstraint, AugmentedChebyshev,
    ProfileResult, ProfilePoint, ProfileInterval, ProfileLimit,
    LogTargetEvaluator, LogTargetResult, TargetColumnRole, DesignCandidate, DesignResult, DesignScore, DesignStatus, DesignStep,
    BootstrapRecord, BootstrapResult, RefitRange, RefitStart, RefitStatistics, bootstrap_multiplicities, summarize_bootstrap,
)
from .eos import Mixture, Pure, ThermochemistryRecord, _branch
from .equilibrium import StabilityOptions, Amounts, Discover, Free, Phase, Pinned, Problem
from .parameters import ParameterError, Parameters

ReactionLogPolynomial = _equilibrium.ReactionLogPolynomial

_FAMILIES = _enum_members(
    _core.ParameterFamily,
    "born_c_dielectric ionic_region_relative_permittivity segment_count packing_diameter debye_huckel_diameter "
    "born_diameter msa_diameter ion_suppression_coefficient segment_diameter dispersion_energy_over_k k_ij l_ij k_ij_qq k_ij_mu_q "
    "association_energy_over_k association_volume contact_distance k_ij_reciprocal_temperature_slope dielectric_volume "
    "dielectric_temperature temperature_law_coefficient cation_pair_mixing cation_triple_mixing pathway_weight "
    "dipole_moment quadrupole_moment sigma_term_amplitude permittivity_term_coefficient",
    aliases={"segment_diameter": "SigmaConstant", "k_ij": "Kij", "l_ij": "Lij", "k_ij_qq": "KijQQ", "k_ij_mu_q": "KijMuQ",
             "k_ij_reciprocal_temperature_slope": "KijReciprocalTemperatureSlope"},
)
_PAIRS = {"k_ij", "l_ij", "k_ij_qq", "k_ij_mu_q", "k_ij_reciprocal_temperature_slope"}
_SITE_PAIRS = {"association_energy_over_k", "association_volume", "contact_distance"}
_FORMS = {"difference": ResidualForm.Difference, "log_ratio": ResidualForm.LogRatio}
_MEASURED_UNITS = {"temperature": "K", "pressure": "Pa", "mole_fraction": "mol/mol", "molality": "mol/kg"}
_MEASURED_KINDS = _enum_members(MeasuredInputKind, " ".join(_MEASURED_UNITS))
_ELECTROLYTE_KINDS = _enum_members(
    ObservationKind,
    "mean_ionic_activity_coefficient osmotic_coefficient solvation_gibbs_energy transfer_gibbs_energy bulk_relative_permittivity",
)
_KINDS = {
    "equilibrium_isobaric_heat_capacity": ObservationKind.EquilibriumIsobaricHeatCapacity,
    "phase_density": ObservationKind.PhaseDensity,
    "bulk_relative_permittivity": ObservationKind.PhaseBulkRelativePermittivity,
    "association_site_fraction": ObservationKind.AssociationSiteFraction,
    "pressure": ObservationKind.EquilibriumPressure,
    "temperature": ObservationKind.EquilibriumTemperature,
    "mole_fraction": ObservationKind.PhaseMoleFraction,
    "phase_fraction": ObservationKind.PhaseFraction,
    "partial_pressure": ObservationKind.PartialPressure,
    "amount_ratio": ObservationKind.PhaseAmountRatio,
    "solvent_activity": ObservationKind.PhaseSolventActivity,
    "solute_activity": ObservationKind.PhaseSoluteActivity,
    "concentration": ObservationKind.PhaseConcentration,
    "critical_temperature": ObservationKind.EquilibriumTemperature,
    "critical_pressure": ObservationKind.EquilibriumPressure,
    "critical_density": ObservationKind.PhaseDensity,
    "enthalpy_of_vaporization": ObservationKind.EnthalpyOfVaporization,
    "solid_amount": ObservationKind.SolidAmount,
    "solid_saturation_index": ObservationKind.SolidSaturationIndex,
}
__all__ = ("stability", "MinimaxRequest", "MinimaxResult", "MinimaxRow", "ObservationEvaluation", "CoordinateTarget", "Coordinate", "CoordinateSet", "FitControls", "FitCovariance", "FitLoss", "FitResult", "GaussianPrior", "LossKind", "PredictionUncertainty", "Observation", "ObservationKind",
           "ObservationStatus", "Prediction", "PredictionGradient", "RefusedOperation", "ResidualForm", "TrialFailure", "addition_enthalpy", "saturation_capped_addition_enthalpy",
           "DenseAffineBlock", "chebyshev_reciprocal_map", "ConditionalInformation", "ProjectedInformation",
           "project_information", "conditional_information",
           "active_parameter", "coordinate", "density", "isobaric_heat_capacity", "isochoric_heat_capacity",
           "speed_of_sound", "isothermal_compressibility", "thermal_expansivity", "joule_thomson", "second_virial", "third_virial",
           "excess_enthalpy", "excess_volume", "infinite_dilution_activity_coefficient", "henry_constant",
           "differentiate", "fit", "fitted_parameters", "observation",
           "predict", "log_linear", "cell_potential", "ReactionLogPolynomial", "countercurrent_concentration", "reaction_coordinate", "reaction_log_shift", "reaction_enthalpy_shift", "reaction_log10_reciprocal", "HydrationHold", "HoldResult", "EvaluatedCoordinates", "CheckMetric",
           "CheckGroup", "CheckResult", "electrolyte", "mixture_osmotic_coefficient", "hydration_hold", "evaluate_coordinates", "evaluate_checks",
           "MeasuredInputKind", "MeasuredInput", "MeasurementGroup", "MeasurementUncertainty", "InputReconciliation",
           "measured_input", "measurement_group", "measurement_uncertainty", "saturation_pressure_observation", "BootstrapRecord", "BootstrapResult",
           "RefitRange", "RefitStart", "RefitStatistics", "bootstrap_multiplicities", "summarize_bootstrap",
           "global_fit", "DifferentialEvolution", "GlobalFitControls", "GlobalFitResult", "GlobalMinimum",
           "GlobalPolish", "GlobalSample", "GlobalSampler",
           "pareto", "ParetoPoint", "ParetoResult", "EpsilonConstraint", "AugmentedChebyshev",
           "profile_likelihood", "ProfileResult", "ProfilePoint", "ProfileInterval", "ProfileLimit",
           "log_target_evaluator", "LogTargetEvaluator", "LogTargetResult", "TargetColumnRole",
           "score_design", "DesignCandidate", "DesignResult", "DesignScore", "DesignStatus", "DesignStep")


def measured_input(parameters: Parameters, kind: str, *, sigma: float, bounds: tuple[float, float],
                   unit: str, species: str | None = None) -> MeasuredInput:
    """Declare one uncertain physical input for native errors-in-variables estimation.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Ordered names used to resolve a mole-fraction species.
    kind : {'temperature', 'pressure', 'mole_fraction', 'molality'}
        Measured input type; respective units are K, Pa, dimensionless and
        mol/kg solvent.
    sigma : float
        Measurement standard deviation in the input's physical unit. Native
        fitting admits finite nonnegative values; zero fixes this input and
        removes its fitted correction.
    bounds : tuple of float
        Lower and upper true-input bounds in the same unit.
    unit : str
        Exact native label: 'K', 'Pa', 'mol/mol' or 'mol/kg' for temperature,
        pressure, mole fraction or molality, respectively.
    species : str, optional
        Required only for ``mole_fraction``; identifies its component.

    Returns
    -------
    input : MeasuredInput
        Native input-error declaration; no reconciliation has been solved.

    Raises
    ------
    ParameterError
        Unknown kind/species, or species supplied for a non-composition input
        or omitted for a mole-fraction input.

    Notes
    -----
    Native fitting checks finite bounds, the physical domain and the measured
    value's inclusion in its bounds. MeasurementUncertainty may declare a joint
    covariance or correlation; without one, the measurement errors are treated
    independently (ALG-FIT).
    """
    if kind not in _MEASURED_KINDS or (kind == "mole_fraction") != (species is not None):
        raise ParameterError("a measured input needs a known kind and only mole_fraction needs a species")
    native = _MEASURED_UNITS[kind]
    lower, upper = values(bounds, native, "bounds")
    result = _set_fields(MeasuredInput(), kind=_MEASURED_KINDS[kind], sigma=si(sigma, native, "sigma", increment=True),
                         lower=lower, upper=upper, unit=unit)
    if species is not None:
        result.species = _index(parameters.component_ids, species, "measured component")
    return result


def measurement_group(parameters: Parameters, rows: Sequence[int], inputs: Sequence[MeasuredInput], *,
                      dependent_species: Sequence[str] | None = None, feed_total_mol: float | None = None) -> MeasurementGroup:
    """Group observation rows sharing the same uncertain input measurement.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Component names used for dependent-species indices.
    rows : sequence of int
        Zero-based observation-row indices sharing the inputs.
    inputs : sequence of MeasuredInput
        Measurement declarations with K, Pa, dimensionless mole-fraction or
        mol/kg solvent units as appropriate.
    dependent_species : sequence of str, optional
        Explicit dependent feed species for composition closure.
    feed_total_mol : float, optional
        Fixed total feed amount in mol when required by the measurement chart.

    Returns
    -------
    group : MeasurementGroup
        Native row/input group; independent input errors are not fitted here.

    Raises
    ------
    ParameterError
        A dependent-species identifier is unknown.

    Notes
    -----
    Native fitting validates row membership, closure and shared-measurement
    requirements before solving the input-error objective (ALG-FIT).
    """
    result = _set_fields(MeasurementGroup(), rows=list(rows), inputs=list(inputs))
    if dependent_species is not None:
        result.dependent_species = [_index(parameters.component_ids, name, "dependent component") for name in dependent_species]
    if feed_total_mol is not None:
        result.feed_total_mol = si(feed_total_mol, "mol", "feed_total_mol")
    return result


def _index(ids: Sequence[object], name: object, what: str) -> int:
    try:
        return ids.index(name)
    except ValueError as error:
        raise ParameterError(f"unknown {what} {name}; expected one of {', '.join(map(str, ids))}") from error


def _slot(parameters: Parameters, family: str, target: object) -> list[int]:
    """Native slot indices of one parameter target."""
    if family.startswith(("charge_graph", "charge_numerator", "charge_denominator", "charged_bond")):
        raise ParameterError("charge graph coordinates are fixed (#475)")
    if family == "segment_count" and parameters._source:
        graph = parameters._source[0].get("charge_graph")
        for chain in graph["chains"] if isinstance(graph, Mapping) else ():
            if chain["component_id"] == target and any("charged_bond" in link for link in chain["links"]):
                raise ParameterError("charge graph bond capacity is fixed (#475)")
    if family.startswith(("group_", "groups.", "groups/")) or (
        parameters._source and "groups" in parameters._source[0]
        and family in {"segment_count", "segment_diameter", "dispersion_energy_over_k", "dipole_moment",
                       "k_ij", "l_ij", "k_ij_reciprocal_temperature_slope", "sigma_term_amplitude"}
    ):
        raise ParameterError("group-row and group-derived parameters are fixed (#475)")
    if family not in _FAMILIES:
        raise ParameterError(f"unknown parameter family {family}; expected one of {', '.join(_FAMILIES)}")
    if family.startswith("cation_"):
        from .parameters import _ion_mixing
        records = _ion_mixing(parameters._source[0] if parameters._source else {}, parameters.component_ids)
        triple = family == "cation_triple_mixing"
        components = target if isinstance(target, tuple) else ()
        keyed = triple and len(components) == 3
        if target is None and len(records) == 1:
            slot = 0
        else:
            pair = sorted(components[:2]) if len(components) == 2 or keyed else []
            slot = _index([r["ions"] for r in records], pair, "cation pair")
        if not triple:
            return [slot]
        counters = records[slot]["counters"]
        if not keyed and len(counters) != 1:
            raise ParameterError("missing or ambiguous cation triple; supply (i, j, counter_ion)")
        offset = sum(len(r["counters"]) for r in records[:slot])
        return [offset + (_index(counters, components[2], "counter-ion") if keyed else 0)]
    if family in ("born_c_dielectric", "ionic_region_relative_permittivity"):
        if target is not None:
            raise ParameterError(f"{family} is global and takes no component target")
        return [0]
    if family in ("sigma_term_amplitude", "permittivity_term_coefficient"):
        if family == "sigma_term_amplitude":
            identities, label = parameters._native.sigma_term_amplitude_identities, "diameter amplitude"
        else:
            identities, label = parameters._native.permittivity_term_coefficient_identities, "permittivity coefficient"
        if isinstance(target, str) and identities.count(target) > 1:
            raise ParameterError(f"ambiguous {label} identity {target}")
        return [_index(identities, target, label)]
    if family == "temperature_law_coefficient":
        return [_index(parameters._native.temperature_law_coefficient_identities, target, "temperature-law coefficient")]
    if family == "pathway_weight":
        return [_index((0, 1, 2), target, "pathway weight term")]
    if family == "msa_diameter" and parameters._document is not None and parameters._document.electrolyte_choice == "symmetric-bimsa":
        ions = [i for i, charge in enumerate(parameters._native.charge_number) if charge]
        if not isinstance(target, tuple) or sorted(_index(parameters.component_ids, name, "component") for name in target) != ions:
            raise ParameterError("symmetric-bimsa requires one common msa_diameter for both ions")
        return ions
    if family not in _PAIRS and family not in _SITE_PAIRS:
        return [_index(parameters.component_ids, target, "component")]
    if not isinstance(target, tuple) or len(target) != 2:
        raise ParameterError(f"{family} needs a pair target")
    ids: Sequence[object] = parameters.site_ids if family in _SITE_PAIRS else parameters.component_ids
    i, j = sorted(_index(ids, item, "site" if family in _SITE_PAIRS else "component") for item in target)
    if i == j and family in _PAIRS:
        raise ParameterError(f"{family} needs two distinct components")
    return [i * len(ids) + i] if i == j else [i * len(ids) + j, j * len(ids) + i]


def active_parameter(parameters: Parameters, family: str, target: object) -> _core.ActiveParameter:
    """Resolve a named physical parameter into exact native derivative slots.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Component/site order and temperature-law coefficient identities.
    family : str
        Native parameter-family name, e.g. ``segment_diameter`` or ``k_ij``.
    target : object
        Component identifier, unordered component pair, association-site pair,
        temperature-law coefficient identity, or ``None`` for a global scalar.
        Use the component for ``dipole_moment`` (debye) and ``quadrupole_moment``
        (debye times Å). For ``sigma_term_amplitude`` (Å), use the amplitude
        record's identity in the diameter correlation. For
        ``permittivity_term_coefficient``, use the coefficient identity of a
        polynomial term (K to the power −p) or reciprocal term (K).
        For ``msa_diameter`` with ``symmetric-bimsa``, give both ion names as a
        tuple for the common diameter in Å. Other MSA models use one component.
        For ``cation_triple_mixing``, append the counter-ion to the unordered
        like-ion pair. The pair alone selects a unique triple.
        For ``pathway_weight``, use term index 0 (intercept), 1 (loading slope),
        or 2 (temperature slope).

    Returns
    -------
    parameter : ActiveParameter
        One physical derivative coordinate owning the selected native slots.
        Native units include Å for diameters, K for energy/k, m³/mol for
        dielectric volume and dimensionless k_ij, l_ij, k_ij_qq and k_ij_mu_q (ALG-PARAMETERS).

    Raises
    ------
    ParameterError
        Family/target is unknown, a global target is supplied, or an unlike
        component pair has equal endpoints.

    Notes
    -----
    Unlike pairs own both mirrored entries. Same-site association may own its
    one diagonal slot. No logarithmic coordinate transform is implied.
    """
    slots = _slot(parameters, family, target)
    return _core.ActiveParameter(_FAMILIES[family], slots)


def chebyshev_reciprocal_map(parameters: Parameters, identities: Sequence[str], *,
                             center: float, half_width: float, reference: float,
                             terms: Sequence[int]) -> DenseAffineBlock:
    """Map selected Chebyshev orders 0–3 and term 4 (x⁴ center/T) to a pair law.

    Supply coefficient identities in a0, a1, a2, a3, reciprocal-slope order.
    The native map uses x = (T - center)/half_width and the law's reference
    temperature, all in kelvin. Pass the block to CoordinateSet with one
    targetless coordinate per selected term, in the same order. Sparse targets
    may coexist and precede dense targets in the physical result.
    """
    targets = [_set_fields(CoordinateTarget(), family=_FAMILIES["temperature_law_coefficient"],
                           indices=_slot(parameters, "temperature_law_coefficient", name)) for name in identities]
    return _core.chebyshev_reciprocal_map(parameters._native, targets, si(center, "K", "center"),
        si(half_width, "K", "half_width", increment=True), si(reference, "K", "reference"), terms)


def conditional_information(result: FitResult, interest: Sequence[int], nuisance: Sequence[int],
                            scales: Sequence[float]) -> ConditionalInformation:
    """Project the whitened fit Jacobian onto the complement of the nuisance span.

    Indices refer to declared model coordinates. Reconciled inputs and their
    penalty rows enter automatically. Supply positive physical increments in
    interest order. Data and active-bound tangent spectra exclude prior rows.
    With priors, augmented and augmented_tangent include them. Matrices are
    row-major, with right singular vectors in columns including null directions.
    """
    return _core.conditional_information(result, interest, nuisance, scales)


def coordinate(parameters: Parameters, targets: Sequence[tuple[str, object, float]], *, origin: float, scale: float,
               bounds: tuple[float, float] | None = None) -> Coordinate:
    """Declare an affine optimizer coordinate tied to named physical parameters.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Names and native slots to resolve.
    targets : sequence of tuple
        (Family, target as in ``active_parameter``, coefficient).
        A target's value is coefficient times physical coordinate q; the
        coefficient converts q units into the native target-family unit.
    origin : float
        Physical q origin, in the caller-declared coordinate unit.
    scale : float
        Physical q increment per dimensionless optimizer increment.
    bounds : tuple of float, optional
        Inclusive q bounds in the same physical unit; absent means unbounded.

    Returns
    -------
    coordinate : Coordinate
        Declaration with ``q = origin + scale*v`` for dimensionless optimizer v.
        Native target values are coefficient*q.

    Raises
    ------
    ParameterError
        A family or target cannot be resolved by ``active_parameter`` rules.

    Notes
    -----
    An empty target sequence declares a column of a CoordinateSet dense block.
    Native chart admission checks scales, bounds and conflicting targets.
    A fitted polar moment requires a positive moment and count and strictly
    positive mapped bounds. It is an effective parameter of a documented refit.
    Quantity inputs use the common target family unit with dimensionless
    coefficients. For a plain source dielectric-volume coordinate in L/mol, coefficient 1e-3
    converts to native m³/mol (ALG-PARAMETERS and ALG-FIT).
    """
    rows = [
        _set_fields(CoordinateTarget(), indices=_slot(parameters, family, name), family=_FAMILIES[family], coefficient=si(coefficient, "", "coefficient"))
        for family, name, coefficient in targets
    ]
    unit = ""
    if any(hasattr(value, "m_as") for value in (origin, scale, *(bounds if bounds is not None else ()))):
        units = {parameter_unit(row.family, parameters, row.indices) for row in rows}
        if len(units) != 1:
            raise ParameterError("a quantity coordinate requires targets with one common native unit")
        unit = units.pop()
    return _coordinate(origin, scale, bounds, unit=unit, targets=rows)


def _coordinate(origin: float, scale: float, bounds: tuple[float, float] | None, *, unit: str, **fields: object) -> Coordinate:
    lower, upper = (-math.inf, math.inf) if bounds is None else bounds
    return _set_fields(Coordinate(), origin=si(origin, unit, "origin", increment=True),
                       scale=si(scale, unit, "scale", increment=True), lower=si(lower, unit, "lower", increment=True),
                       upper=si(upper, unit, "upper", increment=True), **fields)


def _reaction_coordinate(origin: float, scale: float, bounds: tuple[float, float] | None,
                         coefficient: _core.ReactionCoefficient, **fields: object) -> Coordinate:
    target = _set_fields(_core.ReactionCoordinate(), coefficient=coefficient, **fields)
    unit = {_core.ReactionCoefficient.B: "K", _core.ReactionCoefficient.D: "1/K",
            _core.ReactionCoefficient.EnthalpyShift: "J/mol"}.get(coefficient, "")
    return _coordinate(origin, scale, bounds, unit=unit, reaction=target)


def reaction_coordinate(name: str, coefficient: str, *, origin: float, scale: float,
                        bounds: tuple[float, float] | None = None) -> Coordinate:
    """Declare a fitted coefficient of a named reaction or cell calibration law.

    Parameters
    ----------
    name : str
        Reaction name shared by the fitted observations or a key in calibration_laws.
    coefficient : {'a', 'b', 'c', 'd'}
        Coefficient of natural ln K(T) = a + b/T + c*ln(T/T_ref) + d*T.
        Units are dimensionless, K, dimensionless and 1/K respectively.
    origin : float
        Physical coefficient origin in its stated unit.
    scale : float
        Coefficient increment per dimensionless optimizer increment.
    bounds : tuple of float, optional
        Inclusive physical coefficient bounds; default is unbounded.

    Returns
    -------
    coordinate : Coordinate
        Named reaction coordinate with the affine optimizer chart.

    Raises
    ------
    ParameterError
        Coefficient is not a, b, c or d.

    Notes
    -----
    For a scalar reaction K, the a coordinate fits natural ln K. Native
    admission checks named-reaction consistency and source reference (ALG-FIT).

    Examples
    --------
    >>> from epcsaft.regression import reaction_coordinate
    >>> coordinate = reaction_coordinate('reaction', 'b', origin=100.0, scale=10.0)
    >>> coordinate.origin, coordinate.scale
    (100.0, 10.0)
    """
    if coefficient not in ("a", "b", "c", "d"):
        raise ParameterError(f"unknown reaction coefficient {coefficient}; expected a, b, c or d")
    return _reaction_coordinate(origin, scale, bounds, getattr(_core.ReactionCoefficient, coefficient.upper()), name=name)


def reaction_log_shift(targets: Mapping[str, float], *, origin: float, scale: float,
                       bounds: tuple[float, float] | None = None) -> Coordinate:
    """Declare one additive natural-log K shift for two or more named reactions.

    Each target maps a reaction name to its nonzero multiplier. Native fitting
    adds multiplier times the physical coordinate to the supplied source-basis
    ln K. The chart is q = origin + scale*v with optional inclusive bounds on q.
    The declared reaction laws define the q = 0 starting point.
    """
    return _reaction_coordinate(origin, scale, bounds, _core.ReactionCoefficient.LogShift, log_shifts={key: si(value, "", key) for key, value in targets.items()})


def reaction_enthalpy_shift(name: str, *, pivot_temperature: float, origin: float, scale: float,
                            bounds: tuple[float, float]) -> Coordinate:
    """Declare a reaction-enthalpy shift preserving ln K at a fixed pivot.

    Parameters
    ----------
    name : str
        Named source-basis reaction to shift.
    pivot_temperature : float
        Required pivot temperature in K at which supplied natural ln K is kept.
    origin : float
        Enthalpy-shift origin in J/mol of reaction as written.
    scale : float
        J/mol shift per dimensionless optimizer increment.
    bounds : tuple of float
        Inclusive enthalpy-shift bounds in J/mol.

    Returns
    -------
    coordinate : Coordinate
        Native EnthalpyShift declaration with the pivot recorded in K.

    Notes
    -----
    The native reaction-coordinate owner performs the coupled coefficient
    change; this function does not evaluate or refit a reaction law (ALG-FIT).

    Examples
    --------
    >>> from epcsaft.regression import reaction_enthalpy_shift
    >>> shift = reaction_enthalpy_shift('reaction', pivot_temperature=300.0,
    ...                                origin=0.0, scale=1000.0, bounds=(-2000.0, 2000.0))
    >>> shift.reaction.pivot_temperature
    300.0
    """
    return _reaction_coordinate(
        origin, scale, bounds, _core.ReactionCoefficient.EnthalpyShift, name=name, pivot_temperature=si(pivot_temperature, "K", "pivot_temperature")
    )


def _composition(parameters: Parameters, mapping: Mapping[str, float], what: str, unit: str) -> list[float]:
    ids = parameters.component_ids
    for name in mapping:
        _index(ids, name, what)
    return [si(mapping.get(name, 0.0), unit, name) for name in ids]


def _species(parameters: Parameters, names: Sequence[str] | None) -> list[int]:
    return [_index(parameters.component_ids, name, "species") for name in names or ()]


def _declared(problem: Problem, message: str) -> Sequence[Phase]:
    phases = problem.phases
    if isinstance(phases, Discover):
        raise ParameterError(message)
    return phases


_OBSERVATION_UNITS = {
    ObservationKind.SecondVirial: "m**3/mol", ObservationKind.ThirdVirial: "m**6/mol**2",
    ObservationKind.EquilibriumTemperature: "K", ObservationKind.EquilibriumPressure: "Pa",
    ObservationKind.PartialPressure: "Pa", ObservationKind.SolidAmount: "mol", ObservationKind.CellPotential: "V",
    ObservationKind.PhaseConcentration: "mol/m**3", ObservationKind.CountercurrentConcentration: "mol/m**3",
    ObservationKind.IsobaricHeatCapacity: "J/(mol*K)", ObservationKind.IsochoricHeatCapacity: "J/(mol*K)",
    ObservationKind.EquilibriumIsobaricHeatCapacity: "J/(mol*K)", ObservationKind.EnthalpyOfVaporization: "J/mol",
    ObservationKind.AdditionEnthalpy: "J/mol", ObservationKind.SaturationCappedAdditionEnthalpy: "J/mol",
    ObservationKind.SolvationGibbsEnergy: "J/mol",
    ObservationKind.TransferGibbsEnergy: "J/mol",
}


def _observation_unit(kind: ObservationKind, mass_basis: bool) -> str:
    if kind in (ObservationKind.Density, ObservationKind.PhaseDensity):
        return "kg/m**3" if mass_basis else "mol/m**3"
    return _OBSERVATION_UNITS.get(kind, "")


def measurement_uncertainty(observations: Sequence[Observation], *, output_sigma: Sequence[float],
                            groups: Sequence[MeasurementGroup] | None = None, weights: Sequence[float] | None = None,
                            covariance: Sequence[float] | None = None, correlation: Sequence[float] | None = None,
                            ) -> MeasurementUncertainty:
    """Declare output errors and optional flattened row-major joint measurement errors.

    Supply one sigma per observation in its physical unit. Covariance entries
    use products of the positive-weight output units followed by active input
    units in group order. Pass the same weights as for fitting if rows are
    excluded. Native admission and whitening apply to the converted record.
    """
    units = [_observation_unit(row.kind, row.mass_basis) for row in observations]
    result = _set_fields(MeasurementUncertainty(), correlation=values(correlation, "", "correlation"),
                         output_sigma=[si(s, unit, "output_sigma", increment=True)
                                       for s, unit in zip(output_sigma, units, strict=True)])
    if groups is not None:
        result.groups = list(groups)
    if covariance is not None:
        active = {i for i, row in enumerate(observations) if row.kind != ObservationKind.Stability
                  and (weights is None or len(weights) == 0 or weights[i] > 0)}
        axes = [unit or "1" for i, unit in enumerate(units) if i in active]
        axes.extend(item.unit for group in result.groups if active.intersection(group.rows) for item in group.inputs if item.sigma > 0)
        products = (f"({left})*({right})" for left in axes for right in axes)
        result.covariance = [si(v, unit, "covariance") for v, unit in zip(covariance, products, strict=True)]
    return result


def _finish(result: Observation, observed: float, form: str, scale: float | None, mass_basis: bool) -> Observation:
    if form not in _FORMS:
        raise ParameterError(f"unknown residual form {form}; expected one of {', '.join(_FORMS)}")
    if (scale is None) != (form == "log_ratio"):
        raise ParameterError("a difference residual needs its scale; a log_ratio residual has none")
    unit = _observation_unit(result.kind, mass_basis)
    result.observed, result.form, result.mass_basis = si(observed, unit, "observed"), _FORMS[form], mass_basis
    result.scale = 1.0 if scale is None else si(scale, unit, "scale", increment=True)
    return result


def density(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str, observed: float,
            form: str, mass_basis: bool, scale: float | None = None) -> Observation:
    """Declare a pressure-closed single-phase density observation.

    Molar density in mol/m³, or mass density in kg/m³ with ``mass_basis``.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Component order used to resolve named compositions.
    T : float
        Absolute temperature in K.
    P : float
        Pressure in Pa.
    x : mapping of str to float
        Dimensionless mole fractions; missing model species are zero.
    phase : {'liquid', 'vapor'}
        Required pressure-density branch.
    observed : float
        Measured value in the units stated above.
    form : {'difference', 'log_ratio'}
        Difference divided by scale, or natural ln(prediction/observed).
    scale : float, optional
        Required positive scale in observed units for a difference residual;
        must be absent for a log-ratio residual.
    mass_basis : bool
        False for molar density, true for mass density.

    Returns
    -------
    observation : Observation
        Native physical observation declaration; prediction is deferred.

    Raises
    ------
    ParameterError
        A species/phase is unknown, residual form is unsupported or scale
        presence conflicts with the residual form.

    Notes
    -----
    Native prediction owns density closure, physical admission and typed
    unavailability. Total heat capacity requires fixed ideal thermochemistry;
    this declaration supplies no missing thermal reference (ALG-FIT).
    """
    return _pressure_closed(parameters, ObservationKind.Density, T, P, x, phase, observed, form, scale, mass_basis)


def isobaric_heat_capacity(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
                          observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare a fixed-composition total molar heat-capacity observation.

    Total molar isobaric heat capacity in J/(mol K).

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Component order used to resolve named compositions.
    T : float
        Absolute temperature in K.
    P : float
        Pressure in Pa.
    x : mapping of str to float
        Dimensionless mole fractions; missing model species are zero.
    phase : {'liquid', 'vapor'}
        Required pressure-density branch.
    observed : float
        Measured value in the units stated above.
    form : {'difference', 'log_ratio'}
        Difference divided by scale, or natural ln(prediction/observed).
    scale : float, optional
        Required positive scale in observed units for a difference residual;
        must be absent for a log-ratio residual.

    Returns
    -------
    observation : Observation
        Native physical observation declaration; prediction is deferred.

    Raises
    ------
    ParameterError
        A species/phase is unknown, residual form is unsupported or scale
        presence conflicts with the residual form.

    Notes
    -----
    Native prediction owns density closure, physical admission and typed
    unavailability. Total heat capacity requires fixed ideal thermochemistry;
    this declaration supplies no missing thermal reference (ALG-FIT).
    """
    return _pressure_closed(parameters, ObservationKind.IsobaricHeatCapacity, T, P, x, phase, observed, form, scale, False)


def isochoric_heat_capacity(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
                            observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare total molar heat capacity at constant volume in J/(mol K).

    The state is closed at T, P and composition x on the declared density
    branch. Supply thermochemistry covering T to the prediction or fit.
    The residual form and scale follow :func:`isobaric_heat_capacity`.
    """
    return _pressure_closed(parameters, ObservationKind.IsochoricHeatCapacity, T, P, x, phase, observed, form, scale, False)


def speed_of_sound(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
                   observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare speed of sound in m/s at fixed T, P and composition.

    Select the liquid or vapor branch. Supply molar masses and thermochemistry covering T.
    """
    return _pressure_closed(parameters, ObservationKind.SpeedOfSound, T, P, x, phase, observed, form, scale, False)


def isothermal_compressibility(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
                               observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare isothermal compressibility in 1/Pa at fixed T, P and composition.

    Select the liquid or vapor branch. No thermochemistry record is required.
    """
    return _pressure_closed(parameters, ObservationKind.IsothermalCompressibility, T, P, x, phase, observed, form, scale, False)


def thermal_expansivity(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
                        observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare isobaric thermal expansivity in 1/K at fixed T, P and composition.

    Select the liquid or vapor branch. Use a scaled difference for signed data. No caloric record is required.
    """
    return _pressure_closed(parameters, ObservationKind.ThermalExpansivity, T, P, x, phase, observed, form, scale, False)


def joule_thomson(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
                  observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare the Joule–Thomson coefficient in K/Pa at fixed T, P and composition.

    Select the liquid or vapor branch. Supply thermochemistry covering T. Use a scaled difference for signed data.
    """
    return _pressure_closed(parameters, ObservationKind.JouleThomson, T, P, x, phase, observed, form, scale, False)


def _pure_branches(parameters: Parameters, pure_phases: Mapping[str, str]) -> list[_core.DensityBranch]:
    branches = [_branch(None)] * len(parameters.component_ids)
    for component, side in pure_phases.items():
        branches[_index(parameters.component_ids, component, "pure component")] = _branch(side)
    return branches


def excess_enthalpy(
    parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
    pure_phases: Mapping[str, str], observed: float, form: str, scale: float | None = None,
) -> Observation:
    """Declare molar excess enthalpy in J/mol.

    Supply the mixture phase and a pure phase by name for every occupied component
    at the same T and P. Both liquid and vapor branches are explicit. No ideal
    thermal records are needed. Use a scaled difference for signed data.
    """
    row = _pressure_closed(parameters, ObservationKind.ExcessEnthalpy, T, P, x, phase, observed, form, scale, False)
    row.pure_branches = _pure_branches(parameters, pure_phases)
    return row


def excess_volume(
    parameters: Parameters, T: float, P: float, x: Mapping[str, float], *, phase: str,
    pure_phases: Mapping[str, str], observed: float, form: str, scale: float | None = None,
) -> Observation:
    """Declare molar excess volume in m³/mol.

    Supply the mixture phase and a pure phase by name for every occupied component
    at the same T and P. Both liquid and vapor branches are explicit. No ideal
    thermal records are needed. Use a scaled difference for signed data.
    """
    row = _pressure_closed(parameters, ObservationKind.ExcessVolume, T, P, x, phase, observed, form, scale, False)
    row.pure_branches = _pure_branches(parameters, pure_phases)
    return row


def infinite_dilution_activity_coefficient(
    parameters: Parameters, T: float, P: float, background: Mapping[str, float], *, phase: str,
    solute: str, observed: float, form: str, scale: float | None = None,
) -> Observation:
    """Declare the natural logarithm of the dimensionless infinite-dilution activity coefficient.

    Supply a liquid phase, normalized electroneutral background mole fractions
    and one absent neutral solute by name. The denominator requires a qualified
    pure liquid at the same T and P.
    """
    row = _pressure_closed(parameters, ObservationKind.InfiniteDilutionActivityCoefficient, T, P, background, phase, observed, form, scale, False)
    row.species = _species(parameters, [solute])
    return row


def henry_constant(
    parameters: Parameters, T: float, P: float, background: Mapping[str, float], *, phase: str,
    solute: str, observed: float, form: str, scale: float | None = None,
) -> Observation:
    """Declare the mole-fraction Henry constant in Pa.

    Supply a liquid phase, normalized electroneutral background mole fractions
    and one absent neutral solute by name. The pure liquid need not exist.
    Supply H itself even for a log-ratio residual.
    """
    row = _pressure_closed(parameters, ObservationKind.HenryConstant, T, P, background, phase, observed, form, scale, False)
    row.species = _species(parameters, [solute])
    return row


def second_virial(parameters: Parameters, T: float, x: Mapping[str, float], *, observed: float,
                  form: str, scale: float | None = None) -> Observation:
    """Declare the second virial coefficient B in m³/mol at T in K.

    Supply normalized mole fractions x by name. Every declared species must
    be neutral, including absent species. Supply observed, any positive
    difference scale and output sigma in m³/mol. Compatible quantities are
    converted for all inputs. A log ratio requires positive observed and predicted B.
    """
    return _virial(parameters, ObservationKind.SecondVirial, T, x, observed, form, scale)


def third_virial(parameters: Parameters, T: float, x: Mapping[str, float], *, observed: float,
                 form: str, scale: float | None = None) -> Observation:
    """Declare the third virial coefficient C in m⁶/mol² at T in K.

    Composition and residual forms follow :func:`second_virial`. Supply
    observed, any difference scale and output sigma in m⁶/mol². Compatible
    quantities are converted for all inputs.
    """
    return _virial(parameters, ObservationKind.ThirdVirial, T, x, observed, form, scale)


def _virial(parameters: Parameters, kind: ObservationKind, T: float, x: Mapping[str, float],
             observed: float, form: str, scale: float | None) -> Observation:
    row = _set_fields(Observation(), kind=kind, temperature=si(T, "K", "T"),
                      composition=_composition(parameters, x, "species", ""))
    return _finish(row, observed, form, scale, False)


def _pressure_closed(parameters: Parameters, kind: ObservationKind, T: float, P: float, x: Mapping[str, float],
                     phase: str, observed: float, form: str, scale: float | None, mass_basis: bool) -> Observation:
    result = _set_fields(
        Observation(), kind=kind, temperature=si(T, "K", "T"), pressure=si(P, "Pa", "P"),
        composition=_composition(parameters, x, "species", ""), branch=_branch(phase)
    )
    return _finish(result, observed, form, scale, mass_basis)


def observation(parameters: Parameters, kind: str, problem: Problem, *, observed: float, form: str, mass_basis: bool | None = None,
                phase: str | None = None, species: Sequence[str] | None = None, scale: float | None = None,
                denominator_phase: str | None = None, denominator_species: Sequence[str] | None = None,
                analytical_solute_molality: float | None = None, site: tuple[str, str] | None = None,
                solvent: str | None = None, negative_log10: bool | None = None) -> Observation:
    """Declare an observable of a solved equilibrium problem.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Model component order for species and problem conversion.
    kind : str
        ``pressure`` (Pa), ``temperature`` (K), ``phase_density`` (mol/m³ or
        kg/m³), ``bulk_relative_permittivity`` (dimensionless, named phase),
        ``association_site_fraction`` (dimensionless unbonded site fraction),
        ``mole_fraction`` (dimensionless sum over selected species),
        ``partial_pressure`` (Pa, P times that sum), ``phase_fraction``
        (dimensionless molar fraction), ``amount_ratio`` (dimensionless ratio
        of selected phase-component mol), ``solvent_activity`` (unit 1 relative to
        the pure liquid solvent at fixed T/P), ``solute_activity`` (ln activity
        or −log10 activity), ``concentration`` (mol/m³),
        ``equilibrium_isobaric_heat_capacity`` (J/(mol-feed K), driven T/P or PH),
        ``critical_temperature`` (K), ``critical_pressure`` (Pa),
        ``critical_density`` (mol/m³ or kg/m³),
        ``enthalpy_of_vaporization`` (J/mol at pure-component saturation),
        ``solid_amount`` (mol of a Free solid), or ``solid_saturation_index``
        (decades, positive when supersaturated, for a Pinned(0) solid at fixed T).
        The critical names require a critical declaration.
    problem : Problem
        Declared phases and physical constraints; discovery is refused.
    observed : float
        Measured quantity in the unit selected by ``kind``.
    form : {'difference', 'log_ratio'}
        Difference divided by scale or natural ln(prediction/observed).
    mass_basis : bool, optional
        Required for phase or critical density. True selects kg/m³ and false mol/m³.
    phase : str, optional
        Fluid phase name, or solid name for a solid observation. For vaporization,
        name the vapor here and the liquid in ``denominator_phase``. Omit for
        pressure, temperature and equilibrium heat capacity. Critical density
        defaults to the single declared phase.
    species : sequence of str, optional
        Selected numerator components for composition, pressure or amount rows;
        exactly one neutral solvent for solvent activity, or one solute for solute activity.
        Concentration sums the selected species' mole fractions and multiplies by
        phase molar density (mol/m³).
    solvent : str, optional
        Neutral reference solvent for solute activity. The activity uses the
        molal infinite-dilution reference with a 1 mol/kg standard at fixed T/P.
    negative_log10 : bool, optional
        For solute activity, report −log10(a) instead of ln(a). Use this with
        hydrogen ion and a difference scale of 1 for a residual in pH units.
    scale : float, optional
        Required positive scale in observed units for difference residuals;
        absent for log-ratio residuals.
    site : tuple[str, str], optional
        Component and site identifiers, required for the dimensionless association site fraction.
    analytical_solute_molality : float, optional
        Analytical solute molality sum before speciation in mol/kg solvent, used
        only for osmotic reporting. An absent or zero sum leaves that coefficient undefined.
    denominator_phase : str, optional
        Required denominator phase for an amount ratio or vaporization enthalpy.
    denominator_species : sequence of str, optional
        Selected denominator components for an amount ratio.

    Returns
    -------
    observation : Observation
        Native problem and requested quantity with resolved component indices.

    Raises
    ------
    ParameterError
        Unknown kind/phase/species, discovery, missing required phase/density
        basis, or inconsistent residual/scale declarations.

    Notes
    -----
    The native owner checks structural observability and availability after
    solving the declared problem. No equilibrium solve occurs here (ALG-FIT).
    """
    if kind not in _KINDS:
        raise ParameterError(f"unknown observation kind {kind}; expected one of {', '.join(_KINDS)}")
    declared = _declared(problem, "a regression observation needs declared phases")
    result = _set_fields(Observation(), kind=_KINDS[kind], negative_log10=negative_log10 is True)
    if analytical_solute_molality is not None:
        result.analytical_solute_molality = si(analytical_solute_molality, "mol/kg", "analytical_solute_molality")
    if kind.startswith("critical_") and problem.critical is None:
        raise ParameterError(f"{kind} needs a critical declaration")
    if phase is None and kind not in (
        "pressure", "temperature", "equilibrium_isobaric_heat_capacity",
        "critical_pressure", "critical_temperature", "critical_density",
    ):
        raise ParameterError(f"{kind} needs its phase")
    if mass_basis is None and kind in ("phase_density", "critical_density"):
        raise ParameterError(f"{kind} needs mass_basis: True for kg/m^3, False for mol/m^3")
    result.problem = problem._native(parameters)
    phases = [item.name for item in declared]
    if kind in ("solid_amount", "solid_saturation_index"):
        result.phase = _index([item.name for item in problem.solids], phase, "solid")
    else:
        result.phase = 0 if phase is None else _index(phases, phase, "phase")
    result.species = _species(parameters, species)
    for name, value, ids, label in (
        ("site", site, parameters.site_ids, "association site"),
        ("solvent", solvent, parameters.component_ids, "reference solvent"),
    ):
        if value is not None:
            setattr(result, name, _index(ids, value, label))
    if kind in ("amount_ratio", "enthalpy_of_vaporization"):
        result.denominator_phase = _index(phases, denominator_phase, "denominator phase")
    if kind == "amount_ratio":
        result.denominator_species = _species(parameters, denominator_species)
    return _finish(result, observed, form, scale, False if mass_basis is None else mass_basis)


def log_linear(terms: Sequence[tuple[float, Observation]], *, observed: float,
               form: str, scale: float | None = None) -> Observation:
    """Declare the sum of weighted natural logs of quantities from one solved problem.

    Each term pairs a nonzero coefficient with an equilibrium observation
    selecting a positive quantity in its native unit. All terms share the same
    declared problem. The prediction is ln Q, where Q is the product of the
    selected values raised to their coefficients. For difference, give observed
    ln Q and its scale. For log_ratio, give positive observed Q and omit scale.
    """
    if not terms:
        raise ParameterError("log-linear observation needs terms")
    return _finish(_set_fields(Observation(), kind=ObservationKind.LogLinear, problem=terms[0][1].problem,
                               log_terms=[(si(factor, "", "coefficient"), row) for factor, row in terms]), observed, form, scale, False)


def cell_potential(terms: Sequence[tuple[float, Observation]], *, calibration_law: str,
                   electron_count: float, observed: float, scale: float) -> Observation:
    """Declare a cell potential in volts for one liquid at fixed temperature and pressure.

    Pair each signed stoichiometric coefficient with a solute ln activity or
    solvent activity selector on the same problem. The terms must be charge
    neutral. Supply the named law through ``calibration_laws`` when evaluating
    or fitting. Give the observed potential corrected to reference gas
    fugacity and the difference residual scale, both in volts.
    """
    if not terms:
        raise ParameterError("cell potential needs activity terms")
    return _finish(_set_fields(Observation(), kind=ObservationKind.CellPotential, problem=terms[0][1].problem,
                               reaction=calibration_law, electron_count=si(electron_count, "", "electron_count"), log_terms=[(si(factor, "", "coefficient"), row) for factor, row in terms]),
                   observed, "difference", scale, False)


def countercurrent_concentration(
    parameters: Parameters, stages: Sequence[Problem], *, fixed_feeds: Sequence[Mapping[str, float]],
    aqueous_transfer: Mapping[str, Mapping[str, float]], organic_transfer: Mapping[str, Mapping[str, float]],
    species: str, volume_m3: float, link_tolerance: float, max_sweeps: int, observed: float,
    form: str, scale: float | None = None,
) -> Observation:
    """Declare a terminal aqueous concentration in mol/m³ through linked stage balances.

    Supply fixed-T/P stages in aqueous-flow order with aqueous then organic
    phase, explicit supports, and physical initial feeds and phase guesses.
    Each stage feed is its signed fixed offset in mol plus the prior aqueous and next
    organic transfers. Each transfer maps an outlet species to feed species
    coefficients in mol/mol. Omitted coefficients are zero. The terminal
    species amount is divided by the declared terminal aqueous volume.
    Link tolerance is the maximum inlet and outlet discrepancy in mol.
    Named reaction coordinates apply to each stage declaring the reaction.
    """
    ids = parameters.component_ids

    def columns(mapping: Mapping[str, Mapping[str, float]]) -> list[list[float]]:
        transfer = [[0.0] * len(ids) for _ in ids]
        for name, column in mapping.items():
            transfer[_index(ids, name, "outlet component")] = _composition(parameters, column, "feed component", "")
        return transfer

    linked = _core._Countercurrent()
    linked.stages = [stage._native(parameters) for stage in stages]
    linked.fixed_feeds = [_composition(parameters, feed, "feed component", "mol") for feed in fixed_feeds]
    linked.aqueous_transfer, linked.organic_transfer = columns(aqueous_transfer), columns(organic_transfer)
    linked.volume_m3 = si(volume_m3, "m**3", "volume_m3")
    linked.link_tolerance, linked.max_sweeps = si(link_tolerance, "mol", "link_tolerance"), max_sweeps
    result = _set_fields(Observation(), kind=ObservationKind.CountercurrentConcentration, countercurrent=linked,
                         species=[_index(ids, species, "terminal aqueous component")])
    return _finish(result, observed, form, scale, False)


def saturation_capped_addition_enthalpy(parameters: Parameters, initial: Problem, bubble: Problem,
        feed: Mapping[str, float], *, basis_amount: float, loading_cap: float,
        loading_bounds: tuple[float, float], loading_grid: Sequence[float], T: float, P: float,
        phase: str, observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare addition heat capped by the native model's saturation loading.

    Parameters
    ----------
    parameters : Parameters
        Component and fitted-parameter declaration shared by the states.
    initial, bubble : Problem
        Zero-addition state at fixed T/P and declared free-pressure bubble state.
    feed : mapping of str to float
        Neutral pure added feed, with mole fraction one.
    basis_amount : float
        Fixed analytical solvent basis in mol.
    loading_cap : float
        Fixed source loading cap in mol added feed per mol analytical basis.
    loading_bounds : tuple of float
        Positive lower and upper loading bounds in mol/mol.
    loading_grid : sequence of float
        Positive increasing native search nodes, including both bounds.
    T, P : float
        Common temperature in K and physical pressure in Pa.
    phase : str
        Declared feed density branch, liquid or vapor.
    observed : float
        Signed measured heat in J/mol added feed; exothermic heat is negative.
    form : str
        Difference residual with its fixed source scale.
    scale : float, optional
        Fixed positive difference scale in J/mol added feed.

    Returns
    -------
    observation : Observation
        Native declaration; no solve or thermodynamic calculation is done here.

    Raises
    ------
    ParameterError
        The feed, state, grid, branch or residual declaration is inadmissible.

    Notes
    -----
    The grid and successive native seeds define a finite search. Unsampled
    tangencies, paired crossings or multiple roots within a cell, turns between
    nodes and undiscovered branches can escape detection. The search stops at
    the first detected crossing or the first node reaching the cap. Without
    a crossing through the cap, only the source loading is known. At an exact cap switch the classical
    gradient is unavailable. Native results retain search and action causes.
    """
    result = addition_enthalpy(parameters, initial, bubble, feed, basis_amount, T, P,
                              phase=phase, observed=observed, form=form, scale=scale)
    result.kind = ObservationKind.SaturationCappedAdditionEnthalpy
    result.basis_amount, result.loading_cap = result.feed_amount, si(loading_cap, "", "loading_cap")
    result.loading_bounds = tuple(values(loading_bounds, "", "loading_bounds"))
    result.loading_grid = values(loading_grid, "", "loading_grid")
    return result


def addition_enthalpy(parameters: Parameters, initial: Problem, final: Problem, feed: Mapping[str, float], amount: float,
                      T: float, P: float, *, phase: str, observed: float, form: str,
                      scale: float | None = None) -> Observation:
    """Declare signed enthalpy of addition between two equilibrium endpoints.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Component order used by endpoints and added-feed composition.
    initial, final : Problem
        Declared endpoint problems with total enthalpies in J; discovery is
        refused at either endpoint.
    feed : mapping of str to float
        Dimensionless mole fractions of the added feed.
    amount : float
        Positive total added-feed amount in mol.
    T : float
        Temperature of the added feed in K.
    P : float
        Pressure of the added feed in Pa.
    phase : {'liquid', 'vapor'}
        Branch for the added-feed enthalpy.
    observed : float
        Signed molar addition enthalpy in J/mol of added feed.
    form : {'difference', 'log_ratio'}
        Difference divided by scale or natural ln(prediction/observed).
    scale : float, optional
        Difference scale in J/mol; absent for log-ratio residuals.

    Returns
    -------
    observation : Observation
        Native two-endpoint declaration; no endpoint solve is done here.

    Raises
    ------
    ParameterError
        Discovery is requested, a species/branch is unknown, or residual
        form/scale presence is inconsistent.

    Notes
    -----
    Native prediction computes ``(H_final-H_initial)/amount-h_added_feed``
    with total endpoint H in J and added-feed molar h in J/mol (ALG-FIT).
    """
    for problem in (initial, final):
        _declared(problem, "an addition-enthalpy observation needs declared phases at both endpoints")
    result = _pressure_closed(parameters, ObservationKind.AdditionEnthalpy, T, P, feed, phase,
                              observed, form, scale, False)
    result.problem, result.final_problem = initial._native(parameters), final._native(parameters)
    result.feed_amount = si(amount, "mol", "amount")
    return result


def predict(
    model: Mixture | Pure, item: Observation, *, supplied_trials: _core.PreparedSuppliedTrials | None = None,
    start: Prediction | None = None, work_limits: _core.EquilibriumWorkLimits | None = None,
    calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None,
) -> Prediction:
    """Evaluate one observation using the model's shared native calculations.

    Parameters
    ----------
    model : Mixture or Pure
        Model with any required thermochemistry and active-parameter declaration.
    item : Observation
        Physical observation, including its observed value, units and residual.

    supplied_trials : PreparedSuppliedTrials, optional
        Evaluate this bank against the admitted stability parent and return its report in supplied_stability.
    start : Prediction, optional
        Available prediction of the same declared state, possibly at other parameter values.
        Supported for bubble pressure, reacting heat capacity and saturation-capped heat.
    work_limits : EquilibriumWorkLimits, optional
        Per-run and shared optimizer iteration limits and a deadline for the
        equilibrium solves of the same observation kinds.

    calibration_laws : mapping of str to ReactionLogPolynomial, optional
        Named four-coefficient laws for cell potential rows.

    Returns
    -------
    prediction : Prediction
        Value in observation units and dimensionless residual, with typed
        unavailability, state/equilibrium/reference diagnostics as applicable.

    Raises
    ------
    ParameterError
        Native physical declaration admission fails.

    Notes
    -----
    Inspect the returned prediction cause before consuming its value. Failed
    trials are not observations of zero (ALG-FIT).
    """
    return _core.predict(model._model, item, supplied_trials, model.component_ids, start=start, work_limits=work_limits,
                         calibration_laws=dict(calibration_laws or {}))


def differentiate(model: Mixture | Pure | Parameters, item: Observation | Sequence[Coordinate] | CoordinateSet,
                  observations: Sequence[Observation] | None = None, *, optimizer: Sequence[float] | None = None,
                  thermochemistry: ThermochemistryRecord | None = None,
                  holds: Sequence[HydrationHold] | None = None,
                  solver_options: Mapping[str, float] | None = None,
                  calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None) -> Any:
    """Evaluate exact native prediction or coordinate-aware residual derivatives.

    Parameters
    ----------
    model : Mixture, Pure or epcsaft.parameters.Parameters
        Fluid model for one-observation differentiation, or a parameter set
        for coordinate-aware evaluation.
    item : Observation or sequence of Coordinate
        One observation for a model; coordinates for a parameter set.
    observations : sequence of Observation, optional
        Required with a parameter set, in row order.
    optimizer : sequence of float, optional
        Required dimensionless optimizer point for coordinate-aware evaluation.
    thermochemistry : ThermochemistryRecord, optional
        Fixed ideal-gas molar thermochemistry for coordinate evaluation;
        temperature intervals K and standard pressure Pa.
    holds : sequence of HydrationHold, optional
        Dependent Born-diameter constraints for coordinate evaluation.
    solver_options : mapping of str to float, optional
        Native tolerances and work budgets for coordinate evaluation.

    calibration_laws : mapping of str to ReactionLogPolynomial, optional
        Named four-coefficient laws for cell potential rows.

    Returns
    -------
    evaluation : PredictionGradient or ObservationEvaluation
        For a model, prediction derivatives in active-parameter order, with
        observation units per native parameter unit; inspect status/message for
        unavailable derivatives. For a parameter set, gradient is row-major in
        observation order, with physical columns ordered as independent EOS
        targets, held Born diameters, then reaction coordinates. Optimizer columns
        follow coordinate order; optimizer_gradient contains prediction columns
        in observation units, and residual_optimizer_gradient contains
        dimensionless residual columns at unit observation weights. This path
        returns only a completed evaluation; unavailable rows raise ParameterError.

    Raises
    ------
    ParameterError
        Parameters lack coordinates/observations/optimizer, a model receives
        multiple observations, native physical admission fails, or a requested
        coordinate-aware prediction, chart, hold or derivative is unavailable.

    Notes
    -----
    Thermochemistry, holds and solver_options are consumed only by the parameter
    set path. Derivatives follow the same native equations and solved branches
    as prediction (ALG-FIT and ALG-ACTIONS).
    """
    if isinstance(model, Parameters):
        if isinstance(item, Observation) or observations is None or optimizer is None:
            raise ParameterError("coordinate differentiation needs coordinates and observations")
        return _core.evaluate_observations(model._native, item, list(optimizer), list(holds or ()),
                                           list(observations), thermochemistry, solver_options=solver_options,
                                           calibration_laws=dict(calibration_laws or {}))
    if not isinstance(item, Observation):
        raise ParameterError("model differentiation needs one observation")
    return _core.differentiate(model._model, item, dict(calibration_laws or {}))


@overload
def fit(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        weights: Sequence[float] | None = None, controls: FitControls,
        thermochemistry: ThermochemistryRecord | None = None, holds: Sequence[HydrationHold] | None = None,
        checks: Sequence[CheckGroup] | None = None, baseline: Parameters | None = None, singular_vectors: bool | None = None,
        minimax: MinimaxRequest | None = None, uncertainty: MeasurementUncertainty | None = None,
        prediction_rows: Sequence[Observation] | None = None, groups: Sequence[int] | None = None,
        priors: Sequence[GaussianPrior] | None = None,
        calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None) -> FitResult: ...


@overload
def fit(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        weights: Sequence[float] | None = None, controls: FitControls,
        thermochemistry: ThermochemistryRecord | None = None, holds: Sequence[HydrationHold] | None = None,
        checks: Sequence[CheckGroup] | None = None, baseline: Parameters | None = None, singular_vectors: bool | None = None,
        starts: Sequence[Sequence[float]], shared_iterations: int | None = None,
        shared_seconds: float | None = None, minimax: MinimaxRequest | None = None,
        uncertainty: MeasurementUncertainty | None = None,
        prediction_rows: Sequence[Observation] | None = None, groups: Sequence[int] | None = None,
        priors: Sequence[GaussianPrior] | None = None,
        calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None) -> list[FitResult]: ...


@overload
def fit(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        weights: Sequence[float] | None = None, controls: FitControls,
        thermochemistry: ThermochemistryRecord | None = None, holds: Sequence[HydrationHold] | None = None,
        checks: Sequence[CheckGroup] | None = None, baseline: Parameters | None = None,
        starts: Sequence[Sequence[float]] | None = None, groups: Sequence[int],
        bootstrap: tuple[FitResult, Sequence[Sequence[int]], Sequence[float]],
        prediction_rows: Sequence[Observation] | None = None, priors: Sequence[GaussianPrior] | None = None,
        calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None) -> BootstrapResult: ...


def fit(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        weights: Sequence[float] | None = None, controls: FitControls | None = None,
        thermochemistry: ThermochemistryRecord | None = None, holds: Sequence[HydrationHold] | None = None,
        checks: Sequence[CheckGroup] | None = None, baseline: Parameters | None = None, singular_vectors: bool | None = None,
        starts: Sequence[Sequence[float]] | None = None, shared_iterations: int | None = None,
        shared_seconds: float | None = None, minimax: MinimaxRequest | None = None,
        uncertainty: MeasurementUncertainty | None = None,
        prediction_rows: Sequence[Observation] | None = None, groups: Sequence[int] | None = None,
        bootstrap: tuple[FitResult, Sequence[Sequence[int]], Sequence[float]] | None = None,
        priors: Sequence[GaussianPrior] | None = None,
        calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None,
) -> FitResult | list[FitResult] | BootstrapResult:
    """Fit physical parameters with native least squares or declared guarded minimax.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Starting physical parameters in native units.
    coordinates : sequence of Coordinate
        Affine physical-to-dimensionless-optimizer chart and bounds.
    observations : sequence of Observation
        Ordered physical observations and residual definitions.
    weights : sequence of float, optional
        Nonnegative dimensionless least-squares weights; residuals are multiplied
        by their square roots. Omitted/empty means unit weights.
    controls : FitControls
        Required iteration and wall-time (s) budgets and stopping controls.
    thermochemistry : ThermochemistryRecord, optional
        Fixed molar ideal-gas thermal record, interval bounds K and standard Pa.
    holds : sequence of HydrationHold, optional
        Dependent physical constraints solved natively within the chart.
    checks : sequence of CheckGroup, optional
        Declared final physical metrics and limits.
    baseline : epcsaft.parameters.Parameters, optional
        Comparison parameter set for final check groups.
    singular_vectors : bool, optional
        Request native singular vectors; default false.
    starts : sequence of sequence of float, optional
        Dimensionless optimizer starts, attempted in supplied order while shared
        budgets remain. A reaction-enthalpy-shift start is an offset from the declared
        correlation.
    shared_iterations : int, optional
        Positive shared iteration budget; defaults to controls.maximum_iterations.
    shared_seconds : float, optional
        Positive shared wall-time budget in s; defaults to
        controls.maximum_elapsed_time_seconds.
    minimax : MinimaxRequest, optional
        Explicit guarded minimax request instead of ordinary least squares.
    uncertainty : MeasurementUncertainty, optional
        Input/output measurement-error declarations for native reconciliation.
    prediction_rows : sequence of Observation, optional
        Fixed-input predictions at the fitted point, with local parameter
        variance when available. Targets, residual forms and scales are ignored.
    groups : sequence of int, optional
        One experimental-unit label per observation, required for the group
        sandwich and the bootstrap. Zero-weight and stability rows do not
        enter the resampling population. Draw columns follow sorted labels.
    bootstrap : tuple, optional
        A fitted base result from these inputs, the multiplicity table, and
        central range levels. Use ``bootstrap_multiplicities`` to draw a table.
        Each supplied start gets the full controls budget. With no supplied
        starts, every draw begins at the fitted base point. Observable ranges
        propagate parameter variation at fixed inputs.
    calibration_laws : mapping of str to ReactionLogPolynomial, optional
        Named four-coefficient laws for cell potentials. Use reaction coordinates
        A through D to fit their coefficients. Laws are separate from equilibrium reactions.
    priors : sequence of GaussianPrior, optional
        Gaussian blocks on distinct declared base coordinates, with means and
        positive-definite covariances in their physical units. A prior assumes
        absolute observation weighting. It can include coordinate contrasts
        for reporting posterior to prior variance ratios.

    Returns
    -------
    result : FitResult or list of FitResult
        Fitted native parameters, physical/optimizer coordinates, costs,
        diagnostics and any admitted local covariance. Supplied starts return
        one entry per attempted start, in input order; exhausted shared budgets
        leave a shorter list. Inspect stopping and usability before use.

    Raises
    ------
    ParameterError
        The required controls argument is omitted, solver options or shared
        budgets are invalid.

    Notes
    -----
    Native invalid fit declarations can return an unusable result with their
    message; unsupported uncertainty with minimax also returns a refusal.
    All fitting iterations, derivative columns, constraint solves and trial
    failures belong to ALG-FIT. A fitted parameter set is calibration evidence,
    not independent physical validation. Local covariance requires the native
    rank and error-model assumptions; unavailable covariance is not zero.
    """
    if controls is None:
        raise ParameterError("fit requires controls: the iteration and time budgets are scientific inputs (ALG-FIT)")
    if bootstrap is not None and (shared_iterations is not None or shared_seconds is not None):
        raise ParameterError("bootstrap starts use the individual fit controls")
    return logged(
        _core.fit,
        parameters._native, thermochemistry, coordinates, list(observations), list(weights or ()), controls,
        list(holds or ()), list(checks or ()), None if baseline is None else baseline._native, bool(singular_vectors),
        None if starts is None else [list(start) for start in starts], shared_iterations, shared_seconds, minimax, uncertainty,
        () if prediction_rows is None else prediction_rows, () if groups is None else groups, bootstrap,
        () if priors is None else priors, dict(calibration_laws or {}))


def global_fit(
        parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        controls: GlobalFitControls, fit_controls: FitControls, weights: Sequence[float] | None = None,
        thermochemistry: ThermochemistryRecord | None = None, holds: Sequence[HydrationHold] | None = None,
        checks: Sequence[CheckGroup] | None = None, baseline: Parameters | None = None, singular_vectors: bool | None = None,
        minimax: MinimaxRequest | None = None, uncertainty: MeasurementUncertainty | None = None,
        groups: Sequence[int] | None = None, priors: Sequence[GaussianPrior] | None = None,
        calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None,
) -> GlobalFitResult:
    """Screen a bounded fit and polish diverse starts with native least squares.

    Declare all search controls, including ``de=None`` to omit differential
    evolution. The declared fit start is sample zero and the sampler adds
    ``sample_count`` points. Sobol accepts up to 32 optimizer coordinates,
    including any active measured inputs. Every coordinate needs finite
    bounds, and minimax is refused.

    ``fit_controls`` supplies the solver options, workers and loss. Workers
    evaluate independent samples, trials and selected polishes, each on
    one thread. The search controls supply the fixed iteration maximum per polish and the
    wall-time limit for the whole run. The declared start is polished in
    addition to up to ``polish_count`` selections. Exact copies of the
    declared start do not consume a selection. Failed samples retain their
    typed cause. The screen counts value-only calls, including DE trials.
    The polish counter sums the residual and Jacobian evaluations of the
    local fits. A screen evaluation stop still permits polishing.

    ``best`` is the lowest-cost usable local fit found. Its termination is
    retained even when it hits an iteration limit. ``minima`` groups usable
    converged fits within the optimizer-space infinity-norm distance of each
    cluster representative. A time stop may leave a partial run and an
    unestablished declared-start comparison. The search gives no certificate
    of global optimality.
    """
    return logged(
        _core.global_fit, parameters._native, thermochemistry, coordinates, observations,
        () if weights is None else weights, fit_controls, controls, () if holds is None else holds,
        () if checks is None else checks, None if baseline is None else baseline._native, bool(singular_vectors),
        minimax, uncertainty, () if groups is None else groups, () if priors is None else priors,
        dict(calibration_laws or {}))


def pareto(
        parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        objectives: Sequence[Sequence[int]], method: EpsilonConstraint | AugmentedChebyshev,
        controls: FitControls, tolerance: float, shared_iterations: int, shared_seconds: float,
        weights: Sequence[float] | None = None, thermochemistry: ThermochemistryRecord | None = None,
        holds: Sequence[HydrationHold] | None = None, minimax: MinimaxRequest | None = None,
        uncertainty: MeasurementUncertainty | None = None, priors: Sequence[GaussianPrior] | None = None,
        calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None,
) -> ParetoResult:
    """Estimate a local trade-off between disjoint groups of positive-weight rows.

    Supply at least two nonempty groups of zero-based observation indices.
    Each group cost is half the sum of squared weighted residuals. Other
    rows have no objective weight. Robust loss, priors, measurement
    uncertainty, stability rows and minimax are refused.

    Use EpsilonConstraint(primary, levels) with a zero-based primary group
    and levels strictly between zero and one, or AugmentedChebyshev(weights,
    augmentation) with positive weight vectors and nonnegative augmentation.
    Workers may fit anchors concurrently. Sweep points run in order from
    the last evaluated endpoint. Each solve uses the fit controls. The sweep shares an
    iteration budget and the whole run shares the wall time in seconds.

    Inspect stop, the anchor fits and the payoff table before using the local
    ideal and nadir estimates. Each point retains its status, costs and scaled
    optimality diagnostics. The positive tolerance applies to these diagnostics,
    normalized duplicates and improvement on the estimated ideal. Dominance
    uses strict comparisons among usable points. The sweep cannot establish
    global optimality or completeness of the front.
    """
    return logged(
        _core.pareto, parameters._native, thermochemistry, coordinates, observations,
        () if weights is None else weights, controls, () if holds is None else holds, minimax, uncertainty,
        () if priors is None else priors, dict(calibration_laws or {}), objectives, method, tolerance,
        shared_iterations, shared_seconds)


def profile_likelihood(
        parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        base: FitResult, coordinate: int, grid: Sequence[float], thresholds: Sequence[float],
        noise_scale: Literal["known", "estimated"], controls: FitControls, seconds: float,
        point_iterations: Sequence[int] | None = None, weights: Sequence[float] | None = None,
        thermochemistry: ThermochemistryRecord | None = None, holds: Sequence[HydrationHold] | None = None,
        checks: Sequence[CheckGroup] | None = None, baseline: Parameters | None = None, minimax: MinimaxRequest | None = None,
        uncertainty: MeasurementUncertainty | None = None, groups: Sequence[int] | None = None,
        priors: Sequence[GaussianPrior] | None = None, calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None,
) -> ProfileResult:
    """Scan a single declared coordinate through a converged base fit.

    Supply the same fit declarations used for ``base``. The zero-based
    ``coordinate`` indexes the declared coordinates, and ``grid`` is in that
    coordinate's base units (before target coefficients). Grid entries must
    be finite, distinct and within its inclusive bounds. Results retain grid
    and threshold input order. Each side walks outward from the base, using
    the last usable converged fit on that side as the next nuisance start.

    ``thresholds`` are positive objective-difference levels for
    ``delta = 2 * (F_PL - base.final_cost)``. Declare whether the noise scale
    is ``known`` or ``estimated``. A calibrated one-degree-of-freedom chi-square
    profile commonly uses 1.0, 2.705543, 3.841459 or 6.634897. A positive base
    variance factor also yields ``delta_scaled``.

    Workers may scan the two sides concurrently. Within each side, points
    run in outward order. ``seconds`` bounds the whole run. The optional
    ``point_iterations`` supplies one positive maximum per grid entry.
    Otherwise each point gets the iteration maximum in ``controls``.
    Points retain their termination and candidate cost. Unfinished points
    and active stability penalties withhold delta and block interpolation.
    The base is the zero-delta anchor for each side.

    A converged grid point gives a local upper bound on the profiled
    objective. ``lower_minimum_found`` flags a grid fit below the base beyond
    the function tolerance. The interval records describe the first outward
    crossing on each side of the base. See ALG-FIT for calibration conditions.
    """
    if noise_scale == "known":
        scale = _core.ProfileNoiseScale.Known
    elif noise_scale == "estimated":
        scale = _core.ProfileNoiseScale.Estimated
    else:
        raise ParameterError("profile noise_scale must be known or estimated")
    if coordinate < 0:
        raise ParameterError("profile coordinate must be a zero-based declared base coordinate")
    return logged(
        _core.profile_likelihood, parameters._native, thermochemistry, coordinates, observations,
        () if weights is None else weights, controls, base, coordinate, grid, thresholds, scale, seconds,
        () if point_iterations is None else point_iterations, () if holds is None else holds,
        () if checks is None else checks, None if baseline is None else baseline._native, minimax, uncertainty,
        () if groups is None else groups, () if priors is None else priors, dict(calibration_laws or {}))


def log_target_evaluator(
        parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        controls: FitControls, weights: Sequence[float] | None = None,
        thermochemistry: ThermochemistryRecord | None = None, holds: Sequence[HydrationHold] | None = None,
        minimax: MinimaxRequest | None = None, uncertainty: MeasurementUncertainty | None = None,
        priors: Sequence[GaussianPrior] | None = None, calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None,
) -> LogTargetEvaluator:
    """Build a native joint log-target evaluator for one sampler thread.

    Call it with a complete optimizer point, in declared coordinate order
    followed by the active measured inputs. Results carry the target kind, the
    two unnormalized terms, the exact gradient and its base-unit counterpart.
    Inspect the returned status before using a value. Stability and minimax
    are refused. Fit iteration and wall-time budgets do not apply here.
    """
    return logged(
        _core.LogTargetEvaluator, parameters._native, thermochemistry, coordinates, observations,
        () if weights is None else weights, controls, () if holds is None else holds, minimax, uncertainty,
        () if priors is None else priors, dict(calibration_laws or {}))


def score_design(
        parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], *,
        point: Sequence[float], candidates: Sequence[DesignCandidate], controls: FitControls,
        prediction_set: Sequence[DesignCandidate] | None = None, greedy_count: int | None = None,
        weights: Sequence[float] | None = None, thermochemistry: ThermochemistryRecord | None = None,
        holds: Sequence[HydrationHold] | None = None, minimax: MinimaxRequest | None = None,
        uncertainty: MeasurementUncertainty | None = None, priors: Sequence[GaussianPrior] | None = None,
        calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None,
) -> DesignResult:
    """Score independent candidate measurements using local Gaussian information.

    The point uses the same complete optimizer chart as the log target.
    Candidates specify an observation and weight. Set measurement_row for
    candidates linked to a row in the base measurement declaration. Measured
    inputs and covariance couplings are refused for linked candidates.
    G uses the explicit prediction set and requires every row to be available.
    The default prediction set comprises the available candidates.
    Greedy selection adds up to greedy_count rows with replication.

    E is available even for singular bases. D gains are invariant under affine
    changes of the optimizer chart. E and absolute log determinants are chart
    dependent. All scores are local to the declared point.
    """
    return logged(
        _core.score_design, parameters._native, thermochemistry, coordinates, observations,
        () if weights is None else weights, controls, () if holds is None else holds, minimax, uncertainty,
        () if priors is None else priors, dict(calibration_laws or {}), point, candidates, prediction_set, 0 if greedy_count is None else greedy_count)


def fitted_parameters(start: Parameters, result: FitResult) -> Parameters:
    """Associate fitted native values with the starting component and site names.

    Parameters
    ----------
    start : epcsaft.parameters.Parameters
        Source names and, when available, retained unit-bearing document.
    result : FitResult
        Native fit result whose ``parameters`` are to be retained.

    Returns
    -------
    parameters : epcsaft.parameters.Parameters
        Fitted native values with the starting names. A representable source
        document is updated for export; otherwise its precise refusal is stored.

    Notes
    -----
    This function does not require a usable fit result; inspect fit diagnostics
    first. A source document that cannot express the fitted values does not
    invalidate the native parameter set. Subsequent ASL export raises the stored
    cause. No absent source document is invented.
    """
    fitted = Parameters(result.parameters, start.component_ids, start.site_ids)
    fitted._source = start._source
    fitted._document_refusal = start._document_refusal
    if start._document is not None:
        try:
            fitted._document = _core.fitted_document(start._document, result.parameters)
        except ValueError as refusal:  # the fit stays usable; the ASL record builders raise this cause
            fitted._document_refusal = f"the start document cannot represent the fit: {refusal}"
    return fitted


def electrolyte(parameters: Parameters, kind: str, T: float, P: float, x: Mapping[str, float], *,
                ions: tuple[str, str], stoichiometry: tuple[int, int], molality: float,
                species: str | None = None, reference: Mapping[str, float] | None = None,
                solute_molalities: Mapping[str, float] | None = None,
                observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare a liquid electrolyte or single-ion-energy observation.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Names and order for compositions and ions.
    kind : str
        ``mean_ionic_activity_coefficient`` (dimensionless molality scale),
        ``osmotic_coefficient`` (dimensionless), ``solvation_gibbs_energy``
        or ``transfer_gibbs_energy`` (J/mol of the selected ion), or
        ``bulk_relative_permittivity`` (dimensionless).
    T : float
        Temperature in K.
    P : float
        Pressure in Pa.
    x : mapping of str to float
        Dimensionless mole fractions: full composition for bulk permittivity,
        solvent-only composition for the ionic reference/activity path;
        missing components are zero.
    ions : tuple of str
        Two formula-ion identifiers, in declared ion order.
    stoichiometry : tuple of int
        Positive dimensionless formula counts in ion order.
    molality : float
        Formula molality in mol/kg solvent. With full solute molalities, use
        total selected cation molality divided by its formula count.
    species : str, optional
        Selected ion for a single-ion energy observation.
    reference : mapping of str to float, optional
        Dimensionless second solvent-reference composition for transfer energy;
        for bulk permittivity, a second full composition requests the relative
        permittivity at x divided by the relative permittivity at reference.
    solute_molalities : mapping of str to float, optional
        Full liquid composition in mol of each solute per kg of solvent, for
        ``mean_ionic_activity_coefficient``. Omitted species are zero. Include
        all counterions and background solutes, and set x to the pure neutral
        reference solvent. The result is the selected formula's molal γ±.
    observed : float
        Value in the unit selected by kind.
    form : {'difference', 'log_ratio'}
        Difference divided by scale or natural ln(prediction/observed).
    scale : float, optional
        Required scale in observed units for difference residuals; absent for
        log-ratio residuals.

    Returns
    -------
    observation : Observation
        Liquid-branch native declaration with named indices resolved.

    Raises
    ------
    ParameterError
        Kind/species/reference names are unknown, or residual/scale declarations
        conflict. Native physical admission is deferred to prediction/fitting.

    Notes
    -----
    Single-ion energies use RT times natural ln(phi) at infinite dilution or
    its transfer difference. They retain the declared single-ion convention
    (ALG-REFERENCE and ALG-FIT).
    """
    if kind not in _ELECTROLYTE_KINDS:
        raise ParameterError(f"unknown electrolyte observation {kind}; expected one of {', '.join(_ELECTROLYTE_KINDS)}")
    result = _pressure_closed(parameters, _ELECTROLYTE_KINDS[kind], T, P, x, "liquid", observed, form, scale, False)
    result.ion_indices = (_index(parameters.component_ids, ions[0], "ion"), _index(parameters.component_ids, ions[1], "ion"))
    result.stoichiometry, result.molality = stoichiometry, si(molality, "mol/kg", "molality")
    result.species = [] if species is None else [_index(parameters.component_ids, species, "ion")]
    for field, mapping, label in (
        ("reference_composition", reference, "reference component"),
        ("finite_solute_molalities", solute_molalities, "solute"),
    ):
        if mapping is not None:
            setattr(result, field, _composition(parameters, mapping, label, "mol/kg" if field == "finite_solute_molalities" else ""))
    return result


def mixture_osmotic_coefficient(parameters: Parameters, T: float, P: float, x: Mapping[str, float], *,
                                observed: float, scale: float) -> Observation:
    """Declare the practical osmotic coefficient of a full liquid composition.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Component order and solvent molar mass in kg/mol.
    T : float
        Temperature in K.
    P : float
        Pressure in Pa.
    x : mapping of str to float
        Full electroneutral dimensionless mole fractions with one solvent;
        omitted species are zero.
    observed : float
        Dimensionless practical osmotic coefficient.
    scale : float
        Positive dimensionless difference-residual scale.

    Returns
    -------
    observation : Observation
        Liquid observation with residual ``(Phi-observed)/scale``.

    Raises
    ------
    ParameterError
        Unknown species; native prediction checks the physical declaration.

    Notes
    -----
    Native evaluation uses ``Phi = -ln(a_w)/(M_w*sum_j m_j)`` with natural
    logarithm, solvent molar mass M_w in kg/mol and individual solute-species
    molalities m_j in mol/kg solvent. This is a full-composition observation,
    not a single formula-ion dilution path (ALG-REFERENCE).
    """
    return _pressure_closed(parameters, ObservationKind.MixtureOsmoticCoefficient, T, P, x, "liquid", observed, "difference", scale, False)


def hydration_hold(reference: Observation, *, bracket: tuple[float, float], energy_tolerance: float,
                   diameter_tolerance: float, maximum_iterations: int) -> HydrationHold:
    """Declare an infinite-dilution energy constraint with dependent Born diameter.

    Parameters
    ----------
    reference : Observation
        Single-ion reference energy target in J/mol, at declared T (K), P (Pa)
        and solvent composition.
    bracket : tuple of float
        Lower and upper dependent Born diameters in native Å.
    energy_tolerance : float
        Positive energy-residual tolerance in J/mol.
    diameter_tolerance : float
        Positive diameter-bracket tolerance in Å.
    maximum_iterations : int
        Native constraint-solve iteration budget.

    Returns
    -------
    hold : HydrationHold
        Native declaration for ``H = RT*ln(phi_i at infinite dilution)-target``;
        H has units J/mol. No constraint solve occurs here.

    Notes
    -----
    Native coordinate evaluation owns the bracket solve and implicit exact
    chart derivative. Invalid or unresolved holds retain their causes (ALG-FIT).
    """
    result = HydrationHold()
    result.reference = reference
    result.lower, result.upper = values(bracket, "angstrom", "bracket")
    result.energy_tolerance = si(energy_tolerance, "J/mol", "energy_tolerance")
    result.diameter_tolerance = si(diameter_tolerance, "angstrom", "diameter_tolerance")
    result.maximum_iterations = maximum_iterations
    return result


def evaluate_coordinates(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, optimizer: Sequence[float],
                         holds: Sequence[HydrationHold], thermochemistry: ThermochemistryRecord | None = None,
                         solver_options: Mapping[str, float] | None = None) -> EvaluatedCoordinates:
    """Evaluate the physical parameter chart and its exact native derivative.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Starting native physical parameter set.
    coordinates : sequence of Coordinate
        Ordered affine coordinates and physical bounds.
    optimizer : sequence of float
        Dimensionless optimizer point in coordinate order.
    holds : sequence of HydrationHold
        Dependent Born-diameter constraints; empty means none.
    thermochemistry : ThermochemistryRecord, optional
        Fixed ideal-gas molar thermochemistry with intervals in K and standard Pa.
    solver_options : mapping of str to float, optional
        Native solver tolerances and work limits.

    Returns
    -------
    evaluation : EvaluatedCoordinates
        Completed physical chart values in native parameter units and exact D
        columns per dimensionless optimizer increment, including dependent holds.
        No unavailable chart or derivative record is returned.

    Raises
    ------
    ParameterError
        The chart, optimizer dimensions, bounds or hold declarations are invalid,
        or a hold reference/action is unavailable, its root is not bracketed,
        its derivative is singular, or its iteration budget is exhausted (ALG-FIT).
    """
    chart = coordinates if isinstance(coordinates, CoordinateSet) else CoordinateSet(list(coordinates))
    return _core.evaluate_coordinates(parameters._native, chart, list(optimizer), list(holds), thermochemistry, solver_options)


def evaluate_checks(parameters: Parameters, observations: Sequence[Observation], checks: Sequence[CheckGroup],
                    baseline: Parameters | None = None, solver_options: Mapping[str, float] | None = None, *,
                    calibration_laws: Mapping[str, ReactionLogPolynomial] | None = None) -> list[CheckResult]:
    """Evaluate unweighted final physical metrics on stored parameters.

    Parameters
    ----------
    parameters : epcsaft.parameters.Parameters
        Physical parameter values to check.
    observations : sequence of Observation
        Observation declarations used by each check group's row indices.
    checks : sequence of CheckGroup
        Native metric groups and admitted limits; units follow each named
        physical metric or its dimensionless relative/log definition.
    baseline : epcsaft.parameters.Parameters, optional
        Comparison physical parameter set for baseline checks.
    solver_options : mapping of str to float, optional
        Native solver tolerances and work budgets.

    calibration_laws : mapping of str to ReactionLogPolynomial, optional
        Named four-coefficient laws for cell potential rows.

    Returns
    -------
    results : list of CheckResult
        Unweighted metrics and check diagnostics in check-group order, retaining
        unavailable observations and their causes.

    Raises
    ------
    ParameterError
        Native observations, groups or baseline requirements are inadmissible.

    Notes
    -----
    No hydration holds are re-solved. These metrics evaluate stored physical
    parameters, separately from weighted fit objectives (ALG-FIT).
    """
    return _core.evaluate_checks(parameters._native, list(observations), list(checks), None if baseline is None else baseline._native,
                                 solver_options, dict(calibration_laws or {}))


def saturation_pressure_observation(parameters: Parameters, *, component: str, T: float,
                                    observed: float, form: str, scale: float | None = None) -> Observation:
    """Declare pure saturation pressure (Pa) at T (K), seeded by observed pressure.

    The one-mol feed has liquid L and incipient vapor V pinned to zero.
    Select a single component in parameters. Residual form is explicit:
    log_ratio has no scale; difference requires a positive scale in Pa.
    Native observation admission and fitting remain unchanged.
    """
    if parameters.component_ids != (component,):
        raise ParameterError(f"saturation_pressure_observation requires only component {component!r}; select pure parameters")
    observed = si(observed, "Pa", "observed")
    problem = Problem(T=T, P=Free(observed), feed=Amounts({component: 1.0}),
                      phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))])
    return observation(parameters, "pressure", problem, observed=observed, form=form, scale=scale)


def stability(parameters: Parameters, problem: Problem, *, scale: float,
              options: StabilityOptions | None = None, pressure_reference: Problem | None = None,
              pressure_ratio: float | None = None) -> Observation:
    """Declare a dimensionless Full-search stability requirement (ALG-STABILITY/ALG-FIT).

    The target is zero in Difference form; scale is positive and dimensionless,
    and fit supplies a positive penalty weight. Options must request Full
    optimized trials. A pressure reference prescribes P = pressure_ratio * P*;
    both parent and reference are native equilibrium declarations. Failed or
    unresolved searches supply no stable zero. A finite penalty is no global
    stability certificate and can leave a resolved witness at the endpoint.
    """
    result = _set_fields(Observation(), kind=ObservationKind.Stability, problem=problem._native(parameters), scale=si(scale, "", "scale"),
                         stability_options=StabilityOptions() if options is None else options,
                         pressure_reference=None if pressure_reference is None else pressure_reference._native(parameters))
    if pressure_ratio is not None:
        result.pressure_ratio = si(pressure_ratio, "", "pressure_ratio")
    return result
