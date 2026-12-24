"""Construct native Helmholtz fluid models and request state properties.

Temperatures use K, pressure Pa, molar density mol/m³ and mole fractions a
dimensionless molar basis. Total caloric state properties are molar and
require explicit ideal-gas thermochemistry; residual properties retain their
native reference. Exact physical directional actions follow ALG-ACTIONS.
Parameter names and array order come from ``Parameters``.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, Self

from . import _core
from ._state_inputs import (
    ThermodynamicFactor as ThermodynamicFactor,
    _StateInputs, _branch as _branch, DensityActionDirection as DensityActionDirection,
    ParameterActionDirection as ParameterActionDirection, PressureActionDirection as PressureActionDirection,
)
from ._units import si, values
from .packet_lookup import _named_parameters
from .parameters import Parameters, _record_document
from .reference import Reference as Reference

if TYPE_CHECKING:
    from .equilibrium import Problem

ChargeFormFactor = _core.ChargeFormFactor
SolventActivity = _core.SolventActivity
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
IdealOscillatorSum = _core.IdealOscillatorSum
IdealScaledPolynomial = _core.IdealScaledPolynomial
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
PropertyActionDiagnostics = _core.PropertyActionDiagnostics
PropertyActionResult = _core.PropertyActionResult
PropertyActionBatch = _core.PropertyActionBatch
DenseDensityActions = _core.DenseDensityActions
DensePressureActions = _core.DensePressureActions
ParameterError = _core.ParameterError
EosError = _core.EosError
DensityStructureError = _core.DensityStructureError


def property_asl_record(model: Mixture, require_phase_identity: bool | None = None, solids: Sequence[_core.SolidSpec] | None = None,
                        neutral_reference: _core.NeutralReferenceDeclaration | None = None, solvent: str | None = None) -> str:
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
    solvent : str or None
        Engine component ID of the neutral liquid solvent, independent of the solid reference.

    Returns
    -------
    str
        Native record string containing the parameter, thermochemistry and solid declarations.

    Raises
    ------
    ValueError
        The parameters lack a usable document or the solvent does not identify a neutral component.

    Notes
    -----
    Serialization supplies no state prediction. The native ASL adapter owns subsequent values and exact derivatives.
    """
    return _core.property_asl_record(_record_document(model.parameters), model._model, bool(require_phase_identity), solids or (),
                                     neutral_reference, solvent)



def phase_margin_asl_record(
    model: Mixture, *, parent: str | _core.PhaseKind, trial: str | _core.PhaseKind,
    composition: Mapping[str, float] | Sequence[float],
) -> str:
    """Declare one stationary trial on the frozen parent plane for ASL.

    Supply liquid or vapor for each phase. A mapping declares the neutral
    support with positive starting amounts. In a full component-order
    sequence, zero omits a component. The margin concerns this support and
    basin alone. Pass T (K), P (Pa), parent weights, active parameter values,
    this record and selector "0" (margin) or "1" through "C" (trial fractions).
    """
    def kind(value: str | _core.PhaseKind) -> _core.PhaseKind:
        if isinstance(value, _core.PhaseKind):
            return value
        if value in ("liquid", "vapor"):
            return _core.PhaseKind.Liquid if value == "liquid" else _core.PhaseKind.Vapor
        raise ParameterError("expected liquid or vapor for phase margin")

    if not isinstance(model, Mixture):
        raise TypeError("expected Mixture or Pure for phase margin")
    ids = model.component_ids
    if isinstance(composition, Mapping):
        if unknown := set(composition).difference(ids):
            raise ParameterError(f"unknown phase margin components {unknown}")
        support = [i for i, name in enumerate(ids) if name in composition]
        amounts = [composition[ids[i]] for i in support]
    else:
        if isinstance(composition, (str, bytes)) or len(composition) != len(ids):
            raise ParameterError("expected a full component-order starting composition")
        support = [i for i, amount in enumerate(composition) if amount != 0]
        amounts = [composition[i] for i in support]
    return _core.phase_margin_asl_record(_record_document(model.parameters), model._model, kind(parent),
                                         kind(trial), support, amounts)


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
        document, model._model, values(solvent_fractions, "", "solvent_fractions"), indices, stoichiometry,
    )


def solid_calorics(intervals: Sequence[Mapping[str, Any]], source_pressure: float) -> list[_core.IdealInterval]:
    """Map a source Shomate solid record to the native caloric intervals."""
    result = []
    source_pressure = si(source_pressure, "Pa", "source_pressure")
    for i, item in enumerate(intervals):
        if item["form"] != "shomate":
            raise ValueError("expected Shomate solid calorics")
        coefficients = item["coefficients"]
        form = _core.IdealShomate(coefficients, coefficients[-1] * 1000.0)
        result.append(_core.IdealInterval(si(item["lower_K"], "K", "lower_K"), si(item["upper_K"], "K", "upper_K"), True, i == len(intervals) - 1,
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
        """Read source thermochemistry with explicit pressure and interval data.

        Parameters
        ----------
        path : str or pathlib.Path
            Version 1 JSON file. ``nasa-glenn-nasa9-records`` uses coefficient
            order ``a1 a2 a3 a4 a5 a6 a7 b1 b2`` and a source gas constant
            in J/(mol K). ``ideal-gas-cp-polynomial-records`` uses dimensional
            molar Cp coefficients in ascending powers of T minus the reference
            temperature. "ideal-gas-cp-correlation-records" declares each
            interval's "planck-einstein" or "wilhoit-rmg" form, endpoint
            ownership and thermal anchors. See IdealOscillatorSum and
            IdealScaledPolynomial for coefficient order. Interval bounds use K
            and standard pressure Pa.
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
        version = document.get("schema_version")
        if isinstance(version, bool) or version != 1:
            raise ParameterError("unsupported thermochemistry packet form or version")
        form = (document.get("schema"), version, document.get("coefficient_order"))
        polynomial = form == ("ideal-gas-cp-polynomial-records", 1, "ascending-centred-powers")
        correlations = form == ("ideal-gas-cp-correlation-records", 1, None)
        nasa9 = form == ("nasa-glenn-nasa9-records", 1, "a1 a2 a3 a4 a5 a6 a7 b1 b2".split())
        if not (polynomial or correlations or nasa9):
            raise ParameterError("unsupported thermochemistry packet form or version")

        def number(value: Any, label: str) -> float:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ParameterError(f"expected numeric {label}")
            return float(value)

        p0, species = number(document["standard_pressure_Pa"], "standard_pressure_Pa"), document["species"]
        self.species_ids: tuple[str, ...] = tuple(item["species_id"] for item in species)
        if correlations and (not species or any(not isinstance(key, str) or not key for key in self.species_ids)):
            raise ParameterError("expected named thermochemistry species")
        if len(set(self.species_ids)) != len(self.species_ids):
            raise ParameterError("duplicate thermochemistry species")

        def interval(item: Any, last: bool) -> IdealInterval:
            raw_coefficients = item["coefficients"]
            if not isinstance(raw_coefficients, list):
                raise ParameterError("expected an ideal coefficient array")
            coefficients = [number(c, "coefficient") for c in raw_coefficients]
            cp: _core.IdealForm
            if nasa9:
                lower_inclusive, upper_inclusive = True, last
                cp = IdealNASA9(coefficients)
            else:
                anchors = (
                    number(item["reference_temperature_K"], "reference_temperature_K"),
                    number(item["reference_enthalpy_J_per_mol"], "reference_enthalpy_J_per_mol"),
                    number(item["reference_entropy_J_per_mol_K"], "reference_entropy_J_per_mol_K"),
                )
                if polynomial:
                    lower_inclusive, upper_inclusive = False, False
                    cp = IdealPolynomial(coefficients, *anchors)
                else:
                    lower_inclusive, upper_inclusive = item["lower_inclusive"], item["upper_inclusive"]
                    if not isinstance(lower_inclusive, bool) or not isinstance(upper_inclusive, bool):
                        raise ParameterError("expected boolean interval ownership")
                    if item["form"] == "planck-einstein":
                        cp = IdealOscillatorSum(coefficients, *anchors)
                    elif item["form"] == "wilhoit-rmg":
                        if len(coefficients) != 7:
                            raise ParameterError("wilhoit-rmg requires seven coefficients")
                        cp = IdealScaledPolynomial(coefficients, *anchors)
                    else:
                        raise ParameterError(f"unsupported ideal correlation {item['form']}")
            return IdealInterval(number(item["lower_K"], "lower_K"), number(item["upper_K"], "upper_K"),
                                 lower_inclusive, upper_inclusive, IdealCorrelation(cp, p0))

        groups = [[item] if polynomial else sorted(item["intervals"], key=lambda row: number(row["lower_K"], "lower_K"))
                  for item in species]
        if correlations and not all(groups):
            raise ParameterError("missing ideal intervals")
        bases = {"Declared": CaloricBasis.Declared, "Formation": CaloricBasis.Formation, "NonFormation": CaloricBasis.NonFormation}
        references = []
        for item in species:
            metadata = item.get("formation_reference")
            references.append(None if metadata is None else FormationReference(
                bases[metadata.get("enthalpy_basis", "Declared")],
                bases[metadata.get("entropy_basis", "Declared")],
                metadata["reference_state"], number(metadata["reference_temperature_K"], "reference_temperature_K"),
                None if metadata.get("enthalpy_offset_J_per_mol") is None else number(metadata["enthalpy_offset_J_per_mol"], "enthalpy_offset_J_per_mol"),
                None if metadata.get("entropy_offset_J_per_mol_K") is None else number(metadata["entropy_offset_J_per_mol_K"], "entropy_offset_J_per_mol_K"),
            ))
        record = ThermochemistryRecord(
            p0, [[interval(item, item is group[-1]) for item in group] for group in groups],
            references if any(ref is not None for ref in references) else [],
        )
        if correlations:
            _core.validate_thermochemistry(record, len(species))
        elif nasa9:
            record = _core.prepare_thermochemistry(record, number(document["gas_constant_J_per_mol_K"], "gas_constant_J_per_mol_K"))
        self._record = record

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


class Mixture(_StateInputs):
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

    __slots__ = ("_ionic_reference_document", "_model", "component_ids", "packet_provenance", "parameters", "site_ids")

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
        self.packet_provenance: tuple[dict[str, Any], ...] = ()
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

    @classmethod
    def from_names(
        cls, names: Sequence[str], *, packet: str | Sequence[str], root: str | Path | None = None,
        k_ij: Mapping[tuple[str, str], float] | None = None, l_ij: Mapping[tuple[str, str], float] | None = None,
        thermochemistry: ThermochemistryRecord | None = None, active_parameters: Sequence[ActiveParameter] | None = None,
        solver_options: Mapping[str, float] | None = None,
    ) -> Self:
        """Resolve exact identifiers in one packet/version or one version per name.

        Supply pair overrides by resolved component ID. The model's
        packet_provenance retains source records, domains and lock fingerprints.
        """
        parameters, provenance = _named_parameters(names, packet, root, k_ij, l_ij)
        model = cls(parameters, thermochemistry=thermochemistry, active_parameters=active_parameters, solver_options=solver_options)
        model.packet_provenance = provenance
        return model

    @property
    def active_parameter_values(self) -> list[float]:
        """Active parameter values in active order, each in its family's native unit."""
        return self._model.active_parameter_values

    def charge_form_factor(self, k: float, *, rho: float, x: Mapping[str, float] | Sequence[float],
                           order: int | None = None) -> ChargeFormFactor:
        """Return component omega and Q (e²/Å³) at k (Å⁻¹) and rho (mol/m³).

        The default order is zero. Derivative lists hold actual k derivatives
        in increasing order, starting at one, through at most order three.
        """
        return self._model.charge_form_factor(k, si(rho, "mol/m**3", "rho"), self._composition(x),
                                              0 if order is None else order)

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

    @classmethod
    def from_name(
        cls, name: str, *, packet: str, root: str | Path | None = None,
        thermochemistry: ThermochemistryRecord | None = None, active_parameters: Sequence[ActiveParameter] | None = None,
        solver_options: Mapping[str, float] | None = None,
    ) -> Self:
        """Resolve one exact identifier in an explicit packet/version as in Mixture.from_names."""
        return cls.from_names([name], packet=packet, root=root, thermochemistry=thermochemistry,
                              active_parameters=active_parameters, solver_options=solver_options)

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
        return _core.density_pathology_report(self._model, values(temperature_nodes, "K", "temperature_nodes"), si(P, "Pa", "P"),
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
        return _core.build_superancillary(self._model, si(T_min, "K", "T_min"), si(T_max, "K", "T_max"), tolerance)
