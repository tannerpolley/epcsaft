"""Native thermodynamic declarations and results.

Notes
-----
All component indices are zero based in declared component_ids order. Molar
quantities use mol as their amount basis; mass-based inputs name their solvent
or mixture basis explicitly. Arrays are ordinary Python sequences.

Every native enum provides name (the symbolic string) and value (the native
integer code). These introspection properties have no physical unit. Individual
enum declarations link here rather than duplicating this convention.
"""
from pathlib import Path as _Path
from .equilibrium.problem import Phase as _Phase
from typing import Any, Mapping, Optional, Self, Sequence, TypeAlias, Union, overload

from numpy import float64
from numpy.typing import NDArray

__backend__: str
__version__: str
GAS_CONSTANT_J_PER_MOL_K: float
"""Molar gas constant in J/(mol K), fixed by the native physical_constants owner."""
IDEAL_MOLE_FRACTION_STANDARD_STATE_ID: str
IDEAL_MOLARITY_STANDARD_STATE_ID: str
EOS_STANDARD_STATE_ID: str
"""Native reaction activity identity: (rho*x/(1 mol/m^3))*exp(mu_res/(RT)), dimensionless."""

class ParameterError(ValueError):
    """A parameter value, unit, shape or declaration is inadmissible."""
    ...
class EosError(RuntimeError):
    """A native thermodynamic evaluation cannot supply the requested result."""
    ...
class IonicReferenceBackground(ParameterError):
    pass

class DensityStructureError(EosError):
    """The density search cannot establish the requested root structure.

    Notes
    -----
    A failed or incomplete scan is not evidence of a unique stable root. See ALG-DENSITY in engine/docs/science/algorithms.md.
    """
    ...
    record: Optional[Convergence]
    """Final native refusal, or None when unmeasured."""
    first_numerical_failure: Optional[Convergence]
    """Earlier native refusal, when retained separately from final convergence."""


class ConvergenceError(EosError):
    """A native iterative calculation stops without an admitted result.

    Notes
    -----
    The exception message retains the residual, stopping criterion and available convergence diagnostics.
    """
    ...
    record: Convergence
    """Final native refusal, or None when unmeasured."""
    first_numerical_failure: Optional[Convergence]
    """Earlier native refusal, when retained separately from final convergence."""


class DeclarationError(ParameterError):
    """A required physical declaration is absent or inadmissible."""
    ...
    record: Optional[Convergence]
    """Final native refusal, or None when unmeasured."""
    first_numerical_failure: Optional[Convergence]
    """Earlier native refusal, when retained separately from final convergence."""


class Stop:
    """Reason an iterative calculation stopped.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    converged: Stop
    """Residual meets the requested criterion."""
    converged_to_floor: Stop
    """Residual meets the estimated numerical floor criterion; the requested tolerance need not be
    met.
    """
    stalled: Stop
    """Residual contraction does not support further progress, or Ipopt stopped with the named return in cause."""
    budget_exhausted: Stop
    """An iteration, evaluation or elapsed-time limit was reached."""
    left_domain: Stop
    """The calculation left its admitted physical or numerical domain."""
    singular: Stop
    """A required linear system is singular."""
    infeasible: Stop
    """The declared constraints could not be satisfied by this calculation; no global infeasibility
    proof is implied.
    """
    nonfinite: Stop
    """A required value or diagnostic is nonfinite."""

    ill_conditioned: Stop

class WorkLimit:
    none: WorkLimit
    deadline: WorkLimit
    iterations: WorkLimit
    attempt_iterations: WorkLimit
    evaluations: WorkLimit
    hessian_calls: WorkLimit
    attempts: WorkLimit
    recovery_path: WorkLimit


class Category:
    """Provenance category of a numerical criterion.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    ThermodynamicConstraint: Category
    """A constraint imposed by the thermodynamic formulation."""
    AlgorithmTolerance: Category
    """An algorithmic stopping or admission tolerance."""

class Tolerance:
    """Named immutable numerical criterion and its source."""
    name: str
    """Policy identifier, not a physical quantity."""
    value: float
    """Criterion magnitude in the residual's units or dimensionless normalization; no common unit
    applies to all policies.
    """
    category: Category
    """Whether the criterion expresses a thermodynamic constraint or an algorithm tolerance."""
    source: str
    """Source citation or derivation identifying the criterion."""
    factor: float
    """Declared amplification factor, dimensionless."""
    upstream: Optional[Tolerance]
    """Parent criterion from which this value derives, or None for an independent criterion."""

def provenance() -> tuple[_Path, str] | tuple[str, bool] | tuple[str, str]: ...

def tolerances() -> list[Tolerance]:
    """Read immutable source defaults for numerical policies.

    Returns
    -------
    list[Tolerance]
        List of Tolerance records in native policy order; effective caller settings are reported by each result.solver_options.
    """
    ...

class Convergence:
    """Residual and work evidence for one iterative calculation."""
    residual: float
    """Final residual magnitude in the producing calculation's units or normalization."""
    criterion: Optional[Tolerance]
    """Effective requested tolerance, or None when no criterion is attached."""
    floor: Optional[float]
    """Estimated attainable residual floor in residual units, or None when not estimated."""
    amplification: Optional[float]
    """Estimated dimensionless numerical error amplification, or None when not estimated."""
    contraction: Optional[float]
    """Dimensionless geometric residual contraction per iteration, or None without sufficient
    history.
    """
    iterations: int
    """Number of iterations performed, a count."""
    evaluations: int
    """Number of evaluations performed, a count; its scope is the producing calculation."""
    limit: WorkLimit
    stop: Stop
    """Stopping reason; convergence to a floor is distinct from meeting the requested tolerance."""
    @property
    def residual_over_criterion(self) -> Optional[float]:
        """Read the final residual relative to the requested criterion.

        Returns
        -------
        Optional[float]
            Dimensionless residual/criterion.value, or None without an attached criterion.
        """
        ...
    @property
    def residual_over_floor(self) -> Optional[float]:
        """Read the final residual relative to the estimated floor.

        Returns
        -------
        Optional[float]
            Dimensionless residual/floor, or None without an estimated floor.
        """
        ...

    cause: str
    """Producing operation and actual refused operands; empty without an observation."""

    rank: Optional[NumericalRank]
    """Rank in the named matrix basis, or None without a factor observation."""

    backward_error: Optional[float]
    """Dimensionless measured linear backward error, or None when unavailable."""


class Event:
    """One named numerical probe within a captured span."""
    name: str
    """Probe identifier supplied by the native producer."""
    span: int
    """Zero-based index into Trace.spans identifying the parent span."""
    iteration: int
    """Producer's iteration counter; zero may denote an uniterated probe."""
    values: list[float]
    """Probe values in producer-defined order and units; there is no common physical basis for
    different event names.
    """
    reason: str
    """Producer's explanation, possibly empty."""

class Span:
    """Timing and convergence of one captured native operation."""
    name: str
    """Native operation identifier."""
    parent: Optional[int]
    """Zero-based parent index in Trace.spans, or None for a root span."""
    convergence: Optional[Convergence]
    """Attached convergence evidence, or None if this operation did not attach a record."""
    wall_us: float
    """Elapsed wall time in microseconds."""

class Trace:
    """Ordered native timing spans and numerical probes."""
    spans: list[Span]
    """Spans in creation order; parent indices refer to this list."""
    events: list[Event]
    """Events in observation order; span indices refer to spans."""
    current: Optional[int]
    """Currently active span index, or None when no span is open."""
    incomplete: bool
    """True if opening the requested Ipopt log failed; diagnostic allocation failure propagates normally."""

    ipopt_log_error: str
    """Opening error for the requested Ipopt destination; empty without an error."""

class Capture:
    """Capture native numerical traces in a context manager.

    Notes
    -----
    Capture observes calculations without changing their stopping criteria. Detailed probes are enabled by diagnostics; exceptions from the enclosed calculation are not suppressed.
    """
    def __init__(self, diagnostics: bool = False, ipopt_log: str = "", ipopt_print_level: int = 12) -> None:
        """Initialize Capture from the declared inputs.

        Parameters
        ----------
        diagnostics : bool
            Enable detailed numerical probes in addition to operation spans.
        ipopt_log : str
            Optional absolute destination for the original calculation's sequential Ipopt log.
        ipopt_print_level : int
            Ipopt journal level of every category in that log; J_MAIN is capped at 5.

        Returns
        -------
        None
            None.
        """
        ...
    trace: Optional[Trace]
    """Completed trace, or None until the context closes."""
    spans: list[Span]
    """Completed trace spans; access before closure raises RuntimeError."""
    events: list[Event]
    """Completed trace events; access before closure raises RuntimeError."""
    def __enter__(self) -> Capture:
        """Begin recording native operations.

        Returns
        -------
        Capture
            This capture instance; its completed trace is unavailable until closure.
        """
        ...
    def __exit__(self, exc_type: object, exc_value: object, traceback: object) -> bool:
        """Close capture and retain the recorded trace.

        Parameters
        ----------
        exc_type : object
            Exception type supplied by the context-manager protocol, or None.
        exc_value : object
            Exception instance supplied by the protocol, or None.
        traceback : object
            Exception traceback supplied by the protocol, or None.

        Returns
        -------
        bool
            False, so an enclosed exception is propagated.
        """
        ...

class DomainQuantity:
    """Composition quantity; enum name and value follow the module convention."""
    SoluteMolality: DomainQuantity
    IonicStrength: DomainQuantity
    Temperature: DomainQuantity
    Pressure: DomainQuantity
    IonMoleFraction: DomainQuantity

class DomainLimit:
    """Strict comparison direction; enum name and value follow the module convention."""
    Minimum: DomainLimit
    Maximum: DomainLimit

class DomainBound:
    """One declared parameter domain bound, indexed in native component order."""
    def __init__(self, packet: str, domain_id: str, solute: str, unit: str, quantity: DomainQuantity,
                 limit: DomainLimit, solvent: int, solutes: Sequence[int], bound: float) -> None: ...

class DomainBounds:
    """Admitted bounds retained in their native units."""

def admit_domains(parameters: Parameters, bounds: Sequence[DomainBound]) -> DomainBounds:
    """Admit indexed declarations and their units without evaluating a phase."""
    ...
class OutsideDomain:
    """One exceeded parameter domain bound in SI units."""
    variable: str
    value: float
    bound: float
    side: str
    packet: str
    domain_id: str
    unit: str
    solute: str
    row: int
    phase: int

def outside_domains(parameters: Parameters, bounds: DomainBounds | None, x: Sequence[float],
                    temperature: float | None = None, pressure: float | None = None) -> list[OutsideDomain]:
    """Report the declared bounds exceeded by a phase."""

class ParameterEntry:
    """One source-identified parameter magnitude and declared unit."""
    identity: str
    """Source identity used to identify this entry in diagnostics."""
    field: str
    """Native parameter field name; it selects the required index arity and unit."""
    index: list[int]
    """Zero-based component or site indices in document order; scalar fields use an empty list."""
    magnitude: float
    """Declared value in unit; native construction performs the admitted conversion."""
    unit: str
    """Explicit unit string accepted for field, such as angstrom, kelvin or dimensionless."""
    def __init__(self) -> None:
        """Initialize ParameterEntry from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class DipoleChainPolicy:
    """Admission of long dipoles under the mixed DD cap."""
    CapMixedAtTwo: DipoleChainPolicy
    RequireAtMostTwo: DipoleChainPolicy

class PolarFamily:
    """Residual multipole contributions."""
    None_: PolarFamily
    DipoleDipole: PolarFamily
    QuadrupoleQuadrupole: PolarFamily
    DipoleQuadrupole: PolarFamily

class ParameterDocument:
    """Ordered component, site, model-choice and coefficient declarations.

    Notes
    -----
    build_parameters owns admission; an omitted required coefficient is not inferred from an application name.
    """
    def eos_fingerprint(self) -> str: ...
    component_ids: list[str]
    """Component identities in the order used by all component arrays, length n."""
    site_ids: list[str]
    """``component_id/site_id`` for each association site, length s, or empty; names sites in messages."""
    site_component: list[int]
    """Owning component index for each association site, length s."""
    site_multiplicity: list[int]
    """Positive count of equivalent sites for each site type, length s."""
    base_choice: str
    """Declared base Helmholtz model identifier."""
    association_choice: str
    association_volume_scale: str | None
    """Declared association model identifier."""
    electrolyte_choice: str
    """Declared electrolyte contribution identifier."""
    ionic_dispersion_choice: str
    """Declared ionic dispersion rule identifier."""
    permittivity_choice: str
    """Declared bulk relative-permittivity model identifier."""
    polar_choice: str
    """Declared polar contribution identifier."""
    dipole_chain_policy: str | None
    """Explicit chain policy, required for the combined polar model."""
    entries: list[ParameterEntry]
    """Source-identified scalar entries with explicit indices and units."""
    @overload
    def __init__(self) -> None:
        """Initialize ParameterDocument from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    @overload
    def __init__(self, source: ParameterDocument) -> None:
        """Copy a parameter document and all its entries."""
        ...

class Parameters:
    """Admitted native EOS parameters in declared component and site order.

    Notes
    -----
    Lengths used throughout this module are n = component_count, s = site_count, and a = the number of active parameter directions. Construction uses build_parameters, not direct mutation.
    """
    ideal_gas: bool
    def property_coordinates(self, family: ParameterFamily) -> list[tuple[list[str], str]]:
        """Ordered support IDs and coefficient names for a transport or influence family."""
        ...
    @property
    def component_count(self) -> int:
        """Read the number of declared components.

        Returns
        -------
        int
            Dimensionless component count n.
        """
        ...
    @property
    def site_count(self) -> int:
        """Read the number of declared association-site types.

        Returns
        -------
        int
            Dimensionless site-type count s.
        """
        ...
    @property
    def molar_masses(self) -> list[float]:
        """Read component molar masses.

        Returns
        -------
        list[float]
            Length n in component_ids order, kg/mol; quantities requiring mass refuse missing or nonpositive occupied-species masses.
        """
        ...
    @property
    def charge_number(self) -> list[int]:
        """Read component charges.

        Returns
        -------
        list[int]
            Length n in component_ids order, elementary charges.
        """
        ...
    @property
    def sigma_term_amplitude_identities(self) -> list[str]:
        """Amplitude identities in native diameter term order."""
        ...
    @property
    def permittivity_term_coefficient_identities(self) -> list[str]:
        """Polynomial and reciprocal coefficient identities in native permittivity term order."""
        ...
    @property
    def temperature_law_coefficient_identities(self) -> list[str]:
        """Read identities of native temperature-law coefficient slots.

        Returns
        -------
        list[str]
            Coefficient identity strings in native slot order.
        """
        ...

def build_parameters(document: ParameterDocument) -> Parameters:
    """Admit a source-identified parameter document.

    Parameters
    ----------
    document : ParameterDocument
        Complete physical declarations, ordered identities and coefficients with explicit units.

    Returns
    -------
    Parameters
        Native Parameters in the document component and site order.

    Notes
    -----
    Missing or inconsistent fields, shapes, units and physical values raise ParameterError; required coefficients are not inferred.
    """
    ...
def validate_thermochemistry(record: ThermochemistryRecord, component_count: int) -> None:
    """Check pressure, intervals, coefficients and anchors without rescaling.

    Parameters
    ----------
    record : ThermochemistryRecord
        Declared thermochemistry in component order.
    component_count : int
        Number of components in that order.

    Returns
    -------
    None
        Raises ParameterError on invalid data.
    """
    ...
def prepare_thermochemistry(record: ThermochemistryRecord, source_gas_constant: float) -> ThermochemistryRecord:
    """Convert source NASA9 coefficients to the Engine gas-constant convention.

    Parameters
    ----------
    record : ThermochemistryRecord
        Source thermochemistry in component order.
    source_gas_constant : float
        Positive gas constant used by the source, J/(mol K).

    Returns
    -------
    ThermochemistryRecord
        Prepared thermal record; source intervals and pressure standards are retained.

    Notes
    -----
    Every interval must contain NASA9; other ideal forms are refused by this preparation operation. Each coefficient is multiplied by source_gas_constant/GAS_CONSTANT_J_PER_MOL_K. Intervals and source pressures remain unchanged; no entropy pressure transfer or parameter fit occurs here.
    """
    ...
def fitted_document(start: ParameterDocument, fitted: Parameters) -> ParameterDocument:
    """Write fitted native parameter magnitudes into a starting source document.

    Parameters
    ----------
    start : ParameterDocument
        Source document retaining ordered identities and unit declarations.
    fitted : Parameters
        Fitted native Parameters to reproduce.

    Returns
    -------
    ParameterDocument
        Document that reconstructs fitted bitwise through build_parameters.

    Notes
    -----
    Refuses a document that cannot represent the supplied parameters exactly; source identities are not changed into evidence of physical validation.
    """
    ...

class IdealPolynomial:
    """Ideal-gas centered polynomial molar heat-capacity correlation.

    Notes
    -----
    See cp_ideal_polynomial in engine/docs/equations.md and ALG-CALORICS in engine/docs/science/algorithms.md. Coefficients do not define their own validity interval.
    """
    coefficients: list[float]
    """Coefficients a[k] in Cp = sum(a[k]*(T-Tref)**k), ascending k; units J/(mol K**(k+1)),
    nonempty.
    """
    reference_temperature: float
    """Enthalpy and entropy anchor temperature in K, within the owning interval."""
    reference_enthalpy: float
    """Ideal-gas molar enthalpy at the anchor, J/mol."""
    reference_entropy: float
    """Ideal-gas molar entropy at the anchor and source pressure, J/(mol K)."""
    def __init__(self, coefficients: Sequence[float], reference_temperature: float,
                 reference_enthalpy: float, reference_entropy: float) -> None:
        """Initialize IdealPolynomial from the declared inputs.

        Parameters
        ----------
        coefficients : Sequence[float]
            Initial value of IdealPolynomial.coefficients; see its attribute description for units and ordering.
        reference_temperature : float
            Initial value of IdealPolynomial.reference_temperature; see its attribute description for units and ordering.
        reference_enthalpy : float
            Initial value of IdealPolynomial.reference_enthalpy; see its attribute description for units and ordering.
        reference_entropy : float
            Initial value of IdealPolynomial.reference_entropy; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class IdealShomate:
    """NIST Shomate ideal-gas molar thermochemistry.

    Notes
    -----
    See cp_ideal_shomate in engine/docs/equations.md; preserve the source pressure, integration constants and validity interval.
    """
    coefficients: list[float]
    """Eight unmodified NIST values [A, B, C, D, E, F, G, H] with t=T/1000 K: Cp and S use J/(mol
    K), the enthalpy increment uses kJ/mol before native conversion to J/mol.
    """
    formation_enthalpy: float
    """Source formation enthalpy in J/mol added to the Shomate enthalpy increment; not inferred
    from the coefficient H.
    """
    def __init__(self, coefficients: Sequence[float], formation_enthalpy: float) -> None:
        """Initialize IdealShomate from the declared inputs.

        Parameters
        ----------
        coefficients : Sequence[float]
            Initial value of IdealShomate.coefficients; see its attribute description for units and ordering.
        formation_enthalpy : float
            Initial value of IdealShomate.formation_enthalpy; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class IdealNASA7:
    """NASA7 ideal-gas molar thermochemistry.

    Notes
    -----
    See cp_ideal_nasa7 in engine/docs/equations.md. Coefficients must be enclosed in an explicit IdealInterval.
    """
    coefficients: list[float]
    """Seven coefficients [a0, a1, a2, a3, a4, a5, a6] in source order, with T
    in K. Cp/R uses powers T**0 through T**4; a5/T and a6 are the h/(RT)
    and s/R integration terms. Units are dimensionless for a0 and a6,
    K**(-k) for a[k] with k=1 through 4, and K for a5. Native evaluation
    uses GAS_CONSTANT_J_PER_MOL_K; prepare_thermochemistry accepts NASA9 only."""
    def __init__(self, coefficients: Sequence[float]) -> None:
        """Initialize IdealNASA7 from the declared inputs.

        Parameters
        ----------
        coefficients : Sequence[float]
            Initial value of IdealNASA7.coefficients; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class IdealNASA9:
    """NASA9 ideal-gas molar thermochemistry.

    Notes
    -----
    See cp_ideal_nasa9 in engine/docs/equations.md. Coefficients must be enclosed in an explicit IdealInterval.
    """
    coefficients: list[float]
    """9 values in source order a0 through a8; temperature is in K. Heat capacity divided by R uses
    powers T**-2 through T**4; a7/T and a8 are the enthalpy and entropy integration terms.
    Coefficient units follow these powers; retain the source gas constant until
    prepare_thermochemistry.
    """
    def __init__(self, coefficients: Sequence[float]) -> None:
        """Initialize IdealNASA9 from the declared inputs.

        Parameters
        ----------
        coefficients : Sequence[float]
            Initial value of IdealNASA9.coefficients; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class IdealDIPPR107:
    """Ideal-gas DIPPR equation 107 molar heat-capacity correlation.

    Notes
    -----
    See cp_ideal_dippr_107 in engine/docs/equations.md and ALG-CALORICS in engine/docs/science/algorithms.md. Coefficients do not define their own validity interval.
    """
    coefficients: list[float]
    """Five values [A, B, C, D, E] for Cp = A+B*((C/T)/sinh(C/T))**2+D*((E/T)/cosh(E/T))**2; A/B/D
    in J/(mol K), C/E in K.
    """
    reference_temperature: float
    """Enthalpy and entropy anchor temperature in K, within the owning interval."""
    reference_enthalpy: float
    """Ideal-gas molar enthalpy at the anchor, J/mol."""
    reference_entropy: float
    """Ideal-gas molar entropy at the anchor and source pressure, J/(mol K)."""
    def __init__(self, coefficients: Sequence[float], reference_temperature: float,
                 reference_enthalpy: float, reference_entropy: float) -> None:
        """Initialize IdealDIPPR107 from the declared inputs.

        Parameters
        ----------
        coefficients : Sequence[float]
            Initial value of IdealDIPPR107.coefficients; see its attribute description for units and ordering.
        reference_temperature : float
            Initial value of IdealDIPPR107.reference_temperature; see its attribute description for units and ordering.
        reference_enthalpy : float
            Initial value of IdealDIPPR107.reference_enthalpy; see its attribute description for units and ordering.
        reference_entropy : float
            Initial value of IdealDIPPR107.reference_entropy; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class IdealOscillatorSum:
    """Ideal-gas Planck–Einstein oscillator sum molar heat-capacity correlation.

    Notes
    -----
    See cp_ideal_planck_einstein in engine/docs/equations.md and ALG-CALORICS in engine/docs/science/algorithms.md. Coefficients do not define their own validity interval.
    """
    coefficients: list[float]
    """R_s in J/(mol K), dimensionless n_0, then one or more pairs of dimensionless weight and temperature in K."""
    reference_temperature: float
    """Enthalpy and entropy anchor temperature in K, within the owning interval."""
    reference_enthalpy: float
    """Ideal-gas molar enthalpy at the anchor, J/mol."""
    reference_entropy: float
    """Ideal-gas molar entropy at the anchor and source pressure, J/(mol K)."""
    def __init__(self, coefficients: Sequence[float], reference_temperature: float,
                 reference_enthalpy: float, reference_entropy: float) -> None:
        """Initialize IdealOscillatorSum from the declared inputs.

        Parameters
        ----------
        coefficients : Sequence[float]
            Initial value of IdealOscillatorSum.coefficients; see its attribute description for units and ordering.
        reference_temperature : float
            Initial value of IdealOscillatorSum.reference_temperature; see its attribute description for units and ordering.
        reference_enthalpy : float
            Initial value of IdealOscillatorSum.reference_enthalpy; see its attribute description for units and ordering.
        reference_entropy : float
            Initial value of IdealOscillatorSum.reference_entropy; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class IdealScaledPolynomial:
    """Ideal-gas RMG Wilhoit scaled-temperature polynomial molar heat-capacity correlation.

    Notes
    -----
    See cp_ideal_wilhoit_rmg in engine/docs/equations.md and ALG-CALORICS in engine/docs/science/algorithms.md. Coefficients do not define their own validity interval.
    """
    coefficients: list[float]
    """C_0 and C_inf in J/(mol K), B in K, then dimensionless a_0 through a_3."""
    reference_temperature: float
    """Enthalpy and entropy anchor temperature in K, within the owning interval."""
    reference_enthalpy: float
    """Ideal-gas molar enthalpy at the anchor, J/mol."""
    reference_entropy: float
    """Ideal-gas molar entropy at the anchor and source pressure, J/(mol K)."""
    def __init__(self, coefficients: Sequence[float], reference_temperature: float,
                 reference_enthalpy: float, reference_entropy: float) -> None:
        """Initialize IdealScaledPolynomial from the declared inputs.

        Parameters
        ----------
        coefficients : Sequence[float]
            Initial value of IdealScaledPolynomial.coefficients; see its attribute description for units and ordering.
        reference_temperature : float
            Initial value of IdealScaledPolynomial.reference_temperature; see its attribute description for units and ordering.
        reference_enthalpy : float
            Initial value of IdealScaledPolynomial.reference_enthalpy; see its attribute description for units and ordering.
        reference_entropy : float
            Initial value of IdealScaledPolynomial.reference_entropy; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

IdealForm = Union[IdealPolynomial, IdealShomate, IdealNASA7, IdealNASA9, IdealDIPPR107, IdealOscillatorSum, IdealScaledPolynomial]
"""Typing union of the admitted ideal-gas correlation forms; not a native runtime class."""

class IdealCorrelation:
    """One ideal-gas functional form with its source pressure.

    Notes
    -----
    Native thermochemistry transfers entropy to ThermochemistryRecord.standard_pressure; it does not change source enthalpy anchors.
    """
    form: IdealForm
    """Selected ideal-gas correlation; its coefficients retain their source convention."""
    source_pressure: float
    """Positive pressure of the source entropy standard in Pa."""
    def __init__(self, form: IdealForm, source_pressure: float) -> None:
        """Initialize IdealCorrelation from the declared inputs.

        Parameters
        ----------
        form : IdealForm
            Initial value of IdealCorrelation.form; see its attribute description for units and ordering.
        source_pressure : float
            Initial value of IdealCorrelation.source_pressure; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class IdealInterval:
    """Explicit temperature domain and endpoint ownership for one correlation.

    Notes
    -----
    Adjacent intervals must meet with exactly one owning endpoint. Gaps and overlaps are rejected. Endpoint values do not imply derivatives through an unqualified join.
    """
    lower: float
    """Positive lower temperature in K."""
    upper: float
    """Upper temperature in K, greater than lower."""
    lower_inclusive: bool
    """Whether the lower endpoint belongs to this interval."""
    upper_inclusive: bool
    """Whether the upper endpoint belongs to this interval."""
    correlation: IdealCorrelation
    """Ideal-gas correlation valid on this interval."""
    def __init__(self, lower: float, upper: float, lower_inclusive: bool,
                 upper_inclusive: bool, correlation: IdealCorrelation) -> None:
        """Initialize IdealInterval from the declared inputs.

        Parameters
        ----------
        lower : float
            Initial value of IdealInterval.lower; see its attribute description for units and ordering.
        upper : float
            Initial value of IdealInterval.upper; see its attribute description for units and ordering.
        lower_inclusive : bool
            Initial value of IdealInterval.lower_inclusive; see its attribute description for units and ordering.
        upper_inclusive : bool
            Initial value of IdealInterval.upper_inclusive; see its attribute description for units and ordering.
        correlation : IdealCorrelation
            Initial value of IdealInterval.correlation; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class CaloricBasis:
    """Thermochemical reference convention, independent of the amount basis."""
    Declared: CaloricBasis
    Formation: CaloricBasis
    NonFormation: CaloricBasis

class CaloricQuantity:
    Enthalpy: CaloricQuantity
    Entropy: CaloricQuantity
    Gibbs: CaloricQuantity

class FormationReference:
    """Declared H and S curves and signed formation minus nonformation offsets at a source anchor."""
    enthalpy_basis: CaloricBasis
    entropy_basis: CaloricBasis
    reference_state: str
    reference_temperature: float
    enthalpy_offset: float | None
    entropy_offset: float | None

    def __init__(self, enthalpy_basis: CaloricBasis, entropy_basis: CaloricBasis, reference_state: str,
                 reference_temperature: float, enthalpy_offset: float | None = None,
                 entropy_offset: float | None = None) -> None: ...

class ThermochemistryRecord:
    """Species ideal-gas caloric records on one pressure standard.

    Notes
    -----
    Ideal and total calorics consume this record. Missing or out-of-range records do not remove independently available residual quantities.
    """
    standard_pressure: float
    """Positive common ideal-gas standard pressure in Pa."""
    component_intervals: list[list[IdealInterval]]
    """Ragged array of n interval lists in component_ids order; each retained species list states
    its own temperature intervals and endpoint ownership.
    """
    formation_references: list[FormationReference | None]
    """Optional per-species declarations in component order. An empty list leaves all curves untagged."""
    def __init__(self, standard_pressure: float, component_intervals: Sequence[Sequence[IdealInterval]],
                 formation_references: Sequence[FormationReference | None] = ()) -> None:
        """Initialize ThermochemistryRecord from the declared inputs.

        Parameters
        ----------
        standard_pressure : float
            Initial value of ThermochemistryRecord.standard_pressure; see its attribute description for units and ordering.
        component_intervals : Sequence[Sequence[IdealInterval]]
            Initial value of ThermochemistryRecord.component_intervals; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class ReactionLogPolynomial:
    """Source equilibrium law ln K = a + b/T + c ln(T/Tref) + d T + e/T² + f T².

    Notes
    -----
    See reaction_constant_ln_polynomial in engine/docs/equations.md. Without an explicit ReactionReference, equilibrium requires EOS_STANDARD_STATE_ID. With a source reference and the problem neutral_reference, native code converts the source standard. An isothermal K alone supplies no caloric derivative.
    """
    a: float
    """Natural-log constant coefficient, dimensionless."""
    b: float
    """Reciprocal-temperature coefficient, K."""
    c: float
    """Log-temperature coefficient, dimensionless."""
    d: float
    """Linear-temperature coefficient, 1/K."""
    reference_temperature: float
    """Positive logarithm reference temperature Tref in K."""
    temperature_min: float
    """Inclusive lower validity temperature in K."""
    temperature_max: float
    """Inclusive upper validity temperature in K."""
    standard_state_id: str
    """Identity of the source activity standard; K is dimensionless on this standard."""
    e: float
    """Inverse-square-temperature coefficient, K²; defaults to zero."""
    f: float
    """Square-temperature coefficient, 1/K²; defaults to zero."""
    def __new__(cls, a: float, b: float, c: float, d: float, reference_temperature: float,
                 temperature_min: float, temperature_max: float, standard_state_id: str,
                 e: float = 0.0, f: float = 0.0) -> Self:
        """Initialize ReactionLogPolynomial from the declared inputs.

        Parameters
        ----------
        a : float
            Initial value of ReactionLogPolynomial.a; see its attribute description for units and ordering.
        b : float
            Initial value of ReactionLogPolynomial.b; see its attribute description for units and ordering.
        c : float
            Initial value of ReactionLogPolynomial.c; see its attribute description for units and ordering.
        d : float
            Initial value of ReactionLogPolynomial.d; see its attribute description for units and ordering.
        reference_temperature : float
            Initial value of ReactionLogPolynomial.reference_temperature; see its attribute description for units and ordering.
        temperature_min : float
            Initial value of ReactionLogPolynomial.temperature_min; see its attribute description for units and ordering.
        temperature_max : float
            Initial value of ReactionLogPolynomial.temperature_max; see its attribute description for units and ordering.
        standard_state_id : str
            Initial value of ReactionLogPolynomial.standard_state_id; see its attribute description for units and ordering.
        e : float
            Inverse-square-temperature coefficient in K².
        f : float
            Square-temperature coefficient in 1/K².

        Returns
        -------
        None
            None.
        """
        ...

class ParameterFamily:
    """Native independent parameter family and coordinate units.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.

    Indices select native storage slots, not component tuples. A symmetric tied parameter may identify multiple flattened slots. Native parameter construction owns the selected model and admitted slots.
    """
    BornCDielectric: ParameterFamily
    """Born dielectric coefficient, dimensionless; scalar slot."""
    IonicRegionRelativePermittivity: ParameterFamily
    """Ionic-region relative permittivity, dimensionless; scalar slot."""
    BornDiameter: ParameterFamily
    """Born diameter in angstrom, component slots."""
    DebyeHuckelDiameter: ParameterFamily
    """Debye-Huckel closest-approach diameter in angstrom, component slots."""
    PackingDiameter: ParameterFamily
    """Ionic packing diameter in angstrom, component slots."""
    IonSuppressionCoefficient: ParameterFamily
    """Ion suppression coefficient, dimensionless, in charged-component slots."""
    SegmentCount: ParameterFamily
    """Segment count per molecule, dimensionless, component slots."""
    SigmaConstant: ParameterFamily
    """Constant segment diameter in angstrom, component slots."""
    DispersionEnergyOverK: ParameterFamily
    """Dispersion energy divided by Boltzmann's constant, K, component slots."""
    KijQQ: ParameterFamily
    """Dimensionless reciprocal second-order QQ pair modifier."""
    KijMuQ: ParameterFamily
    """Dimensionless reciprocal second-order DQ pair modifier."""
    Viscosity: ParameterFamily
    """Viscosity entropy-scaling coefficients."""
    ThermalConductivity: ParameterFamily
    """Conductivity entropy-scaling coefficients."""
    SelfDiffusion: ParameterFamily
    """Pure self-diffusion entropy-scaling coefficients."""
    BinaryDiffusion: ParameterFamily
    """Pure and directed tracer diffusion coefficients."""
    BinaryCorrection: ParameterFamily
    """Reciprocal binary diffusion correction, dimensionless."""
    Influence: ParameterFamily
    """Pure influence coefficient, J m^5/mol^2."""
    InfluenceCorrection: ParameterFamily
    """Reciprocal influence correction beta, dimensionless."""
    Kij: ParameterFamily
    """Unlike dispersion interaction coefficient, dimensionless, flattened component-pair slots."""
    Lij: ParameterFamily
    """Unlike size interaction coefficient, dimensionless, flattened component-pair slots."""
    AssociationEnergyOverK: ParameterFamily
    """Association energy divided by Boltzmann's constant, K, flattened site-pair slots."""
    AssociationVolume: ParameterFamily
    """Association bonding-volume coefficient, dimensionless, flattened site-pair slots."""
    ContactDistance: ParameterFamily
    """Ion-pair contact distance in angstrom, flattened site-pair slots."""
    KijReciprocalTemperatureSlope: ParameterFamily
    """b_ij in k_ij(T)=k_ij+b_ij*(1/T-1/Tref), K, flattened component-pair slots."""
    DielectricVolume: ParameterFamily
    """Solvent dielectric molar-volume coefficient in m^3/mol, component slots."""
    DielectricTemperature: ParameterFamily
    """Solvent dielectric temperature coefficient in K, component slots."""
    TemperatureLawCoefficient: ParameterFamily
    """Coefficient slot of a declared temperature law; units depend on the declared form and
    polynomial power.
    """
    CationPairMixing: ParameterFamily
    """Declared cation-pair mixing coefficient in kg/mol; slot in sorted cation-pair order."""
    CationTripleMixing: ParameterFamily
    """Declared cation-triple mixing coefficient in kg^2/mol^2; slot in sorted cation-pair order."""
    PathwayWeight: ParameterFamily
    """Pathway weight coefficient b_0, b_alpha or b_T, dimensionless; slots 0, 1, 2."""
    MsaDiameter: ParameterFamily
    """Independent MSA contact diameter in Å; one slot per ion."""
    DipoleMoment: ParameterFamily
    """Dipole moment in debye, component slots."""
    QuadrupoleMoment: ParameterFamily
    """Quadrupole moment in debye times Å, component slots."""
    SigmaTermAmplitude: ParameterFamily
    """Segment diameter amplitude in Å, exponential term slots."""
    PermittivityTermCoefficient: ParameterFamily
    """Component permittivity term in K^(-p) for polynomial power p or K for a reciprocal term."""

class ActiveParameter:
    """One independent parameter value assigned to native storage slots."""
    family: ParameterFamily
    """Family that determines physical meaning and units; see ParameterFamily."""
    indices: list[int]
    """Native zero-based storage slots sharing this value, length at least one; pair slots are
    flattened in row-major order.
    """
    def __init__(self, family: ParameterFamily, indices: Sequence[int]) -> None:
        """Initialize ActiveParameter from the declared inputs.

        Parameters
        ----------
        family : ParameterFamily
            Initial value of ActiveParameter.family; see its attribute description for units and ordering.
        indices : Sequence[int]
            Initial value of ActiveParameter.indices; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class DerivativeOrder:
    """Requested derivative information from the native energy owner.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Value: DerivativeOrder
    """Central value only; derivative arrays are empty."""
    Gradient: DerivativeOrder
    """Value and first partial derivatives."""
    PressureSlope: DerivativeOrder
    """Reduced energy information sufficient for a pressure slope; not a full Hessian and not
    admitted by neutral_property.
    """
    Hessian: DerivativeOrder
    """Value, gradient and second partial derivatives."""

class NeutralProperty:
    """Observable for the restricted single-neutral-component derivative reader.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    ResidualHelmholtz: NeutralProperty
    """Residual Helmholtz energy divided by nRT, dimensionless."""
    Pressure: NeutralProperty
    """Pressure in Pa."""

class NeutralPropertyDerivatives:
    """Single-component property partial derivatives on (T, rho)."""
    value: float
    """Requested observable: dimensionless residual Helmholtz energy or pressure in Pa."""
    gradient: list[float]
    """Length 2 in [T, rho] order when requested, otherwise empty; observable units divided by K or
    mol/m^3.
    """
    hessian: list[float]
    """Flattened row-major (2, 2) array in [T, rho] order when requested, otherwise empty; units
    divide the observable unit by both coordinate units.
    """

class PropertyObservable:
    """Homogeneous-state observable and its molar units.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.

    Heat capacities hold composition fixed. Ideal and total properties require admitted thermochemistry. Actions retain these observable units, because path variables are dimensionless.
    """
    IdealEnthalpy: PropertyObservable
    """Ideal molar enthalpy, J/mol."""
    IdealInternalEnergy: PropertyObservable
    """Ideal molar internal energy, J/mol."""
    IdealEntropy: PropertyObservable
    """Ideal molar entropy, J/(mol K)."""
    IdealIsobaricHeatCapacity: PropertyObservable
    """Ideal molar isobaric heat capacity, J/(mol K)."""
    IdealIsochoricHeatCapacity: PropertyObservable
    """Ideal molar isochoric heat capacity, J/(mol K)."""
    ResidualEnthalpy: PropertyObservable
    """Residual molar enthalpy, J/mol."""
    ResidualInternalEnergy: PropertyObservable
    """Residual molar internal energy, J/mol."""
    ResidualEntropy: PropertyObservable
    """Residual molar entropy, J/(mol K)."""
    ResidualIsobaricHeatCapacity: PropertyObservable
    """Residual molar isobaric heat capacity, J/(mol K)."""
    ResidualIsochoricHeatCapacity: PropertyObservable
    """Residual molar isochoric heat capacity, J/(mol K)."""
    TotalEnthalpy: PropertyObservable
    """Total molar enthalpy, J/mol."""
    TotalInternalEnergy: PropertyObservable
    """Total molar internal energy, J/mol."""
    TotalEntropy: PropertyObservable
    """Total molar entropy, J/(mol K)."""
    TotalIsobaricHeatCapacity: PropertyObservable
    """Total molar isobaric heat capacity, J/(mol K)."""
    TotalIsochoricHeatCapacity: PropertyObservable
    """Total molar isochoric heat capacity, J/(mol K)."""
    MolarVolumeTemperatureDerivative: PropertyObservable
    """Molar volume derivative at fixed pressure and composition, m³/(mol K)."""
    MolarVolumePressureDerivative: PropertyObservable
    """Molar volume derivative at fixed temperature and composition, m³/(mol Pa)."""
    LogFugacityCoefficient: PropertyObservable
    """Natural logarithm of the component fugacity coefficient, dimensionless,
    one returned result per component.
    """
    Pressure: PropertyObservable
    """EOS pressure on the density chart or prescribed pressure on the pressure chart, Pa."""
    CompressibilityFactor: PropertyObservable
    """Achieved EOS compressibility factor, dimensionless."""
    IsothermalCompressibility: PropertyObservable
    """Isothermal compressibility, 1/Pa."""
    IsobaricExpansivity: PropertyObservable
    """Isobaric expansivity, 1/K."""
    SpeedOfSound: PropertyObservable
    """Frozen sound speed, m/s."""
    JouleThomsonCoefficient: PropertyObservable
    """Isenthalpic temperature slope, K/Pa."""
    TotalGibbs: PropertyObservable
    """Total molar Gibbs energy, J/mol."""
    Viscosity: PropertyObservable
    """Dynamic viscosity, Pa s."""
    ThermalConductivity: PropertyObservable
    """Thermal conductivity, W/(m K)."""
    SelfDiffusion: PropertyObservable
    """Component self-diffusion coefficient, m^2/s."""
    MaxwellStefanDiffusion: PropertyObservable
    """Binary Maxwell–Stefan diffusion coefficient, m^2/s."""
    IndependentIonConductivity: PropertyObservable
    """Independent-ion conductivity estimate, S/m. Actions hold diffusivities fixed."""
    BulkRelativePermittivity: PropertyObservable
    """Bulk relative permittivity of the declared law, dimensionless."""

class PropertyActionStatus:
    """Availability or refusal cause for a homogeneous-state property action.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Available: PropertyActionStatus
    """Requested quantity is available on the admitted branch."""
    MissingThermochemistry: PropertyActionStatus
    """Required species thermochemistry is absent."""
    OutsideInterval: PropertyActionStatus
    """Temperature lies outside a required source interval."""
    ThermalBoundary: PropertyActionStatus
    """Requested thermal derivative crosses an unqualified source-interval endpoint."""
    SupportChange: PropertyActionStatus
    """Requested derivative leaves the admitted composition support or meets a singular insertion."""
    IonicInsertion: PropertyActionStatus
    """Requested charged insertion is unavailable on an ion-free support."""
    AssociationSingular: PropertyActionStatus
    """The implicit association-site Jacobian is singular."""
    AssociationIllConditioned: PropertyActionStatus
    """Association-site conditioning fails the declared criterion."""
    AssociationResidual: PropertyActionStatus
    """The association residual does not meet its admission criterion."""
    DensityUnavailable: PropertyActionStatus
    """A required pressure-closed density is unavailable."""
    PressureSingular: PropertyActionStatus
    """The pressure-density slope does not admit the requested implicit action."""
    CentralPropertyUnavailable: PropertyActionStatus
    """The central observable is unavailable."""
    Nonfinite: PropertyActionStatus
    """A required value or derivative is nonfinite."""
    MissingMolarMass: PropertyActionStatus
    """A consumed species mass is missing."""
    EnergyOrderUnavailable: PropertyActionStatus
    """The required energy coefficient is unsupported."""
    UnlikeEnergyRoot: PropertyActionStatus
    """A live unlike dispersion energy has a singular square root at zero."""
    MissingTransport: PropertyActionStatus
    """A required transport coefficient row is absent."""
    UnsupportedTransport: PropertyActionStatus
    """Transport form or phase support is unsupported."""
    InvalidTransportReference: PropertyActionStatus
    """The transport reference is outside its physical domain."""

class ParameterActionDirection:
    """Physical increment of one native parameter direction."""
    family: ParameterFamily
    """Parameter family and its physical unit; see ParameterFamily."""
    indices: list[int]
    """Native storage slots receiving the increment, in the same convention as
    ActiveParameter.indices.
    """
    value: float
    """Physical increment in the selected family's native units, not a dimensionless derivative
    normalization.
    """
    def __new__(cls, family: ParameterFamily, indices: Sequence[int], value: float) -> Self:
        """Initialize ParameterActionDirection from the declared inputs.

        Parameters
        ----------
        family : ParameterFamily
            Initial value of ParameterActionDirection.family; see its attribute description for units and ordering.
        indices : Sequence[int]
            Initial value of ParameterActionDirection.indices; see its attribute description for units and ordering.
        value : float
            Initial value of ParameterActionDirection.value; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class DensityActionDirection:
    """Direction on the homogeneous density chart.

    Notes
    -----
    The path variable is dimensionless. Mixed actions contract all supplied directions; divide by each physical increment to form a partial derivative.
    """
    temperature: float
    """Temperature increment in K."""
    molar_density: float
    """Molar density increment in mol/m^3."""
    composition: list[float]
    """Dimensionless mole-fraction increments, length n in component_ids order.
    Supply n zeros for no composition motion; an empty vector is rejected by
    the native action readers. Increments must preserve normalization and charge balance."""
    parameter: list[ParameterActionDirection]
    """Physical parameter increments, in declaration order; empty means no parameter motion."""
    def __new__(cls, temperature: float = 0.0, molar_density: float = 0.0,
                 composition: Sequence[float] = (),
                 parameter: Sequence[ParameterActionDirection] = ()) -> Self:
        """Initialize DensityActionDirection from the declared inputs.

        Parameters
        ----------
        temperature : float
            Initial value of DensityActionDirection.temperature; see its attribute description for units and ordering.
        molar_density : float
            Initial value of DensityActionDirection.molar_density; see its attribute description for units and ordering.
        composition : Sequence[float]
            Initial value of DensityActionDirection.composition; see its attribute description for units and ordering.
        parameter : Sequence[ParameterActionDirection]
            Initial value of DensityActionDirection.parameter; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class PressureActionDirection:
    """Direction on the homogeneous pressure chart.

    Notes
    -----
    The path variable is dimensionless. Mixed actions contract all supplied directions; divide by each physical increment to form a partial derivative.
    """
    temperature: float
    """Temperature increment in K."""
    pressure: float
    """Pressure increment in Pa."""
    composition: list[float]
    """Dimensionless mole-fraction increments, length n in component_ids order.
    Supply n zeros for no composition motion; an empty vector is rejected by
    the native action readers. Increments must preserve normalization and charge balance."""
    parameter: list[ParameterActionDirection]
    """Physical parameter increments, in declaration order; empty means no parameter motion."""
    def __new__(cls, temperature: float = 0.0, pressure: float = 0.0,
                 composition: Sequence[float] = (),
                 parameter: Sequence[ParameterActionDirection] = ()) -> Self:
        """Initialize PressureActionDirection from the declared inputs.

        Parameters
        ----------
        temperature : float
            Initial value of PressureActionDirection.temperature; see its attribute description for units and ordering.
        pressure : float
            Initial value of PressureActionDirection.pressure; see its attribute description for units and ordering.
        composition : Sequence[float]
            Initial value of PressureActionDirection.composition; see its attribute description for units and ordering.
        parameter : Sequence[ParameterActionDirection]
            Initial value of PressureActionDirection.parameter; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class PropertyActionResult:
    """Central property and one mixed directional contraction."""
    observable: PropertyObservable
    """Observable identifying the value and action units; see PropertyObservable."""
    component: Optional[int]
    """Model index for a component row."""
    pair: Optional[tuple[int, int]]
    diffusion_references: list[dict[str, Any]]
    unit: str
    form: Optional[str]
    diagnostic: Optional[str]
    value: Optional[float]
    """Central molar property, or None when unavailable; units follow observable."""
    action: Optional[float]
    """Mixed contraction over all supplied directions, or None with the status cause; retains the
    observable unit.
    """
    status: PropertyActionStatus
    """Availability or specific refusal cause; an available central value can survive an
    unavailable action.
    """
    energy_order: int
    """Highest Helmholtz derivative order required for this result, a count."""

class DensityBranch:
    """Requested or established side of the pressure-density structure.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.

    A mechanically stable root alone does not establish global phase stability. See ALG-DENSITY in engine/docs/science/algorithms.md.
    """
    Unspecified: DensityBranch
    """No liquid/vapor branch classification established; this is not a third physical phase."""
    Vapor: DensityBranch
    """Requested vapor-side root."""
    Liquid: DensityBranch
    """Requested liquid-side root."""
    def __int__(self) -> int:
        """Read the native enum code.

        Returns
        -------
        int
            Integer enum value; see the module enum-property convention.
        """
        ...

class ReactionThermochemistry:
    """Species-contracted reaction standards at the requested temperature.

    Values are defined only with Available status. Gibbs energy and enthalpy use
    J/mol of reaction, heat capacity J/(mol K), and Gibbs derivatives J/(mol K**k).
    Density standard is 1 mol/m³; pressure standard is the declared record pressure.
    ln K is dimensionless; K is absent if exponentiation is not positive and finite.
    Unavailable results retain the component, temperature and cause in ``cause``.
    """
    gibbs: float
    enthalpy: float
    heat_capacity: float
    pressure_gibbs: float
    ln_k_pressure: float
    ln_k_density: float
    k_pressure: float | None
    k_density: float | None
    gibbs_derivatives: list[float]
    status: ThermochemistryStatus
    cause: str

def reaction_thermochemistry_density(record: ThermochemistryRecord, stoichiometry: Sequence[float], temperature: float) -> ReactionThermochemistry:
    """Contract participant records and convert pressure to density standards natively.

    Parameters
    ----------
    record : ThermochemistryRecord
        Thermal records in native component order, with pressure standard in Pa.
    stoichiometry : Sequence[float]
        Products positive, in the same component order.
    temperature : float
        Requested temperature in K.

    Returns
    -------
    ReactionThermochemistry
        Available reaction values or the retained source-unavailability cause.
    """
    ...

class ThermochemistryStatus:
    """Availability of ideal-gas thermochemistry at the state temperature.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    MissingRecord: ThermochemistryStatus
    """No required thermochemistry record was supplied."""
    Available: ThermochemistryStatus
    """The required ideal-gas calorics are available."""
    OutsideInterval: ThermochemistryStatus
    """A required species temperature interval excludes the state."""
    Nonfinite: ThermochemistryStatus
    """A required caloric evaluation is nonfinite."""

class PropertyActionDiagnostics:
    site_conditioning: Optional[NumericalRank]
    """Numerical work and conditioning for one property-action batch."""
    site_rank: int | None
    """Rank of the association-site Jacobian when available."""
    site_pivot_ratio: float | None
    """Association conditioning estimate when available."""
    association_residual: float | None
    """Dimensionless association mass-action residual magnitude when available."""
    pressure_density_derivative: float
    """Pressure-chart central dP/drho at fixed T and composition, Pa m^3/mol.
    Zero when no pressure root was supplied; the density chart does not compute
    this diagnostic."""
    pressure_residual: float
    """Pressure-chart EOS pressure minus prescribed pressure, Pa. Zero when no
    pressure root was supplied; this default does not establish pressure closure."""
    stability_determinant: float | None
    """Dimensionless pressure slope (dP/drho)/(RT) when available."""
    branch: DensityBranch
    """Established density-branch label, or Unspecified."""
    returned_branch: DensityBranch
    """Root side classified with the native negative-slope witness, or Unspecified."""
    stable_root_count: Optional[int]
    """Number of mechanically stable roots established by the search, or None when not established."""

    first_numerical_failure: Optional[Convergence]
    """Earliest observed numerical refusal, separate from final convergence."""

class DenseDensityActions:
    """Derivative entries in observable/component order, then axis order."""
    axes: list[DensityActionDirection]
    jacobian: list[list[PropertyActionResult]]
    hessian: list[list[list[PropertyActionResult]]]
    units: list[str]
    formal_ionic: bool
    domain_violations: list[OutsideDomain] | None

class ThermodynamicFactor:
    axes: list[int]
    dependent: list[int]
    basis: str
    chart: list[list[float]]
    gamma: list[list[float | None]]
    eos_gauge_rows: list[list[float | None]]
    neutral_actions: list[list[float | None]]
    row_status: list[list[PropertyActionStatus]]
    neutral_status: list[list[PropertyActionStatus]]
    domain_violations: list[OutsideDomain] | None

class DensePressureActions:
    """Derivative entries in observable/component order, then axis order."""
    axes: list[PressureActionDirection]
    jacobian: list[list[PropertyActionResult]]
    hessian: list[list[list[PropertyActionResult]]]
    units: list[str]
    formal_ionic: bool
    domain_violations: list[OutsideDomain] | None

class PropertyActionBatch:
    """Property actions sharing one central state and implicit work."""
    domain_violations: list[OutsideDomain] | None
    solver_options: list[dict[str, Any]]
    """Effective numerical settings as named dictionaries with values, provenance and units where
    declared.
    """
    results: list[PropertyActionResult]
    """Results in observable order; log-fugacity requests expand into component_ids order."""
    maximum_energy_order: int
    """Reported Helmholtz derivative-order requirement for the batch. It can be
    populated when evaluation is refused and does not establish completed
    derivative work."""
    diagnostics: PropertyActionDiagnostics
    """Shared conditioning, work and pressure-closure diagnostics."""
    molar_density: Optional[float]
    """Pressure-closed central density in mol/m^3, or None when unavailable or not supplied by this
    chart.
    """
    density_action: list[float]
    """First density action per direction, mol/m^3; empty when density actions are unavailable."""
    density_mixed_action: Optional[float]
    """Mixed density action over two or three directions, mol/m^3, or None when not requested or
    unavailable.
    """
    density_status: PropertyActionStatus
    """Availability or refusal cause for the implicit density actions."""
    density_message: str
    """Native density refusal explanation, possibly empty."""
    density_convergence: Optional[Convergence]
    density_pressure_closure: DensityPressureClosure | None
    """Density-closure failure record when a ConvergenceFailure was caught. None
    for successful pressure closure and for failures without that record."""

class VirialParameterStatus:
    """Availability of one fixed-topology virial derivative column."""
    Available: VirialParameterStatus
    """Both derivatives are available."""
    DipolarChainCap: VirialParameterStatus
    """The direction crosses the dipole chain cap at two."""
    UnlikeEnergyRoot: VirialParameterStatus
    """An occupied unlike energy has a singular square root."""
    UndefinedLoading: VirialParameterStatus
    """An active loading coefficient requires a nonzero denominator amount."""
    Nonfinite: VirialParameterStatus
    """A derivative is nonfinite."""

class VirialParameterColumn:
    """Derivatives at fixed temperature and composition per native parameter unit."""
    status: VirialParameterStatus
    """Availability or cause for this coordinate."""
    second: float | None
    """Derivative of B in m³/mol per parameter unit when available."""
    third: float | None
    """Derivative of C in m⁶/mol² per parameter unit when available."""

class VirialCoefficients:
    """Neutral molar-density expansion Z=1+B rho+C rho²+O(rho³)."""
    domain_violations: list[OutsideDomain] | None
    second: float
    """B in m³/mol."""
    third: float
    """C in m⁶/mol²."""
    fourth: float | None
    """D in m⁹/mol³ when requested."""
    parameter_columns: list[VirialParameterColumn]
    """Requested B and C derivatives in active order, otherwise empty."""

class LogFugacityTerms:
    """d(n a_k)/dn_i at constant T, V and n_j for each residual Helmholtz term k, per component (None for ionic insertion).

    Their sum over terms minus ``log_compressibility_factor`` is ln phi_i."""
    domain_violations: list[OutsideDomain] | None
    hard_chain: list[Optional[float]]
    dispersion: list[Optional[float]]
    association: list[Optional[float]]
    debye_huckel: list[Optional[float]]
    msa: list[Optional[float]]
    born: list[Optional[float]]
    dipolar: list[Optional[float]]
    cation_mixing: list[Optional[float]]
    log_compressibility_factor: float
class VirialCoefficientActions:
    """B and C with their derivatives along a (temperature, zero-sum composition) direction."""
    domain_violations: list[OutsideDomain] | None
    second: float
    third: float
    second_action: float
    """dB along the direction."""
    third_action: float
    """dC along the direction."""

class State:
    viscosity: Optional[float]
    """Dynamic viscosity in Pa s on supported neutral states."""
    thermal_conductivity: Optional[float]
    """Thermal conductivity in W/(m K)."""
    self_diffusion: Optional[float]
    """Pure self-diffusion in m²/s."""
    def diffusion(self, component: str, partner: str | None = None) -> float | None:
        """Component self-diffusion or, with a partner, Maxwell–Stefan diffusion in m²/s."""
    def caloric_on_basis(self, quantity: CaloricQuantity, basis: CaloricBasis, mass: bool = False) -> float:
        """Project this homogeneous state to the requested molar or mass caloric convention."""
    domain_violations: list[OutsideDomain] | None
    unavailable_properties: list[tuple[str, PropertyActionStatus]]
    rank_records: list[NumericalRank]
    """One homogeneous state with SI quantities and explicitly named mass-basis reads.

    Notes
    -----
    Component arrays use the declared component_ids order. Heat capacities and derived response functions hold composition fixed; they are not reacting equilibrium heat capacities. See full-eos.md, ALG-CALORICS and ALG-ACTIONS in engine/docs/science/.
    """
    solver_options: list[dict[str, Any]]
    """Effective named solver settings with provenance."""
    hard_chain: float
    """Hard-chain contribution to A_res/(nRT), dimensionless."""
    dispersion: float
    """Dispersion contribution to A_res/(nRT), dimensionless."""
    association: float
    """Association contribution to A_res/(nRT), dimensionless."""
    debye_huckel: float
    msa: float
    """Debye-Huckel contribution to A_res/(nRT), dimensionless."""
    born: float
    """Born contribution to A_res/(nRT), dimensionless."""
    cation_mixing: float
    """Cation mixing contribution to A_res/(nRT), dimensionless."""
    dipolar: float
    """Declared polar contribution to A_res/(nRT), dimensionless."""
    bulk_relative_permittivity: float
    """Bulk relative permittivity, dimensionless."""
    residual_helmholtz: float
    """Residual molar Helmholtz energy divided by RT, dimensionless."""
    total_helmholtz: float | None
    """Total molar Helmholtz energy u - T*s in J/mol, with the declared ideal thermal reference."""
    total_gibbs: float | None
    """Total molar Gibbs energy h - T*s in J/mol, with the declared ideal thermal reference."""
    residual_gibbs: float | None
    """Residual molar Gibbs energy in J/mol against ideal gas at the same T, P and composition."""
    molar_volume: float
    """Reciprocal molar density in m³/mol."""
    molar_mass: float | None
    """Mixture molar mass in kg/mol; unavailable if any occupied species lacks a positive mass."""
    mass_density: float | None
    """Density in kg/m³."""
    mass_volume: float | None
    """Specific volume in m³/kg."""
    mass_total_helmholtz: float | None
    """Total specific Helmholtz energy in J/kg."""
    mass_residual_helmholtz: float | None
    """Residual specific Helmholtz energy in J/kg, against ideal gas at the same T, density and composition."""
    mass_total_gibbs: float | None
    """Total specific Gibbs energy in J/kg."""
    mass_residual_gibbs: float | None
    """Residual specific Gibbs energy in J/kg, against ideal gas at the same T, P and composition."""
    mass_total_enthalpy: float | None
    mass_total_internal_energy: float | None
    mass_total_entropy: float | None
    mass_total_isobaric_heat_capacity: float | None
    mass_total_isochoric_heat_capacity: float | None
    mass_residual_enthalpy: float | None
    mass_residual_internal_energy: float | None
    mass_residual_entropy: float | None
    mass_residual_isobaric_heat_capacity: float | None
    mass_residual_isochoric_heat_capacity: float | None
    # Mass calorics use J/kg and J/(kg K) and require the consuming molar value and molar mass.
    def _mass_specific(self, molar: float | None) -> float | None: ...
    def _free_energy(self, energy: float | None, entropy: float | None) -> float | None: ...
    compressibility_factor: float
    """Compressibility factor P/(rho RT), dimensionless."""
    requested_pressure: float | None
    pressure: float
    """Calculated EOS pressure in Pa; a pressure-closed state retains its closure residual."""
    residual_chemical_potential_over_rt: list[Optional[float]]
    """Length n in component_ids order: mu_res/(RT) against ideal gas at the same T and rho; an
    entry is None for unavailable charged insertion.
    """
    log_fugacity_coefficient: Optional[list[Optional[float]]]
    """Dimensionless component ln(phi_i), length n in component_ids order. Direct-density
    states subtract ln(compressibility_factor) from mu_res_i/(RT); pressure-closed
    states subtract ln(P_target/(rho RT)) using the prescribed pressure. The list
    is None unless the reference compressibility factor is positive and finite; unavailable
    component chemical potentials give None entries."""
    fugacity: list[float | None] | None
    """Fugacity in Pa in component_ids order; a neutral absent component with admitted insertion gives zero."""
    fugacity_coefficient: list[float | None] | None
    """Dimensionless coefficient in component_ids order; None entries preserve insertion and overflow refusals."""
    component_property_status: list[PropertyActionStatus]
    """Length n, component_ids order; explains component-property availability, including
    IonicInsertion.
    """
    log_fugacity_parameter_derivative: list[Optional[float]]
    """Flattened row-major (n, a) first partials of ln(phi_i) at fixed T/P/x, in
    inverse native parameter units. Populated only when the fugacity list exists
    and dP/drho is finite and positive; otherwise empty. Within a populated array,
    unavailable component insertions have None entries."""
    residual_entropy: float
    """Residual molar entropy in J/(mol K). Residual means minus ideal gas at the same T and rho."""
    residual_internal_energy: float
    """Residual molar internal energy in J/mol. Residual means minus ideal gas at the same T and
    rho.
    """
    residual_enthalpy: float
    """Residual molar enthalpy in J/mol. Residual means minus ideal gas at the same T and rho."""
    residual_isochoric_heat_capacity: float
    """Residual molar isochoric heat capacity in J/(mol K). Residual means minus ideal gas at the
    same T and rho.
    """
    residual_isobaric_heat_capacity: Optional[float]
    """Residual molar isobaric heat capacity in J/(mol K). Residual means minus ideal gas at the
    same T and rho. None when the pressure slope does not admit the Cp calculation.
    """
    ideal_enthalpy: Optional[float]
    """Ideal molar enthalpy in J/mol. None when required ideal-gas thermochemistry is unavailable."""
    ideal_internal_energy: Optional[float]
    """Ideal molar internal energy in J/mol. None when required ideal-gas thermochemistry is
    unavailable.
    """
    ideal_entropy: Optional[float]
    """Ideal molar entropy in J/(mol K). None when required ideal-gas thermochemistry is
    unavailable.
    """
    ideal_isobaric_heat_capacity: Optional[float]
    """Ideal molar isobaric heat capacity in J/(mol K). None when required ideal-gas
    thermochemistry is unavailable.
    """
    ideal_isochoric_heat_capacity: Optional[float]
    """Ideal molar isochoric heat capacity in J/(mol K). None when required ideal-gas
    thermochemistry is unavailable.
    """
    total_enthalpy: Optional[float]
    """Total molar enthalpy in J/mol. None when required ideal-gas thermochemistry is unavailable."""
    total_internal_energy: Optional[float]
    """Total molar internal energy in J/mol. None when required ideal-gas thermochemistry is
    unavailable.
    """
    total_entropy: Optional[float]
    """Total molar entropy in J/(mol K). None when required ideal-gas thermochemistry is
    unavailable.
    """
    total_isobaric_heat_capacity: Optional[float]
    """Total molar isobaric heat capacity in J/(mol K). None when required ideal-gas
    thermochemistry is unavailable.
    """
    total_isochoric_heat_capacity: Optional[float]
    """Total molar isochoric heat capacity in J/(mol K). None when required ideal-gas
    thermochemistry is unavailable.
    """
    molar_density: float
    """Molar density in mol/m^3. Multiply by mixture molar mass in kg/mol to obtain kg/m^3."""
    pressure_density_derivative: float
    """dP/drho at fixed temperature and composition, Pa m^3/mol."""
    site_fractions: list[float]
    """Length s of dimensionless unbonded fractions in declared site order."""
    pathway_weight: Optional[float]
    """Pathway weight w at this phase's temperature and composition, or None when no weight is declared."""
    density_convergence: Optional[Convergence]
    density_pressure_closure: DensityPressureClosure | None
    """Pressure-root convergence evidence, or None for a direct density state."""
    thermochemistry_status: ThermochemistryStatus
    """Availability of the ideal-gas thermochemistry used by ideal and total quantities."""
    density_branch: DensityBranch
    """Established density-root branch or Unspecified for a state without a classified root."""
    requested_density_branch: DensityBranch
    """Branch requested by pressure closure; Unspecified for direct density states."""
    returned_density_branch: DensityBranch
    """Side from existing finite-search evidence or the locally admitted anchor label.
    Unspecified when no side is established. A wrongly labelled external anchor can conceal
    a mismatch; this attribute does not independently validate its physical phase.
    """
    density_branch_mismatch: bool
    """True only for explicit, opposite requested and returned branches. False means no
    established mismatch, including an unknown side or an Unspecified request.
    """
    stable_root_count: Optional[int]
    """Number of mechanically stable roots established by a pressure search, or None when not
    established.
    """
    isothermal_compressibility: Optional[float]
    """Fixed-composition isothermal compressibility in 1/Pa; None unless derived properties were
    requested and the pressure slope is positive.
    """
    isobaric_expansivity: Optional[float]
    """Fixed-composition isobaric expansivity in 1/K; None unless requested and the pressure slope
    is positive.
    """
    heat_capacity_ratio: Optional[float]
    """Total Cp/Cv, dimensionless; None unless requested and the required total heat capacities and
    positive pressure slope are available.
    """
    isentropic_compressibility: Optional[float]
    """Fixed-composition isentropic compressibility in 1/Pa; None unless requested and total heat
    capacities and positive pressure slope are available.
    """
    speed_of_sound: Optional[float]
    """Thermodynamic sound speed at frozen composition in m/s; None unless requested, the pressure
    slope and calorics are admitted, and occupied components have positive molar masses.
    """
    joule_thomson_coefficient: Optional[float]
    """Fixed-composition Joule-Thomson coefficient in K/Pa; None unless requested and the required
    total Cp and positive pressure slope are available.
    """
    partial_molar_volume: Optional[list[Optional[float]]]
    """Partial molar volumes in m^3/mol, in component_ids order. None when derived
    properties were not requested; otherwise a length-n list. Entries are None
    without a positive finite pressure slope, for unavailable insertions, or for nonfinite results."""
    partial_molar_enthalpy: Optional[list[Optional[float]]]
    """Partial molar enthalpies in J/mol, in component_ids order. None when derived
    properties were not requested; otherwise a length-n list. Entries are None
    without a positive finite pressure slope or admitted thermochemistry, for unavailable
    insertions, or for nonfinite results."""
    partial_molar_internal_energy: Optional[list[Optional[float]]]
    """Derived partial internal energies in J/mol. Each species needs its own thermal record.
    Individual ion entries use the formal EOS convention.
    """
    partial_molar_isobaric_heat_capacity: Optional[list[Optional[float]]]
    """Partial isobaric heat capacities in J/(mol K), in component order, when partial_heat_capacities is requested."""
    partial_molar_isochoric_heat_capacity: Optional[list[Optional[float]]]
    """Partial frozen Cv in J/(mol K) at fixed T and P, when partial_heat_capacities is requested."""
    partial_molar_entropy: Optional[list[Optional[float]]]
    """Partial molar entropies in J/(mol K), in component_ids order. None when derived
    properties were not requested; otherwise a length-n list. Entries are None
    without a positive finite pressure slope or admitted thermochemistry, for zero-fraction
    species or unavailable insertions, or for nonfinite results."""

    first_numerical_failure: Optional[Convergence]
    """Earliest observed numerical refusal, separate from final convergence."""

class DensityInterval:
    lower: float
    upper: float

class DensityDomain:
    geometric_cap: float
    packing_coefficient: float
    offered: DensityInterval
    intervals: list[DensityInterval]
    unresolved: Convergence | None
    minimum_b: float

class DensityRoot:
    molar_density: float
    pressure_residual: float
    pressure_density_derivative: float
    stable_root_count: int | None
    branch: DensityBranch
    requested_branch: DensityBranch
    convergence: Convergence
    first_numerical_failure: Convergence | None
    rank_records: list[NumericalRank]
    pressure_closure: DensityPressureClosure
    pressure_replayed: bool

class DensityDiagnosticPoint:
    """One sampled or refined point on a fixed-composition isotherm."""
    molar_density: float
    """Point density in mol/m^3."""
    packing_fraction: float
    """Dimensionless packing fraction; may be nonfinite for an unevaluated or failed point."""
    pressure: float
    """EOS pressure in Pa; may be nonfinite after evaluation failure."""
    pressure_density_derivative: float
    """dP/drho at fixed T/x, Pa m^3/mol; may be nonfinite after evaluation failure."""
    lower: float
    """Lower density bracket endpoint, mol/m^3."""
    upper: float
    """Upper density bracket endpoint, mol/m^3."""
    residual: float
    """Producer's root residual: pressure in Pa for pressure crossings or dimensionless
    (dP/drho)/(RT) for spinodals; may be nonfinite after refusal.
    """
    mechanical_sign: int
    """Sign of dP/drho for ordinary evaluated samples and pressure roots: +1 for
    positive slope and -1 for negative slope. Spinodal records force this value
    to zero even when their retained slope is not exactly zero; unevaluated
    records also retain zero."""
    linked: bool
    """Whether the diagnostic linked this point through its scan/refinement logic; not a global
    phase-stability statement.
    """
    declared: bool
    """False for extra samples introduced by the adaptive slope search; True for
    records retaining the declared-evidence default, including failed declared
    nodes and unresolved brackets. This marker does not indicate successful resolution."""
    cause: str
    """Native failure or refinement explanation, possibly empty."""
    stop: str
    """Native diagnostic termination name."""
    slope_sign_below: int
    slope_sign_above: int
    """Signed slopes bracketing a spinodal, or zero when the sign was unavailable."""
    pressure_density_curvature: float
    """d²P/dρ² at fixed T and composition, in Pa m⁶/mol²."""
    physical_branch: str
    """Crossing classification: eligible, screened_secondary, mechanically_unstable, or unresolved."""
    screening_cause: str
    """Reason for screening or leaving the physical branch unresolved."""

class DensityDiagnosticBracket:
    """A declared pressure-crossing density bracket."""
    lower: float
    """Lower molar density in mol/m^3."""
    upper: float
    """Upper molar density in mol/m^3."""
    lower_residual: float
    """Pressure minus target pressure at lower, Pa."""
    upper_residual: float
    """Pressure minus target pressure at upper, Pa."""

class DensityLoopPair:
    """Signed fold pair in order of increasing molar density."""
    downward_fold: int
    """Index in the isotherm's spinodals of the positive-to-negative fold."""
    upward_fold: int
    """Index in the isotherm's spinodals of the negative-to-positive fold."""
    kind: str
    """Primary or secondary, for this fixed-composition isotherm."""

class DensityDiagnosticRequest:
    """One density_diagnostics request; every unset field keeps its native default."""
    nodes: list[float]
    """Increasing positive densities in mol/m^3 below the geometric cap; empty selects the native policy geometric grid."""
    density_tolerance: float
    """Positive absolute density bracket width in mol/m^3; native policy default."""
    log_tolerance: float
    """Positive dimensionless logarithmic density bracket width; native policy default."""
    finite_upper: float
    """Upper density in mol/m^3 for the optional finite-domain search; default 0."""
    max_evaluations: int
    """Positive count limiting diagnostic EOS evaluations; native policy default."""
    max_seconds: Optional[float]
    """Positive elapsed-time limit in s; native policy default; None sets no time budget."""
    finite_anchor: Optional[float]
    """Finite density in mol/m^3 starting the evaluability-boundary search; None skips it."""
    refine: bool
    """Whether crossing and fold sign brackets are refined; default True."""
    adaptive: bool
    """Whether to add adaptive density samples; default True."""
    evaluation_order: DerivativeOrder
    """Gradient, PressureSlope or Hessian for finite-domain admission; default PressureSlope."""
    def __init__(self) -> None:
        """Initialize DensityDiagnosticRequest with the native defaults.

        Returns
        -------
        None
            None.
        """
        ...

class DensityDiagnostics:
    """Finite pressure-root and mechanical-loop search evidence."""
    solver_options: list[dict[str, Any]]
    """Effective named numerical settings and provenance."""
    samples: list[DensityDiagnosticPoint]
    """Sampled points in the retained evaluation order."""
    pressure_roots: list[DensityDiagnosticPoint]
    """Refined pressure crossings; each point retains its bracket and cause."""
    spinodals: list[DensityDiagnosticPoint]
    """Refined zeros of dP/drho, not global coexistence states."""
    declared_brackets: list[DensityDiagnosticBracket]
    """Pressure-crossing brackets declared by the finite search."""
    unresolved: list[DensityDiagnosticPoint]
    """Points or intervals not resolved within the declared work and domain."""
    evaluation_order: DerivativeOrder
    """Derivative order used to test finite evaluability."""
    finite_domain: Optional[DensityDiagnosticPoint]
    """Refined finite-domain boundary point, or None if no such search was requested or retained.
    Only its density bounds, stopping cause and availability cause are defined.
    """
    geometric_cap: float
    """Packing-derived upper density bound in mol/m^3; not proof of finite evaluability below it."""
    declared_crossings: int
    """Number of strict sign-changing pressure brackets between connected declared
    nodes; equals len(declared_brackets). Exact-zero samples and additional
    adaptive crossings do not increase this count."""
    evaluations: int
    """Number of diagnostic EOS evaluations."""
    stop: str
    """Diagnostic termination explanation; an incomplete search does not establish uniqueness."""

    first_numerical_failure: Optional[Convergence]
    """Earliest observed site or density refusal during this search."""
    high_density_spinodals: list[int]
    """Indices of folds at packing fraction 0.48 or above."""
    loop_pairs: list[DensityLoopPair]
    """Connected signed pairs supported by the scanned cells."""
    spinodal_sentinel: str
    """Coverage and outcome of the declared high-packing-fraction scan."""
    screening_cause: str
    """Reason for screening or retaining unresolved topology."""

class SweepCounters:
    directional_paths: int
    maximum_energy_order: int
    """Cumulative derivative work counts for a HelmholtzModel."""
    forward: int
    """Number of forward derivative sweeps."""
    reverse: int
    """Number of reverse derivative sweeps."""
    hessian_calls: int
    """Number of Hessian evaluations."""
    recordings: int
    """Number of automatic-differentiation recordings."""

class DensityPressureWitness:
    precision_bits: int
    lower_density: float
    upper_density: float
    lower_residual_pa: float
    upper_residual_pa: float
    pressure_uncertainty_pa: float
    lower_log_packing: float | None
    upper_log_packing: float | None

class DensityPressureClosure:
    target_pressure_pa: float
    achieved_pressure_pa: float
    signed_residual_pa: float
    relative_residual: float
    relative_tolerance: float
    requested_tolerance_met: bool
    witness: DensityPressureWitness | None

class StateStatus:
    """Availability or scalar exception category for a declared state row."""
    Available: StateStatus
    ParameterError: StateStatus
    DeclarationError: StateStatus
    ConvergenceError: StateStatus
    DensityStructureError: StateStatus
    EosError: StateStatus
    DomainError: StateStatus
    PressurePrecisionLimited: StateStatus

class StateBatch:
    viscosity: list[Optional[float]]
    thermal_conductivity: list[Optional[float]]
    self_diffusion: list[Optional[float]]
    def to_dict(self) -> dict[str, Any]: ...
    def to_json(self) -> str: ...
    def to_numpy(self) -> dict[str, Any]: ...
    def to_pandas(self) -> Any: ...
    def to_xarray(self) -> Any: ...
    domain_violations: list[OutsideDomain] | None
    unavailable_properties: list[Optional[list[tuple[str, PropertyActionStatus]]]]
    """Ordered State rows and property columns, with scalar SI units and availability."""
    def array(self, name: str) -> NDArray[float64]: ...
    rows: list[Optional[State]]
    status: list[StateStatus]
    cause: list[str]
    failure_record: list[Optional[Convergence]]
    rank_records: list[Optional[list[NumericalRank]]]
    solver_options: list[Optional[list[dict[str, Any]]]]
    hard_chain: list[Optional[float]]
    dispersion: list[Optional[float]]
    association: list[Optional[float]]
    debye_huckel: list[Optional[float]]
    msa: list[Optional[float]]
    born: list[Optional[float]]
    cation_mixing: list[Optional[float]]
    dipolar: list[Optional[float]]
    bulk_relative_permittivity: list[Optional[float]]
    residual_helmholtz: list[Optional[float]]
    total_helmholtz: list[float | None]
    total_gibbs: list[float | None]
    residual_gibbs: list[float | None]
    molar_volume: list[float | None]
    molar_mass: list[float | None]
    mass_density: list[float | None]
    mass_volume: list[float | None]
    mass_total_helmholtz: list[float | None]
    mass_residual_helmholtz: list[float | None]
    mass_total_gibbs: list[float | None]
    mass_residual_gibbs: list[float | None]
    mass_total_enthalpy: list[float | None]
    mass_total_internal_energy: list[float | None]
    mass_total_entropy: list[float | None]
    mass_total_isobaric_heat_capacity: list[float | None]
    mass_total_isochoric_heat_capacity: list[float | None]
    mass_residual_enthalpy: list[float | None]
    mass_residual_internal_energy: list[float | None]
    mass_residual_entropy: list[float | None]
    mass_residual_isobaric_heat_capacity: list[float | None]
    mass_residual_isochoric_heat_capacity: list[float | None]
    compressibility_factor: list[Optional[float]]
    requested_pressure: list[float | None]
    pressure: list[Optional[float]]
    residual_chemical_potential_over_rt: list[Optional[list[Optional[float]]]]
    log_fugacity_coefficient: list[Optional[Optional[list[Optional[float]]]]]
    fugacity: list[list[float | None] | None]
    fugacity_coefficient: list[list[float | None] | None]
    component_property_status: list[Optional[list[PropertyActionStatus]]]
    log_fugacity_parameter_derivative: list[Optional[list[Optional[float]]]]
    residual_entropy: list[Optional[float]]
    residual_internal_energy: list[Optional[float]]
    residual_enthalpy: list[Optional[float]]
    residual_isochoric_heat_capacity: list[Optional[float]]
    residual_isobaric_heat_capacity: list[Optional[Optional[float]]]
    ideal_enthalpy: list[Optional[Optional[float]]]
    ideal_internal_energy: list[Optional[Optional[float]]]
    ideal_entropy: list[Optional[Optional[float]]]
    ideal_isobaric_heat_capacity: list[Optional[Optional[float]]]
    ideal_isochoric_heat_capacity: list[Optional[Optional[float]]]
    total_enthalpy: list[Optional[Optional[float]]]
    total_internal_energy: list[Optional[Optional[float]]]
    total_entropy: list[Optional[Optional[float]]]
    total_isobaric_heat_capacity: list[Optional[Optional[float]]]
    total_isochoric_heat_capacity: list[Optional[Optional[float]]]
    molar_density: list[Optional[float]]
    pressure_density_derivative: list[Optional[float]]
    site_fractions: list[Optional[list[float]]]
    pathway_weight: list[Optional[Optional[float]]]
    density_convergence: list[Optional[Optional[Convergence]]]
    density_pressure_closure: list[DensityPressureClosure | None]
    thermochemistry_status: list[Optional[ThermochemistryStatus]]
    density_branch: list[Optional[DensityBranch]]
    requested_density_branch: list[Optional[DensityBranch]]
    returned_density_branch: list[Optional[DensityBranch]]
    density_branch_mismatch: list[Optional[bool]]
    stable_root_count: list[Optional[Optional[int]]]
    isothermal_compressibility: list[Optional[Optional[float]]]
    isobaric_expansivity: list[Optional[Optional[float]]]
    heat_capacity_ratio: list[Optional[Optional[float]]]
    isentropic_compressibility: list[Optional[Optional[float]]]
    speed_of_sound: list[Optional[Optional[float]]]
    joule_thomson_coefficient: list[Optional[Optional[float]]]
    partial_molar_volume: list[Optional[Optional[list[Optional[float]]]]]
    partial_molar_enthalpy: list[Optional[Optional[list[Optional[float]]]]]
    partial_molar_internal_energy: list[Optional[Optional[list[Optional[float]]]]]
    partial_molar_isobaric_heat_capacity: list[Optional[Optional[list[Optional[float]]]]]
    partial_molar_isochoric_heat_capacity: list[Optional[Optional[list[Optional[float]]]]]
    partial_molar_entropy: list[Optional[Optional[list[Optional[float]]]]]
    first_numerical_failure: list[Optional[Optional[Convergence]]]

class ChargeFormFactor:
    """Component charge squares and mixture number density, with actual k derivatives."""
    omega: list[float]
    Q: float
    omega_derivatives: list[list[float]]
    Q_derivatives: list[float]

class HelmholtzModel:
    """Native Helmholtz EOS, exact actions and pressure closure.

    Notes
    -----
    Parameters and optional thermochemistry remain fixed for this model. Active parameters declare exact derivative coordinates; no finite differences are used for calculation. See ALG-DENSITY and ALG-ACTIONS in engine/docs/science/algorithms.md.
    """
    def bulk_relative_permittivity_series(
        self, temperature: Sequence[float], molar_density: Sequence[float],
        composition: Sequence[Sequence[float]], direction: Sequence[float],
    ) -> list[float]: ...
    def density_bounds(self, temperature: float, pressure: float, composition: Sequence[float]) -> DensityDomain: ...
    def density_root(self, temperature: float, pressure: float, composition: Sequence[float],
                     branch: DensityBranch, anchor_density: float | None = None) -> DensityRoot: ...
    def residual_energy_action(self, temperature: float, volume: float, amounts: Sequence[float],
                               directions: Sequence[Sequence[float]]) -> ResidualEnergyAction: ...
    def contracted_energy_hessian(
        self, temperature: float, volume: float, amounts: Sequence[float],
        fixed: Sequence[Sequence[float]], axes: Sequence[Sequence[float]],
    ) -> tuple[PropertyActionStatus, list[float]]: ...
    def repeated_direction_energy_gradient(
        self, temperature: float, volume: float, amounts: Sequence[float],
        direction: Sequence[float], coordinates: Sequence[int],
    ) -> ResidualEnergyGradient: ...
    def charge_form_factor(self, k: float, rho: float, x: Sequence[float], order: int) -> ChargeFormFactor:
        """Evaluate charge response at k in inverse angstroms and rho in mol/m³."""
    def virial_coefficients(self, temperature: float, composition: Sequence[float], fourth: bool = False, parameter_columns: bool = False) -> VirialCoefficients:
        """Return exact B and C for a neutral declaration at temperature in K."""
    def log_fugacity_terms(self, temperature: float, molar_density: float, mole_fractions: Sequence[float]) -> LogFugacityTerms:
        """Return each residual Helmholtz term's contribution to ln phi_i and ln Z at a T-rho state."""
    def virial_coefficient_actions(self, temperature: float, composition: Sequence[float], temperature_direction: float, composition_direction: Sequence[float]) -> VirialCoefficientActions:
        """Return B, C and their exact derivatives along a direction; the composition direction sums to zero."""
    solver_options: list[dict[str, Any]]
    """Effective named numerical settings with values and provenance."""
    active_parameter_values: list[float]
    """Active parameter values in active order, each in its family's native unit."""
    thermochemistry: Optional[ThermochemistryRecord]
    """Read-only copy of the model's declared ideal-gas thermochemistry record, if present."""
    def __init__(self, parameters: Parameters, active_parameters: Sequence[ActiveParameter] = (),
                 thermochemistry: Optional[ThermochemistryRecord] = None, solver_options: Mapping[str, float] | None = None, domains: DomainBounds | None = None) -> None:
        """Initialize HelmholtzModel from the declared inputs.

        Parameters
        ----------
        parameters : Parameters
            Admitted native EOS parameters.
        active_parameters : Sequence[ActiveParameter]
            Independent native parameter slots in requested derivative-column order.
        thermochemistry : Optional[ThermochemistryRecord]
            Optional species thermal records in component order; absence leaves ideal/total consumers unavailable.
        solver_options : Mapping[str, float] | None
            Initial value of HelmholtzModel.solver_options; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...
    def states(self, temperature: Sequence[float], input: Sequence[float], composition: Sequence[Sequence[float]], at_pressure: bool, branch: DensityBranch, derived_properties: bool, workers: int = 1, partial_heat_capacities: bool = False) -> StateBatch: ...
    def state(self, temperature: float, molar_density: float, mole_fractions: Sequence[float],
              derived_properties: bool = False, partial_heat_capacities: bool = False) -> State:
        """Evaluate one homogeneous state on the density chart.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        molar_density : float
            Positive molar density in mol/m^3.
        mole_fractions : Sequence[float]
            Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.
        derived_properties : bool
            Request responses and partial molar volume, enthalpy, entropy and internal energy.
        partial_heat_capacities : bool
            Include derived properties and partial molar Cp and Cv.

        Returns
        -------
        State
            State at the supplied T, rho and composition.

        Notes
        -----
        No pressure root is solved. Invalid physical inputs raise ParameterError; native evaluation failures raise EosError. Derived quantities preserve their independent unavailability causes.
        """
        ...
    def neutral_property(self, temperature: float, molar_density: float, property: NeutralProperty, order: DerivativeOrder) -> NeutralPropertyDerivatives:
        """Evaluate a single-neutral-component property and exact partials.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        molar_density : float
            Positive molar density in mol/m^3.
        property : NeutralProperty
            Select dimensionless residual Helmholtz energy or pressure in Pa.
        order : DerivativeOrder
            Value, Gradient or Hessian; PressureSlope is refused here.

        Returns
        -------
        NeutralPropertyDerivatives
            Value, gradient and row-major Hessian on [T (K), rho (mol/m^3)].

        Notes
        -----
        Restricted to one neutral component without association sites, active parameters, electrolyte or permittivity declarations. Arrays not requested by order are empty.
        """
        ...
    def density_actions(self, temperature: float, molar_density: float,
                        mole_fractions: Sequence[float], observables: Sequence[PropertyObservable],
                        directions: Sequence[DensityActionDirection], *, branch: DensityBranch | None = None,
                        ion_diffusivities: tuple[str, Sequence[float | None]] | None = None) -> PropertyActionBatch:
        """Contract exact homogeneous-property derivatives on the density chart.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        molar_density : float
            Positive molar density in mol/m^3.
        mole_fractions : Sequence[float]
            Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.
        observables : Sequence[PropertyObservable]
            Ordered property selections; values and contractions use PropertyObservable units.
        directions : Sequence[DensityActionDirection]
            Ordered physical increments defining one mixed property contraction.
        branch : DensityBranch, optional
            Declare the liquid branch for independent-ion conductivity.
        ion_diffusivities : tuple, optional
            Source ID and component-ordered self/tracer values in m²/s at this state.

        Returns
        -------
        PropertyActionBatch
            PropertyActionBatch with central values, contractions and per-result causes.

        Notes
        -----
        One through three directions form the mixed contraction; none returns values only. All action units equal the observable unit.
        """
        ...
    def density_derivatives(self, temperature: float, molar_density: float, mole_fractions: Sequence[float],
                            observables: Sequence[PropertyObservable], axes: Sequence[DensityActionDirection],
                            hessian: bool) -> DenseDensityActions: ...
    def pressure_derivatives(self, temperature: float, pressure: float, mole_fractions: Sequence[float],
                             branch: DensityBranch, observables: Sequence[PropertyObservable], axes: Sequence[PressureActionDirection],
                             hessian: bool, anchor_density: float | None) -> DensePressureActions: ...
    def thermodynamic_factor(self, temperature: float, pressure: float, mole_fractions: Sequence[float],
        branch: DensityBranch, amount_mol: float, dependent: Sequence[int],
        neutral_combinations: Sequence[Sequence[float]]) -> ThermodynamicFactor: ...
    def log_fugacity_amount_jacobian(self, temperature: float, pressure: float, mole_fractions: Sequence[float],
                                     branch: DensityBranch, amount_mol: float, anchor_density: float | None) -> DensePressureActions: ...
    def pressure_first_actions(self, temperature: float, pressure: float, mole_fractions: Sequence[float],
                               branch: DensityBranch, observables: Sequence[PropertyObservable],
                               directions: Sequence[PressureActionDirection],
                               anchor_density: float | None = None, workers: int = 1) -> list[PropertyActionBatch]:
        """Return one first-action batch per direction at the shared pressure root."""
        ...
    def pressure_action_difference(self, temperature: float, pressure: float, mole_fractions: Sequence[float],
                                   branch: DensityBranch, observables: Sequence[PropertyObservable],
                                   direction: PressureActionDirection, step: float, tau: float,
                                   kappa: float) -> list[DifferenceCheck]:
        """Compare first-order pressure actions with native central differences (verification only)."""
        ...
    def pressure_actions(self, temperature: float, pressure: float,
                         mole_fractions: Sequence[float], branch: DensityBranch,
                         observables: Sequence[PropertyObservable],
                         directions: Sequence[PressureActionDirection],
                         anchor_density: Optional[float] = None, *,
                         active_parameter_values: Sequence[float] | None = None,
                         ion_diffusivities: tuple[str, Sequence[float | None]] | None = None) -> PropertyActionBatch:
        """Contract exact property derivatives through pressure closure.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        pressure : float
            Positive prescribed pressure in Pa.
        mole_fractions : Sequence[float]
            Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.
        branch : DensityBranch
            Requested density branch; a stable root need not be globally stable.
        observables : Sequence[PropertyObservable]
            Ordered property selections; values and contractions use PropertyObservable units.
        directions : Sequence[PressureActionDirection]
            Ordered physical increments; mixed actions contract all directions, whereas each first density action is reported separately.
        anchor_density : Optional[float]
            Optional previous density in mol/m^3 for the same branch; None requests an unanchored search.
        ion_diffusivities : tuple, optional
            Source ID and component-ordered self/tracer values in m²/s at this state.

        Returns
        -------
        PropertyActionBatch
            PropertyActionBatch with pressure-root evidence and density actions.

        Notes
        -----
        One through three directions form the mixed contraction on the admitted branch; none returns values only. Each log-fugacity observable expands into component order. A central value can remain available when an action is refused.
        """
        ...
    def packing_fraction_coefficient(self, temperature: float, composition: list[float]) -> float:
        """Evaluate the coefficient in eta = kappa(T,x) rho.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        composition : list[float]
            Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.

        Returns
        -------
        float
            Packing coefficient kappa in m^3/mol; eta is dimensionless.
        """
        ...
    def state_at_pressure(self, temperature: float, pressure: float, mole_fractions: Sequence[float], branch: DensityBranch,
                          anchor_density: Optional[float] = None, derived_properties: bool = False, partial_heat_capacities: bool = False) -> State:
        """Close the EOS pressure on a declared density branch.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        pressure : float
            Positive prescribed pressure in Pa.
        mole_fractions : Sequence[float]
            Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.
        branch : DensityBranch
            Requested density branch; a stable root need not be globally stable.
        anchor_density : Optional[float]
            Optional previous density in mol/m^3 for the same branch; None requests an unanchored search.
        derived_properties : bool
            Request responses and partial molar volume, enthalpy, entropy and internal energy.
        partial_heat_capacities : bool
            Include derived properties and partial molar Cp and Cv.

        Returns
        -------
        State
            State at the resolved molar density, including density convergence and root-count evidence.

        Notes
        -----
        The search follows ALG-DENSITY. A structurally incomplete root search raises DensityStructureError; an iterative refusal may raise ConvergenceError. A returned root is not a global stability certificate.
        """
        ...
    def molar_density_upper_bound(self, temperature: float, composition: Sequence[float]) -> float:
        """Read the packing-derived density limit.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        composition : Sequence[float]
            Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.

        Returns
        -------
        float
            Geometric molar-density bound in mol/m^3; finite EOS evaluation throughout the interval is not established.
        """
        ...
    def density_diagnostics(self, temperature: float, pressure: float, composition: Sequence[float],
                            request: DensityDiagnosticRequest) -> DensityDiagnostics:
        """Inspect a finite isotherm grid and refine crossings.

        Parameters
        ----------
        temperature : float
            Positive absolute temperature in K.
        pressure : float
            Positive prescribed pressure in Pa.
        composition : Sequence[float]
            Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.
        request : DensityDiagnosticRequest
            Grid, bracket widths, budgets and optional finite-domain search.

        Returns
        -------
        DensityDiagnostics
            DensityDiagnostics with pressure roots, slope zeros and unresolved intervals.

        Notes
        -----
        Both absolute and logarithmic bracket-width criteria apply. Unresolved finite searches retain their cause and do not prove a unique root.
        """
        ...
    def counters(self) -> SweepCounters:
        """Read cumulative differentiation work.

        Returns
        -------
        SweepCounters
            SweepCounters since model construction or reset_counters.
        """
        ...
    def reset_counters(self) -> None:
        """Reset cumulative derivative-work counts.

        Returns
        -------
        None
            None.
        """
        ...

class PhaseKind:
    """Declared fluid phase branch.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Liquid: PhaseKind
    """Liquid-side density branch; not proof of global stability."""
    Vapor: PhaseKind
    """Vapor-side density branch; not proof of global stability."""

class AmountKind:
    """Whether a phase amount is solved or prescribed.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Free: AmountKind
    """Phase amount is an unknown."""
    Saturated: AmountKind
    """Zero solid amount with a saturation equality."""
    Pinned: AmountKind
    """Phase amount is fixed as a fraction of the resolved feed amount; zero declares an incipient
    phase.
    """

class FeedKind:
    """Physical basis used to interpret the feed values.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    MoleFractions: FeedKind
    """Dimensionless component mole fractions, giving a one-mole total feed basis."""
    Amounts: FeedKind
    """Absolute component amounts in mol."""
    MassFractions: FeedKind
    """Dimensionless component mass fractions on a one-kg mixture basis; divided by molar masses in
    kg/mol to obtain native molar amounts.
    """
    Molalities: FeedKind
    """Solute amounts in mol/kg of declared solvent; solvent fractions and solvent_mass_kg supply
    the absolute basis.
    """

class AmountSpec:
    """Free phase amount, prescribed feed-relative fraction or saturated solid."""
    @staticmethod
    def saturated() -> AmountSpec:
        """Declare an incipient solid with zero affinity."""

    kind: AmountKind
    """Whether to solve the amount or pin its feed-relative fraction."""
    fraction: float
    """Dimensionless pinned amount divided by resolved total feed mol; ignored for a free amount.
    Zero denotes an incipient phase.
    """
    def __init__(self) -> None:
        """Initialize AmountSpec from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    @staticmethod
    def free() -> AmountSpec:
        """Declare a solved phase amount.

        Returns
        -------
        AmountSpec
            Free AmountSpec; no fixed amount fraction.
        """
        ...
    @staticmethod
    def pinned(value: float) -> AmountSpec:
        """Declare a feed-relative pinned phase amount.

        Parameters
        ----------
        value : float
            Dimensionless phase amount divided by resolved total feed mol.

        Returns
        -------
        AmountSpec
            Pinned AmountSpec; zero declares an incipient phase.
        """
        ...

class FreeValue:
    """Fixed intensive value or solved intensive with an optional seed."""
    free: bool
    """True when the intensive is solved rather than held fixed."""
    value: float
    """Fixed value or declared initial guess; K for temperature and Pa for pressure. A missing
    variable guess is retained natively, not a physical zero.
    """
    def __init__(self) -> None:
        """Initialize FreeValue from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    @staticmethod
    def fixed(value: float) -> FreeValue:
        """Declare a fixed temperature or pressure.

        Parameters
        ----------
        value : float
            Positive temperature in K or pressure in Pa, according to its consuming field.

        Returns
        -------
        FreeValue
            Fixed FreeValue.
        """
        ...
    @staticmethod
    def variable(guess: Optional[float] = None) -> FreeValue:
        """Declare a solved intensive and optional seed.

        Parameters
        ----------
        guess : Optional[float]
            Optional positive temperature in K or pressure in Pa; None requests native initialization.

        Returns
        -------
        FreeValue
            Variable FreeValue retaining whether a guess was supplied.
        """
        ...

class PhaseSpec:
    """One declared fluid phase, support and initialization.

    Notes
    -----
    Support and charge admission are owned by compile_problem. A seed supplies no new thermodynamic constraints.
    """
    name: str
    """Caller phase label; it does not select a physical model."""
    kind: PhaseKind
    """Declared liquid or vapor density branch."""
    support: list[int]
    """Ordered component indices allowed in this phase; an explicit support cannot acquire extra
    components.
    """
    support_declared: bool
    """Whether support is explicit; an omitted support may be completed, while a declared empty
    support is rejected.
    """
    amount: AmountSpec
    """Free amount or dimensionless feed-relative pinned fraction."""
    composition_guess: list[float]
    """Dimensionless mole-fraction seed in support order, length len(support), or empty for native initialization. For direct supplied stability trials, use n entries in component order with zero outside support.
    """
    pressure_offset_pa: FreeValue
    volume_m3: float | None
    confined_carriers: list[int]
    packing_guess: Optional[float]
    """Optional dimensionless packing-fraction seed, not a density in mol/m^3."""
    def __init__(self) -> None:
        """Initialize PhaseSpec from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class FeedSpec:
    """Feed declaration with explicit amount or composition basis.

    Notes
    -----
    Native conversion enforces normalization, required molar masses and electroneutrality. Amounts remain absolute; mole fractions establish a one-mole feed.
    """
    kind: FeedKind
    """Basis selecting the interpretation and native conversion of values."""
    values: list[float]
    """Length n in component_ids order: mol for Amounts, dimensionless for mole/mass fractions, or
    relative solvent molar amounts plus solute mol/kg solvent for Molalities.
    """
    solvent: list[int]
    """Solvent component indices for a molality feed; non-solvent entries of values are solute
    molalities.
    """
    solvent_mass_kg: float
    """Positive solvent mass in kg setting the absolute scale of a molality feed; not a total
    mixture mass.
    """
    def __init__(self) -> None:
        """Initialize FeedSpec from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class SpeciesReference:
    """Species standard selected for a neutral reaction reference.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    InfiniteDilution: SpeciesReference
    """Solute at infinite dilution in the declared solvent and dilution path."""
    PureLiquid: SpeciesReference
    """Pure-component liquid reference at the source pressure."""
    PureGas: SpeciesReference
    """Pure-component vapor reference at the source pressure."""

class NeutralReferenceDeclaration:
    """Solvent and charge-neutral dilution path for source-standard transfer.

    Notes
    -----
    Mixed pure-species overrides require the admitted raw mole-fraction source basis. See ALG-REFERENCE in engine/docs/science/algorithms.md.
    """
    solvent_index: Optional[int]
    """Index of the single pure neutral solvent, or None before declaration."""
    solute_molality_ratios: list[float]
    """Length n of dimensionless all-solute molality ratios in component_ids order; solvent entry
    is zero and the solute path is charge neutral.
    """
    standard_molality_mol_per_kg: float
    """Positive source standard molality in mol/kg solvent."""
    species_reference: list[SpeciesReference]
    """Optional length-n map in component_ids order; empty retains the default solvent liquid and
    solute infinite-dilution references.
    """
    def __init__(self) -> None:
        """Initialize NeutralReferenceDeclaration from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class ReferenceSourceBasis:
    """Declared activity convention of a source equilibrium constant.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    CommonMolalityInfiniteDilution: ReferenceSourceBasis
    """Common standard molality with solute infinite-dilution references; solvent-mass conversion
    is applied once.
    """
    RawMoleFractionInfiniteDilution: ReferenceSourceBasis
    """Raw mole-fraction reference convention; its basis terms cancel in the native
    density-standard conversion.
    """

class NeutralReferenceStatus:
    """Availability or refusal cause of a source-reference calculation.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Available: NeutralReferenceStatus
    """Requested reference quantity is available."""
    InvalidDeclaration: NeutralReferenceStatus
    """The solvent, path or reference declaration is inadmissible."""
    NonNeutralDeclaration: NeutralReferenceStatus
    """The solvent or solute dilution path violates charge neutrality."""
    UnsupportedSourceBasis: NeutralReferenceStatus
    """The requested source/species reference combination is unsupported."""
    FreeTemperature: NeutralReferenceStatus
    """This reference consumer does not admit the requested free-temperature declaration."""
    FreePressure: NeutralReferenceStatus
    """This reference consumer does not admit the requested free-pressure declaration."""
    DensityUnavailable: NeutralReferenceStatus
    """A required reference density could not be resolved."""
    BranchChange: NeutralReferenceStatus
    """The reference path did not retain its declared density branch."""
    Nonfinite: NeutralReferenceStatus
    """A reference quantity is nonfinite."""

class NeutralReferenceReactionDiagnostic:
    """Reference transfer for one declared reaction."""
    solver_options: list[dict[str, Any]]
    """Effective named numerical settings and provenance."""
    reaction_index: int
    """Zero-based reaction index in the declaration."""
    terminal_contraction: Optional[float]
    """Dimensionless terminal reaction contraction used for standard-state transfer, or None when
    unavailable.
    """
    terminal_contraction_pressure_derivative: Optional[float]
    """First partial of the contraction with respect to system pressure at fixed temperature, 1/Pa; exactly zero for a fixed source pressure, or None when the requested column is unavailable or was not evaluated.
    """
    terminal_contraction_pressure_second_derivative: Optional[float]
    """Second partial with respect to system pressure at fixed temperature, 1/Pa^2; exactly zero for a fixed source pressure, or None when the requested column is unavailable or was not evaluated."""
    reference_pressure_pa: float
    """Resolved source reference pressure in Pa."""
    status: NeutralReferenceStatus
    """Reference availability or specific refusal cause."""
    message: str
    """Native explanation retaining the failing reference calculation."""

    diagnostics: PropertyActionDiagnostics
    density_convergence: Convergence | None

class ReactionReference:
    """Source activity basis and pressure of a reaction constant."""
    source_basis: ReferenceSourceBasis
    """Declared source convention used for native standard-state transfer."""
    reference_pressure_pa: Optional[float]
    """Fixed source pressure in Pa, or None to use current system pressure; it does not silently
    become a fixed standard.
    """
    def __new__(cls, source_basis: ReferenceSourceBasis,
                 reference_pressure_pa: Optional[float] = None) -> Self:
        """Initialize ReactionReference from the declared inputs.

        Parameters
        ----------
        source_basis : ReferenceSourceBasis
            Initial value of ReactionReference.source_basis; see its attribute description for units and ordering.
        reference_pressure_pa : Optional[float]
            Initial value of ReactionReference.reference_pressure_pa; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class ReactionSpec:
    """One stoichiometric reaction and exactly one thermodynamic target.

    Notes
    -----
    No target silently overrides another. A scalar isothermal constant supplies no temperature derivative. See reaction_affinity and reaction_standard_state_conversion in engine/docs/equations.md.
    """
    name: str
    """Reaction identity used for source matching and diagnostics."""
    stoichiometry: list[float]
    """Length n in component_ids order, products positive and reactants negative; dimensionless
    stoichiometric numbers.
    """
    equilibrium_constant: Optional[float]
    """Optional positive dimensionless K on the native EOS standard without reference, or on the declared source basis with reference. Mutually exclusive with affinity and correlation.
    """
    affinity_j_per_mol: Optional[float]
    """Optional reaction affinity target in J/mol of reaction; mutually exclusive with K and
    correlation.
    """
    correlation: Optional[ReactionLogPolynomial]
    """Optional source ln K(T) law with interval and standard identity; mutually exclusive with
    scalar targets.
    """
    reference: Optional[ReactionReference]
    """Optional explicit source-reference declaration; requires the problem's neutral_reference."""
    def __init__(self) -> None:
        """Initialize ReactionSpec from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class CageOccupancy:
    """Per-cage fractions and uptake per mole of lattice water."""
    theta: list[list[float]]
    empty_fraction: list[float]
    trapped_guest_moles_per_water: list[float]
    hydration_number: float | None
    saturation_term: float

class SolidSpec:
    """Pure stoichiometric solid in equilibrium with declared fluid species.

    Notes
    -----
    Native classification retains solid amount and saturation-index complementarity. See solid_standard_gibbs, solid_saturation_index and solid_amount_complementarity in engine/docs/equations.md.
    """
    name: str
    """Solid identity used for declaration and diagnostics."""
    cage: list[tuple[float, list[tuple[int, list[float] | None]]]] | None
    stoichiometry: list[float]
    """Length n of dissolution numbers for solid -> sum(nu_i A_i), in component_ids order;
    dimensionless and charge neutral.
    """
    equilibrium_constant: Optional[float]
    """Optional positive dimensionless dissolution K; exactly one of this and correlation is
    required.
    """
    correlation: Optional[ReactionLogPolynomial]
    """Optional source ln K(T) law on an explicit standard and interval."""
    reference: Optional[ReactionReference]
    """Source convention and pressure used for native solid-standard conversion."""
    molar_volume_m3_per_mol: float
    """Solid molar volume in m^3/mol for its pressure correction."""
    calorics: list[IdealInterval]
    """Pure solid caloric intervals at their source pressures."""
    amount: AmountSpec
    """Free solid amount, Pinned(0) absent solid or Saturated onset."""
    pressure_min_pa: Optional[float]
    """Inclusive lower equilibrium pressure in Pa."""
    pressure_max_pa: Optional[float]
    """Inclusive upper equilibrium pressure in Pa."""
    def __init__(self) -> None:
        """Initialize SolidSpec from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class DiscoveryMode:
    Full: DiscoveryMode
    Fast: DiscoveryMode
    FastTested: DiscoveryMode

class PreparedSuppliedTrials:
    """Immutable supplied-trial preparation at one temperature for one model object."""
    @property
    def temperature(self) -> float: ...
    @property
    def work(self) -> dict[str, float]: ...
    def __len__(self) -> int: ...

def prepare_supplied_trials(model: HelmholtzModel, temperature: float, trials: list[PhaseSpec]) -> PreparedSuppliedTrials: ...

class StabilityOptions:
    """Finite declared trial search for a tangent-plane descent witness.

    Notes
    -----
    A finite search with no resolved descent is not a global stability certificate. See ALG-STABILITY in engine/docs/science/algorithms.md.
    """
    require_decided: bool
    phase_fraction: Optional[float]
    mode: DiscoveryMode
    """Discovery only: full default or explicitly limited fast search."""
    prepared_trials: Optional[PreparedSuppliedTrials]
    evaluate_supplied_trials: bool
    """Evaluate supplied trial points directly rather than optimizing their compositions."""
    trials: Optional[list[PhaseSpec]]
    """Explicit trial phases, or None for the admitted default supports and seeds; an empty list
    remains an explicit declaration.
    """
    declaration_budget: Optional[int]
    """Optional count limiting candidate topology declarations."""
    trial_budget: Optional[int]
    """Optional count limiting trial searches."""
    standard_uncertainty_over_rt: list[float]
    """Optional length-n dimensionless species-standard uncertainty estimates in component order."""
    plane_value_errors: bool
    """Include both tangent-plane value error estimates for finite energies in an optimized Full report."""
    retry_condensed_refusals: bool
    """stability_test only, default False: after the completed schedule, retry each charged Liquid trial refused by
    condensed-domain admission once, guarded to its liquid side under one recovery work allowance (ALG-STABILITY).
    Other callers ignore it.
    """
    def __init__(self) -> None:
        """Initialize StabilityOptions from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class StabilityPhaseComparison:
    """Trial distances to the conservation-repaired candidate, including zero-amount phases."""
    phase: int
    """Zero-based declared phase index."""
    added_species: list[int]
    """Sorted structural trial-minus-phase species indices, without abundance thresholds."""
    missing_species: list[int]
    """Sorted structural phase-minus-trial species indices."""
    composition_max_distance: float
    """Maximum absolute mole-fraction distance over all species, dimensionless."""
    volume_log_distance: float
    """Absolute logarithm of trial/candidate molar volume, dimensionless; original retained volume."""

class StabilityOptimizer:
    """Numerical evidence reconstructed when the complete trial solve is unavailable."""
    success: bool
    convergence: Convergence
    iterations: int
    evaluations: int
    hessian_calls: int
    message: str

class StabilityTrial:
    """One tangent-plane trial, numerical diagnostics and finite-split evidence."""
    phase: PhaseSpec
    """Declared trial phase and support."""
    present_phase_comparisons: list[StabilityPhaseComparison]
    """In declaration order on explicit indeterminate trials; empty on internal searches."""
    diagnostic_cause: str
    """Original density refusal/exception cause; empty when diagnostics complete or not requested.
    Diagnostic root retention adds density_side, raw root_density_side (0 unspecified, 1 vapor,
    2 liquid), identity_root_log_displacement and identity_root_residual to quantities.
    No side is written on anchor refusal; partial identity quantities survive.
    This reporting changes neither trial evidence nor measure availability.
    """
    seed: str
    """Native seed label, not an additional physical constraint."""
    evidence: str
    """Native classification of the observed trial evidence."""
    message: str
    """Trial explanation, including unresolved or refused work."""
    optimizer: EquilibriumResult | StabilityOptimizer
    """Retained trial solve or reconstructed diagnostics. Success alone does not prove descent."""
    raw_coordinates: list[float]
    """Native trial chart coordinates in its compiled order; dimensionless logarithms and scaled
    coordinates are not mole fractions.
    """
    raw_residuals: list[float]
    """Defining-row residuals in the trial's native row normalization."""
    composition: list[float]
    """Length n, normalized dimensionless trial mole fractions in component order when
    reconstructed; otherwise empty.
    """
    split_coordinates: list[float]
    """Finite-split seed blocks for existing phases in declaration order followed by the added trial phase: supported log mole fractions, phase amount in mol and log packing. Multipliers are omitted; empty without a retained finite split."""
    basis: list[list[float]]
    """Rectangular (b, n) conserved trial basis, with b basis rows and n component columns in component order; coefficients are dimensionless. Empty when no compiled trial basis is retained.
    """
    row_transformation: list[list[float]]
    """Rows mapping the native trial constraints into the retained basis; dimensionless matrix in
    producer order.
    """
    quantities: dict[str, float]
    """Named trial quantities; physical units are encoded by each native key and no shared unit
    applies. Error estimates are local, not enclosures.
    """
    split_checks: list[dict[str, float]]
    """Finite donor/split comparisons in trial order; each dictionary retains named values and
    units in its keys.
    """
    donor: Optional[int]
    """Candidate donor phase index, or None without an admitted donor."""
    resolved_descent: bool
    """True only when a finite descent witness exceeds its numerical uncertainty; not a global
    search result.
    """

class DriverAttempt:
    kind: str
    origin: str
    status: Optional[str]
    limit: str
    topology_event: str
    residual_norm: float
    failure: Optional[str]
    iterations: int
    evaluations: int
    hessian_calls: int

class SolidTest:
    ordinal: int
    status: str
    amount_mol: float
    saturation_index: float
    margin: float
    tied_with: list[int]

class StabilityReport:
    """Finite tangent-plane trial evidence for one candidate."""
    def evidence_counts(self, multiplicities: list[int] = ...) -> dict[str, int]: ...
    parent_coordinates: list[float]
    projection_failure: Optional[str]
    plane_uncertainty_over_rt: list[float]
    prevented_precipitation: list[int]
    solid_tests: list[SolidTest]
    unresolved_reasons: dict[str, int]
    descent: str
    """One of resolved_descent, no_witness, or undecided."""
    undecided: list[int]
    """Indices of trials without a usable sign outcome."""
    witnesses: list[StabilityTrial]
    supplied_minima: list[StabilityTrial]
    no_descent_in_trial_set: bool

    completed: bool
    """Whether the declared finite search completed; does not certify global stability."""
    message: str
    """Search conclusion and any stopping limitation."""
    trials: list[StabilityTrial]
    """Trial records in attempted order, including failed or unresolved trials."""
    candidate_coordinates: list[float]
    """Repaired candidate phase blocks in declaration order: supported log mole fractions, phase amount in mol and log packing. Includes an amount entry for every phase and omits multipliers and free-intensive coordinates; this is not a full CompiledSystem point."""
    standard_over_rt: list[float]
    """Length n of species standard Gibbs terms divided by RT, dimensionless, in component order."""
    plane_over_rt: list[float]
    """Length n of the tangent-plane coefficients divided by RT, dimensionless, in component order."""
    present_phases: list[dict[str, float]]
    """Named present-phase consistency quantities per phase; units follow native dictionary keys."""
    work: dict[str, float]
    """Counts for this finite search; absent keys have no retained count. root_calls counts density-solve attempts, root_evaluations counts energy evaluations inside those roots, and energy_evaluations counts all energy evaluations. These request-local interval counts are charged by the numerical owners independently of tracing. trial_invocations counts rooted, distinct trials admitted to direct evaluation or search; reconstruction_evaluations counts completed composition reconstructions. driver_invocations and trial_driver_invocations count shared-driver trial calls; iterations, evaluations and hessian_calls sum their returned work. trial_tangent_plane_invocations, trial_tangent_plane_iterations and trial_tangent_plane_newton_steps report the separate reduced tangent-plane search work. association_diagnostic_evaluations counts extra association diagnostics; finite_split_evaluations counts finite donor/split energy comparisons. All are counts; no elapsed time is retained.
    """

    first_numerical_failure: Optional[Convergence]
    """Earliest observed numerical refusal, separate from final convergence."""

    last_rank: Optional[NumericalRank]
    """Rank of the candidate amount correction, when measured."""

class DiscoveryRecord:
    """Retained candidate topology and the finite discovery sequence.

    Notes
    -----
    Discovery changes declared topology only through admitted finite witnesses and work limits. It does not supply a global equilibrium certificate.
    """
    mode: DiscoveryMode
    termination: str
    unsearched: list[str]
    completed: bool
    message: str
    failures: list[str]
    outer_points: list[list[float]]
    final_round: Optional[int]
    face_changes: list[int]
    declaration: Optional[EquilibriumProblem]
    """Final phase declaration; its phase order owns the returned candidate arrays."""
    candidate: EquilibriumResult
    """Retained candidate and its numerical evidence."""
    rounds: list[StabilityReport]
    """Stability reports in discovery-round order."""
    declarations: list[EquilibriumResult]
    """Attempted candidate solves in retained attempt order."""
    declaration_roles: list[str]
    """Role label per retained declaration attempt."""
    declaration_attempt_coordinates: list[list[float]]
    """Native attempted coordinates per declaration; preserved even when no state was admitted."""
    work: dict[str, float]
    """Accumulated search and shared-driver counts, using StabilityReport.work meanings. driver_invocations, iterations, evaluations and hessian_calls include declaration solves; declaration_invocations counts those driver calls and declaration_initialization_failures counts attempts that failed before invoking the driver. root_calls, root_evaluations and energy_evaluations are numerical-owner counts over the whole discovery request. Non-detailed capture now exposes spans and events previously hidden by the internal counting capture; detailed diagnostic records are unchanged. When a phase removal is attempted, removal_component_error_mol and removal_moiety_error_mol retain the latest maximum absolute component and moiety conservation errors in mol. No elapsed time is retained."""


def cooling_onset(compiled: CompiledSystem) -> tuple[EquilibriumResult, list[StabilityReport]]:
    """Run the native cooling-onset search for an admitted compiled declaration.

    Parameters
    ----------
    compiled : CompiledSystem
        Admitted native compiled system; its HelmholtzModel must remain alive.

    Returns
    -------
    tuple[EquilibriumResult, list[StabilityReport]]
        Tuple of the retained EquilibriumResult and ordered StabilityReports.

    Notes
    -----
    The native ALG-EQUILIBRIUM cooling-onset consumer owns eligible declarations, step selection and refusal. Reports retain the finite stability-search limits; no kinetic onset or global certificate is implied.
    """
    ...

class StabilityGridCoverage:
    """Composition coverage on one declared support and density side."""
    phase: PhaseSpec
    omitted_species: list[int]
    """Declared species removed by the parent's verified absences."""
    nodes: list[int]
    """Indices into the raw trials for all distinct planned nodes on this support and side."""
    planned: int
    visited: int
    admitted: int
    rounding_bound: float | None
    h: float | None
    mapping_allowance: float | None
    worst_gap: int | None
    nearest_admitted: int | None
    cause: str
    uninformative: bool

class StabilityGridResult:
    """Raw and refined TPD records for an explicit fixed-T/P grid request."""
    raw_attempts: int | None
    """Preflight count including duplicates, or None if that count overflowed."""
    ceiling: int
    coverage: list[StabilityGridCoverage]
    raw: StabilityReport
    refined: StabilityReport
    elapsed_seconds: float

def stability_grid(compiled: CompiledSystem, parent: EquilibriumResult, phases: list[PhaseSpec],
                   denominator: int, ceiling: int = 2048, refine: bool = False,
                   trial_budget: int | None = None) -> StabilityGridResult:
    """Evaluate a charge-neutral composition grid on explicit density sides.

    The raw ceiling applies before deduplication. The optional trial budget
    counts unique raw attempts followed by optional local refinements.
    Only independently pressure-closed raw grid nodes on the requested side
    contribute to coverage. See the stability and phase discovery guide.
    """
    ...

class GlobalStabilityReport:
    """Full evidence and additional finite-search work."""
    full: StabilityReport
    additional_witnesses: list[StabilityTrial]
    restarts: int
    iterations: int
    evaluations: int
    unresolved: int
    exhausted: bool

class StabilityInterval:
    """Outward-rounded endpoints in mol/m³."""
    lower: float
    upper: float

class CertifiedOutcome:
    """Variant-specific evidence. Fields absent from the native outcome are None."""
    verdict: str
    reason: str | None
    lower_bound: float | None
    delta: float | None
    boxes: int | None
    remaining_boxes: int | None
    rho: list[float] | None
    distance: StabilityInterval | float | None
    enclosure: StabilityInterval | None

def stability_test_global(compiled: CompiledSystem, central: EquilibriumResult,
                          options: StabilityOptions | None = None, *, restarts: int,
                          iterations: int, evaluations: int) -> GlobalStabilityReport:
    """Run Full and budget additional deflated restarts, iterations and evaluations."""
    ...

def stability_test_certified(model: HelmholtzModel, temperature: float, pressure: float,
                             composition: Sequence[float], density: float, *, boxes: int,
                             candidates: Sequence[Sequence[float]] = ...) -> CertifiedOutcome:
    """Test an exact parent (K, Pa, mole fractions, mol/m³) with partial density candidates."""
    ...

def stability_test(compiled: CompiledSystem, central: EquilibriumResult,
                   options: StabilityOptions = ...) -> StabilityReport:
    """Search declared tangent-plane trials around an admitted candidate.

    Parameters
    ----------
    compiled : CompiledSystem
        Admitted native compiled system; its HelmholtzModel must remain alive.
    central : EquilibriumResult
        Admitted candidate from the same compiled declaration.
    options : StabilityOptions
        Explicit finite trial supports, seeds and work limits.

    Returns
    -------
    StabilityReport
        StabilityReport with finite-search evidence, work and unresolved causes.

    Notes
    -----
    Resolved descent is a finite witness. No witness after a finite search is not a global stability proof; see ALG-STABILITY.
    """
    ...

class CriticalDeclaration:
    """Seed for the neutral critical-equation candidate.

    Notes
    -----
    The admitted critical cell has one free neutral phase with free T and P. A critical-equation root is not a stability certificate.
    """
    density_guess_mol_per_m3: float
    """Positive molar-density guess in mol/m^3."""
    mode_guess: list[float]
    """Optional unnormalized amount-perturbation vector in component order; empty selects the
    lowest seed mode.
    """
    def __init__(self) -> None:
        """Initialize CriticalDeclaration from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class EnvelopeCoordinate:
    """Dimensionless local coordinate selecting an envelope condition.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    LogTemperature: EnvelopeCoordinate
    """ln(T/(1 K))."""
    LogPressure: EnvelopeCoordinate
    """ln(P/(1 Pa))."""
    LogK: EnvelopeCoordinate
    """ln(x_incipient[k])-ln(x_feed[k]) for the selected component."""

class EnvelopeCondition:
    """One local equation used to trace an incipient phase envelope."""
    kind: EnvelopeCoordinate
    """Logarithmic local coordinate of the condition."""
    component: int
    """Component index used by LogK; ignored for LogTemperature and LogPressure."""
    target: float
    """Dimensionless target value of the selected logarithmic coordinate."""
    def __init__(self) -> None:
        """Initialize EnvelopeCondition from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class HelmholtzModeRecord:
    """Dimensionless normalized amount-Hessian spectrum and augmented-row numerical diagnostics."""
    eigenvalues: list[float]
    mode: list[float]
    zero_band: float
    condition_estimate: float
    backward_error: float
    rank: int

class SpinodalDeclaration(CriticalDeclaration):
    density_nodes: list[float]
    def __init__(self) -> None: ...

class SpinodalBracket:
    lower: float
    upper: float
    lower_eigenvalue: float
    upper_eigenvalue: float

class SpinodalSearch:
    brackets: list[SpinodalBracket]
    finite_limits: list[DensityDiagnosticPoint]
    unresolved_densities: list[float]
    lower: float
    upper: float
    seed: float
    geometric_cap: float
    evaluation_order: DerivativeOrder
    evaluations: int

class SpinodalRecord(HelmholtzModeRecord):
    search: SpinodalSearch
    normalized_null_residual: float

class CriticalRecord(HelmholtzModeRecord):
    """Necessary critical-equation candidate; no global phase stability certificate."""
    cubic: float
    """Dimensionless F_nnn contraction along the normalized amount mode."""

class ConditioningObservation:
    """Condition and local error evidence at the attributed numerical point."""
    operation: str
    basis: str
    norm: str
    method: str
    cause: str
    point_kind: str
    criterion: str
    dimension: int
    rank: int
    precision_bits: int
    attempt: int | None
    stage: int | None
    iteration: int
    threshold: float
    condition: float
    matrix_norm: float
    error: float
    criterion_value: float
    export_displacement: float
    coordinates: list[float]
    row_scale: list[float]
    column_scale: list[float]
    controls: list[float]
    phase: Optional[int]
    component: Optional[int]
    available: bool

class NumericalRank:
    """Most recent existing factorization's rank decision and relative threshold."""
    basis: str
    dimension: int
    rank: int
    threshold: float
    observation: ConditioningObservation
    first_conditioning_warning: Optional[ConditioningObservation]

class Quantity:
    """Comparison chart: linear, positive physical quantity, or stored logarithm."""
    Linear: Quantity
    Positive: Quantity
    LogPositive: Quantity

class ComparisonMode:
    """Strict ordinary allowance or the accepted conditional numerical-error rule."""
    Strict: ComparisonMode
    EstimatedError: ComparisonMode

class NumericalEstimate:
    """Local numerical-error radius in the stored quantity and its comparison chart."""
    absolute: float
    chart: float
    available: bool
    resolved: bool
    cause: str
    def __init__(self) -> None: ...

class ComparisonEligibility:
    """Original declaration, branch, inventory, residual and admission outcomes."""
    declaration: bool
    branch: bool
    phase_matching: bool
    inventory: bool
    residual_a: bool
    residual_b: bool
    admission_a: bool
    admission_b: bool
    def __init__(self) -> None: ...

class EquilibriumComparison:
    """Native judgment and differences; the caller retains the comparison operands."""
    judgment: str
    cause: str
    difference: float
    chart_difference: float
    radius_sum: float

class EquilibriumNumericalEstimates:
    """Requested local error estimates at the returned equilibrium point, not enclosures."""
    loading: NumericalEstimate

    basis: str
    cause: str
    source_reference_method: str
    rank: int
    dimension: int
    precision_bits: int
    threshold: float
    condition: float
    inverse_norm: float
    backward_error: float
    residuals: list[float]
    row_terms: list[float]
    row_inner: list[float]
    row_floor: list[float]
    physical_scale: list[float]
    temperature: NumericalEstimate
    pressure: NumericalEstimate
    densities: list[NumericalEstimate]
    packing: list[NumericalEstimate]
    composition: list[NumericalEstimate]
    amounts: list[NumericalEstimate]

def compare_equilibrium_quantity(
    quantity: Quantity, a: float, b: float, ordinary_allowance: float,
    estimate_a: NumericalEstimate, estimate_b: NumericalEstimate,
    eligibility: ComparisonEligibility, mode: ComparisonMode,
) -> EquilibriumComparison:
    """Apply the accepted ordinary or conditional comparison in the native owner."""
    ...

def project_numerical_estimate(value: float, mapped: float, radius: float, positive: bool, constant: bool) -> NumericalEstimate:
    """Project a native log or linear radius, including output displacement and rounding."""
    ...

def equilibrium_numerical_estimates(model: HelmholtzModel | IdealMoleFraction, result: EquilibriumResult) -> EquilibriumNumericalEstimates:
    """Estimate numerical error at the frozen returned state of the declared model."""
    ...

class FugacitySpec:
    phase: int
    species: int
    pa: float
    def __init__(self, phase: int, species: int, pa: float) -> None: ...

class PartialPressureSpec:
    phase: int
    species: int
    pa: float
    def __init__(self, phase: int, species: int, pa: float) -> None: ...

class WaterActivitySpec:
    phase: int
    solvent: int
    value: float
    def __init__(self, phase: int, solvent: int, value: float) -> None: ...

class PHSpec:
    phase: int
    hydrogen: int
    solvent: int
    value: float
    def __init__(self, phase: int, hydrogen: int, solvent: int, value: float) -> None: ...

class RedoxSpec:
    phase: int
    reaction: ReactionSpec
    nu_e: float
    standard_state_id: str
    solvent: int
    electrode_reference: str
    pe: float | None
    eh_v: float | None
    def __init__(self, phase: int, reaction: ReactionSpec, nu_e: float, standard_state_id: str, solvent: int, electrode_reference: str, pe: float | None, eh_v: float | None) -> None: ...

class LoadingRatioSpec:
    phase: int
    numerator: list[float]
    denominator: list[float]
    value: float
    def __init__(self, phase: int, numerator: list[float], denominator: list[float], value: float) -> None: ...

OpenConditionSpec: TypeAlias = FugacitySpec | PartialPressureSpec | WaterActivitySpec | PHSpec | RedoxSpec | LoadingRatioSpec

class TitrantSpec:
    name: str
    direction: list[float]
    lower_mol: float
    upper_mol: float
    seed_mol: float
    condition: OpenConditionSpec
    def __init__(self, name: str, direction: list[float], lower_mol: float, upper_mol: float, seed_mol: float, condition: OpenConditionSpec) -> None: ...

class ConditionEvaluation:
    actual: float
    raw: float
    residual: float
    raw_target_derivative: float

class ClosedResponse:
    matrix: list[list[float]]
    rank: int
    condition: float | None
    closed_condition: float | None

class EquilibriumProblem:
    """Declared fluid/reaction/solid equilibrium and extensive constraints.

    Notes
    -----
    Native compilation owns support, conservation, charge, rank and specification admission. Extensive constraints require the consumed species calorics; missing calorics are not inferred from an isothermal constant. See ALG-EQUILIBRIUM.
    """
    @property
    def solver_options(self) -> list[dict[str, Any]]:
        """Read or set effective named numerical solver settings.

        Returns
        -------
        list[dict[str, Any]]
            Named settings with values and provenance when read; None on assignment.
        """
        ...
    @solver_options.setter
    def solver_options(self, value: Mapping[str, float] | None) -> None:
        """Read or set effective named numerical solver settings.

        Parameters
        ----------
        value : Mapping[str, float] | None
            Optional mapping of admitted numerical setting names to values; None selects defaults.

        Returns
        -------
        None
            Named settings with values and provenance when read; None on assignment.
        """
        ...
    discovery: Optional[StabilityOptions]
    """Optional finite stability/discovery request; None retains the declared topology solve."""
    titrants: list[TitrantSpec]
    phases: list[PhaseSpec]
    """Fluid phase declarations in the order used by every phase array."""
    temperature: FreeValue
    """Fixed or free absolute temperature, K."""
    prescribed_liquid_composition: list[float] | None
    """Model-order mole fractions of the first liquid in a feed-free declaration."""
    pressure: FreeValue
    """Fixed or free system pressure, Pa."""
    feed: FeedSpec
    """Feed values with an explicit molar, mass or solvent-molality basis."""
    reactions: list[ReactionSpec]
    """Ordered reaction declarations and source targets."""
    standard_gibbs_j_per_mol: list[float]
    """Optional length-n supplied species Gibbs standards, J/mol in component_ids order; not
    independent of conflicting reaction targets.
    """
    topology_declared: bool
    """Whether the supplied phase topology is declared for the solve."""
    row_tolerance: float
    """Caller criterion applied to the maximum absolute classified row residual. Most rows are dimensionless; absent free-solid amount rows retain mol. Numerical floor admission is reported separately.
    """
    enthalpy_j: float | None
    """Optional extensive enthalpy specification in J on the absolute feed basis; not J/mol."""
    internal_energy_j: float | None
    """Total internal energy in J; UV has free T/P, specified volume and complete ideal records."""
    volume_m3: float | None
    """Optional total-volume target in m³ on the absolute feed basis; fixed T and solved P."""
    entropy_j_per_k: float | None
    """Optional extensive entropy specification in J/K on the absolute feed basis; not J/(mol K)."""
    enthalpy_j_per_mol: float | None
    entropy_j_per_mol_k: float | None
    internal_energy_j_per_mol: float | None
    volume_m3_per_mol: float | None
    """Molar targets are scaled by the resolved feed amount at compilation."""
    critical: Optional[CriticalDeclaration]
    spinodal: Optional[SpinodalDeclaration]
    """Optional neutral critical-equation declaration."""
    envelope: Optional[EnvelopeCondition]
    """Optional incipient envelope condition."""
    azeotrope: bool
    """Request the admitted binary bubble/dew azeotrope condition; feed composition is its seed."""
    neutral_reference: Optional[NeutralReferenceDeclaration]
    """Optional explicit solvent/path declaration for source-standard transfers."""
    solids: list[SolidSpec]
    """Solid declarations in the order used by solid_amounts and solid_affinity_decades."""
    def __init__(self) -> None:
        """Initialize EquilibriumProblem from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class InventoryBound:
    """Conservation-only upper-bound evidence for one species.

    Notes
    -----
    These bounds use conservation and nonnegative amounts only. They do not prove phase equilibrium or stability.
    """
    species: int
    """Component index in component_ids order."""
    status: str
    """Native classification of the bound and its witness; not a thermodynamic equilibrium result."""
    termination: str
    """Linear-program termination explanation."""
    maximum: Optional[float]
    """Maximum species amount in mol, or dimensionless mole fraction when fraction=True; None when
    unresolved or unbounded.
    """
    feed_normalized_amount: Optional[float]
    """Dimensionless maximum amount divided by feed_total for amount bounds; None for a fraction
    bound or unavailable result.
    """
    log_fraction: Optional[float]
    """Natural log of a positive maximum mole fraction, dimensionless; None for zero, amount mode
    or unavailable result.
    """
    balance_residual: float
    """Conservation residual magnitude on the native feed-normalized linear-program chart,
    dimensionless.
    """
    normalization_residual: float
    """Dimensionless fractional-chart normalization residual."""
    lower_bound_residual: float
    """Dimensionless lower-bound violation in the normalized linear program."""
    witness: list[float]
    """Linear-program witness in native column order; fraction mode includes its normalization
    variable, not just component molar amounts.
    """
    amounts_mol: list[float]
    """Finite reconstructed component amounts in mol, component_ids order, when available;
    otherwise empty.
    """
    finite_witness: list[float]
    """Witness of the finite-feasibility check in native normalized column order, or empty without
    an optimal finite witness.
    """
    limiting: bool
    """Whether the result is a limiting bound rather than an attained finite witness."""
    supported: bool
    """Whether the finite inventory can support this species."""
    floor: float
    """Caller-declared dimensionless inventory support floor."""
    lp_error: float
    """Dimensionless native linear-program error estimate; may be nonfinite if unresolved."""
    finite_residual: float
    """Dimensionless maximum finite-witness feasibility residual; may be nonfinite if unresolved."""
    feasibility_termination: str
    """Termination explanation for the finite-witness calculation."""

def inventory_bounds(compiled: CompiledSystem, species: Sequence[int], fraction: bool,
                     floor: float) -> list[InventoryBound]:
    """Bound species inventory using conservation and nonnegativity.

    Parameters
    ----------
    compiled : CompiledSystem
        Admitted native compiled system; its HelmholtzModel must remain alive.
    species : Sequence[int]
        Ordered component indices whose inventory bounds are requested.
    fraction : bool
        True requests dimensionless mole-fraction bounds; False requests absolute mol bounds.
    floor : float
        Finite nonnegative mole-fraction floor; must be zero when fraction=False. In fraction mode, the number of supported species times floor must not exceed one.

    Returns
    -------
    list[InventoryBound]
        One InventoryBound per requested species, preserving input order.

    Notes
    -----
    This calculation has no thermodynamic objective and supplies no phase-stability result.
    """
    ...

class RowKind:
    """Physical equation represented by a compiled equilibrium row.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    ReactionMolarity: RowKind
    """Direct logarithmic molarity mass action, dimensionless."""
    ReactionMassAction: RowKind
    """Direct logarithmic mole-fraction mass action, dimensionless."""
    Chemical: RowKind
    """Chemical-potential stationarity, normalized by RT."""
    Pressure: RowKind
    """Pressure equality in the native dimensionless row normalization."""
    SaturationPressure: RowKind
    """Declared target pressure, normalized by that pressure."""
    Moiety: RowKind
    """Conserved moiety balance normalized on the feed basis."""
    Electro: RowKind
    """Per-phase electroneutrality, dimensionless charge-number contraction."""
    Normalization: RowKind
    """Phase mole-fraction normalization, dimensionless."""
    PrescribedComposition: RowKind
    """Affine pin of one log mole fraction of the first liquid."""
    Enthalpy: RowKind
    """Extensive enthalpy specification in its native dimensionless normalization."""
    InternalEnergy: RowKind
    """Extensive internal energy specification divided by feed RT."""
    Entropy: RowKind
    """Extensive entropy specification in its native dimensionless normalization."""
    Volume: RowKind
    """Total extensive volume specification in its native dimensionless normalization."""
    CriticalMode: RowKind
    """Critical-mode null-vector equation, native dimensionless normalization."""
    CriticalNormalization: RowKind
    """Critical-mode normalization, dimensionless."""
    SpinodalMode: RowKind
    SpinodalNormalization: RowKind
    CriticalCubic: RowKind
    """Critical cubic-form condition, native dimensionless normalization."""
    EnvelopeCondition: RowKind
    """Selected dimensionless logarithmic envelope condition."""
    AzeotropeCondition: RowKind
    """Binary azeotrope composition equality, dimensionless."""
    Fugacity: RowKind
    PartialPressure: RowKind
    WaterActivity: RowKind
    PH: RowKind
    Redox: RowKind
    LoadingRatio: RowKind
    PhaseVolume: RowKind
    SolidAffinity: RowKind
    """Present free solid: -A_s/(RT), dimensionless. Absent free solid: n_s, in mol. Pinned(0) solids have no row."""
    CageNormalization: RowKind
    """Empty and occupied fractions sum to one for each cage."""
    CageOccupancy: RowKind
    """Log occupancy equilibrium for an admitted cage guest."""

class Row:
    """Identity of a defining or classification equation."""
    kind: RowKind
    """Physical equation family."""
    phase: int
    """Zero-based declared phase index where applicable; not meaningful for a system-wide row."""
    index: int
    """Family-specific component, conserved-balance, mode or solid ordinal; not a common species
    index for all rows.
    """
    eqid: str
    """Canonical equation-registry identity owning the row's mathematical definition."""

class PointEvaluation:
    """Defining rows, objective and numerical floor at a compiled point."""
    values: list[float]
    """Length m of defining-row residuals in CompiledSystem.rows order. Most rows are dimensionless; an absent free-solid row is its amount in mol."""
    objective: float
    """EOS physical potential in mol on the absolute feed basis: A/(RT) for TV and G/(RT) otherwise. Unavailable (NaN) for a prescribed liquid composition. Ideal activity models return zero. A value alone does not establish equilibrium."""
    floor: float
    """Dimensionless estimated residual floor at this point."""

class IdealMoleFraction:
    activity_basis: str
    solution_volume_m3: float | None
    unit_activity_solvent: str | None
    component_ids: list[str]
    charge_number: list[int]
    solver_options: list[dict[str, Any]]
    def __init__(self, component_ids: Sequence[str], charge_number: Sequence[int], solver_options: Mapping[str, float] | None = ..., activity_basis: str | None = ..., solution_volume_m3: float | None = ..., unit_activity_solvent: str | None = ...) -> None: ...


class SuperancillaryStop:
    """The construction limit or refusal that ended the certified interval."""
    RequestedLimit: SuperancillaryStop
    CriticalLimit: SuperancillaryStop
    DriverRefusal: SuperancillaryStop
    UnresolvedReference: SuperancillaryStop
    UnresolvedInterval: SuperancillaryStop

class SuperancillaryQueryCause:
    Available: SuperancillaryQueryCause
    OutsideCertifiedDomain: SuperancillaryQueryCause

class PureSaturationResult:
    """Pure equilibrium and implicit derivatives in (fixed T or P, active parameters)."""
    status: SolvedStateActionStatus
    available: bool
    message: str
    temperature_k: float
    pressure_pa: float
    liquid_density_mol_per_m3: float
    vapor_density_mol_per_m3: float
    first_derivative: float | None
    second_derivative: float | None
    gradient: list[float]
    hessian: list[float]
    """Upper triangle packed by column."""

def pure_saturation_pressure(model: HelmholtzModel, temperature_k: float, derivative_order: int = 0) -> PureSaturationResult: ...
def pure_saturation_temperature(model: HelmholtzModel, pressure_pa: float, derivative_order: int = 0) -> PureSaturationResult: ...
def pure_critical_temperature(model: HelmholtzModel) -> float | None: ...
def model_active_parameters(model: HelmholtzModel) -> list[ActiveParameter]: ...

class SaturationValues:
    """Pure-fluid coexistence densities (mol/m³) and pressure (Pa)."""
    @property
    def rho_L(self) -> float: ...
    @property
    def rho_V(self) -> float: ...
    @property
    def P_sat(self) -> float: ...

class SuperancillaryTemperatureQuery:
    @property
    def value(self) -> SaturationValues | None: ...
    @property
    def cause(self) -> SuperancillaryQueryCause: ...

class SuperancillaryPressureQuery:
    @property
    def value(self) -> float | None: ...
    @property
    def cause(self) -> SuperancillaryQueryCause: ...

class SuperancillaryErrors:
    """Sample maxima in liquid density, vapor density, pressure and inverse temperature order."""
    @property
    def discrepancy(self) -> list[float]: ...
    @property
    def reference_uncertainty(self) -> list[float]: ...
    @property
    def combined(self) -> list[float]: ...

class SuperancillaryStats:
    @property
    def driver_solves(self) -> int: ...
    @property
    def intervals(self) -> int: ...
    @property
    def validation_points(self) -> int: ...
    @property
    def minimum_precision_bits(self) -> int: ...
    @property
    def maximum_precision_bits(self) -> int: ...
    @property
    def build_seconds(self) -> float: ...

class SuperancillaryDomain:
    """Closed certified interval in K and Pa, with the critical candidate."""
    @property
    def T_min(self) -> float: ...
    @property
    def T_max(self) -> float: ...
    @property
    def P_min(self) -> float: ...
    @property
    def P_max(self) -> float: ...
    @property
    def T_critical(self) -> float: ...
    @property
    def P_critical(self) -> float: ...
    @property
    def rho_critical(self) -> float: ...

class Superancillary:
    """Immutable interpolant of pure saturation from the equilibrium driver."""
    @property
    def domain_violations(self) -> list[OutsideDomain] | None: ...
    @property
    def domain(self) -> SuperancillaryDomain | None: ...
    @property
    def observed_errors(self) -> SuperancillaryErrors: ...
    @property
    def build_stats(self) -> SuperancillaryStats: ...
    @property
    def stop(self) -> SuperancillaryStop: ...
    @property
    def stop_reason(self) -> str: ...
    def at_temperature(self, T: float) -> SuperancillaryTemperatureQuery: ...
    def temperature_at_pressure(self, P: float) -> SuperancillaryPressureQuery: ...
    def rho_L(self, T: float) -> float | None: ...
    def rho_V(self, T: float) -> float | None: ...
    def P_sat(self, T: float) -> float | None: ...
    def T_sat(self, P: float) -> float | None: ...

def build_superancillary(model: HelmholtzModel, T_min: float, T_max: float | None = None,
                         tolerance: float | None = None) -> Superancillary: ...

class CompiledSystem:
    """Admitted equilibrium chart and exact defining-equation readers.

    Notes
    -----
    The model must outlive this compiled object. The full point has d = primal_size + rank + charge_row_count entries: each fluid phase's log compositions, free amount when present and log packing; then free-solid amounts in solid declaration order; then mode and free-intensive coordinates where present; then dimensionless conserved and electrical multipliers. Free amounts use mol, free temperature uses K and free pressure uses Pa. See ALG-EQUILIBRIUM and equilibrium/formulation.md.
    """
    @property
    def rows(self) -> list[Row]:
        """Ordered defining/classification rows; this order owns residual and Jacobian rows."""
        ...
    def _phase_names(self) -> list[str]: ...
    @property
    def flash_pair(self) -> bool:
        """Whether targets select a state on the Gibbs equilibrium manifold for PV, PU, TH, TS, TU or HS."""
        ...
    pinned_count: int
    """Number of pinned fluid phases."""
    free_intensive_count: int
    """Number of solved temperature/pressure coordinates."""
    rank: int
    """Rank of the independent conserved-moiety basis, a count."""
    charge_row_count: int
    """Number of per-phase charge constraints."""
    primal_size: int
    """Number of primal state coordinates before conserved/electrical multipliers."""
    generic_nullity: int
    """Nullity measured at the generic seed; not a guarantee of rank at a solution."""
    feed_total: float
    """Total resolved feed amount in mol; one mol for MoleFractions."""
    feed_composition: list[float]
    """Resolved feed mole fractions in model component order."""
    has_ions: bool
    """Whether the admitted model contains charged species."""
    has_reaction: bool
    """Whether reaction declarations are present."""
    conserves_total_moles: bool
    """Whether the admitted stoichiometry conserves total molar amount."""
    last_rank: NumericalRank | None
    jacobian_rank: int
    """Defining-Jacobian rank measured at the generic point."""
    removed_species: list[int]
    """Component indices eliminated by exact inventory/support restrictions."""
    def solve_saturation(self) -> EquilibriumResult: ...

    def at_temperature(self, temperature: float) -> CompiledSystem:
        """Return a pure liquid–vapor saturation handle at the given temperature in K."""
        ...

    def solve(self) -> EquilibriumResult:
        """Solve this declaration from a fresh start through the native equilibrium driver."""
        ...
    def numerical_estimates(self, coordinates: Sequence[float], temperature: float, pressure: float,
                            amounts: Sequence[float], composition: Sequence[float], densities: Sequence[float],
                            packing: Sequence[float], prescribed_errors: Sequence[float] = ()) -> EquilibriumNumericalEstimates:
        """Estimate a frozen endpoint in this declaration.

        For a prescribed liquid, pass empty amounts. Optional prescribed_errors
        are model-order absolute errors in the supplied liquid mole fractions.
        """
        ...
    def coordinate_labels(self) -> list[str]:
        """Quantity and basis of each solved-chart coordinate, in coordinate order."""
        ...
    def jacobian_difference(self, point: Sequence[float], relative_step: float, tau: float,
                            kappa: float) -> list[DifferenceCheck]:
        """Compare each Jacobian entry with central differences of the rows (verification only)."""
        ...
    def generic_point(self) -> list[float]:
        """Construct the native generic chart seed.

        Returns
        -------
        list[float]
            Full point of length d in the compiled chart; a seed, not an equilibrium result.
        """
        ...
    def evaluate(self, point: Sequence[float]) -> PointEvaluation:
        """Evaluate native defining rows at a full chart point.

        Parameters
        ----------
        point : Sequence[float]
            Full native point in compiled chart order, length d including multipliers; not a flattened physical composition.

        Returns
        -------
        PointEvaluation
            PointEvaluation with m defining residuals, objective and floor.
        """
        ...
    def jacobian(self, point: Sequence[float]) -> list[float]:
        """Differentiate defining rows with respect to the full chart.

        Parameters
        ----------
        point : Sequence[float]
            Full native point in compiled chart order, length d including multipliers; not a flattened physical composition.

        Returns
        -------
        list[float]
            Flattened row-major (m, d) Jacobian; rows follow rows and columns follow the full point.
        """
        ...
    def lever_jacobian(self, point: Sequence[float]) -> list[float]:
        """Differentiate defining rows with respect to external physical controls.

        Parameters
        ----------
        point : Sequence[float]
            Full native point in compiled chart order, length d including multipliers; not a flattened physical composition.

        Returns
        -------
        list[float]
            Flattened row-major (m, 2+n+a) matrix in [T, P, feed amounts, active parameters] order; each column is row units per K, Pa, mol or native parameter unit.

        Notes
        -----
        A free T/P uses its solved state coordinate; the corresponding external control is unused. Source-reference lever requests retain native refusal limits. See ALG-ACTIONS.
        """
        ...
    def objective_gradient(self, point: Sequence[float]) -> list[float]:
        """Differentiate the native optimizer objective; feasibility cells return a zero vector.

        Parameters
        ----------
        point : Sequence[float]
            Full native point in compiled chart order, length d including multipliers; not a flattened physical composition.

        Returns
        -------
        list[float]
            Length d in full-point order. Gibbs cells differentiate G/(RT), in mol, with respect to each chart coordinate. Feasibility cells use a zero optimizer objective and do not differentiate PointEvaluation.objective.
        """
        ...
    def _row_series(self, path: Sequence[Sequence[float]], control: Sequence[float]) -> list[list[float]]: ...
    def _constraint_hessian(self, point: Sequence[float], multipliers: Sequence[float]) -> list[float]: ...
    def hessian(self, point: Sequence[float], constraint_multipliers: Sequence[float] = ...) -> list[float]:
        """Evaluate exact native Lagrangian curvature.

        Parameters
        ----------
        point : Sequence[float]
            Full native point in compiled chart order, length d including multipliers; not a flattened physical composition.
        constraint_multipliers : Sequence[float]
            Optional optimizer constraint multipliers in native constraint order; empty requests the default curvature.

        Returns
        -------
        list[float]
            Flattened row-major (d, d) optimizer Lagrangian Hessian in full-point order. Gibbs cells include G/(RT) curvature; feasibility cells have a zero objective and return constraint curvature only.
        """
        ...

    rank_records: list[NumericalRank]
    """Latest observed rank per named operation; no extra admission rule."""


class LinearSolveDiagnostics:
    point_kind: str
    """Local first-order error estimates in the named system's unscaled coordinates.

    Attributes
    ----------
    system : str
        Defining equations and coordinate basis.
    reason : str
        Precision limitation or rejected-attempt cause, when present.
    residual_norm : float
        Achieved infinity norm of the defining rows.
    evaluation_floor : float
        Estimated row-evaluation error, including association.
    jacobian_inverse_norm : float
        Infinity norm of the inverse in the original row and coordinate scales.
    condition_estimate : float
        Jacobian infinity norm times its inverse norm.
    forward_error_estimate : float
        Estimated absolute coordinate error; for log densities, expm1 gives relative density error.
    precision_bits : int
        Working significand bits.
    refinement_iterations : int
        Extended corrections actually taken.
    """
    system: str
    reason: str
    residual_norm: float
    evaluation_floor: float
    jacobian_inverse_norm: float
    condition_estimate: float
    forward_error_estimate: float
    precision_bits: int
    refinement_iterations: int

class DifferenceCheck:
    """One exact derivative against the native central difference of its value (verification only)."""
    label: str
    """Row and coordinate, solved-state observable, or property result compared."""
    status: str
    """passed, failed, nonfinite, unsupported_direction, neighbor_unavailable or branch_changed."""
    cause: str
    """Why a neighbor was unavailable: its convergence cause or stop; empty otherwise."""
    exact: float
    """Exact first-order action A in the value's unit per unit step."""
    difference: float
    """D = (f(+h) - f(-h)) / (2h)."""
    step: float
    """Scalar step h multiplying the direction."""
    roundoff: float
    """r = (e(+h) + e(-h)) / (2h) from each value's evaluation floor e."""
    ratio: float
    """|D - A| / (tau |A| + kappa r); 0 or inf for a zero allowance; NaN when nonfinite."""

class IpoptIterationRecord:
    """One Ipopt intermediate callback collected while DEBUG logging is enabled."""
    run: int
    """Ipopt run ordinal in the collecting thread, from 1."""
    iteration: IpoptIteration
    """The callback's existing iteration record."""

class IpoptIterations:
    """Collect this thread's Ipopt iteration records inside a ``with`` block."""
    records: list[IpoptIterationRecord]
    """Collected records in callback order."""
    def __init__(self) -> None: ...
    def __enter__(self) -> IpoptIterations: ...
    def __exit__(self, exc_type: object | None, exc_value: object | None, traceback: object | None) -> bool: ...

class IpoptIteration:
    """Last callback tuple in Ipopt's internal optimization and scaling basis."""
    mode: int
    """Ipopt callback mode, a count or mode ordinal."""
    iteration: int
    """Ipopt callback iteration, a count or mode ordinal."""
    line_search_trials: int
    """Ipopt callback line search trials, a count or mode ordinal."""
    objective: float
    """Unmodified Ipopt callback objective; units follow Ipopt's internal basis."""
    inf_pr: float
    """Unmodified Ipopt callback inf_pr; units follow Ipopt's internal basis."""
    inf_du: float
    """Unmodified Ipopt callback inf_du; units follow Ipopt's internal basis."""
    mu: float
    """Unmodified Ipopt callback mu; units follow Ipopt's internal basis."""
    step_norm: float
    """Unmodified Ipopt callback step_norm; units follow Ipopt's internal basis."""
    regularization: float
    """Unmodified Ipopt callback regularization; units follow Ipopt's internal basis."""
    alpha_du: float
    """Unmodified Ipopt callback alpha_du; units follow Ipopt's internal basis."""
    alpha_pr: float
    """Unmodified Ipopt callback alpha_pr; units follow Ipopt's internal basis."""

class IpoptPoint:
    """Original TNLP final point before polish; absent without finalization."""
    tnlp_coordinates: list[float]
    """Original TNLP tnlp coordinates; see ALG-TERMINATION for the chart."""
    coordinate_scale: list[float]
    """Original TNLP coordinate scale; see ALG-TERMINATION for the chart."""
    tnlp_lower_multipliers: list[float]
    """Original TNLP tnlp lower multipliers; see ALG-TERMINATION for the chart."""
    tnlp_upper_multipliers: list[float]
    """Original TNLP tnlp upper multipliers; see ALG-TERMINATION for the chart."""
    tnlp_constraint_multipliers: list[float]
    """Original TNLP tnlp constraint multipliers; see ALG-TERMINATION for the chart."""
    declaration: EquilibriumProblem
    """Originating declaration; it may differ from the returned state's declaration."""
    rows: list[Row]
    """Originating defining rows."""
    constraint_rows: list[int]
    """Indices into this point's own rows, in TNLP multiplier order."""
    objective_factor: float
    """Requested objective normalization, 1/feed_total; not applied again to the arrays."""

class IpoptDiagnostics:
    """Bounded observations of one invoked Ipopt attempt."""
    last: Optional[IpoptIteration]
    """Last callback tuple, or None if no callback ran."""
    first_restoration_iteration: Optional[int]
    """Observed first restoration iteration, or None when unavailable."""
    initialization_return: Optional[int]
    """Observed initialization return, or None when unavailable."""
    application_return: Optional[int]
    """Observed application return, or None when unavailable."""
    restoration_entries: int
    """Attempt-local restoration entries, a count."""
    callbacks: int
    """Attempt-local callbacks, a count."""
    warm_initialized: bool
    """Whether this attempt was warm initialized."""
    predicted: bool
    """Whether this attempt was predicted."""
    physical_amounts: bool
    """Whether this attempt was physical amounts."""
    failed_point: Optional[IpoptPoint]
    """Original TNLP tuple on unsuccessful termination, or None without one."""

class CriticalSearch:
    """Finite critical starts; original attempt first; every admitted root retained."""
    seeds: list[list[float]]
    """Attempted temperature [K] and molar density [mol/m^3]."""
    results: list[EquilibriumResult]
    """Ordered attempts, including failures and repeated critical candidates."""
    added_work: list[list[int]]
    """Cumulative added iterations, evaluations and Hessian callbacks after each attempt."""
    scheduled: int
    """Number of generated seeds; excludes the original declaration."""
    budget_exhausted: bool
    """Whether any shared allowance was spent; unattempted suffix stays unsearched."""
    selected: int | None
    """First admitted candidate when all admitted candidates agree within numerical estimates."""

class BranchEndCondition:
    LoadingFold: BranchEndCondition
    VaporMechanicalLimit: BranchEndCondition
    VaporKindRefused: BranchEndCondition

class BubbleBranchEnd:
    condition: BranchEndCondition
    feed_bracket_mol: tuple[float, float]
    """Witness feed amounts in continuation order."""
    limiting_feed_mol: list[float]
    limiting_pressure_pa: float

class HeldSpecies:
    phase: int
    species: int
    fraction: float
    chemical_row: float
    complementarity: float
    response: float | None


class Attempt:
    Cold: Attempt
    Warm: Attempt
    Newton: Attempt
    PhysicalAmounts: Attempt


class CoexistenceEnthalpyGap:
    """Vapor minus liquid enthalpy of a qualified pair at common temperature and pressure."""
    value: float
    temperature: float
    pressure: float
    liquid_composition: list[float]
    vapor_composition: list[float]
    quantity: str
    unit: str

class HydrateRefusal:
    ExcessPhase: HydrateRefusal
    Classification: HydrateRefusal

class CageSelection:
    """Outcome of one onset solve and the other structures' affinity checks."""
    Selected: CageSelection
    Rejected: CageSelection
    Undecided: CageSelection
    SolveFailed: CageSelection

def cage_onsets(model: HelmholtzModel, problem: EquilibriumProblem, component_ids: Sequence[str]
                ) -> list[tuple[str, CageSelection, dict[str, float | None], EquilibriumResult]]:
    """Solve and compare independent cage structures in name order."""

class EquilibriumResult:
    def base_message(self) -> str: ...
    def to_dict(self) -> dict[str, Any]: ...
    def to_json(self) -> str: ...
    def to_numpy(self) -> dict[str, Any]: ...
    def to_pandas(self) -> Any: ...
    def to_xarray(self) -> Any: ...
    titrant_names: list[str]
    titrant_amounts_mol: list[float]
    solved_feed_mol: list[float] | None
    condition_values: list[float]
    condition_residuals: list[float]
    pressure_reference: int | None
    voltage_references: list[int]
    confined_charge: list[float]
    def _local_pressures(self) -> list[float]: ...
    def relative_pressure_pa(self, phase: int) -> float: ...
    def voltage(self, reference: int, phase: int) -> float | None: ...
    def condition(self, descriptor: OpenConditionSpec) -> ConditionEvaluation: ...
    def condition_response(self, open: CompiledSystem, extents: Sequence[float]) -> ClosedResponse: ...
    declaration: EquilibriumProblem | None
    """Detached copy of the recorded declaration, if the solve recorded one."""
    def _belongs_to(self, model: HelmholtzModel) -> bool: ...

    held_species: list[HeldSpecies]
    attempts: list[DriverAttempt]
    attempt: Attempt
    domain_violations: list[OutsideDomain] | None
    critical_search: CriticalSearch | None
    """Failure-only pure critical starts and all candidate results, absent on an unchanged declared success."""
    rejected_reduction: EquilibriumResult | None
    recovery_stability: StabilityReport | None
    vanished_phase_stability: StabilityReport | None
    """Failure-only: trials of a vanished phase's kind and support from the declaration without it."""
    terminal_numerical_failure: Convergence | None
    last_full_evaluation: Convergence | None
    phase_pressures: list[float]
    phase_pressure_closures: list[DensityPressureClosure]

    """Solved phases and numerical evidence on the declared feed basis.

    Notes
    -----
    For discovery, discovery.declaration.phases owns the final phase ordering. Temperature/pressure are None and physical state lists are empty after a refused solve. Diagnostics can survive without a state. See ALG-EQUILIBRIUM; a successful local solve is not a global stability or physical-validation claim.
    """
    solver_settings: dict[str, float]
    """Effective named Ipopt settings; units and meanings follow the named solver option."""
    diagnostic_options_file: str
    """Native diagnostic options-file path, or an empty string without one."""
    linear_solver: str
    """Actual Ipopt linear solver name; empty when no Ipopt solve ran."""
    solver_options: list[dict[str, Any]]
    """Effective named Engine numerical settings and provenance."""
    discovery: Optional[DiscoveryRecord]
    """Finite discovery sequence, or None for an ordinary declared solve."""
    neutral_reference_diagnostics: list[NeutralReferenceReactionDiagnostic]
    """Reference-transfer evidence in declared reaction order where consumed."""
    success: bool
    """Whether the native solve admitted a state; does not establish global equilibrium or physical
    validation.
    """
    message: str
    """Native conclusion and refusal explanation."""
    solver_status: str
    """Optimizer termination name; separate from residual and topology admission."""
    temperature: Optional[float]
    """Resolved temperature in K, or None without an admitted state."""
    pressure: Optional[float]
    """Resolved pressure in Pa, or None without an admitted state."""
    amounts: list[float]
    """Length p of fluid phase amounts in mol on the feed basis, in declaration order; empty
    without a state.
    """
    fluid_amount_mol: float | None
    """Sum of the available fluid phase amounts in mol, excluding solids."""
    phase_fractions: list[float]
    """Fluid phase amounts divided by fluid_amount_mol in declaration order."""
    feed_composition: list[float]
    """Resolved feed mole fractions in model component order."""
    mole_fractions: list[float]
    """Flattened row-major (p, n) dimensionless mole fractions; entry phase*n+component, empty
    without a state.
    """
    molar_densities: list[float]
    """Length p of phase molar densities in mol/m^3, empty without a state."""
    packing_fractions: list[float]
    """Length p of dimensionless packing fractions, empty without a state."""
    multipliers: list[float]
    """Dimensionless conserved-moiety and electrical multipliers in compiled order."""
    electric_potential_difference_v: float | None
    """Second liquid potential minus first, in volts, when a shared ion determines it."""
    constraint_multipliers: list[float]
    """Gibbs cells: reconstructed extensive-objective multipliers for rows excluding Chemical, Pressure, SolidAffinity and CageOccupancy, preserving row order. Material, charge and cage normalization values are -feed_total*lambda, -phase_amount*phi and -N_H*nu*(1+ln theta_empty). Other retained rows are zero. Feasibility cells: raw Ipopt constraint multipliers, or zeros for a Newton result.
    """
    residuals: list[float]
    """Unclassified defining rows in rows order. Most are dimensionless; an absent free-solid row is its amount in mol."""
    classified_residuals: list[float]
    """Rows used for admission, including free-amount weighting and trace-inventory normalization where applicable. Most are dimensionless; absent free-solid amount rows retain mol.
    """
    coordinates: list[float]
    """Full native state chart including multipliers; follows the compiled point order and is not a
    flat physical composition array.
    """
    phase_count: int
    """Number p of declared fluid phases."""
    iterations: int
    """Iterations including retained seed sub-solves where the producer accumulates them."""
    evaluations: int
    """Native equilibrium evaluation count."""
    hessian_calls: int
    """Exact Hessian evaluation count."""
    objective: float
    """EOS physical potential at the retained candidate, in mol on the absolute feed basis: A/(RT) for TV and G/(RT) otherwise. Unavailable (NaN) for a prescribed liquid composition. Ideal activity models return zero."""
    reduced_hessian_minimum: float
    """Minimum eigenvalue of the native reduced Hessian; local curvature evidence, not a global
    certificate.
    """
    convergence: Convergence
    """Residual, effective criterion, floor and stopping evidence."""
    last_rank: NumericalRank | None
    """Most recent evaluated rank decision; its basis identifies the matrix."""
    numerical_estimates: EquilibriumNumericalEstimates | None
    """Endpoint estimates on detailed capture; None when unrequested."""
    linear_solve_diagnostics: LinearSolveDiagnostics | None
    """Reduced-system accuracy at the returned state, or explicitly rejected-attempt evidence on failure."""
    rows: list[Row]
    """Equation identities in residual order."""
    unknown_count: int
    """Full state-chart dimension including multipliers."""
    jacobian_rank: int
    """Reported defining-Jacobian rank."""
    generic_nullity: int
    """Nullity of the generic compiled chart."""
    requested_tolerance_met: Optional[bool]
    """Whether the finite final residual meets the caller criterion, or None without a finite final
    residual; floor convergence need not be True.
    """
    branch_end: BubbleBranchEnd | None
    topology_event: TopologyEvent
    """Vanished free phase, coincident pair, or classified bubble branch end."""
    topology_phase: Optional[int]
    """Index of the vanished phase or branch-end vapour, when available."""
    topology_pair: Optional[tuple[int, int]]
    """Declared phase-index pair for coalescence, or None without this event."""
    critical: Optional[CriticalRecord]
    spinodal: Optional[SpinodalRecord]
    """Critical-equation diagnostics, or None outside a retained critical candidate."""
    solid_diagnostic_coordinates: list[float]
    solid_classification_errors: list[float]
    """Projected amount errors in mol for present solids and log-affinity errors for absent solids. Empty without a projection."""
    hydrate_refusal: HydrateRefusal | None
    vanished_hydrate: EquilibriumResult | None
    solid_present: list[bool]
    solid_weak: list[bool]
    tied_with: list[list[str]]
    """Positive representatives sharing each inactive solid's conserved inventory and Gibbs cost."""
    solid_amounts: list[float]
    """Amount in mol per declared solid, declaration order; empty without retained solid values."""
    cage_occupancy: list[CageOccupancy | None]
    """In solid order. Theta follows each cage's guest order and uptake follows the first cage."""
    solid_affinity_decades: list[float]
    """Saturation index in log10 decades per declared solid; interpreted with solid amount and
    complementarity.
    """
    def identified_phase_states(self, compiled: CompiledSystem) -> list[DensityBranch]:
        """Matched stable root at each solved composition and density. Unspecified means no identified side."""
        ...

    def system_property(self, compiled: CompiledSystem, kind: SolvedStateObservableKind, *, molar: bool = False) -> SolvedStateActionResult:
        """System H, S, U or mechanical volume. Molar values use the equilibrium fluid amount."""
        ...

    def phase_caloric(self, compiled: CompiledSystem, phase: int, quantity: CaloricQuantity,
                      basis: CaloricBasis, mass: bool = False) -> float:
        """Read a phase caloric in the selected reference convention and SI units."""

    def coexistence_enthalpy_gap(self, compiled: CompiledSystem, liquid: int, vapor: int,
                                 *, mass: bool = False) -> CoexistenceEnthalpyGap:
        """Read the enthalpy gap at common T,P for the selected liquid and vapor phase ordinals."""

    def phase_mole_fractions(self, phase: int) -> list[float]:
        """Read one declared fluid phase composition.

        Parameters
        ----------
        phase : int
            Zero-based phase ordinal in the result declaration; invalid indices are refused.

        Returns
        -------
        list[float]
            Length n of dimensionless mole fractions in component_ids order.
        """
        ...

    first_numerical_failure: Optional[Convergence]
    """Earliest observed numerical refusal, separate from final convergence."""

    rank_records: list[NumericalRank]
    """Latest observed rank per named operation; no extra admission rule."""

    ipopt_diagnostics: Optional[IpoptDiagnostics]
    """Latest actually invoked Ipopt attempt, including initialization-only attempts."""

    recovered_ipopt_diagnostics: Optional[IpoptDiagnostics]
    """Earliest superseded restoration-bearing attempt."""


class TopologyEvent:
    """Candidate topology change detected by the native solve.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    None_: TopologyEvent
    """No vanished-phase or coincident-phase event detected."""
    PhaseDisappeared: TopologyEvent
    """First vanished free phase in declaration order."""
    PhasesCoalesced: TopologyEvent
    """First coincident pair in lexicographic phase-index order, if no free phase vanished."""
    BranchEnd: TopologyEvent

class ContinuationStop:
    """Terminal condition of a declared continuation or envelope trace.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    reached_target: ContinuationStop
    """Ordinary path reached its target, or an envelope trace completed its closing step."""
    initial_failure: ContinuationStop
    """No admitted starting state."""
    invalid_path: ContinuationStop
    """Path declarations or controls are inadmissible."""
    singular_jacobian: ContinuationStop
    """Required defining Jacobian is singular."""
    branch_lost: ContinuationStop
    """The declared density branch was lost."""
    phase_disappeared: ContinuationStop
    """A free phase vanished."""
    phases_coalesced: ContinuationStop
    """Two declared phases became coincident."""
    left_domain: ContinuationStop
    """The path left an admitted physical/source domain."""
    infeasible: ContinuationStop
    """A corrector could not satisfy the declared constraints; no global infeasibility proof."""
    nonfinite: ContinuationStop
    """A required path value is nonfinite."""
    stalled: ContinuationStop
    """The corrector or path stopped making admitted progress."""
    step_too_small: ContinuationStop
    """A halved retry step fell below minimum_step."""
    budget_exhausted: ContinuationStop
    """A step/work/retry budget was exhausted."""
    critical_endpoint: ContinuationStop
    """Envelope tracing reached its declared critical stopping condition."""
    held_species: ContinuationStop
    turning_point: ContinuationStop
    """Steps failed where the tangent's path component extrapolates to zero: a fold of the declared branch."""

class ContinuationOptions:
    """Step and retry controls for continuation and phase envelopes.

    Notes
    -----
    Envelope mode ignores initial_step and the target problem after the shared rejection of solids in either endpoint. Explicit T/P guesses are optional; absent free-intensive guesses use native initialization. After an accepted envelope step the predictor density error sizes the next step; retryable ordinary rejection halves it. A failed critical crossing, closing step or terminal refusal ends the trace with accepted states retained. See ALG-EQUILIBRIUM.
    """
    initial_step: float
    """Largest dimensionless fraction of the ordinary start-to-target path; rejected steps halve
    and accepted ordinary steps never grow. Ignored for envelope tracing.
    """
    minimum_step: float
    """Positive minimum step in the active path coordinate; a smaller halved step stops the trace."""
    max_steps: int
    """Maximum number of continuation steps, a count."""
    max_retries_per_step: int
    """Maximum consecutive retryable rejections; exceeding it stops with budget_exhausted and
    preserves the cause.
    """
    envelope_max_log_step: float
    """Maximum dimensionless envelope log-coordinate increment; bounds ordinary envelope steps."""
    envelope_straddle: float
    """Positive near-critical absolute log-K straddle threshold; requires 2*envelope_straddle <=
    envelope_max_log_step.
    """
    parameterization: str
    maximum_step: float | None
    resolution: float | None
    max_refinements: int
    initial_axis: str | None
    sign: float
    temperature_bounds: tuple[float, float] | None
    pressure_bounds: tuple[float, float] | None
    straddle: bool
    event_policy: EventPolicy | None
    monitor: MonitorOptions | None
    max_branches: int
    max_subsets: int
    work_limits: EquilibriumWorkLimits | None
    @overload
    def __init__(self) -> None:
        """Initialize ContinuationOptions from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    @overload
    def __init__(self, *, initial_step: float, minimum_step: float, max_steps: int, max_retries_per_step: int,
                 envelope_max_log_step: float = 0.0, envelope_straddle: float = 0.0,
                 parameterization: str = "natural",
                 maximum_step: float | None = None,
                 resolution: float | None = None,
                 max_refinements: int = 32,
                 initial_axis: str | None = None,
                 sign: float = 1.0,
                 temperature_bounds: tuple[float, float] | None = None,
                 pressure_bounds: tuple[float, float] | None = None,
                 straddle: bool = True,
                 event_policy: EventPolicy | None = None,
                 monitor: MonitorOptions | None = None,
                 max_branches: int = 8,
                 max_subsets: int = 16,
                 work_limits: EquilibriumWorkLimits | None = None) -> None:
        """Initialize ContinuationOptions from the declared inputs.

        Parameters
        ----------
        initial_step : float
            Initial value of ContinuationOptions.initial_step; see its attribute description for units and ordering.
        minimum_step : float
            Initial value of ContinuationOptions.minimum_step; see its attribute description for units and ordering.
        max_steps : int
            Initial value of ContinuationOptions.max_steps; see its attribute description for units and ordering.
        max_retries_per_step : int
            Initial value of ContinuationOptions.max_retries_per_step; see its attribute description for units and ordering.
        envelope_max_log_step : float
            Initial value of ContinuationOptions.envelope_max_log_step; see its attribute description for units and ordering.
        envelope_straddle : float
            Initial value of ContinuationOptions.envelope_straddle; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class CharacteristicCurve:
    """Homogeneous characteristic level, in the native enum convention."""
    Zeno: CharacteristicCurve
    Boyle: CharacteristicCurve
    Amagat: CharacteristicCurve
    Charles: CharacteristicCurve

class CharacteristicCause:
    """Physical or numerical reason for stopping one connected branch."""
    Bound: CharacteristicCause
    MechanicalLimit: CharacteristicCause
    Unstable: CharacteristicCause
    Singular: CharacteristicCause
    NonIsolated: CharacteristicCause
    NoBracket: CharacteristicCause
    Transversality: CharacteristicCause
    Domain: CharacteristicCause
    Evaluation: CharacteristicCause
    Resolution: CharacteristicCause
    StepBudget: CharacteristicCause

class CharacteristicRequest:
    """Physical (K, mol/m³) bounds and seed section with dimensionless direction and controls."""
    def __init__(self) -> None: ...
    curve: CharacteristicCurve
    composition: Sequence[float]
    scales: Sequence[float]
    lower: Sequence[float]
    upper: Sequence[float]
    start: Sequence[float]
    end: Sequence[float]
    direction: Sequence[float]
    options: ContinuationOptions
    tolerance: float

class CharacteristicLevel:
    """Pressure in Pa, scaled row and gradient, reduced mechanical slope and absolute error estimates."""
    pressure: float
    residual: float
    residual_error: float
    gradient: list[float]
    gradient_error: list[float]
    mechanical_slope: float
    mechanical_error: float

class CharacteristicPoint:
    """Homogeneous point in K and mol/m³ with projected error in scaled coordinates."""
    temperature: float
    molar_density: float
    level: CharacteristicLevel
    projected_error: float

class CharacteristicTrace:
    """One bounded branch, retained trials and stop evidence. Bracket pairs are ordered by section coordinate."""
    request: CharacteristicRequest
    stop: ContinuationStop
    cause: CharacteristicCause
    message: str
    points: list[CharacteristicPoint]
    rejected: list[CharacteristicPoint]
    last_finite: CharacteristicPoint | None
    invalid_trials: list[list[float]]
    first_numerical_failure: Convergence | None
    brackets: list[list[CharacteristicPoint]]
    mechanical_bracket: list[CharacteristicPoint] | None
    first_failure: CharacteristicCause | None
    first_message: str
    attempts: int
    accepted_steps: int
    retries: int
    evaluations: int
    domain_violations: list[OutsideDomain] | None

def trace_characteristic(model: HelmholtzModel, request: CharacteristicRequest) -> CharacteristicTrace:
    """Trace a bounded homogeneous characteristic level using ALG-CHARACTERISTIC."""
    ...

class ContinuationRequest:
    """Start, target and physical parameter endpoints of a native trace."""
    start_problem: EquilibriumProblem
    """Starting physical declaration; an envelope condition selects envelope tracing."""
    target_problem: EquilibriumProblem
    """Ordinary-path endpoint. Envelope tracing ignores it after the shared rejection of solids in either endpoint."""
    start_result: Optional[EquilibriumResult]
    """Optional admitted starting result on the same declaration, or None to solve the start."""
    options: ContinuationOptions
    """Declared steps, retry limits and envelope controls."""
    parameter_targets: Sequence[float]
    """Physical endpoint values in model active-parameter order, with each family's native units;
    empty means no parameter path.
    """
    def __init__(self) -> None:
        """Initialize ContinuationRequest from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...

class ContinuationResult:
    """Accepted states, work and terminal cause of a continuation."""
    def to_dict(self) -> dict[str, Any]: ...
    def to_json(self) -> str: ...
    def to_numpy(self) -> dict[str, Any]: ...
    def to_pandas(self) -> Any: ...
    def to_xarray(self) -> Any: ...
    domain_violations: list[OutsideDomain] | None
    success: bool
    """Whether the trace completed its declared success condition; inspect stop and retained
    states.
    """
    message: str
    """Trace conclusion or terminal refusal explanation."""
    stop: ContinuationStop
    """Terminal continuation condition."""
    path_values: list[float]
    """One dimensionless path fraction per accepted ordinary state, or the envelope condition
    target per accepted envelope state.
    """
    parameter_values: list[list[float]]
    """Physical active-parameter vector per accepted state only for a declared parameter path, in model active order and family units; empty for ordinary feed/intensive paths and envelope traces.
    """
    states: list[EquilibriumResult]
    """Accepted EquilibriumResults in path order; retained on later failure."""
    reached_path: float
    """Path fraction or envelope target of the last accepted corrector step, dimensionless; remains zero before the first accepted step, even when an initialized envelope has a nonzero starting target."""
    attempted_path: Optional[float]
    """Path fraction or envelope target of the most recent rejected attempt, retained across later accepted steps; None if no attempt was rejected."""
    event_phase: Optional[int]
    """Vanished phase index, or None without this topology event."""
    event_pair: Optional[tuple[int, int]]
    """Coalesced phase-index pair, or None without this event."""
    attempts: int
    """Number of attempted corrector steps."""
    accepted_steps: int
    """Number of accepted continuation steps."""
    retries: int
    """Number of rejected retry attempts."""
    last_result: Optional[EquilibriumResult]
    """Result retained from the most recent rejected attempt, possibly refused; None if no rejected attempt retained a result. The latest accepted result is in states."""
    cause_stop: Optional[ContinuationStop]
    """Underlying retry/terminal stop, or None when no distinct cause is retained."""
    cause_convergence: Optional[Convergence]
    """Underlying corrector convergence evidence, or None without a record."""
    cause_message: Optional[str]
    """Underlying refusal explanation, or None without a distinct cause."""
    conditions: list[EnvelopeCondition]
    """Envelope condition per accepted envelope state; empty for ordinary continuation."""
    critical_points: list[EquilibriumResult]
    """Critical-equation candidate results in encounter order, not globally validated critical
    points.
    """
    critical_seeds: list[list[float]]
    """Per-candidate [ln(T/(1 K)), ln(P/(1 Pa)), ln(rho/(1 mol/m^3))] seeds, dimensionless."""

    first_numerical_failure: Optional[Convergence]
    """Earliest observed numerical refusal, separate from final convergence."""

    rank_records: list[NumericalRank]
    """Latest observed rank per named operation; no extra admission rule."""

    ipopt_diagnostics: Optional[IpoptDiagnostics]
    """Latest actually invoked Ipopt attempt, including initialization-only attempts."""

    recovered_ipopt_diagnostics: Optional[IpoptDiagnostics]
    """Earliest superseded restoration-bearing attempt."""

    distance: list[float]
    tangents: list[ArcTangent]
    turns: list[TurningPoint]
    auxiliary: list[EquilibriumResult]
    rejected: list[EquilibriumResult]
    attempt_log: list[ArcAttempt]
    exhausted: str | None
    bracket: list[PathRecord] | None
    kernel: list[list[float]]
    branch_point: PathRecord | None
    lost_minimum: PathRecord | None
    unlocated: bool
    events: list[PathEvent]
    monitor: MonitorEvidence
    contacts: list[ContactBracket]
    metastable: list[PathRecord]
    event_status: EventStatus | None
    competing: list[tuple[Transition, int]]
    competing_lineages: list[int | None]
    incident_slope: tuple[float, float] | None
    work: PathWork

class SegmentResult(ContinuationResult):
    path: ContinuationResult


def continue_equilibrium(model: HelmholtzModel, request: ContinuationRequest) -> ContinuationResult:
    """Trace a declared equilibrium path or incipient phase envelope.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    request : ContinuationRequest
        Start/target declarations, physical parameter endpoints and explicit continuation controls.

    Returns
    -------
    ContinuationResult
        ContinuationResult retaining accepted states and the terminal cause.

    Notes
    -----
    Ordinary continuation follows the start-to-target path. Both endpoint declarations are first checked for unsupported solids; an envelope start then selects the native envelope controller and ignores the target declaration.
    """
    ...


class SolvedStateObservableKind:
    """Quantity extracted from the admitted equilibrium state.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Temperature: SolvedStateObservableKind
    """System temperature, K."""
    Pressure: SolvedStateObservableKind
    """System pressure, Pa."""
    PhaseAmount: SolvedStateObservableKind
    """Fluid phase amount, mol on the absolute feed basis."""
    PhaseComponentAmount: SolvedStateObservableKind
    """Component amount in one phase, mol."""
    PhaseMoleFraction: SolvedStateObservableKind
    """Component mole fraction in one phase, dimensionless."""
    PhaseVolume: SolvedStateObservableKind
    """Fluid phase volume, m^3."""
    PhaseMolarDensity: SolvedStateObservableKind
    """Fluid molar density, mol/m^3."""
    PhasePackingFraction: SolvedStateObservableKind
    """Phase packing fraction, dimensionless."""
    PhasePressure: SolvedStateObservableKind
    """EOS phase pressure, Pa."""
    PhaseResidualChemicalPotentialOverRt: SolvedStateObservableKind
    """Component residual chemical potential divided by RT, dimensionless."""
    PhaseProperty: SolvedStateObservableKind
    """Selected molar caloric property. Use PhaseLogFugacityCoefficient for a component ln(phi)."""
    PhaseLogActivity: SolvedStateObservableKind
    """ln[(rho*x_i/(1 mol/m^3))*exp(mu_res_i/(RT))], dimensionless on EOS_STANDARD_STATE_ID;
    excludes an added source-standard term.
    """
    PhaseGibbsMolarVolume: SolvedStateObservableKind
    """Gibbs-conjugate phase molar volume, m^3/mol; includes admitted source-standard pressure
    dependence.
    """
    SystemEnthalpy: SolvedStateObservableKind
    """Extensive system enthalpy, J on the absolute feed basis."""
    SystemEntropy: SolvedStateObservableKind
    """Extensive entropy, J/K, including present solids with caloric records."""
    SystemInternalEnergy: SolvedStateObservableKind
    """Extensive internal energy, J, on the same reference as phase internal energy."""
    SystemVolume: SolvedStateObservableKind
    """Mechanical volume of the equilibrium fluids and solids, m^3."""
    EquilibriumIsobaricHeatCapacity: SolvedStateObservableKind
    """Reacting equilibrium isobaric heat capacity normalized by feed mol, J/(mol K); not
    frozen-composition Cp.
    """
    SolidAmount: SolvedStateObservableKind
    """Solid amount in mol; phase selects the solid ordinal."""
    SolidSaturationIndex: SolvedStateObservableKind
    """Solid saturation index in log10 decades; phase selects the solid ordinal."""

    PhaseCompressibilityFactor: SolvedStateObservableKind
    """Z from the selected fluid phase's EOS pressure, dimensionless."""
    PhaseIsothermalCompressibility: SolvedStateObservableKind
    """Frozen-composition isothermal compressibility, 1/Pa."""
    PhaseIsobaricExpansivity: SolvedStateObservableKind
    """Frozen-composition isobaric expansivity, 1/K."""
    PhaseSpeedOfSound: SolvedStateObservableKind
    """Frozen-composition sound speed, m/s."""
    PhaseJouleThomsonCoefficient: SolvedStateObservableKind
    """Frozen-composition Joule–Thomson coefficient, K/Pa."""
    PhaseLogFugacityCoefficient: SolvedStateObservableKind
    """Natural log of one supported component's fugacity coefficient, dimensionless."""
    PhaseFraction: SolvedStateObservableKind
    """Selected phase moles divided by total fluid moles, dimensionless."""
    PhaseEnthalpy: SolvedStateObservableKind
    """Extensive fluid enthalpy contribution in J on the system reference basis."""
    Loading: SolvedStateObservableKind
    TitrantAmount: SolvedStateObservableKind
    ConditionValue: SolvedStateObservableKind
    PressureOffset: SolvedStateObservableKind
    ConfinedCharge: SolvedStateObservableKind
    PotentialDifference: SolvedStateObservableKind
    SolidEnthalpy: SolvedStateObservableKind
    """Extensive solid enthalpy contribution in J on the system reference basis."""

class SolvedStateObservable:
    """The phase responses, shares and outlet enthalpies require an explicit ordinal. Only ln(phi) also takes a component."""
    kind: SolvedStateObservableKind
    """Quantity and unit selected; see SolvedStateObservableKind."""
    phase: int | None
    """Fluid phase ordinal, or solid ordinal for SolidAmount, SolidSaturationIndex and SolidEnthalpy."""
    component: int | None
    """Model index for component observables. Legacy selectors default to zero."""
    property: PropertyObservable | None
    """PhaseProperty defaults to IdealEnthalpy. The seven phase responses and shares return None."""
    def __init__(self, kind: SolvedStateObservableKind, phase: int | None = None, component: int | None = None,
                 property: PropertyObservable | None = None) -> None:
        """Initialize SolvedStateObservable from the declared inputs.

        Parameters
        ----------
        kind : SolvedStateObservableKind
            Initial value of SolvedStateObservable.kind; see its attribute description for units and ordering.
        phase : int, optional
            Select a fluid phase for Z, compressibility, expansivity, sound speed, Joule–Thomson, ln(phi) and fluid share.
        component : int, optional
            Also required for PhaseLogFugacityCoefficient and rejected for the other six.
        property : PropertyObservable, optional
            Select the caloric property for PhaseProperty. The seven phase responses and shares reject this selector.

        Returns
        -------
        None
            None.
        """
        ...

class SolvedStateActionDirection:
    """Physical external increments for an implicit equilibrium action.

    Notes
    -----
    Every path variable is dimensionless, so first and mixed contractions retain observable units. Directions do not authorize differentiation through a support, topology or source-interval change.
    """
    temperature_k: float
    """External temperature increment in K; must be zero when temperature is solved."""
    pressure_pa: float
    """External pressure increment in Pa; must be zero when pressure is solved."""
    feed_amounts_mol: list[float]
    """Length n of feed-amount increments in mol, component order; not mole-fraction increments."""
    active_parameters: list[float]
    """Physical parameter increments in model active order, each family's native units."""
    reaction_coefficients: list[list[float]]
    """One [da, db, dc, dd] vector per declared reaction law, or empty for no source motion; units
    are 1, K, 1 and 1/K, evaluated along the temperature path.
    """
    enthalpy_j: float
    """Increment of the extensive enthalpy target in J."""
    internal_energy_j: float
    """Internal-energy target increment in J."""
    volume_m3: float
    """Total-volume target direction in m³; zero if no volume target is declared."""
    entropy_j_per_k: float
    """Increment of the extensive entropy target in J/K."""
    condition_targets: list[float]
    pressure_offsets_pa: list[float]
    phase_volumes_m3: list[float]
    solid_log_k: list[float]
    """Source ln K increments per declared solid at fixed T, or empty."""
    enthalpy_j_per_mol: float
    entropy_j_per_mol_k: float
    internal_energy_j_per_mol: float
    volume_m3_per_mol: float
    def __init__(self, temperature_k: float, pressure_pa: float, feed_amounts_mol: Sequence[float],
                 active_parameters: Sequence[float], reaction_coefficients: Sequence[Sequence[float]] = ...,
                 enthalpy_j: float = ..., entropy_j_per_k: float = ..., volume_m3: float = ..., internal_energy_j: float = ...,
                 *, enthalpy_j_per_mol: float = ..., entropy_j_per_mol_k: float = ..., volume_m3_per_mol: float = ...,
                 internal_energy_j_per_mol: float = ..., condition_targets: Sequence[float] = ...,
                 pressure_offsets_pa: Sequence[float] = ..., phase_volumes_m3: Sequence[float] = ...) -> None:
        """Initialize SolvedStateActionDirection from the declared inputs.

        Parameters
        ----------
        temperature_k : float
            Initial value of SolvedStateActionDirection.temperature_k; see its attribute description for units and ordering.
        pressure_pa : float
            Initial value of SolvedStateActionDirection.pressure_pa; see its attribute description for units and ordering.
        feed_amounts_mol : Sequence[float]
            Initial value of SolvedStateActionDirection.feed_amounts_mol; see its attribute description for units and ordering.
        active_parameters : Sequence[float]
            Initial value of SolvedStateActionDirection.active_parameters; see its attribute description for units and ordering.
        reaction_coefficients : Sequence[Sequence[float]]
            Initial value of SolvedStateActionDirection.reaction_coefficients; see its attribute description for units and ordering.
        enthalpy_j : float
            Initial value of SolvedStateActionDirection.enthalpy_j; see its attribute description for units and ordering.
        volume_m3 : float
            Total-volume target direction in m³.
        entropy_j_per_k : float
            Initial value of SolvedStateActionDirection.entropy_j_per_k; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class SolvedStateActionRequest:
    """Observables and ordered directions for one implicit mixed action.

    Notes
    -----
    solved_state_first_actions is the separate batching operation for independent first directions. Availability depends on the selected energy order, reference terms and branch regularity; see ALG-ACTIONS.
    """
    observables: list[SolvedStateObservable]
    """Ordered quantity selections; each result follows this order."""
    directions: list[SolvedStateActionDirection]
    """Ordered physical increments for the mixed contraction, not independent first-order batches."""
    def __init__(self, observables: Sequence[SolvedStateObservable],
                 directions: Sequence[SolvedStateActionDirection]) -> None:
        """Initialize SolvedStateActionRequest from the declared inputs.

        Parameters
        ----------
        observables : Sequence[SolvedStateObservable]
            Initial value of SolvedStateActionRequest.observables; see its attribute description for units and ordering.
        directions : Sequence[SolvedStateActionDirection]
            Initial value of SolvedStateActionRequest.directions; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class SolvedStateActionStatus:
    """Availability or refusal cause for an implicit solved-state action.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Available: SolvedStateActionStatus
    """Requested quantity is available on the admitted branch."""
    CentralSolveUnavailable: SolvedStateActionStatus
    """No admitted central equilibrium state is available."""
    FreeCageHydrate: SolvedStateActionStatus
    """Solved-state actions are unavailable for a free cage hydrate declaration."""
    DefiningEquationsNotSatisfied: SolvedStateActionStatus
    """The central defining-row residual fails action admission."""
    PhaseBoundaryNotDifferentiable: SolvedStateActionStatus
    """A vanished-phase boundary does not admit the requested local derivative."""
    NonuniqueCoalescedPhases: SolvedStateActionStatus
    """Coincident phase labels make the requested derivative nonunique."""
    RankDeficient: SolvedStateActionStatus
    """The defining Jacobian lacks full required rank."""
    NonfiniteJacobian: SolvedStateActionStatus
    """A required defining-Jacobian entry is nonfinite."""
    LinearSolveResidual: SolvedStateActionStatus
    """The implicit linear solve fails its residual criterion."""
    SupportChange: SolvedStateActionStatus
    """Requested derivative leaves the admitted composition support or meets a singular insertion."""
    IonicInsertion: SolvedStateActionStatus
    """Requested charged insertion is unavailable on an ion-free support."""
    EnergyOrderUnavailable: SolvedStateActionStatus
    """The requested action needs an energy order not supplied by this consumer."""
    DensityUnavailable: SolvedStateActionStatus
    """A required pressure-closed density is unavailable."""
    PressureSingular: SolvedStateActionStatus
    """The pressure-density slope does not admit the requested implicit action."""
    AssociationSingular: SolvedStateActionStatus
    """The implicit association-site Jacobian is singular."""
    AssociationIllConditioned: SolvedStateActionStatus
    """Association-site conditioning fails the declared criterion."""
    AssociationResidual: SolvedStateActionStatus
    """The association residual does not meet its admission criterion."""
    MissingThermochemistry: SolvedStateActionStatus
    """Required species thermochemistry is absent."""
    ReferenceUnavailable: SolvedStateActionStatus
    """A consumed source-reference value or derivative is unavailable."""
    OutsideInterval: SolvedStateActionStatus
    """Temperature lies outside a required source interval."""
    ThermalBoundary: SolvedStateActionStatus
    """Requested thermal derivative crosses an unqualified source-interval endpoint."""
    CentralPropertyUnavailable: SolvedStateActionStatus
    """The central observable is unavailable."""
    Nonfinite: SolvedStateActionStatus
    """A required value or derivative is nonfinite."""
    IllConditioned: SolvedStateActionStatus
    """The defining system fails the declared conditioning criterion."""

class SolvedStateActionResult:
    """Central observable and admitted mixed implicit contraction."""
    observable: SolvedStateObservable
    """Requested quantity and phase/component selection."""
    unit: str
    """Physical unit shared by value and action; path variables are dimensionless."""
    order: int
    """Number of contracted directions, a derivative-order count."""
    value: Optional[float]
    """Central observable in unit, or None if unavailable; may survive an unavailable outer action."""
    action: Optional[float]
    """Mixed contraction in unit, or None with the status cause."""
    status: SolvedStateActionStatus
    """Availability or specific refusal cause."""
    property_diagnostics: Optional[PropertyActionDiagnostics]
    """Consumed homogeneous-property work/conditioning, or None when none is retained."""
    diagnostic_message: Optional[str]
    """Specific native action/reference refusal explanation, or None without one."""

class SolvedStateActionDiagnostics:
    """Defining-equation conditioning and shared implicit work."""
    equation_count: int
    """Number of defining equations."""
    state_dimension: int
    """Number of full compiled state coordinates."""
    maximum_energy_order: int
    """Maximum required Helmholtz derivative order."""
    state_factorizations: int
    """Number of shared defining-Jacobian factorizations."""
    linear_solves: int
    """Number of implicit linear solves."""
    rank: Optional[int]
    """Numerical defining-Jacobian rank, or None without an admitted factorization."""
    condition_estimate: Optional[float]
    """Dimensionless condition estimate, or None when unavailable."""
    maximum_linear_residual: Optional[float]
    """Maximum dimensionless normalized implicit linear residual, or None without a solve."""
    central_residual: Optional[float]
    """Dimensionless central defining-row residual, or None without a retained evaluation."""
    central_floor: Optional[float]
    """Dimensionless estimated central residual floor, or None without an estimate."""

class SolvedStateActionBatch:
    """Ordered solved-state actions sharing one prepared center."""
    domain_violations: list[OutsideDomain] | None
    results: list[SolvedStateActionResult]
    """Per-observable results in request order, each with its own cause and units."""
    diagnostics: SolvedStateActionDiagnostics
    """Shared defining-equation work and conditioning."""

class BoundaryKind:
    """Change in the named phase or solid along the oriented path."""
    PhaseAppears: BoundaryKind
    PhaseDisappears: BoundaryKind
    SolidOnset: BoundaryKind
    SolidExhausted: BoundaryKind

class BoundarySide:
    """Requested one-sided actions in path order."""
    Before: BoundarySide
    After: BoundarySide
    Both: BoundarySide

class BoundaryQuantity:
    """Amount per feed mol, dimensionless stationary TPD or negative SI in decades."""
    FluidAmountFraction: BoundaryQuantity
    SolidAmountFraction: BoundaryQuantity
    StationaryTPD: BoundaryQuantity
    NegativeSaturationIndex: BoundaryQuantity

class BoundaryStatus:
    """Origin of an input boundary or outcome of the local crossing test."""
    Supplied: BoundaryStatus
    Located: BoundaryStatus
    Unlocated: BoundaryStatus
    Transverse: BoundaryStatus
    GrazingEvent: BoundaryStatus
    InconsistentEventSide: BoundaryStatus
    SimultaneousEvents: BoundaryStatus
    CoalescedPhases: BoundaryStatus
    SingularJacobian: BoundaryStatus
    Unavailable: BoundaryStatus

class BoundaryIndicator:
    """Signed slope and absolute error contributions per arc or named control unit."""
    quantity: BoundaryQuantity
    value: float | None
    slope: float | None
    error: float | None
    correction: float
    floor: float
    defect: float
    center: float
    arithmetic: float
    inner: float
    status: SolvedStateActionStatus
    cause: str
    resolved: bool
    """Whether the slope interval excludes zero."""

class BoundaryBranch:
    """One adjacent declaration, projected from the pinned state when omitted."""
    declaration: EquilibriumProblem | None
    indicator: BoundaryIndicator
    actions: SolvedStateActionBatch | None
    path_rate: float | None
    """External path coordinate change per unit of oriented arclength."""
    def __init__(self, declaration: EquilibriumProblem | None = None) -> None: ...

class BoundaryPath:
    """External motion, optional absolute direction errors and path markers."""
    direction: SolvedStateActionDirection
    uncertainty: SolvedStateActionDirection | None
    lever: float | None
    arclength: float | None
    def __init__(self, direction: SolvedStateActionDirection, uncertainty: SolvedStateActionDirection | None = None,
                 lever: float | None = None, arclength: float | None = None) -> None: ...

class BoundaryControls:
    """Absolute control radii or a signed locating column in K, Pa and feed mol."""
    temperature_k: float
    pressure_pa: float
    feed_amounts_mol: list[float]
    def __init__(self, temperature_k: float, pressure_pa: float, feed_amounts_mol: Sequence[float]) -> None: ...

class BoundaryEvent:
    """Pinned equilibrium and both adjacent branches of one named switch."""
    kind: BoundaryKind
    name: str
    boundary: EquilibriumResult
    path: BoundaryPath
    before: BoundaryBranch
    after: BoundaryBranch
    side: BoundarySide
    bracket: tuple[float, float] | None
    status: BoundaryStatus
    cause: str
    locator_radii: BoundaryControls | None
    locator: BoundaryControls | None
    center_radii: BoundaryControls | None
    """Effective center errors after the pinned solve."""
    def __init__(self, kind: BoundaryKind, name: str, boundary: EquilibriumResult, path: BoundaryPath, *,
                 before: BoundaryBranch = ..., after: BoundaryBranch = ..., side: BoundarySide = ...,
                 bracket: tuple[float, float] | None = None, status: BoundaryStatus = ..., cause: str = "",
                 locator_radii: BoundaryControls | None = None, locator: BoundaryControls | None = None) -> None: ...

class BoundaryLocation:
    """Local change of the named coordinate along theta, in lambda units per theta unit."""
    coordinate: str
    lambda_: BoundaryPath
    theta: BoundaryPath
    denominator: BoundaryIndicator
    numerator: BoundaryIndicator
    action: float | None
    cause: str
    def __init__(self, coordinate: str, lambda_: BoundaryPath, theta: BoundaryPath) -> None: ...

class BoundaryActions:
    """Crossing evidence, independent branch actions and optional relocation."""
    event: BoundaryEvent
    location: BoundaryLocation | None
    domain_violations: list[OutsideDomain] | None

def boundary_actions(compiled: CompiledSystem, event: BoundaryEvent, observables: Sequence[SolvedStateObservable],
                     location: BoundaryLocation | None = None) -> BoundaryActions:
    """Evaluate one-sided actions per oriented unit arclength using pinned phase ordinals."""
    ...

class SolidBoundaryBranch:
    """One classified limit. Slopes and actions use the forward external coordinate."""
    entering: list[int]
    entering_names: list[str]
    amount_slopes: list[float]
    """Derivatives of normalized crystal amounts (mol per mol of feed)."""
    dual_slopes: list[float]
    """Derivatives of negative natural-log supersaturation."""
    slope_errors: list[float]
    """Absolute projected errors of the entering amount or inactive dual slope."""
    rank: int
    backward_error: float
    degenerate: bool
    path_rate: float | None
    actions: SolvedStateActionBatch | None
    cause: str

class SolidSolutionFamily:
    """Feasible vertices, null directions and invariant linear totals on a singular face."""
    vertices: list[int]
    null_space: list[list[float]]
    invariants: list[list[float]]
    totals: list[float]

class SolidBoundarySide:
    """All incident branches on one side, including singular solution families."""
    branches: list[SolidBoundaryBranch]
    families: list[SolidSolutionFamily]
    complete: bool
    degenerate: bool
    nonunique: bool
    cause: str

class SolidBoundaryActions:
    """Common center, reduced complementarity system and both sets of limiting actions."""
    boundary: EquilibriumResult
    weak_solid_names: list[str]
    forcing_h: list[float]
    reduced_matrix_m: list[list[float]]
    feed_scale: float
    slope_basis: str
    center_radii: BoundaryControls | None
    before: SolidBoundarySide
    after: SolidBoundarySide
    status: BoundaryStatus
    cause: str
    domain_violations: list[OutsideDomain] | None

def solid_lcp(forcing_h: Sequence[float], reduced_matrix_m: Sequence[Sequence[float]]) -> SolidBoundarySide:
    """Solve the reduced solid complementarity problem in normalized amount units."""
    ...

def solid_boundary_actions(compiled: CompiledSystem, boundary: EquilibriumResult, weak_solid_names: Sequence[str],
                           path: BoundaryPath, observables: Sequence[SolvedStateObservable], locators: Sequence[BoundaryControls],
                           locator_radii: BoundaryControls | None = None) -> SolidBoundaryActions:
    """Resolve simultaneous weak-solid events in a pinned TP declaration."""
    ...

def solved_state_difference(compiled: CompiledSystem, central: EquilibriumResult,
                            observables: Sequence[SolvedStateObservable], direction: SolvedStateActionDirection,
                            step: float, tau: float, kappa: float) -> list[DifferenceCheck]:
    """Compare first-order solved-state actions with central differences of re-solved neighbors (verification only)."""
    ...

def solved_state_actions(compiled: CompiledSystem, central: EquilibriumResult,
                         request: SolvedStateActionRequest) -> SolvedStateActionBatch:
    """Contract implicit equilibrium derivatives on one admitted branch.

    Parameters
    ----------
    compiled : CompiledSystem
        Admitted native compiled system; its HelmholtzModel must remain alive.
    central : EquilibriumResult
        Admitted result from the same compiled declaration.
    request : SolvedStateActionRequest
        Ordered observables and physical mixed directions.

    Returns
    -------
    SolvedStateActionBatch
        SolvedStateActionBatch in observable order with per-action availability.

    Notes
    -----
    Contractions use dimensionless path variables and retain observable units. This operation does not reinterpret mixed directions as independent first-action batches. See ALG-ACTIONS.
    """
    ...
def solved_state_first_actions(compiled: CompiledSystem, central: EquilibriumResult,
                               observables: Sequence[SolvedStateObservable],
                               directions: Sequence[SolvedStateActionDirection]) -> list[SolvedStateActionBatch]:
    """Evaluate independent first directions at one shared solved center.

    Parameters
    ----------
    compiled : CompiledSystem
        Admitted native compiled system; its HelmholtzModel must remain alive.
    central : EquilibriumResult
        Admitted result from the same compiled declaration.
    observables : Sequence[SolvedStateObservable]
        Ordered solved-state quantity selections.
    directions : Sequence[SolvedStateActionDirection]
        Independent physical first directions; these are separate columns, not one mixed contraction.

    Returns
    -------
    list[SolvedStateActionBatch]
        One SolvedStateActionBatch per direction in input order.
    """
    ...
def linear_solver() -> str:
    """Read the explicit solver selection or the automatic sparse fallback.

    Returns
    -------
    str
        Linear solver name. Each result records its effective per-attempt backend.
    """
    ...
def salt_solute_molalities(model: HelmholtzModel, solvent: int, salts: Mapping[str, tuple[Mapping[int, int], float]]) -> list[float]:
    """Expand named neutral ion formulas to species molalities in component order."""
    ...

def feed_inventory(model: HelmholtzModel, feed: FeedSpec) -> tuple[list[float], float]: ...
def feed_composition(model: HelmholtzModel, feed: FeedSpec) -> list[float]: ...

@overload
def compile_problem(model: IdealMoleFraction, problem: EquilibriumProblem) -> CompiledSystem: ...

@overload
def compile_problem(model: HelmholtzModel, problem: EquilibriumProblem, component_ids: Sequence[str] = ...) -> CompiledSystem:
    """Admit and compile the physical equilibrium declaration.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    problem : EquilibriumProblem
        Native physical declaration with ordered phases, feed, reactions, solids and constraints.

    Returns
    -------
    CompiledSystem
        CompiledSystem with rows, native chart and structural rank evidence.

    Notes
    -----
    Invalid support, units, charge, rank or constraint combinations are refused before solving. Keep model alive while the compiled object is used.
    """
    ...
def equilibrium_asl_record(document: ParameterDocument, model: HelmholtzModel, problem: EquilibriumProblem,
                           continuation: ContinuationOptions, feed_offset: Sequence[float],
                           feed_matrix: Sequence[Sequence[float]], anchor_controls: Sequence[float],
                           identity_component: int, minimum_gap: float, *, warm_start: bool = False, candidate_solids: bool = False) -> str:
    """Serialize ``document`` with the model's native declarations and the feed map; ``epcsaft.equilibrium.asl_record`` owns the arguments."""
    ...
def property_asl_record(document: ParameterDocument, model: HelmholtzModel, require_phase_identity: bool,
                        solids: Sequence[SolidSpec], neutral_reference: NeutralReferenceDeclaration | None,
                        solvent: str | None = None) -> str:
    """Serialize ``document`` with the model's native declarations; ``epcsaft.eos.property_asl_record`` owns the arguments."""
    ...
def caloric_asl_rows() -> dict[str, int]:
    """Return the independent pressure-caloric callback selectors."""
    ...
def property_asl_rows(model: HelmholtzModel, solid_count: int) -> dict[str, int]:
    """Return the native property selectors, including reserved rows."""
    ...
def phase_margin_asl_record(document: ParameterDocument, model: HelmholtzModel, parent: PhaseKind, trial: PhaseKind,
                            support: Sequence[int], composition: Sequence[float]) -> str:
    """Serialize a declared neutral trial with positive starting amounts in support order."""
    ...

def ionic_reference_asl_record(document: ParameterDocument, model: HelmholtzModel, solvent_fractions: Sequence[float],
                               ions: tuple[int, int], stoichiometry: tuple[int, int]) -> str:
    """Serialize the model snapshot and ion-free solvent declaration for ASL."""
    ...
def sensitivity(compiled: CompiledSystem, point: Sequence[float], lever: Sequence[float]) -> list[float]:
    """Solve the native implicit first-sensitivity equations.

    Parameters
    ----------
    compiled : CompiledSystem
        Admitted native compiled system; its HelmholtzModel must remain alive.
    point : Sequence[float]
        Full native point in compiled chart order, length d including multipliers; not a flattened physical composition.
    lever : Sequence[float]
        Length 2+n+a of physical increments in [T (K), P (Pa), feed (mol), active parameter] order, optionally extended by [da, db, dc, dd] per reaction and extensive H (J), S (J/K) increments.

    Returns
    -------
    list[float]
        Length d of state-coordinate actions, or an empty list when the defining solve is singular or not admitted.

    Notes
    -----
    Solves J dy = -F_controls dcontrols using exact native columns. An empty result is unavailable sensitivity, not a zero derivative.
    """
    ...
@overload
def solve_equilibrium(
    model: HelmholtzModel,
    problem: EquilibriumProblem,
    start: Optional[EquilibriumResult] = ...,
    component_ids: Sequence[str] = ...,
    work_limit: int | None = None,
    *,
    branch_end_work_limit: int | None = None,
    prepared: CompiledSystem | None = None,
) -> EquilibriumResult:
    """Solve the declared equilibrium problem natively.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    problem : EquilibriumProblem
        Native physical declaration; phase order owns result arrays.
    start : Optional[EquilibriumResult]
        Optional compatible admitted result used only as a seed.
    component_ids : Sequence[str]
        Species identifiers in model order for declared composition-bound stall messages.

    Returns
    -------
    EquilibriumResult
        EquilibriumResult with admitted physical state or retained refusal diagnostics.

    Notes
    -----
    Uses the native equilibrium driver, exact derivatives and declared numerical settings. A returned success is local numerical admission; global stability requires separate evidence. See ALG-EQUILIBRIUM.
    """
    ...

@overload
def solve_equilibrium(
    model: IdealMoleFraction,
    problem: EquilibriumProblem,
    start: Optional[EquilibriumResult] = ...,
) -> EquilibriumResult: ...

class ResidualEnergyGradient:
    gradient: list[float]
    status: PropertyActionStatus

class ResidualEnergyAction:
    action: float | None
    status: PropertyActionStatus
    diagnostics: PropertyActionDiagnostics

class InfiniteDilutionReference:
    domain_violations: list[OutsideDomain] | None
    """Analytic ion reference, with solvent closure and association diagnostics (ALG-REFERENCE)."""
    solver_options: list[dict[str, Any]]
    parameter_derivative: list[tuple[ResidualEnergyAction, ResidualEnergyAction]]
    """Ion log-fugacity partials in inverse native parameter units, independently unavailable."""
    log_fugacity: tuple[float, float]
    molality: float
    """Zero mol/kg at the infinite-dilution limit."""
    convergence_error: float | None
    """None: no terminal sequence is measured; inner diagnostics are separate."""
    pure_solvent_log_fugacity: float | None
    pure_solvent_state: State | None
    solvent_state: State | None
    diagnostics: list[PropertyActionDiagnostics]
    solvent_status: PropertyActionStatus
    solvent_cause: str
    solvent_convergence: Convergence | None

class SolventActivity:
    """Same-temperature/pressure solvent activity and practical osmotic coefficient.

    Notes
    -----
    The osmotic coefficient uses mol/kg solvent and the pure-solvent reference at the same T/P. Preserve None and the precision-floor Stop value rather than substituting zero; see practical_osmotic_coefficient in engine/docs/equations.md.
    """
    domain_violations: list[OutsideDomain] | None
    solvent_activity: Optional[float]
    """Dimensionless solvent activity against the pure-solvent liquid reference, or None with
    status/cause.
    """
    mole_fraction_osmotic_coefficient: Optional[Union[float, Stop]]
    """ln(a_w)/ln(x_w) for the validated reference solvent, with the molal coefficient's availability."""
    osmotic_coefficient: Optional[Union[float, Stop]]
    """Dimensionless practical molality osmotic coefficient; None when unavailable, or
    Stop.converged_to_floor when precision is unresolved below the declared molality floor.
    """
    solvent_activity_parameter_derivative: list[Optional[float]]
    """Length a of first activity partials in inverse parameter units, with None per unavailable
    column.
    """
    osmotic_parameter_derivative: list[Optional[float]]
    """Length a of first osmotic-coefficient partials in inverse parameter units; columns also
    require an empty osmotic_cause.
    """
    parameter_status: list[PropertyActionStatus]
    """Length a of activity-column availability causes."""
    parameter_cause: list[str]
    """Length a of activity-column explanations."""
    status: PropertyActionStatus
    """Solvent-activity availability or refusal cause."""
    cause: str
    """Solvent-activity refusal explanation, possibly empty."""
    osmotic_cause: str
    """Independent osmotic-coefficient refusal explanation, possibly empty."""
    state: State
    """Retained mixture state, or the pure-solvent state for a pure-solvent input,
    when evaluated. After an early refusal this may be a default State or carry
    only density-convergence evidence; inspect status and cause before consuming
    its physical fields."""

class MixingQuantity:
    """Gibbs energy and enthalpy in J/mol, entropy and Cp in J/(mol K), volume in m³/mol."""
    ExcessGibbs: MixingQuantity
    ExcessEnthalpy: MixingQuantity
    ExcessEntropy: MixingQuantity
    ExcessVolume: MixingQuantity
    ExcessIsobaricHeatCapacity: MixingQuantity
    MixingGibbs: MixingQuantity
    MixingEnthalpy: MixingQuantity
    MixingEntropy: MixingQuantity
    MixingVolume: MixingQuantity

class MixingStatus:
    """Branch or quantity admission on the finite pressure chart."""
    Absent: MixingStatus
    Available: MixingStatus
    MissingBranch: MixingStatus
    ChargedSpecies: MixingStatus
    DensityUnavailable: MixingStatus
    BranchUnavailable: MixingStatus
    UnstableReference: MixingStatus
    MissingReference: MixingStatus
    PropertyUnavailable: MixingStatus

class ReferenceState:
    temperature: float
    pressure: float
    composition: list[float]
    root: DensityRoot
    residual_enthalpy: float | None
    requested_pressure: float
    pressure_density_derivative: float
    requested_density_branch: DensityBranch
    density_branch: DensityBranch
    returned_density_branch: DensityBranch
    density_branch_mismatch: bool
    molar_volume: float
    total_enthalpy: float | None
    molar_density: float
    log_fugacity_coefficient: list[float | None]
    density_pressure_closure: DensityPressureClosure
    density_convergence: Convergence

class ReferenceDerivative:
    temperature_order: int
    pressure_order: int
    parameters: list[int]
    value: float | None
    status: PropertyActionStatus

class ReactionDiagnostic:
    reference_pressure_pa: float
    derivatives: list[ReferenceDerivative]
    species: list[float | None]
    log_scale: float

class ReferenceTaylor:
    volume: list[float | None]
    contraction: list[float | None]
    status: list[PropertyActionStatus]

class ElectrolyteInputAction:
    mean_ionic: float
    osmotic: float | None
    reference_column: list[float]

def reaction_references(
    model: HelmholtzModel, temperature: float, pressure: float, declaration: NeutralReferenceDeclaration,
    rows: Sequence[tuple[Sequence[float], ReactionReference]], order: int,
) -> list[ReactionDiagnostic]: ...
def reference_taylor(model: HelmholtzModel, state: ReferenceState, weights: Sequence[float],
                     direction: PressureActionDirection, order: int) -> ReferenceTaylor: ...
def species_activities(model: HelmholtzModel, state: ReferenceState, references: Sequence[float | None],
                       declaration: NeutralReferenceDeclaration, basis: ReferenceSourceBasis) -> SpeciesActivities: ...
def pure_reference(model: HelmholtzModel, temperature: float, pressure: float, component_index: int,
                   branch: DensityBranch) -> MixingReference: ...
def electrolyte_input_action(
    model: HelmholtzModel, reference: InfiniteDilutionReference, activity: ElectrolyteActivity,
    molality: float, temperature_direction: float, pressure_direction: float, molality_direction: float,
) -> ElectrolyteInputAction: ...
def insert_probes(model: HelmholtzModel, temperature: float, pressure: float, solvent_fractions: Sequence[float],
                  solute_indices: Sequence[int], full: bool) -> list[HenryConstant]: ...

class MixingReference:
    """Pressure-closed operand and any alternate pure root examined."""
    requested: DensityBranch
    status: MixingStatus
    cause: str
    state: ReferenceState | None
    sibling: ReferenceState | None
    log_phi_gap: float | None
    """Dimensionless selected minus sibling ln phi for the occupied component."""

class MixingValue:
    """One requested SI molar difference."""
    quantity: MixingQuantity
    status: MixingStatus
    value: float | None

class MixingProperties:
    """Selected differences with mixture and component-order pure operands."""
    domain_violations: list[OutsideDomain] | None
    mixture: MixingReference
    pure: list[MixingReference]
    results: list[MixingValue]

def mixing_properties(model: HelmholtzModel, temperature: float, pressure: float, composition: Sequence[float],
                      branch: DensityBranch, pure_branches: Sequence[DensityBranch],
                      quantities: Sequence[MixingQuantity]) -> MixingProperties:
    """Evaluate requested SI molar differences at common temperature (K) and pressure (Pa)."""
    ...

class HenryParameterColumn:
    """First derivatives at fixed T, P and background per native parameter unit."""
    log_henry: float | None
    """Derivative of ln(H^px / Pa), independent of exponentiation."""
    henry_constant_px: float | None
    """Derivative of H^px in Pa per native parameter unit."""
    log_gamma_infinity: float | None
    """Derivative of ln gamma at infinite dilution, including the pure liquid."""
    insertion_status: PropertyActionStatus
    pure_status: PropertyActionStatus

class HenryConstant:
    """Infinite-dilution Henry pressure constant on the mole-fraction scale.

    Notes
    -----
    H_i^px = R*T*rho0*exp(raw_log_reference), with rho0 = 1 mol/m^3. See henry_constant_px in engine/docs/equations.md.
    """
    domain_violations: list[OutsideDomain] | None
    component_index: int
    """Solute component index in component_ids order."""
    raw_log_reference: Optional[float]
    """Dimensionless raw reference contraction on the native density standard, or None when
    unavailable.
    """
    henry_constant_px: Optional[float]
    """H_i^px = lim(f_i/x_i) in Pa, or None unless the reference is available."""
    status: NeutralReferenceStatus
    """Reference availability or refusal cause."""
    message: str
    """Native reference explanation, possibly empty."""
    pure_liquid: MixingReference
    """Same-T,P pure solute liquid qualification, including any competing root."""
    log_gamma_infinity: float | None
    """Natural log of the symmetric mole-fraction activity coefficient."""
    gamma_infinity: float | None
    """Dimensionless symmetric coefficient when exponentiation is available."""
    parameter_columns: list[HenryParameterColumn]
    """First derivatives in model active order."""

def henry_constants(model: HelmholtzModel, temperature: float, pressure: float,
                    solvent_fractions: Sequence[float], solute_indices: Sequence[int]) -> list[HenryConstant]:
    """Evaluate dilute-solute Henry pressure constants.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    temperature : float
        Positive absolute temperature in K.
    pressure : float
        Positive prescribed pressure in Pa.
    solvent_fractions : Sequence[float]
        Normalized, electroneutral liquid background in component order, including any ions.
    solute_indices : Sequence[int]
        Nonempty sequence of distinct known, absent solute component indices; native output is sorted by component index.

    Returns
    -------
    list[HenryConstant]
        One HenryConstant per requested solute, returned in ascending component-index order.

    Notes
    -----
    See henry_constant_px and ALG-REFERENCE. A charged probe returns
    NonNeutralDeclaration. Henry availability is independent of the pure solute liquid.
    """
    ...

class SechenovEndpoint:
    """One liquid background along the specified formula path."""
    molality: float
    """Moles of formula units per kg of the solvent blend."""
    log_henry_pm: float | None
    """Natural log of H^pm relative to 1 Pa kg/mol of probe."""
    status: NeutralReferenceStatus
    message: str

class SechenovStatus:
    """Numerical qualification of a molecular salting-out secant."""
    EndpointUnavailable: SechenovStatus
    """One or both endpoint logarithms are unavailable."""
    Nonfinite: SechenovStatus
    """A finite secant or its numerical uncertainty could not be established."""
    Unresolved: SechenovStatus
    """The propagated numerical interval includes zero."""
    Available: SechenovStatus
    """The sign is resolved."""

class SechenovSecant:
    """Matched molecular Henry comparison, in component order."""
    domain_violations: list[OutsideDomain] | None
    component_index: int
    salt_free: SechenovEndpoint
    brine: SechenovEndpoint
    status: SechenovStatus
    """Qualification of the endpoint difference."""
    candidate: float | None
    """Finite decimal log ratio per formula molality, kg/mol, including unresolved results."""
    uncertainty: float | None
    """Absolute propagated numerical error estimate in kg/mol of formula units."""
    coefficient: float | None
    """Signed candidate in kg/mol of formula units when the interval excludes zero."""

def sechenov(model: HelmholtzModel, temperature: float, pressure: float, solvent_fractions: Sequence[float],
             solute_indices: Sequence[int], ion_indices: tuple[int, int], stoichiometry: tuple[int, int],
             molality: float) -> list[SechenovSecant]:
    """Compare salt-free and brine Henry limits for a declared salt.

    Parameters
    ----------
    model : HelmholtzModel
        Same model for both endpoints.
    temperature : float
        Temperature in K.
    pressure : float
        Pressure in Pa.
    solvent_fractions : Sequence[float]
        Normalized ion-free solvent mole fractions in component order.
    solute_indices : Sequence[int]
        Distinct absent neutral probe indices.
    ion_indices : tuple[int, int]
        Indices of the formula ions.
    stoichiometry : tuple[int, int]
        Positive ion counts of a neutral formula.
    molality : float
        Positive formula molality in mol/kg solvent.

    Returns
    -------
    list[SechenovSecant]
        Endpoint logs and signed secants in ascending probe order.
    """
    ...

def solvent_reference(model: HelmholtzModel, temperature: float, pressure: float,
    solvent_fractions: Sequence[float]) -> InfiniteDilutionReference:
    """Build the same-T/P pure-solvent reference used for solvent activity.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    temperature : float
        Positive absolute temperature in K.
    pressure : float
        Positive prescribed pressure in Pa.
    solvent_fractions : Sequence[float]
        Length n of normalized, charge-neutral solvent mole fractions in component_ids order; no formula ions are inserted here.

    Returns
    -------
    InfiniteDilutionReference
        InfiniteDilutionReference carrying the pure-solvent state and its independent availability.

    Notes
    -----
    The native solvent-reference consumer requires one pure neutral solvent; it does not construct an ionic gauge or infer a mixed-solvent osmotic convention.
    """
    ...
def solvent_activity(model: HelmholtzModel, temperature: float, pressure: float,
    composition: Sequence[float], reference: InfiniteDilutionReference) -> SolventActivity:
    """Evaluate solvent activity and the practical osmotic coefficient.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    temperature : float
        Positive absolute temperature in K.
    pressure : float
        Positive prescribed pressure in Pa.
    composition : Sequence[float]
        Length n, dimensionless mole fractions in component_ids order; normalized and charge neutral.
    reference : InfiniteDilutionReference
        Reference carrying an admitted pure-solvent state for the same model, T/P and numerical settings; solvent_reference is sufficient and no ionic limit is required.

    Returns
    -------
    SolventActivity
        SolventActivity with a finite-composition state and independent quantity/column causes.

    Notes
    -----
    Requires an admitted pure-solvent reference at the same T/P. Precision-floor refusal of the osmotic coefficient does not remove other available properties.
    """
    ...

class OsmoticPressureStatus:
    """Outcome of the pure liquid pressure search."""
    Available: OsmoticPressureStatus
    """The signed pressure difference satisfies both closure criteria."""
    ConstantVolumeOnly: OsmoticPressureStatus
    """Only the common-pressure approximation was requested."""
    PressureLimit: OsmoticPressureStatus
    """The required pressure lies outside the admitted liquid interval."""
    NoCrossing: OsmoticPressureStatus
    """The evaluated interval has same-sign residuals at both ends."""
    Unresolved: OsmoticPressureStatus
    """A trial or refinement could not establish closure."""

class OsmoticEndpoint:
    """An evaluated pure liquid endpoint on the connected branch."""
    pure: State
    """Pressure-closed state with the requested pressure in Pa."""
    osmotic_pressure_pa: float
    """Signed pressure difference at this trial, including an unqualified candidate."""
    residual_j_per_mol: float
    """Pure minus solution solvent chemical potential in J/mol."""
    projected_error_pa: float
    """Absolute residual divided by the endpoint molar volume in Pa."""
    pressure_tolerance_pa: float
    """Pressure allowance from the native density closure in Pa."""

class OsmoticPressure:
    """Solvent equality, endpoint evidence and separate common-pressure estimate."""
    domain_violations: list[OutsideDomain] | None
    status: OsmoticPressureStatus
    cause: str
    solution: State | None
    pure_at_solution_pressure: State | None
    lower: OsmoticEndpoint | None
    upper: OsmoticEndpoint | None
    candidate: OsmoticEndpoint | None
    """Endpoint with smaller absolute chemical potential residual, even on a miss."""
    value: float | None
    """Signed solution minus pure pressure in Pa when the equality closes."""
    osmotic_pressure_constant_volume: float | None
    """Constant-volume approximation in Pa, independent of equality closure."""
    chemical_tolerance_j_per_mol: float
    """Equilibrium row tolerance times RT in J/mol."""
    trial_pressure_pa: float | None
    """Pressure of an unsuccessful pure liquid trial in Pa."""
    trial_closure: DensityPressureClosure | None
    """Achieved density closure of an unsuccessful trial, when evaluated."""

def osmotic_pressure(model: HelmholtzModel, temperature: float, pressure: float, composition: Sequence[float],
                     solvent: int, reference: InfiniteDilutionReference, constant_volume_only: bool) -> OsmoticPressure:
    """Evaluate a named solvent at solution temperature in K and pressure in Pa."""
    ...

class ApparentValue:
    """One formula quantity with its local subtraction and pressure closure error."""
    status: PropertyActionStatus
    cause: str
    value: float | None
    """Estimate retained even when unresolved. Check status before use."""
    subtraction_error: float | None
    """Estimated absolute error of the finite subtraction, in the same units."""

class ApparentProperties:
    """Liquid endpoints and apparent quantities per mole of the declared formula."""
    domain_violations: list[OutsideDomain] | None
    background: MixingReference
    solution: MixingReference
    diluted: MixingReference | None
    volume: ApparentValue
    """Apparent volume in m³/mol."""
    isobaric_heat_capacity: ApparentValue
    """Apparent heat capacity in J/(mol K)."""
    enthalpy: ApparentValue
    """Apparent enthalpy in J/mol."""
    enthalpy_limit: ApparentValue
    """Enthalpy at zero increment into the actual background, in J/mol."""
    relative_enthalpy: ApparentValue
    """Apparent enthalpy relative to its zero-increment limit, in J/mol."""
    dilution_enthalpy: ApparentValue | None
    """Final minus initial apparent enthalpy in J/mol, if requested."""

def apparent_properties(model: HelmholtzModel, temperature: float, pressure: float, background_moles: Sequence[float],
                        ion_indices: tuple[int, int], stoichiometry: tuple[int, int], increment_mol: float,
                        final_increment_mol: float | None = None) -> ApparentProperties:
    """Evaluate a neutral formula increment at the same liquid T in K and P in Pa."""
    ...

def apparent_formula_properties(
    model: HelmholtzModel, temperature: float, pressure: float, background_moles: Sequence[float],
    ion_indices: tuple[int, int], stoichiometry: tuple[int, int], increment_mol: float,
    final_increment_mol: float | None = None,
) -> ApparentProperties: ...

class AqueousPH:
    """Convention-dependent model pH and dimensionless hydrogen-ion activity."""
    domain_violations: list[OutsideDomain] | None
    status: PropertyActionStatus
    cause: str
    activity: float | None
    ph: float | None

def aqueous_ph(model: HelmholtzModel, temperature: float, pressure: float, composition: Sequence[float],
               reference: InfiniteDilutionReference, hydrogen_ion: int, aqueous_solvent: int,
               standard_molality: float, gauge: str) -> AqueousPH:
    """Use the named hydrogen ion and water reference at fixed T in K and P in Pa."""
    ...

class ElectrolyteActivity:
    domain_violations: list[OutsideDomain] | None
    mean_ionic_parameter_derivative: list[ResidualEnergyAction]
    """One charge-neutral salt activity on an infinite-dilution convention.

    Notes
    -----
    The formula molality is mol of salt formula units per kg of declared solvent. Explicit ion amounts follow stoichiometry and charge balance. See ALG-REFERENCE in engine/docs/science/algorithms.md.
    """
    solver_options: list[dict[str, Any]]
    """Effective numerical settings for the calculation."""
    single_ion: tuple[float, float]
    """Two dimensionless mole-fraction-scale coefficients in the submitted ion order; their
    convention is the supplied reference, not independently measurable single-ion activities.
    """
    mean_ionic_mole_fraction_scale: float
    """Stoichiometric mean ionic activity coefficient on the mole-fraction scale, dimensionless."""
    mean_ionic_log_molality_scale: float
    """Natural logarithm of the mean ionic molality-scale activity coefficient, dimensionless."""
    mean_ionic_molality_scale: float
    """Mean ionic activity coefficient on the mol/kg-solvent scale, dimensionless."""
    mean_ionic_molarity_scale: float
    """Asymmetric mean ionic coefficient on the solution molarity scale."""
    ionic_strength_mol_per_kg: float
    """Ionic strength in mol/kg of the declared solvent blend."""
    ionic_strength_mol_per_m3: float
    """Ionic strength in mol/m³ of solution."""
    solute_molalities: list[float]
    """Species molalities in mol/kg of solvent, zero for solvent slots."""
    solute_molarities: list[float]
    """Species molarities in mol/m³ of solution, zero for solvent slots."""
    reference_solvent_fractions: list[float]
    """Solvent-only mole fractions in component order at the infinite-dilution reference."""
    osmotic_coefficient: Optional[Union[float, Stop]]
    """Dimensionless practical molality osmotic coefficient; None without an admitted solvent
    reference, or Stop.converged_to_floor when unresolved below the declared precision floor.
    """

def infinite_dilution_reference(model: HelmholtzModel, temperature: float, pressure: float, solvent_fractions: Sequence[float], ion_indices: tuple[int, int], stoichiometry: tuple[int, int]) -> InfiniteDilutionReference:
    """Follow the declared charge-neutral salt dilution path.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    temperature : float
        Positive absolute temperature in K.
    pressure : float
        Positive prescribed pressure in Pa.
    solvent_fractions : Sequence[float]
        Length n of normalized, charge-neutral solvent mole fractions in component_ids order; no formula ions are inserted here.
    ion_indices : tuple[int, int]
        Cation and anion component indices in either order.
    stoichiometry : tuple[int, int]
        Two positive formula-unit counts in ion order; the resulting formula must be charge neutral.

    Returns
    -------
    InfiniteDilutionReference
        InfiniteDilutionReference in the submitted ion order.

    Notes
    -----
    The retained molality is finite and source-convention specific; terminal agreement is numerical evidence, not a universal limit-error bound. See ALG-REFERENCE.
    """
    ...
def electrolyte_activity(model: HelmholtzModel, temperature: float, pressure: float, solvent_fractions: Sequence[float], ion_indices: tuple[int, int], stoichiometry: tuple[int, int], molality: float, reference: InfiniteDilutionReference, solute_molalities: Sequence[float] | None = ...) -> ElectrolyteActivity:
    """Evaluate salt activity at a declared formula molality.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    temperature : float
        Positive absolute temperature in K.
    pressure : float
        Positive prescribed pressure in Pa.
    solvent_fractions : Sequence[float]
        Length n of normalized, charge-neutral solvent mole fractions in component_ids order; no formula ions are inserted here.
    ion_indices : tuple[int, int]
        Cation and anion component indices in the reference's ion order.
    stoichiometry : tuple[int, int]
        Two positive formula-unit counts in ion order; the resulting formula must be charge neutral.
    molality : float
        Finite positive formula-unit concentration in mol/kg declared solvent; zero is rejected.
    reference : InfiniteDilutionReference
        Infinite-dilution reference for the same model, T/P, solvent, ions and stoichiometry.
    solute_molalities : Sequence[float] or None
        Full species molalities in component order, including zero for the exactly pure reference solvent.
        When supplied, molality times the cation count must match the cation's entry.

    Returns
    -------
    ElectrolyteActivity
        ElectrolyteActivity with dimensionless ionic coefficients and a separately available osmotic coefficient.

    Notes
    -----
    Ion mole fractions are formed natively from formula stoichiometry and solvent mass. This operation requires a matching admitted reference; it does not change source parameter validity.
    """
    ...

class ObservationKind:
    """Observation quantity or numerical requirement supplied to native parameter estimation.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.

    See ALG-FIT and engine/docs/regression/science/pure-saturation-regression.md for observation algebra, bases and admission. Parameter fitting is calibration, not independent physical validation.
    """
    Stability: ObservationKind

    PhaseBulkRelativePermittivity: ObservationKind
    AssociationSiteFraction: ObservationKind
    """Unbonded fraction of one explicit site type in the named solved phase."""

    SaturationCappedAdditionEnthalpy: ObservationKind

    MeanIonicActivityCoefficient: ObservationKind
    """Dimensionless mean ionic activity coefficient on the declared molality scale."""
    OsmoticCoefficient: ObservationKind
    """Dimensionless single-solvent practical osmotic coefficient of the formula salt."""
    MixtureOsmoticCoefficient: ObservationKind
    """Dimensionless practical osmotic coefficient -ln(a_w)/(M_w*sum(m_j)) for a full
    electroneutral liquid composition and one solvent.
    """
    SolvationGibbsEnergy: ObservationKind
    """Single-ion infinite-dilution solvation Gibbs energy, J/mol on the native reference
    convention.
    """
    TransferGibbsEnergy: ObservationKind
    """Single-ion transfer Gibbs energy, solvent B minus reference solvent A, J/mol on the matched
    convention.
    """
    BulkRelativePermittivity: ObservationKind
    """Dimensionless bulk relative permittivity, or a dimensionless two-state ratio when a
    reference composition is declared.
    """
    LogEquilibriumConstant: ObservationKind
    """Natural logarithm of the named source K at fixed problem temperature, dimensionless; no
    equilibrium solve or reference transfer.
    """
    IsochoricHeatCapacity: ObservationKind
    """Total molar c_v in J/(mol K) at the declared pressure-closed state."""
    EnthalpyOfVaporization: ObservationKind
    """Pure saturation vapor minus liquid molar residual enthalpy in J/mol."""
    SolidAmount: ObservationKind
    """Solved amount in mol of the selected Free solid."""
    SolidSaturationIndex: ObservationKind
    """Saturation index in decades for the selected Pinned(0) solid at fixed T."""
    SecondVirial: ObservationKind
    """Second molar virial coefficient in m³/mol for a neutral model at fixed T and x."""
    ThirdVirial: ObservationKind
    """Third molar virial coefficient in m⁶/mol² for a neutral model at fixed T and x."""
    SpeedOfSound: ObservationKind
    IsothermalCompressibility: ObservationKind
    ThermalExpansivity: ObservationKind
    JouleThomson: ObservationKind
    ExcessEnthalpy: ObservationKind
    """Molar excess enthalpy in J/mol."""
    ExcessVolume: ObservationKind
    """Molar excess volume in m³/mol."""
    InfiniteDilutionActivityCoefficient: ObservationKind
    """Natural logarithm of the symmetric activity coefficient at infinite dilution."""
    HenryConstant: ObservationKind
    """Mole-fraction Henry constant in Pa."""
    CellPotential: ObservationKind
    """Reference-fugacity cell potential in volts for a fixed-T/P liquid."""
    IsobaricHeatCapacity: ObservationKind
    """Total homogeneous molar Cp at fixed composition, J/(mol K)."""
    EquilibriumIsobaricHeatCapacity: ObservationKind
    """Reacting equilibrium isobaric heat capacity per feed mole, J/(mol-feed K)."""
    Density: ObservationKind
    """Pressure-closed molar density in mol/m^3, or mass density in kg/m^3 with mass_basis."""
    PhaseDensity: ObservationKind
    """Selected equilibrium phase density in mol/m^3, or kg/m^3 with mass_basis."""
    EquilibriumPressure: ObservationKind
    """Solved bubble/dew/saturation pressure in Pa."""
    EquilibriumTemperature: ObservationKind
    """Solved bubble/dew/saturation temperature in K."""
    PhaseMoleFraction: ObservationKind
    """Sum of selected component mole fractions in one phase, dimensionless."""
    PhaseFraction: ObservationKind
    """Selected phase amount divided by the sum of solved fluid-phase amounts, dimensionless; not
    divided by feed_total.
    """
    PartialPressure: ObservationKind
    """Solved system pressure times the selected phase mole-fraction sum, Pa."""
    PhaseSolventActivity: ObservationKind
    """Solved liquid solvent activity relative to its pure liquid at fixed T/P."""
    PhaseSoluteActivity: ObservationKind
    """Solute ln activity or −log10 activity on a molal infinite-dilution reference."""
    PhaseConcentration: ObservationKind
    """Sum of selected species concentrations in one phase, mol/m^3."""
    LogLinear: ObservationKind
    """Weighted sum of log quantities on one solved equilibrium."""
    CountercurrentConcentration: ObservationKind
    """Terminal aqueous component amount per declared outlet volume, mol/m^3."""
    PhaseAmountRatio: ObservationKind
    """Selected numerator component amount divided by selected denominator amount, dimensionless;
    denominator must be nonzero.
    """
    AdditionEnthalpy: ObservationKind
    """Endpoint extensive-enthalpy difference less added-feed enthalpy, divided by added feed mol,
    J/mol of total added feed; negative is exothermic.
    """

class ResidualForm:
    """Dimensionless residual formed from a prediction and its observation.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Difference: ResidualForm
    """(prediction-observed)/scale, with positive scale in the observation unit."""
    LogRatio: ResidualForm
    """Log ratio of positive quantities, without a scale. LogLinear stores the prediction
    in natural-log units and subtracts ln(observed) directly.
    """

class ObservationStatus:
    """Availability or refusal cause of an observation row.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    NotEvaluated: ObservationStatus
    """This row was skipped or evaluation stopped before reaching it."""
    ReferenceUnavailable: ObservationStatus
    """A required reference value or limiting column is unavailable."""
    ThermochemistryUnavailable: ObservationStatus
    """Required caloric data are absent, outside their interval or nonfinite."""
    Available: ObservationStatus
    """Requested prediction or derivative is available."""
    DensityUnavailable: ObservationStatus
    """The declared pressure-closed density was refused."""
    CentralSolveUnavailable: ObservationStatus
    """No admitted central equilibrium state is available."""
    TopologyEvent: ObservationStatus
    """A phase disappeared or phases coalesced, so the declared observation is unavailable."""
    MissingMolarMass: ObservationStatus
    """Mass conversion requires an occupied-species molar mass that is missing or nonpositive."""
    NonpositiveLogArgument: ObservationStatus
    """A logarithmic prediction/residual requires a positive argument."""
    ActionUnavailable: ObservationStatus
    """A required exact native action was refused."""
    Nonfinite: ObservationStatus
    """A required prediction, residual or column is nonfinite."""
    HeldSpecies: ObservationStatus
    InadmissibleTrial: ObservationStatus
    """Native admission or evaluation raised at this trial; the original explanation is retained."""

class _Countercurrent:
    stages: list[EquilibriumProblem]
    fixed_feeds: list[list[float]]
    aqueous_transfer: list[list[float]]
    organic_transfer: list[list[float]]
    volume_m3: float
    link_tolerance: float
    max_sweeps: int
    def __init__(self) -> None: ...

class Observation:
    """Inputs, reported value and residual convention for one fitting row.

    Notes
    -----
    Only the fields consumed by kind define its observation. A failed prediction is unavailable with a cause, never a successful zero residual. Endpoint reaction/reference identities and component balances must match for AdditionEnthalpy.
    """
    stability_options: StabilityOptions
    pressure_reference: Optional[EquilibriumProblem]
    pressure_ratio: float
    site: Optional[int]
    """Zero-based site ordinal, required for AssociationSiteFraction."""
    solvent: int | None
    """Neutral reference solvent index for a solute activity."""
    negative_log10: bool
    """Return minus the base-10 logarithm of the solute activity."""
    log_terms: list[tuple[float, Observation]]
    """Coefficients and selectors for positive quantities of one solved problem."""
    countercurrent: _Countercurrent | None

    basis_amount: float
    loading_cap: float
    loading_bounds: tuple[float, float]
    loading_grid: list[float]

    analytical_solute_molality: float
    """Analytical solute molality sum before speciation, mol/kg solvent; zero leaves osmotic output undefined."""
    ion_indices: tuple[int, int]
    """Two component indices in (cation, anion) order for the formula-salt reference."""
    stoichiometry: tuple[int, int]
    """Two positive ion counts per formula unit in (cation, anion) order, with zero net formula
    charge.
    """
    molality: float
    finite_solute_molalities: list[float] | None
    """Formula-unit salt concentration in mol/kg solvent for formula-salt observations."""
    reference_composition: list[float]
    """Optional length-n reference solvent composition, dimensionless in component order; used for
    transfer A or a relative-permittivity denominator.
    """
    electron_count: float
    """Positive electron number for CellPotential."""
    pure_branches: list[DensityBranch]
    """Pure reference branches in component order for excess observations."""
    reaction: str
    """Named reaction source for LogEquilibriumConstant or calibration law for CellPotential."""
    kind: ObservationKind
    """Observation quantity, unit and native consumer; see ObservationKind."""
    temperature: float
    """Virial, pressure-closed or feed-state temperature in K; equilibrium observations use
    problem.temperature instead.
    """
    pressure: float
    """Pressure-closed or added-feed-state pressure in Pa; equilibrium observations use
    problem.pressure instead.
    """
    composition: list[float]
    """Length n, normalized dimensionless composition in component order; electrolyte kinds
    interpret it as the declared solvent or full mixture as specified by kind.
    """
    branch: DensityBranch
    """Density branch for a pressure-closed state or added-feed state."""
    problem: EquilibriumProblem
    """Declared equilibrium specification, or initial endpoint for AdditionEnthalpy; also owns the
    named source law for ln K observations.
    """
    final_problem: EquilibriumProblem
    """Final equilibrium endpoint for AdditionEnthalpy; unused by single-endpoint kinds."""
    feed_amount: float
    """Positive added-feed amount in mol for AdditionEnthalpy."""
    phase: int
    """Declared fluid-phase index, or declared solid index on a solid observation."""
    species: list[int]
    """Nonempty selected component-index set within the phase support; mole-fraction and
    partial-pressure kinds sum the set.
    """
    denominator_phase: int
    """Denominator fluid-phase index for PhaseAmountRatio or the liquid index for EnthalpyOfVaporization."""
    denominator_species: list[int]
    """Nonempty denominator component-index set for PhaseAmountRatio."""
    mass_basis: bool
    """For Density/PhaseDensity, request kg/m^3 rather than mol/m^3 through declared molar masses."""
    observed: float
    """Measured/source value in the prediction unit. LogLinear with LogRatio uses the
    positive observed product before taking its natural logarithm.
    """
    form: ResidualForm
    """Dimensionless residual transformation."""
    scale: float
    """Positive Difference nondimensionalization scale in the observation unit; not an uncertainty
    unless explicitly declared as such by the measurement model.
    """

class RefusedOperation:
    declaration: RefusedOperation
    central_solve: RefusedOperation
    source_recovery: RefusedOperation
    loading_search: RefusedOperation
    search_node_solve: RefusedOperation
    search_node_action: RefusedOperation
    search_node_estimate: RefusedOperation
    search_candidate_solve: RefusedOperation
    search_candidate_estimate: RefusedOperation
    search_candidate_admission: RefusedOperation
    search_root_selection: RefusedOperation
    solved_state_action: RefusedOperation
    thermochemistry: RefusedOperation
    density_closure: RefusedOperation
    observation_form: RefusedOperation


class Prediction:
    """One native observation prediction with physical units and failure evidence."""
    solved: Optional[EquilibriumResult]
    final_solved: Optional[EquilibriumResult]
    mixing: MixingProperties | None
    insertion: HenryConstant | None
    countercurrent_stages: list[EquilibriumResult | None]
    component_ids: list[str]
    refusal_convergence: Optional[Convergence]
    refused_operation: Optional[RefusedOperation]
    supplied_available: bool
    supplied_stability: Optional[StabilityReport]
    stability: Optional[StabilityMeasure]
    pressure_reference: Optional[Prediction]
    stability_raw_gradient: list[float]

    saturation: Optional[SaturationSearch]
    saturation_loading: Optional[float]
    endpoint_loading: Optional[float]
    added_amount: Optional[float]
    cap_branch: str

    solver_options: list[dict[str, Any]]
    """Effective named numerical settings and provenance."""
    analytical_osmotic_coefficient: Optional[float]
    analytical_osmotic_cause: str
    value: Optional[float]
    """Predicted physical quantity in unit, or None with status/message."""
    unit: str
    """Physical unit of the predicted observation."""
    status: ObservationStatus
    """Availability or specific refusal cause."""
    message: str
    """Native explanation, including the failing state/reference when relevant."""
    residual: Optional[float]
    """Unweighted dimensionless residual in the declared ResidualForm, or None when unavailable."""
    convergence: Optional[Convergence]
    """Consumed equilibrium/density convergence record, or None without one."""
    branch: Optional[DensityBranch]
    """Resolved density branch, or None without pressure-closure branch evidence; Unspecified is
    not a phase classification.
    """
    stable_root_count: Optional[int]
    """Mechanically stable root count if established, otherwise None."""
    requested_tolerance_met: Optional[bool]
    """Whether a retained central solve meets the caller criterion, or None without that evidence."""

    first_numerical_failure: Optional[Convergence]
    """First producer refusal, including recovered causes."""

class PredictionGradient:
    """Exact first partials of one physical prediction.

    Notes
    -----
    These are prediction columns, not residual or weighted columns. A missing derivative is not a numerical zero.
    """
    central_value: Optional[float]
    """Central observation value retained where available on action refusal."""
    refusal_convergence: Optional[Convergence]
    parameter_actions: list[ResidualEnergyAction]
    virial_columns: list[VirialParameterColumn]
    """On virial action refusal, the Properties columns in active order with individual causes."""
    raw_minimum: list[float]

    value: list[float]
    """Physical prediction partials in model active-parameter order, with requested
    reaction-coordinate columns where the consumer supplies them; unit divided by each native
    coefficient unit. A refused virial action leaves NaN in its slot and retains valid columns.
    """
    status: ObservationStatus
    """Availability or blocking native action cause."""
    message: str
    """Derivative refusal explanation, possibly empty."""

    first_numerical_failure: Optional[Convergence]
    """First native action refusal, including a successful retry."""

class ReactionCoefficient:
    """Source reaction coordinate and its physical unit.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    A: ReactionCoefficient
    """Natural-log constant coefficient a, dimensionless."""
    B: ReactionCoefficient
    """Reciprocal-temperature coefficient b, K."""
    C: ReactionCoefficient
    """Log-temperature coefficient c, dimensionless."""
    D: ReactionCoefficient
    """Linear-temperature coefficient d, 1/K."""
    EnthalpyShift: ReactionCoefficient
    """Source reaction enthalpy increment in J/mol, with a required pivot temperature; preserves ln
    K at the pivot.
    """
    LogShift: ReactionCoefficient
    """Additive natural-log K coordinate applied to a set of named reactions."""

class ReactionCoordinate:
    """Named source coefficient or additive reaction-law coordinate.

    Notes
    -----
    Plain assignments precede additive shifts. Each reaction can receive one
    enthalpy shift and one shared log shift. The log-shift multipliers are keyed
    by reaction name. See ALG-FIT.
    """
    name: str
    """Reaction name shared by every matching observation/source law."""
    coefficient: ReactionCoefficient
    """Selected a/b/c/d coefficient, pivoted enthalpy increment, or shared ln K offset."""
    pivot_temperature: float
    """Positive pivot in K within the source interval, required for EnthalpyShift; otherwise
    unused.
    """
    log_shifts: dict[str, float]
    """Named multipliers for a shared additive natural-log K shift."""

class CoordinateTarget:
    """One native EOS target of an affine optimizer coordinate."""
    family: ParameterFamily
    """Native parameter family, physical meaning and unit."""
    indices: list[int]
    """Native storage slots tied to the target; same flattened-slot convention as ActiveParameter."""
    coefficient: float
    """Multiplier mapping base coordinate q to this target; units are target units divided by q
    units, so cross-family targets need not share a unit.
    """

class Coordinate:
    """Affine physical coordinate q = origin + scale*v.

    Notes
    -----
    q uses the reaction-coefficient unit or the units declared by its EOS target map. Optimizer v is dimensionless. Native admission owns tied-slot consistency, target conflicts and valid bounds; see affine_parameter_coordinate_map in engine/docs/equations.md.
    """
    targets: list[CoordinateTarget]
    """Ordered EOS targets, each equal to coefficient*q; empty for a reaction coordinate."""
    reaction: Optional[ReactionCoordinate]
    """Optional named source coordinate; mutually exclusive with EOS targets."""
    origin: float
    """Physical base value of q at dimensionless optimizer v=0, in q units."""
    scale: float
    """Positive finite affine scale in q units per dimensionless optimizer increment."""
    lower: float
    """Inclusive lower physical bound on q, in q units; may be negative infinity when undeclared."""
    upper: float
    """Inclusive upper physical bound on q, in q units; may be positive infinity when undeclared."""

class DenseAffineBlock:
    """Dense affine coordinate map from optimizer base coordinates to physical EOS targets."""
    targets: list[CoordinateTarget]
    offset: list[float]
    matrix: list[float]
    def __init__(self, targets: Sequence[CoordinateTarget] = ..., offset: Sequence[float] = ...,
                 matrix: Sequence[float] = ...) -> None: ...

def chebyshev_reciprocal_map(parameters: Parameters, targets: Sequence[CoordinateTarget], center: float, half_width: float,
                             reference: float, terms: Sequence[int]) -> DenseAffineBlock: ...

class CoordinateSet:
    """Ordered affine parameter coordinates for native estimation.

    Notes
    -----
    Physical rows are EOS targets in coordinate/target order, then held Born diameters where evaluated, then reaction rows. ActiveParameter lists contain EOS rows only; reaction coordinates are separate.
    """
    coordinates: list[Coordinate]
    """Optimizer coordinates in declaration order; this order owns all optimizer columns."""
    dense: Optional[DenseAffineBlock]
    """Optional dense affine coordinate block mapping optimizer base coordinates to physical targets."""
    def __init__(self, coordinates: Sequence[Coordinate] = ..., dense: Optional[DenseAffineBlock] = ...) -> None: ...
    def physical(self, arg: Sequence[float]) -> list[float]: ...
    def active(self) -> list[ActiveParameter]:
        """Read EOS physical derivative directions from the coordinate declarations.

        Returns
        -------
        list[ActiveParameter]
            One ActiveParameter per declared EOS target, in coordinate/target order; excludes reaction coordinates and unevaluated holds.
        """
        ...
    def tie(self) -> list[int]:
        """Read the physical-row to optimizer-coordinate membership.

        Returns
        -------
        list[int]
            Optimizer-coordinate index per physical EOS/reaction row in native physical-row order; held rows arise only during evaluation.
        """
        ...
    def start(self, parameters: Parameters, observations: list[Observation] = ..., thermochemistry: Optional[ThermochemistryRecord] = ...,
              calibration_laws: Mapping[str, ReactionLogPolynomial] = ...) -> list[float]:
        """Read dimensionless optimizer starts from current physical parameters and source laws.

        Parameters
        ----------
        parameters : Parameters
            Admitted native EOS parameters.
        observations : list[Observation]
            Optional observation/source declarations needed to identify named reaction coordinates.
        thermochemistry : Optional[ThermochemistryRecord]
            Optional species thermal records in component order; absence leaves ideal/total consumers unavailable.

        Returns
        -------
        list[float]
            Length u optimizer vector in coordinate declaration order.

        Notes
        -----
        Tied slots must agree; invalid or conflicting reaction sources are refused. This reads a start and performs no fit.
        """
        ...

class LossKind:
    None_: LossKind
    Huber: LossKind
    SoftLOne: LossKind
    Cauchy: LossKind
    Arctan: LossKind

class FitLoss:
    """One loss on each positive-weight data row."""
    kind: LossKind
    scale: float
    """Positive scale in standardized-residual units, squared for Arctan."""
    @overload
    def __init__(self) -> None: ...
    @overload
    def __init__(self, kind: LossKind, scale: float) -> None: ...

class GaussianPrior:
    """A Gaussian block in the base-value units of its declared coordinates."""
    coordinates: list[int]
    mean: list[float]
    covariance: list[float]
    """Symmetric positive-definite row-major covariance."""
    contrasts: list[list[float]]
    """Optional contrast vectors in block coordinate order."""
    @overload
    def __init__(self) -> None: ...
    @overload
    def __init__(self, coordinates: Sequence[int], mean: Sequence[float], covariance: Sequence[float],
                 contrasts: Sequence[Sequence[float]] = ...) -> None: ...

class FitControls:
    """Native estimator tolerances, budgets and state-group workers.

    Notes
    -----
    Least squares uses Ceres with exact native columns. Minimax uses its explicit request and native Ipopt controls; no failed check silently selects it. See ALG-FIT.
    """
    solver_options: list[dict[str, Any]]
    """Effective named numerical settings, including criterion provenance."""
    function_tolerance: float
    """Dimensionless Ceres relative cost-change tolerance; zero selects the named source default."""
    gradient_tolerance: float
    """Ceres projected-gradient criterion in normalized optimizer/objective coordinates; zero
    selects its named default.
    """
    parameter_tolerance: float
    """Dimensionless Ceres optimizer-step criterion; zero selects its named default."""
    maximum_iterations: int
    """Required positive iteration limit, a count."""
    maximum_elapsed_time_seconds: float
    """Required positive elapsed-time budget in seconds."""
    workers: int
    """Requested native worker thread count. Zero selects hardware concurrency,
    bounded by eligible groups or bootstrap draws. Minimax, point readers and runs
    with an active trace use one thread.
    """
    loss: FitLoss
    """Optional per-observation robust loss. The default is ordinary least squares."""
    def __init__(self, *, maximum_iterations: int, maximum_elapsed_time_seconds: float, function_tolerance: float = 0.0,
                 gradient_tolerance: float = 0.0, parameter_tolerance: float = 0.0, workers: int = 0,
                 solver_options: Mapping[str, float] | None = None, loss: FitLoss = ...) -> None:
        """Initialize FitControls from the declared inputs.

        Parameters
        ----------
        maximum_iterations : int
            Initial value of FitControls.maximum_iterations; see its attribute description for units and ordering.
        maximum_elapsed_time_seconds : float
            Initial value of FitControls.maximum_elapsed_time_seconds; see its attribute description for units and ordering.
        function_tolerance : float
            Initial value of FitControls.function_tolerance; see its attribute description for units and ordering.
        gradient_tolerance : float
            Initial value of FitControls.gradient_tolerance; see its attribute description for units and ordering.
        parameter_tolerance : float
            Initial value of FitControls.parameter_tolerance; see its attribute description for units and ordering.
        workers : int
            Initial value of FitControls.workers; see its attribute description for units and ordering.
        solver_options : Mapping[str, float] | None
            Initial value of FitControls.solver_options; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class TrialFailure:
    """Retained refusal at one optimizer trial."""

    parameter_actions: list[ResidualEnergyAction]
    virial_columns: list[VirialParameterColumn]
    """Individual Properties columns in active order on virial action refusal."""
    central_value: Optional[float]
    """Available central value of the refused row."""
    convergence: Optional[Convergence]
    """Numerical record of the selected refusal, when available."""
    trial: int
    """Native trial counter."""
    observation: int
    """Zero-based failing observation row; the observation count itself denotes a request/model
    exception without a specific row.
    """
    optimizer: list[float]
    """Dimensionless optimizer point, including active measurement corrections where declared."""
    status: ObservationStatus
    """Typed native refusal cause."""
    message: str
    """Original native explanation; not replaced by an apparent zero residual."""
    jacobian: bool
    """Whether the refusal occurred while derivative columns were requested."""

    first_numerical_failure: Optional[Convergence]
    """First cause in this trial's serial row prefix."""

class ProjectedInformation:
    """Nuisance-projected conditional information I_{beta|eta} and its spectrum."""
    interest: list[int]
    nuisance: list[int]
    scales: list[float]
    singular_values: list[float]
    right_vectors: list[float]
    information: list[float]
    nuisance_rank: int
    rank: int
    rank_floor: float
    @property
    def status(self) -> str: ...

class ConditionalInformation:
    """Data-only and prior-augmented conditional information, unconstrained and on active-bound tangents."""
    data: ProjectedInformation
    tangent: ProjectedInformation
    augmented: ProjectedInformation
    augmented_tangent: ProjectedInformation

def project_information(jacobian: Sequence[float], column_scales: Sequence[float], interest: Sequence[int],
                        nuisance: Sequence[int], scales: Sequence[float],
                        active_bounds: Sequence[int] = ...,
                        prior_jacobian: Sequence[float] = ...) -> ConditionalInformation: ...

def conditional_information(result: FitResult, interest: Sequence[int], nuisance: Sequence[int],
                            scales: Sequence[float]) -> ConditionalInformation: ...

class FitCovariance:
    """Local inverse information, sandwich covariance and rank evidence.

    Notes
    -----
    Inverse information is linearized. For a robust score it represents inverse
    objective curvature. The sandwich is the corresponding statistical estimate.
    """
    left_vectors: list[float]
    """Optional flattened row-major thin left singular vectors (M, min(M,U)) of the complete
    objective Jacobian; objective_rows labels rows. Empty unless requested and evaluated.
    """
    right_vectors: list[float]
    """Optional flattened row-major thin right singular vectors (U, min(M,U)); U includes active
    input corrections, and columns pair with singular_values. Empty unless requested and
    evaluated.
    """
    projected_gradient_norm: float
    """Maximum absolute projected objective-gradient component in native normalized optimizer
    coordinates; may be nonfinite when unavailable.
    """
    @property
    def status(self) -> str:
        """Covariance availability, including singular or indefinite information."""
        ...
    @property
    def data_rank(self) -> int:
        """Rank of data and input rows before adding priors."""
        ...
    @property
    def information_singular_values(self) -> list[float]:
        """Singular values of the positive-curvature rows."""
        ...
    @property
    def information_margin(self) -> float | None:
        """One minus the squared norm of the scaled negative rows on the retained subspace."""
        ...
    @property
    def prior_variance_ratio(self) -> list[list[float]]:
        """Base-value variance divided by prior variance, in block and coordinate order."""
        ...
    @property
    def prior_contrast_variance_ratio(self) -> list[list[float]]:
        """Fitted to prior variance ratio for each declared contrast, in block order."""
        ...
    assumption: str
    """Explicit local linearization/error assumptions; these limit interpretation of any returned
    covariance.
    """
    rank: int
    """Numerical rank of the complete weighted/whitened objective Jacobian, a count."""
    singular_values: list[float]
    """Descending singular values of the complete objective Jacobian, length min(M,U), in
    normalized residual/optimizer units.
    """
    objective_rows: list[int]
    """Positive-weight observation row indices followed by consecutive input and prior row labels,
    starting at the observation count.
    """
    active_bounds: list[int]
    """Indices of complete optimizer coordinates lying within the native bound-activity distance."""
    optimizer: list[float]
    """Flattened symmetric (u, u) model-coordinate covariance block after eliminating input
    corrections; native column-major storage (symmetry gives the same flat order as row-major).
    Empty unless available.
    """
    base: list[float]
    """Flattened symmetric (u, u) base-coordinate covariance D C_v D^T."""
    physical: list[float]
    """Flattened symmetric (r, r) covariance D*optimizer*D^T in physical-row order; units are
    products of physical-row units. Empty unless available.
    """
    variance_factor: Optional[float]
    """Optional sum(weight*r^2)/(objective_row_count-rank) for an unknown common residual variance;
    absent with a robust loss, a prior, known measurement uncertainty or insufficient degrees of freedom.
    """
    sandwich_optimizer: list[float]
    """Flattened optimizer covariance from the linearized group sandwich."""
    sandwich_physical: list[float]
    """Flattened group sandwich covariance in the physical chart."""
    sandwich_se_ratio: list[float | None]
    """Ratio of sandwich to model standard error per physical row when defined."""


class MinimaxRequest:
    """Explicit constrained estimate of the largest absolute decadic target error.

    Notes
    -----
    This selects the native constrained estimator explicitly. It supplies exact first columns and limited-memory curvature, not a parameter Hessian or global optimum certificate. See ALG-FIT, Guarded minimax.
    """
    targets: list[int]
    """Unique observation-row indices with positive log-ratio arguments; their maximum absolute
    log10 error is minimized.
    """
    group_scales: list[float]
    """One positive constraint scale per check group, in that group's error unit; report-only
    groups remain omitted from trial constraints.
    """
    q: float
    """Positive epigraph scale in log10 decades; the minimized dimensionless objective is t/q."""
    tolerance: float
    """Positive dimensionless tolerance for scaled feasibility and first-order stationarity
    diagnostics.
    """
    activity_distance: float
    """Positive dimensionless normalized distance used to identify active variable bounds."""
    margin: float
    """Positive dimensionless initial interior margin; epigraph starts at target maximum + margin*q
    and slacks at absolute error + margin*group scale.
    """
    def __init__(self) -> None:
        """Initialize MinimaxRequest from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
class MinimaxRow:
    """One scaled inequality of the native minimax problem."""
    kind: str
    """Native inequality role: target, maximum, link or mean."""
    row: int
    """Observation index for a scalar error row; unused for a mean-group row."""
    group: int
    """Check-group index; target rows use the number of check groups as a sentinel."""
    metric: CheckMetric
    """Absolute-difference or absolute-log10-ratio error convention."""
    sign: float
    """Dimensionless +1 or -1 for paired signed error inequalities; zero where unused."""
    threshold: float
    """Frozen physical error threshold in the metric's units."""
    scale: float
    """Positive physical row scale in the same units as the inequality."""
    auxiliary: int | None
    """Epigraph/slack point index subtracted by this row, or None for no such auxiliary."""
    members: list[int]
    """Point indices of mean-group slacks; empty for a scalar row."""
class MinimaxResult:
    """Candidate inequalities, multipliers and local first-order diagnostics.

    Notes
    -----
    Availability, optimizer termination, feasibility, stationarity and final check acceptance are distinct. Interpret post-solve scalar diagnostics, physical_values, multiplier conversions, bound distances/activity and hold/root diagnostics only when availability is 'available'. Point-only evaluation sets 'values_only': point, bounds, scaled values, Jacobian, row identities and frozen checks are retained, while post-solve diagnostics keep uncomputed defaults. Its actual epigraph is point[len(FitResult.optimizer)], not the default t field. Local infeasibility is not proof of global infeasibility. Point evaluation supplies no optimization certificate; minimax supplies no covariance. See ALG-FIT.
    """
    availability: str
    """Whether complete candidate values and derivative diagnostics were evaluated; not an
    optimality claim.
    """
    application_status: str
    """Native application-level termination or point-reader outcome."""
    solver_status: str
    """Ipopt optimizer termination name; separate from feasibility and stationarity."""
    linear_solver: str
    """Actual native Ipopt linear-solver name."""
    feasible: bool
    """Whether recomputed scaled primal/bound violations meet the declared tolerance."""
    stationary: bool
    """Whether stationarity, dual-sign and complementarity residuals meet the declared tolerance;
    separate from feasibility.
    """
    t: float
    """Nonnegative physical epigraph in log10 decades."""
    target_maximum: float
    """Maximum actual absolute target log10 error, in decades."""
    gap: float
    """t minus target_maximum, in decades."""
    primal: float
    """Maximum scaled inequality or bound violation, dimensionless."""
    stationarity: float
    """Maximum absolute stationarity residual of the t/q objective in the native point coordinates."""
    dual_sign: float
    """Maximum wrong-sign inequality/bound multiplier violation for the scaled objective."""
    complementarity: float
    """Maximum scaled multiplier-times-constraint or bound-distance residual."""
    point: list[float]
    """Full point: dimensionless model optimizer coordinates, physical t in decades, then physical
    group slacks in declaration order.
    """
    lower: list[float]
    """Per-point lower bounds in each point entry's units."""
    upper: list[float]
    """Per-point upper bounds in each point entry's units; may include infinity."""
    values: list[float]
    """Length m of dimensionless scaled inequalities c=C/scale, rows order, feasible when <=0."""
    physical_values: list[float]
    """Length m of unscaled inequalities C in each row's error unit."""
    jacobian: list[float]
    """Flattened row-major (m, v) scaled-inequality Jacobian, v=len(point); column units are
    inverse point-entry units.
    """
    multipliers: list[float]
    """Scaled-objective inequality multipliers lambda, rows order."""
    physical_multipliers: list[float]
    """Physical-objective inequality multipliers q*lambda/row.scale, decades per row-error unit."""
    z_lower: list[float]
    """Lower-bound multipliers for t/q, point order, inverse point-entry units."""
    z_upper: list[float]
    """Upper-bound multipliers for t/q, point order, inverse point-entry units."""
    physical_z_lower: list[float]
    """Physical-objective lower-bound multipliers q*z_lower, decades per point-entry unit."""
    physical_z_upper: list[float]
    """Physical-objective upper-bound multipliers q*z_upper, decades per point-entry unit."""
    lower_distances: list[float]
    """Dimensionless point-minus-lower distances divided by the declared variable scales."""
    upper_distances: list[float]
    """Dimensionless upper-minus-point distances divided by the declared variable scales."""
    hold_multipliers: list[float]
    """Reconstructed physical-objective multiplier per hydration hold, decades/(J/mol); nonfinite
    for an unavailable full-space reconstruction.
    """
    full_stationarity: list[float]
    """Physical-objective stationarity in independent optimizer order followed by held-diameter
    rows; units are decades per corresponding optimizer/diameter unit.
    """
    root_errors: list[float]
    """Local dimensionless inequality error estimate from held-root diameter uncertainty, one per
    inequality; not an enclosure.
    """
    slack_groups: list[int]
    """Check-group index per mean-error slack, in slack declaration order."""
    slack_rows: list[int]
    """Observation-row index per mean-error slack, same order as slack_groups."""
    active_lower: list[int]
    """Point indices near their lower bounds under activity_distance."""
    active_upper: list[int]
    """Point indices near their upper bounds under activity_distance."""
    hold_causes: list[str]
    """Full-space multiplier availability explanation per hold."""
    rows: list[MinimaxRow]
    """Inequality identities/scales in values and Jacobian row order."""
    frozen_checks: list[CheckResult]
    """Check reports fixing baseline thresholds before optimization."""
    ipopt_diagnostics: Optional[IpoptDiagnostics]
    """Actual invocation summary; absent for a point reader."""

class MeasuredInputKind:
    """Physical input whose reported uncertainty is declared.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    Temperature: MeasuredInputKind
    """Absolute temperature, K."""
    Pressure: MeasuredInputKind
    """Pressure, Pa."""
    MoleFraction: MeasuredInputKind
    """Independent component mole fraction, dimensionless."""
    Molality: MeasuredInputKind
    """Formula-unit molality, mol/kg solvent."""
class MeasuredInput:
    """One bounded physical input and its known standard uncertainty."""
    def __init__(self) -> None:
        """Initialize MeasuredInput from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    kind: MeasuredInputKind
    """Input quantity and its required physical unit."""
    species: int
    """Component index for MoleFraction; unused for other input kinds."""
    sigma: float
    """Nonnegative known standard deviation in unit; zero eliminates this correction coordinate."""
    lower: float
    """Inclusive lower physical input bound in unit, not a standardized correction."""
    upper: float
    """Inclusive upper physical input bound in unit."""
    unit: str
    """Explicit input unit admitted for kind; no basis is inferred from a bare magnitude."""
class MeasurementGroup:
    """Rows sharing the same measured physical inputs.

    Notes
    -----
    Unsupported observation/input combinations, overlapping groups and nonphysical input boxes are refused. See declared-measurement-uncertainty in the native parameter-estimation formulation.
    """
    def __init__(self) -> None:
        """Initialize MeasurementGroup from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    rows: list[int]
    """Observation-row indices sharing this explicitly declared measurement; equal state values
    alone do not establish sharing.
    """
    inputs: list[MeasuredInput]
    """Measured inputs in declaration order. A positive-sigma input becomes a standardized correction column only when the group contains at least one positive-weight output.
    """
    dependent_species: list[int]
    """Component indices reconstructed by the admitted normalization/charge chart; not independent
    measurement coordinates.
    """
    feed_total_mol: float
    """Required positive total feed mol for an equilibrium feed chart; fixes the extensive basis
    while fractions move.
    """
class MeasurementUncertainty:
    """Known output/input Gaussian measurement-error declaration.

    Notes
    -----
    The matrix must be finite, symmetric under the native criterion and positive definite; correlations have unit diagonal. Native admission never repairs, jitters or pseudo-inverts it. Whitened residuals use one retained Cholesky factor. See errors_in_variables_objective in engine/docs/equations.md.
    """
    def __init__(self) -> None:
        """Initialize MeasurementUncertainty from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    groups: list[MeasurementGroup]
    """Explicit shared-input measurement groups in declaration order."""
    output_sigma: list[float]
    """Length-N output standard deviations in observation order and each observation's physical unit. Positive-weight outputs require finite positive values; excluded zero-weight entries are unused. Difference residuals and unit positive relative weights are required.
    """
    covariance: list[float] | None
    """Optional flattened row-major (M, M) known physical covariance: positive-weight outputs in observation order, then active input correction columns in group/input order. Entry units are products of the corresponding physical units.
    """
    correlation: list[float] | None
    """Optional flattened row-major (M, M) dimensionless known correlation in the same order;
    mutually exclusive with covariance.
    """
class InputReconciliation:
    """Candidate physical input corrections and their objective contribution.

    Notes
    -----
    Reconciled inputs and parameters are fitted candidates. Final checks at the original measured inputs retain a distinct meaning from reconciled-input predictions.
    """
    values: list[float]
    """Reconciled positive-sigma input values in group/input-column order, with each
    MeasuredInput.unit.
    """
    corrections: list[float]
    """Dimensionless standardized physical corrections (value-measured)/sigma, in input-column
    order; these remain unwhitened under a declared matrix.
    """
    penalties: list[float]
    """Squared standardized input residuals, or squared whitened input components with a matrix, in
    input-column order.
    """
    jacobian: list[float]
    """Flattened row-major (observation_count+input_count, complete_optimizer_count) standardized
    objective Jacobian; whitened under a declared matrix.
    """
    row_groups: list[int]
    """Measurement-group identity per output row followed by each input penalty row; native
    sentinel denotes an ungrouped output.
    """
    column_groups: list[int]
    """Measurement-group index per active positive-sigma input column."""
    column_inputs: list[int]
    """Within-group MeasuredInput index per active input column."""
    output_cost: float
    """Half the squared standardized/whitened output residual norm, dimensionless."""
    input_cost: float
    """Half the squared input residual norm, dimensionless; with joint covariance it is conditional
    on the outputs.
    """
class PredictionUncertainty:
    """One scalar prediction and its local parameter variance in squared property units."""

    value: float | None
    variance: float | None
    sandwich_variance: float | None
    status: str
    """Fit covariance availability or propagation refusal."""
    observation_status: ObservationStatus
    """Native property or derivative availability."""
    message: str

class FitResult:
    """Native parameter-estimation candidate, objective and local evidence.

    Notes
    -----
    Only positive-weight objective rows enter least-squares trial values/rank/variance. Zero-weight rows receive final reporting and checks. Fitted parameters are candidates; neither convergence nor covariance proves independent physical validation. See ALG-FIT.
    """
    def to_dict(self) -> dict[str, Any]: ...
    def to_json(self) -> str: ...
    def to_numpy(self) -> dict[str, Any]: ...
    def to_pandas(self) -> Any: ...
    def to_xarray(self) -> Any: ...
    stability_transitions: list[StabilityTransition]
    stability_predictions: list[Optional[Prediction]]
    data_cost: float
    stability_cost: float
    @property
    def prior_cost(self) -> float:
        """Half the sum of squared whitened Gaussian prior residuals."""
        ...
    @property
    def target_kind(self) -> str:
        """Likelihood, posterior, robust score or generalized posterior for data and priors."""
        ...
    @property
    def robust_weights(self) -> list[float]:
        """Loss influence weights rho'(z²) in observation order. Excluded rows have zero weight."""
        ...
    @property
    def objective_gradient(self) -> list[float]:
        """Complete gradient in optimizer order, including any input coordinates."""
        ...

    saturation_predictions: list[Optional[Prediction]]

    first_numerical_failure: Optional[Convergence]
    """First chronological producer refusal, retained after successful recovery."""
    rank_records: list[NumericalRank]
    """Numerical determination of the complete weighted optimizer Jacobian."""
    solver_options: list[dict[str, Any]]
    """Effective named numerical settings and provenance."""
    reconciliation: InputReconciliation | None
    """Candidate input corrections and standardized objective evidence, or None without a declared
    measurement model.
    """
    minimax: MinimaxResult | None
    """Constrained-estimator evidence, or None for least squares."""
    chart: EvaluatedCoordinates
    """Evaluated physical parameter chart, holds and completed reaction laws at the candidate."""
    checks: list[CheckResult]
    """Final native check reports at stored candidate parameters, without resolving a hydration
    hold.
    """
    acceptance: str
    """Native check acceptance classification, separate from optimizer termination and usable."""
    optimizer: list[float]
    """Dimensionless model coordinates in declaration order; fitted input corrections are published
    separately in reconciliation.corrections.
    """
    termination: str
    status: str
    """Native estimator termination classification; a finite candidate can be usable after reaching
    a limit.
    """
    message: str
    """Estimator conclusion and failure explanation."""
    usable: bool
    """Whether the native estimator marks the retained candidate usable. Least squares requires a published candidate with finite physical values and a termination other than failed; a limit may still be usable. This does not establish convergence, check acceptance or physical validity.
    """
    physical: list[float]
    """Physical rows in chart order: EOS targets, held Born diameters, then reaction coordinates.
    The first len(chart.active) entries match chart.active; units vary by row.
    """
    parameters: Parameters
    """Stored candidate native EOS parameters, including resolved held diameters."""
    predictions: list[float]
    """Length N of physical predictions in observation order, each ObservationKind unit; inspect
    statuses for unavailable entries.
    """
    residuals: list[float]
    """Length N of unweighted dimensionless residuals in the declared form; statuses retain
    missing-row causes.
    """
    weighted_residuals: list[float]
    """Length N of least-squares output objective residuals sqrt(weight)*residual, whitened when
    declared; input penalties are published separately in reconciliation. Excluded rows are zero
    and unavailable rows are not successful zeros.
    """
    physical_jacobian: list[float]
    """Flattened row-major (N, r) physical prediction partials in observation/physical-row order;
    row units divided by physical-coordinate units.
    """
    optimizer_jacobian: list[float]
    """Least squares: row-major weighted/whitened output residual columns (N, u) for model
    coordinates only; complete input/penalty columns are in reconciliation.jacobian. Minimax:
    raw prediction columns in model optimizer order, not Ceres weighted columns.
    """
    statuses: list[ObservationStatus]
    """One observation availability cause per row, including NotEvaluated after skipped/failed
    evaluation.
    """
    failures: list[TrialFailure]
    """Rejected native trials with original cause and optimizer point."""
    iterations: int
    """Estimator iteration count."""
    residual_evaluations: int
    """Number of residual evaluations."""
    jacobian_evaluations: int
    """Number of exact Jacobian evaluations."""
    trial_failures: int
    """Number of rejected native trial evaluations."""
    iteration_seconds: list[float]
    """Per-Ceres-iteration elapsed timing in seconds; entry zero is the starting iteration."""
    iteration_costs: list[float]
    """Per-Ceres-iteration objective cost. Entry zero is the start.
    """
    initial_cost: float
    """Starting cost including loss, prior, stability and measurement terms where declared. NaN for
    minimax. Failed evaluations may leave zero, which is meaningful only with status/usable.
    """
    final_cost: float
    """Least-squares final cost in the same convention as initial_cost; NaN for minimax. A zero
    after refusal is not evidence of a perfect fit.
    """
    prediction_uncertainty: list[PredictionUncertainty]
    covariance: FitCovariance
    """Local least-squares uncertainty/rank evidence with explicit availability and assumptions;
    unavailable for minimax.
    """

def predict(model: HelmholtzModel, observation: Observation, supplied_trials: Optional[PreparedSuppliedTrials] = None,
            component_ids: Sequence[str] = (), *, start: Optional[Prediction] = None,
            work_limits: Optional[EquilibriumWorkLimits] = None,
            calibration_laws: Mapping[str, ReactionLogPolynomial] = ...) -> Prediction:
    """Evaluate one declared physical observation natively.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    observation : Observation
        Reported quantity, physical inputs and declared residual convention.

    Returns
    -------
    Prediction
        Prediction with physical unit, unweighted residual and independent refusal evidence.

    Notes
    -----
    Native validation precedes state/reference/equilibrium evaluation. A failed physical state is unavailable, not a zero prediction or residual.
    """
    ...
def differentiate(model: HelmholtzModel, observation: Observation,
                  calibration_laws: Mapping[str, ReactionLogPolynomial] = ...) -> PredictionGradient:
    """Evaluate exact first columns of one declared physical prediction.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    observation : Observation
        Physical row to evaluate and differentiate.

    Returns
    -------
    PredictionGradient
        PredictionGradient in active native coordinate order, or an empty gradient with cause.

    Notes
    -----
    Columns are prediction partials, not weighted residual columns. The native property/reference/solved-state owner supplies them.
    """
    ...
class RefitStart:
    """Numerical evidence for one attempted start."""
    status: str
    termination: str
    message: str
    usable: bool
    cost: float
    seconds: float
    projected_gradient_norm: float
    rank: int
    iterations: int
    residual_evaluations: int
    jacobian_evaluations: int
    optimizer: list[float]
    physical: list[float]
    active_lower: list[int]
    active_upper: list[int]
    first_failure: TrialFailure | None
    stability_weighted_residuals: list[tuple[int, float]]
    covariance_status: str
    information_margin: float | None
    negative_curvature: bool

class BootstrapRecord:
    """Retained multiplicities, starts and predictions for a draw."""
    index: int
    process_id: int
    """ID of the process that owns the refit threads."""
    status: str
    message: str
    multiplicities: list[int]
    starts: list[RefitStart]
    selected_start: int | None
    predictions: list[PredictionUncertainty]

class RefitRange:
    """Central type-7 range and extremal completion in the quantity's units."""
    level: float
    missing_cutoff: float
    refit: tuple[float, float] | None
    outer: tuple[float, float] | None

class RefitStatistics:
    """Statistics of a physical parameter or fixed-input observable."""
    missing: int
    mean: float | None
    standard_deviation: float | None
    bias: float | None
    ranges: list[RefitRange]

class BootstrapResult:
    """Ordered draw records and native group-bootstrap reduction."""
    start_rule: str
    group_count: int
    group_labels: list[int]
    missing: int
    records: list[BootstrapRecord]
    selected_counts: list[int]
    lower_mass: list[float]
    upper_mass: list[float]
    physical: list[RefitStatistics]
    predictions: list[RefitStatistics]
    physical_covariance: list[float]
    prediction_covariance: list[float]
    complete_predictions: int
    base_predictions: list[PredictionUncertainty]

def bootstrap_multiplicities(groups: int, draws: int, seed: int) -> list[list[int]]: ...
def summarize_bootstrap(source: BootstrapResult, base: FitResult, records: Sequence[BootstrapRecord],
                        levels: Sequence[float]) -> BootstrapResult: ...

class GlobalSampler:
    Sobol: GlobalSampler
    LatinHypercube: GlobalSampler

class DifferentialEvolution:
    """Synchronous DE/rand/1/bin trials.

    Use at least four members, differential weight in (0, 2] and crossover
    probability in [0, 1]. A short population skips evolution.
    """
    population: int
    generations: int
    differential_weight: float
    crossover: float
    def __init__(self, population: int, generations: int, differential_weight: float, crossover: float) -> None: ...

class GlobalFitControls:
    """Explicit optimizer-space search and polish budgets.

    The seed drives Latin hypercube permutations and differential evolution.
    The Sobol sequence is unscrambled. A zero screen budget or polish count
    still permits the dedicated declared-start fit within the wall time.
    """
    sampler: GlobalSampler
    sample_count: int
    seed: int
    de: DifferentialEvolution | None
    polish_count: int
    cluster_distance: float
    screen_evaluation_budget: int
    maximum_iterations: int
    maximum_elapsed_time_seconds: float
    def __init__(self, sampler: GlobalSampler, sample_count: int, seed: int, de: DifferentialEvolution | None,
        polish_count: int, cluster_distance: float, screen_evaluation_budget: int, maximum_iterations: int,
        maximum_elapsed_time_seconds: float) -> None: ...

class GlobalSample:
    """One screened or evolved point in optimizer coordinates.

    Measured-input corrections follow the model coordinates. An unavailable
    trial has a status and cause, with no cost.
    """
    point: list[float]
    cost: float | None
    status: ObservationStatus
    cause: str
    stage: str

class GlobalPolish:
    """One attempted local fit, with its zero-based sample index when screened."""
    sample: int | None
    declared_start: bool
    fit: FitResult

class GlobalMinimum:
    """A settled cluster. Members and best are indices into polished."""
    members: list[int]
    best: int
    cost: float

class GlobalFitResult:
    """Search history, full local results and settled clusters.

    Selected indices address samples. The best index addresses polished.
    Generations contains the population minimum after each complete generation.
    A time stop makes the result host dependent. The declared-start guarantee
    holds once its equivalent local fit completes and is usable.
    """
    samples: list[GlobalSample]
    generations: list[float]
    de_status: str
    de_requested_population: int
    successful_screen_samples: int
    selected: list[int]
    polished: list[GlobalPolish]
    minima: list[GlobalMinimum]
    best: FitResult | None
    best_index: int | None
    screen_evaluations: int
    polish_evaluations: int
    budget_stop: str
    reproducible: bool
    declared_start_guarantee_established: bool

def global_fit(parameters: Parameters, thermochemistry: ThermochemistryRecord | None,
        coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], weights: Sequence[float],
        fit_controls: FitControls, controls: GlobalFitControls, holds: Sequence[HydrationHold],
        checks: Sequence[CheckGroup], baseline: Parameters | None, singular_vectors: bool,
        minimax: MinimaxRequest | None, uncertainty: MeasurementUncertainty | None, groups: Sequence[int],
        priors: Sequence[GaussianPrior], calibration_laws: Mapping[str, ReactionLogPolynomial]) -> GlobalFitResult: ...

class EpsilonConstraint:
    """Minimize the primary cost at each declared normalized limit on the others."""
    primary: int
    levels: list[float]
    def __init__(self, primary: int, levels: Sequence[float]) -> None: ...

class AugmentedChebyshev:
    """Minimize the maximum weighted normalized cost plus augmentation times the sum."""
    weights: list[list[float]]
    augmentation: float
    def __init__(self, weights: Sequence[Sequence[float]], augmentation: float) -> None: ...

class ParetoPoint:
    """One declared scalarization, retained even when stopped or dominated."""
    status: str
    message: str
    solver_status: str
    application_status: str
    iterations: int
    failures: list[TrialFailure]
    first_numerical_failure: Convergence | None
    start: list[float]
    optimizer: list[float]
    physical: list[float]
    f: list[float]
    normalized: list[float]
    primal: float | None
    stationarity: float | None
    dual_sign: float | None
    complementarity: float | None
    feasible: bool
    stationary: bool
    usable: bool
    dominated: bool
    nondominated: bool
    ideal_improved: bool
    duplicate_of: int | None

class ParetoResult:
    """Local anchor fits, their group costs and the ordered sweep."""
    anchors: list[FitResult]
    payoff: list[list[float]]
    ideal_estimate: list[float]
    nadir_estimate: list[float]
    scales: list[float]
    no_tradeoff: list[int]
    points: list[ParetoPoint]
    stop: str

def pareto(parameters: Parameters, thermochemistry: ThermochemistryRecord | None,
        coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], weights: Sequence[float],
        controls: FitControls, holds: Sequence[HydrationHold], minimax: MinimaxRequest | None,
        uncertainty: MeasurementUncertainty | None, priors: Sequence[GaussianPrior],
        calibration_laws: Mapping[str, ReactionLogPolynomial], objectives: Sequence[Sequence[int]],
        method: EpsilonConstraint | AugmentedChebyshev, tolerance: float, shared_iterations: int,
        shared_seconds: float) -> ParetoResult: ...

class ProfileNoiseScale:
    Known: ProfileNoiseScale
    Estimated: ProfileNoiseScale

class ProfilePoint:
    q_k: float
    F_PL: float | None
    delta: float | None
    delta_scaled: float | None
    optimizer: list[float]
    physical: list[float]
    status: str
    termination: str
    message: str
    usable: bool
    iterations: int
    trial_failures: int
    stability_cost: float
    stability_penalty_active: bool

class ProfileLimit:
    status: str
    bracket: list[float] | None
    interpolated: float | None

class ProfileInterval:
    threshold: float
    lower: ProfileLimit
    upper: ProfileLimit

class ProfileResult:
    base_q: float
    profile_kind: str
    chi_square_calibrated: bool
    time_limit_reached: bool
    points: list[ProfilePoint]
    intervals: list[ProfileInterval]
    largest_delta: float | None
    lower_minimum_found: bool
    lower_minimum_point: int | None

class DesignStatus:
    Available: DesignStatus
    OutsideBounds: DesignStatus
    EvaluationFailed: DesignStatus
    CandidateNotIndependent: DesignStatus
    SingularBaseInformation: DesignStatus

class TargetColumnRole:
    Coordinate: TargetColumnRole
    MeasuredInput: TargetColumnRole

class LogTargetResult:
    outcome: DesignStatus
    status: str
    failure: TrialFailure | None
    target_kind: str
    data_term: float | None
    prior_term: float | None
    log_target: float | None
    column_roles: list[TargetColumnRole]
    gradient: list[float]
    base_gradient: list[float]

class LogTargetEvaluator:
    def __init__(self, parameters: Parameters, thermochemistry: ThermochemistryRecord | None,
        coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], weights: Sequence[float],
        controls: FitControls, holds: Sequence[HydrationHold], minimax: MinimaxRequest | None,
        uncertainty: MeasurementUncertainty | None, priors: Sequence[GaussianPrior],
        calibration_laws: Mapping[str, ReactionLogPolynomial]) -> None: ...
    def __call__(self, point: Sequence[float]) -> LogTargetResult: ...

class DesignCandidate:
    observation: Observation
    weight: float
    measurement_row: int | None
    def __init__(self, observation: Observation, weight: float = 1.0, measurement_row: int | None = None) -> None: ...

class DesignScore:
    outcome: DesignStatus
    status: str
    failure: TrialFailure | None
    row: list[float]
    delta_d: float | None
    lambda_min: float | None
    g: float | None

class DesignStep:
    candidate: int
    log_determinant: float
    lambda_min: float
    g: float | None

class DesignResult:
    outcome: DesignStatus
    status: str
    failure: TrialFailure | None
    rank: int
    log_determinant: float | None
    lambda_min: float | None
    g: float | None
    candidates: list[DesignScore]
    predictions: list[DesignScore]
    greedy: list[DesignStep]

def score_design(parameters: Parameters, thermochemistry: ThermochemistryRecord | None,
        coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], weights: Sequence[float],
        controls: FitControls, holds: Sequence[HydrationHold], minimax: MinimaxRequest | None,
        uncertainty: MeasurementUncertainty | None, priors: Sequence[GaussianPrior],
        calibration_laws: Mapping[str, ReactionLogPolynomial], point: Sequence[float],
        candidates: Sequence[DesignCandidate], prediction_set: Sequence[DesignCandidate] | None,
        greedy_count: int) -> DesignResult: ...

def profile_likelihood(parameters: Parameters, thermochemistry: ThermochemistryRecord | None,
        coordinates: Sequence[Coordinate] | CoordinateSet, observations: Sequence[Observation], weights: Sequence[float],
        controls: FitControls, base: FitResult, coordinate: int, grid: Sequence[float], thresholds: Sequence[float],
        noise_scale: ProfileNoiseScale, seconds: float, point_iterations: Sequence[int], holds: Sequence[HydrationHold],
        checks: Sequence[CheckGroup], baseline: Parameters | None, minimax: MinimaxRequest | None,
        uncertainty: MeasurementUncertainty | None, groups: Sequence[int], priors: Sequence[GaussianPrior],
        calibration_laws: Mapping[str, ReactionLogPolynomial]) -> ProfileResult: ...

def fit(parameters: Parameters, thermochemistry: Optional[ThermochemistryRecord], coordinates: Sequence[Coordinate] | CoordinateSet,
        observations: Sequence[Observation], weights: Sequence[float], controls: FitControls, holds: Sequence[HydrationHold] = ...,
        checks: Sequence[CheckGroup] = ..., baseline: Parameters | None = ..., singular_vectors: bool = ...,
        starts: Optional[Sequence[Sequence[float]]] = None, iterations: Optional[int] = None,
        seconds: Optional[float] = None, minimax: MinimaxRequest | None = ...,
        uncertainty: MeasurementUncertainty | None = ...,
        prediction_rows: Sequence[Observation] = ..., groups: Sequence[int] = ...,
        bootstrap: tuple[FitResult, Sequence[Sequence[int]], Sequence[float]] | None = None,
        priors: Sequence[GaussianPrior] = ..., calibration_laws: Mapping[str, ReactionLogPolynomial] = ...
        ) -> FitResult | list[FitResult] | BootstrapResult:
    """Estimate bounded parameters with native least squares or explicitly requested minimax.

    Parameters
    ----------
    parameters : Parameters
        Admitted native EOS parameters.
    thermochemistry : Optional[ThermochemistryRecord]
        Optional species thermal records in component order; absence leaves ideal/total consumers unavailable.
    coordinates : Sequence[Coordinate]
        Ordered affine physical parameter/source coordinates.
    observations : Sequence[Observation]
        Ordered reported quantities with physical inputs, source conventions and residual forms.
    weights : Sequence[float]
        Nonnegative relative row weights; empty means all one. Least-squares residuals are sqrt(weight)*r; zero-weight rows are final reports. Known measurement models require unit positive weights.
    controls : FitControls
        Required iteration/elapsed budgets and named native tolerances.
    holds : Sequence[HydrationHold]
        Ordered dependent Born-diameter constraints, resolved by exact native held-row solves.
    checks : Sequence[CheckGroup]
        Declared final error groups; these do not silently change the estimator.
    baseline : Parameters | None
        Optional separately stored source parameters used to freeze baseline check thresholds.
    singular_vectors : bool
        Request local objective-Jacobian singular vectors in the returned covariance evidence.
    starts : Optional[Sequence[Sequence[float]]]
        Optional ordered dimensionless model optimizer starts; None requests a single start. Sequence mode has shared budgets and refuses unsupported coordinate/measurement forms.
    iterations : Optional[int]
        Optional shared sequence iteration budget; None uses controls.maximum_iterations.
    seconds : Optional[float]
        Optional shared sequence wall-time budget in seconds; None uses controls.maximum_elapsed_time_seconds.
    minimax : MinimaxRequest | None
        Explicit constrained-estimation request; None selects Ceres least squares.
    uncertainty : MeasurementUncertainty | None
        Optional known Gaussian physical measurement-error declaration, including shared input corrections and optional covariance.

    Returns
    -------
    Union[FitResult, list[FitResult]]
        One FitResult, or ordered list for explicit sequence starts; each retains its own termination, checks and availability.

    Notes
    -----
    Ceres uses exact native columns. Minimax has distinct local feasibility/stationarity evidence and no covariance. Failed trials retain their original cause; returned candidates remain calibration results, not physical validation. See ALG-FIT.
    """
    ...

class CheckMetric:
    """Error convention for native parameter-estimation checks.

    Notes
    -----
    Native enum name/value properties follow the module convention in epcsaft._core.
    """
    AbsoluteDifference: CheckMetric
    """Absolute prediction-minus-observation difference in the observation unit; the retained
    signed error is prediction-observation.
    """
    AbsoluteLog10Ratio: CheckMetric
    """Absolute log10(prediction/observation), in decades; both arguments must be positive, and
    retained row errors keep their sign.
    """

class HydrationHold:
    """Eliminate one Born diameter by holding a single-ion solvation target.

    Notes
    -----
    Both inner criteria apply. The dependent derivative is formed from the exact held-row slope; a failed hold is not substituted by a fixed guessed diameter. See dependent_born_diameter_derivative in engine/docs/equations.md.
    """
    def __init__(self) -> None:
        """Initialize HydrationHold from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    reference: Observation
    """SolvationGibbsEnergy observation defining the target in observed, J/mol."""
    lower: float
    """Lower Born-diameter bracket in angstrom."""
    upper: float
    """Upper Born-diameter bracket in angstrom."""
    energy_tolerance: float
    """Positive target energy-residual criterion in J/mol."""
    diameter_tolerance: float
    """Positive achieved diameter-uncertainty criterion in angstrom."""
    maximum_iterations: int
    """Positive inner safeguarded-Newton iteration limit."""

class HoldResult:
    """Held-diameter residual and exact implicit derivatives."""
    energy_error: float
    """Signed held solvation-energy residual in J/mol."""
    correction: float
    """Magnitude of the last Newton correction abs(H/H_d), angstrom."""
    uncertainty: float
    """Achieved diameter uncertainty min(correction, bracket width), angstrom; a local numerical
    estimate.
    """
    derivative: float
    """Held-row partial H_d in J/(mol angstrom)."""
    parameter_derivative: list[float]
    """Held energy-row partials in EvaluatedCoordinates.active order: independent EOS targets followed by held Born diameters, excluding reaction-coordinate rows. Units are J/mol divided by each active parameter's native unit.
    """
    iterations: int
    """Inner safeguarded-Newton iteration count."""

    rank: NumericalRank
    """Scalar hold derivative rank and its actual cutoff."""

class EvaluatedCoordinates:
    """Mapped candidate parameters, dependent diameters and reaction laws."""
    reaction_laws: dict[str, ReactionLogPolynomial]
    """Completed native ln K(T) laws keyed by reaction name; replay these laws without applying the
    fitted coordinates again.
    """
    parameters: Parameters
    """Native EOS parameters after affine mapping and held-diameter resolution."""
    active: list[ActiveParameter]
    """EOS physical-row ActiveParameters, independent targets followed by held Born diameters;
    reaction rows are not ActiveParameters.
    """
    physical: list[float]
    """Physical target values in EOS-target, held-diameter, then reaction order, with each row's
    native unit.
    """
    map: list[float]
    """Flattened row-major (r, u) exact D=d(physical)/d(model optimizer), including holds and
    target multipliers; row units per dimensionless optimizer increment.
    """
    holds: list[HoldResult]
    """HoldResult per declared hold in input order."""

class CheckGroup:
    """Declared final error group and optional fixed or baseline thresholds.

    Notes
    -----
    Checks re-evaluate stored parameters at the original observations without resolving hydration holds. A failed group is not proof that no feasible fit exists.
    """
    def __init__(self) -> None:
        """Initialize CheckGroup from the declared inputs.

        Returns
        -------
        None
            None.
        """
        ...
    name: str
    """Caller check-group identity."""
    rows: list[int]
    """Observation indices in the group, in declared reporting order."""
    metric: CheckMetric
    """Absolute-difference or absolute-decades error convention."""
    maximum: float | None
    """Optional maximum-error threshold in the metric unit."""
    mean: float | None
    """Optional arithmetic mean-absolute-error threshold in the metric unit."""
    baseline: bool
    """Freeze thresholds from the separately supplied baseline parameter set under the native check
    rules.
    """
    report_only: bool
    """Report failures without changing candidate acceptance; omitted from minimax trial
    constraints.
    """

class CheckResult:
    """Signed row errors and absolute-error group statistics."""
    name: str
    """Declared check-group identity."""
    unit: str
    """Metric unit: physical observation unit for Difference or log10 decades for ratio errors."""
    status: str
    """Native availability and threshold outcome; unavailable rows remain explicit."""
    rows: list[int]
    """Observation indices in reporting order."""
    failed_rows: list[int]
    """Observation indices whose final check evaluation was unavailable or whose absolute error
    exceeded the maximum threshold; a mean-only failure need not identify an individual row.
    """
    errors: list[float]
    """Signed physical differences or signed log10 ratios, corresponding to rows; group statistics
    use absolute values.
    """
    slopes: list[float]
    """Signed-error derivative with respect to prediction: 1 for Difference or
    1/(prediction*ln(10)) for log10 ratio; inverse prediction units for the latter.
    """
    maximum: float
    """Maximum retained absolute error in unit; interpret only with status, since an unavailable
    row need not replace a partial maximum.
    """
    mean: float
    """Arithmetic mean absolute error in unit; interpret only with status and failed_rows."""
    argmax: int
    """Observation-row index attaining the maximum absolute error; meaningful only for an available
    group.
    """
    maximum_threshold: float | None
    """Effective maximum threshold in unit, or None without one."""
    mean_threshold: float | None
    """Effective mean threshold in unit, or None without one."""
    baseline_maximum: float | None
    """Frozen baseline maximum absolute error in unit; native binding returns None when no baseline
    value exists.
    """
    baseline_mean: float | None
    """Frozen baseline mean absolute error in unit; native binding returns None when no baseline
    value exists.
    """
    report_only: bool
    """Whether this group's failure is excluded from acceptance decisions."""

def evaluate_coordinates(parameters: Parameters, set: CoordinateSet, optimizer: Sequence[float], holds: Sequence[HydrationHold], thermochemistry: ThermochemistryRecord | None = ..., solver_options: Mapping[str, float] | None = None) -> EvaluatedCoordinates:
    """Map one optimizer point and solve its declared dependent diameters.

    Parameters
    ----------
    parameters : Parameters
        Admitted native EOS parameters.
    set : CoordinateSet
        Ordered native CoordinateSet.
    optimizer : Sequence[float]
        Length u of dimensionless model coordinates.
    holds : Sequence[HydrationHold]
        Ordered hydration holds, each with a declared bracket and two numerical criteria.
    thermochemistry : ThermochemistryRecord | None
        Optional species thermal records in component order; absence leaves ideal/total consumers unavailable.
    solver_options : Mapping[str, float] | None
        Optional mapping of admitted named numerical settings; None uses source defaults.

    Returns
    -------
    EvaluatedCoordinates
        EvaluatedCoordinates including physical target order, exact map and completed reaction laws.

    Notes
    -----
    The exact map includes target coefficients and implicit held-diameter derivatives; failed inner admission is not replaced by a guessed value.
    """
    ...
def evaluate_checks(stored: Parameters, observations: Sequence[Observation], checks: Sequence[CheckGroup], baseline: Parameters | None = ..., solver_options: Mapping[str, float] | None = None,
    calibration_laws: Mapping[str, ReactionLogPolynomial] = ...) -> list[CheckResult]:
    """Re-evaluate final check groups at stored physical parameters.

    Parameters
    ----------
    stored : Parameters
        Stored native parameter set; held diameters are consumed as stored, not resolved again.
    observations : Sequence[Observation]
        Original declared physical observations.
    checks : Sequence[CheckGroup]
        Ordered final check groups.
    baseline : Parameters | None
        Optional stored source parameters for native baseline threshold rules.
    solver_options : Mapping[str, float] | None
        Optional mapping of admitted named numerical settings; None uses source defaults.

    Returns
    -------
    list[CheckResult]
        CheckResult list in check-group order, preserving unavailable rows.

    Notes
    -----
    This is a point check and does not fit parameters. Report-only failures are retained independently of acceptance.
    """
    ...

def observations_at(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, optimizer: Sequence[float], holds: Sequence[HydrationHold], observations: Sequence[Observation], errors: Sequence[float],
    thermochemistry: Optional[ThermochemistryRecord] = None, solver_options: Mapping[str, float] | None = None,
    calibration_laws: Mapping[str, ReactionLogPolynomial] = ...) -> list[Observation]:
    """Construct observation values at a declared native parameter point with signed errors.

    Parameters
    ----------
    parameters : Parameters
        Admitted native EOS parameters.
    coordinates : Sequence[Coordinate]
        Ordered affine physical coordinate declarations.
    optimizer : Sequence[float]
        Dimensionless model point in coordinate order.
    holds : Sequence[HydrationHold]
        Ordered native hydration holds.
    observations : Sequence[Observation]
        Template observations supplying physical states and source conventions.
    errors : Sequence[float]
        One signed physical difference or signed log10 error per observation in native check-error convention, not an uncertainty.
    thermochemistry : Optional[ThermochemistryRecord]
        Optional species thermal records in component order; absence leaves ideal/total consumers unavailable.
    solver_options : Mapping[str, float] | None
        Optional mapping of admitted named numerical settings; None uses source defaults.

    Returns
    -------
    list[Observation]
        Fresh Observation list in input order with manufactured reported values.

    Notes
    -----
    This makes numerical recovery cases, not new measurements or physical validation. Native code evaluates the point before changing observation values.
    """
    ...

class ObservationEvaluation:
    """Native point predictions, exact columns and optional measurement evidence.

    Notes
    -----
    For Difference, dr/dv=(dy/dv)/scale; for LogRatio, dr/dv=(dy/dv)/prediction. These point-reader prediction columns must not be confused with weighted Ceres residual columns. See ALG-FIT.
    """
    stability_predictions: list[Optional[Prediction]]
    data_cost: float
    stability_cost: float

    saturation_predictions: list[Optional[Prediction]]

    first_numerical_failure: Optional[Convergence]
    """First producer refusal in the eligible row prefix."""
    first_numerical_failure_observation: int
    """Source row, meaningful only when a first cause is present."""
    solver_options: list[dict[str, Any]]
    """Effective named numerical settings and provenance."""
    reconciliation: InputReconciliation | None
    """Standardized candidate input corrections and complete objective columns, or None without a
    measurement declaration.
    """
    state_densities: list[list[float]]
    """Ragged per-observation density evidence in mol/m^3 when retained for uncertainty evaluation:
    central state/declared phases first, then reference ladder and pure-solvent states where
    present; otherwise empty.
    """
    reference_values: list[list[float]]
    """Ragged per-observation dimensionless reference ln fugacity coefficients in cation/anion
    order, followed by pure-solvent ln fugacity coefficient when present; otherwise empty.
    """
    predictions: list[float]
    """Length N of physical predictions in observation order; units depend on ObservationKind and
    statuses retain refusals.
    """
    gradient: list[float]
    """Flattened row-major (N, r) exact raw physical prediction partials, observation/physical-row
    order; prediction units per native physical-row unit.
    """
    optimizer_gradient: list[float]
    """Flattened row-major prediction columns in model optimizer order, including physical
    input-motion columns when declared; prediction units per dimensionless optimizer increment.
    """
    residual_optimizer_gradient: list[float]
    """Unit-weight dimensionless residual columns in optimizer order; with uncertainty, the
    complete standardized and optionally whitened objective columns including input penalties.
    """
    chart: EvaluatedCoordinates
    """Evaluated physical coordinate map, held diameters and completed reaction laws."""
    statuses: list[ObservationStatus]
    """One availability or refusal cause per observation in input order."""
def evaluate_observations(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, optimizer: Sequence[float],
    holds: Sequence[HydrationHold], observations: Sequence[Observation],
    thermochemistry: Optional[ThermochemistryRecord] = None,
    uncertainty: MeasurementUncertainty | None = ..., solver_options: Mapping[str, float] | None = None,
    calibration_laws: Mapping[str, ReactionLogPolynomial] = ...) -> ObservationEvaluation:
    """Evaluate declared predictions and exact point columns without optimizing.

    Parameters
    ----------
    parameters : Parameters
        Admitted native EOS parameters.
    coordinates : Sequence[Coordinate]
        Ordered affine physical parameter/source coordinates.
    optimizer : Sequence[float]
        Dimensionless model coordinates, extended by standardized input corrections when declared.
    holds : Sequence[HydrationHold]
        Ordered native hydration holds.
    observations : Sequence[Observation]
        Ordered physical observation declarations.
    thermochemistry : Optional[ThermochemistryRecord]
        Optional species thermal records in component order; absence leaves ideal/total consumers unavailable.
    uncertainty : MeasurementUncertainty | None
        Optional known measurement-error model for shared input corrections and whitening.
    solver_options : Mapping[str, float] | None
        Optional mapping of admitted named numerical settings; None uses source defaults.

    Returns
    -------
    ObservationEvaluation
        ObservationEvaluation with physical and optimizer prediction columns and unit-weight residual columns.

    Notes
    -----
    No optimizer success is inferred from point evaluation. Raw prediction columns and standardized/whitened residual columns have distinct meanings.
    """
    ...
def evaluate_minimax(parameters: Parameters, coordinates: Sequence[Coordinate] | CoordinateSet, optimizer: Sequence[float],
    holds: Sequence[HydrationHold], observations: Sequence[Observation], checks: Sequence[CheckGroup],
    baseline: Parameters | None, minimax: MinimaxRequest, thermochemistry: Optional[ThermochemistryRecord] = None, solver_options: Mapping[str, float] | None = None,
    calibration_laws: Mapping[str, ReactionLogPolynomial] = ...) -> FitResult:
    """Evaluate the native minimax rows at the declared starting point without optimizing.

    Parameters
    ----------
    parameters : Parameters
        Admitted native EOS parameters.
    coordinates : Sequence[Coordinate]
        Ordered affine physical coordinates supported by minimax.
    optimizer : Sequence[float]
        Dimensionless model optimizer point.
    holds : Sequence[HydrationHold]
        Ordered native hydration holds.
    observations : Sequence[Observation]
        Ordered physical observations.
    checks : Sequence[CheckGroup]
        Declared final/error guard groups.
    baseline : Parameters | None
        Optional source parameter set for frozen check thresholds.
    minimax : MinimaxRequest
        Explicit positive epigraph, row-scale and feasibility controls.
    thermochemistry : Optional[ThermochemistryRecord]
        Optional species thermal records in component order; absence leaves ideal/total consumers unavailable.
    solver_options : Mapping[str, float] | None
        Optional mapping of admitted named numerical settings; None uses source defaults.

    Returns
    -------
    FitResult
        FitResult with minimax row values/columns and frozen checks; no optimization or stationarity certificate.

    Notes
    -----
    The native point reader shares the constrained estimator row algebra and retains its local availability limits.
    """
    ...
def formula_composition(solvent_fractions: Sequence[float], parameters: Parameters, ion_indices: tuple[int, int],
    stoichiometry: tuple[int, int], molality: float) -> list[float]:
    """Convert one charge-neutral salt formula molality into explicit mole fractions.

    Parameters
    ----------
    solvent_fractions : Sequence[float]
        Length n of normalized, charge-neutral solvent mole fractions in component_ids order; no formula ions are inserted here.
    parameters : Parameters
        Admitted native EOS parameters.
    ion_indices : tuple[int, int]
        Two component indices in (cation, anion) order.
    stoichiometry : tuple[int, int]
        Two positive formula-unit ion counts in (cation, anion) order; the resulting formula must be charge neutral.
    molality : float
        Finite positive formula-unit concentration in mol/kg declared solvent; zero is refused.

    Returns
    -------
    list[float]
        Length n normalized dimensionless mole fractions in component_ids order.

    Notes
    -----
    Uses declared solvent molar masses and positive ion counts; formula molality is mol salt/kg solvent. The native owner enforces solvent and formula electroneutrality. See formula_unit_composition in engine/docs/equations.md.
    """
    ...

class EquilibriumStart:
    """One seed for the same thermodynamic declaration.

    Notes
    -----
    Seeds carry no thermodynamic constraints. Native admission rejects incompatible or conflicting seed representations.
    """
    coordinates: list[float]
    """Optional full native compiled coordinate vector, including multipliers; empty selects
    physical seed construction.
    """
    amounts: list[float]
    """Optional fluid-phase amount guesses in mol, phase order; empty leaves them unspecified."""
    compositions: list[list[float]]
    """Optional ragged mole-fraction guesses in phase order. Each nonempty row follows that phase's declared support, with one entry per declared support component; an empty row leaves that phase unspecified.
    """
    packing_fractions: list[Optional[float]]
    """Optional per-phase dimensionless packing guesses; each None leaves that phase unspecified."""
    temperature: Optional[float]
    """Optional positive temperature guess in K for a free temperature."""
    pressure: Optional[float]
    """Optional positive pressure guess in Pa for a free pressure."""
    previous: Optional[EquilibriumResult]
    """Optional previous EquilibriumResult supplying a compatible starting state; not a replacement
    physical declaration.
    """
    def __init__(self, *, coordinates: Sequence[float] = ..., amounts: Sequence[float] = ...,
                 compositions: Sequence[Sequence[float]] = ..., packing_fractions: Sequence[Optional[float]] = ...,
                 temperature: Optional[float] = None, pressure: Optional[float] = None,
                 previous: Optional[EquilibriumResult] = None) -> None:
        """Initialize EquilibriumStart from the declared inputs.

        Parameters
        ----------
        coordinates : Sequence[float]
            Initial value of EquilibriumStart.coordinates; see its attribute description for units and ordering.
        amounts : Sequence[float]
            Initial value of EquilibriumStart.amounts; see its attribute description for units and ordering.
        compositions : Sequence[Sequence[float]]
            Initial value of EquilibriumStart.compositions; see its attribute description for units and ordering.
        packing_fractions : Sequence[Optional[float]]
            Initial value of EquilibriumStart.packing_fractions; see its attribute description for units and ordering.
        temperature : Optional[float]
            Initial value of EquilibriumStart.temperature; see its attribute description for units and ordering.
        pressure : Optional[float]
            Initial value of EquilibriumStart.pressure; see its attribute description for units and ordering.
        previous : Optional[EquilibriumResult]
            Initial value of EquilibriumStart.previous; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class EquilibriumWorkLimits:
    """Shared and per-attempt budgets for declared equilibrium starts.

    Notes
    -----
    None leaves that limit undeclared. Limits are checked by the native driver; a callback/evaluation in progress can overrun the elapsed deadline.
    """
    attempts: Optional[int]
    """Optional maximum attempted-start count."""
    iterations: Optional[int]
    """Optional shared iteration budget across attempts and seed sub-solves."""
    attempt_iterations: Optional[int]
    """Optional maximum iterations within one attempt."""
    seconds: Optional[float]
    """Optional total elapsed-time budget in seconds."""
    attempt_seconds: Optional[float]
    """Optional per-attempt elapsed-time budget in seconds."""
    def __init__(self, *, attempts: Optional[int] = None, iterations: Optional[int] = None,
                 attempt_iterations: Optional[int] = None, seconds: Optional[float] = None,
                 attempt_seconds: Optional[float] = None) -> None:
        """Initialize EquilibriumWorkLimits from the declared inputs.

        Parameters
        ----------
        attempts : Optional[int]
            Initial value of EquilibriumWorkLimits.attempts; see its attribute description for units and ordering.
        iterations : Optional[int]
            Initial value of EquilibriumWorkLimits.iterations; see its attribute description for units and ordering.
        attempt_iterations : Optional[int]
            Initial value of EquilibriumWorkLimits.attempt_iterations; see its attribute description for units and ordering.
        seconds : Optional[float]
            Initial value of EquilibriumWorkLimits.seconds; see its attribute description for units and ordering.
        attempt_seconds : Optional[float]
            Initial value of EquilibriumWorkLimits.attempt_seconds; see its attribute description for units and ordering.

        Returns
        -------
        None
            None.
        """
        ...

class DensityPathologyIsotherm:
    """One declared temperature and its fixed-composition density evidence."""
    temperature_k: float
    diagnostics: DensityDiagnostics
    loop_pairs: list[DensityLoopPair]

class DensityPathologyCriticalCandidate:
    """One critical start derived from a disappearing signed loop."""
    temperature_bracket_k: list[float]
    """The adjacent lower and upper declared isotherm temperatures in K."""
    source_fold_indices: list[int]
    """Downward and upward fold indices in the lower isotherm's diagnostics."""
    result: Optional[EquilibriumResult]
    """Native attempted result, or None if the shared budget refused the attempt."""
    confirmed: bool
    cause: str

class DensityPathologyReport:
    """Finite isotherm and critical-candidate evidence for one parameter set."""
    probe_pressure_pa: float
    isotherms: list[DensityPathologyIsotherm]
    critical_candidates: list[DensityPathologyCriticalCandidate]
    additional_dense_loop: bool
    multiple_critical_points: bool
    partial: bool
    stop: str

def density_pathology_report(model: HelmholtzModel, temperature_nodes: Sequence[float], pressure: float,
    density_request: DensityDiagnosticRequest, critical_limits: EquilibriumWorkLimits) -> DensityPathologyReport: ...

class EquilibriumStartsResult:
    """Ordered start outcomes and actual budget use."""
    domain_violations: list[OutsideDomain] | None
    selected: Optional[int]
    """Index of the first result that meets the requested tolerance, otherwise the first published result, or None if no result was published."""
    results: list[Optional[EquilibriumResult]]
    """One optional result per declared start in input order; None preserves an unrun/refused
    attempt with causes.
    """
    causes: list[str]
    """Explanation per start, including why an attempt was not run."""
    attempt_seconds: list[float]
    """Elapsed seconds per declared start."""
    iterations: int
    """Total consumed iterations across attempts."""
    seconds: float
    """Total elapsed wall time in seconds."""
    overrun_seconds: float
    """Elapsed deadline overrun in seconds, reported rather than hidden."""
    budget_exhausted: bool
    """Whether a declared shared work limit was exhausted."""

def solve_equilibrium_starts(model: HelmholtzModel, problem: EquilibriumProblem, starts: list[EquilibriumStart], limits: EquilibriumWorkLimits) -> EquilibriumStartsResult:
    """Evaluate declared seeds under shared native work limits.

    Parameters
    ----------
    model : HelmholtzModel
        Native Helmholtz model with declared parameters, active coordinates and optional thermochemistry.
    problem : EquilibriumProblem
        One thermodynamic declaration shared by every seed.
    starts : list[EquilibriumStart]
        Ordered native seeds; none selects new physical inputs.
    limits : EquilibriumWorkLimits
        Declared shared and per-attempt work limits.

    Returns
    -------
    EquilibriumStartsResult
        EquilibriumStartsResult preserving input order, unrun causes and selected-result identity.

    Notes
    -----
    All attempts use the same native solve and stopping admission. A finite seed search is not proof of global equilibrium.
    """
    ...

def reaction_log10_reciprocal(law: ReactionLogPolynomial) -> list[float]:
    """Convert a natural-log reaction law to a decadic reciprocal-temperature form.

    Parameters
    ----------
    law : ReactionLogPolynomial
        Native ln K=a+b/T+c*ln(T/Tref)+d*T source correlation.

    Returns
    -------
    list[float]
        Three coefficients [A, B, C] of -log10 K = A/T + B + C*T, in K, dimensionless and 1/K.

    Notes
    -----
    Returns [-b/ln(10), -a/ln(10), -d/ln(10)]. A nonzero logarithmic coefficient c is refused; no refit, standard-state change or validity-range extension is performed.
    """
    ...

class SpeciesActivities:
    standard_molality_mol_per_kg: float | None
    solvent_index: int | None
    log_activities: list[float | None]
    activities: list[float | None]
    causes: list[str]

class PhaseSnapshot:
    temperature: float
    pressure: float
    kind: PhaseKind
    mole_fractions: list[float]
    support: list[int] | None
    amount_mol: float | None
    standard_state_id: str | None

class DrivingForceStatus:
    Available: DrivingForceStatus
    GaugeDependent: DrivingForceStatus
    SpeciesUnavailable: DrivingForceStatus
    StandardUnavailable: DrivingForceStatus
    PhaseUnavailable: DrivingForceStatus
    Nonfinite: DrivingForceStatus

class DrivingForce:
    status: DrivingForceStatus
    affinity_j_per_mol: float | None
    affinity_over_rt: float | None
    cause: str
    domain_violations: list[OutsideDomain] | None

@overload
def reaction_affinity(model: HelmholtzModel, phase: PhaseSnapshot, reaction: ReactionSpec,
    conserved_rows: Sequence[Sequence[float]], source_reference: NeutralReferenceDeclaration | None) -> DrivingForce: ...
@overload
def reaction_affinity(model: IdealMoleFraction, phase: PhaseSnapshot, reaction: ReactionSpec,
    conserved_rows: Sequence[Sequence[float]]) -> DrivingForce: ...
def phase_transfer_driving_force(model: HelmholtzModel, donor: PhaseSnapshot, receiver: PhaseSnapshot,
    transfer: Sequence[float]) -> DrivingForce: ...

class ReactionActivities:
    phase_index: int
    reaction_index: int
    basis: str
    cause: str
    reference_pressure_pa: float | None
    log_quotient: float | None
    standard_pressure_pa: float | None
    log_pressure_quotient: float | None
    log_pressure_quotient_actions: list[float | None]
    pressure_cause: str
    species: SpeciesActivities

@overload
def reaction_activities(model: HelmholtzModel, result: EquilibriumResult) -> list[ReactionActivities]: ...
@overload
def reaction_activities(model: IdealMoleFraction, result: EquilibriumResult) -> list[ReactionActivities]: ...
def solid_activities(result: EquilibriumResult) -> list[float | None]: ...

class AffineLoading:
    """Declared n(alpha)=initial+alpha*direction, mol; positive loading bounds in mol/mol and target pressure in Pa."""
    initial: list[float]
    direction: list[float]
    lower: float
    upper: float
    seed: float
    pressure: float

class SaturationOperand:
    quantity: Quantity
    """Physical candidate comparison value and its native local numerical estimate."""
    value: float
    error: NumericalEstimate

class SaturationCandidate:
    """Composed state and comparison operands: loading, T, P, then density, packing, amount and all mole fractions per declared phase."""
    state: EquilibriumResult
    operands: list[SaturationOperand]

class SaturationComparison:
    """All pairwise candidate comparison judgments; no transitive chaining of numerical error estimates."""
    left: int
    right: int
    identity: str
    operands: list[EquilibriumComparison]

class SaturationNode:
    """One required grid node: loading in mol/mol, pressure mismatch in Pa, slope in Pa per mol/mol."""
    loading: float
    mismatch: float
    slope: float
    state: EquilibriumResult
    estimates: EquilibriumNumericalEstimates
    action_cause: str
    prior_start: str
    driver_attempts: int
    action_seconds: float
    estimate_seconds: float
    local_estimates: EquilibriumNumericalEstimates
    action_diagnostics: Optional[SolvedStateActionDiagnostics]

class SaturationSearch:
    """Finite grid search evidence for the declared interval or the prefix required by a source cap."""
    loading_cap: Optional[float]
    refusal_convergence: Optional[Convergence]
    refused_operation: Optional[RefusedOperation]
    grid: list[float]
    nodes: list[SaturationNode]
    rejected_starts: list[SaturationNode]
    events: list[tuple[int, int]]
    candidates: list[SaturationCandidate]
    comparisons: list[SaturationComparison]
    causes: list[str]
    groups: list[list[int]]
    accepted: Optional[int]
    first_numerical_failure: Optional[Convergence]
    brackets: int
    iterations: int
    evaluations: int
    hessian_calls: int
    attempts: int
    complete: bool
    declaration: AffineLoading
    work_at_entry: tuple[int, int, int, int]
    """Iterations, evaluations, Hessian callbacks and driver attempts spent before this search."""
    uniqueness_scope: str
    detection_limits: str


class StabilityMeasure:
    """Full-search reduced molar distance and finite numerical evidence."""
    report: StabilityReport
    raw_minimum: Optional[float]
    value: Optional[float]
    uncertainty: Optional[float]
    minimizing_trial: Optional[int]
    minima: list[int]
    cause: str
    event: str
    available: bool


def stability_measure(compiled: CompiledSystem, result: EquilibriumResult,
                      options: StabilityOptions = ...) -> StabilityMeasure: ...


class StabilityTransition:
    observation: int
    previous_optimizer: list[float]
    optimizer: list[float]
    previous_trial: Optional[StabilityTrial]
    trial: Optional[StabilityTrial]
    previous_classification: str
    classification: str
    kind: str

class InterfaceDiagnostics:
    rank: int
    eigenvalues: list[float]
    bulk_pressure_error: list[float]
    bulk_mu_error: float
    bulk_energy_error: list[float]
    residual: float
    min_pivot_ratio: float
    backward_error: float
    multiplier: float
    end_slopes: list[float]
    first_integral: float
    tensions: list[float]
    refinement: list[float]
    tail_error: list[float]
    mesh_error: float
    action_error: list[float]
    tangent_mismatch: list[float]
    branch_difference: float
    pin_error: float
    off_grid_error: float
    history: list[str]
    rejected_profiles: list[list[list[float]]]

class InterfaceResult:
    sigma: float
    z: list[float]
    densities: list[list[float]]
    support: list[int]
    endpoints: list[list[float]]
    actions: list[float]
    diagnostics: InterfaceDiagnostics

def planar_interface(
    compiled: CompiledSystem, result: EquilibriumResult, phases: list[int],
    tangents: list[tuple[list[float], list[float]]], intervals: int, refinements: int, tail_lengths: float,
) -> InterfaceResult: ...


class EventPolicy:
    Stop: EventPolicy
    Cross: EventPolicy


class Transition:
    FluidAppears: Transition
    FluidDisappears: Transition
    SolidAppears: Transition
    SolidExhausts: Transition


class EventStatus:
    Located: EventStatus
    Crossed: EventStatus
    Grazing: EventStatus
    InconsistentSide: EventStatus
    Simultaneous: EventStatus
    AmbiguousIdentity: EventStatus
    UnresolvedTrial: EventStatus
    Unlocated: EventStatus
    CriticalCandidate: EventStatus


class SpecialPoint:
    ThreePhase: SpecialPoint
    Azeotrope: SpecialPoint
    Heteroazeotrope: SpecialPoint
    Plait: SpecialPoint


class EndpointSide:
    Upper: EndpointSide
    Lower: EndpointSide
    Unresolved: EndpointSide


class PhaseDiagramType:
    TypeI: PhaseDiagramType
    TypeII: PhaseDiagramType
    TypeIII: PhaseDiagramType
    TypeIV: PhaseDiagramType
    TypeV: PhaseDiagramType
    TypeVI: PhaseDiagramType

class MonitorOptions:
    cadence: int
    searches: int
    trials: int
    phases: Sequence[PhaseSpec | _Phase] | None
    def __init__(self, *, cadence: int = ..., searches: int = ..., trials: int = ..., phases: Sequence[PhaseSpec | _Phase] | None = ...) -> None: ...

class PhaseSeed:
    kind: PhaseKind | str
    composition: Sequence[float]
    density: float
    def __init__(self, kind: PhaseKind | str, composition: Sequence[float], density: float) -> None: ...

class DiagramSeed:
    temperature: float
    pressure: float
    phases: Sequence[PhaseSeed]
    def __init__(self, temperature: float, pressure: float, phases: Sequence[PhaseSeed]) -> None: ...

class CriticalSeed:
    state: DiagramSeed
    mode: Sequence[float]
    def __init__(self, state: DiagramSeed, mode: Sequence[float] = ...) -> None: ...

class AdjacentTemperature:
    kelvin: float
    error: float
    def __init__(self, kelvin: float, error: float = ...) -> None: ...

class LineOptions:
    arc: ContinuationOptions
    floor: float
    monitor: MonitorOptions | None
    target: tuple[str, float] | None
    work_limits: EquilibriumWorkLimits | None
    def __init__(self, *, arc: ContinuationOptions = ..., floor: float = ..., monitor: MonitorOptions | None = ..., target: tuple[str, float] | None = ..., work_limits: EquilibriumWorkLimits | None = ...) -> None: ...

class DiagramOptions:
    line: LineOptions
    feeds: Sequence[Sequence[float]]
    seeds: Sequence[DiagramSeed]
    discovery: StabilityOptions | None
    max_searches: int
    max_branches: int
    work_limits: EquilibriumWorkLimits | None
    def __init__(self, *, line: LineOptions = ..., feeds: Sequence[Sequence[float]] = ..., seeds: Sequence[DiagramSeed] = ..., discovery: StabilityOptions | None = ..., max_searches: int = ..., max_branches: int = ..., work_limits: EquilibriumWorkLimits | None = ...) -> None: ...

class PathWork:
    attempts: int
    iterations: int
    evaluations: int
    hessian_calls: int

class PathRecord:
    kind: str
    index: int

class ArcTangent:
    direction: list[float]
    metric: list[float]
    pivot: str | None
    rank: int
    backward_error: float
    uncertainty: list[float]

class TurningPoint:
    coordinate: str
    sides: list[PathRecord]
    best: PathRecord
    derivative: float
    extremum: float
    last_change: float
    location_error: float
    width: float
    second_derivative: float
    simple: bool

class ArcAttempt:
    operation: str
    seed: list[float]
    coordinate: float
    result: PathRecord | None
    status: str | None
    scaled_residual: float | None
    failure: str | None
    work: PathWork
    factorizations: int
    searches: int
    trials: int
    subsets: int
    rank: int | None
    condition: float | None
    active_bounds: list[str]

class MonitorScan:
    state: PathRecord
    lineage: int | None
    report: StabilityReport

class StationaryMinimum:
    lineage: int
    trial: StabilityTrial
    distance: float
    error: float

class MonitorEvidence:
    scans: list[MonitorScan]
    retired: list[tuple[PathRecord, int]]
    minima: list[tuple[PathRecord, StationaryMinimum]]

class ContactBracket:
    lineage: int
    bracket: list[PathRecord]
    slopes: list[float]
    errors: list[float]
    distance: list[float]

class PathPhase:
    pressure: float
    composition: list[float]
    amount: float
    volume: float
    eta: float

class PathCenter:
    point: list[float]
    temperature: float
    pressure: float
    feed: list[float]
    feed_total: float
    phases: list[PathPhase]
    present: list[bool]
    clamped: list[int | None]
    parameter_actions: bool

class EventSide:
    declaration: EquilibriumProblem
    tangent: ArcTangent
    center: PathCenter
    higher_order: SolvedStateActionStatus
    value: float
    slope: float
    error: float

class PathEvent:
    transition: Transition
    ordinal: int
    lineage: int | None
    bracket: list[PathRecord]
    located: PathRecord
    distance: float
    before: EventSide
    after: EventSide
    status: EventStatus
    restart: PathRecord | None
    cause: str | None
    fixed_fluid: FluidLimitActions | None
    fixed_solid: SolidLimitActions | None

class LimitAction:
    actions: LimitBatch
    tangent: list[float]
    shadow_distance: float | None
    path_rate: float | None
    slope_errors: list[float]

class LimitBatch:
    order: int
    results: list[LimitValue]
    maximum_backward_error: float
    rank: int | None
    condition: float | None
    used_adjoint: bool
    maximum_energy_order: int
    linear_solves: int

class LimitValue:
    observable: str
    value: float | None
    action: float | None
    status: SolvedStateActionStatus
    diagnostic_message: str | None

class FluidLimitActions:
    status: str
    before: LimitAction | None
    after: LimitAction | None

class SolidLimitActions:
    event: SolidLimitEvent
    before_vertices: list[LimitAction]
    after_vertices: list[LimitAction]
    before: LimitAction | None
    after: LimitAction | None

class SolidLimitEvent:
    status: str
    forcing_h: list[float]
    reduced_matrix_m: list[list[float]]
    before: LimitSide
    after: LimitSide

class LimitSide:
    incident: SolidIncident
    regular_slopes: list[list[float]]

class SolidIncident:
    status: str
    branches: list[SolidVertex]
    unresolved_amounts: list[SolidVertex]
    families: list[SolidFamily]
    subsets_examined: int
    singular_subsets: int

class SolidVertex:
    entering: list[int]
    amount_slopes: list[float]
    dual_slopes: list[float]
    backward_error: float
    grazing: bool

class SolidFamily:
    vertices: list[int]
    rays: list[list[float]]
    null_space: list[list[float]]
    invariants: list[list[float]]
    totals: list[float]

class DiagramBranch:
    seed: DiagramSeed
    sign: float
    trace: SegmentResult
    duplicate_of: int | None
    incident: tuple[int, int] | None
    work: PathWork
    states: list[EquilibriumResult]

class DiagramPoint:
    kind: SpecialPoint
    seed: DiagramSeed
    result: EquilibriumResult | None
    failure: str | None
    work: PathWork

class DiagramSearch:
    feed: list[float]
    result: DiagramDiscovery | None
    failure: str | None
    work: PathWork

class DiagramDiscovery:
    candidate: EquilibriumResult | None
    declarations: list[EquilibriumResult]
    declaration_roles: list[str]
    failures: list[str]
    unsearched: list[str]
    descent_after_split: bool
    declaration_attempt_coordinates: list[list[float]]
    rounds: list[StabilityReport]
    outer_points: list[list[float]]
    final_round: int | None
    vanished_rounds: list[tuple[int, int]]
    termination: str
    message: str
    declaration_invocations: int
    trial_invocations: int

class PureDiagramPoint:
    central: EquilibriumResult
    temperature: float
    pressure: float
    liquid_density: float
    vapor_density: float
    gradient: list[float]
    hessian: list[float]
    tangent_condition: float
    backward_error: float

class PureAttempt:
    component: int
    result: PureDiagramPoint | None
    failure: str | None
    work: PathWork

class PhaseDiagramResult:
    pure: list[PureAttempt]
    searches: list[DiagramSearch]
    branches: list[DiagramBranch]
    points: list[DiagramPoint]
    failures: list[str]
    exhausted: str | None
    work: PathWork
    domain_violations: list[OutsideDomain] | None

class CriticalEndpointResult:
    result: EquilibriumResult
    pair: list[PhaseKind]
    spectator: PhaseKind
    adjacent: list[AdjacentTemperature]
    side: EndpointSide
    domain_violations: list[OutsideDomain] | None

class DiagramNode:
    kind: str
    index: int | None
    coordinate: str | None

class DiagramEdge:
    source: DiagramNode
    to: DiagramNode
    connection: str
    pair: list[PhaseKind] | None
    trace: int

class Connectivity:
    edges: list[DiagramEdge]
    sides: list[EndpointSide]
    exhausted: str | None

class Classification:
    compatible: list[PhaseDiagramType]
    unique: PhaseDiagramType | None
    undetermined: bool

class CriticalLift:
    component: int
    fraction: float
    result: EquilibriumResult | None
    failure: str | None

class GlobalDiagramResult:
    pure: list[EquilibriumResult | None]
    pure_failures: list[str | None]
    lifts: list[CriticalLift]
    pure_connections: list[DiagramSeed | None]
    endpoint_nodes: list[int]
    sections: list[PhaseDiagramResult]
    lines: list[SegmentResult]
    endpoints: list[CriticalEndpointResult]
    graph: Connectivity
    classification: Classification
    failures: list[str]
    exhausted: str | None
    work: PathWork
    domain_violations: list[OutsideDomain] | None

def mixture_critical_point(model: HelmholtzModel, seed: CriticalSeed, limits: EquilibriumWorkLimits | None = None, component_ids: Sequence[str] = ...) -> EquilibriumResult: ...
def binary_phase_diagram(model: HelmholtzModel, *, T: float | None = None, P: float | None = None, options: DiagramOptions | None = None) -> PhaseDiagramResult: ...
def ternary_phase_diagram(model: HelmholtzModel, *, T: float, P: float, options: DiagramOptions | None = None) -> PhaseDiagramResult: ...
def critical_line(model: HelmholtzModel, seed: CriticalSeed, *, options: LineOptions | None = None) -> SegmentResult: ...
def three_phase_line(model: HelmholtzModel, seed: DiagramSeed, *, T: float | None = None, P: float | None = None, options: LineOptions | None = None) -> SegmentResult: ...
def azeotrope_line(model: HelmholtzModel, seed: DiagramSeed, *, options: LineOptions | None = None) -> SegmentResult: ...
def critical_endpoint(model: HelmholtzModel, seed: CriticalSeed, pair: Sequence[PhaseKind | str], *, adjacent: Sequence[AdjacentTemperature] = ..., floor: float | None = None, limits: EquilibriumWorkLimits | None = None) -> CriticalEndpointResult: ...
def global_phase_diagram(model: HelmholtzModel, *, temperatures: Sequence[float] = ..., options: DiagramOptions | None = None) -> GlobalDiagramResult: ...

_PolymerSupport: TypeAlias = tuple[list[float], list[float], list[float], tuple[float, float, float, float],
                                  tuple[float, float, float | None, float, float, float] | None]

def polymer_quadrature(kind: str, fields: dict[str, Any]) -> _PolymerSupport:
    """Return mass nodes, number and weight fractions, moments and spectral diagnostics."""
    ...

def build_polymer(template: ParameterDocument, parent: str, mass_unit: str,
                  segments_per_mass: tuple[float, str] | None, repeat_mass: float | None,
                  kind: str, fields: dict[str, Any]) -> tuple[ParameterDocument, _PolymerSupport, _PolymerSupport]:
    """Materialize a polymer and return both original and achieved supports."""
    ...

def build_copolymer(parent: ParameterDocument, m: float, rows: Sequence[tuple[str, float, float, float]],
                    bonds: Sequence[tuple[str, str, float]], associating_row: str | None
                    ) -> tuple[ParameterDocument, list[str]]:
    """Return the grouped document and active row identifiers."""
    ...

class LocusStability:
    Stable: LocusStability
    Metastable: LocusStability
    Undecided: LocusStability

class ClosureStatus:
    Met: ClosureStatus
    PressurePrecisionLimited: ClosureStatus
    Unresolved: ClosureStatus

class SolidTransition:
    delta_h: float
    delta_s: float
    delta_v: float
    dp_dt: float

class PhaseClosure:
    density: float
    closure: DensityPressureClosure
    status: ClosureStatus

class LocusPoint:
    transition: SolidTransition
    stability: LocusStability
    closure: PhaseClosure

class ReferenceUnavailable:
    bracket: list[float]
    status: MixingStatus
    cause: ContinuationStop

class TriplePoint:
    central: EquilibriumResult
    temperature: float
    pressure: float
    melting: SolidTransition
    sublimation: SolidTransition
    closures: list[PhaseClosure]
    work: PathWork
    domain_violations: list[OutsideDomain] | None

class PureSolidPath:
    path: ContinuationResult
    states: list[EquilibriumResult]
    points: list[LocusPoint]
    end: ContinuationStop | ReferenceUnavailable
    work: PathWork
    domain_violations: list[OutsideDomain] | None

def fusion_log_k_law(t_m: float, p_m: float, delta_h_m: float, delta_cp: float, molar_volume: float,
                     temperature_range: Sequence[float]) -> ReactionLogPolynomial: ...
def triple_point(model: HelmholtzModel, spec: SolidSpec, t_guess: float | None = None, *,
                 options: EquilibriumWorkLimits | None = None) -> TriplePoint: ...
def melting_line(model: HelmholtzModel, spec: SolidSpec, start: TriplePoint | tuple[float, float],
                 options: LineOptions) -> PureSolidPath: ...
def sublimation_line(model: HelmholtzModel, spec: SolidSpec, start: TriplePoint | tuple[float, float],
                     options: LineOptions) -> PureSolidPath: ...

class PropertyQuantity:
    """Bulk property, averaged on a molar basis before any conversion to mass."""
    MolarVolume: PropertyQuantity
    Enthalpy: PropertyQuantity
    Entropy: PropertyQuantity

class LineStatus:
    """Completion of an individual requested curve, including readback."""
    NotStarted: LineStatus
    Complete: LineStatus
    Partial: LineStatus
    Refused: LineStatus

class Homogeneous:
    """Temperature nodes (K) with pressure (Pa) or density (mol/m³) of length one or matching."""
    temperature: Sequence[float]
    pressure: Sequence[float] | None
    molar_density: Sequence[float] | None
    branch: DensityBranch
    def __init__(self, *, temperature: Sequence[float], pressure: Sequence[float] | None = None,
                 molar_density: Sequence[float] | None = None, branch: DensityBranch = DensityBranch.Unspecified) -> None: ...

class Saturation:
    """Pure saturation tie at exactly one of T (K) or P (Pa)."""
    T: float | None
    P: float | None
    def __init__(self, *, T: float | None = None, P: float | None = None) -> None: ...

class Lever:
    """Pure lever target in m³/mol, J/mol or J/(mol K), on the declared basis."""
    quantity: PropertyQuantity
    value: float
    def __init__(self, quantity: PropertyQuantity, value: float) -> None: ...

class Quality:
    """Molar vapor fraction strictly between zero and one."""
    beta: float
    def __init__(self, beta: float) -> None: ...

class PropertyDiagramOptions:
    """Controls for the dome and lines. Target applies to mixture quality traces."""
    arc: ContinuationOptions
    target: tuple[str, float] | None
    discovery: StabilityOptions | None
    work_limits: EquilibriumWorkLimits | None
    def __init__(self, *, arc: ContinuationOptions = ..., target: tuple[str, float] | None = None,
                 discovery: StabilityOptions | None = None, work_limits: EquilibriumWorkLimits | None = None) -> None: ...

class PropertyPhase:
    """Phase label when known, mole fraction of the feed, state and species mole fractions."""
    kind: PhaseKind | None
    fraction: float
    state: State
    composition: list[float]

class PropertyPoint:
    """Native readback at a common temperature (K) and pressure (Pa)."""
    temperature: float
    pressure: float
    phases: list[PropertyPhase]
    feed_phase: int | None
    """Index of the free phase when every other phase has a zero pin."""
    def phase(self, kind: PhaseKind) -> PropertyPhase: ...
    def molar_mass(self) -> float:
        """Return kg/mol for the bulk mixture."""
    def bulk(self, quantity: PropertyQuantity, *, basis: CaloricBasis = CaloricBasis.Declared,
             mass: bool = False) -> float:
        """Return volume, enthalpy or entropy per mole or per kg in SI units."""
    def vapor_mole_fraction(self) -> float: ...
    def vapor_mass_fraction(self) -> float: ...

class PropertyCurve:
    """Ordered rows with aligned failure messages and a separate critical point."""
    points: list[PropertyPoint | None]
    point_failures: list[str | None]
    path: SegmentResult
    critical: PropertyPoint | None
    critical_failure: str | None
    status: LineStatus
    failure: str | None
    exhausted: WorkLimit | None
    work: PathWork
    domain_violations: list[OutsideDomain] | None

class PropertyDiagram:
    """One liquid–vapor dome, isolines in declaration order and aggregate work."""
    dome: PropertyCurve
    lines: list[PropertyCurve]
    work: PathWork
    domain_violations: list[OutsideDomain] | None

def property_point(result: EquilibriumResult) -> PropertyPoint: ...
def property_diagram(model: HelmholtzModel, feed: Sequence[float], t: float | None, p: float | None,
                     guess: float | None, isolines: Sequence[Homogeneous | Saturation | Lever | Quality],
                     options: PropertyDiagramOptions) -> PropertyDiagram: ...

class CloudSeed:
    xi: float
    state: DiagramSeed
    def __init__(self, xi: float, state: DiagramSeed) -> None: ...

class CloudOptions:
    _fixed_controls: tuple[str, ...]
    arc: ContinuationOptions
    xi: tuple[float, float]
    monitor: MonitorOptions | None
    max_branches: int
    work_limits: EquilibriumWorkLimits | None
    def __init__(self, *, arc: ContinuationOptions = ..., xi: tuple[float, float] = ..., monitor: MonitorOptions | None = ..., max_branches: int = ..., work_limits: EquilibriumWorkLimits | None = ...) -> None: ...

class PolymerPhase:
    xi: float
    polymer_mass_fractions: list[float]
    mn: float
    mw: float
    dispersity: float

class CloudPoint:
    temperature: float
    pressure: float
    feed: PolymerPhase
    shadow: PolymerPhase

class LeanBound:
    phase: int
    species: int
    ln_x: float
    bound: float
    required: float
    residual: float

class CloudArm:
    seed: CloudSeed
    trace: SegmentResult
    states: list[EquilibriumResult]
    points: list[CloudPoint]
    thresholds: list[TurningPoint]
    lean: LeanBound | None
    incident: int | None
    duplicate_of: int | None

class CriticalPassage:
    from_arm: int
    critical: EquilibriumResult
    xi: float
    far: EquilibriumResult | None
    to: int | None

class CloudCurve:
    arms: list[CloudArm]
    critical: list[CriticalPassage]
    junctions: list[EquilibriumResult]
    failures: list[str]
    exhausted: str | None
    work: PathWork
    domain_violations: list[OutsideDomain] | None

def cloud_shadow_curve(model: HelmholtzModel, solvent: Sequence[float], polymer: Sequence[float],
                       t: float | None, p: float | None, seeds: Sequence[CloudSeed], options: CloudOptions) -> CloudCurve: ...
