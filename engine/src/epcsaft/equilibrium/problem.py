"""Declare feed, phase and reaction inputs for the single native equilibrium driver.

Temperatures are K, pressure Pa, fluid amounts mol, and total energy
constraints J or J/K. Pinned phase amounts are fractions of the compiled
feed molar total, not absolute mol. Mapping keys are ordered into model
component order; unknown species are refused. Declarations do not solve
thermodynamic equations until compiled or evaluated by the native driver.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from copy import copy
from dataclasses import KW_ONLY, dataclass, field
from typing import TYPE_CHECKING, Any, Literal, Protocol, Self

from .. import _core
from .._declarations import set_fields as _set_fields, supplied as _supplied
from .._log import logged
from .._units import TARGET_UNITS, parameter_unit, si, values as _values
from ..parameters import _record_document

if TYPE_CHECKING:
    from ..eos import Mixture
    from ..parameters import Parameters


class _Species(Protocol):
    component_ids: tuple[str, ...]


class _Model(_Species, Protocol):
    _model: _core.HelmholtzModel


class IdealMoleFraction:
    """Ideal liquid activities with explicit species order and dimensionless charges.

    Attributes
    ----------
    component_ids : tuple of str
        Species identifiers in native order.
    charge_number : tuple of int
        Dimensionless species charges.
    activity_basis : {"mole_fraction", "molarity"}
        Dimensionless ideal activity basis, defaulting to mole fractions.
    solution_volume_m3 : float or None
        Fixed positive solution volume required for molarity and absolute mol feeds.
    unit_activity_solvent : str or None
        Optional neutral species with unit activity on the molarity basis.
    """

    def __init__(
        self,
        component_ids: Sequence[str],
        charge_number: Sequence[int],
        *,
        solver_options: Mapping[str, float] | None = None,
        activity_basis: Literal["mole_fraction", "molarity"] | None = None,
        solution_volume_m3: float | None = None,
        unit_activity_solvent: str | None = None,
    ) -> None:
        self._model = _core.IdealMoleFraction(
            component_ids,
            charge_number,
            solver_options,
            activity_basis,
            si(solution_volume_m3, "m**3", "solution_volume_m3"),
            unit_activity_solvent,
        )
        self.activity_basis = self._model.activity_basis
        self.solution_volume_m3 = self._model.solution_volume_m3
        self.unit_activity_solvent = self._model.unit_activity_solvent
        self.component_ids = tuple(self._model.component_ids)
        self.charge_number = tuple(self._model.charge_number)


type _EquilibriumModel = _Model | IdealMoleFraction


def reaction_activities(model: _EquilibriumModel, result: _core.EquilibriumResult) -> list[_core.ReactionActivities]:
    """Read native dimensionless species activities and ln Q at the returned state, on each declared basis."""
    return _call(model, _core.reaction_activities, result)


def solid_activities(result: _core.EquilibriumResult) -> list[float | None]:
    """Activity of each declared pure solid: 1.0 when present on its pure-solid standard state, otherwise None."""
    return _core.solid_activities(result)


@dataclass(slots=True, eq=False, repr=False, match_args=False)
class Free:
    """Declare a free temperature, pressure or phase amount.

    Attributes
    ----------
    guess : float or None
        Initial temperature in K or pressure in Pa when used for a free
        intensive. ``None`` leaves that guess absent. Phase-amount conversion
        refuses a non-``None`` guess; use ``Free()`` for phase amounts.

    Notes
    -----
    A free phase amount is solved in mol; a ``Free`` intensive uses the unit
    of its enclosing ``Problem`` field. Physical admissibility is checked by
    the native compiler, not this dataclass.

    Examples
    --------
    >>> from epcsaft.equilibrium import Free
    >>> Free(300.0).guess
    300.0
    >>> Free().guess is None
    True
    """

    guess: float | None = None


@dataclass(slots=True, eq=False, repr=False, match_args=False)
class Pinned:
    """Pin a phase amount to a fraction of the compiled feed molar total.

    Attributes
    ----------
    value : float
        Dimensionless fraction, admitted from zero to one for fluids.
        ``Pinned(0.0)`` declares an incipient fluid or an absent solid;
        solid declarations admit only the zero pin.

    Notes
    -----
    The native compiler forms the pinned molar amount as this fraction times
    the compiled feed total in mol. This dataclass performs no range check.

    Examples
    --------
    >>> from epcsaft.equilibrium import Pinned
    >>> Pinned(0.25).value
    0.25
    """

    value: float


@dataclass(slots=True, eq=False, repr=False, match_args=False)
class Phase:
    """Declare one liquid or vapor phase and its species support.

    Attributes
    ----------
    name : str
        Phase identifier used by observations and returned phase order.
    support : sequence of str or None
        Species with phase coordinates; omitted support is completed natively.
        Vapor completion excludes charged species. Explicit charged vapor requires
        DensityTemperature permittivity; an explicit empty support is refused.
    amount : Free or Pinned
        Free amount solved in mol, or pinned fraction of compiled feed mol.
        Default is ``Free()``; phase-amount guesses are not supported.
    kind : {'liquid', 'vapor'} or None
        Required physical branch when compiled; ``None`` is refused then.
    composition_guess : sequence or mapping
        Dimensionless mole-fraction guess in declared support's native component
        order; mappings are reordered and omitted supported species get zero.
    packing_guess : float or None
        Dimensionless initial packing fraction; ``None`` leaves it absent.

    Notes
    -----
    Sequences/mappings are copied at declaration. Native support, charge,
    branch and start admission follow ALG-EQUILIBRIUM. Declaring a branch does
    not establish its existence or global stability.

    Examples
    --------
    >>> from epcsaft.equilibrium import Phase
    >>> phase = Phase('L', kind='liquid', support=['water'])
    >>> phase.support
    ('water',)
    """

    name: str
    _: KW_ONLY
    support: Sequence[str] | None = None
    amount: Free | Pinned = field(default_factory=Free)
    kind: str | None = None
    composition_guess: Sequence[float] | Mapping[str, float] = ()  # a mapping is ordered at compile time
    packing_guess: float | None = None
    pressure_offset_pa: float | Free = 0.
    volume_m3: float | None = None
    confined_carriers: Sequence[str] = ()

    def __post_init__(self) -> None:  # None selects each default
        if isinstance(self.confined_carriers, (str, bytes)):
            raise _core.ParameterError("confined_carriers requires a sequence of component names")
        self.confined_carriers = tuple(self.confined_carriers)
        self.support = None if self.support is None else tuple(self.support)
        self.amount = Free() if self.amount is None else self.amount
        guess = () if self.composition_guess is None else self.composition_guess
        self.composition_guess = dict(guess) if isinstance(guess, Mapping) else tuple(guess)


@dataclass(slots=True, eq=False, repr=False, match_args=False, kw_only=True)
class Discover:
    """Request finite native phase discovery instead of a fixed phase list.

    Attributes
    ----------
    mode : {"full", "fast", "fast-tested"}
        Full searches all default starts. Fast stops at the first resolved
        split and attempts one two-phase declaration, without a final search.
        "fast-tested" checks the Fast candidate once with Full trials, even
        without a split. An incomplete check or descent prevents success
        and leaves the candidate in the discovery record.
    trials : sequence of Phase or None
        Trial phase declarations. ``None`` selects native defaults;
        a supplied sequence is copied and retains its support/branch choices.
    declaration_budget : int or None
        Maximum number of declaration-solve attempts, including recovery
        attempts; this is not a phase-count limit. None uses native policy.
    trial_budget : int or None
        Native limit on trial solves; ``None`` uses native policy.

    Notes
    -----
    Problem sets topology_declared false for discovery. Use solve_equilibrium
    with a supported closed pair. compile_problem requires declared phases.
    Raw completion can retain undecided starts. Use flash for checked admission.
    A finite search without a resolved descending split is not a global stability
    certificate; inspect diagnostics and exhausted budgets (ALG-STABILITY).
    """

    mode: str = "full"
    trials: Sequence[Phase] | None = None
    declaration_budget: int | None = None
    trial_budget: int | None = None

    def __post_init__(self) -> None:
        self.trials = None if self.trials is None else tuple(self.trials)


@dataclass(slots=True, eq=False, repr=False, match_args=False)
class Feed:
    """Declare feed values and their physical basis before native conversion.

    Attributes
    ----------
    basis : FeedKind
        Native amounts, mole fractions, mass fractions or molalities choice.
    values : mapping of str to float
        Species values: mol for amounts; dimensionless for mole or mass
        fractions; mol/kg solvent for solutes on the molality basis, with
        relative solvent mol amounts. Missing model species
        map to zero. Values are not copied by this dataclass.
    solvent_mass_kg : float or None
        Positive total solvent mass in kg for the molality basis; otherwise
        unused by the convenience constructors.
    solvent : sequence of str
        Solvent identifiers for molality conversion, copied to a tuple.

    Notes
    -----
    Prefer the four basis-specific subclasses. Native conversion checks finite
    nonnegative inputs and composition sums. Fractions are admitted within the
    native sum tolerance, without silent renormalization.
    """

    basis: _core.FeedKind
    values: Mapping[str, float]
    _: KW_ONLY
    solvent_mass_kg: float | None
    solvent: Sequence[str] = ()

    def __post_init__(self) -> None:
        self.solvent = () if self.solvent is None else tuple(self.solvent)

    def _native(self, model: _Species) -> _core.FeedSpec:
        ids = model.component_ids
        amounts = self.basis == _core.FeedKind.Amounts
        molal = self.basis == _core.FeedKind.Molalities
        converted = {}
        for name, value in self.values.items():
            unit = "mol" if amounts or (molal and name in self.solvent) else "mol/kg" if molal else ""
            if unit == "mol" and hasattr(value, "check") and value.check("kg"):
                parameters = getattr(model, "parameters", model)
                masses = getattr(parameters, "molar_masses", ())
                index = _index(ids, name)
                if index >= len(masses) or not masses[index] > 0:
                    raise _core.ParameterError(f"{name}: mass input requires a declared positive molar mass in kg/mol")
                converted[name] = si(value, "kg", name) / masses[index]
            else:
                converted[name] = si(value, unit, name)
        native = _set_fields(_core.FeedSpec(), kind=self.basis, values=_vector(converted, ids),
                             solvent=[_index(ids, name) for name in self.solvent])
        if self.solvent_mass_kg is not None:
            native.solvent_mass_kg = si(self.solvent_mass_kg, "kg", "solvent_mass_kg")
        return native


def feed_composition(model: _Model, feed: Feed) -> list[float]:
    """Resolve the declared feed to charge-balanced mole fractions in model order."""
    return _call(model, _core.feed_composition, feed._native(model))


class MoleFractions(Feed):
    """Declare a feed by species mole fractions.

    Parameters
    ----------
    values : mapping of str to float
        Dimensionless species mole fractions; missing species are zero.

    Notes
    -----
    Native conversion uses a one-mol feed basis and requires the sum to be one
    within the composition tolerance; it does not renormalize.
    The inherited ``Feed`` attributes retain the supplied basis and values.
    Physical input validation occurs at native compilation.
    """

    def __init__(self, values: Mapping[str, float]) -> None:
        """Declare the feed; units and admission are documented by ``MoleFractions``."""
        super().__init__(_core.FeedKind.MoleFractions, values, solvent_mass_kg=None)


class Amounts(Feed):
    """Declare an extensive feed in species mol.

    Parameters
    ----------
    values : mapping of str to float
        Nonnegative total species amounts in mol. Pint masses require declared
        component molar masses in kg/mol. Missing species are zero.

    Notes
    -----
    The native feed total is the sum of the declared species mol. Reaction
    balances and phase amounts use this extensive basis.
    The inherited ``Feed`` attributes retain the supplied basis and values.
    Physical input validation occurs at native compilation.

    Examples
    --------
    >>> from epcsaft.equilibrium import Amounts
    >>> Amounts({'water': 2.0}).values['water']
    2.0
    """

    def __init__(self, values: Mapping[str, float]) -> None:
        """Declare the feed; units and admission are documented by ``Amounts``."""
        super().__init__(_core.FeedKind.Amounts, values, solvent_mass_kg=None)


class MassFractions(Feed):
    """Declare a feed by species mass fractions.

    Parameters
    ----------
    values : mapping of str to float
        Dimensionless species mass fractions; missing species are zero.

    Notes
    -----
    Native conversion divides by component molar masses (kg/mol) on a one-kg feed basis;
    the resulting mol amounts are not normalized to one mol. Input mass fractions must sum to one
    within the composition tolerance.
    The inherited ``Feed`` attributes retain the supplied basis and values.
    Physical input validation occurs at native compilation.
    """

    def __init__(self, values: Mapping[str, float]) -> None:
        """Declare the feed; units and admission are documented by ``MassFractions``."""
        super().__init__(_core.FeedKind.MassFractions, values, solvent_mass_kg=None)


type _SaltMolalities = Mapping[str, tuple[Mapping[str, int], float]]


class Molalities(Feed):
    """Declare solute molalities and a solvent mass basis.

    Parameters
    ----------
    values : mapping of str to float
        Solute molalities in mol/kg solvent; supplied solvent entries are
        relative solvent amounts in mol. Missing species are zero.
    solvent : sequence of str
        Solvent identifiers for native conversion.
    solvent_mass_kg : float
        Positive total solvent mass in kg.

    Notes
    -----
    Native conversion uses the solvent mass (kg) and component molar masses
    (kg/mol). Solute molality times total solvent kg gives solute mol; solvent
    amounts are rescaled to the declared solvent mass. A single omitted solvent
    amount is inferred from its molar mass; omitted mixed-solvent ratios are
    refused.
    The inherited ``Feed`` attributes retain the supplied basis and values.
    Physical input validation occurs at native compilation.
    """

    def __init__(
        self,
        values: Mapping[str, float],
        *,
        solvent: Sequence[str],
        solvent_mass_kg: float,
    ) -> None:
        """Declare the feed; units and admission are documented by ``Molalities``."""
        super().__init__(_core.FeedKind.Molalities, values, solvent=solvent, solvent_mass_kg=solvent_mass_kg)

    @classmethod
    def from_salts(cls, model: Mixture, salts: _SaltMolalities, *, solvent: str, solvent_mass_kg: float) -> Molalities:
        """Expand named (ion counts, formula mol/kg) pairs into species molalities for one solvent.

        Use the same species and charges as ``model`` when solving the resulting feed.
        The native molality feed conversion sets the extensive amounts from the solvent mass.
        """
        indexed = {
            name: ({_index(model.component_ids, ion): count for ion, count in formula.items()}, si(m, "mol/kg", name))
            for name, (formula, m) in salts.items()
        }
        values = _core.salt_solute_molalities(model._model, _index(model.component_ids, solvent), indexed)
        return cls(dict(zip(model.component_ids, values, strict=True)), solvent=(solvent,), solvent_mass_kg=solvent_mass_kg)


class NeutralReference:
    """Declare a pure neutral solvent and a charge-neutral molality dilution path.

    Attributes
    ----------
    solvent : str
        Pure neutral solvent component identifier.
    solute_molality_ratios : mapping of str to float
        Dimensionless solute molality ratios defining the neutral dilution path,
        copied at construction. Native admission requires a finite positive ratio
        for every non-solvent model component and zero for the solvent. Omitted
        species map to zero, so omitting a non-solvent component is refused.
    standard_molality_mol_per_kg : float
        Positive standard molality in mol/kg solvent.
    species_reference : mapping of str to SpeciesReference
        Copied per-species standard choices. If nonempty, unspecified species
        default to infinite dilution and the solvent defaults to pure liquid.

    Notes
    -----
    Native reference admission checks charge neutrality, support, positive
    standard molality and branch realizability. This is a standard-state
    conversion declaration, not new fitted thermochemistry (ALG-REFERENCE).
    """
    __slots__ = ("solvent", "solute_molality_ratios", "standard_molality_mol_per_kg", "species_reference")

    def __init__(self, *, solvent: str, solute_molality_ratios: Mapping[str, float],
                 standard_molality_mol_per_kg: float,
                 species_reference: Mapping[str, _core.SpeciesReference] | None = None) -> None:
        """Copy a neutral-solvent reference declaration.

        Parameters
        ----------
        solvent : str
            Identifier of the pure neutral solvent.
        solute_molality_ratios : mapping of str to float
            Dimensionless neutral dilution-path ratios.
        standard_molality_mol_per_kg : float
            Standard molality in mol/kg solvent.
        species_reference : mapping of str to SpeciesReference, optional
            Explicit species standards; omitted mapping is empty.

        Notes
        -----
        Field meanings and native admission requirements are given by the class.
        Construction copies mappings without evaluating a dilution limit.
        """
        self.solvent = solvent
        self.solute_molality_ratios = dict(solute_molality_ratios)
        self.standard_molality_mol_per_kg = standard_molality_mol_per_kg
        self.species_reference = dict(species_reference or {})

    def _native(self, model: _Species) -> _core.NeutralReferenceDeclaration:
        ids = model.component_ids
        solvent = _index(ids, self.solvent)
        item = _set_fields(_core.NeutralReferenceDeclaration(), solvent_index=solvent,
                           solute_molality_ratios=_vector(self.solute_molality_ratios, ids),
                           standard_molality_mol_per_kg=si(self.standard_molality_mol_per_kg, "mol/kg", "standard_molality"))
        if self.species_reference:
            choices = [_core.SpeciesReference.InfiniteDilution] * len(ids)
            choices[solvent] = _core.SpeciesReference.PureLiquid
            for species, choice in self.species_reference.items():
                choices[_index(ids, species)] = choice
            item.species_reference = choices
        return item


@dataclass(slots=True, eq=False, repr=False, match_args=False)
class Reaction:
    """Declare one stoichiometric reaction with exactly one target.

    Attributes
    ----------
    stoichiometry : mapping of str to float
        Dimensionless signed coefficients: products positive, reactants
        negative. Missing species are zero, in model component order.
    equilibrium_constant : float or None
        Positive dimensionless K, not ln K or log10 K; absent when using another
        target. Without a source reference it uses the EOS density standard.
    name : str
        Reaction identifier for named reaction fitting; default is empty.
    affinity_j_per_mol : float or None
        Standard reaction affinity target in J/mol of reaction as written;
        native standard-energy constraint equals this value (``-RT ln K``).
    correlation : ReactionLogPolynomial or None
        Natural-log K(T) law; temperature in K, with its declared valid range
        and standard-state identifier.
    reference : ReactionReference or None
        Explicit source basis and reference pressure in Pa for source-basis K
        or correlations; no implicit molality/pressure conversion is inferred.

    Notes
    -----
    With no K, affinity or correlation, native compilation derives targets from
    participating species thermochemistry. Native compilation refuses more than
    one supplied target (``ParameterError``) and checks stoichiometry,
    reference consistency and source applicability. The EOS activity is
    ``(rho*x_i / (1 mol/m³))*exp(mu_res_i/(RT))``; K is the product of these
    activities raised to signed stoichiometric coefficients (ALG-EQUILIBRIUM).
    A fixed K alone does not supply arbitrary thermal derivatives.

    Examples
    --------
    >>> from epcsaft.equilibrium import Reaction
    >>> reaction = Reaction({'A': -1.0, 'B': 1.0}, equilibrium_constant=2.0)
    >>> reaction.equilibrium_constant
    2.0
    """
    stoichiometry: Mapping[str, float]
    _: KW_ONLY
    equilibrium_constant: float | None = None
    name: str = ""
    affinity_j_per_mol: float | None = None
    correlation: _core.ReactionLogPolynomial | None = None
    reference: _core.ReactionReference | None = None

    def __post_init__(self) -> None:
        self.name = "" if self.name is None else self.name


@dataclass(frozen=True, slots=True)
class GuestOccupancy:
    """Explicit exclusion or two-parameter C(T) in reciprocal Pa, with temperatures in K."""

    coefficients: tuple[float, float, float, float] | None

    @classmethod
    def Excluded(cls) -> Self:
        """Exclude this guest from the cage."""
        return cls(None)

    @classmethod
    def TwoParameter(cls, a_k_per_pa: float, b_k: float, temperature_min_k: float, temperature_max_k: float) -> Self:
        """Declare A in K/Pa, B in K and the closed temperature interval."""
        return cls((a_k_per_pa, b_k, temperature_min_k, temperature_max_k))


@dataclass(frozen=True, slots=True)
class Cage:
    """Sites per lattice water and a law for every neutral non-water species."""

    multiplicity_per_water: float
    guests: Mapping[str, GuestOccupancy]


@dataclass(frozen=True, slots=True)
class CageHydrate:
    """Independent cage families in output order."""

    cages: Sequence[Cage]

    def _native(self, model: _Species) -> list[tuple[float, list[tuple[int, list[float] | None]]]]:
        return [(site.multiplicity_per_water,
                 [(_index(model.component_ids, name), None if law.coefficients is None else list(law.coefficients))
                  for name, law in site.guests.items()]) for site in self.cages]


@dataclass(frozen=True, slots=True)
class Saturated:
    """Zero solid amount with an affinity equality that determines free T or P."""


@dataclass(slots=True, eq=False, repr=False, match_args=False)
class Solid:
    """Declare a pure stoichiometric solid dissolving into fluid species.

    Attributes
    ----------
    name : str
        Solid identifier.
    cage : CageHydrate or None
        Optional lattice-water cages. At fixed T and P, use Free() for the
        equilibrium amount in mol of lattice water or Pinned(0) for a monitor.
        Use Saturated() for an onset with one free intensive.
    formula : mapping of str to float
        Dimensionless dissolution coefficients for ``S -> sum_i nu_i A_i``;
        dissolved formula must be charge-neutral.
    reference : ReactionReference
        Source constant basis with reference pressure in Pa.
    molar_volume_m3_per_mol : float
        Positive pure-solid molar volume in m³/mol of formula units.
    pressure_min_pa, pressure_max_pa : float or None
        Optional inclusive bounds on the equilibrium pressure in Pa.
    equilibrium_constant : float or None
        Positive dimensionless source dissolution K, not its logarithm;
        supply exactly one of this and ``correlation``.
    correlation : ReactionLogPolynomial or None
        Source natural-log K(T) law with temperature in K and valid interval.
    calorics : sequence of IdealInterval
        Pure solid caloric intervals at their source pressures. SolidEnthalpy
        includes the pressure correction and the solved solid amount.
    amount : Free or Pinned or Saturated
        Use ``Free()`` to solve the amount in mol of formula units or
        ``Pinned(0.0)`` for an absent solid. A cage hydrate with one free
        intensive uses ``Saturated()`` for onset at zero amount.

    Notes
    -----
    Native compilation owns source-reference conversion, molar-volume pressure
    correction and solid complementarity. No solid-solution or kinetic model is
    declared here (ALG-EQUILIBRIUM, pure stoichiometric solids).

    For a neutral solid melting into one species, give that species a formula
    coefficient of one and select ``SpeciesReference.PureLiquid`` for it in
    the problem's ``NeutralReference``. Use
    ``ReferenceSourceBasis.RawMoleFractionInfiniteDilution`` at the pressure
    of the melting reference. Use ``Solid.from_fusion`` for a constant
    liquid-minus-solid heat capacity difference.
    """
    name: str
    _: KW_ONLY
    formula: Mapping[str, float]
    reference: _core.ReactionReference
    molar_volume_m3_per_mol: float
    equilibrium_constant: float | None = None
    correlation: _core.ReactionLogPolynomial | None = None
    amount: Free | Pinned | Saturated = field(default_factory=Free)

    calorics: Sequence[_core.IdealInterval] = ()
    pressure_min_pa: float | None = None
    pressure_max_pa: float | None = None

    cage: CageHydrate | None = None

    @classmethod
    def from_fusion(
        cls, component: str, *, T_m: float, P_m: float, delta_h_m: float, molar_volume: float,
        temperature_range: tuple[float, float], delta_cp: float = 0.0, name: str | None = None,
        amount: Free | Pinned = Free(), pressure_min_pa: float | None = None, pressure_max_pa: float | None = None,
    ) -> Self:
        """Declare fusion into pure liquid at T_m (K) and P_m (Pa).

        Supply the heat of fusion (J/mol), solid volume (m³/mol), valid
        temperature interval (K) and liquid minus solid heat capacity
        (J/(mol K)) at P_m. The native law requires positive fusion heat
        throughout the interval. It supplies no PH or PS caloric record.
        """
        pressure = si(P_m, "Pa", "P_m")
        volume = si(molar_volume, "m^3/mol", "molar_volume")
        law = _core.fusion_log_k_law(
            si(T_m, "K", "T_m"), pressure, si(delta_h_m, "J/mol", "delta_h_m"),
            si(delta_cp, "J/(mol*K)", "delta_cp"), volume, _values(temperature_range, "K", "temperature_range"),
        )
        reference = _core.ReactionReference(_core.ReferenceSourceBasis.RawMoleFractionInfiniteDilution, pressure)
        return cls(name if name is not None else f"{component}(s)", formula={component: 1.0}, reference=reference,
                   correlation=law, molar_volume_m3_per_mol=volume, amount=copy(amount),
                   pressure_min_pa=None if pressure_min_pa is None else si(pressure_min_pa, "Pa", "pressure_min_pa"),
                   pressure_max_pa=None if pressure_max_pa is None else si(pressure_max_pa, "Pa", "pressure_max_pa"))

    def _native(self, model: _Species) -> _core.SolidSpec:
        return _set_fields(
            _core.SolidSpec(), cage=None if self.cage is None else self.cage._native(model), name=self.name, stoichiometry=_vector(self.formula, model.component_ids),
            **_fields(self, ("equilibrium_constant", "correlation", "reference", "molar_volume_m3_per_mol",
                             "pressure_min_pa", "pressure_max_pa")),
            amount=_amount_spec(self.amount, self.name), calorics=list(self.calorics),
        )


def _index(component_ids: tuple[str, ...], name: str) -> int:
    try:
        return component_ids.index(name)
    except ValueError as error:
        raise _core.ParameterError(f"unknown component_id {name}") from error


def _vector(values: Mapping[str, float], component_ids: tuple[str, ...]) -> list[float]:
    if unknown := [name for name in values if name not in component_ids]:
        raise _core.ParameterError(f"unknown species {unknown[0]}; expected one of {', '.join(component_ids)}")
    return [si(values.get(component_id, 0.0), "", component_id) for component_id in component_ids]


_TARGETS = tuple(TARGET_UNITS)
_FIELD_UNITS = TARGET_UNITS | {
    "affinity_j_per_mol": "J/mol", "equilibrium_constant": "", "molar_volume_m3_per_mol": "m**3/mol",
    "pressure_min_pa": "Pa", "pressure_max_pa": "Pa",
}
_NATIVE_FIELDS = (*_TARGETS, "critical", "spinodal", "envelope", "azeotrope")
_REACTION_FIELDS = ("equilibrium_constant", "affinity_j_per_mol", "correlation")


def _fields(source: object, names: Sequence[str]) -> dict[str, Any]:
    return {name: si(getattr(source, name), _FIELD_UNITS[name], name) if name in _FIELD_UNITS else getattr(source, name)
            for name in names}


def _native_reaction(r: Reaction, ids: tuple[str, ...]) -> _core.ReactionSpec:
    return _set_fields(_core.ReactionSpec(), name=r.name, stoichiometry=_vector(r.stoichiometry, ids),
                       reference=r.reference, **_fields(r, _REACTION_FIELDS))


@dataclass(slots=True, kw_only=True)
class PhaseSnapshot:
    """Independent fluid state at temperature T in K and pressure P in Pa, with normalized mole fractions x."""

    T: float
    P: float
    kind: str
    x: Mapping[str, float] | Sequence[float]
    support: Sequence[str] | None = None
    amount_mol: float | None = None
    standard_state_id: str | None = None

    def _native(self, model: _Species) -> _core.PhaseSnapshot:
        ids = model.component_ids
        return _set_fields(_core.PhaseSnapshot(), temperature=si(self.T, "K", "T"), pressure=si(self.P, "Pa", "P"),
            kind=_phase_kind(Phase("snapshot", kind=self.kind)),
            mole_fractions=_vector(self.x, ids) if isinstance(self.x, Mapping) else _values(self.x, "", "x"),
            support=None if self.support is None else [_index(ids, name) for name in self.support],
            amount_mol=si(self.amount_mol, "mol", "amount_mol"), standard_state_id=self.standard_state_id)


def reaction_affinity(model: _EquilibriumModel, phase: PhaseSnapshot, reaction: Reaction, *,
                      conserved_rows: Sequence[Mapping[str, float]],
                      neutral_reference: NeutralReference | None = None) -> _core.DrivingForce:
    """Products-positive driving force in J/mol-reaction and RT units for independently declared balances."""
    ids = model.component_ids
    rows = [_vector(row, ids) for row in conserved_rows]
    law = _native_reaction(reaction, ids)
    if isinstance(model, IdealMoleFraction):
        if neutral_reference is not None:
            raise _core.ParameterError("ideal activities refuse source references")
        return _core.reaction_affinity(model._model, phase._native(model), law, rows)
    reference = None if neutral_reference is None else neutral_reference._native(model)
    return _core.reaction_affinity(model._model, phase._native(model), law, rows, reference)


def phase_transfer_driving_force(model: _Model, donor: PhaseSnapshot, receiver: PhaseSnapshot,
                                 transfer: Mapping[str, float]) -> _core.DrivingForce:
    """Neutral donor-to-receiver chemical potential difference in J/mol-transfer and RT units."""
    return _core.phase_transfer_driving_force(model._model, donor._native(model), receiver._native(model),
                                             _vector(transfer, model.component_ids))


@dataclass(frozen=True, slots=True)
class Fugacity:
    phase: str
    species: str
    pa: float


@dataclass(frozen=True, slots=True)
class PartialPressure:
    phase: str
    species: str
    pa: float


@dataclass(frozen=True, slots=True)
class WaterActivity:
    phase: str
    solvent: str
    value: float


@dataclass(frozen=True, slots=True)
class PH:
    """Single-ion molal pH on the declared solvent reference."""
    phase: str
    hydrogen: str
    solvent: str
    value: float


@dataclass(frozen=True, slots=True)
class HalfReaction:
    """Products positive, with the electron coefficient separate from species."""
    stoichiometry: Mapping[str, float]
    nu_e: float
    _: KW_ONLY
    standard_state_id: str
    solvent: str
    reference: _core.ReactionReference
    electrode_reference: str
    equilibrium_constant: float | None = None
    correlation: _core.ReactionLogPolynomial | None = None


@dataclass(frozen=True, slots=True)
class Redox:
    phase: str
    half_reaction: HalfReaction
    _: KW_ONLY
    pe: float | None = None
    eh_v: float | None = None

    def __post_init__(self) -> None:
        if (self.pe is None) == (self.eh_v is None):
            raise _core.ParameterError("supply exactly one of pe or eh_v")


@dataclass(frozen=True, slots=True)
class LoadingRatio:
    phase: str
    numerator: Mapping[str, float]
    denominator: Mapping[str, float]
    value: float


type OpenCondition = Fugacity | PartialPressure | WaterActivity | PH | Redox | LoadingRatio


@dataclass(frozen=True, slots=True)
class Titrant:
    """One neutral direction in component mol per mol of bounded extent."""
    name: str
    direction: Mapping[str, float]
    lower_mol: float
    upper_mol: float
    seed_mol: float
    condition: OpenCondition


def _condition(c: OpenCondition, ids: tuple[str, ...], phases: Sequence[str]) -> _core.OpenConditionSpec:
    if phases.count(c.phase) != 1:
        raise _core.ParameterError(f"unknown or ambiguous condition phase {c.phase!r}")
    p = phases.index(c.phase)
    if isinstance(c, (Fugacity, PartialPressure)):
        cls = _core.FugacitySpec if isinstance(c, Fugacity) else _core.PartialPressureSpec
        return cls(p, _index(ids, c.species), si(c.pa, "Pa", "pa"))
    if isinstance(c, WaterActivity):
        return _core.WaterActivitySpec(p, _index(ids, c.solvent), si(c.value, "", "water activity"))
    if isinstance(c, PH):
        return _core.PHSpec(p, _index(ids, c.hydrogen), _index(ids, c.solvent), si(c.value, "", "pH"))
    if isinstance(c, LoadingRatio):
        return _core.LoadingRatioSpec(p, _vector(c.numerator, ids), _vector(c.denominator, ids), si(c.value, "", "loading"))
    if isinstance(c, Redox):
        h = c.half_reaction
        reaction = Reaction(h.stoichiometry, equilibrium_constant=h.equilibrium_constant,
                            correlation=h.correlation, reference=h.reference)
        return _core.RedoxSpec(p, _native_reaction(reaction, ids), si(h.nu_e, "", "nu_e"),
                               h.standard_state_id, _index(ids, h.solvent), h.electrode_reference,
                               si(c.pe, "", "pe"), si(c.eh_v, "V", "eh_v"))
    raise _core.ParameterError("expected an open condition")


def condition(model: _Model, result: _core.EquilibriumResult, descriptor: OpenCondition) -> _core.ConditionEvaluation:
    """Evaluate a named condition on a solved state without releasing an extent."""
    declaration = result.declaration
    if not result._belongs_to(model._model) or declaration is None:
        raise ValueError("condition requires a declared result from this model")
    return result.condition(_condition(descriptor, model.component_ids, [p.name for p in declaration.phases]))


def _native_phase(phase: Phase, ids: tuple[str, ...]) -> _core.PhaseSpec:
    kind = _phase_kind(phase)
    support = sorted(_index(ids, name) for name in phase.support or ())
    amount = _amount_spec(phase.amount, phase.name)
    order = tuple(ids[i] for i in support) or ids
    guess = phase.composition_guess
    return _set_fields(
        _core.PhaseSpec(), name=phase.name, kind=kind, support_declared=phase.support is not None,
        pressure_offset_pa=_free_value(phase.pressure_offset_pa, "Pa", "pressure_offset_pa"),
        volume_m3=si(phase.volume_m3, "m**3", "volume_m3"),
        confined_carriers=[_index(ids, name) for name in phase.confined_carriers],
        support=support, amount=amount, packing_guess=si(phase.packing_guess, "", "packing_guess"),
        composition_guess=_vector(guess, order) if isinstance(guess, Mapping) else _values(guess, "", "composition_guess"),
    )


@dataclass(slots=True, eq=False, repr=False, match_args=False, kw_only=True)
class Problem:
    """Declare the physical specification for the one native equilibrium driver.

    Declared neutral nonreacting phases with free amounts support PV, PU, TH,
    TS, TU and HS with an explicit ``Free(guess)`` for each solved intensive.
    The caloric pairs require complete ideal records for the participating species.

    Attributes
    ----------
    phases : sequence of Phase or Discover
        Ordered fluid phases, or a finite phase-discovery request.
    T : float or Free
        Fixed temperature in K or a free temperature declaration with K guess.
    P : float or Free
        Fixed pressure in Pa or a free pressure declaration with Pa guess.
    feed : Feed or None
        Species inventory with explicit basis. Omit for prescribed liquid composition.
    prescribed_liquid_composition : mapping or None
        Model species and mole fractions of the first of two declared liquids at fixed T and free P.
    reactions : sequence of Reaction
        Stoichiometric reaction declarations, empty for nonreacting fluids.
    standard_gibbs_j_per_mol : sequence of float
        Species standard Gibbs energies in J/mol, in component order; empty
        leaves native standard-reference completion to supplied inputs.
    topology_declared : bool or None
        Whether the phase topology is declared; ``None`` defaults true.
        ``Discover`` always sets this false.
    row_tolerance : float or None
        Dimensionless tolerance for native scaled equation rows; ``None`` keeps
        the native policy. It is not a physical uncertainty estimate.
    enthalpy_j : float or None
        Total enthalpy in J on the compiled feed basis. PH and TH use this target
        alone, and HS combines it with entropy while solving for T and P.
    entropy_j_per_k : float or None
        Total entropy in J/K on the compiled feed basis. PS and TS use this target
        alone, and HS combines it with enthalpy.
    internal_energy_j : float or None
        Total internal energy in J. Neutral nonreacting PU and TU free one intensive.
        UV frees both intensives and requires a volume target. These cells need complete ideal records.
    volume_m3 : float or None
        Total volume in m³ on the resolved feed basis. Neutral nonreacting TV frees P and PV frees T.
    enthalpy_j_per_mol, entropy_j_per_mol_k, internal_energy_j_per_mol, volume_m3_per_mol : float or None
        Molar alternatives to the respective total targets. Compilation scales each by
        the resolved feed amount and requires a declaration that conserves total moles.
    neutral_reference : NeutralReference or None
        Source standard-state conversion declaration.
    spinodal : SpinodalDeclaration or None
        Neutral fixed-temperature null-mode solve; density nodes bound the finite search.
    critical : CriticalDeclaration or None
        Critical-equation seed, including density in mol/m³; a solved necessary
        condition is not a stability certificate or unique critical point.
    envelope : EnvelopeCondition or None
        Local envelope equation using natural-log temperature, pressure or
        incipient/feed mole-fraction ratio with native dimensionless references.
    azeotrope : bool
        Request native azeotrope conditions; default false.
    solids : sequence of Solid
        Ordered pure stoichiometric solid declarations; default empty.

    Notes
    -----
    The constructor copies phase/reaction/solid sequences and standard energies.
    Native compilation checks support, charge, conserved inventory, number and
    rank of equations, reference consistency and admitted caloric constraints.
    All root finds, equilibrium iterations and continuation are native.
    Returned diagnostics, not an optimizer stop alone, establish numerical
    closure (ALG-EQUILIBRIUM and ALG-TERMINATION).

    Examples
    --------
    >>> from epcsaft.equilibrium import Amounts, Phase, Problem
    >>> problem = Problem(phases=[Phase('L', kind='liquid')], T=300.0,
    ...                   P=100000.0, feed=Amounts({'water': 1.0}))
    >>> problem.T, problem.P
    (300.0, 100000.0)
    """

    phases: Sequence[Phase] | Discover = ()
    T: float | Free
    P: float | Free
    feed: Feed | None = None
    prescribed_liquid_composition: Mapping[str, float] | None = None
    reactions: Sequence[Reaction] = ()
    standard_gibbs_j_per_mol: Sequence[float] = ()
    topology_declared: bool | None = True
    row_tolerance: float | None = None
    enthalpy_j: float | None = None
    entropy_j_per_k: float | None = None
    internal_energy_j: float | None = None
    volume_m3: float | None = None
    enthalpy_j_per_mol: float | None = None
    entropy_j_per_mol_k: float | None = None
    internal_energy_j_per_mol: float | None = None
    volume_m3_per_mol: float | None = None
    neutral_reference: NeutralReference | None = None
    critical: _core.CriticalDeclaration | None = None
    spinodal: _core.SpinodalDeclaration | None = None
    envelope: _core.EnvelopeCondition | None = None
    azeotrope: bool = False
    solids: Sequence[Solid] = ()
    titrants: Sequence[Titrant] = ()

    def __post_init__(self) -> None:  # None selects each default
        phases = self.phases
        if not isinstance(phases, Discover):
            self.phases = tuple(() if phases is None else phases)
        for name in ("reactions", "solids", "titrants", "standard_gibbs_j_per_mol"):
            value = getattr(self, name)
            setattr(self, name, tuple(() if value is None else value))
        topology = self.topology_declared
        self.topology_declared = (True if topology is None else topology) and not isinstance(phases, Discover)

    def _native(self, model: _Species) -> _core.EquilibriumProblem:
        ids, phases = model.component_ids, self.phases
        native = _core.EquilibriumProblem()
        native.topology_declared = bool(self.topology_declared)
        if self.feed is not None:
            native.feed = self.feed._native(model)
        if self.prescribed_liquid_composition is not None:
            native.prescribed_liquid_composition = _vector(self.prescribed_liquid_composition, ids)
        _set_fields(
            native, standard_gibbs_j_per_mol=_values(self.standard_gibbs_j_per_mol, "J/mol", "standard_gibbs"), **_fields(self, _NATIVE_FIELDS),
            temperature=_free_value(self.T, "K", "T"), pressure=_free_value(self.P, "Pa", "P"),
            neutral_reference=None if self.neutral_reference is None else self.neutral_reference._native(model),
        )
        if self.row_tolerance is not None:
            native.row_tolerance = si(self.row_tolerance, "", "row_tolerance")
        if isinstance(phases, Discover):
            trials = None if phases.trials is None else [_native_phase(phase, ids) for phase in phases.trials]
            if phases.mode not in ("full", "fast", "fast-tested"):
                raise ValueError("Discover mode must be full, fast or fast-tested")
            native.discovery = _set_fields(
                _core.StabilityOptions(), mode=getattr(_core.DiscoveryMode, phases.mode.title().replace("-", "")),
                trials=trials,
                **_fields(phases, ("declaration_budget", "trial_budget")),
            )
            native.phases = []
        else:
            native.phases = [_native_phase(phase, ids) for phase in phases]
        if self.titrants:
            names = [p.name for p in native.phases]
            native.titrants = [
                _core.TitrantSpec(t.name, _vector(t.direction, ids), si(t.lower_mol, "mol", "lower_mol"),
                                  si(t.upper_mol, "mol", "upper_mol"), si(t.seed_mol, "mol", "seed_mol"),
                                  _condition(t.condition, ids, names)) for t in self.titrants
            ]
        native.reactions = [_native_reaction(r, ids) for r in self.reactions]
        native.solids = [solid._native(model) for solid in self.solids]
        return native


def problem_from_mapping(mapping: Mapping[str, object]) -> Problem:
    """Convert named problem fields into a Python equilibrium declaration.

    Parameters
    ----------
    mapping : mapping of str to object
        The fields and units of ``Problem``. Nested records use the corresponding
        constructor names and can also be supplied as typed objects. Fixed T and P
        accept a number, a quantity or ``{"value": ...}``. A free intensive uses
        ``{"free": True}`` with an optional ``guess``. Phase and solid amounts use
        ``{"status": "free"}`` or ``{"status": "pinned", "value": ...}``, where the
        pin is a dimensionless fraction of feed mol. For cage hydrate onset
        use ``{"status": "saturated"}`` as the solid amount.

    Returns
    -------
    problem : Problem
        Declaration only; no equilibrium solve has occurred.

    Raises
    ------
    ParameterError
        Unknown key, invalid record structure, missing required field or
        unrecognized enum member.

    Notes
    -----
    Use ``phases="discover"``, a mapping of ``Discover`` fields or a ``Discover``
    object for discovery. The native compiler checks species, support, reference
    consistency and target conflicts when given a model.
    """
    from ._mapping import problem_from_mapping as read_problem

    return read_problem(mapping)


def _free_value(value: float | Free, unit: str, name: str) -> _core.FreeValue:
    if not isinstance(value, Free):
        return _core.FreeValue.fixed(si(value, unit, name))
    return _core.FreeValue.variable() if value.guess is None else _core.FreeValue.variable(si(value.guess, unit, name))


def _amount_spec(value: Free | Pinned | Saturated, name: str) -> _core.AmountSpec:
    if isinstance(value, Saturated):
        return _core.AmountSpec.saturated()
    if isinstance(value, Free) and value.guess is not None:
        raise _core.ParameterError(f"phase {name}: phase-amount guesses are not supported; use Free()")
    return _core.AmountSpec.free() if isinstance(value, Free) else _core.AmountSpec.pinned(si(value.value, "", name))


def _phase_kind(phase: Phase) -> _core.PhaseKind:
    kind = phase.kind
    if kind is None:
        raise _core.ParameterError(f"phase {phase.name} requires an explicit kind (liquid or vapor)")
    if kind in ("liquid", "vapor"):
        return _core.PhaseKind.Liquid if kind == "liquid" else _core.PhaseKind.Vapor
    raise _core.ParameterError(f"unknown phase kind {kind}; expected liquid or vapor")


def _native_problem(model: _Species, problem: Problem | _core.EquilibriumProblem) -> _core.EquilibriumProblem:
    return problem._native(model) if isinstance(problem, Problem) else problem


def _call[R](model: _EquilibriumModel, function: Callable[..., R], *args: object,
             report: bool | None = None, **kwargs: object) -> R:
    return (logged(function, model._model, *args, **kwargs) if report else function(model._model, *args, **kwargs))


CageSelection = _core.CageSelection
HydrateRefusal = _core.HydrateRefusal


@dataclass(frozen=True, slots=True)
class CageOnset:
    """One structure's solve and competitor affinities divided by RT, absent when unavailable."""

    name: str
    selection: CageSelection
    competitors: dict[str, float | None]
    result: _core.EquilibriumResult


def cage_onsets(model: _EquilibriumModel, problem: Problem) -> list[CageOnset]:
    """Solve each Saturated cage independently and compare structures at each onset.

    Supply one free intensive and declared fluid phases. Results follow solid name
    order. Coincident onsets can both be selected. A missing competitor affinity
    leaves selection undecided unless another competitor rules the onset out.
    """
    rows = _call(model, _core.cage_onsets, problem._native(model), model.component_ids)
    return [CageOnset(*row) for row in rows]


def solve_equilibrium(
    model: _EquilibriumModel,
    problem: Problem | _core.EquilibriumProblem,
    start: _core.EquilibriumResult | None = None,
    *,
    work_limit: int | None = None,
    branch_end_work_limit: int | None = None,
    prepared: _core.CompiledSystem | None = None,
) -> _core.EquilibriumResult:
    """Solve a declared phase/reaction problem in the native driver.

    Parameters
    ----------
    model : Mixture or Pure
        Fluid model whose component order names every declared species.
    problem : Problem or _core.EquilibriumProblem
        Physical specification, with T in K, P in Pa and declared feed basis.
    start : EquilibriumResult, optional
        Prior native result supplying a start; branch/layout admission remains
        native and is not bypassed by a supplied result.
    work_limit : int, optional
        Positive native work allowance for a declared mixture bubble point at
        fixed temperature. A supplied start must have the same declaration
        with one lower neutral feed amount. The allowance counts Helmholtz
        evaluations and equilibrium row and derivative entries. Numerical
        stages check the allowance at their boundaries and can overrun within
        a stage. A budget-exhausted result carries no pressure or state.
    branch_end_work_limit : int, optional
        Separate positive allowance to classify the branch end after a refused
        target attempt, including work exhaustion. Requires work_limit and an
        admitted bubble start. The branch-end estimate is separate from the
        unavailable target state.
    prepared : CompiledSystem, optional
        Compilation from `compile_problem` for an unbudgeted, declared
        Helmholtz solve. An exact repeat with the same model reuses the
        compilation. If only state values change, the solver re-admits them
        using the compiled layout. Any other change triggers a full compilation.

    Returns
    -------
    result : EquilibriumResult
        Temperature in K, pressure in Pa, phase amounts in mol and
        dimensionless mole fractions in declared phase/component order, with
        achieved residuals, stop causes and availability diagnostics.

    Raises
    ------
    ParameterError
        Python species/phase mapping or native physical input admission fails.
    DeclarationError
        Native supports, structure, constraints or reference standards conflict.

    Notes
    -----
    Numerical nonconvergence retains native diagnostics. A fixed phase list is
    not a global stability certificate; discovery is a bounded native search
    (ALG-EQUILIBRIUM and ALG-STABILITY).
    """
    native = _native_problem(model, problem)
    if isinstance(model, IdealMoleFraction):
        if branch_end_work_limit is not None or work_limit is not None:
            name = "branch_end_work_limit" if branch_end_work_limit is not None else "work_limit"
            raise ValueError(f"{name} requires a declared mixture bubble")
        return _call(model, _core.solve_equilibrium, native, start, report=True)
    return _call(
        model, _core.solve_equilibrium, native, start, model.component_ids, work_limit,
        branch_end_work_limit=branch_end_work_limit, prepared=prepared, report=True,
    )


def compile_problem(model: _EquilibriumModel, problem: Problem | _core.EquilibriumProblem) -> _core.CompiledSystem:
    """Compile a physical equilibrium declaration for reuse and exact actions.

    Parameters
    ----------
    model : Mixture or Pure
        Fluid model whose component order names every declared species.
    problem : Problem or _core.EquilibriumProblem
        Physical specification, with T in K, P in Pa and declared feed basis.

    Returns
    -------
    system : CompiledSystem
        Native balances, supports, coordinates and equation rows; keeps the
        native model alive for solved-state derivative actions.

    Raises
    ------
    ParameterError
        Python species/phase mapping or native physical input admission fails.
    DeclarationError
        Native supports, structure, constraints or reference standards conflict.

    Notes
    -----
    Numerical nonconvergence retains native diagnostics. A fixed phase list is
    not a global stability certificate; discovery is a bounded native search
    (ALG-EQUILIBRIUM and ALG-STABILITY).
    """
    names = () if isinstance(model, IdealMoleFraction) else (model.component_ids,)
    return _call(model, _core.compile_problem, _native_problem(model, problem), *names)


def asl_record(model: Mixture, problem: Problem, continuation: _core.ContinuationOptions, feed_offset: Sequence[float],
               feed_matrix: Sequence[Sequence[float]], anchor_controls: Sequence[float],
               identity_component: int, minimum_gap: float, *, warm_start: bool | None = None, candidate_solids: bool = False) -> str:
    """Serialize the admitted equilibrium and affine feed map for ASL.

    Parameters
    ----------
    model : Mixture
        Model whose parameters retain their source document.
    problem : Problem
        Fixed-T/P two-free-liquid declaration with explicit supports and absolute molar feed.
    continuation : Continuation
        Declared continuation controls for the adapter.
    feed_offset : Sequence[float]
        Length n of absolute feed offsets in mol.
    feed_matrix : Sequence[Sequence[float]]
        Row-major (n, k) affine coefficients mapping controls into feed mol; units are mol per caller control unit.
    anchor_controls : Sequence[float]
        Length k of nonnegative anchor controls in the caller-declared units.
    identity_component : int
        Component index used to preserve two-phase identity.
    minimum_gap : float
        Positive dimensionless mole-fraction separation required for that identity.
    warm_start : bool, optional
        Reuse a nearby solved feed for reactive liquid–liquid equilibrium without solids. Defaults to false.
        A warm start can reach a different stationary split than cold, so qualify it per use.

    candidate_solids : bool, optional
        Emit v10 for free candidate solids beside one liquid or a liquid and vapor.
        Strict absence has zero amount actions. Smooth calls refuse onset and exhaustion.
        The default v9 record requires every declared solid to remain present.

    Returns
    -------
    str
        Native record string for the equilibrium ASL adapter.

    Raises
    ------
    ValueError
        The parameters retain no document, or carry the stored cause a fit could not be written into it.

    Notes
    -----
    A titrant or compartment declaration selects v11. Append targets in
    titrant order, then fixed pressure offsets in Pa and prescribed phase
    volumes in m³, each in phase order, after the active EOS parameters.
    The map n_feed = feed_offset + feed_matrix*controls must preserve charge and reproduce the declared anchor feed. Source-reference and unsupported reaction forms are refused. Serialization is not a solve.
    """
    document = _record_document(model.parameters)
    return _core.equilibrium_asl_record(document, model._model, problem._native(model), continuation, feed_offset, feed_matrix,
                                        anchor_controls, identity_component, minimum_gap, warm_start=bool(warm_start),
                                        candidate_solids=candidate_solids)


class ReactionReference(_core.ReactionReference):
    """Source standard-state convention and optional reference pressure in Pa."""

    def __new__(cls, source_basis: _core.ReferenceSourceBasis, reference_pressure_pa: float | None = None) -> Self:
        return super().__new__(cls, source_basis, si(reference_pressure_pa, "Pa", "reference_pressure_pa"))


class ReactionLogPolynomial(_core.ReactionLogPolynomial):
    """Source ln K law with absolute reference and validity temperatures in K."""

    def __new__(cls, a: float, b: float, c: float, d: float, reference_temperature: float,
                 temperature_min: float, temperature_max: float, standard_state_id: str,
                 e: float | None = None, f: float | None = None) -> Self:
        return super().__new__(
            cls, si(a, "", "a"), si(b, "K", "b", increment=True), si(c, "", "c"), si(d, "1/K", "d"),
            si(reference_temperature, "K", "reference_temperature"),
            si(temperature_min, "K", "temperature_min"), si(temperature_max, "K", "temperature_max"),
            standard_state_id, **_supplied(e=si(e, "K**2", "e"), f=si(f, "1/K**2", "f")),
        )


class SolvedStateActionDirection(_core.SolvedStateActionDirection):
    """External increments in the same units as the corresponding Problem fields.

    Supply the model's ActiveParameter sequence as parameter_descriptors and
    its Parameters as parameters for slot-dependent quantities. For units
    determined by family alone, parameter_families also works.
    """

    def __init__(self, temperature_k: float, pressure_pa: float, feed_amounts_mol: Sequence[float],
                 active_parameters: Sequence[float], reaction_coefficients: Sequence[Sequence[float]] | None = None,
                 enthalpy_j: float | None = None, entropy_j_per_k: float | None = None, volume_m3: float | None = None,
                 internal_energy_j: float | None = None, *, enthalpy_j_per_mol: float | None = None,
                 entropy_j_per_mol_k: float | None = None, volume_m3_per_mol: float | None = None,
                 internal_energy_j_per_mol: float | None = None,
                 condition_targets: Sequence[float] = (), pressure_offsets_pa: Sequence[float] = (),
                 phase_volumes_m3: Sequence[float] = (),
                 parameter_families: Sequence[_core.ParameterFamily] | None = None,
                 parameter_descriptors: Sequence[_core.ActiveParameter] | None = None,
                 parameters: Parameters | None = None) -> None:
        if parameter_descriptors is not None and parameter_families is not None:
            raise _core.ParameterError("supply either parameter_descriptors or parameter_families")
        descriptors = parameter_descriptors if parameter_descriptors is not None else parameter_families
        if descriptors is not None:
            if len(descriptors) != len(active_parameters):
                raise _core.ParameterError("supply one descriptor per active parameter in model order")
            active_parameters = list(active_parameters)
            for index, descriptor in enumerate(descriptors):
                value = active_parameters[index]
                if not hasattr(value, "m_as"):
                    continue
                if parameter_descriptors is not None and isinstance(descriptor, _core.ActiveParameter):
                    unit = parameter_unit(descriptor.family, parameters, descriptor.indices)
                elif parameter_families is not None and isinstance(descriptor, _core.ParameterFamily):
                    unit = parameter_unit(descriptor)
                else:
                    raise _core.ParameterError("expected ActiveParameter descriptors or ParameterFamily families")
                active_parameters[index] = si(value, unit, "active_parameters", increment=True)
        elif any(hasattr(value, "m_as") for value in active_parameters):
            raise _core.ParameterError("quantity-valued active_parameters require parameter_descriptors or parameter_families in model order")
        targets = locals()
        options = {key: si(targets[key], unit, key) for key, unit in TARGET_UNITS.items() if targets[key] is not None}
        if reaction_coefficients is not None:
            options["reaction_coefficients"] = [
                [si(value, unit, "reaction_coefficients", increment=True)
                 for value, unit in zip(row, ("", "K", "", "1/K"), strict=True)] for row in reaction_coefficients
            ]
        super().__init__(si(temperature_k, "K", "temperature_k", increment=True), si(pressure_pa, "Pa", "pressure_pa"),
                         _values(feed_amounts_mol, "mol", "feed_amounts_mol"), active_parameters,
                         condition_targets=list(condition_targets),
                         pressure_offsets_pa=_values(pressure_offsets_pa, "Pa", "pressure_offsets_pa"),
                         phase_volumes_m3=_values(phase_volumes_m3, "m**3", "phase_volumes_m3"), **options)


class BoundaryControls(_core.BoundaryControls):
    """Absolute locator radii or a signed locating column in K, Pa and feed mol."""

    def __init__(self, temperature_k: float, pressure_pa: float, feed_amounts_mol: Sequence[float]) -> None:
        super().__init__(si(temperature_k, "K", "temperature_k", increment=True), si(pressure_pa, "Pa", "pressure_pa"),
                         _values(feed_amounts_mol, "mol", "feed_amounts_mol"))


solved_state_actions = _core.solved_state_actions
solved_state_difference = _core.solved_state_difference


def jacobian_table(compiled: _core.CompiledSystem, point: Sequence[float]) -> dict[str, list[Any]]:
    """Label ``compiled.jacobian(point)`` by its defining rows and solved-chart coordinates.

    Parameters
    ----------
    compiled : CompiledSystem
        Compiled declaration.
    point : sequence of float
        Every solved-chart coordinate, for example ``result.coordinates``.

    Returns
    -------
    table : dict
        ``rows`` (row kind, phase ordinal, row index), ``columns``
        (``coordinate_labels()``: quantity, phase and model-order component)
        and ``values``, the row-major Jacobian as nested lists.
    """
    values, width = compiled.jacobian(list(point)), len(point)
    return {"rows": [f"{row.eqid}[{row.phase},{row.index}]" for row in compiled.rows],
            "columns": compiled.coordinate_labels(),
            "values": [values[i * width:(i + 1) * width] for i in range(len(compiled.rows))]}


Continuation = _core.ContinuationOptions
PhaseSeed = _core.PhaseSeed
DiagramSeed = _core.DiagramSeed
CloudSeed = _core.CloudSeed
CloudOptions = _core.CloudOptions
CriticalSeed = _core.CriticalSeed
LineOptions = _core.LineOptions
DiagramOptions = _core.DiagramOptions
Homogeneous = _core.Homogeneous
Saturation = _core.Saturation
Lever = _core.Lever
Quality = _core.Quality
PropertyDiagramOptions = _core.PropertyDiagramOptions
MonitorOptions = _core.MonitorOptions
AdjacentTemperature = _core.AdjacentTemperature


def trace_characteristic(
    model: Mixture,
    curve: _core.CharacteristicCurve,
    *,
    scales: Sequence[float],
    lower: Sequence[float],
    upper: Sequence[float],
    start: Sequence[float],
    direction: Sequence[float],
    options: Continuation,
    end: Sequence[float] | None = None,
    x: Sequence[float] | Mapping[str, float] | None = None,
    tolerance: float | None = None,
) -> _core.CharacteristicTrace:
    """Trace one connected homogeneous level at fixed neutral composition.

    Parameters
    ----------
    model : Mixture or Pure
        Fluid with a neutral declaration.
    curve : CharacteristicCurve
        Zeno, Boyle, Amagat or Charles. Charles denotes Joule–Thomson
        inversion only where the thermal response exists and is regular.
    scales, lower, upper : sequence of float
        Positive axis scales and physical box corners in K and mol/m³.
        Density may reach zero. Temperature must remain positive.
    start, end : sequence of float
        Physical endpoints of a transverse sign bracket in K and mol/m³.
        Omit end for a verified seed.
    direction : sequence of float
        Initial orientation vector in scaled temperature and density.
    options : Continuation
        Scaled initial and minimum steps, accepted step and retry limits.
    x : sequence or mapping, optional
        Fixed mole fractions in model order or by component name. Required
        for mixtures.
    tolerance : float, optional
        Reduced level and projected section tolerance. Defaults to the
        native equilibrium row tolerance.

    Returns
    -------
    CharacteristicTrace
        Accepted points, stopping cause, rejected points, corrected event
        bracket and work. Inspect cause before interpreting a partial path.
        Positive mechanical slope admits metastable and tensile segments.
        Coexistence may be crossed. No global phase selection is performed.
    """
    request = _set_fields(
        _core.CharacteristicRequest(), curve=curve, composition=model._composition(x), scales=scales,
        lower=lower, upper=upper, start=start, end=start if end is None else end, direction=direction, options=options,
    )
    if tolerance is not None:
        request.tolerance = tolerance
    return _core.trace_characteristic(model._model, request)


def continue_equilibrium(
    model: _Model,
    start: Problem,
    target: Problem,
    options: Continuation,
    start_result: _core.EquilibriumResult | None = None,
    *,
    parameter_targets: Sequence[float] | None = None,
) -> _core.ContinuationResult:
    """Continue between physical equilibrium declarations using native correctors.

    Parameters
    ----------
    model : Mixture or Pure
        Fluid model with fixed component/site order.
    start, target : Problem
        Endpoint declarations. Temperature uses K, pressure Pa, feed amounts
        mol, and total caloric constraints J or J/K where supplied.
    options : Continuation
        Declared path step controls, tolerances and work budgets.
    start_result : EquilibriumResult, optional
        Previously solved starting endpoint.
    parameter_targets : sequence of float, optional
        Target values in the model's active-parameter order and native family
        units; ``None`` supplies an empty parameter-target sequence.

    Returns
    -------
    result : ContinuationResult
        Accepted path steps and last solved state, with reached dimensionless
        path coordinate, stop cause and diagnostics. Incomplete paths remain
        incomplete even when the last accepted point is available.

    Raises
    ------
    ParameterError
        Species/phase mapping or physical path inputs are inadmissible.
    DeclarationError
        Endpoint supports, equations or reference declarations are incompatible.

    Notes
    -----
    Prediction, corrector solves, step rejection and work limits are native.
    Inspect ``success``, ``stop`` and ``reached_path`` before treating a returned
    state as the requested endpoint (ALG-EQUILIBRIUM).
    """
    request = _set_fields(
        _core.ContinuationRequest(), start_problem=start._native(model), target_problem=target._native(model),
        start_result=start_result, parameter_targets=() if parameter_targets is None else parameter_targets,
        options=_arc(model, options),
    )
    return _call(model, _core.continue_equilibrium, request, report=True)


def bubble_point(*, liquid: Phase, T: float, feed: Feed, reactions: Sequence[Reaction] | None = None,
                 vapor_support: Sequence[str] | None = None) -> Problem:
    """Declare an isothermal bubble point with free pressure.

    Parameters
    ----------
    liquid : Phase
        Existing liquid phase declaration, retaining its support and amount.
    T : float
        Fixed absolute temperature in K.
    feed : Feed
        Feed declaration with explicit amounts/fractions/molality basis.
    reactions : sequence of Reaction, optional
        Reaction declarations; ``None`` means no reactions.
    vapor_support : sequence of str, optional
        Explicit vapor species; ``None`` keeps neutral-only completion.

    Returns
    -------
    problem : Problem
        Original liquid phase plus incipient vapor pinned at zero mol,
        with pressure free in Pa. Incipient phase name is V.

    Notes
    -----
    No equilibrium calculation is performed. Native compilation/solve checks
    admitted phase kinds, supports, reactions and boundary existence.
    """
    vapor = Phase("V", kind="vapor", support=vapor_support, amount=Pinned(0.0))
    reactions = () if reactions is None else reactions
    return Problem(phases=[liquid, vapor], T=T, P=Free(), feed=feed, reactions=reactions)


def dew_point(*, vapor: Phase, T: float, feed: Feed, reactions: Sequence[Reaction] | None = None) -> Problem:
    """Declare an isothermal dew point with free pressure.

    Parameters
    ----------
    vapor : Phase
        Existing vapor phase declaration, retaining its support and amount.
    T : float
        Fixed absolute temperature in K.
    feed : Feed
        Feed declaration with explicit amounts/fractions/molality basis.
    reactions : sequence of Reaction, optional
        Reaction declarations; ``None`` means no reactions.

    Returns
    -------
    problem : Problem
        Original vapor phase plus incipient liquid pinned at zero mol,
        with pressure free in Pa. Incipient phase name is L.

    Notes
    -----
    No equilibrium calculation is performed. Native compilation/solve checks
    admitted phase kinds, supports, reactions and boundary existence.
    """
    liquid = Phase("L", kind="liquid", amount=Pinned(0.0))
    reactions = () if reactions is None else reactions
    return Problem(phases=[liquid, vapor], T=T, P=Free(), feed=feed, reactions=reactions)


def solve_equilibrium_starts(model: _Model, problem: Problem, starts: Sequence[_core.EquilibriumStart],
                             limits: _core.EquilibriumWorkLimits) -> _core.EquilibriumStartsResult:
    """Run declared starts under shared native equilibrium work limits.

    Parameters
    ----------
    model : Mixture or Pure
        Fluid model whose component order defines the inputs.
    problem : Problem
        Physical declaration: temperature K, pressure Pa, feed on its stated basis.
    starts : sequence of EquilibriumStart
        Ordered native starts, with temperature K, pressure Pa, physical amounts
        mol and dimensionless compositions/packing fractions where supplied.
    limits : EquilibriumWorkLimits
        Attempt/iteration limits and wall-time budgets in s.

    Returns
    -------
    result : EquilibriumStartsResult
        Per-attempt results, causes and consumed work, with an optional selected
        result. Selection does not establish global stability or uniqueness.

    Raises
    ------
    ParameterError
        Python mapping or native start/work-limit admission fails.
    DeclarationError
        The physical declaration is refused before start attempts.

    Notes
    -----
    The native owner enforces shared work limits and retains exhausted-budget
    causes rather than silently retrying without a bound (ALG-EQUILIBRIUM).
    """
    return _call(model, _core.solve_equilibrium_starts, problem._native(model), list(starts), limits, report=True)


def _checked_flash(model: _Model, problem: Problem, phase_fraction: float | None) -> _core.EquilibriumResult:
    native = problem._native(model)
    options = native.discovery
    assert options is not None
    options.require_decided = True
    if phase_fraction is not None:
        options.phase_fraction = si(phase_fraction, "", "phase_fraction")
    return solve_equilibrium(model, native)


def flash(
    model: _Model, *, feed: Feed, T: float | Free, P: float | Free,
    enthalpy_j: float | None = None, entropy_j_per_k: float | None = None,
    volume_m3: float | None = None, internal_energy_j: float | None = None,
    phase_fraction: float | None = None,
    declaration_budget: int | None = None, trial_budget: int | None = None,
    standard_gibbs_j_per_mol: Sequence[float] = (),
    reactions: Sequence[Reaction] = (), solids: Sequence[Solid] = (),
    neutral_reference: NeutralReference | None = None, mode: str = "full",
) -> _core.EquilibriumResult:
    """Solve a closed flash and require a decided Full check at its endpoint.

    Supply fixed T (K) and P (Pa), or Free(guess) for each unknown intensive
    and the corresponding feed totals in J, J/K or m³. For Px or Tx supply
    phase_fraction, the vapor mole share including bubble (0) and dew (1).
    Full supports TP, PH, PS, TV, UV, quality and the neutral local pairs
    PV, PU, TH, TS, TU and HS. Solids require TP, PH or PS. Fast is limited
    to nonreacting TP fluids and checks even a single phase with Full.
    Budgets cover the entire search. On failure inspect discovery.candidate,
    declarations and rounds. A finite search cannot certify global stability.
    """
    if mode not in ("full", "fast"):
        raise ValueError("flash mode must be full or fast")
    problem = Problem(
        phases=Discover(mode=mode, declaration_budget=declaration_budget, trial_budget=trial_budget),
        standard_gibbs_j_per_mol=standard_gibbs_j_per_mol,
        feed=feed, T=T, P=P, enthalpy_j=enthalpy_j, entropy_j_per_k=entropy_j_per_k,
        volume_m3=volume_m3, internal_energy_j=internal_energy_j,
        reactions=reactions, solids=solids, neutral_reference=neutral_reference,
    )
    return _checked_flash(model, problem, phase_fraction)


def tp_flash(model: _Model, *, T: float, P: float, feed: Feed) -> _core.EquilibriumResult:
    """Solve a declared liquid/vapor split at T (K), P (Pa), on the feed basis.

    Returns the existing native result, including unavailable splits and causes.
    No phase discovery is performed; this is not a global stability certificate.
    Use Problem for reactions, solids, supports or nondefault phase guesses.
    """
    problem = Problem(T=T, P=P, feed=feed,
                      phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor")])
    return solve_equilibrium(model, problem)


def critical_point(
    model: _Model, *, T_guess: float, P_guess: float, rho_guess: float,
    feed: Feed | Mapping[str, float] | Sequence[float] | None = None,
    mode_guess: Sequence[float] | None = None, limits: _core.EquilibriumWorkLimits | None = None,
) -> _core.EquilibriumResult:
    """Solve the critical equations in K, Pa and mol/m³ at a fixed composition.

    For a mixture, supply a Feed or mole fractions in component order. An
    omitted mode selects the lowest scaled eigenvector. A critical candidate
    alone does not certify global stability.
    """
    from ..eos import Mixture, Pure

    if isinstance(model, Pure) and feed is None and mode_guess is None:
        declaration = _core.CriticalDeclaration()
        declaration.density_guess_mol_per_m3 = si(rho_guess, "mol/m**3", "rho_guess")
        problem = Problem(T=Free(T_guess), P=Free(P_guess),
                          feed=Amounts({model.component_ids[0]: 1.0}),
                          phases=[Phase("F", kind="liquid")], critical=declaration)
        return solve_equilibrium(model, problem)
    if not isinstance(model, Mixture) or isinstance(model, Pure) or feed is None:
        raise _core.ParameterError("critical_point requires a Pure model or a Mixture with feed")
    if isinstance(feed, Mapping):
        feed = MoleFractions(feed)
    composition = feed_composition(model, feed) if isinstance(feed, Feed) else _values(feed, "", "feed")
    phase = PhaseSeed("liquid", composition, si(rho_guess, "mol/m**3", "rho_guess"))
    state = DiagramSeed(si(T_guess, "K", "T_guess"), si(P_guess, "Pa", "P_guess"), [phase])
    seed = CriticalSeed(state, () if mode_guess is None else _values(mode_guess, "", "mode_guess"))
    return _call(model, _core.mixture_critical_point, seed, limits, model.component_ids, report=True)


def _seed_si(seed: DiagramSeed) -> DiagramSeed:
    return DiagramSeed(si(seed.temperature, "K", "temperature"), si(seed.pressure, "Pa", "pressure"),
                       [PhaseSeed(p.kind, _values(p.composition, "", "composition"),
                                  si(p.density, "mol/m**3", "density")) for p in seed.phases])


def _critical_si(seed: CriticalSeed) -> CriticalSeed:
    return CriticalSeed(_seed_si(seed.state), _values(seed.mode, "", "mode"))


def _monitor(model: _Model, monitor: MonitorOptions | None) -> MonitorOptions | None:
    if monitor is None or monitor.phases is None:
        return monitor
    return MonitorOptions(cadence=monitor.cadence, searches=monitor.searches, trials=monitor.trials,
                          phases=[_native_phase(p, model.component_ids) if isinstance(p, Phase) else p
                                  for p in monitor.phases])


def _arc(model: _Model, options: Continuation) -> Continuation:
    result = copy(options)
    result.temperature_bounds = _values(options.temperature_bounds, "K", "temperature_bounds")
    result.pressure_bounds = _values(options.pressure_bounds, "Pa", "pressure_bounds")
    result.monitor = _monitor(model, options.monitor)
    return result


def _line(model: _Model, options: LineOptions | None) -> LineOptions | None:
    if options is None:
        return None
    result = copy(options)
    result.arc = _arc(model, options.arc)
    result.monitor = _monitor(model, options.monitor)
    if options.target is not None:
        axis, value = options.target
        result.target = axis, si(value, {"temperature": "K", "pressure": "Pa"}.get(axis, ""), "target")
    return result


def _isoline(line: Homogeneous | Saturation | Lever | Quality) -> Homogeneous | Saturation | Lever | Quality:
    if isinstance(line, Homogeneous):
        return Homogeneous(temperature=_values(line.temperature, "K", "temperature"),
                           pressure=_values(line.pressure, "Pa", "pressure"),
                           molar_density=_values(line.molar_density, "mol/m**3", "molar_density"),
                           branch=line.branch)
    if isinstance(line, Saturation):
        return Saturation(T=si(line.T, "K", "T"), P=si(line.P, "Pa", "P"))
    if isinstance(line, Lever):
        units = {_core.PropertyQuantity.MolarVolume: "m**3/mol", _core.PropertyQuantity.Enthalpy: "J/mol",
                 _core.PropertyQuantity.Entropy: "J/(mol*K)"}
        return Lever(line.quantity, si(line.value, units[line.quantity], "value"))
    if isinstance(line, Quality):
        return Quality(si(line.beta, "", "beta"))
    raise TypeError("expected Homogeneous, Saturation, Lever or Quality")


def property_diagram(
    model: Mixture, *, feed: Feed | Mapping[str, float] | Sequence[float] | None = None,
    T: float | None = None, P: float | None = None, guess: float | None = None,
    isolines: Sequence[Homogeneous | Saturation | Lever | Quality] = (),
    options: PropertyDiagramOptions | None = None,
) -> _core.PropertyDiagram:
    """Trace a fixed-feed liquid–vapor dome and ordered property lines.

    Fix T (K) or P (Pa). The optional guess supplies the other intensive.
    Pure fluids default to one mole. Mixtures require a positive composition.
    The arc controls monitor and event_policy are unsupported. Only mixtures
    accept explicit temperature_bounds and pressure_bounds.
    Inspect each curve's status and point failures before projecting P–h or T–s.
    """
    from ..eos import Mixture, Pure

    if (T is None) == (P is None):
        raise _core.ParameterError("fix exactly one of T or P")
    if isinstance(model, Pure) and feed is None:
        feed = [1.]
    if not isinstance(model, Mixture) or feed is None:
        raise _core.ParameterError("property_diagram requires a Pure model or a Mixture with feed")
    if isinstance(feed, Mapping):
        feed = MoleFractions(feed)
    composition = feed_composition(model, feed) if isinstance(feed, Feed) else _values(feed, "", "feed")
    controls = copy(options) if options is not None else PropertyDiagramOptions()
    for control in ("monitor", "event_policy", "temperature_bounds", "pressure_bounds"):
        if (isinstance(model, Pure) or not control.endswith("_bounds")) and getattr(controls.arc, control) is not None:
            raise _core.ParameterError(f"property_diagram does not support arc.{control} for this model")
    controls.arc = _arc(model, controls.arc)
    if controls.target is not None:
        axis, value = controls.target
        if axis not in ("temperature", "pressure"):
            raise _core.ParameterError("property target must specify temperature or pressure")
        controls.target = axis, si(value, "K" if axis == "temperature" else "Pa", "target")
    if controls.discovery is not None and controls.discovery.mode != _core.DiscoveryMode.Full:
        raise _core.ParameterError("Full stability search required")
    try:
        return _call(model, _core.property_diagram, composition, si(T, "K", "T"), si(P, "Pa", "P"),
                     si(guess, "Pa" if T is not None else "K", "guess"), [_isoline(line) for line in isolines],
                     controls, report=True)
    except _core.EosError as exc:
        # Native section declarations can use ordinal species IDs (s0, s1, …).
        exc.add_note(", ".join(f"species {i} = {name}" for i, name in enumerate(model.component_ids)))
        raise


def property_point(result: _core.EquilibriumResult) -> _core.PropertyPoint:
    """Read the stored phase state directly from a fluid-only result without declared solids.

    Check result.success before relying on the bulk properties.
    """
    return _core.property_point(result)


def _diagram(model: _Model, options: DiagramOptions | None, count: int) -> DiagramOptions | None:
    if len(model.component_ids) != count:
        raise _core.ParameterError(f"phase diagram requires exactly {count} components")
    if options is None:
        return None
    line = _line(model, options.line)
    assert line is not None
    return DiagramOptions(line=line, seeds=[_seed_si(s) for s in options.seeds],
                          feeds=_values(options.feeds, "", "feeds"), discovery=options.discovery,
                          max_searches=options.max_searches, max_branches=options.max_branches,
                          work_limits=options.work_limits)


def binary_phase_diagram(model: _Model, *, T: float | None = None, P: float | None = None,
                         options: DiagramOptions | None = None) -> _core.PhaseDiagramResult:
    """Trace a binary Pxy section at fixed T (K) or a Txy section at fixed P (Pa)."""
    if (T is None) == (P is None):
        raise _core.ParameterError("binary_phase_diagram requires exactly one of T or P")
    return _call(model, _core.binary_phase_diagram, T=si(T, "K", "T"), P=si(P, "Pa", "P"),
                 options=_diagram(model, options, 2), report=True)


def ternary_phase_diagram(model: _Model, *, T: float, P: float,
                          options: DiagramOptions | None = None) -> _core.PhaseDiagramResult:
    """Trace ternary coexistence tie lines at fixed temperature (K) and pressure (Pa)."""
    return _call(model, _core.ternary_phase_diagram, T=si(T, "K", "T"), P=si(P, "Pa", "P"),
                 options=_diagram(model, options, 3), report=True)


def triple_point(model: _Model, solid: Solid, *, T_guess: float | None = None,
                 options: _core.EquilibriumWorkLimits | None = None) -> _core.TriplePoint:
    """Solve one liquid–vapor–solid point from a temperature guess in K, defaulting to the law reference."""
    guess = None if T_guess is None else si(T_guess, "K", "T_guess")
    return _call(model, _core.triple_point, solid._native(model), guess, options=options, report=True)


def _solid_line(model: _Model, solid: Solid, start: _core.TriplePoint | tuple[float, float],
                options: LineOptions | None, trace: Callable[..., _core.PureSolidPath]) -> _core.PureSolidPath:
    controls = _line(model, options) or LineOptions()
    if controls.monitor is not None or controls.arc.monitor is not None:
        raise _core.ParameterError("pure solid lines assess the competing fluid directly")
    if controls.arc.pressure_bounds is None:
        controls.arc.pressure_bounds = (1e-6, 1e8)
    if not isinstance(start, _core.TriplePoint):
        t, p = start
        start = si(t, "K", "T"), si(p, "Pa", "P")
    return _call(model, trace, solid._native(model), start, controls, report=True)


def melting_line(model: _Model, solid: Solid, start: _core.TriplePoint | tuple[float, float], *,
                 options: LineOptions | None = None) -> _core.PureSolidPath:
    """Trace liquid–solid coexistence toward higher pressure from a triple point or (K, Pa) guess."""
    return _solid_line(model, solid, start, options, _core.melting_line)


def sublimation_line(model: _Model, solid: Solid, start: _core.TriplePoint | tuple[float, float], *,
                     options: LineOptions | None = None) -> _core.PureSolidPath:
    """Trace vapor–solid coexistence toward lower temperature from a triple point or (K, Pa) guess."""
    return _solid_line(model, solid, start, options, _core.sublimation_line)


def critical_line(model: _Model, seed: CriticalSeed, *, options: LineOptions | None = None) -> _core.SegmentResult:
    """Continue a binary critical candidate along its composition locus."""
    return _call(model, _core.critical_line, _critical_si(seed), options=_line(model, options), report=True)


def three_phase_line(model: _Model, seed: DiagramSeed, *, T: float | None = None, P: float | None = None,
                     options: LineOptions | None = None) -> _core.SegmentResult:
    """Trace three-phase coexistence with both intensives free or one fixed in K or Pa."""
    if T is not None and P is not None:
        raise _core.ParameterError("three_phase_line allows at most one fixed intensive")
    return _call(model, _core.three_phase_line, _seed_si(seed), T=si(T, "K", "T"), P=si(P, "Pa", "P"),
                 options=_line(model, options), report=True)


def azeotrope_line(model: _Model, seed: DiagramSeed, *, options: LineOptions | None = None) -> _core.SegmentResult:
    """Trace the binary homogeneous azeotrope from a two-phase seed."""
    return _call(model, _core.azeotrope_line, _seed_si(seed), options=_line(model, options), report=True)


def critical_endpoint(
    model: _Model, seed: CriticalSeed, pair: Sequence[_core.PhaseKind | str], *,
    adjacent: Sequence[AdjacentTemperature] = (), floor: float | None = None,
    limits: _core.EquilibriumWorkLimits | None = None,
) -> _core.CriticalEndpointResult:
    """Solve the critical pair with its spectator and classify adjacent three-phase temperatures."""
    neighbors = [AdjacentTemperature(si(a.kelvin, "K", "kelvin"), si(a.error, "K", "error", increment=True))
                 for a in adjacent]
    return _call(model, _core.critical_endpoint, _critical_si(seed), pair, adjacent=neighbors,
                 floor=si(floor, "", "floor"), limits=limits, report=True)


def global_phase_diagram(model: _Model, *, temperatures: Sequence[float] = (),
                         options: DiagramOptions | None = None) -> _core.GlobalDiagramResult:
    """Return observed binary connections and compatible diagram types over bounded sections."""
    return _call(model, _core.global_phase_diagram, temperatures=_values(temperatures, "K", "temperatures"),
                 options=_diagram(model, options, 2), report=True)


def cloud_shadow_curve(
    model: _Model, *, solvent: Mapping[str, float] | Sequence[float], polymer: Mapping[str, float] | Sequence[float],
    T: float | None = None, P: float | None = None, seeds: Sequence[CloudSeed], options: CloudOptions | None = None,
) -> _core.CloudCurve:
    """Trace discrete cloud and shadow states at fixed T (K) or P (Pa).

    Supply disjoint, separately normalized mass distributions covering every species.
    Each seed specifies the polymer mass fraction and feed then incipient phase in mole fractions.
    Without a monitor, continuation can follow metastable states.
    """
    controls = copy(options) if options is not None else CloudOptions()
    defaults = CloudOptions().arc
    for key in CloudOptions._fixed_controls:
        if hasattr(controls.arc, key) and getattr(controls.arc, key) != getattr(defaults, key, None):
            raise _core.ParameterError(f"cloud_shadow_curve does not support arc.{key}")
    controls.arc = _arc(model, controls.arc)
    controls.xi = _values(controls.xi, "", "xi")
    controls.monitor = _monitor(model, controls.monitor)
    values = [_vector(v, model.component_ids) if isinstance(v, Mapping) else _values(v, "", name)
              for name, v in (("solvent", solvent), ("polymer", polymer))]
    starts = [CloudSeed(si(s.xi, "", "xi"), _seed_si(s.state)) for s in seeds]
    return _call(model, _core.cloud_shadow_curve, *values, si(T, "K", "T"), si(P, "Pa", "P"),
                 starts, controls, report=True)
