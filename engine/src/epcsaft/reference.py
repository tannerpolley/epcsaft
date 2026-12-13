"""Read solvent and infinite-dilution references solved by the native model.

``Mixture.reference`` constructs these immutable physical-input snapshots
at temperature in K and pressure in Pa. Log fugacity fields are natural
logarithms of dimensionless fugacity coefficients, not logarithms of Pa.
Activity coefficients use the declared molality or solvent reference.
"""

from __future__ import annotations

from dataclasses import dataclass
from collections.abc import Sequence

from . import _core
from ._units import si, values

Activity = _core.ElectrolyteActivity
MixingQuantity = _core.MixingQuantity
MixingStatus = _core.MixingStatus
SechenovStatus = _core.SechenovStatus
OsmoticPressureStatus = _core.OsmoticPressureStatus
MixingProperties = _core.MixingProperties
SolventActivity = _core.SolventActivity


@dataclass(frozen=True, slots=True)
class Reference:
    """Retain the physical inputs and native reference fugacity solution.

    Attributes
    ----------
    component_ids : tuple of str
        Component order for all compositions and returned component quantities.
    T : float
        Reference temperature in K.
    P : float
        Reference pressure in Pa.
    solvent_fractions : tuple of float
        Dimensionless solvent-only mole fractions in component order.
    ion_indices : tuple of int
        Zero-based component positions in declared ion order; solvent-only
        references refuse access with IonicReferenceUnavailable.
    stoichiometry : tuple of int
        Dimensionless positive formula counts in ion order; solvent-only
        references refuse access with IonicReferenceUnavailable.
    log_fugacity : tuple of float
        Dimensionless natural-log ionic fugacity-coefficient limits in ion
        order; solvent-only references refuse access.
    molality : float
        Zero formula molality in mol/kg solvent at the analytic limit;
        solvent-only references refuse access.
    convergence_error : float or None
        None: the analytic limit has no terminal sequence comparison.
        Solvent density and association diagnostics describe its inner calculations;
        solvent-only references refuse access.
    pure_solvent_log_fugacity : float or None
        Dimensionless natural-log pure-solvent fugacity coefficient at the
        stored T and P. None retains native unavailability, not zero.
    domain_violations : list of OutsideDomain or None
        Bounds exceeded by the returned reference properties, if any.

    Notes
    -----
    Created by ``Mixture.reference`` with copied physical inputs and native
    reference results. Ionic properties/methods refuse solvent-only references.
    The native model and reference records are internal constructor inputs;
    use the model's reference method to obtain a consistent snapshot.
    ALG-REFERENCE defines the dilution limit and its convergence diagnostic.
    """

    _model: _core.HelmholtzModel
    component_ids: tuple[str, ...]
    T: float
    P: float
    solvent_fractions: tuple[float, ...]
    _ion_indices: tuple[int, int] | None
    _stoichiometry: tuple[int, int] | None
    _native: _core.InfiniteDilutionReference

    def _require_ions(self) -> tuple[int, int]:
        if self._ion_indices is None:
            raise _core.ParameterError("IonicReferenceUnavailable: solvent-only reference")
        return self._ion_indices

    @property
    def ion_indices(self) -> tuple[int, int]:
        """Read ``ion_indices``, documented in the ``Reference`` Attributes section."""
        return self._require_ions()

    @property
    def stoichiometry(self) -> tuple[int, int]:
        """Read ``stoichiometry``, documented in the ``Reference`` Attributes section."""
        self._require_ions()
        assert self._stoichiometry is not None
        return self._stoichiometry

    @property
    def log_fugacity(self) -> tuple[float, float]:
        """Read ``log_fugacity``, documented in the ``Reference`` Attributes section."""
        self._require_ions()
        return self._native.log_fugacity

    @property
    def molality(self) -> float:
        """Read ``molality``, documented in the ``Reference`` Attributes section."""
        self._require_ions()
        return self._native.molality

    @property
    def convergence_error(self) -> float | None:
        """Read ``convergence_error``, documented in the ``Reference`` Attributes section."""
        self._require_ions()
        return self._native.convergence_error

    @property
    def pure_solvent_log_fugacity(self) -> float | None:
        """Read ``pure_solvent_log_fugacity``, documented in the ``Reference`` Attributes section."""
        return self._native.pure_solvent_log_fugacity

    @property
    def domain_violations(self) -> list[_core.OutsideDomain] | None:
        """Read ``domain_violations``, documented in the ``Reference`` Attributes section."""
        return self._native.domain_violations

    def activity(self, molality: float, *, solute_molalities: Sequence[float] | None = None) -> Activity:
        """Evaluate the selected formula's electrolyte activity coefficients.

        Parameters
        ----------
        molality : float
            Finite, strictly positive formula molality in mol/kg solvent for a
            single salt. With a full solute vector, use the total cation molality
            divided by its count in the selected formula, in either ion order.
        solute_molalities : sequence of float or None
            Full species molalities in component order, including a zero entry
            for the one pure reference solvent. Reference solvent fractions
            must be exactly one for the solvent and zero elsewhere. The vector
            must be finite, nonnegative and electroneutral, with both ions present.
            Omit it for a single salt along the reference's formula path.

        Returns
        -------
        activity : Activity
            Dimensionless mean ionic coefficients on mole-fraction, molality
            and molarity scales, ionic strengths in mol/kg solvent and mol/m³
            solution, species concentrations, osmotic coefficient, single-ion
            quantities and native availability diagnostics.

        Raises
        ------
        ParameterError
            The reference is solvent-only, or formula/composition inputs are invalid.
        EosError
            A liquid state or reference evaluation fails.

        Notes
        -----
        Stoichiometric counts convert formula molality to individual-ion molalities.
        Single-ion quantities retain the declared native reference convention;
        only neutral combinations are convention-invariant (ALG-REFERENCE).
        """
        return _core.electrolyte_activity(
            self._model, self.T, self.P, self.solvent_fractions, self.ion_indices, self.stoichiometry,
            si(molality, "mol/kg", "molality"), self._native, values(solute_molalities, "mol/kg", "solute_molalities"),
        )

    def solvent_activity(self, *, x: Sequence[float]) -> SolventActivity:
        """Evaluate solvent activity for an explicit liquid composition.

        Parameters
        ----------
        x : sequence of float
            Dimensionless mole fractions in component order, at stored T and P.

        Returns
        -------
        activity : SolventActivity
            Dimensionless solvent fugacity relative to the pure-liquid reference
            and the practical osmotic coefficient when available. An unavailable
            pure reference, zero solvent fraction or failed liquid-density solve
            returns status/cause with unavailable values. Osmotic unavailability
            has its own osmotic_cause and can coexist with available activity.

        Raises
        ------
        ParameterError
            With an available pure reference, the composition has the wrong
            length, nonfinite or negative entries, or violates normalization
            or charge balance.

        Notes
        -----
        The native definition is ``a_w = f_w / f_w_pure`` at the same K and Pa;
        its logarithm is natural. It does not replace ionic mean activities.
        """
        return _core.solvent_activity(self._model, self.T, self.P, values(x, "", "x"), self._native)

    def _osmotic_pressure(self, x: Sequence[float], solvent: str, constant_volume_only: bool) -> _core.OsmoticPressure:
        if solvent not in self.component_ids:
            raise _core.ParameterError(f"unknown solvent component {solvent}")
        return _core.osmotic_pressure(
            self._model, self.T, self.P, values(x, "", "x"), self.component_ids.index(solvent), self._native,
            constant_volume_only,
        )

    def osmotic_pressure(self, *, x: Sequence[float], solvent: str) -> _core.OsmoticPressure:
        """Match the chemical potential of a named neutral solvent across a membrane.

        Supply electroneutral liquid mole fractions in component order with a
        positive fraction of the solvent. The stored pressure P is on the solution
        side. On success, value is P minus the pure liquid pressure in Pa.
        Inspect lower and upper for the evaluated interval and candidate for
        the closest endpoint, including its residual in J/mol and projected
        pressure error in Pa. The constant-volume estimate remains separate.
        """
        return self._osmotic_pressure(x, solvent, False)

    def osmotic_pressure_constant_volume(self, *, x: Sequence[float], solvent: str) -> float | None:
        """Estimate osmotic pressure in Pa using the pure solvent volume at stored T and P.

        Supply the same solution mole fractions and solvent name as for
        osmotic_pressure. This reads only the common-pressure states and
        returns None when either liquid is unavailable.
        """
        return self._osmotic_pressure(x, solvent, True).osmotic_pressure_constant_volume

    def _solute_indices(self, solutes: Sequence[str]) -> list[int]:
        if any(solute not in self.component_ids for solute in solutes):
            raise _core.ParameterError(f"unknown solute component in {list(solutes)}")
        return [self.component_ids.index(solute) for solute in solutes]

    def henry_constants(
        self, *, solutes: Sequence[str], background: Sequence[float] | None = None,
    ) -> list[_core.HenryConstant]:
        """Insert absent neutral molecules into a liquid at the stored T and P.

        Parameters
        ----------
        solutes : sequence of str
            Distinct component identifiers with zero background mole fraction.
        background : sequence of float or None
            Normalized, electroneutral mole fractions in component order, including
            any dissolved ions. Defaults to the stored solvent fractions.

        Returns
        -------
        constants : list of HenryConstant
            H_i^px = lim(f_i/x_i) in Pa, sorted by component index. A charged
            probe or unavailable liquid gives a per-probe refusal. The symmetric
            gamma at infinite dilution requires an admitted pure solute liquid.
            Its absence leaves Henry available. Parameter columns hold T, P
            and background fixed and follow the model's active order.

        Raises
        ------
        ParameterError
            Invalid composition or unknown, occupied, repeated or missing probes.
        """
        x = self.solvent_fractions if background is None else values(background, "", "background")
        return _core.henry_constants(self._model, self.T, self.P, x, self._solute_indices(solutes))

    def sechenov(self, *, solutes: Sequence[str], molality: float) -> list[_core.SechenovSecant]:
        """Compare Henry constants along this reference's declared salt formula.

        Parameters
        ----------
        solutes : sequence of str
            Absent neutral molecules, as for the Henry constants.
        molality : float
            Positive moles of formula units per kg of the stored solvent blend.

        Returns
        -------
        secants : list of SechenovSecant
            Decimal log of brine over salt-free H^pm divided by formula molality
            in component order. Positive values indicate salting out. Both
            endpoints use fugacity per probe molality at the same T, P and
            solvent mole ratios. Only the stored solvents contribute kilograms.
            ``coefficient`` is available when the sign is resolved. If the
            numerical interval includes zero, ``status`` is ``SechenovStatus.Unresolved``.
            Read ``candidate`` and its absolute ``uncertainty`` in kg/mol
            alongside the two endpoint logs.

        Raises
        ------
        ParameterError
            Missing ionic formula, invalid molality or invalid probes.
        """
        return _core.sechenov(
            self._model, self.T, self.P, self.solvent_fractions, self._solute_indices(solutes),
            self.ion_indices, self.stoichiometry, si(molality, "mol/kg", "molality"),
        )

    def apparent_properties(
        self, *, background_moles: Sequence[float], increment_mol: float,
        final_increment_mol: float | None = None,
    ) -> _core.ApparentProperties:
        """Add a neutral salt formula at fixed temperature, pressure and chemistry.

        Parameters
        ----------
        background_moles : sequence of float
            Actual initial amounts in mol in component order, including any ions.
        increment_mol : float
            Positive amount of the declared formula added to the background, in mol.
        final_increment_mol : float or None
            Optional second positive amount added to the same initial inventory,
            for the signed enthalpy of dilution from the first point to the second.

        Returns
        -------
        properties : ApparentProperties
            Volume in m³/mol, isobaric heat capacity in J/(mol K) and enthalpies
            in J/mol of formula. Each quantity carries its own status and cause.
            Read the subtraction error before using a small increment.

        Raises
        ------
        ParameterError
            The formula, inventory or increment is invalid.
        """
        return _core.apparent_properties(
            self._model, self.T, self.P, values(background_moles, "mol", "background_moles"), self.ion_indices,
            self.stoichiometry, si(increment_mol, "mol", "increment_mol"),
            si(final_increment_mol, "mol", "final_increment_mol"),
        )

    def aqueous_ph(
        self, *, x: Sequence[float], hydrogen_ion: str, aqueous_solvent: str,
        standard_molality: float, gauge: str,
    ) -> _core.AqueousPH:
        """Read model pH in the declared aqueous single-ion convention.

        Parameters
        ----------
        x : sequence of float
            Electroneutral liquid mole fractions in component order.
        hydrogen_ion : str
            Identifier of the hydrogen cation in the reference formula.
        aqueous_solvent : str
            Identifier of the water component used as the sole reference solvent.
        standard_molality : float
            Positive standard molality in mol/kg of water.
        gauge : str
            Explicit single-ion gauge, currently "eos".

        Returns
        -------
        result : AqueousPH
            Dimensionless activity and pH or the cause of unavailability.

        Raises
        ------
        ParameterError
            Unknown component, invalid composition, charge, standard or gauge.
        """
        hydrogen, water = self._solute_indices([hydrogen_ion, aqueous_solvent])
        return _core.aqueous_ph(
            self._model, self.T, self.P, values(x, "", "x"), self._native, hydrogen, water,
            si(standard_molality, "mol/kg", "standard_molality"), gauge,
        )
