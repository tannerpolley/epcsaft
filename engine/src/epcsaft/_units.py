"""Convert optional quantities at public boundaries, leaving plain native inputs alone."""

from __future__ import annotations

from collections.abc import Sequence
from decimal import Decimal
from importlib import import_module
from math import isfinite
from numbers import Real
from typing import Any

from . import _core


class StatePointError(ValueError):
    """A state-point specification or property read has no admitted route."""


def si(value: Any, unit: str, name: str, *, increment: bool = False,
       scalar: bool = True, error: type[ValueError] = _core.ParameterError) -> Any:
    """Read a native magnitude, preserving explicit dimensions even in a Pint context."""
    if not hasattr(value, "m_as"):
        if error is StatePointError and (isinstance(value, bool) or not isinstance(value, (Real, Decimal))):
            raise error(f"{name}: expected a real number")
        return value
    target = unit or "dimensionless"
    raw = value.magnitude
    if scalar and (isinstance(raw, bool) or not isinstance(raw, (Real, Decimal))):
        raise error(f"{name}: expected a finite scalar in {target}")
    try:
        magnitude = value.m_as(target)
        if scalar:
            magnitude = float(magnitude)
    except (TypeError, ValueError, OverflowError) as exc:
        raise error(f"{name}: expected {target}") from exc
    if not value.check(target):
        raise error(f"{name}: expected {target}")
    if unit == "K":
        # Pint gives absolute temperatures and differences the same dimension.
        if increment and value.__class__(0, value.units).m_as("K") != 0:
            raise error(f"{name}: expected a temperature increment in K or delta units")
        if not increment and format(value.units, "D").startswith("delta_"):
            raise error(f"{name}: expected an absolute temperature in K")
    if scalar and not isfinite(magnitude):
        raise error(f"{name}: expected a finite scalar in {target}")
    return magnitude


def values(data: Any, unit: str, name: str) -> Any:
    """Handle a quantity array or nested rows of separately labelled scalars."""
    if hasattr(data, "m_as"):
        return si(data, unit, name, scalar=False)
    if isinstance(data, (list, tuple)) or getattr(getattr(data, "dtype", None), "kind", None) == "O":
        return [values(item, unit, name) for item in data]
    return data


def quantity(value: Any, unit: str) -> Any:
    """Attach a unit on explicit reads, preserving unavailable entries."""
    try:
        qty = import_module("pint").get_application_registry().Quantity
    except ImportError as exc:
        raise StatePointError("Pint is required for quantity(); install pint to use this method") from exc
    if isinstance(value, Sequence) and any(item is None for item in value):
        return tuple(None if item is None else qty(item, unit) for item in value)
    return None if value is None else qty(value, unit)


_F = _core.ParameterFamily
_PARAMETER_UNITS = {
    _F.BornDiameter: "angstrom", _F.DebyeHuckelDiameter: "angstrom", _F.MsaDiameter: "angstrom",
    _F.PackingDiameter: "angstrom", _F.SigmaConstant: "angstrom",
    _F.DispersionEnergyOverK: "K", _F.AssociationEnergyOverK: "K",
    _F.KijReciprocalTemperatureSlope: "K", _F.DielectricTemperature: "K",
    _F.DielectricVolume: "m**3/mol", _F.CationPairMixing: "kg/mol", _F.CationTripleMixing: "kg**2/mol**2",
}


def parameter_unit(family: _core.ParameterFamily) -> str:
    if family == _F.TemperatureLawCoefficient:
        raise _core.ParameterError("temperature-law coefficient needs its declared power and unit")
    return _PARAMETER_UNITS.get(family, "")


TARGET_UNITS = {
    "enthalpy_j": "J", "entropy_j_per_k": "J/K", "internal_energy_j": "J", "volume_m3": "m**3",
    "enthalpy_j_per_mol": "J/mol", "entropy_j_per_mol_k": "J/(mol*K)",
    "internal_energy_j_per_mol": "J/mol", "volume_m3_per_mol": "m**3/mol",
}
