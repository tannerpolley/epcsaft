from __future__ import annotations

from typing import Any

from idaes.core import Anion, AqueousPhase, Cation, Component, LiquidPhase, Solvent, VaporPhase  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil import SmoothVLE  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil.bubble_dew import LogBubbleDew  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil.forms import log_fugacity  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.state_definitions import FTPx  # type: ignore[import-untyped]
from pyomo.environ import units as u  # type: ignore[import-untyped]

from .. import _core
from ..eos import property_asl_record
from ._pressure import PressureProperties, asl_library
from ._saturation import PureSaturation, saturation_parameters


def property_configuration(
    model: Any, *, phases: tuple[str, ...], state_bounds: dict[str, Any], temperature_ref: float, pressure_ref: float,
    solids: tuple[Any, ...] | None = None, neutral_reference: Any = None, solvent: str | None = None,
) -> dict[str, Any]:
    """Declare a GenericParameterBlock; starts and state bounds are caller inputs.

    Each declared ``Solid`` (with its ln K(T) law; a scalar K is refused) adds the record row read by
    ``solid_saturation``; solids require the ``NeutralReference`` of their source basis.

    ``solvent`` optionally names a neutral liquid solvent by Engine component ID.
    Each phase's ``equation_of_state_options["rows"]`` maps names to native selectors.
    The map includes reserved rows and does not establish availability at a state.

    A record with charged components admits only phases=("liquid",), declared as an AqueousPhase with
    Cation/Anion/Solvent components; the adapter refuses non-electroneutral weights.

    Phases are liquid, vapor, or both. Each VLE phase mixture density root must
    classify as its requested liquid or vapor side on its own (T, P, x) isotherm,
    or the call is refused. A component above its own critical temperature is
    admitted when both mixture roots classify; no pure-component critical test
    is applied to the mixture equations. IDAES bubble/dew initial estimates
    require qualified subcritical pure saturation states for each volatile component.
    """
    if not phases or len(set(phases)) != len(phases) or set(phases) - {"liquid", "vapor"}:
        raise ValueError("phases must select liquid, vapor, or both once")
    charge = dict(zip(model.component_ids, model.parameters.charge_numbers))
    charged = any(charge.values())
    if charged and phases != ("liquid",):
        raise ValueError("a charged record admits only phases=('liquid',); an ion-free vapor record is out of scope")
    if solvent is not None and "liquid" not in phases:
        raise ValueError("an ASL solvent requires a liquid phase")
    solids = tuple(solids or ())
    native = [s._native(model) for s in solids]
    reference = neutral_reference._native(model) if neutral_reference else None
    record = property_asl_record(model, solids=native, neutral_reference=reference, solvent=solvent)
    equilibrium_record = property_asl_record(model, True, native, reference, solvent) if len(phases) == 2 else record
    options = {
        "library": str(asl_library()),
        "record": record,
        "equilibrium_record": equilibrium_record,
        "rows": _core.property_asl_rows(model._model, len(solids)),
        "model": model,
        "solids": solids,
    }
    pair = ("vapor", "liquid")
    config = dict(
        components={
            j: {"type": Component, **({"phase_equilibrium_form": {pair: log_fugacity}} if len(phases) == 2 else {})}
            if not charged
            else {"type": Solvent} if not charge[j]
            else {"type": Cation if charge[j] > 0 else Anion, "charge": int(charge[j])}
            for j in model.component_ids
        },
        phases={
            p: {
                "type": AqueousPhase if charged else LiquidPhase if p == "liquid" else VaporPhase,
                "equation_of_state": PressureProperties,
                "equation_of_state_options": options,
            }
            for p in phases
        },
        base_units={"time": u.s, "length": u.m, "mass": u.kg, "amount": u.mol, "temperature": u.K},
        state_definition=FTPx,
        state_bounds=state_bounds,
        temperature_ref=temperature_ref,
        pressure_ref=pressure_ref,
    )
    if "vapor" in phases:
        for j in model.component_ids:
            config["components"][j].update(
                pressure_sat_comp=PureSaturation,
                parameter_data={"epcsaft_saturation": saturation_parameters(model, j)},
            )
    if len(phases) == 2:
        config.update(
            phases_in_equilibrium=[pair], phase_equilibrium_state={pair: SmoothVLE}, bubble_dew_method=LogBubbleDew
        )
    return config
