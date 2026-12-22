from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from idaes.core import Anion, AqueousPhase, Cation, Component, LiquidPhase, PhaseType, Solvent, VaporPhase  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil import SmoothVLE  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil.bubble_dew import LogBubbleDew  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil.forms import log_fugacity  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.state_definitions import FTPx  # type: ignore[import-untyped]
from pyomo.environ import units as u  # type: ignore[import-untyped]

from .. import _core
from ..eos import property_asl_record
from ._pressure import PressureProperties, asl_library
from ._saturation import NonvolatileSaturation, PureSaturation, project_model, saturation_parameters


def property_configuration(
    model: Any, *, phases: tuple[str, ...], state_bounds: dict[str, Any], temperature_ref: float, pressure_ref: float,
    vapor_components: Sequence[str] | None = None,
    solids: tuple[Any, ...] | None = None, neutral_reference: Any = None, solvent: str | None = None,
) -> dict[str, Any]:
    """Declare a GenericParameterBlock; starts and state bounds are caller inputs.

    Each declared ``Solid`` (with its ln K(T) law; a scalar K is refused) adds the record row read by
    ``solid_saturation``; solids require the ``NeutralReference`` of their source basis.

    ``solvent`` optionally names a neutral liquid solvent by Engine component ID.
    Each phase's ``equation_of_state_options["rows"]`` maps names to native selectors.
    The map includes reserved rows and does not establish availability at a state.

    Charged records require an electroneutral aqueous liquid. To include a vapor,
    declare phases=("liquid", "vapor") and name the volatile neutral species in
    vapor_components. Other components occur only in the liquid.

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
    if charged and phases != ("liquid",) and (vapor_components is None or phases != ("liquid", "vapor")):
        raise ValueError("a charged record admits only liquid or liquid and vapor with explicit vapor_components")
    if solvent is not None and "liquid" not in phases:
        raise ValueError("an ASL solvent requires a liquid phase")
    if (solids or neutral_reference is not None) and "liquid" not in phases:
        raise ValueError("ASL solid declarations require a liquid phase")
    volatile = model.component_ids if "vapor" in phases else ()
    if vapor_components is not None:
        volatile = tuple(vapor_components)
        if "vapor" not in phases or not volatile or len(set(volatile)) != len(volatile) or set(volatile) - charge.keys():
            raise ValueError("vapor_components requires a vapor phase and a nonempty, unique subset of the model")
        if any(charge[j] for j in volatile):
            raise ValueError("vapor_components must contain only neutral species")

    pair = ("vapor", "liquid")
    components: dict[str, Any] = {}
    for j in model.component_ids if "liquid" in phases else volatile:
        if charge[j]:
            # IDAES ions enforce aqueous-only membership and reject valid_phase_types.
            components[j] = {"type": Cation if charge[j] > 0 else Anion, "charge": int(charge[j])}
            if "vapor" in phases:
                components[j]["pressure_sat_comp"] = NonvolatileSaturation
            continue
        valid = [PhaseType.aqueousPhase if charged else PhaseType.liquidPhase] if "liquid" in phases else []
        components[j] = {"type": Solvent if charged else Component, "valid_phase_types": valid}
        if j in volatile:
            valid.append(PhaseType.vaporPhase)
            components[j].update(pressure_sat_comp=PureSaturation,
                                 parameter_data={"epcsaft_saturation": saturation_parameters(model, j)})
            if len(phases) == 2:
                components[j]["phase_equilibrium_form"] = {pair: log_fugacity}
        elif "vapor" in phases:
            components[j]["pressure_sat_comp"] = NonvolatileSaturation

    phase_config = {}
    for p in phases:
        liquid = p == "liquid"
        local, columns = project_model(model, model.component_ids if liquid else volatile)
        local_solids = tuple(solids or ()) if liquid else ()
        native = [s._native(local) for s in local_solids]
        reference = neutral_reference._native(local) if liquid and neutral_reference else None
        local_solvent = solvent if liquid else None
        record = property_asl_record(local, False, native, reference, local_solvent)
        strict = property_asl_record(local, True, native, reference, local_solvent) if len(phases) == 2 else record
        rows = _core.property_asl_rows(local._model, len(local_solids))
        for i, component in enumerate(local.component_ids):
            if "self_diffusion" in rows or f"self_diffusion:{i}" in rows:
                components[component].setdefault("diffus_phase_comp", {})[p] = PressureProperties.diffus_phase_comp
        phase_config[p] = {
            **({"visc_d_phase": PressureProperties.visc_d_phase} if "viscosity" in rows else {}),
            **({"therm_cond_phase": PressureProperties.therm_cond_phase} if "thermal_conductivity" in rows else {}),
            "type": (AqueousPhase if charged else LiquidPhase) if liquid else VaporPhase,
            "component_list": list(local.component_ids),
            "equation_of_state": PressureProperties,
            "equation_of_state_options": {
                "library": str(asl_library()),
                "record": record,
                "equilibrium_record": strict,
                "rows": rows,
                "model": local,
                "parent_model": model,
                "active_columns": columns,
                "solids": local_solids,
            },
        }
    config = dict(
        components=components,
        phases=phase_config,
        base_units={"time": u.s, "length": u.m, "mass": u.kg, "amount": u.mol, "temperature": u.K},
        state_definition=FTPx,
        state_bounds=state_bounds,
        temperature_ref=temperature_ref,
        pressure_ref=pressure_ref,
    )
    if len(phases) == 2:
        config.update(
            phases_in_equilibrium=[pair], phase_equilibrium_state={pair: SmoothVLE}, bubble_dew_method=LogBubbleDew
        )
    return config
