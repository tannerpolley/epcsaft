"""Pure saturation for IDAES initial estimates. Mixture VLE retains the log-fugacity equations."""

from __future__ import annotations

from typing import Any

from pyomo.environ import Expression, Param, units as u  # type: ignore[import-untyped]

from .. import _core, regression
from .._units import si
from ..eos import Mixture, Pure, property_asl_record
from ..parameters import Parameters, document_mapping
from ._pressure import PropertyExternalFunction, asl_library


def pure_saturation_pressure(model: Mixture, T: float, derivative_order: int | None = None) -> _core.PureSaturationResult:
    """Return pure saturation pressure (Pa) at T (K) and requested implicit derivatives."""
    return _core.pure_saturation_pressure(model._model, si(T, "K", "T"), 0 if derivative_order is None else derivative_order)


def pure_saturation_temperature(model: Mixture, P: float, derivative_order: int | None = None) -> _core.PureSaturationResult:
    """Return pure boiling temperature (K) at P (Pa) and requested implicit derivatives."""
    return _core.pure_saturation_temperature(model._model, si(P, "Pa", "P"), 0 if derivative_order is None else derivative_order)


def saturation_parameters(model: Mixture, component: str) -> tuple[Mixture, tuple[int, ...]]:
    return project_model(model, (component,))


def project_model(model: Mixture, subset: tuple[str, ...]) -> tuple[Mixture, tuple[int, ...]]:
    """Select phase species and remap active targets in the original parameter order."""
    active = _core.model_active_parameters(model._model)
    if subset == model.component_ids:
        return model, tuple(range(len(active)))
    source = model.parameters
    selected = Parameters.from_mapping(document_mapping(source), components=list(subset))
    families = {v: k for k, v in regression._FAMILIES.items()}
    terms = {
        "temperature_law_coefficient": "temperature_law_coefficient_identities",
        "sigma_term_amplitude": "sigma_term_amplitude_identities",
        "permittivity_term_coefficient": "permittivity_term_coefficient_identities",
    }
    projected = {}
    for k, parameter in enumerate(active):
        if keys := source._native.property_coordinates(parameter.family):
            key = keys[parameter.indices[0]]
            retained = selected._native.property_coordinates(parameter.family)
            if key in retained:
                projected[k] = _core.ActiveParameter(parameter.family, [retained.index(key)])
            continue
        family, slot = families[parameter.family], parameter.indices[0]
        target: object
        if family in regression._PAIRS:
            i, j = divmod(slot, len(source.component_ids))
            target = source.component_ids[i], source.component_ids[j]
            if not set(target).issubset(subset):
                continue
        elif family in regression._SITE_PAIRS:
            i, j = divmod(slot, len(source.site_ids))
            if source.site_ids[i][0] not in subset or source.site_ids[j][0] not in subset:
                continue
            target = source.site_ids[i], source.site_ids[j]
        elif family in terms:
            target = getattr(source._native, terms[family])[slot]
            if target not in getattr(selected._native, terms[family]):
                continue
        elif family.startswith("cation_") or family in ("born_c_dielectric", "ionic_region_relative_permittivity"):
            continue  # Ionic terms have no targets in a neutral phase.
        elif family == "pathway_weight":
            target = slot
        else:
            target = source.component_ids[slot]
            if target not in subset:
                continue
        projected[k] = regression.active_parameter(selected, family, target)
    options = {r["name"]: r["value"] for r in model._model.solver_options if r["value"] != r["default"]}
    thermo = model._model.thermochemistry
    if thermo is not None:
        indices = [model.component_ids.index(name) for name in subset]
        intervals = [thermo.component_intervals[i] for i in indices]
        references = [thermo.formation_references[i] for i in indices] if thermo.formation_references else []
        thermo = _core.ThermochemistryRecord(thermo.standard_pressure, intervals, references)
    constructor = Pure if len(subset) == 1 else Mixture
    return constructor(
        selected,
        thermochemistry=thermo,
        active_parameters=list(projected.values()),
        solver_options=options,
    ), tuple(projected)


class PureSaturation:
    """Generic-component correlation for initial estimates and pure vapor-pressure queries."""

    class pressure_sat_comp:
        """The final mixture bubble, dew and phase equilibrium rows use log_fug_phase_comp_*."""

        @staticmethod
        def build_parameters(cobj: Any) -> None:
            model, columns = cobj.config.parameter_data["epcsaft_saturation"]
            if "liquid" in cobj.parent_block().phase_list:
                critical = _core.pure_critical_temperature(model._model)
                if critical is None:
                    raise ValueError(f"No qualified critical temperature for {cobj.local_name}")
                cobj.temperature_crit = Param(initialize=critical, units=u.K, mutable=True)
            cobj._saturation_record = property_asl_record(model)
            for name, unit in (("_psat", u.Pa), ("_psat_slope", u.Pa / u.K)):
                cobj.add_component(name, PropertyExternalFunction(
                    library=str(asl_library()), function="epcsaft_pure_saturation", units=unit,
                    arg_units=[u.K, *[u.dimensionless] * len(columns), None, None],
                ))

        @staticmethod
        def return_expression(b: Any, cobj: Any, T: Any, dT: bool | None = None) -> Any:
            _, columns = cobj.config.parameter_data["epcsaft_saturation"]
            callback = cobj._psat_slope if dT else cobj._psat
            return callback(T, *(b.params.epcsaft_active_parameter[k] for k in columns),
                            cobj._saturation_record, "1" if dT else "0")

        @staticmethod
        def dT_expression(b: Any, cobj: Any, T: Any) -> Any:
            return PureSaturation.pressure_sat_comp.return_expression(b, cobj, T, dT=True)


class NonvolatileSaturation:
    """Explicit skip for liquid-only species so IDAES pressure_sat_comp indexes volatile components cleanly."""

    class pressure_sat_comp:
        @staticmethod
        def build_parameters(cobj: Any) -> None:
            pass

        @staticmethod
        def return_expression(b: Any, cobj: Any, T: Any, dT: bool | None = None) -> Any:
            return Expression.Skip

        @staticmethod
        def dT_expression(b: Any, cobj: Any, T: Any) -> Any:
            return Expression.Skip
