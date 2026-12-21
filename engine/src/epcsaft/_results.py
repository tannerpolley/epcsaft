"""Detached result records and optional array views of the same native evidence."""

from __future__ import annotations

import json
import math
from types import GetSetDescriptorType, MemberDescriptorType
from enum import Enum
from importlib import import_module
from typing import Any

from . import _core
from .state_point import _PARTIAL_MOLAR, _STATE_FIELDS

type _Result = _core.StateBatch | _core.EquilibriumResult | _core.ContinuationResult | _core.FitResult
type _Record = dict[str, Any]

# The state-point table owns shared SI units. A_res/(nRT) is dimensionless,
# unlike mass_residual_helmholtz, which is a specific energy.
_STATE_UNITS = {name: unit or "1" for name, unit, _ in _STATE_FIELDS.values()} | {
    "pressure": "Pa", "requested_pressure": "Pa", "pressure_density_derivative": "Pa*m**3/mol",
    "mass_density": "kg/m**3", "mass_volume": "m**3/kg", "isentropic_compressibility": "1/Pa",
    "partial_molar_volume": "m**3/mol",
    **{field: _STATE_FIELDS[name][1] for name, field in _PARTIAL_MOLAR.items()},
    "log_fugacity_parameter_derivative": "1/(parameter unit)",
    **dict.fromkeys(("site_fractions", "hard_chain", "dispersion", "association", "debye_huckel", "msa",
                     "born", "dipolar", "cation_mixing", "bulk_relative_permittivity", "residual_helmholtz",
                     "residual_chemical_potential_over_rt", "pathway_weight", "stable_root_count", "heat_capacity_ratio"), "1"),
}
for _family in ("ideal", "residual", "total", "mass_total", "mass_residual"):
    for _quantity in ("enthalpy", "internal_energy", "entropy", "isobaric_heat_capacity", "isochoric_heat_capacity",
                      "helmholtz", "gibbs"):
        _basis = "kg" if _family.startswith("mass_") else "mol"
        _thermal = _quantity == "entropy" or _quantity.endswith("heat_capacity")
        _STATE_UNITS.setdefault(f"{_family}_{_quantity}", f"J/({_basis}*K)" if _thermal else f"J/{_basis}")

_PHASE_UNITS = {"amounts": "mol", "phase_fractions": "1", "molar_densities": "mol/m**3",
                "phase_pressures": "Pa", "packing_fractions": "1", "mole_fractions": "1"}
_POINT_UNITS = {"temperature": "K", "pressure": "Pa", "fluid_amount_mol": "mol",
                "feed_composition": "1", "electric_potential_difference_v": "V"}


def _plain(value: Any, nonfinite: dict[str, str], path: str) -> Any:
    if isinstance(value, Enum):
        return value.name
    if isinstance(value, float) and not math.isfinite(value):
        nonfinite[path] = str(value)
        return None
    if value is None or isinstance(value, (str, int, float)):
        return value
    if isinstance(value, (list, tuple)):
        return [_plain(item, nonfinite, f"{path}/{i}") for i, item in enumerate(value)]
    if isinstance(value, dict):
        return {key: _plain(item, nonfinite, f"{path}/{key}") for key, item in value.items()}
    # Only read bound record fields. Never walk dynamic attributes, call a
    # solver method or stringify an opaque handle. Batch columns cover rows.
    if type(value).__module__ == _core.__name__:
        return {key: _plain(getattr(value, key), nonfinite, f"{path}/{key}")
                for cls in reversed(type(value).__mro__) if cls.__module__ == _core.__name__
                for key, prop in vars(cls).items() if isinstance(prop, (property, GetSetDescriptorType, MemberDescriptorType)) and not key.startswith("_")
                and not (key == "rows" and isinstance(value, _core.StateBatch))}
    raise TypeError(f"unsupported result field {path} ({type(value).__name__})")


def _indices(count: int) -> list[int]:
    return list(range(count))


def _phase_ids(state: _Record) -> list[Any]:
    declaration = (state["discovery"] or state)["declaration"]
    if declaration:
        return [phase["name"] for phase in declaration["phases"]]
    return _indices(state["phase_count"])


def _component_count(state: _Record) -> int:
    # A prescribed liquid has a composition but no feed.
    return len(state["feed_composition"]) or (len(state["mole_fractions"]) // state["phase_count"] if state["phase_count"] else 0)


def _width(rows: list[Any]) -> int:
    return max((len(row) for row in rows if row), default=0)


def to_dict(self: _Result) -> _Record:
    """Copy native fields, diagnostics and ordered axes into a JSON-safe record.

    Enum values use symbolic names. Nulls retain native availability and
    causes, with nonfinite numbers additionally identified by field path.
    Component, observation and parameter indices follow native declaration
    order. The native results do not retain all input labels or row units.
    """
    from . import __version__, provenance

    nonfinite: dict[str, str] = {}
    data: _Record = _plain(self, nonfinite, "")
    source, revision = provenance()
    axes: _Record
    if isinstance(self, _core.StateBatch):
        basis = "homogeneous state, molar unless prefixed mass_"
        units = {name: unit for name, unit in _STATE_UNITS.items() if name in data}
        components, sites, columns = vars(self)["_axis_widths"]
        axes = dict(row=_indices(len(data["status"])), component=_indices(components),
                    site=_indices(sites), parameter_column=_indices(columns))
    elif isinstance(self, _core.FitResult):
        basis = "observation order including excluded rows, physical chart and dimensionless optimizer order"
        units = dict(predictions="observation unit", residuals="1", weighted_residuals="1", robust_weights="1",
                     physical="physical row unit", optimizer="1", covariance_optimizer="1",
                     covariance_physical="product of physical row units")
        axes = dict(observation=_indices(len(data["statuses"])), physical_parameter=_indices(len(data["physical"])),
                    optimizer_parameter=_indices(len(data["optimizer"])))
    else:
        basis = "absolute feed amounts, fluid phase fractions and component mole fractions"
        units = _POINT_UNITS | _PHASE_UNITS | dict(solid_amounts="mol", solid_affinity_decades="decade")
        if isinstance(self, _core.ContinuationResult):
            units.update(path_values="1", parameter_values="active parameter unit")
            axes = dict(point=_indices(len(data["states"])), phase=[_phase_ids(s) for s in data["states"]],
                        component=_indices(max(map(_component_count, data["states"]), default=0)),
                        active_parameter=_indices(_width(data["parameter_values"])))
        else:
            axes = dict(phase=_phase_ids(data), component=_indices(_component_count(data)),
                        solid=_indices(len(data["solid_amounts"])))
    data.update(kind=type(self).__name__, axes=axes, units=units, basis=basis, nonfinite=nonfinite,
                provenance=dict(version=__version__, source=str(source), revision=revision))
    return data


def to_json(self: _Result) -> str:
    """Encode the detached record as strict JSON, without NaN or Infinity literals."""
    return json.dumps(self.to_dict(), allow_nan=False, separators=(",", ":"))


def _optional(package: str) -> Any:
    try:
        return import_module(package)
    except ModuleNotFoundError as error:
        if error.name != package:
            raise
        raise ImportError(f"Install epcsaft[tables] to export results with {package}") from error


def to_numpy(self: _Result) -> _Record:
    """Return independent arrays keyed by field, with dimensions and other evidence in attrs.

    A continuation stores one row per accepted point and a second, ragged
    phase table indexed by point and phase label. Missing numbers are NaN.
    """
    np = _optional("numpy")
    data = self.to_dict()
    axes = data["axes"]
    dimensions: dict[str, tuple[str, ...]] = {}
    arrays: _Record = {}

    def add(name: str, values: Any, *dims: str, dtype: type | None = None) -> None:
        arrays[name] = np.asarray(values, dtype=float if dtype is None else dtype).reshape(tuple(len(axes[d]) for d in dims))
        dimensions[name] = dims

    if isinstance(self, _core.StateBatch):
        for name in data["units"]:
            array = self.array(name)
            dims: tuple[str, ...] = ("row",)
            if array.ndim == 2:
                axis = {"site_fractions": "site", "log_fugacity_parameter_derivative": "parameter_column"}.get(name, "component")
                dims += (axis,)
            arrays[name], dimensions[name] = array, dims
            del data[name]
        for name in ("status", "cause", "thermochemistry_status", "density_branch", "requested_density_branch",
                     "returned_density_branch", "density_branch_mismatch"):
            add(name, data.pop(name), "row", dtype=object)
        add("component_property_status", [row or [None] * len(axes["component"]) for row in data.pop("component_property_status")],
            "row", "component", dtype=object)
    elif isinstance(self, _core.FitResult):
        add("statuses", data.pop("statuses"), "observation", dtype=object)
        for name in ("predictions", "residuals", "weighted_residuals", "robust_weights"):
            if data[name]:
                add(name, data.pop(name), "observation")
        for chart in ("physical", "optimizer"):
            axis = f"{chart}_parameter"
            add(chart, data.pop(chart), axis)
            if data[f"{chart}_jacobian"]:
                add(f"{chart}_jacobian", data.pop(f"{chart}_jacobian"), "observation", axis)
            if data["covariance"][chart]:
                axes[f"{axis}_column"] = axes[axis]
                add(f"covariance_{chart}", data["covariance"][chart], axis, f"{axis}_column")
    elif isinstance(self, _core.EquilibriumResult):
        for name in _POINT_UNITS:
            if name != "feed_composition":
                add(name, data.pop(name))
        if data["feed_composition"]:
            add("feed_composition", data.pop("feed_composition"), "component")
        for name in _PHASE_UNITS:
            if data[name]:
                add(name, data.pop(name), "phase", *(("component",) if name == "mole_fractions" else ()))
        for name in ("solid_amounts", "solid_affinity_decades"):
            if data[name]:
                add(name, data.pop(name), "solid")
    else:
        states = data["states"]
        add("path_values", data.pop("path_values"), "point")
        if data["parameter_values"]:
            add("parameter_values", data.pop("parameter_values"), "point", "active_parameter")
        if data["conditions"]:
            add("condition_kind", [c["kind"] for c in data["conditions"]], "point", dtype=object)
            add("condition_component", [c["component"] for c in data["conditions"]], "point", dtype=int)
        for name in _POINT_UNITS:
            if name != "feed_composition":
                add(name, [s[name] for s in states], "point")
        if any(s["feed_composition"] for s in states):
            add("feed_composition", [s["feed_composition"] for s in states], "point", "component")
        phases = axes.pop("phase")
        axes["phase_sample"] = _indices(sum(map(len, phases)))
        add("phase_point", [i for i, labels in enumerate(phases) for _ in labels], "phase_sample", dtype=int)
        add("phase_label", [label for labels in phases for label in labels], "phase_sample", dtype=object)
        for name in _PHASE_UNITS:
            if any(s[name] for s in states):
                width = len(axes["component"]) if name == "mole_fractions" else 1
                values = [v for s, labels in zip(states, phases, strict=True) for v in (s[name] or [None] * (len(labels) * width))]
                add(name, values, "phase_sample", *(("component",) if name == "mole_fractions" else ()))
    data["dimensions"] = dimensions
    return dict(arrays, attrs=data)


def to_pandas(self: _Result) -> Any:
    """Return a DataFrame by row, observation, phase or point, with other axes and evidence in attrs."""
    pd = _optional("pandas")
    arrays = self.to_numpy()
    attrs = arrays.pop("attrs")
    primary = next(iter(attrs["axes"]))
    columns = {key: arrays.pop(key).tolist() for key, dims in attrs["dimensions"].items() if dims and dims[0] == primary}
    frame = pd.DataFrame(columns, index=pd.Index(attrs["axes"][primary], name=primary))
    frame.attrs = attrs | {name: values.tolist() for name, values in arrays.items()}
    return frame


def to_xarray(self: _Result) -> Any:
    """Return an xarray Dataset with named axes, unit attributes and retained diagnostics."""
    xr = _optional("xarray")
    arrays = self.to_numpy()
    attrs = arrays.pop("attrs")
    variables = {name: (attrs["dimensions"][name], values, {"units": attrs["units"][name]} if name in attrs["units"] else {})
                 for name, values in arrays.items()}
    return xr.Dataset(variables, coords=attrs["axes"], attrs=attrs)


def bind_results() -> None:
    for result in (_core.StateBatch, _core.EquilibriumResult, _core.ContinuationResult, _core.FitResult):
        for method in (to_dict, to_json, to_numpy, to_pandas, to_xarray):
            setattr(result, method.__name__, method)
