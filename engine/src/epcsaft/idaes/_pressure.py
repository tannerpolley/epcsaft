from __future__ import annotations

from ctypes import byref
from pathlib import Path
from typing import Any
import warnings

from idaes.models.properties.modular_properties.eos.eos_base import EoSBase  # type: ignore[import-untyped]
from pyomo.core.base.external import AMPLExternalFunction, _ARGLIST  # type: ignore[import-untyped]
from pyomo.environ import Var, check_optimal_termination, log, value, units as u  # type: ignore[import-untyped]

from .. import _core
from .. import pynumero as _pynumero  # noqa: F401 - initialize PyNumero ASL discovery for IDAES callers
from ..eos import DensityBranch, PressureActionDirection, _branch
from ._calorics import CaloricProperties


def _phase_options(block: Any, phase: str) -> Any:
    return block.params.get_phase(phase).config.equation_of_state_options


def _phase_composition(block: Any, phase: str) -> dict[Any, Any]:
    return {j: block.mole_frac_phase_comp[phase, j] for j in _phase_options(block, phase)["model"].component_ids}


class PropertyExternalFunction(AMPLExternalFunction):  # type: ignore[misc]
    """Read the native ASL error that Pyomo 6.10.1 leaves unchecked."""

    def _evaluate(self, args: Any, fixed: Any, fgh: int) -> Any:
        if self._so is None:
            self.load_library()
        arguments = _ARGLIST(args, fgh, fixed)
        result = self._known_functions[self._function][0](byref(arguments))
        if arguments.Errmsg:
            message = arguments.Errmsg.decode()
            if message[:1] in ("'", '"'):
                message = message[1:]
            raise RuntimeError(message)
        n = len(args)
        gradient = [float("nan")] * n if fgh >= 1 else None
        hessian = [float("nan")] * (n * (n + 1) // 2) if fgh >= 2 else None
        for j in range(n):
            rj = arguments.at[j]
            if rj < 0:
                continue
            if gradient is not None:
                gradient[j] = arguments.derivs[rj]
            if hessian is not None:
                for i in range(j + 1):
                    ri = arguments.at[i]
                    if ri >= 0:
                        hessian[i + j * (j + 1) // 2] = arguments.hes[ri + rj * (rj + 1) // 2]
        return result, gradient, hessian


def asl_library() -> Path:
    """Locate the adapter belonging to the loaded Engine extension."""
    folder = Path(_core.__file__).resolve().parent
    for name in ("libepcsaft_asl.so", "libepcsaft_asl.dylib", "epcsaft_asl.dll"):
        if (folder / name).is_file():
            return folder / name
    raise FileNotFoundError(f"ASL property library missing beside {_core.__file__}")


class PressureProperties(CaloricProperties, EoSBase):  # type: ignore[misc]
    """Generic-property EOS methods supplied by native pressure actions; weights and rows follow record order."""

    electrolyte_support = True

    @staticmethod
    def build_parameters(phase: Any) -> None:
        """Declare the record's active EOS parameters, fixed at the native values; unfix them to estimate.

        ``epcsaft_active_parameter[k]`` follows the record's active order. Pyomo sees it dimensionless; its value
        carries the native unit of its family (k_ij and l_ij -, eps/k K, sigma Angstrom, dielectric volume m3/mol).
        """
        b = phase.parent_block()
        if b.component("epcsaft_active_parameter") is None:
            values = phase.config.equation_of_state_options["parent_model"].active_parameter_values
            b.epcsaft_active_parameter = Var(range(len(values)), initialize=values, units=u.dimensionless)
            b.epcsaft_active_parameter.fix()

    @staticmethod
    def common(b: Any, phase: Any) -> None:
        options = phase.config.equation_of_state_options
        if b.component(f"_pressure_property_{phase.local_name}") is None:
            reals = len(options["model"].component_ids) + len(options["active_columns"])  # weights, then parameters
            for name, callback, unit in (
                ("_pressure_property", "epcsaft_pressure_property", u.dimensionless),
                ("_density_property", "epcsaft_pressure_property", u.mol / u.m**3),
                ("_enthalpy_property", "epcsaft_pressure_property", u.J / u.mol),
                ("_caloric_property", "epcsaft_pressure_caloric", u.J / (u.mol * u.K)),
                ("_gibbs_property", "epcsaft_pressure_caloric", u.J / u.mol),
                *((f"_{key}_property", "epcsaft_pressure_property", unit)
                  for key, unit in (("viscosity", u.Pa * u.s), ("thermal_conductivity", u.W / (u.m * u.K)),
                                    ("self_diffusion", u.m**2 / u.s)) if key in options["rows"]),
                *((f"_{key}_property", "epcsaft_pressure_property", u.m**2 / u.s)
                  for key in options["rows"] if key.startswith(("self_diffusion:", "maxwell_stefan_diffusion:"))),
            ):
                b.add_component(
                    f"{name}_{phase.local_name}",
                    PropertyExternalFunction(
                        library=options["library"],
                        function=callback,
                        units=unit,
                        arg_units=[u.K, u.Pa, *[u.dimensionless] * reals, None, None, None],
                    ),
                )

    @staticmethod
    def calculate_scaling_factors(b: Any, phase: Any) -> None:
        """Use generic-state scaling; log-fugacity equations have unit scale."""

    @staticmethod
    def _at(b: Any, p: str, row: int, T: Any, P: Any, x: Any, strict: bool, function: Any = None) -> Any:
        phase = b.params.get_phase(p)
        options = phase.config.equation_of_state_options
        if function is None:
            rows = options["rows"]
            name = "density" if row == rows["density"] else "enthalpy" if row == rows["molar_enthalpy"] else "pressure"
            function = b.component(f"_{name}_property_{p}")
        return function(
            T,
            P,
            *[x[j] for j in options["model"].component_ids],
            *(b.params.epcsaft_active_parameter[k] for k in options["active_columns"]),
            options["equilibrium_record" if strict else "record"],
            str(row),
            "0" if phase.is_liquid_phase() else "1",
        )

    @staticmethod
    def _bulk_row(b: Any, p: str, row: int, function: Any = None) -> Any:
        return PressureProperties._at(b, p, row, b.temperature, b.pressure, _phase_composition(b, p), False, function)

    @staticmethod
    def _transport(b: Any, p: str, key: str) -> Any:
        rows = _phase_options(b, p)["rows"]
        if key not in rows:
            raise ValueError(f"{p} has no declared {key} row")
        return PressureProperties._bulk_row(b, p, rows[key], b.component(f"_{key}_property_{p}"))

    @staticmethod
    def visc_d_phase(b: Any, p: str) -> Any:
        return PressureProperties._transport(b, p, "viscosity")

    @staticmethod
    def therm_cond_phase(b: Any, p: str) -> Any:
        return PressureProperties._transport(b, p, "thermal_conductivity")

    class diffus_phase_comp:
        @staticmethod
        def return_expression(b: Any, p: str, j: str, T: Any) -> Any:
            options = _phase_options(b, p)
            ids = tuple(options["model"].component_ids)
            key = "self_diffusion" if ids == (j,) else f"self_diffusion:{ids.index(j)}"
            if key not in options["rows"]:
                raise ValueError(f"{p} has no self-diffusion row for {j}")
            return PressureProperties._at(b, p, options["rows"][key], T, b.pressure,
                                          _phase_composition(b, p), False, b.component(f"_{key}_property_{p}"))

    @staticmethod
    def maxwell_stefan_diffusion(b: Any, p: str, i: str, j: str) -> Any:
        """Return the reciprocal pair coefficient in m²/s."""
        ids = tuple(_phase_options(b, p)["model"].component_ids)
        a, z = sorted((ids.index(i), ids.index(j)))
        return PressureProperties._transport(b, p, f"maxwell_stefan_diffusion:{a}:{z}")

    @staticmethod
    def dens_mol_phase(b: Any, p: str) -> Any:
        return PressureProperties._bulk_row(b, p, _phase_options(b, p)["rows"]["density"])

    @staticmethod
    def enth_mol_phase(b: Any, p: str) -> Any:
        return PressureProperties._bulk_row(b, p, _phase_options(b, p)["rows"]["molar_enthalpy"])

    @staticmethod
    def _log_fugacity(b: Any, p: str, j: str, T: Any, P: Any, x: Any) -> Any:
        options = _phase_options(b, p)
        row = options["rows"]["first_ln_fugacity_coefficient"] + options["model"].component_ids.index(j)
        return log(x[j]) + log(P / b.params.pressure_ref) + PressureProperties._at(b, p, row, T, P, x, True)

    @staticmethod
    def log_fug_phase_comp_eq(b: Any, p: str, j: str, pp: Any) -> Any:
        return PressureProperties._log_fugacity(b, p, j, b._teq[pp], b.pressure, _phase_composition(b, p))

    @staticmethod
    def _boundary(b: Any, p: str, j: str, pp: Any, kind: str) -> Any:
        phase = b.params.get_phase(p)
        bubble = kind.endswith("bub")
        saturated = phase.is_liquid_phase() if bubble else phase.is_vapor_phase()
        composition = b.mole_frac_comp if saturated else b.component("_mole_frac_" + kind)
        x = {k: composition[k] if saturated else composition[pp, k] for k in _phase_options(b, p)["model"].component_ids}
        suffix = "bubble" if bubble else "dew"
        T = b.component(f"temperature_{suffix}")[pp] if kind.startswith("t") else b.temperature
        P = b.component(f"pressure_{suffix}")[pp] if kind.startswith("p") else b.pressure
        return PressureProperties._log_fugacity(b, p, j, T, P, x)

    @staticmethod
    def log_fug_phase_comp_Tbub(b: Any, p: str, j: str, pp: Any) -> Any:
        return PressureProperties._boundary(b, p, j, pp, "tbub")

    @staticmethod
    def log_fug_phase_comp_Tdew(b: Any, p: str, j: str, pp: Any) -> Any:
        return PressureProperties._boundary(b, p, j, pp, "tdew")

    @staticmethod
    def log_fug_phase_comp_Pbub(b: Any, p: str, j: str, pp: Any) -> Any:
        return PressureProperties._boundary(b, p, j, pp, "pbub")

    @staticmethod
    def log_fug_phase_comp_Pdew(b: Any, p: str, j: str, pp: Any) -> Any:
        return PressureProperties._boundary(b, p, j, pp, "pdew")


def solid_saturation(state: Any, phase: str, s: int) -> Any:
    """sum_i nu_i (ln x_i + ln phi_i) - l_s of declared solid s: ln 10 times its saturation index, zero when present.

    l_s(T, P; theta) is the record's solid row: ln K on the 1 mol/m3 density basis at the source pressure plus
    V_s (P - P0)/RT, minus sum(nu) ln(P/(RT rho0)). The flowsheet owns the solid amount and its presence.
    """
    options = _phase_options(state, phase)
    ids, x = options["model"].component_ids, _phase_composition(state, phase)

    def row(r: int) -> Any:
        return PressureProperties._at(state, phase, r, state.temperature, state.pressure, x, True)

    nu = options["solids"][s].formula
    rows = options["rows"]
    first = rows["first_ln_fugacity_coefficient"]
    return sum(v * (log(x[j]) + row(first + ids.index(j))) for j, v in nu.items() if v) - row(rows["first_solid"] + s)


def check_state(state: Any, phase: str) -> Any:
    """Read native endpoint diagnostics; warn when the single root has no classified side."""
    pobj = state.params.get_phase(phase)
    options = pobj.config.equation_of_state_options
    model = options["model"]
    T, P = value(state.temperature), value(state.pressure)
    x = [value(state.mole_frac_phase_comp[phase, j]) for j in model.component_ids]
    theta = [value(state.params.epcsaft_active_parameter[k]) for k in options["active_columns"]]
    return check_endpoint(model, phase, T, P, x, theta, _phase=pobj)


def check_endpoint(model: Any, phase: str, T: float, P: float, x: Any, theta: Any, *, _phase: Any = None) -> Any:
    """Audit the density branch at T (K), P (Pa), mole fractions x and active parameter values theta.

    Compositions follow model.component_ids and theta follows the model's active parameter order.
    The legacy state wrapper supplies its phase object to preserve the declared phase type and warning location.
    """
    batch = model._model.pressure_actions(
        T, P, mole_fractions=x,
        branch=_branch(phase),
        observables=[],
        directions=[PressureActionDirection(composition=[0.0] * len(model.component_ids))],
        active_parameter_values=theta,
    )
    if batch.molar_density is None:
        raise RuntimeError(batch.density_message)
    diagnostics = batch.diagnostics
    if diagnostics.returned_branch == DensityBranch.Unspecified:
        warnings.warn(
            f"Requested {phase}; returned branch Unspecified; stable_root_count={diagnostics.stable_root_count}; "
            "phase identity is not established by the finite search",
            RuntimeWarning,
            stacklevel=2 if _phase is None else 3,
        )
    elif diagnostics.returned_branch != _branch(phase if _phase is None else "liquid" if _phase.is_liquid_phase() else "vapor"):
        raise RuntimeError(f"branch_mismatch: requested {phase}, returned {diagnostics.returned_branch}")
    return batch


def solve_with_diagnostics(
    solver: Any, model: Any, *, logfile: Path, endpoints: tuple[tuple[Any, str], ...] | None = None
) -> Any:
    """Keep subprocess diagnostics in a caller-owned log and surface failure in Python."""
    logfile = Path(logfile).resolve()
    logfile.parent.mkdir(parents=True, exist_ok=True)
    solver._log = ""
    try:
        result = solver.solve(model, logfile=str(logfile), symbolic_solver_labels=True)
        if not check_optimal_termination(result):
            raise RuntimeError(str(result.solver))
    except Exception as error:
        if solver._log:
            logfile.write_text(solver._log, encoding="utf-8")
        messages = (
            [line for line in logfile.read_text(encoding="utf-8").splitlines() if "epcsaft_property:" in line]
            if logfile.exists()
            else []
        )
        raise RuntimeError(f"{error}; ASL diagnostics: {'; '.join(messages)}; solver log: {logfile}") from error
    for state, phase in endpoints or ():
        check_state(state, phase)
    return result
