"""IDAES pressure properties (neutral, or charged aqueous liquid) and classified-root, neutral smooth VLE.

FTPx, LogBubbleDew and SmoothVLE own the process equations (Burgard et al.,
PSE 2018). EOS values and exact derivatives come from the native ASL adapter.
"""

from __future__ import annotations

from ctypes import byref
from pathlib import Path
from typing import Any
import warnings

from idaes.core import Anion, AqueousPhase, Cation, Component, LiquidPhase, Solvent, VaporPhase  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.eos.eos_base import EoSBase  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil import SmoothVLE  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil.bubble_dew import LogBubbleDew  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.phase_equil.forms import log_fugacity  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.state_definitions import FTPx  # type: ignore[import-untyped]
from pyomo.core.base.external import AMPLExternalFunction, _ARGLIST  # type: ignore[import-untyped]
from pyomo.environ import Var, check_optimal_termination, log, value, units as u  # type: ignore[import-untyped]

from . import _core
from . import pynumero as _pynumero  # noqa: F401 - initialize PyNumero ASL discovery for IDAES callers
from .eos import DensityBranch, PressureActionDirection, _branch, property_asl_record


def _phase_options(block: Any, phase: str) -> Any:
    return block.params.get_phase(phase).config.equation_of_state_options


def _phase_composition(block: Any, phase: str) -> dict[Any, Any]:
    return {j: block.mole_frac_phase_comp[phase, j] for j in block.component_list}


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


class PressureProperties(EoSBase):  # type: ignore[misc]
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
            values = phase.config.equation_of_state_options["model"]._model.active_parameter_values
            b.epcsaft_active_parameter = Var(range(len(values)), initialize=values, units=u.dimensionless)
            b.epcsaft_active_parameter.fix()

    @staticmethod
    def common(b: Any, phase: Any) -> None:
        options = phase.config.equation_of_state_options
        if b.component("_pressure_property") is None:
            reals = len(b.component_list) + len(b.params.epcsaft_active_parameter)  # weights, then parameters
            for name, unit in (
                ("_pressure_property", u.dimensionless),
                ("_density_property", u.mol / u.m**3),
                ("_enthalpy_property", u.J / u.mol),
            ):
                b.add_component(
                    name,
                    PropertyExternalFunction(
                        library=options["library"],
                        function="epcsaft_pressure_property",
                        units=unit,
                        arg_units=[u.K, u.Pa, *[u.dimensionless] * reals, None, None, None],
                    ),
                )

    @staticmethod
    def calculate_scaling_factors(b: Any, phase: Any) -> None:
        """Use generic-state scaling; log-fugacity equations have unit scale."""

    @staticmethod
    def _at(b: Any, p: str, row: int, T: Any, P: Any, x: Any, strict: bool) -> Any:
        phase = b.params.get_phase(p)
        options = phase.config.equation_of_state_options
        rows = options["rows"]
        function = (
            b._density_property if row == rows["density"] else
            b._enthalpy_property if row == rows["molar_enthalpy"] else b._pressure_property
        )
        return function(
            T,
            P,
            *[x[j] for j in options["model"].component_ids],
            *b.params.epcsaft_active_parameter.values(),
            options["equilibrium_record" if strict else "record"],
            str(row),
            "0" if phase.is_liquid_phase() else "1",
        )

    @staticmethod
    def _bulk_row(b: Any, p: str, name: str) -> Any:
        row = _phase_options(b, p)["rows"][name]
        return PressureProperties._at(b, p, row, b.temperature, b.pressure, _phase_composition(b, p), False)

    @staticmethod
    def dens_mol_phase(b: Any, p: str) -> Any:
        return PressureProperties._bulk_row(b, p, "density")

    @staticmethod
    def enth_mol_phase(b: Any, p: str) -> Any:
        return PressureProperties._bulk_row(b, p, "molar_enthalpy")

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
        x = {k: composition[k] if saturated else composition[pp, k] for k in b.component_list}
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
    is applied. Generic initialization requiring pure saturation correlations
    is unavailable; supply state starts.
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
    if len(phases) == 2:
        config.update(
            phases_in_equilibrium=[pair], phase_equilibrium_state={pair: SmoothVLE}, bubble_dew_method=LogBubbleDew
        )
    return config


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
    model = pobj.config.equation_of_state_options["model"]
    T, P = value(state.temperature), value(state.pressure)
    x = [value(state.mole_frac_phase_comp[phase, j]) for j in model.component_ids]
    theta = [value(v) for v in state.params.epcsaft_active_parameter.values()]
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
