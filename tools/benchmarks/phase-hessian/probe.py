"""Inputs and result collection for the #360 B native phase-Hessian probe."""

import argparse
import json
import os
import sys
from contextlib import nullcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "validation"))
sys.path.insert(
    0, str(ROOT / "validation/benchmarks/2026-cross-code-time-profile/scripts")
)

import epcsaft
from case_driver import call_factory, finite
from epcsaft import _core


def setup(case):
    if case in {"ionic", "mea"}:
        sys.path[:0] = [
            str(ROOT / f"engine/tests/cases/{family}/scripts")
            for family in ("tpd-phase-discovery", "khudaida-idaes-settler")
        ]
        from baseline import declared_cases

        key = {"ionic": "case-6/figure-2-point-7", "mea": "case-7/flash-5918.5286-Pa"}[
            case
        ]
        _, model, problem = next(row for row in declared_cases() if row[0] == key)
        native = problem._native(model)
        return (
            model,
            problem.T,
            lambda: _core.solve_equilibrium(model._model, native, None),
        )
    q, invoke, model, _, _ = call_factory("Engine", case)
    return model, q["T"], invoke


def phases(case, result):
    if case in {"ionic", "mea"}:
        count = len(result.mole_fractions) // result.phase_count
        return [
            {"rho": rho, "x": result.mole_fractions[i * count : (i + 1) * count]}
            for i, rho in enumerate(result.molar_densities)
        ]
    return result["phases"][:1] if case == "C2-bubble" else result["phases"]


def extract(result):
    if isinstance(result, dict):
        return result
    return {
        k: getattr(result, k)
        for k in (
            "temperature",
            "pressure",
            "amounts",
            "mole_fractions",
            "molar_densities",
            "iterations",
            "evaluations",
            "hessian_calls",
            "success",
            "requested_tolerance_met",
            "residuals",
            "classified_residuals",
            "message",
        )
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case")
    parser.add_argument(
        "mode", choices=("bits", "counts", "trace", "stat", "price", "verify")
    )
    parser.add_argument("output", type=Path)
    parser.add_argument("--calls", type=int, default=160)
    args = parser.parse_args()
    model, temperature, invoke = setup(args.case)
    if args.mode in {"verify", "price"}:
        baseline = json.loads(
            (args.output.parent / f"base-{args.case}.bits.json").read_text()
        )
        out = {
            "case": args.case,
            "temperature": temperature,
            "version": epcsaft.provenance(),
            "phases": [],
        }
        for phase in baseline["phases"]:
            point = (temperature, 1 / phase["rho"], phase["x"])
            try:
                if args.mode == "verify":
                    record = phase["probe"][1]
                    checks = _core.phase_hessian_verify(
                        model._model,
                        *point,
                        record["gradient"]["value"],
                        record["gradient"]["gradient"],
                        record["completion"]["hessian"],
                        record["direct"]["hessian"],
                    )
                else:
                    checks = _core.phase_hessian_price(model._model, *point)
            except (RuntimeError, ValueError) as error:
                checks = {"error": str(error)}
            out["phases"].append(
                {"rho": phase["rho"], "x": phase["x"], "probe": checks}
            )
        args.output.write_text(
            json.dumps(finite(out), indent=2, allow_nan=False) + "\n"
        )
        return
    for _ in range(12):
        result = invoke()
    model.reset_counters()
    out = {
        "case": args.case,
        "temperature": temperature,
        "version": epcsaft.provenance(),
    }
    if args.mode == "bits":
        out["phases"] = []
        for phase in phases(args.case, result):
            point = (temperature, 1 / phase["rho"], phase["x"])
            out["phases"].append(
                dict(phase, probe=_core.phase_hessian_bits(model._model, *point))
            )
    elif args.mode == "stat":
        directory = args.output.parent
        with (
            (directory / "ctl").open("w", buffering=1) as ctl,
            (directory / "ack").open() as ack,
        ):
            ctl.write("enable\n")
            assert ack.readline().strip("\0\n") == "ack"
            for _ in range(args.calls):
                result = invoke()
            ctl.write("disable\n")
            assert ack.readline().strip("\0\n") == "ack"
        out["calls"] = args.calls
    else:
        with Path(os.environ["EPCSAFT_PHASE_HESSIAN_ROWS"]).open("a") as rows:
            rows.write("BEGIN\n")
        with epcsaft.trace() if args.mode == "trace" else nullcontext():
            result = invoke()
    out["result"] = extract(result)
    counters = model.counters()
    out["counters"] = {
        k: getattr(counters, k)
        for k in ("recordings", "forward", "reverse", "hessian_calls")
    }
    args.output.write_text(json.dumps(finite(out), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
