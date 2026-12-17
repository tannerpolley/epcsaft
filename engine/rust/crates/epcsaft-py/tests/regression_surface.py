"""Installed regression declarations, analytic log targets and interrupt ownership."""

import ast
from concurrent.futures import ThreadPoolExecutor
import inspect
import os
from pathlib import Path
import signal
import sys
from threading import Event, Thread
import unittest


def example():
    from epcsaft import Mixture, equilibrium as eq, regression as reg

    model = Mixture.from_names(
        ["methane", "ethane"],
        packet="feos-gross-sadowski-2001/1",
        k_ij={("methane", "ethane"): 0.0},
    )
    p = model.parameters
    problem = eq.Problem(
        T=300.0,
        P=1e5,
        phases=[eq.Phase("V", kind="vapor")],
        feed=eq.Amounts({"methane": 0.5, "ethane": 0.5}),
        reactions=[
            eq.Reaction(
                {"methane": -1.0, "ethane": 1.0}, name="law", equilibrium_constant=1.0
            )
        ],
    )
    row = reg.observation(
        p, "pressure", problem, observed=1.0, form="difference", scale=1.0
    )
    row.kind, row.reaction = reg.ObservationKind.LogEquilibriumConstant, "law"
    c = reg.reaction_coordinate("law", "a", origin=0.0, scale=2.0, bounds=(-10.0, 10.0))
    controls = reg.FitControls(
        maximum_iterations=100, maximum_elapsed_time_seconds=30.0, workers=2
    )
    return p, [c], [row], controls


class Regression(unittest.TestCase):
    def test_contract(self):
        import epcsaft
        from epcsaft import _core as core, regression

        self.assertTrue(Path(core.__file__).resolve().is_relative_to(sys.prefix))
        self.assertEqual(core.__backend__, "rust-candidate")
        self.assertTrue(all(hasattr(regression, key) for key in regression.__all__))
        stub = ast.parse(Path(epcsaft.__file__).with_name("_core.pyi").read_text())
        nodes = [n for n in stub.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))]
        self.assertEqual({n.name for n in nodes}.difference(dir(core)), set())
        names = [n.name for n in nodes]
        declarations = nodes[
            names.index("ObservationKind") : names.index("EquilibriumStart")
        ]
        declarations.extend(
            n
            for n in nodes
            if n.name
            in {
                "reaction_log10_reciprocal",
                "AffineLoading",
                "SaturationOperand",
                "SaturationCandidate",
                "SaturationComparison",
                "SaturationNode",
                "SaturationSearch",
                "StabilityTransition",
            }
        )
        counts = [0, 0]
        for node in declarations:
            actual = getattr(core, node.name)
            if isinstance(node, ast.ClassDef):
                counts[0] += 1
                fields = {
                    n.target.id for n in node.body if isinstance(n, ast.AnnAssign)
                }
                fields.update(
                    n.name for n in node.body if isinstance(n, ast.FunctionDef)
                )
                self.assertFalse(
                    fields.difference(dir(actual)),
                    (node.name, fields.difference(dir(actual))),
                )
            else:
                counts[1] += 1
                sig = inspect.signature(actual)
                self.assertEqual(
                    list(sig.parameters),
                    [a.arg for a in node.args.args + node.args.kwonlyargs],
                    node.name,
                )
                self.assertEqual(
                    [
                        p.name
                        for p in sig.parameters.values()
                        if p.kind == p.KEYWORD_ONLY
                    ],
                    [a.arg for a in node.args.kwonlyargs],
                    node.name,
                )
        self.assertEqual(counts, [75, 19])
        self.assertEqual(core.ObservationKind.Density.value, 6)
        self.assertEqual(core.ObservationKind.Stability.value, 22)
        self.assertEqual(core.ObservationStatus.Available.value, 1)
        print(
            f"{counts[0]} regression classes, {counts[1]} functions, {len(set(names))} total stub symbols"
        )

    def test_design_prediction_set(self):
        from epcsaft import regression as reg

        p, cs, rows, controls = example()
        candidates = [reg.DesignCandidate(rows[0])]
        def score(predictions):
            return reg.score_design(
                p, cs, rows, point=[0.0], candidates=candidates,
                prediction_set=predictions, controls=controls,
            )

        implicit, empty, explicit = score(None), score([]), score(candidates)
        self.assertEqual(implicit.predictions, [])
        self.assertEqual(empty.predictions, [])
        self.assertEqual(len(explicit.predictions), 1)
        self.assertAlmostEqual(implicit.g, 1.0)
        self.assertEqual(implicit.g, explicit.g)
        self.assertIsNone(empty.g)

    def test_observations_at_law_without_phases(self):
        from epcsaft import _core

        p, cs, rows, _ = example()
        row = rows[0]
        row.problem.phases = []
        row.temperature = 300.0
        result, = _core.observations_at(p._native, cs, [0.25], [], rows, [0.1])
        law, = result.problem.reactions
        self.assertIsNone(law.equilibrium_constant)
        self.assertEqual(law.correlation.a, 0.5)
        self.assertAlmostEqual(result.observed, 0.4)
        self.assertEqual(row.problem.reactions[0].equilibrium_constant, 1.0)

    def test_rejected_loading_start_retains_equilibrium_result(self):
        from epcsaft import Mixture, _core, equilibrium as eq, regression as reg

        p, *_ = example()
        feed = eq.Amounts({"methane": 0.5, "ethane": 0.5})
        liquid = eq.Phase("L", kind="liquid")
        vapor = eq.Phase("V", kind="vapor", amount=eq.Pinned(0.0))
        initial = eq.Problem(
            T=180.0, P=1e5, phases=[liquid],
            feed=eq.Amounts({"methane": 0.25, "ethane": 0.5}),
        )
        bubble = eq.Problem(T=180.0, P=eq.Free(1e5), phases=[liquid, vapor], feed=feed)
        row = reg.saturation_capped_addition_enthalpy(
            p, initial, bubble, {"methane": 1.0}, basis_amount=1.0, loading_cap=0.4,
            loading_bounds=(0.1, 0.4), loading_grid=[0.1, 0.4], T=180.0, P=1e5,
            phase="liquid", observed=0.0, form="difference", scale=1.0,
        )
        result = reg.predict(Mixture(p), row, work_limits=eq.EquilibriumWorkLimits(iterations=1))
        rejected = result.saturation.rejected_starts[0]
        self.assertIsInstance(rejected.state, _core.EquilibriumResult)
        self.assertFalse(rejected.state.success)
        self.assertFalse(rejected.state.requested_tolerance_met)
        self.assertEqual(rejected.state.iterations, 1)

    def test_nested_law_start(self):
        from epcsaft import regression as reg

        p, cs, rows, _ = example()
        outer = reg.Observation()
        outer.kind = reg.ObservationKind.LogLinear
        outer.log_terms = [(1.0, rows[0])]
        cs[0].origin = -1.0
        self.assertEqual(reg.CoordinateSet(cs).start(p._native, [outer]), [0.5])

    def test_owned_chebyshev_targets(self):
        from epcsaft import Parameters, _core, regression as reg
        from epcsaft.parameters import document_mapping

        p, *_ = example()
        doc = document_mapping(p)
        pair = doc["pairs"][0]["coefficients"][0]
        pair.pop("value")
        units = ["dimensionless", "1 / kelvin", "1 / kelvin ** 2", "1 / kelvin ** 3", "kelvin"]
        coefficients = [
            {"identity": f"k{i}", "value": {"magnitude": 0.0, "unit": unit}}
            for i, unit in enumerate(units)
        ]
        pair["temperature_law"] = {
            "form": "polynomial-plus-reciprocal-temperature",
            "reference_temperature": {"magnitude": 300.0, "unit": "kelvin"},
            "terms": [{"power": i, "coefficient": c} for i, c in enumerate(coefficients[:4])],
            "reciprocal_temperature_slope": coefficients[4],
        }
        p = Parameters.from_mapping(doc)
        targets = reg.chebyshev_reciprocal_map(
            p, [f"k{i}" for i in range(5)], center=300.0, half_width=50.0,
            reference=300.0, terms=[0, 1],
        ).targets
        def block(items):
            return _core.chebyshev_reciprocal_map(p._native, items, 300.0, 50.0, 300.0, [0, 1])

        copied, consumed = block(targets), block(iter(targets))
        targets.clear()
        for value in (copied, consumed):
            self.assertEqual([t.indices for t in value.targets], [[i] for i in range(5)])

    def test_owned_log_target(self):
        from epcsaft import regression as reg

        p, cs, rows, controls = example()
        target = reg.log_target_evaluator(p, cs, rows, controls=controls)
        rows[0].observed = 100.0
        cs[0].scale = 1.0
        del p, cs, rows, controls
        result = target([0.25])
        self.assertEqual(result.log_target, -0.125)
        self.assertEqual(result.gradient, [1.0])
        self.assertEqual(result.base_gradient, [0.5])
        self.assertEqual(result.column_roles, [reg.TargetColumnRole.Coordinate])
        self.assertEqual(target([10.0]).outcome, reg.DesignStatus.OutsideBounds)

    def test_fit_dispatch_and_charts(self):
        from epcsaft import regression as reg

        p, cs, rows, controls = example()
        self.assertEqual(reg.Observation().kind, reg.ObservationKind.Density)
        self.assertEqual(reg.Coordinate().scale, 1.0)
        single = reg.fit(p, cs, rows, controls=controls)
        left, right = reg.fit(p, cs, rows, controls=controls, starts=[[-0.5], [0.75]])
        del p, cs, rows, controls
        for fit in (single, left, right):
            self.assertTrue(fit.usable, fit.message)
            self.assertEqual(fit.covariance.rank, 1)
            self.assertAlmostEqual(fit.physical[0], 1.0)
            self.assertAlmostEqual(fit.optimizer[0], 0.5)
            self.assertEqual(fit.optimizer_jacobian, [2.0])
            self.assertEqual(fit.physical_jacobian, [1.0])

    def test_concurrent_callers(self):
        from epcsaft import regression as reg

        p, cs, rows, controls = example()

        def fit(_):
            return reg.fit(p, cs, rows, controls=controls).physical

        with ThreadPoolExecutor(2) as pool:
            for physical in pool.map(fit, range(4)):
                self.assertAlmostEqual(physical[0], 1.0)

    def test_fit_keyboard_interrupt(self):
        from epcsaft import regression as reg

        p, cs, rows, controls = example()
        self._interrupt(
            lambda: reg.fit(p, cs, rows * 256, controls=controls),
            signal.default_int_handler,
            KeyboardInterrupt,
        )
        self.assertTrue(reg.fit(p, cs, rows, controls=controls).usable)

    def test_global_interrupt_and_reentry(self):
        from epcsaft import regression as reg

        p, cs, rows, controls = example()
        search = reg.GlobalFitControls(
            reg.GlobalSampler.Sobol, 100000, 42, None, 2, 0.0, 100001, 100, 30.0
        )
        sentinel = RuntimeError("signal callback")

        def interrupt(signum, frame):
            # Reenter the native binding on the caller thread before unwinding the outer invocation.
            self.assertEqual(reg.bootstrap_multiplicities(1, 1, 42), [[1]])
            raise sentinel

        caught = self._interrupt(
            lambda: reg.global_fit(p, cs, rows, fit_controls=controls, controls=search),
            interrupt,
            RuntimeError,
        )
        self.assertIs(caught, sentinel)
        self.assertTrue(reg.fit(p, cs, rows, controls=controls).usable)

    def _interrupt(self, invoke, handler, error):
        original = signal.getsignal(signal.SIGINT)
        ready = Event()

        def signal_worker():
            ready.wait()
            os.kill(os.getpid(), signal.SIGINT)

        worker = Thread(target=signal_worker)
        worker.start()
        switch = sys.getswitchinterval()
        try:
            signal.signal(signal.SIGINT, handler)
            # Only py.detach should let the sender run during this call.
            sys.setswitchinterval(60.0)
            with self.assertRaises(error) as caught:
                ready.set()
                invoke()
            return caught.exception
        finally:
            sys.setswitchinterval(switch)
            worker.join()
            signal.signal(signal.SIGINT, original)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--verify"]:
        unittest.main(argv=sys.argv[:1], verbosity=2)
    else:
        from candidate_wheel import isolated

        isolated(Path(__file__))
