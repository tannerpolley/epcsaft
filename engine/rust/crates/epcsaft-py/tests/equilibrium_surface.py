"""Exercise the equilibrium API through an installed wheel, without the source tree."""

import ast
from concurrent.futures import ThreadPoolExecutor
import gc
import inspect
import math
from pathlib import Path
import sys
import unittest


FUNCTIONS = """pure_saturation_pressure pure_saturation_temperature pure_critical_temperature model_active_parameters
build_superancillary compare_equilibrium_quantity project_numerical_estimate equilibrium_numerical_estimates
property_asl_record property_asl_rows phase_margin_asl_record ionic_reference_asl_record solid_activities reaction_activities
reaction_affinity phase_transfer_driving_force salt_solute_molalities prepare_supplied_trials stability_grid
stability_measure cooling_onset stability_test stability_test_global stability_test_certified
trace_characteristic density_pathology_report solve_equilibrium_starts
continue_equilibrium boundary_actions solid_lcp solid_boundary_actions solved_state_difference solved_state_actions
solved_state_first_actions inventory_bounds equilibrium_asl_record linear_solver feed_inventory feed_composition
compile_problem sensitivity solve_equilibrium""".split()
PACKET = "feos-gross-sadowski-2001/1"


def methane():
    return ep.Pure.from_name("methane", packet=PACKET)


def vapor():
    return eq.Problem(T=300., P=1.e5, phases=[eq.Phase("V", kind="vapor")],
                      feed=eq.Amounts({"methane": 1.}))


class Equilibrium(unittest.TestCase):
    def test_open_and_compartment_surface(self):
        for name in ("Titrant", "HalfReaction", "OpenCondition", "Fugacity", "PartialPressure",
                     "WaterActivity", "PH", "Redox", "LoadingRatio", "condition"):
            self.assertIn(name, eq.__all__)
            self.assertTrue(hasattr(eq, name))
        for name in ("TitrantAmount", "ConditionValue", "PressureOffset", "ConfinedCharge",
                     "PotentialDifference", "PhasePressure", "PhaseVolume", "Loading"):
            kind = getattr(eq.SolvedStateObservableKind, name)
            observable = eq.SolvedStateObservable(kind, 0, 1 if name == "PotentialDifference" else None)
            self.assertEqual(observable.kind, kind)
        model = methane()
        result = eq.solve_equilibrium(model, vapor())
        value = eq.condition(model, result, eq.PartialPressure("V", "methane", 1.e5))
        self.assertIsInstance(value, core.ConditionEvaluation)
        self.assertAlmostEqual(value.actual, 1.e5, delta=1.e-5)
        self.assertAlmostEqual(value.residual, 0., delta=1.e-12)
        self.assertEqual(result.titrant_names, [])
        self.assertEqual(result.solved_feed_mol, [1.])

    def test_contract(self):
        stub = ast.parse(Path(core.__file__).with_name("_core.pyi").read_text(encoding="utf-8"))
        declared = [node for node in stub.body if isinstance(node, ast.FunctionDef) and node.name in FUNCTIONS]
        self.assertEqual({node.name for node in declared}, set(FUNCTIONS))
        # Both native numerical-estimate overloads share one union annotation.
        self.assertEqual(len(declared) + 1, 47)
        kinds = inspect.Parameter
        for name in FUNCTIONS:
            overloads = [node.args for node in declared if node.name == name]
            actual = [(p.name, p.kind) for p in inspect.signature(getattr(core, name)).parameters.values()]
            expected = [[(arg.arg, kind) for kind, args in (
                (kinds.POSITIONAL_ONLY, a.posonlyargs), (kinds.POSITIONAL_OR_KEYWORD, a.args),
                (kinds.KEYWORD_ONLY, a.kwonlyargs)) for arg in args] for a in overloads]
            self.assertIn(actual, expected, name)
            for variant in expected:
                self.assertEqual(variant, actual[:len(variant)], name)

    def test_slotted_declarations_and_records(self):
        import copy
        import dataclasses
        import pickle

        request = core.SpinodalDeclaration()
        request.mode_guess.append(1.)
        self.assertEqual(core.SpinodalDeclaration().mode_guess, [])
        self.assertFalse(hasattr(request, "__dict__"))
        with self.assertRaises(TypeError):
            core.SpinodalDeclaration(mode_guess=[])
        clone = copy.deepcopy(request)
        self.assertEqual(request, clone)
        self.assertIsNot(request.mode_guess, clone.mode_guess)

        record = core.CriticalRecord(1, cubic=4)
        self.assertEqual(record.eigenvalues, 1)
        self.assertIsNone(record.rank)
        self.assertIn("cubic=4", repr(record))
        self.assertEqual(dataclasses.replace(record, cubic=5), core.CriticalRecord(1, cubic=5))
        for duplicate in (copy.copy(record), copy.deepcopy(record), pickle.loads(pickle.dumps(record))):
            self.assertEqual(record, duplicate)
            self.assertEqual(hash(record), hash(duplicate))
        with self.assertRaises(AttributeError):
            record.rank = 2
        with self.assertRaises(AttributeError):
            del record.cubic
        with self.assertRaises(TypeError):
            core.CriticalRecord(1, eigenvalues=2)
        with self.assertRaises(TypeError):
            hash(core.CriticalRecord([]))

    def test_owned_declaration_and_threads(self):
        model = methane()
        state = model._model.state_at_pressure(300., 1.e5, [1.], ep.DensityBranch.Vapor)
        declaration = vapor()._native(model)
        phase, = declaration.phases
        phase.name = "changed"
        self.assertEqual(declaration.phases[0].name, "V")
        compiled = core.compile_problem(model._model, declaration, ["methane"])
        declaration.temperature.value = 200.
        different_temperature = core.compile_problem(model._model, declaration, [])
        positional = core.compile_problem(model._model, vapor()._native(model), [])
        del model, declaration
        gc.collect()
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(lambda _: compiled.solve(), range(8)))
        central = results[0]
        self.assertTrue(all(r.success and r.coordinates == central.coordinates for r in results))
        self.assertEqual(central.solver_status, "SUCCESS")
        self.assertEqual(central.constraint_multipliers, [-central.multipliers[0], 0.])
        self.assertEqual(central.declaration.temperature.value, 300.)
        self.assertAlmostEqual(central.molar_densities[0], state.molar_density)
        estimate, = central.numerical_estimates.densities
        self.assertTrue(estimate.available)
        self.assertGreater(estimate.absolute, 0.)
        observable = eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseMolarDensity, 0)
        direction = eq.SolvedStateActionDirection(0., 1., [0.], [])
        with self.assertRaises(AttributeError):
            direction.pressure_pa = 0.
        direction.solid_log_k = []
        batch, = eq.solved_state_first_actions(compiled, central, [observable], [direction])
        self.assertAlmostEqual(batch.results[0].action * state.pressure_density_derivative, 1.)
        # Continuation labels species by index. A changed fixed temperature still invalidates reuse.
        reused, = eq.solved_state_first_actions(positional, central, [observable], [direction])
        self.assertEqual(reused.results[0].action, batch.results[0].action)
        with self.assertRaises(ep.ParameterError):
            eq.solved_state_first_actions(different_temperature, central, [observable], [direction])
        bound, = eq.inventory_bounds(compiled, [0], True, 0.)
        self.assertEqual(bound.maximum, 1.)
        with self.assertRaises(AttributeError):
            bound.maximum = 0.

    def test_ideal_reaction(self):
        model = eq.IdealMoleFraction(["a", "b"], [0, 0])
        problem = eq.Problem(T=300., P=1.e5, phases=[eq.Phase("L", kind="liquid")],
                             feed=eq.Amounts({"a": 1., "b": 1.}),
                             reactions=[eq.Reaction({"a": -1., "b": 1.}, equilibrium_constant=2.)])
        result = eq.solve_equilibrium(model, problem)
        self.assertTrue(result.success, result.message)
        self.assertAlmostEqual(result.mole_fractions[1], 2. / 3.)
        activity, = eq.reaction_activities(model, result)
        self.assertAlmostEqual(activity.log_quotient, math.log(2.))

    def test_native_start_limits(self):
        model = methane()
        declaration = vapor()._native(model)
        # An invalid coordinate width refuses every seed independently of the optimizer.
        seeds = [eq.EquilibriumStart(coordinates=[1.])] * 4
        for count in (1, len(seeds)):
            limits = eq.EquilibriumWorkLimits(attempts=count)
            batch = core.solve_equilibrium_starts(model._model, declaration, seeds, limits)
            self.assertIsNone(batch.selected)
            self.assertEqual(sum(cause != "unattempted" for cause in batch.causes), count)
            self.assertEqual(batch.budget_exhausted, count < len(seeds))

    def test_saturation_inverse(self):
        model = methane()._model
        pressure = core.pure_saturation_pressure(model, 140., 1)
        self.assertTrue(pressure.available, pressure.message)
        self.assertGreater(pressure.liquid_density_mol_per_m3, pressure.vapor_density_mol_per_m3)
        temperature = core.pure_saturation_temperature(model, pressure.pressure_pa, 1)
        self.assertTrue(temperature.available, temperature.message)
        self.assertAlmostEqual(temperature.temperature_k, 140.)
        self.assertAlmostEqual(temperature.first_derivative * pressure.first_derivative, 1.)

    def test_equilibrium_wire(self):
        names = ["methane", "ethane"]
        parameters = ep.Parameters.from_packets(ep.installed_packet_root(), [(PACKET, names)],
                                                k_ij={tuple(names): 0.})
        model = ep.Mixture(parameters)
        problem = eq.Problem(T=200., P=1.e5, feed=eq.Amounts(dict.fromkeys(names, .5)),
                             phases=[eq.Phase(k, kind="liquid", support=names) for k in ("one", "two")])
        options = eq.Continuation(initial_step=.05, minimum_step=.001, max_steps=200, max_retries_per_step=5)

        def record(matrix):
            return eq.asl_record(model, problem, options, [0., 0.], matrix, [.5, .5], 1, .1)

        self.assertTrue(record([[1., 0.], [0., 1.]]).startswith("26:epcsaft.asl.equilibrium.v9,"))
        with self.assertRaises(ValueError):
            record([[1., 0.]])


if __name__ == "__main__":
    if sys.argv[1:2] == ["--verify"]:
        import epcsaft as ep
        from epcsaft import equilibrium as eq, _core as core
        unittest.main(argv=[__file__])
    else:
        from candidate_wheel import isolated
        isolated(Path(__file__))
