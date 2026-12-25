"""Verify the installed Python boundary and checked source projections."""

import ast
from concurrent.futures import ThreadPoolExecutor
from importlib.util import find_spec
from inspect import Parameter, signature
from pathlib import Path
import sys
import unittest


class Boundary(unittest.TestCase):
    def test_projection(self):
        import epcsaft as ep

        self.assertEqual(core.__backend__, "rust")
        self.assertTrue(Path(ep.__file__).is_relative_to(sys.prefix))
        self.assertTrue(ep.installed_packet_root().is_dir())
        for name in ("regression", "capeopen"):
            self.assertIsNotNone(find_spec(f"epcsaft.{name}"))
        for name in ("Superancillary", "DensityPathologyReport", "StatePoint"):
            self.assertTrue(hasattr(ep, name))
        for name in ep.__all__:
            self.assertTrue(hasattr(ep, name), name)
        stub = Path(ep.__file__).with_name("_core.pyi")
        names = {n.name for n in ast.parse(stub.read_text(encoding="utf-8")).body if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
        self.assertEqual(names.difference(dir(core)), set())
        self.assertIn("FitResult", names)
        self.assertTrue({"EquilibriumProblem", "Superancillary", "ContinuationResult"} <= names)
        for name in ("AmountKind", "AmountSpec", "SolidSpec", "SpeciesReference", "ReferenceSourceBasis",
                     "ReactionReference", "NeutralReferenceDeclaration", "property_asl_record",
                     "caloric_asl_rows", "property_asl_rows", "phase_margin_asl_record", "ionic_reference_asl_record"):
            self.assertIn(name, names)
            self.assertTrue(hasattr(core, name), name)

    def test_capture(self):
        c = core.Capture(diagnostics=True)
        self.assertIsNone(c.trace)
        with self.assertRaisesRegex(core.EosError, "^trace is not available until the capture closes$"):
            _ = c.spans
        with ThreadPoolExecutor(max_workers=1) as pool:
            with self.assertRaisesRegex(core.EosError, "another thread"):
                pool.submit(c.__enter__).result()
        with c as active:
            self.assertIs(active, c)
            with self.assertRaisesRegex(core.EosError, "^capture is already active$"):
                c.__enter__()
            with self.assertRaises(core.ParameterError) as caught:
                core.build_parameters(core.ParameterDocument())
            self.assertFalse(hasattr(caught.exception, "record"))
        self.assertEqual(c.spans[0].name, "build_parameters")
        self.assertIsInstance(c.spans[0].convergence, core.Convergence)
        self.assertIsInstance(c.trace, core.Trace)
        self.assertEqual(c.trace.ipopt_log_error, "")
        with self.assertRaisesRegex(core.EosError, "^capture is not active$"):
            c.__exit__(None, None, None)
        with c:
            self.assertIsNone(c.trace)
        self.assertEqual(c.events, [])
        self.assertEqual(c.spans, [])

    def test_declarations(self):
        import epcsaft as ep

        self.assertEqual(int(ep.DensityBranch.Liquid), 2)
        self.assertEqual(ep.DensityBranch.Vapor.name, "Vapor")
        self.assertEqual(ep.PressureActionDirection(pressure=1).pressure, 1)
        self.assertEqual(ep.DensityActionDirection().composition, [])
        self.assertEqual(ep.ParameterActionDirection(ep.ParameterFamily.SegmentCount, [0], 1).indices, [0])
        parameters = signature(core.HelmholtzModel.pressure_actions).parameters
        self.assertIs(parameters["active_parameter_values"].kind, Parameter.KEYWORD_ONLY)
        self.assertIsNone(parameters["anchor_density"].default)
        self.assertEqual(core.AmountSpec.pinned(0.3).fraction, 0.3)
        self.assertIs(core.AmountSpec.free().kind, core.AmountKind.Free)
        self.assertIs(core.SolidSpec().amount.kind, core.AmountKind.Free)
        source = core.ReferenceSourceBasis.CommonMolalityInfiniteDilution
        self.assertIs(core.ReactionReference(source).source_basis, source)
        declaration = core.NeutralReferenceDeclaration()
        declaration.species_reference = [core.SpeciesReference.PureLiquid]
        self.assertEqual(declaration.species_reference, [core.SpeciesReference.PureLiquid])
        policies = {row.name: row for row in ep.tolerances()}
        self.assertGreater(policies["DENSITY_ROOT_RESIDUAL"].value, 0)
        self.assertTrue(any(row.upstream is not None for row in policies.values()))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--verify"]:
        from epcsaft import _core as core
        unittest.main(argv=[__file__])
    else:
        from candidate_wheel import isolated
        isolated(Path(__file__))
