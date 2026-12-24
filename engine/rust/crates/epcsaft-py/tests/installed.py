"""Check SI charts, action shapes, domain reporting and both ASL snapshots."""

from importlib.util import find_spec
import json
import math
from pathlib import Path
import sys
import unittest
import warnings


def document(*, ions=False):
    """The native density and reference suites' one- and four-component inputs."""
    d = core.ParameterDocument()
    d.component_ids = ["solvent", "cation", "anion", "probe"] if ions else ["fluid"]
    d.base_choice = "pc-saft"
    d.association_choice = d.polar_choice = "none"
    d.electrolyte_choice = "fully-dissociated-debye-huckel" if ions else "none"
    d.ionic_dispersion_choice = "all-ion-pairs" if ions else ""
    d.permittivity_choice = "ion-specific-suppression" if ions else "none"
    entries = []

    def add(field, index, value, unit="dimensionless"):
        item = core.ParameterEntry()
        item.field, item.index, item.identity = field, index, f"{field}{index}"
        item.magnitude, item.unit = value, unit
        entries.append(item)

    for i, z in enumerate([0, 1, -1, 0] if ions else [0]):
        add("charge_number", [i], z, "elementary-charge")
        add("segment_count", [i], 1.5 if ions else 1)
        add("sigma_constant", [i], 3.1 if ions else 3.7039, "angstrom")
        add("dispersion_energy_over_k", [i], (320 if i == 3 else 340) if ions else 150.03, "kelvin")
        if z:
            add("packing_diameter", [i], 2.6, "angstrom")
            add("debye_huckel_diameter", [i], 2.7, "angstrom")
            add("ion_suppression_coefficient", [i], 1.7)
        else:
            add("molar_mass", [i], 18 if ions else 40, "gram / mole")
            if ions:
                add("relative_permittivity", [i], 78)
        for j in range(i):
            add("k_ij", [i, j], 0)
    d.entries = entries
    return d


class Installed(unittest.TestCase):
    def setUp(self):
        self.document = document()
        self.parameters = core.build_parameters(self.document)
        self.model = core.HelmholtzModel(self.parameters)
        self.vapor = core.DensityBranch.Vapor

    def test_packet(self):
        import epcsaft as ep
        m = ep.Pure.from_name("methane", packet="feos-gross-sadowski-2001/1")
        s = m.state(300, rho=10)
        self.assertTrue(math.isclose(s.pressure, s.compressibility_factor * ep.GAS_CONSTANT_J_PER_MOL_K * 3000,
                                     rel_tol=1e-12))
        self.assertEqual(m.states([300], rho=10).pressure, [s.pressure])

    def test_thermal_records(self):
        def record(form):
            interval = core.IdealInterval(200, 500, True, True, core.IdealCorrelation(form, 1e5))
            return core.ThermochemistryRecord(1e5, [[interval]])

        thermal = record(core.IdealPolynomial([30], 300, 0, 0))
        core.validate_thermochemistry(thermal, 1)
        model = core.HelmholtzModel(self.parameters, thermochemistry=thermal)
        s = model.state(300, 10, [1])
        self.assertAlmostEqual(s.ideal_isobaric_heat_capacity, 30)
        self.assertEqual(s.caloric_on_basis(core.CaloricQuantity.Enthalpy, core.CaloricBasis.Declared),
                         s.total_enthalpy)
        self.assertIn("polynomial", core.property_asl_record(self.document, model, False, [], None))
        reaction = core.reaction_thermochemistry_density(thermal, [1], 300)
        self.assertIs(reaction.status, core.ThermochemistryStatus.Available)
        source = record(core.IdealNASA9([0, 0, 3.5, 0, 0, 0, 0, 0, 0]))
        result = core.prepare_thermochemistry(source, 2 * core.GAS_CONSTANT_J_PER_MOL_K)
        self.assertEqual(result.component_intervals[0][0].correlation.form.coefficients[2], 7)
        self.assertEqual(source.component_intervals[0][0].correlation.form.coefficients[2], 3.5)

    def test_anchored_pressure(self):
        state = self.model.state_at_pressure(150, 1e5, [1], self.vapor)
        directions = [core.PressureActionDirection(pressure=p, composition=[0]) for p in (1, 3, -2)]
        args = (150, 1e5, [1], self.vapor, [core.PropertyObservable.Pressure])
        rows = self.model.pressure_first_actions(*args, directions, state.molar_density, workers=2)
        self.assertEqual([b.results[0].action for b in rows], [1, 3, -2])
        self.assertTrue(all(b.molar_density == rows[0].molar_density for b in rows))
        single = self.model.pressure_actions(*args, directions[:1], state.molar_density)
        self.assertEqual(single.density_action, rows[0].density_action)
        with self.assertRaises(core.ConvergenceError) as error:
            self.model.density_root(150, 1e5, [1], self.vapor, 1e12)
        self.assertIs(error.exception.record.stop, core.Stop.left_domain)
        self.assertIsNone(error.exception.first_numerical_failure)

    def test_charts(self):
        d = core.ParameterDocument(self.document)
        entries = d.entries
        entries[0].magnitude = 10
        self.assertEqual(d.entries[0].magnitude, 0)
        self.assertEqual(self.parameters.molar_masses, [0.04])
        with self.assertRaisesRegex(core.DensityStructureError, "ambiguous") as caught:
            self.model.density_root(150, 1e5, [1], core.DensityBranch.Unspecified)
        self.assertEqual(caught.exception.record, caught.exception.first_numerical_failure)
        s = self.model.state_at_pressure(150, 1e5, [1], self.vapor)
        self.assertEqual(s.stable_root_count, 2)
        self.assertIsInstance(s.density_convergence, core.Convergence)
        self.assertEqual(s.density_pressure_closure.target_pressure_pa, 1e5)
        self.assertTrue(math.isclose(s.pressure, 1e5, rel_tol=1e-12))
        self.assertTrue(repr(s).startswith("State(pressure="))
        self.assertEqual(s.molar_volume, 1 / s.molar_density)
        self.assertAlmostEqual(s.mass_density, 0.04 * s.molar_density)
        self.assertIsNone(s.domain_violations)

    def test_batch(self):
        self.assertNotIn("numpy", sys.modules)
        b = self.model.states([300, -1], [10], [[1]], False, self.vapor, False, workers=1)
        self.assertEqual(b.molar_density, [10, None])
        self.assertEqual(b.status[0], core.StateStatus.Available)
        self.assertIsNone(b.rows[1])
        self.assertEqual(vars(b)["_axis_widths"], (1, 0, 0))
        self.assertEqual(json.loads(b.to_json())["status"][0], "Available")
        with self.assertRaisesRegex(ValueError, "^name must identify a numeric StateBatch column$"):
            b.array("status")
        self.assertNotIn("numpy", sys.modules)
        if find_spec("numpy") is None:
            with self.assertRaises(ModuleNotFoundError):
                b.array("pressure")
            return
        array = b.array("molar_density")
        self.assertTrue(array.flags.c_contiguous and array.flags.owndata)
        self.assertEqual(array.dtype.name, "float64")
        self.assertTrue(math.isnan(array[1]))
        array[0] = -1
        self.assertEqual(b.array("molar_density")[0], 10)
        self.assertEqual(b.array("site_fractions").shape, (2, 0))
        self.assertEqual(b.array("log_fugacity_coefficient").shape, (2, 1))
        self.assertTrue(math.isnan(b.array("total_enthalpy")[0]))
        self.assertEqual(b.to_numpy()["molar_density"][0], 10)

    def test_actions_and_domains(self):
        from epcsaft import DomainWarning
        bound = core.DomainBound("test", "range", "", "kelvin", core.DomainQuantity.Temperature,
                                 core.DomainLimit.Maximum, 0, [], 290)
        bounds = core.admit_domains(self.parameters, [bound])
        model = core.HelmholtzModel(self.parameters, domains=bounds)
        d = core.PressureActionDirection(pressure=1, composition=[0])
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            first = model.pressure_first_actions(300, 1e5, [1], self.vapor, [core.PropertyObservable.Pressure], [d, d])
        self.assertEqual(len(w), 1)
        self.assertIs(w[0].category, DomainWarning)
        self.assertIs(first[0].domain_violations, first[1].domain_violations)
        self.assertEqual(first[0].domain_violations[0].value, 300)
        self.assertEqual(first[0].results[0].action, 1)
        with self.assertRaises(AttributeError):
            first[0].domain_violations = []
        with self.assertWarns(DomainWarning):
            b = model.states([280, 310], [10], [[1]], False, self.vapor, False, workers=2)
        self.assertEqual([r.row for r in b.domain_violations], [1])
        dd = core.DensityActionDirection(molar_density=1, composition=[0])
        row = self.model.density_actions(300, 10, [1], [core.PropertyObservable.Pressure], [dd]).results[0]
        s = self.model.state(300, 10, [1])
        self.assertTrue(math.isclose(row.action, s.pressure_density_derivative, rel_tol=1e-12))
        self.assertLess(self.model.virial_coefficients(300, [1]).second, 0)

    def test_mixed_energy_and_dense_projections(self):
        d = [1, 0, 0]
        point = (300, 0.1, [1])
        rows = [self.model.residual_energy_action(*point, [d] * k) for k in range(1, 7)]
        for row in rows[:5]:
            self.assertIs(row.status, core.PropertyActionStatus.Available)
            self.assertTrue(math.isfinite(row.action))
        self.assertIs(rows[-1].status, core.PropertyActionStatus.EnergyOrderUnavailable)
        self.assertIsNone(rows[-1].action)
        status, projected = self.model.contracted_energy_hessian(*point, [d], [d])
        self.assertIs(status, core.PropertyActionStatus.Available)
        gradient = self.model.repeated_direction_energy_gradient(*point, d, [0, 1])
        self.assertTrue(math.isclose(projected[0], rows[2].action, rel_tol=1e-12))
        self.assertTrue(math.isclose(gradient.gradient[0], rows[2].action, rel_tol=1e-12))

        obs = [core.PropertyObservable.Pressure]
        dd = core.DensityActionDirection(molar_density=1, composition=[0])
        jac = self.model.density_derivatives(300, 10, [1], obs, [dd], True)
        state = self.model.state(300, 10, [1])
        self.assertEqual(jac.units, ["Pa"])
        self.assertAlmostEqual(jac.jacobian[0][0].action, state.pressure_density_derivative)
        pd = core.PressureActionDirection(pressure=1, composition=[0])
        controlled = self.model.pressure_derivatives(300, 1e5, [1], self.vapor, obs, [pd], True, None)
        self.assertEqual(controlled.jacobian[0][0].action, 1)
        self.assertEqual(controlled.hessian[0][0][0].action, 0)
        amount = self.model.log_fugacity_amount_jacobian(300, 1e5, [1], self.vapor, 1, None)
        self.assertEqual(amount.units, ["1/mol"])
        self.assertEqual(amount.jacobian[0][0].action, 0)

    def test_reference_limits(self):
        m = core.HelmholtzModel(core.build_parameters(document(ions=True)))
        x = [1, 0, 0, 0]
        ref = core.infinite_dilution_reference(m, 280, 5e6, x, (1, 2), (1, 1))
        solvent = core.solvent_activity(m, 280, 5e6, x, ref)
        self.assertIs(solvent.status, core.PropertyActionStatus.Available)
        self.assertEqual(solvent.solvent_activity, 1)
        self.assertIs(solvent.osmotic_coefficient, core.Stop.converged_to_floor)
        self.assertEqual(solvent.osmotic_cause, "OsmoticUndefinedPureSolvent")
        self.assertIsInstance(solvent.state, core.State)
        ph = core.aqueous_ph(m, 280, 5e6, x, ref, 1, 0, 1, "eos")
        self.assertIs(ph.status, core.PropertyActionStatus.CentralPropertyUnavailable)
        self.assertEqual(ph.activity, 0)
        self.assertIsNone(ph.ph)
        self.assertEqual(ph.cause, "zero hydrogen activity")
        henry, = core.henry_constants(m, 280, 5e6, x, [3])
        self.assertIs(henry.status, core.NeutralReferenceStatus.Available)
        self.assertGreater(henry.henry_constant_px, 0)
        self.assertIsInstance(henry.pure_liquid, core.MixingReference)
        secant, = core.sechenov(m, 280, 5e6, x, [3], (1, 2), (1, 1), 0.1)
        self.assertIs(secant.status, core.SechenovStatus.Available)
        self.assertIs(secant.brine.status, core.NeutralReferenceStatus.Available)
        self.assertEqual(secant.salt_free.molality, 0)
        self.assertEqual(secant.brine.molality, 0.1)

    def test_reference_and_records(self):
        self.assertEqual(core.caloric_asl_rows()["molar_gibbs"], 3)
        self.assertEqual(core.property_asl_rows(self.model, 0)["first_solid"], 3)
        self.assertIn("epcsaft.asl.property.v5", core.property_asl_record(self.document, self.model, False, [], None))
        d = document(ions=True)
        m = core.HelmholtzModel(core.build_parameters(d))
        x = [1, 0, 0, 0]
        ref = core.infinite_dilution_reference(m, 280, 5e6, x, (1, 2), (1, 1))
        self.assertTrue(all(math.isfinite(v) for v in ref.log_fugacity))
        self.assertEqual(ref.molality, 0)
        self.assertIsNone(ref.convergence_error)
        self.assertEqual(ref.solver_options, m.solver_options)
        activity = core.electrolyte_activity(m, 280, 5e6, x, (1, 2), (1, 1), 0.1, ref)
        self.assertAlmostEqual(activity.ionic_strength_mol_per_kg, 0.1)
        self.assertIn("epcsaft.asl.phase_margin.v1", core.phase_margin_asl_record(
            d, m, core.PhaseKind.Liquid, core.PhaseKind.Vapor, [0], [1.]))
        self.assertIn("epcsaft.asl.ionic_reference.v1", core.ionic_reference_asl_record(d, m, x, (1, 2), (1, 1)))
        with self.assertRaises(core.IonicReferenceBackground) as caught:
            core.infinite_dilution_reference(m, 280, 5e6, [0.8, 0.1, 0.1, 0], (1, 2), (1, 1))
        self.assertFalse(hasattr(caught.exception, "record"))
        with self.assertRaises(core.IonicReferenceBackground) as asl_caught:
            core.ionic_reference_asl_record(d, m, [0.8, 0.1, 0.1, 0], (1, 2), (1, 1))
        self.assertFalse(hasattr(asl_caught.exception, "record"))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--verify"]:
        from epcsaft import _core as core
        unittest.main(argv=[__file__])
    else:
        from candidate_wheel import isolated
        isolated(Path(__file__), arrays=True)
