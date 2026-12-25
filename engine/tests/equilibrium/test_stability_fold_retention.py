"""CO₂/n-tridecane low-temperature folds from #473, validation 79b2aaf59."""

from epcsaft import Mixture, equilibrium as eq
from tests.native_inputs import parameters


def mixture() -> Mixture:
    species = ((44.01, 2.0729, 2.7852, 169.21), (184.365, 5.6877, 3.9143, 249.78))
    return Mixture(parameters(species, [("k_ij", (0, 1), 0.)]))


def test_retained_descent_cannot_publish_a_flash() -> None:
    model = mixture()
    feed = eq.Amounts({"s0": .8, "s1": 1. - .8})
    problem = eq.Problem(T=120., P=2e8, feed=feed, phases=eq.Discover())
    raw = eq.solve_equilibrium(model, problem)
    checked = eq.flash(model, T=120., P=2e8, feed=feed)
    for result in (raw, checked):
        record = result.discovery
        assert not result.success and not result.amounts and record is not None
        assert record.message == "resolved descent without admitted lower-G declaration"
        assert record.candidate.success and record.candidate.phase_count == 1
        witness = record.rounds[0].witnesses[0]
        assert witness.composition == [.5, .5]
        assert witness.quantities["retained_iterate"] == 1.
        assert witness.quantities["optimizer_success"] == 0.
        assert witness.split_checks[0]["delta_g_over_rt"] > 0.
        assert witness.split_checks[1]["delta_g_over_rt"] < -witness.split_checks[1]["error_estimate_over_rt"]

    # Leave the donor slope resolved while all nine finite decreases miss
    # their uncertainty margins. Use the native options behind checked flash.
    native = problem._native(model)
    options = native.discovery
    assert options is not None and raw.discovery is not None
    slope = raw.discovery.rounds[0].witnesses[0].quantities["donor_slope_over_rt"]
    options.standard_uncertainty_over_rt = [-slope * (1. - 1e-6) / 2.] * 2
    for checked_mode in (False, True):
        options.require_decided = checked_mode
        result = eq.solve_equilibrium(model, native)
        assert result.success != options.require_decided
        assert result.discovery is not None
        report = result.discovery.rounds[0]
        assert report.descent == "undecided"
        assert any("9 finite splits" in report.trials[i].message for i in report.undecided)


def test_global_fold_and_off_pressure_control() -> None:
    model = mixture()
    for z in (.5, .8):
        feed = eq.Amounts({"s0": z, "s1": 1. - z})
        problem = eq.Problem(T=100., P=1e7, feed=feed, phases=[eq.Phase("L", kind="liquid")])
        parent = eq.solve_equilibrium(model, problem)
        report = eq.stability_test_global(eq.compile_problem(model, problem), parent,
                                          restarts=8, iterations=2048, evaluations=4096)
        assert report.full.descent == "undecided"
        if z == .5:
            assert report.unresolved == 2
            witness, = report.additional_witnesses
            assert witness.quantities["retained_iterate"] == 1. and witness.resolved_descent
        else:
            assert not report.additional_witnesses
            assert not any(key.startswith("retained_") for t in report.full.trials for key in t.quantities)
            raw = eq.solve_equilibrium(model, eq.Problem(T=100., P=1e7, feed=feed, phases=eq.Discover()))
            assert raw.success and not eq.flash(model, T=100., P=1e7, feed=feed).success
