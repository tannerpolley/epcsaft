#include "regression/fit.hpp"
#include "regression/bootstrap.hpp"
#include "equilibrium/gibbs_minimizer.hpp"

#include "core/trace.hpp"

#include "fields.hpp"
#include "solver_options.hpp"

#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>
#include <numeric>

namespace nb = nanobind;
namespace epcsaft::regression {
namespace {

thread_local std::optional<nb::python_error> interrupted_error;

template <typename Function>
auto fit_entry(Function&& function) {
    interrupted_error.reset();
    auto result = function();
    interrupted_error.reset();
    return result;
}

policy::SolverOptions point_options(const nb::object& options) {
    return bindings::solver_options(options, PROPERTY_SCOPE).resolved({});
}

// The point readers' request: fit's model inputs at a declared point, without optimizer controls.
FitRequest point_request(const Parameters& parameters, std::vector<Coordinate> coordinates, std::vector<HydrationHold> holds,
                         std::vector<Observation> observations, std::optional<ThermochemistryRecord> thermochemistry, const nb::object& solver_options) {
    return {parameters, std::move(thermochemistry), {std::move(coordinates)}, std::move(observations), {},
        {point_options(solver_options)}, std::move(holds)};
}

}  // namespace

void register_regression(nb::module_& module) {
    FitHost host;
#ifdef _WIN32
    if (const nb::object python = nb::module_::import_("sys").attr("executable"); !python.is_none() && nb::len(python) > 0)
        host.worker = {nb::cast<std::string>(python), "-I", "-c", R"(import ctypes, os, sys, msvcrt, importlib.util as u
channel, extension, native = map(int, sys.argv[1:4])
p, n = sys.argv[4:6]
for handle, path in ((extension, p), (native, n)):
    fd = msvcrt.open_osfhandle(handle, os.O_RDONLY)
    a, b = os.stat(path), os.fstat(fd)
    if (a.st_dev, a.st_ino) != (b.st_dev, b.st_ino):
        raise RuntimeError('fit worker image identity changed')
directories = [os.add_dll_directory(os.path.dirname(p))]
bin = os.path.join(sys.prefix, 'Library', 'bin')
if os.path.isdir(bin):
    directories.append(os.add_dll_directory(bin))
library = ctypes.CDLL(n)
spec = u.spec_from_file_location('epcsaft._core', p)
m = u.module_from_spec(spec)
spec.loader.exec_module(m)
m._serve_fit(channel)
)"};
#else
    if (const nb::object python = nb::module_::import_("sys").attr("executable"); !python.is_none() && nb::len(python) > 0)
#ifdef __APPLE__
        // No /proc on macOS: F_GETPATH names each held image, whose identity must match before and after loading.
        host.worker = {nb::cast<std::string>(python), "-I", "-c", "import ctypes, fcntl, os, importlib.machinery as i, importlib.util as u; "
            "p, n = (os.fsdecode(fcntl.fcntl(fd, fcntl.F_GETPATH, bytes(1024)).split(b'\\0')[0]) for fd in (3, 4)); "
            "same = lambda: [os.stat(x)[1:3] for x in (p, n)] == [os.fstat(fd)[1:3] for fd in (3, 4)]; "
            "same() or os._exit(1); native = ctypes.CDLL(n, mode=ctypes.RTLD_GLOBAL); "
            "s = u.spec_from_loader('epcsaft._core', i.ExtensionFileLoader('epcsaft._core', p)); "
            "m = u.module_from_spec(s); s.loader.exec_module(m); same() or os._exit(1); m._serve_fit()"};
#else
        // The native library loads by its installed path, so its $ORIGIN search path finds bundled libraries; a path that no
        // longer names the held file (an editable relink replaced it) refuses the worker.
        host.worker = {nb::cast<std::string>(python), "-I", "-c", "import ctypes, os, importlib.machinery as i, importlib.util as u; "
            "p = os.readlink('/proc/self/fd/4'); s, f = os.stat(p), os.fstat(4); "
            "(s.st_dev, s.st_ino) == (f.st_dev, f.st_ino) or os._exit(1); "
            "native = ctypes.CDLL(p, mode=ctypes.RTLD_GLOBAL); "
            "s = u.spec_from_loader('epcsaft._core', i.ExtensionFileLoader('epcsaft._core', '/proc/self/fd/3')); "
            "m = u.module_from_spec(s); s.loader.exec_module(m); m._serve_fit()"};
#endif
#endif
    host.interrupted = [] {
        if (PyErr_CheckSignals() == 0) return false;
        interrupted_error.emplace();  // Capture and clear before native worker cleanup.
        return true;
    };
    set_fit_host(std::move(host), reinterpret_cast<const void*>(&register_regression));
    nb::register_exception_translator([](const std::exception_ptr& error, void*) {
        try { if (error) std::rethrow_exception(error); } catch (const FitInterrupted&) {
            if (interrupted_error) {
                interrupted_error->restore();
                interrupted_error.reset();
            } else PyErr_SetString(PyExc_RuntimeError, "fit interruption has no saved Python exception");
        }
    });
#ifdef _WIN32
    module.def("_serve_fit", [](std::uintptr_t channel) { serve_fit(channel); });
#else
    module.def("_serve_fit", [] { serve_fit(0); });
#endif
    module.def("formula_composition", [](const std::vector<double>& solvent, const Parameters& parameters,
        const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry, double molality) {
        core::Scope scope("formula_composition");
        return formula_composition(solvent, parameters, ions, stoichiometry, molality);
    }, nb::arg("solvent_fractions"), nb::arg("parameters"), nb::arg("ion_indices"), nb::arg("stoichiometry"), nb::arg("molality"));
    nb::enum_<ObservationKind>(module, "ObservationKind")
        EPCSAFT_VALUES(ObservationKind, MeanIonicActivityCoefficient, OsmoticCoefficient, MixtureOsmoticCoefficient, SolvationGibbsEnergy,
            TransferGibbsEnergy, BulkRelativePermittivity, IsobaricHeatCapacity, EquilibriumIsobaricHeatCapacity,
            LogEquilibriumConstant, Density, PhaseDensity, EquilibriumPressure, EquilibriumTemperature,
            PhaseMoleFraction, PhaseFraction, PartialPressure, PhaseAmountRatio, PhaseSolventActivity, AdditionEnthalpy, SaturationCappedAdditionEnthalpy, Stability, PhaseBulkRelativePermittivity, AssociationSiteFraction, PhaseSoluteActivity, PhaseConcentration, LogLinear, CountercurrentConcentration);
    nb::enum_<ResidualForm>(module, "ResidualForm")
        EPCSAFT_VALUES(ResidualForm, Difference, LogRatio);
    nb::enum_<ObservationStatus>(module, "ObservationStatus")
        EPCSAFT_VALUES(ObservationStatus, NotEvaluated, ReferenceUnavailable, Available, ThermochemistryUnavailable,
            DensityUnavailable, CentralSolveUnavailable, TopologyEvent, MissingMolarMass, NonpositiveLogArgument,
            ActionUnavailable, Nonfinite, InadmissibleTrial, HeldSpecies);
    nb::class_<Countercurrent>(module, "_Countercurrent")
        .def(nb::init<>())
        EPCSAFT_READWRITE(Countercurrent, stages, fixed_feeds, aqueous_transfer, organic_transfer, volume_m3, link_tolerance, max_sweeps);
    nb::class_<Observation>(module, "Observation")
        .def(nb::init<>())
        EPCSAFT_READWRITE(Observation, kind, temperature, pressure, composition, ion_indices, stoichiometry, molality, analytical_solute_molality, finite_solute_molalities,
            reference_composition, branch, problem, final_problem, feed_amount, basis_amount, loading_cap, loading_bounds, loading_grid, reaction, phase, species,
            denominator_phase, denominator_species, mass_basis, observed, form, scale, stability_options, pressure_reference, pressure_ratio, site, solvent, negative_log10)
        EPCSAFT_COPIED(Observation, log_terms, countercurrent);
    nb::enum_<CheckMetric>(module, "CheckMetric")
        EPCSAFT_VALUES(CheckMetric, AbsoluteDifference, AbsoluteLog10Ratio);
    nb::class_<HydrationHold>(module, "HydrationHold")
        .def(nb::init<>())
        EPCSAFT_READWRITE(HydrationHold, reference, lower, upper, energy_tolerance, diameter_tolerance,
            maximum_iterations);
    nb::class_<HoldResult>(module, "HoldResult")
        EPCSAFT_READONLY(HoldResult, energy_error, correction, uncertainty, derivative, parameter_derivative,
            iterations, rank);
    nb::class_<EvaluatedCoordinates>(module, "EvaluatedCoordinates")
        EPCSAFT_READONLY(EvaluatedCoordinates, parameters, active, physical, map, holds, reaction_laws);
    module.def("reaction_log10_reciprocal", &reaction_log10_reciprocal, nb::arg("law"));
    nb::class_<CheckGroup>(module, "CheckGroup")
        .def(nb::init<>())
        EPCSAFT_READWRITE(CheckGroup, name, rows, metric, maximum, mean, baseline, report_only);
    nb::class_<CheckResult>(module, "CheckResult")
        EPCSAFT_READONLY(CheckResult, name, unit, status, rows, failed_rows, errors, slopes, maximum, mean, argmax,
            maximum_threshold, mean_threshold, baseline_maximum, baseline_mean, report_only);
    nb::class_<equilibrium::AffineLoading>(module, "AffineLoading")
        EPCSAFT_READONLY(equilibrium::AffineLoading, initial, direction, lower, upper, seed, pressure);
    nb::class_<equilibrium::SaturationOperand>(module, "SaturationOperand")
        EPCSAFT_READONLY(equilibrium::SaturationOperand, quantity, value, error);
    nb::class_<equilibrium::SaturationCandidate>(module, "SaturationCandidate")
        EPCSAFT_READONLY(equilibrium::SaturationCandidate, state, operands);
    nb::class_<equilibrium::SaturationComparison>(module, "SaturationComparison")
        EPCSAFT_READONLY(equilibrium::SaturationComparison, left, right, identity, operands);
    nb::class_<equilibrium::SaturationNode>(module, "SaturationNode")
        EPCSAFT_READONLY(equilibrium::SaturationNode, loading, mismatch, slope, state, estimates, action_cause, prior_start, driver_attempts, action_seconds, estimate_seconds, local_estimates, action_diagnostics);
    using equilibrium::RefusedOperation;
    nb::enum_<RefusedOperation>(module, "RefusedOperation")
        EPCSAFT_VALUES(RefusedOperation, declaration, central_solve, source_recovery, loading_search, search_node_solve,
            search_node_action, search_node_estimate, search_candidate_solve, search_candidate_estimate, search_candidate_admission,
            search_root_selection, solved_state_action, thermochemistry, density_closure, observation_form);
    nb::class_<equilibrium::SaturationSearch>(module, "SaturationSearch")
        EPCSAFT_READONLY(equilibrium::SaturationSearch, grid, nodes, rejected_starts, events, candidates, comparisons, causes, groups,
            accepted, first_numerical_failure, brackets, iterations, evaluations, hessian_calls, attempts, complete, declaration, work_at_entry, uniqueness_scope, detection_limits, loading_cap, refusal_convergence, refused_operation);
    nb::class_<Prediction>(module, "Prediction")
        EPCSAFT_SOLVER_OPTIONS(Prediction, PROPERTY_SCOPE)
        EPCSAFT_READONLY(Prediction, analytical_osmotic_coefficient, analytical_osmotic_cause, value, unit, status, message, residual, convergence, branch, stable_root_count,
            requested_tolerance_met, first_numerical_failure, stability, supplied_stability, supplied_available, pressure_reference, stability_raw_gradient, saturation, saturation_loading, endpoint_loading, added_amount, cap_branch, solved, final_solved, component_ids, refusal_convergence, refused_operation)
        .def_prop_ro("countercurrent_stages", [](const Prediction& p) {
            return p.countercurrent ? p.countercurrent->solved : std::vector<std::optional<equilibrium::EquilibriumResult>>{};
        });
    nb::class_<PredictionGradient>(module, "PredictionGradient")
        EPCSAFT_READONLY(PredictionGradient, value, raw_minimum, status, message, parameter_actions, first_numerical_failure, refusal_convergence, central_value);
    nb::enum_<ReactionCoefficient>(module, "ReactionCoefficient")
        EPCSAFT_VALUES(ReactionCoefficient, A, B, C, D, EnthalpyShift, LogShift);
    nb::class_<ReactionCoordinate>(module, "ReactionCoordinate")
        .def(nb::init<>())
        EPCSAFT_READWRITE(ReactionCoordinate, name, coefficient, pivot_temperature, log_shifts);
    nb::class_<CoordinateTarget>(module, "CoordinateTarget")
        .def(nb::init<>())
        EPCSAFT_READWRITE(CoordinateTarget, family, indices, coefficient);
    nb::class_<Coordinate>(module, "Coordinate")
        .def(nb::init<>())
        EPCSAFT_READWRITE(Coordinate, reaction, origin, scale, lower, upper) EPCSAFT_COPIED(Coordinate, targets);
    nb::class_<CoordinateSet>(module, "CoordinateSet")
        .def(nb::init<>())
        EPCSAFT_COPIED(CoordinateSet, coordinates)
        .def("active", [](const CoordinateSet& set) { return set.active_parameters(); })
        .def("tie", [](const CoordinateSet& set) { return set.tie(); })
        .def("start", &CoordinateSet::start, nb::arg("parameters"), nb::arg("observations") = std::vector<Observation>{},
             nb::arg("thermochemistry") = std::optional<ThermochemistryRecord>{});
    // The two budgets are scientific inputs (ALG-FIT); zero tolerances select the policy defaults.
    auto controls = nb::class_<FitControls>(module, "FitControls")
        .def("__init__", [](FitControls* self, int maximum_iterations, double maximum_elapsed_time_seconds, nb::object function_tolerance,
                         nb::object gradient_tolerance, nb::object parameter_tolerance, int workers, nb::object solver_options) {
            FitControls c{bindings::solver_options(solver_options), maximum_iterations, maximum_elapsed_time_seconds, workers};
            for (const auto& [i, value] : {std::pair{policy::function, function_tolerance}, {policy::gradient, gradient_tolerance}, {policy::parameter, parameter_tolerance}})
                bindings::solver_option(c.solver_options, policy::SOLVER_POLICIES[i]->name, value, ALL_SCOPE, true);
            new (self) FitControls(std::move(c));
        }, nb::kw_only(), nb::arg("maximum_iterations"), nb::arg("maximum_elapsed_time_seconds"),
            nb::arg("function_tolerance").none() = 0.0, nb::arg("gradient_tolerance").none() = 0.0, nb::arg("parameter_tolerance").none() = 0.0,
            nb::arg("workers") = 0, nb::arg("solver_options") = nb::none())
        EPCSAFT_SOLVER_OPTIONS(FitControls, ALL_SCOPE)
        EPCSAFT_READWRITE(FitControls, maximum_iterations, maximum_elapsed_time_seconds, workers);
    for (const auto& [name, i] : {std::pair{"function_tolerance", policy::function}, {"gradient_tolerance", policy::gradient}, {"parameter_tolerance", policy::parameter}})
        controls.def_prop_rw(name, [i](const FitControls& c) { return c.solver_options.value(i); }, [i](FitControls& c, nb::object v) {
            bindings::solver_option(c.solver_options, policy::SOLVER_POLICIES[i]->name, v, ALL_SCOPE, true);
        }, nb::for_setter(nb::arg("v").none()));
    nb::class_<TrialFailure>(module, "TrialFailure")
        EPCSAFT_READONLY(TrialFailure, trial, observation, optimizer, status, message, jacobian, parameter_actions, first_numerical_failure, central_value, convergence);
    nb::class_<FitCovariance>(module, "FitCovariance")
        EPCSAFT_READONLY(FitCovariance, assumption, rank, singular_values, left_vectors, right_vectors,
            projected_gradient_norm, objective_rows, active_bounds, optimizer, physical, variance_factor,
            sandwich_optimizer, sandwich_physical, sandwich_se_ratio)
        .def_prop_ro("status", &covariance_status<FitCovariance>) EPCSAFT_REPR(FitCovariance, "status", "assumption", "rank", "projected_gradient_norm", "variance_factor");
    nb::enum_<MeasuredInputKind>(module, "MeasuredInputKind")
        EPCSAFT_VALUES(MeasuredInputKind, Temperature, Pressure, MoleFraction, Molality);
    nb::class_<MeasuredInput>(module, "MeasuredInput").def(nb::init<>())
        EPCSAFT_READWRITE(MeasuredInput, kind, species, sigma, lower, upper, unit);
    nb::class_<MeasurementGroup>(module, "MeasurementGroup").def(nb::init<>())
        EPCSAFT_READWRITE(MeasurementGroup, rows, dependent_species, feed_total_mol) EPCSAFT_COPIED(MeasurementGroup, inputs);
    nb::class_<MeasurementUncertainty>(module, "MeasurementUncertainty").def(nb::init<>())
        EPCSAFT_READWRITE(MeasurementUncertainty, output_sigma, covariance, correlation) EPCSAFT_COPIED(MeasurementUncertainty, groups);
    nb::class_<InputReconciliation>(module, "InputReconciliation")
        EPCSAFT_READONLY(InputReconciliation, values, corrections, penalties, jacobian, row_groups, column_groups,
            column_inputs, output_cost, input_cost);
    nb::class_<MinimaxRequest>(module, "MinimaxRequest").def(nb::init<>())
        EPCSAFT_READWRITE(MinimaxRequest, targets, group_scales, q, tolerance, activity_distance, margin);
    nb::class_<MinimaxRow>(module, "MinimaxRow")
        EPCSAFT_READONLY(MinimaxRow, kind, row, group, metric, sign, threshold, scale, auxiliary, members);
    nb::class_<MinimaxResult>(module, "MinimaxResult")
        EPCSAFT_READONLY(MinimaxResult, availability, application_status, solver_status, linear_solver, feasible, stationary, t,
            target_maximum, gap, primal, stationarity, dual_sign, complementarity, point, lower, upper, values,
            physical_values, jacobian, multipliers, physical_multipliers, z_lower, z_upper, physical_z_lower,
            physical_z_upper, lower_distances, upper_distances, hold_multipliers, full_stationarity, root_errors,
            slack_groups, slack_rows, active_lower, active_upper, hold_causes, rows, frozen_checks, ipopt_diagnostics);
    nb::class_<StabilityTransition>(module, "StabilityTransition")
        EPCSAFT_READONLY(StabilityTransition, observation, previous_optimizer, optimizer, previous_trial, trial,
            previous_classification, classification, kind);
    nb::class_<PredictionUncertainty>(module, "PredictionUncertainty")
        EPCSAFT_READONLY(PredictionUncertainty, value, variance, observation_status, message, sandwich_variance)
        .def_prop_ro("status", &covariance_status<PredictionUncertainty>);
    nb::class_<FitResult>(module, "FitResult")
        EPCSAFT_SOLVER_OPTIONS(FitResult, ALL_SCOPE)
        EPCSAFT_READONLY(FitResult, stability_transitions, stability_predictions, data_cost, stability_cost, saturation_predictions, minimax, status, termination, chart, checks, acceptance, optimizer, message, usable, physical,
            parameters, predictions, residuals, weighted_residuals, physical_jacobian, optimizer_jacobian, statuses,
            failures, iterations, residual_evaluations, jacobian_evaluations, trial_failures, iteration_seconds,
            iteration_costs, initial_cost, final_cost, covariance, prediction_uncertainty, reconciliation, rank_records, first_numerical_failure)
        EPCSAFT_REPR(FitResult, "status", "usable", "final_cost", "iterations", "physical");
    nb::class_<RefitStart>(module, "RefitStart")
        EPCSAFT_READONLY(RefitStart, status, termination, message, usable, cost, seconds, projected_gradient_norm, rank,
            iterations, residual_evaluations, jacobian_evaluations, optimizer, physical, active_lower,
            active_upper, first_failure, stability_weighted_residuals);
    nb::class_<BootstrapRecord>(module, "BootstrapRecord")
        EPCSAFT_READONLY(BootstrapRecord, index, process_id, message, multiplicities, starts, selected_start, predictions)
        .def_prop_ro("status", [](const BootstrapRecord& record) { return refit_class(record.outcome); });
    nb::class_<RefitRange>(module, "RefitRange")
        EPCSAFT_READONLY(RefitRange, level, missing_cutoff, refit, outer);
    nb::class_<RefitStatistics>(module, "RefitStatistics")
        EPCSAFT_READONLY(RefitStatistics, missing, mean, standard_deviation, bias, ranges);
    nb::class_<BootstrapResult>(module, "BootstrapResult")
        .def_prop_ro("group_count", &BootstrapResult::group_count)
        EPCSAFT_READONLY(BootstrapResult, start_rule, group_labels, missing, records, selected_counts,
            lower_mass, upper_mass, physical, predictions, physical_covariance, prediction_covariance,
            complete_predictions, base_predictions);
    module.def("bootstrap_multiplicities", &bootstrap_multiplicities, nb::arg("groups"), nb::arg("draws"), nb::arg("seed"));
    module.def("summarize_bootstrap", [](const BootstrapResult& source, const FitResult& base,
        std::vector<BootstrapRecord> records, const std::vector<double>& levels) {
        BootstrapResult result;
        result.start_rule = source.start_rule; result.group_labels = source.group_labels;
        result.selected_counts.resize(source.selected_counts.size()); result.base_predictions = source.base_predictions;
        result.records = std::move(records);
        return summarize_bootstrap(std::move(result), base, levels);
    }, nb::arg("source"), nb::arg("base"), nb::arg("records"), nb::arg("levels"));
    module.def("predict", [](const HelmholtzModel& model, const Observation& observation,
            std::shared_ptr<const equilibrium::PreparedSuppliedTrials> supplied, std::vector<std::string> component_ids,
            const Prediction* start, const equilibrium::EquilibriumWorkLimits* limits) {
        core::Scope scope("predict");
        return predict_validated(model, observation, std::move(supplied), start, limits, std::move(component_ids));
    }, nb::arg("model"), nb::arg("observation"), nb::arg("supplied_trials") = nullptr,
        nb::arg("component_ids") = std::vector<std::string>{}, nb::kw_only(),
        nb::arg("start") = nullptr, nb::arg("work_limits") = nullptr);
    module.def("differentiate", [](const HelmholtzModel& model, const Observation& observation) {
        core::Scope scope("differentiate");
        return differentiate(model, observation, predict_validated(model, observation));
    }, nb::arg("model"), nb::arg("observation"));
    module.def("fit", [](const Parameters& parameters, std::optional<ThermochemistryRecord> thermochemistry,
                         std::vector<Coordinate> coordinates, std::vector<Observation> observations,
                         std::vector<double> weights, const FitControls& controls, std::vector<HydrationHold> holds,
                         std::vector<CheckGroup> checks, std::optional<Parameters> baseline, bool singular_vectors,
                         const std::optional<std::vector<std::vector<double>>>& starts, std::optional<int> iterations, std::optional<double> seconds,
                         std::optional<MinimaxRequest> minimax, std::optional<MeasurementUncertainty> uncertainty, std::vector<Observation> prediction_rows,
                         std::vector<std::size_t> groups,
                         const std::optional<std::tuple<const FitResult*, Multiplicities, std::vector<double>>>& bootstrap) {
        return fit_entry([&]() -> nb::object {
            core::Scope scope("fit");
            FitRequest request{parameters, std::move(thermochemistry), {std::move(coordinates)}, std::move(observations),
                        std::move(weights), controls, std::move(holds), std::move(checks), std::move(baseline), singular_vectors,
                        std::move(minimax), std::move(uncertainty)};
            request.groups = std::move(groups);
            if (bootstrap) {
                const auto& [base, draws, levels] = *bootstrap;
                if (!base) throw std::invalid_argument("bootstrap needs a fitted base result");
                return nb::cast(bootstrap_fit(std::move(request), *base, draws, levels, starts, prediction_rows));
            }
            return starts ? nb::cast(fit_sequence(request, *starts, iterations.value_or(controls.maximum_iterations), seconds.value_or(controls.maximum_elapsed_time_seconds), prediction_rows)) : nb::cast(fit(request, prediction_rows));
        });
    }, nb::arg("parameters"), nb::arg("thermochemistry"), nb::arg("coordinates"), nb::arg("observations"),
       nb::arg("weights"), nb::arg("controls"), nb::arg("holds") = std::vector<HydrationHold>{},
       nb::arg("checks") = std::vector<CheckGroup>{}, nb::arg("baseline") = std::nullopt, nb::arg("singular_vectors") = false,
       nb::arg("starts") = std::nullopt, nb::arg("iterations") = std::nullopt, nb::arg("seconds") = std::nullopt,
       nb::arg("minimax") = std::nullopt, nb::arg("uncertainty") = std::nullopt, nb::arg("prediction_rows") = std::vector<Observation>{},
       nb::arg("groups") = std::vector<std::size_t>{}, nb::arg("bootstrap") = std::nullopt);
    module.def("observations_at", [](const Parameters& parameters, std::vector<Coordinate> coordinates,
        const std::vector<double>& optimizer, std::vector<HydrationHold> holds, std::vector<Observation> observations,
        const std::vector<double>& errors, std::optional<ThermochemistryRecord> thermochemistry, nb::object solver_options) {
        return observations_at(point_request(parameters, std::move(coordinates), std::move(holds), std::move(observations),
            std::move(thermochemistry), solver_options), optimizer, errors);
    }, nb::arg("parameters"), nb::arg("coordinates"), nb::arg("optimizer"), nb::arg("holds"), nb::arg("observations"),
       nb::arg("errors"), nb::arg("thermochemistry") = std::nullopt, nb::arg("solver_options") = nb::none());
    nb::class_<ObservationEvaluation>(module, "ObservationEvaluation")
        EPCSAFT_SOLVER_OPTIONS(ObservationEvaluation, ALL_SCOPE)
        EPCSAFT_READONLY(ObservationEvaluation, data_cost, stability_cost, stability_predictions, saturation_predictions, predictions, gradient, optimizer_gradient, chart,
            residual_optimizer_gradient, statuses, reconciliation, state_densities, reference_values, first_numerical_failure, first_numerical_failure_observation);
    module.def("evaluate_observations", [](const Parameters& parameters, std::vector<Coordinate> coordinates,
        const std::vector<double>& optimizer, std::vector<HydrationHold> holds, std::vector<Observation> observations,
        std::optional<ThermochemistryRecord> thermochemistry, std::optional<MeasurementUncertainty> uncertainty, nb::object solver_options) {
        core::Scope scope("evaluate_observations");
        auto request = point_request(parameters, std::move(coordinates), std::move(holds), std::move(observations),
            std::move(thermochemistry), solver_options);
        request.uncertainty = std::move(uncertainty);
        std::vector<std::size_t> rows(request.observations.size()); std::iota(rows.begin(), rows.end(), 0);
        FitResult failures; ObservationEvaluator evaluator(request, failures, rows); ObservationEvaluation out;
        if (!evaluator.evaluate(optimizer, true, out)) throw std::invalid_argument(failures.failures.back().message);
        return out;
    }, nb::arg("parameters"), nb::arg("coordinates"), nb::arg("optimizer"), nb::arg("holds"), nb::arg("observations"),
       nb::arg("thermochemistry") = std::nullopt, nb::arg("uncertainty") = std::nullopt, nb::arg("solver_options") = nb::none());
    module.def("evaluate_minimax", [](const Parameters& parameters, std::vector<Coordinate> coordinates,
        const std::vector<double>& optimizer, std::vector<HydrationHold> holds, std::vector<Observation> observations,
        std::vector<CheckGroup> checks, std::optional<Parameters> baseline, const MinimaxRequest& minimax,
        std::optional<ThermochemistryRecord> thermochemistry, nb::object solver_options) {
        return fit_entry([&] {
            core::Scope scope("evaluate_minimax");
            auto request = point_request(parameters, std::move(coordinates), std::move(holds), std::move(observations),
                std::move(thermochemistry), solver_options);
            request.checks = std::move(checks); request.baseline = std::move(baseline); request.minimax = minimax;
            return fit_minimax(request, optimizer);
        });
    }, nb::arg("parameters"), nb::arg("coordinates"), nb::arg("optimizer"), nb::arg("holds"), nb::arg("observations"),
       nb::arg("checks"), nb::arg("baseline"), nb::arg("minimax"), nb::arg("thermochemistry") = std::nullopt, nb::arg("solver_options") = nb::none());
    module.def("evaluate_coordinates", [](const Parameters& p, const CoordinateSet& c, const std::vector<double>& u,
        const std::vector<HydrationHold>& h, const std::optional<ThermochemistryRecord>& t, nb::object options) {
        return evaluate_coordinates(p, c, u, h, t, point_options(options));
    }, nb::arg("parameters"), nb::arg("set"), nb::arg("optimizer"),
        nb::arg("holds"), nb::arg("thermochemistry") = std::nullopt, nb::arg("solver_options") = nb::none());
    module.def("evaluate_checks", [](const Parameters& stored, std::vector<Observation> observations,
        std::vector<CheckGroup> checks, std::optional<Parameters> baseline, nb::object solver_options) {
        FitRequest request; request.controls.solver_options = point_options(solver_options); request.observations = std::move(observations); request.checks = std::move(checks); request.baseline = std::move(baseline);
        return evaluate_checks(request, stored);
    }, nb::arg("stored"), nb::arg("observations"), nb::arg("checks"), nb::arg("baseline") = std::nullopt, nb::arg("solver_options") = nb::none());
}

}  // namespace epcsaft::regression
