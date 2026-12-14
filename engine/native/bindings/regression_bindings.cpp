#include "regression/fit.hpp"
#include "regression/bootstrap.hpp"
#include "regression/profile.hpp"
#include "regression/design.hpp"
#include "regression/global_search.hpp"
#include "regression/pareto.hpp"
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
#include <nanobind/stl/variant.h>
#include <numeric>

namespace nb = nanobind;
using namespace nb::literals;
namespace epcsaft::regression {
namespace {

thread_local std::optional<nb::python_error> interrupted_error;

template <typename Function>
auto fit_entry(Function&& function) {
    interrupted_error.reset();
    struct Poll {
        FitInterruptPoll previous = set_fit_interrupt_poll([] {
            nb::gil_scoped_acquire acquire;
            if (PyErr_CheckSignals() == 0) return false;
            interrupted_error.emplace();
            return true;
        });
        ~Poll() { set_fit_interrupt_poll(previous); }
    } poll;
    auto result = [&] {
        nb::gil_scoped_release release;
        return function();
    }();
    interrupted_error.reset();
    return result;
}

policy::SolverOptions point_options(const nb::object& options) {
    return bindings::solver_options(options, PROPERTY_SCOPE).resolved({});
}

using ChartInput = std::variant<CoordinateSet, std::vector<Coordinate>>;

CoordinateSet chart(ChartInput input) {
    if (auto* set = std::get_if<CoordinateSet>(&input)) return std::move(*set);
    return {std::get<std::vector<Coordinate>>(std::move(input))};
}

// The point readers' request: fit's model inputs at a declared point, without optimizer controls.
FitRequest point_request(const Parameters& parameters, ChartInput coordinates, std::vector<HydrationHold> holds,
                         std::vector<Observation> observations, std::optional<ThermochemistryRecord> thermochemistry, const nb::object& solver_options, CalibrationLaws calibration_laws) {
    FitRequest request{parameters, std::move(thermochemistry), chart(std::move(coordinates)), std::move(observations), {},
        {point_options(solver_options)}, std::move(holds)};
    request.calibration_laws = std::move(calibration_laws);
    return request;
}

FitRequest objective_request(const Parameters& parameters, std::optional<ThermochemistryRecord> thermochemistry,
    ChartInput coordinates, std::vector<Observation> observations, std::vector<double> weights,
    const FitControls& controls, std::vector<HydrationHold> holds, std::optional<MinimaxRequest> minimax,
    std::optional<MeasurementUncertainty> uncertainty, std::vector<GaussianPrior> priors, CalibrationLaws calibration_laws) {
    FitRequest request{parameters, std::move(thermochemistry), chart(std::move(coordinates)), std::move(observations), std::move(weights),
        controls, std::move(holds), {}, {}, false, std::move(minimax), std::move(uncertainty)};
    request.priors = std::move(priors);
    request.calibration_laws = std::move(calibration_laws);
    return request;
}

}  // namespace

void register_regression(nb::module_& module) {
    nb::register_exception_translator([](const std::exception_ptr& error, void*) {
        try { if (error) std::rethrow_exception(error); } catch (const FitInterrupted&) {
            if (interrupted_error) {
                interrupted_error->restore();
                interrupted_error.reset();
            } else PyErr_SetString(PyExc_RuntimeError, "fit interruption has no saved Python exception");
        }
    });
    module.def("formula_composition", [](const std::vector<double>& solvent, const Parameters& parameters,
        const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry, double molality) {
        core::Scope scope("formula_composition");
        return formula_composition(solvent, parameters, ions, stoichiometry, molality);
    }, "solvent_fractions"_a, "parameters"_a, "ion_indices"_a, "stoichiometry"_a, "molality"_a);
    EPCSAFT_ENUM(module, ObservationKind, MeanIonicActivityCoefficient, OsmoticCoefficient, MixtureOsmoticCoefficient, SolvationGibbsEnergy,
            TransferGibbsEnergy, BulkRelativePermittivity, IsobaricHeatCapacity, EquilibriumIsobaricHeatCapacity,
            LogEquilibriumConstant, Density, PhaseDensity, EquilibriumPressure, EquilibriumTemperature,
            PhaseMoleFraction, PhaseFraction, PartialPressure, PhaseAmountRatio, PhaseSolventActivity, AdditionEnthalpy, SaturationCappedAdditionEnthalpy, Stability, PhaseBulkRelativePermittivity, AssociationSiteFraction, PhaseSoluteActivity, PhaseConcentration, LogLinear, CountercurrentConcentration,
            IsochoricHeatCapacity, EnthalpyOfVaporization, SolidAmount, SolidSaturationIndex, CellPotential, SecondVirial, ThirdVirial,
        SpeedOfSound, IsothermalCompressibility, ThermalExpansivity, JouleThomson)
        EPCSAFT_VALUES(ObservationKind, ExcessEnthalpy, ExcessVolume, InfiniteDilutionActivityCoefficient, HenryConstant);
    EPCSAFT_ENUM(module, ResidualForm, Difference, LogRatio);
    EPCSAFT_ENUM(module, ObservationStatus, NotEvaluated, ReferenceUnavailable, Available, ThermochemistryUnavailable,
            DensityUnavailable, CentralSolveUnavailable, TopologyEvent, MissingMolarMass, NonpositiveLogArgument,
            ActionUnavailable, Nonfinite, InadmissibleTrial, HeldSpecies);
    EPCSAFT_RECORD_AS(module, Countercurrent, "_Countercurrent", stages, fixed_feeds, aqueous_transfer, organic_transfer, volume_m3, link_tolerance, max_sweeps);
    EPCSAFT_RECORD(module, Observation, kind, temperature, pressure, composition, ion_indices, stoichiometry, molality, analytical_solute_molality, finite_solute_molalities,
            reference_composition, branch, problem, final_problem, feed_amount, basis_amount, loading_cap, loading_bounds, loading_grid, reaction, phase, species,
            denominator_phase, denominator_species, mass_basis, observed, form, scale, stability_options, pressure_reference, pressure_ratio, site, solvent, negative_log10, electron_count, pure_branches)
        EPCSAFT_COPIED(Observation, log_terms, countercurrent);
    EPCSAFT_ENUM(module, CheckMetric, AbsoluteDifference, AbsoluteLog10Ratio);
    EPCSAFT_RECORD(module, HydrationHold, reference, lower, upper, energy_tolerance, diameter_tolerance,
            maximum_iterations);
    EPCSAFT_RESULT(module, HoldResult, energy_error, correction, uncertainty, derivative, parameter_derivative,
            iterations, rank);
    EPCSAFT_RESULT(module, EvaluatedCoordinates, parameters, active, physical, map, holds, reaction_laws);
    module.def("reaction_log10_reciprocal", &reaction_log10_reciprocal, "law"_a);
    EPCSAFT_RECORD(module, CheckGroup, name, rows, metric, maximum, mean, baseline, report_only);
    EPCSAFT_RESULT(module, CheckResult, name, unit, status, rows, failed_rows, errors, slopes, maximum, mean, argmax,
            maximum_threshold, mean_threshold, baseline_maximum, baseline_mean, report_only);
    EPCSAFT_RESULT_AS(module, equilibrium::AffineLoading, "AffineLoading", initial, direction, lower, upper, seed, pressure);
    EPCSAFT_RESULT_AS(module, equilibrium::SaturationOperand, "SaturationOperand", quantity, value, error);
    EPCSAFT_RESULT_AS(module, equilibrium::SaturationCandidate, "SaturationCandidate", state, operands);
    EPCSAFT_RESULT_AS(module, equilibrium::SaturationComparison, "SaturationComparison", left, right, identity, operands);
    EPCSAFT_RESULT_AS(module, equilibrium::SaturationNode, "SaturationNode", loading, mismatch, slope, state, estimates, action_cause, prior_start, driver_attempts, action_seconds, estimate_seconds, local_estimates, action_diagnostics);
    EPCSAFT_ENUM_AS(module, equilibrium::RefusedOperation, "RefusedOperation", declaration, central_solve, source_recovery, loading_search, search_node_solve,
            search_node_action, search_node_estimate, search_candidate_solve, search_candidate_estimate, search_candidate_admission,
            search_root_selection, solved_state_action, thermochemistry, density_closure, observation_form);
    EPCSAFT_RESULT_AS(module, equilibrium::SaturationSearch, "SaturationSearch", grid, nodes, rejected_starts, events, candidates, comparisons, causes, groups,
            accepted, first_numerical_failure, brackets, iterations, evaluations, hessian_calls, attempts, complete, declaration, work_at_entry, uniqueness_scope, detection_limits, loading_cap, refusal_convergence, refused_operation);
    EPCSAFT_CLASS(module, Prediction)
        EPCSAFT_SOLVER_OPTIONS(Prediction, PROPERTY_SCOPE)
        EPCSAFT_READONLY(Prediction, analytical_osmotic_coefficient, analytical_osmotic_cause, value, unit, status, message, residual, convergence, branch, stable_root_count,
            requested_tolerance_met, first_numerical_failure, stability, supplied_stability, supplied_available, pressure_reference, stability_raw_gradient, saturation, saturation_loading, endpoint_loading, added_amount, cap_branch, solved, final_solved, component_ids, refusal_convergence, refused_operation)
        .def_prop_ro("mixing", [](const Prediction& p) {
            return p.reference_center ? p.reference_center->mixing : std::nullopt;
        })
        .def_prop_ro("insertion", [](const Prediction& p) {
            return p.insertion ? std::optional{*p.insertion} : std::nullopt;
        })
        .def_prop_ro("countercurrent_stages", [](const Prediction& p) {
            return p.countercurrent ? p.countercurrent->solved : std::vector<std::optional<equilibrium::EquilibriumResult>>{};
        });
    EPCSAFT_RESULT(module, PredictionGradient, value, raw_minimum, status, message, parameter_actions, first_numerical_failure, refusal_convergence, central_value, virial_columns);
    EPCSAFT_ENUM(module, ReactionCoefficient, A, B, C, D, EnthalpyShift, LogShift);
    EPCSAFT_RECORD(module, ReactionCoordinate, name, coefficient, pivot_temperature, log_shifts);
    EPCSAFT_RECORD(module, CoordinateTarget, family, indices, coefficient);
    EPCSAFT_RECORD(module, Coordinate, reaction, origin, scale, lower, upper) EPCSAFT_COPIED(Coordinate, targets);
    EPCSAFT_RECORD(module, DenseAffineBlock, offset, matrix) EPCSAFT_COPIED(DenseAffineBlock, targets)
        .def(nb::init<std::vector<CoordinateTarget>, std::vector<double>, std::vector<double>>(),
             "targets"_a, "offset"_a, "matrix"_a);
    module.def("chebyshev_reciprocal_map", &chebyshev_reciprocal_map,
        "parameters"_a, "targets"_a, "center"_a, "half_width"_a, "reference"_a, "terms"_a);
    EPCSAFT_CLASS(module, CoordinateSet)
        .def(nb::init<>())
        .def(nb::init<std::vector<Coordinate>, std::optional<DenseAffineBlock>>(), "coordinates"_a, "dense"_a = std::nullopt)
        EPCSAFT_COPIED(CoordinateSet, coordinates, dense)
        .def("physical", &CoordinateSet::physical)
        .def("active", [](const CoordinateSet& set) { return set.active_parameters(); })
        .def("tie", [](const CoordinateSet& set) { return set.tie(); })
        .def("start", &CoordinateSet::start, "parameters"_a, "observations"_a = std::vector<Observation>{},
             "thermochemistry"_a = std::optional<ThermochemistryRecord>{}, "calibration_laws"_a = CalibrationLaws{});
    nb::enum_<LossKind>(module, "LossKind").value("None_", LossKind::None).value("Huber", LossKind::Huber)
        .value("SoftLOne", LossKind::SoftLOne).value("Cauchy", LossKind::Cauchy).value("Arctan", LossKind::Arctan);
    EPCSAFT_RECORD(module, FitLoss, kind, scale)
        .def(nb::init<LossKind, double>(), "kind"_a, "scale"_a);
    EPCSAFT_RECORD(module, GaussianPrior, coordinates, mean, covariance, contrasts)
        .def(nb::init<std::vector<std::size_t>, std::vector<double>, std::vector<double>, std::vector<std::vector<double>>>(),
             "coordinates"_a, "mean"_a, "covariance"_a, "contrasts"_a = std::vector<std::vector<double>>{});
    // The two budgets are scientific inputs (ALG-FIT); zero tolerances select the policy defaults.
    auto controls = EPCSAFT_CLASS(module, FitControls)
        .def("__init__", [](FitControls* self, int maximum_iterations, double maximum_elapsed_time_seconds, nb::object function_tolerance,
                         nb::object gradient_tolerance, nb::object parameter_tolerance, int workers, nb::object solver_options, FitLoss loss) {
            FitControls c{bindings::solver_options(solver_options), maximum_iterations, maximum_elapsed_time_seconds, workers, loss};
            for (const auto& [i, value] : {std::pair{policy::function, function_tolerance}, {policy::gradient, gradient_tolerance}, {policy::parameter, parameter_tolerance}})
                bindings::solver_option(c.solver_options, policy::SOLVER_POLICIES[i]->name, value, ALL_SCOPE, true);
            new (self) FitControls(std::move(c));
        }, nb::kw_only(), "maximum_iterations"_a, "maximum_elapsed_time_seconds"_a,
            "function_tolerance"_a.none() = 0.0, "gradient_tolerance"_a.none() = 0.0, "parameter_tolerance"_a.none() = 0.0,
            "workers"_a = 0, "solver_options"_a = nb::none(), "loss"_a = FitLoss{})
        EPCSAFT_SOLVER_OPTIONS(FitControls, ALL_SCOPE)
        EPCSAFT_READWRITE(FitControls, maximum_iterations, maximum_elapsed_time_seconds, workers, loss);
    for (const auto& [name, i] : {std::pair{"function_tolerance", policy::function}, {"gradient_tolerance", policy::gradient}, {"parameter_tolerance", policy::parameter}})
        controls.def_prop_rw(name, [i](const FitControls& c) { return c.solver_options.value(i); }, [i](FitControls& c, nb::object v) {
            bindings::solver_option(c.solver_options, policy::SOLVER_POLICIES[i]->name, v, ALL_SCOPE, true);
        }, nb::for_setter("v"_a.none()));
    EPCSAFT_RESULT(module, TrialFailure, trial, observation, optimizer, status, message, jacobian, parameter_actions, first_numerical_failure, central_value, convergence, virial_columns);
    EPCSAFT_RESULT(module, ProjectedInformation, interest, nuisance, scales, singular_values,
        right_vectors, information, nuisance_rank, rank, rank_floor)
        .def_prop_ro("status", &ProjectedInformation::status);
    EPCSAFT_RESULT(module, ConditionalInformation, data, tangent, augmented, augmented_tangent);
    module.def("project_information", &project_information, "jacobian"_a, "column_scales"_a, "interest"_a,
        "nuisance"_a, "scales"_a, "active_bounds"_a = std::vector<std::size_t>{}, "prior_jacobian"_a = std::vector<double>{});
    EPCSAFT_RESULT(module, FitCovariance, assumption, rank, data_rank, singular_values, left_vectors, right_vectors,
            information_singular_values, information_margin, prior_variance_ratio, prior_contrast_variance_ratio,
            projected_gradient_norm, objective_rows, active_bounds, optimizer, base, physical, variance_factor,
            sandwich_optimizer, sandwich_physical, sandwich_se_ratio)
        .def_prop_ro("status", &covariance_status<FitCovariance>) EPCSAFT_REPR(FitCovariance, "status", "assumption", "rank", "projected_gradient_norm", "variance_factor");
    EPCSAFT_ENUM(module, MeasuredInputKind, Temperature, Pressure, MoleFraction, Molality);
    EPCSAFT_RECORD(module, MeasuredInput, kind, species, sigma, lower, upper, unit);
    EPCSAFT_RECORD(module, MeasurementGroup, rows, dependent_species, feed_total_mol) EPCSAFT_COPIED(MeasurementGroup, inputs);
    EPCSAFT_RECORD(module, MeasurementUncertainty, output_sigma, covariance, correlation) EPCSAFT_COPIED(MeasurementUncertainty, groups);
    EPCSAFT_RESULT(module, InputReconciliation, values, corrections, penalties, jacobian, row_groups, column_groups,
            column_inputs, output_cost, input_cost);
    EPCSAFT_RECORD(module, MinimaxRequest, targets, group_scales, q, tolerance, activity_distance, margin);
    EPCSAFT_RESULT(module, MinimaxRow, kind, row, group, metric, sign, threshold, scale, auxiliary, members);
    EPCSAFT_RESULT(module, MinimaxResult, availability, application_status, solver_status, linear_solver, feasible, stationary, t,
            target_maximum, gap, primal, stationarity, dual_sign, complementarity, point, lower, upper, values,
            physical_values, jacobian, multipliers, physical_multipliers, z_lower, z_upper, physical_z_lower,
            physical_z_upper, lower_distances, upper_distances, hold_multipliers, full_stationarity, root_errors,
            slack_groups, slack_rows, active_lower, active_upper, hold_causes, rows, frozen_checks, ipopt_diagnostics);
    EPCSAFT_RESULT(module, StabilityTransition, observation, previous_optimizer, optimizer, previous_trial, trial,
            previous_classification, classification, kind);
    EPCSAFT_RESULT(module, PredictionUncertainty, value, variance, observation_status, message, sandwich_variance)
        .def_prop_ro("status", &covariance_status<PredictionUncertainty>);
    EPCSAFT_CLASS(module, FitResult)
        EPCSAFT_SOLVER_OPTIONS(FitResult, ALL_SCOPE)
        EPCSAFT_READONLY(FitResult, stability_transitions, stability_predictions, data_cost, stability_cost, prior_cost, target_kind,
            robust_weights, objective_gradient, saturation_predictions, minimax, status, termination, chart, checks, acceptance, optimizer, message, usable, physical,
            parameters, predictions, residuals, weighted_residuals, physical_jacobian, optimizer_jacobian, statuses,
            failures, iterations, residual_evaluations, jacobian_evaluations, trial_failures, iteration_seconds,
            iteration_costs, initial_cost, final_cost, covariance, prediction_uncertainty, reconciliation, rank_records, first_numerical_failure)
        EPCSAFT_REPR(FitResult, "status", "usable", "final_cost", "iterations", "physical");
    module.def("conditional_information", &conditional_information, "result"_a, "interest"_a, "nuisance"_a, "scales"_a);
    EPCSAFT_RESULT(module, RefitStart, status, termination, message, usable, cost, seconds, projected_gradient_norm, rank,
            iterations, residual_evaluations, jacobian_evaluations, optimizer, physical, active_lower,
            active_upper, first_failure, stability_weighted_residuals, information_margin, negative_curvature)
        .def_prop_ro("covariance_status", [](const RefitStart& start) { return covariance_status(start.covariance_outcome); });
    EPCSAFT_RESULT(module, BootstrapRecord, index, process_id, message, multiplicities, starts, selected_start, predictions)
        .def_prop_ro("status", [](const BootstrapRecord& record) { return refit_class(record.outcome); });
    EPCSAFT_RESULT(module, RefitRange, level, missing_cutoff, refit, outer);
    EPCSAFT_RESULT(module, RefitStatistics, missing, mean, standard_deviation, bias, ranges);
    EPCSAFT_CLASS(module, BootstrapResult)
        .def_prop_ro("group_count", &BootstrapResult::group_count)
        EPCSAFT_READONLY(BootstrapResult, start_rule, group_labels, missing, records, selected_counts,
            lower_mass, upper_mass, physical, predictions, physical_covariance, prediction_covariance,
            complete_predictions, base_predictions);
    module.def("bootstrap_multiplicities", &bootstrap_multiplicities, "groups"_a, "draws"_a, "seed"_a);
    module.def("summarize_bootstrap", [](const BootstrapResult& source, const FitResult& base,
        std::vector<BootstrapRecord> records, const std::vector<double>& levels) {
        BootstrapResult result;
        result.start_rule = source.start_rule; result.group_labels = source.group_labels;
        result.selected_counts.resize(source.selected_counts.size()); result.base_predictions = source.base_predictions;
        result.records = std::move(records);
        return summarize_bootstrap(std::move(result), base, levels);
    }, "source"_a, "base"_a, "records"_a, "levels"_a);
    module.def("predict", [](const HelmholtzModel& model, const Observation& observation,
            std::shared_ptr<const equilibrium::PreparedSuppliedTrials> supplied, std::vector<std::string> component_ids,
            const Prediction* start, const equilibrium::EquilibriumWorkLimits* limits, const CalibrationLaws& calibration_laws) {
        core::Scope scope("predict");
        return predict_validated(model, observation, std::move(supplied), start, limits, std::move(component_ids), calibration_laws);
    }, "model"_a, "observation"_a, "supplied_trials"_a = nullptr,
        "component_ids"_a = std::vector<std::string>{}, nb::kw_only(),
        "start"_a = nullptr, "work_limits"_a = nullptr, "calibration_laws"_a = CalibrationLaws{});
    module.def("differentiate", [](const HelmholtzModel& model, const Observation& observation, const CalibrationLaws& calibration_laws) {
        core::Scope scope("differentiate");
        return differentiate(model, observation, predict_validated(model, observation, {}, nullptr, nullptr, {}, calibration_laws), calibration_laws);
    }, "model"_a, "observation"_a, "calibration_laws"_a = CalibrationLaws{});
    module.def("fit", [](const Parameters& parameters, std::optional<ThermochemistryRecord> thermochemistry,
                         ChartInput coordinates, std::vector<Observation> observations,
                         std::vector<double> weights, const FitControls& controls, std::vector<HydrationHold> holds,
                         std::vector<CheckGroup> checks, std::optional<Parameters> baseline, bool singular_vectors,
                         const std::optional<std::vector<std::vector<double>>>& starts, std::optional<int> iterations, std::optional<double> seconds,
                         std::optional<MinimaxRequest> minimax, std::optional<MeasurementUncertainty> uncertainty, std::vector<Observation> prediction_rows,
                         std::vector<std::size_t> groups,
                         const std::optional<std::tuple<const FitResult*, Multiplicities, std::vector<double>>>& bootstrap,
                         std::vector<GaussianPrior> priors, CalibrationLaws calibration_laws) {
        core::Scope scope("fit");
        FitRequest request{parameters, std::move(thermochemistry), chart(std::move(coordinates)), std::move(observations),
                    std::move(weights), controls, std::move(holds), std::move(checks), std::move(baseline), singular_vectors,
                    std::move(minimax), std::move(uncertainty)};
        request.groups = std::move(groups);
        request.priors = std::move(priors);
        request.calibration_laws = std::move(calibration_laws);
        if (bootstrap) {
            const FitResult* base_ptr = std::get<0>(*bootstrap);
            if (!base_ptr) throw std::invalid_argument("bootstrap needs a fitted base result");
            const FitResult base_snapshot = *base_ptr;
            const auto& draws = std::get<1>(*bootstrap);
            const auto& levels = std::get<2>(*bootstrap);
            return nb::cast(fit_entry([&] { return bootstrap_fit(std::move(request), base_snapshot, draws, levels, starts, prediction_rows); }));
        }
        if (starts) return nb::cast(fit_entry([&] {
            return fit_sequence(request, *starts, iterations.value_or(request.controls.maximum_iterations),
                seconds.value_or(request.controls.maximum_elapsed_time_seconds), prediction_rows);
        }));
        return nb::cast(fit_entry([&] { return fit(request, prediction_rows); }));
    }, "parameters"_a, "thermochemistry"_a, "coordinates"_a, "observations"_a,
       "weights"_a, "controls"_a, "holds"_a = std::vector<HydrationHold>{},
       "checks"_a = std::vector<CheckGroup>{}, "baseline"_a = std::nullopt, "singular_vectors"_a = false,
       "starts"_a = std::nullopt, "iterations"_a = std::nullopt, "seconds"_a = std::nullopt,
       "minimax"_a = std::nullopt, "uncertainty"_a = std::nullopt, "prediction_rows"_a = std::vector<Observation>{},
       "groups"_a = std::vector<std::size_t>{}, "bootstrap"_a = std::nullopt, "priors"_a = std::vector<GaussianPrior>{}, "calibration_laws"_a = CalibrationLaws{});
    EPCSAFT_ENUM(module, GlobalSampler, Sobol, LatinHypercube);
    EPCSAFT_RESULT(module, DifferentialEvolution, population, generations, differential_weight, crossover)
        .def(nb::init<std::size_t, std::size_t, double, double>(), "population"_a, "generations"_a, "differential_weight"_a, "crossover"_a);
    EPCSAFT_RESULT(module, GlobalFitControls, sampler, sample_count, seed, de, polish_count, cluster_distance,
        screen_evaluation_budget, maximum_iterations, maximum_elapsed_time_seconds)
        .def(nb::init<GlobalSampler, std::size_t, std::uint64_t, std::optional<DifferentialEvolution>, std::size_t,
            double, std::size_t, int, double>(), "sampler"_a, "sample_count"_a, "seed"_a, "de"_a.none(),
            "polish_count"_a, "cluster_distance"_a, "screen_evaluation_budget"_a, "maximum_iterations"_a,
            "maximum_elapsed_time_seconds"_a);
    EPCSAFT_RESULT(module, GlobalSample, point)
        .def_prop_ro("cost", [](const GlobalSample& sample) { return sample.evaluation.cost; })
        .def_prop_ro("status", [](const GlobalSample& sample) { return sample.evaluation.status; })
        .def_prop_ro("cause", [](const GlobalSample& sample) { return sample.evaluation.cause; })
        .def_prop_ro("stage", [](const GlobalSample& sample) {
            return sample.stage == GlobalSampleStage::Screened ? "screened" : "evolved";
        });
    EPCSAFT_RESULT(module, GlobalPolish, sample, declared_start, fit);
    EPCSAFT_RESULT(module, GlobalMinimum, members, best, cost);
    EPCSAFT_RESULT(module, GlobalFitResult, samples, generations, de_requested_population, successful_screen_samples,
        selected, polished, minima, screen_evaluations, polish_evaluations, declared_start_guarantee_established)
        .def_ro("best_index", &GlobalFitResult::best)
        .def_prop_ro("best", [](const GlobalFitResult& result) -> const FitResult* {
            return result.best ? &result.polished[*result.best].fit : nullptr;
        }, nb::rv_policy::reference_internal)
        .def_prop_ro("de_status", [](const GlobalFitResult& result) {
            return std::array{"not_requested", "insufficient_population", "completed", "stopped"}[std::size_t(result.de_status)];
        })
        .def_prop_ro("budget_stop", [](const GlobalFitResult& result) {
            return std::array{"none", "evaluations", "time"}[std::size_t(result.budget_stop)];
        })
        .def_prop_ro("reproducible", [](const GlobalFitResult& result) { return result.budget_stop != GlobalBudgetStop::Time; });
    module.def("global_fit", [](const Parameters& parameters, std::optional<ThermochemistryRecord> thermochemistry,
        ChartInput coordinates, std::vector<Observation> observations, std::vector<double> weights,
        const FitControls& fit_controls, const GlobalFitControls& controls, std::vector<HydrationHold> holds,
        std::vector<CheckGroup> checks, std::optional<Parameters> baseline, bool singular_vectors,
        std::optional<MinimaxRequest> minimax, std::optional<MeasurementUncertainty> uncertainty,
        std::vector<std::size_t> groups, std::vector<GaussianPrior> priors, CalibrationLaws calibration_laws) {
        auto request = objective_request(parameters, std::move(thermochemistry), std::move(coordinates), std::move(observations),
            std::move(weights), fit_controls, std::move(holds), std::move(minimax), std::move(uncertainty),
            std::move(priors), std::move(calibration_laws));
        request.checks = std::move(checks);
        request.baseline = std::move(baseline);
        request.singular_vectors = singular_vectors;
        request.groups = std::move(groups);
        return fit_entry([&] { return global_fit(std::move(request), controls); });
    }, "parameters"_a, "thermochemistry"_a.none(), "coordinates"_a, "observations"_a, "weights"_a, "fit_controls"_a,
        "controls"_a, "holds"_a, "checks"_a, "baseline"_a.none(), "singular_vectors"_a, "minimax"_a.none(),
        "uncertainty"_a.none(), "groups"_a, "priors"_a, "calibration_laws"_a);
    EPCSAFT_ENUM(module, ProfileNoiseScale, Known, Estimated);
    EPCSAFT_RESULT(module, ProfilePoint, q_k, delta, delta_scaled, optimizer, physical, status, termination, message,
        usable, iterations, trial_failures, stability_cost, stability_penalty_active)
        .def_ro("F_PL", &ProfilePoint::cost);
    EPCSAFT_RESULT(module, ProfileLimit, bracket, interpolated)
        .def_prop_ro("status", [](const ProfileLimit& value) {
            return std::array{"crossed", "open_at_grid_end", "open_at_bound", "unresolved"}[std::size_t(value.kind)];
        });
    EPCSAFT_RESULT(module, ProfileInterval, threshold, lower, upper);
    EPCSAFT_RESULT(module, ProfileResult, base_q, chi_square_calibrated, time_limit_reached, points, intervals,
        largest_delta, lower_minimum_point)
        .def_prop_ro("profile_kind", [](const ProfileResult& result) {
            return std::array{"likelihood", "non_gaussian_likelihood", "robust_score", "penalized", "objective"}[std::size_t(result.kind)];
        })
        .def_prop_ro("lower_minimum_found", [](const ProfileResult& result) { return result.lower_minimum_point.has_value(); });
    module.def("profile_likelihood", [](const Parameters& parameters, std::optional<ThermochemistryRecord> thermochemistry,
        ChartInput coordinates, std::vector<Observation> observations, std::vector<double> weights,
        const FitControls& controls, const FitResult& base, std::size_t coordinate, const std::vector<double>& grid,
        const std::vector<double>& thresholds, ProfileNoiseScale noise_scale, double seconds,
        const std::vector<int>& point_iterations, std::vector<HydrationHold> holds, std::vector<CheckGroup> checks,
        std::optional<Parameters> baseline, std::optional<MinimaxRequest> minimax,
        std::optional<MeasurementUncertainty> uncertainty, std::vector<std::size_t> groups,
        std::vector<GaussianPrior> priors, CalibrationLaws calibration_laws) {
        core::Scope scope("profile_likelihood");
        FitRequest request{parameters, std::move(thermochemistry), chart(std::move(coordinates)), std::move(observations),
            std::move(weights), controls, std::move(holds), std::move(checks), std::move(baseline), false,
            std::move(minimax), std::move(uncertainty)};
        request.groups = std::move(groups);
        request.priors = std::move(priors);
        request.calibration_laws = std::move(calibration_laws);
        return fit_entry([&] {
            return profile_likelihood(request, base, coordinate, grid, thresholds, noise_scale, seconds, point_iterations);
        });
    }, "parameters"_a, "thermochemistry"_a, "coordinates"_a, "observations"_a, "weights"_a, "controls"_a,
        "base"_a, "coordinate"_a, "grid"_a, "thresholds"_a, "noise_scale"_a, "seconds"_a, "point_iterations"_a,
        "holds"_a, "checks"_a, "baseline"_a.none(), "minimax"_a.none(), "uncertainty"_a.none(), "groups"_a,
        "priors"_a, "calibration_laws"_a);
    EPCSAFT_ENUM(module, DesignStatus, Available, OutsideBounds, EvaluationFailed, CandidateNotIndependent, SingularBaseInformation);
    EPCSAFT_RESULT(module, EpsilonConstraint, primary, levels)
        .def(nb::init<std::size_t, std::vector<double>>(), "primary"_a, "levels"_a);
    EPCSAFT_RESULT(module, AugmentedChebyshev, weights, augmentation)
        .def(nb::init<std::vector<std::vector<double>>, double>(), "weights"_a, "augmentation"_a);
    EPCSAFT_RESULT(module, ParetoPoint, message, solver_status, application_status, iterations, failures,
        first_numerical_failure, start, optimizer, physical, f, normalized, primal, stationarity, dual_sign, complementarity, feasible,
        stationary, usable, dominated, ideal_improved, duplicate_of)
        .def_prop_ro("nondominated", &ParetoPoint::nondominated)
        .def_prop_ro("status", [](const ParetoPoint& p) {
            return std::array{"not_run", "solved", "stopped", "unavailable"}[std::size_t(p.status)];
        });
    EPCSAFT_RESULT(module, ParetoResult, anchors, payoff, ideal_estimate, nadir_estimate, scales, no_tradeoff, points)
        .def_prop_ro("stop", [](const ParetoResult& r) {
            return std::array{"none", "time", "iterations", "anchor_failure", "no_tradeoff"}[std::size_t(r.stop)];
        });
    module.def("pareto", [](const Parameters& parameters, std::optional<ThermochemistryRecord> thermochemistry,
        ChartInput coordinates, std::vector<Observation> observations, std::vector<double> weights,
        const FitControls& controls, std::vector<HydrationHold> holds, std::optional<MinimaxRequest> minimax,
        std::optional<MeasurementUncertainty> uncertainty, std::vector<GaussianPrior> priors, CalibrationLaws calibration_laws,
        const ObjectiveGroups& objectives, const ParetoMethod& method, double tolerance, int shared_iterations, double shared_seconds) {
        auto request = objective_request(parameters, std::move(thermochemistry), std::move(coordinates), std::move(observations),
            std::move(weights), controls, std::move(holds), std::move(minimax), std::move(uncertainty), std::move(priors),
            std::move(calibration_laws));
        return fit_entry([&] { return pareto(std::move(request), objectives, method, tolerance, shared_iterations, shared_seconds); });
    }, "parameters"_a, "thermochemistry"_a.none(), "coordinates"_a, "observations"_a, "weights"_a, "controls"_a,
        "holds"_a, "minimax"_a.none(), "uncertainty"_a.none(), "priors"_a, "calibration_laws"_a,
        "objectives"_a, "method"_a, "tolerance"_a, "shared_iterations"_a, "shared_seconds"_a);

    EPCSAFT_ENUM(module, TargetColumnRole, Coordinate, MeasuredInput);
    const auto status = [](const auto& result) { return design_status_name(result.outcome, result.failure); };
    EPCSAFT_RESULT(module, LogTargetResult, outcome, failure, target_kind, data_term, prior_term, log_target,
        column_roles, gradient, base_gradient)
        .def_prop_ro("status", [status](const LogTargetResult& result) { return status(result); });
    EPCSAFT_CLASS(module, LogTargetEvaluator)
        .def("__init__", [](LogTargetEvaluator* self, const Parameters& parameters,
            std::optional<ThermochemistryRecord> thermochemistry, ChartInput coordinates,
            std::vector<Observation> observations, std::vector<double> weights, const FitControls& controls,
            std::vector<HydrationHold> holds, std::optional<MinimaxRequest> minimax,
            std::optional<MeasurementUncertainty> uncertainty, std::vector<GaussianPrior> priors, CalibrationLaws calibration_laws) {
            new (self) LogTargetEvaluator(objective_request(parameters, std::move(thermochemistry), std::move(coordinates),
                std::move(observations), std::move(weights), controls, std::move(holds), std::move(minimax), std::move(uncertainty),
                std::move(priors), std::move(calibration_laws)));
        }, "parameters"_a, "thermochemistry"_a.none(), "coordinates"_a, "observations"_a, "weights"_a, "controls"_a,
            "holds"_a, "minimax"_a.none(), "uncertainty"_a.none(), "priors"_a, "calibration_laws"_a)
        .def("__call__", [](LogTargetEvaluator& evaluator, const std::vector<double>& point) {
            return fit_entry([&] { return evaluator.evaluate(point); });
        }, "point"_a);
    EPCSAFT_RESULT(module, DesignCandidate, observation, weight, measurement_row)
        .def("__init__", [](DesignCandidate* self, Observation observation, double weight, std::optional<std::size_t> measurement_row) {
            new (self) DesignCandidate{std::move(observation), weight, measurement_row};
        }, "observation"_a, "weight"_a = 1.0, "measurement_row"_a = nb::none());
    EPCSAFT_RESULT(module, DesignScore, outcome, failure, row, delta_d, lambda_min, g)
        .def_prop_ro("status", [status](const DesignScore& result) { return status(result); });
    EPCSAFT_RESULT(module, DesignStep, candidate, log_determinant, lambda_min, g);
    EPCSAFT_RESULT(module, DesignResult, outcome, failure, rank, log_determinant, lambda_min, g, candidates, predictions, greedy)
        .def_prop_ro("status", [status](const DesignResult& result) { return status(result); });
    module.def("score_design", [](const Parameters& parameters, std::optional<ThermochemistryRecord> thermochemistry,
        ChartInput coordinates, std::vector<Observation> observations, std::vector<double> weights,
        const FitControls& controls, std::vector<HydrationHold> holds, std::optional<MinimaxRequest> minimax,
        std::optional<MeasurementUncertainty> uncertainty, std::vector<GaussianPrior> priors, CalibrationLaws calibration_laws,
        const std::vector<double>& point, const std::vector<DesignCandidate>& candidates,
        const std::optional<std::vector<DesignCandidate>>& prediction_set, std::size_t greedy_count) {
        auto request = objective_request(parameters, std::move(thermochemistry), std::move(coordinates), std::move(observations),
            std::move(weights), controls, std::move(holds), std::move(minimax), std::move(uncertainty), std::move(priors),
            std::move(calibration_laws));
        return fit_entry([&] { return score_design(std::move(request), point, candidates, prediction_set, greedy_count); });
    }, "parameters"_a, "thermochemistry"_a.none(), "coordinates"_a, "observations"_a, "weights"_a, "controls"_a,
        "holds"_a, "minimax"_a.none(), "uncertainty"_a.none(), "priors"_a, "calibration_laws"_a,
        "point"_a, "candidates"_a, "prediction_set"_a.none(), "greedy_count"_a);
    module.def("observations_at", [](const Parameters& parameters, ChartInput coordinates,
        const std::vector<double>& optimizer, std::vector<HydrationHold> holds, std::vector<Observation> observations,
        const std::vector<double>& errors, std::optional<ThermochemistryRecord> thermochemistry, nb::object solver_options, CalibrationLaws calibration_laws) {
        return observations_at(point_request(parameters, std::move(coordinates), std::move(holds), std::move(observations),
            std::move(thermochemistry), solver_options, std::move(calibration_laws)), optimizer, errors);
    }, "parameters"_a, "coordinates"_a, "optimizer"_a, "holds"_a, "observations"_a,
       "errors"_a, "thermochemistry"_a = std::nullopt, "solver_options"_a = nb::none(), "calibration_laws"_a = CalibrationLaws{});
    EPCSAFT_CLASS(module, ObservationEvaluation)
        EPCSAFT_SOLVER_OPTIONS(ObservationEvaluation, ALL_SCOPE)
        EPCSAFT_READONLY(ObservationEvaluation, data_cost, stability_cost, stability_predictions, saturation_predictions, predictions, gradient, optimizer_gradient, chart,
            residual_optimizer_gradient, statuses, reconciliation, state_densities, reference_values, first_numerical_failure, first_numerical_failure_observation);
    module.def("evaluate_observations", [](const Parameters& parameters, ChartInput coordinates,
        const std::vector<double>& optimizer, std::vector<HydrationHold> holds, std::vector<Observation> observations,
        std::optional<ThermochemistryRecord> thermochemistry, std::optional<MeasurementUncertainty> uncertainty, nb::object solver_options, CalibrationLaws calibration_laws) {
        core::Scope scope("evaluate_observations");
        auto request = point_request(parameters, std::move(coordinates), std::move(holds), std::move(observations),
            std::move(thermochemistry), solver_options, std::move(calibration_laws));
        request.uncertainty = std::move(uncertainty);
        std::vector<std::size_t> rows(request.observations.size()); std::iota(rows.begin(), rows.end(), 0);
        FitResult failures; ObservationEvaluator evaluator(request, failures, rows); ObservationEvaluation out;
        if (!evaluator.evaluate(optimizer, true, out)) throw std::invalid_argument(failures.failures.back().message);
        return out;
    }, "parameters"_a, "coordinates"_a, "optimizer"_a, "holds"_a, "observations"_a,
       "thermochemistry"_a = std::nullopt, "uncertainty"_a = std::nullopt, "solver_options"_a = nb::none(), "calibration_laws"_a = CalibrationLaws{});
    module.def("evaluate_minimax", [](const Parameters& parameters, ChartInput coordinates,
        const std::vector<double>& optimizer, std::vector<HydrationHold> holds, std::vector<Observation> observations,
        std::vector<CheckGroup> checks, std::optional<Parameters> baseline, const MinimaxRequest& minimax,
        std::optional<ThermochemistryRecord> thermochemistry, nb::object solver_options, CalibrationLaws calibration_laws) {
        core::Scope scope("evaluate_minimax");
        auto request = point_request(parameters, std::move(coordinates), std::move(holds), std::move(observations),
            std::move(thermochemistry), solver_options, std::move(calibration_laws));
        request.checks = std::move(checks); request.baseline = std::move(baseline); request.minimax = minimax;
        return fit_entry([&] { return fit_minimax(request, optimizer); });
    }, "parameters"_a, "coordinates"_a, "optimizer"_a, "holds"_a, "observations"_a,
       "checks"_a, "baseline"_a, "minimax"_a, "thermochemistry"_a = std::nullopt, "solver_options"_a = nb::none(), "calibration_laws"_a = CalibrationLaws{});
    module.def("evaluate_coordinates", [](const Parameters& p, const CoordinateSet& c, const std::vector<double>& u,
        const std::vector<HydrationHold>& h, const std::optional<ThermochemistryRecord>& t, nb::object options) {
        return evaluate_coordinates(p, c, u, h, t, point_options(options));
    }, "parameters"_a, "set"_a, "optimizer"_a,
        "holds"_a, "thermochemistry"_a = std::nullopt, "solver_options"_a = nb::none());
    module.def("evaluate_checks", [](const Parameters& stored, std::vector<Observation> observations,
        std::vector<CheckGroup> checks, std::optional<Parameters> baseline, nb::object solver_options, CalibrationLaws calibration_laws) {
        FitRequest request; request.controls.solver_options = point_options(solver_options); request.observations = std::move(observations); request.checks = std::move(checks); request.baseline = std::move(baseline);
        request.calibration_laws = std::move(calibration_laws);
        return evaluate_checks(request, stored);
    }, "stored"_a, "observations"_a, "checks"_a, "baseline"_a = std::nullopt, "solver_options"_a = nb::none(), "calibration_laws"_a = CalibrationLaws{});
}

}  // namespace epcsaft::regression
