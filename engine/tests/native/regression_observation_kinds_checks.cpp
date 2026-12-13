#include "regression_checks_shared.hpp"
#include "one_component_two_density_inputs.hpp"
#include "core/bitwise_equal.hpp"
#include "core/physical_constants.hpp"
#include "core/trace.hpp"

namespace regression_checks {
namespace {
using O = ObservationKind;
using Kind = equilibrium::SolvedStateObservableKind;

FitRequest propane_request() {
    FitRequest request;
    request.parameters = caloric_specification_checks::propane_parameters();
    request.controls = budgeted_controls();
    request.coordinates.coordinates = {
        {{{ParameterFamily::DispersionEnergyOverK, {0}}}, 208.11, 10.0, 188.11, 228.11},
        {{{ParameterFamily::SigmaConstant, {0}}}, 3.6184, 0.1, 3.4184, 3.8184}};
    return request;
}

template<class Value>
void verify_derivative(const std::string& id, const Value& value, double exact, double center) {
    constexpr double step = 5e-3;
    const auto [coarse, fine] = ladder(value, step);
    const double richardson = (4.0 * fine - coarse) / 3.0;
    // Propagate unit rounding at the central value scale through both stencils.
    const double roundoff = 3.0 * EPS * std::abs(center) / step;
    CHECK(agree(id, "dy/du", "native", exact, richardson,
        16.0 * roundoff + 1e-7 * std::abs(exact), 0.0,
        fields({field("coarse", coarse), field("fine", fine), field("step", step), field("roundoff", roundoff)})));
}

void verify_columns(const std::string& id, const FitRequest& request, const ObservationEvaluation& at) {
    const std::size_t columns = request.coordinates.coordinates.size();
    for (std::size_t r = 0; r < request.observations.size(); ++r) {
        for (std::size_t k = 0; k < columns; ++k) {
            const auto value = [&](double h) {
                std::vector<double> u(columns, 0.0);
                u[k] = h;
                const HelmholtzModel model(request.coordinates.apply(request.parameters, u), {}, request.thermochemistry);
                auto calibration = request.calibration_laws;
                const auto& row = request.observations[r];
                if (!calibration.empty()) {
                    std::vector<Observation> rows;
                    request.coordinates.apply(rows, u, true, &calibration);
                }
                const auto prediction = calibration.empty() ? predict(model, row)
                    : predict_validated(model, row, {}, nullptr, nullptr, {}, calibration);
                CHECK(prediction.status == ObservationStatus::Available && prediction.value);
                return *prediction.value;
            };
            verify_derivative(id + "/" + std::to_string(r) + "/" + std::to_string(k), value,
                at.optimizer_gradient[r * columns + k], at.predictions[r]);
        }
    }
}

void check_workers(const FitResult& one, const FitResult& two) {
    CHECK(core::bitwise_equal(one.physical_jacobian, two.physical_jacobian));
    CHECK(core::bitwise_equal(one.optimizer_jacobian, two.optimizer_jacobian));
    for (auto member : {&FitResult::optimizer, &FitResult::physical, &FitResult::predictions, &FitResult::residuals,
                        &FitResult::weighted_residuals, &FitResult::robust_weights, &FitResult::objective_gradient,
                        &FitResult::iteration_costs})
        CHECK(core::bitwise_equal(one.*member, two.*member));
    for (auto member : {&FitResult::initial_cost, &FitResult::final_cost, &FitResult::data_cost,
                        &FitResult::prior_cost, &FitResult::stability_cost})
        CHECK(core::bitwise_equal(one.*member, two.*member));
    CHECK(one.iterations == two.iterations && one.residual_evaluations == two.residual_evaluations
        && one.jacobian_evaluations == two.jacobian_evaluations && one.trial_failures == two.trial_failures);
    CHECK(one.status == two.status && one.termination_kind == two.termination_kind && one.termination == two.termination
        && one.statuses == two.statuses && one.usable == two.usable && one.acceptance == two.acceptance
        && one.message == two.message && one.target_kind == two.target_kind);
    CHECK(one.solver_options.nested_solve == two.solver_options.nested_solve);
    for (std::size_t i = 0; i < policy::SOLVER_POLICIES.size(); ++i) {
        CHECK(one.solver_options.values[i].has_value() == two.solver_options.values[i].has_value());
        CHECK(core::bitwise_equal(one.solver_options.value(i), two.solver_options.value(i)));
    }

    const auto& a = one.covariance;
    const auto& b = two.covariance;
    CHECK(a.outcome == b.outcome && a.assumption == b.assumption && a.rank == b.rank && a.data_rank == b.data_rank
        && a.objective_rows == b.objective_rows && a.active_bounds == b.active_bounds);
    CHECK(core::bitwise_equal(a.projected_gradient_norm, b.projected_gradient_norm));
    for (auto member : {&FitCovariance::singular_values, &FitCovariance::right_vectors, &FitCovariance::left_vectors,
                        &FitCovariance::information_singular_values, &FitCovariance::optimizer, &FitCovariance::physical,
                        &FitCovariance::sandwich_optimizer, &FitCovariance::sandwich_physical})
        CHECK(core::bitwise_equal(a.*member, b.*member));
    CHECK(a.variance_factor.has_value() == b.variance_factor.has_value());
    if (a.variance_factor) CHECK(core::bitwise_equal(*a.variance_factor, *b.variance_factor));
    CHECK(one.rank_records.size() == two.rank_records.size());
    for (std::size_t i = 0; i < one.rank_records.size(); ++i) {
        const auto& left = one.rank_records[i];
        const auto& right = two.rank_records[i];
        CHECK(left.basis == right.basis && left.dimension == right.dimension && left.rank == right.rank
            && core::bitwise_equal(left.threshold, right.threshold));
    }
}

std::pair<FitResult, FitResult> recover(const std::string& id, FitRequest request, const std::vector<double>& start) {
    const std::vector<double> truth(start.size(), 0.0);
    request.observations = observations_at(request, truth, std::vector<double>(request.observations.size(), 0.0));
    request.controls.workers = 1;
    auto result = fit_from_start(request, start);
    CHECK(result.status == "converged" && result.settled() && result.usable);
    request.controls.workers = 2;
    auto parallel = fit_from_start(request, start);
    check_workers(result, parallel);
    CHECK(!result.rank_records.empty() && result.rank_records.front().rank == start.size());
    for (std::size_t k = 0; k < start.size(); ++k) {
        const auto& coordinate = request.coordinates.coordinates[k];
        CHECK(agree(id + "/recovery/" + std::to_string(k), "coordinate", "native",
            coordinate.origin + coordinate.scale * result.optimizer[k], coordinate.origin, 0.0, 1e-6,
            fields({field("optimizer", result.optimizer[k]), field("cost", result.final_cost),
                    field("rank", result.rank_records.front().rank), field("termination", result.termination)})));
    }
    return {std::move(result), std::move(parallel)};
}
}

void check_reference_observations() {
    constexpr auto liquid = DensityBranch::Liquid;
    const auto gamma = O::InfiniteDilutionActivityCoefficient;
    const auto energy = ParameterFamily::DispersionEnergyOverK;
    for (const std::string name : {"binary", "associating", "brine"}) {
        const bool brine = name == "brine", binary = name == "binary";
        FitRequest request;
        request.controls = budgeted_controls();
        request.parameters = binary ? properties_support::neutral_binary() :
            brine ? properties_support::nine_species() : properties_support::associating_binary();
        for (std::size_t i : {0u, 1u}) {
            const auto e = request.parameters.dispersion_energy_over_k[i];
            request.coordinates.coordinates.push_back({{{energy, {i}}}, e, 10., e - 20., e + 20.});
        }
        const double t = binary ? 140. : brine ? 298.15 : 313.15, p = brine ? 1e5 : 2e6;
        const HelmholtzModel model(request.parameters, request.coordinates.active_parameters());
        const auto state = [&](const std::vector<double>& x) { return model.state_at_pressure(t, p, x, liquid, {}, true); };
        Observation row;
        row.temperature = t;
        row.pressure = p;
        row.branch = liquid;
        if (!brine) {
            row.pure_branches = {liquid, liquid};
            const auto mix = state({.5, .5}), a = state({1., 0.}), b = state({0., 1.});
            for (auto kind : {O::ExcessEnthalpy, O::ExcessVolume}) {
                row.kind = kind;
                row.composition = {.5, .5};
                row.scale = kind == O::ExcessEnthalpy ? 100. : 1e-6;
                request.observations.push_back(row);
                const auto read = [&](const State& s) {
                    return kind == O::ExcessEnthalpy ? s.caloric(PropertyObservable::ResidualEnthalpy).value() : s.molar_volume();
                };
                const auto prediction = predict(model, row);
                CHECK(agree(name + "/" + prediction.unit, "excess", prediction.unit.c_str(), prediction.value.value(),
                    read(mix) - .5 * (read(a) + read(b)), 0., 1e-10, fields({field("T", t), field("P", p)})));
                row.composition = {1., 0.};
                row.pure_branches[1] = DensityBranch::Unspecified;
                const auto endpoint = predict(model, row);
                CHECK(endpoint.value == 0. && differentiate(model, row, endpoint).value == std::vector<double>(2, 0.));
                row.pure_branches[1] = liquid;
            }
            row.pure_branches.clear();
        }
        row.composition = brine ? std::vector<double>{.96, 0., 0., .02, .02, 0., 0., 0., 0.} : std::vector<double>{1., 0.};
        row.species = {1};
        row.kind = O::HenryConstant;
        row.scale = p;
        request.observations.push_back(row);
        const auto phi = [](const State& s) { return s.log_fugacity_coefficient.value().at(1).value(); };
        const auto h = predict(model, row);
        CHECK(agree(name + "/H", "H", "Pa", h.value.value(), p * std::exp(phi(state(row.composition))), 0., 1e-10,
            fields({field("T", t), field("P", p)})));
        row.kind = gamma;
        row.scale = 1.;
        request.observations.push_back(row);
        const auto limit = predict(model, row).value.value();
        auto pure = std::vector<double>(row.composition.size());
        pure[1] = 1.;
        const auto denominator = phi(state(pure));
        const auto defect = [&](double x) {
            auto diluted = row.composition;
            for (auto& fraction : diluted) fraction *= 1. - x;
            diluted[1] = x;
            return phi(state(diluted)) - denominator - limit;
        };
        // First-order convergence halves the defect. The quadratic correction shrinks by four.
        const double coarse = defect(1e-3), fine = defect(5e-4), last = defect(2.5e-4);
        CHECK(truth(name + "/dilution", 2 * std::abs(2 * last - fine) < std::abs(2 * fine - coarse)
            && std::abs(2 * fine - coarse) < std::abs(fine) && std::abs(last) < std::abs(fine),
            fields({field("coarse", coarse), field("fine", fine), field("last", last), field("limit", limit)})));
        verify_columns("reference/" + name, request, evaluated_columns(request, {0., 0.}));
        if (binary) {
            auto tied = request;
            auto& coordinates = tied.coordinates.coordinates;
            const auto ratio = coordinates[1].origin / coordinates[0].origin;
            coordinates.resize(1);
            coordinates[0].targets.push_back({energy, {1}, ratio});
            verify_columns("reference/tied", tied, evaluated_columns(tied, {0.}));
            for (const auto& target : request.observations) {
                auto individual = request;
                individual.coordinates.coordinates.resize(1);
                individual.observations = {target, target};
                individual.observations.back().temperature += 2.;
                CHECK(!same_state(individual.observations.front(), individual.observations.back()));
                recover("reference/" + predict(model, target).unit, individual, {.25});
            }
        }
        if (brine) {
            row.kind = O::ExcessEnthalpy;
            row.pure_branches.assign(row.composition.size(), liquid);
            CHECK(predict(model, row).message.find("occupied ion") != std::string::npos);
            row.kind = O::HenryConstant;
            row.composition = pure;
            row.species = {3};
            CHECK(predict(model, row).message.find("neutral solute") != std::string::npos);
        }
    }
    auto ternary = properties_support::neutral_ternary();
    ternary.dispersion_energy_over_k[1] = 0.;
    const HelmholtzModel singular(ternary, {{energy, {1}}, {ParameterFamily::SigmaConstant, {2}}});
    Observation probe;
    probe.temperature = 140.;
    probe.pressure = 1e6;
    probe.composition = {0., 0., 1.};
    probe.branch = liquid;
    probe.species = {1};
    probe.kind = O::HenryConstant;
    const auto center = predict(singular, probe);
    const auto gradient = differentiate(singular, probe, center);
    CHECK(center.value && gradient.central_value == center.value && gradient.status == ObservationStatus::ActionUnavailable);
    CHECK(gradient.parameter_actions.at(0).status == PropertyActionStatus::UnlikeEnergyRoot &&
        !gradient.parameter_actions[0].action && std::isfinite(gradient.value.at(1)));
    const HelmholtzModel neutral(properties_support::neutral_ternary(), {{energy, {2}}});
    probe.species = {0};
    probe.pressure = 1e5;
    auto refused = probe;
    refused.kind = gamma;
    const auto unavailable = predict(neutral, refused);
    CHECK(unavailable.status == ObservationStatus::ReferenceUnavailable && unavailable.message.find("pure liquid") != std::string::npos);
    const auto single = differentiate(neutral, probe, unavailable);
    const auto actions = differentiate_group(neutral, {&refused, &probe}, unavailable);
    CHECK(actions[0].status == unavailable.status && actions[1].status == ObservationStatus::Available);
    CHECK(single.status == ObservationStatus::Available && single.central_value == predict(neutral, probe).value &&
        single.value == actions[1].value);
    CHECK(differentiate(singular, probe, unavailable).status == ObservationStatus::CentralSolveUnavailable);
    auto missing = probe;
    missing.species = {1};
    CHECK(differentiate(neutral, missing, unavailable).status == ObservationStatus::CentralSolveUnavailable);
    missing = probe;
    missing.pressure *= 2.;
    CHECK(differentiate(neutral, missing, unavailable).status == ObservationStatus::CentralSolveUnavailable);
    probe.kind = O::ExcessVolume;
    probe.composition = {.5, 0., .5};
    probe.pure_branches = {liquid, DensityBranch::Unspecified, liquid};
    const auto bad = predict(neutral, probe);
    CHECK(bad.status == ObservationStatus::ReferenceUnavailable && bad.message.find("pure component 0") != std::string::npos);
}

void check_insertion_batch() {
    FitRequest request;
    request.parameters = properties_support::neutral_ternary();
    const auto energy = request.parameters.dispersion_energy_over_k[2];
    request.coordinates.coordinates = {{{{ParameterFamily::DispersionEnergyOverK, {2}}}, energy, 10., energy - 20., energy + 20.}};
    auto h = density(140., 1e5, {0., 0., 1.}, DensityBranch::Liquid);
    h.kind = O::HenryConstant;
    h.form = ResidualForm::Difference;
    h.scale = 1e5;
    h.species = {0};
    auto gamma = h;
    gamma.species = {1};
    gamma.kind = O::InfiniteDilutionActivityCoefficient;
    gamma.scale = 1.;
    auto other = h;
    other.species = {1};
    request.observations = {gamma, h, other, h};
    const HelmholtzModel model(request.parameters, request.coordinates.active_parameters());
    const auto probes = henry_constants(model, h.temperature, h.pressure, h.composition, {0, 1});
    // Adding a Henry-only probe needs neither another background nor a pure liquid.
    core::CalculationWork activity;
    CHECK(predict(model, gamma).value);
    const auto activity_calls = activity.counts().root_calls;
    core::Capture trace;
    core::CalculationWork work;
    const auto at = evaluated_columns(request, {0.});
    const auto insertion_batches = [](const core::Capture& capture) {
        const auto& spans = capture.trace().spans;
        return std::count_if(spans.begin(), spans.end(),
            [](const auto& span) { return std::string_view(span.name) == "henry_constants"; });
    };
    const auto batches = insertion_batches(trace);
    CHECK(truth("insertion/shared-background", batches == 1 && work.counts().root_calls == activity_calls,
        fields({field("batches", batches), field("density_calls", work.counts().root_calls), field("gamma_only", activity_calls)})));
    for (std::size_t i = 0; i < request.observations.size(); ++i) {
        const auto& row = request.observations[i];
        const auto& probe = probes.at(row.species.front());
        const auto& column = probe.parameter_columns.at(0);
        CHECK(at.predictions[i] == (row.kind == O::HenryConstant ? probe.henry_constant_px : probe.log_gamma_infinity));
        CHECK(at.gradient[i] == (row.kind == O::HenryConstant ? column.henry_constant_px : column.log_gamma_infinity));
    }
    auto refused = gamma;
    refused.species = {0};
    gamma.observed = at.predictions[0];
    h.observed = at.predictions[1];
    request.controls = budgeted_controls();
    request.observations = {gamma, h, refused, other, h};
    request.weights = {1., 1., 0., 0., 0.};
    const auto report = fit(request);
    CHECK(report.usable && report.statuses.at(2) == ObservationStatus::ReferenceUnavailable);
    CHECK(report.predictions.at(3) == at.predictions[2] && report.predictions.at(4) == at.predictions[1]);
    request.weights[2] = 1.;
    const auto rejected = fit(request);
    CHECK(!rejected.usable && !rejected.failures.empty() && rejected.failures.front().observation == 2 &&
        rejected.failures.front().status == ObservationStatus::ReferenceUnavailable);

    // A missing pure-liquid reference must not split the post-fit prediction batch.
    request.observations = {h};
    request.weights.clear();
    const auto traced = [&](const std::vector<Observation>& rows) {
        core::Capture capture;
        auto result = fit(request, rows);
        CHECK(result.usable);
        return std::pair{std::move(result.prediction_uncertainty), insertion_batches(capture)};
    };
    std::vector<Observation> pair{refused, h};
    for (const bool columns : {false, true}) {
        if (columns) request.uncertainty.emplace().output_sigma = {1.};
        const auto baseline = traced({}).second;
        const auto [single, control] = traced({h});
        CHECK(control == baseline + 1 && single.at(0).value == h.observed);
        if (columns) CHECK(single[0].variance && *single[0].variance > 0.);
        for (std::size_t bad : {0, 1}) {
            const auto [rows, calls] = traced(pair);
            const auto& missing = rows.at(bad);
            const auto& valid = rows.at(1 - bad);
            CHECK(missing.observation_status == ObservationStatus::ReferenceUnavailable && !missing.value
                && !missing.variance && missing.message.find("pure liquid") != std::string::npos);
            CHECK(valid.observation_status == ObservationStatus::Available && valid.value == single[0].value
                && valid.variance == single[0].variance);
            const auto id = std::string(columns ? "insertion/variance/" : "insertion/prediction/") + std::to_string(bad);
            CHECK(truth(id, calls == control, fields({field("fit", baseline), field("single", control), field("pair", calls)})));
            std::swap(pair[0], pair[1]);
        }
    }
}

void check_permittivity_coordinates() {
    constexpr auto family = ParameterFamily::PermittivityTermCoefficient;
    FitRequest request;
    request.controls = budgeted_controls();
    auto& p = request.parameters;
    p = properties_support::aqueous_electrolyte();
    p.permittivity_form = PermittivityForm::SolventMoleWeighting;
    p.permittivity_solvent = {1, 0, 0};
    p.permittivity_solvent_normalized = true;
    p.relative_permittivity[0] = 60.0;
    p.permittivity_reference_temperature_k[0] = 300.0;
    p.permittivity_term_component = {0, 0};
    p.permittivity_term_power = {2, -1};
    p.permittivity_term_coefficient = {0.002, 4800.0};
    request.coordinates.coordinates = {
        {{{family, {0}}}, 0.002, 0.002, -0.01, 0.01, {}},
        {{{family, {1}}}, 4800.0, 1600.0, 1000.0, 8000.0, {}}};
    constexpr double t = 320.0, pressure = 2e6;
    const std::vector<double> x{0.98, 0.01, 0.01};
    auto epsilon = density(t, pressure, x, DensityBranch::Liquid);
    epsilon.kind = O::BulkRelativePermittivity;
    epsilon.ion_indices = {1, 2};
    epsilon.stoichiometry = {1, 1};
    epsilon.form = ResidualForm::Difference;
    request.thermochemistry = caloric_specification_checks::records(true);
    auto& intervals = request.thermochemistry->component_intervals;
    intervals.resize(p.component_count(), intervals[0]);
    auto rho = density(t, pressure, x, DensityBranch::Liquid);
    auto cp = rho;
    cp.kind = O::IsobaricHeatCapacity;
    cp.form = ResidualForm::Difference;
    auto reference = epsilon;
    reference.kind = O::SolvationGibbsEnergy;
    reference.species = {1};
    reference.composition = {1, 0, 0};
    auto problem = equilibrium_support::flash(3);
    problem.temperature = FreeValue::fixed(t);
    problem.pressure = FreeValue::fixed(pressure);
    problem.feed.values = x;
    request.observations = {epsilon, rho, cp, reference, solved(O::PhaseDensity, problem),
                            solved(O::PhaseBulkRelativePermittivity, problem)};
    const auto at = evaluated_columns(request, {0, 0});
    // Normalizing the only solvent removes its mole-fraction weight.
    CHECK(agree("permittivity/polynomial", "de/dc2", "K^2", at.gradient[0],
        (t - 300) * (t - 300), 0, 1e-10, ""));
    CHECK(agree("permittivity/reciprocal", "de/db", "1/K", at.gradient[1], 1 / t, 0, 1e-10, ""));
    verify_columns("permittivity", request, at);

    // Put the solved-state batch between the two pressure rows so both fit partitions carry active columns.
    std::rotate(request.observations.begin() + 2, request.observations.begin() + 3, request.observations.end());
    for (double temperature : {300.0, 340.0}) {
        request.observations.push_back(epsilon);
        request.observations.back().temperature = temperature;
    }
    request.singular_vectors = true;
    const auto [serial, parallel] = recover("permittivity", request, {-0.4, 0.5});
    const auto& cov = serial.covariance;
    CHECK(cov.outcome == FitCovarianceStatus::Available && cov.optimizer.size() == 4
        && cov.physical.size() == 4 && cov.variance_factor && serial.acceptance == "pass");
    CHECK(serial.statuses == std::vector(request.observations.size(), ObservationStatus::Available));
    CHECK(core::bitwise_equal(serial.chart.physical, parallel.chart.physical)
        && core::bitwise_equal(serial.chart.map, parallel.chart.map)
        && core::bitwise_equal(serial.parameters.permittivity_term_coefficient, parallel.parameters.permittivity_term_coefficient)
        && core::bitwise_equal(serial.chart.parameters.permittivity_term_coefficient, parallel.chart.parameters.permittivity_term_coefficient));
    for (const auto* fit : {&serial, &parallel}) {
        CHECK(fit->rank_records.size() == 1 && !fit->rank_records.front().observation.available
            && !fit->rank_records.front().first_conditioning_warning);
        CHECK(fit->chart.active.size() == 2 && fit->chart.holds.empty() && fit->chart.reaction_laws.empty());
        for (std::size_t k = 0; k < fit->chart.active.size(); ++k) {
            const auto& active = fit->chart.active[k];
            CHECK(active.family == family && active.indices == std::vector{k});
        }
        CHECK(fit->failures.empty() && !fit->first_numerical_failure && !fit->refit_negative_curvature
            && fit->prediction_uncertainty.empty() && !fit->minimax && !fit->reconciliation && fit->checks.empty()
            && fit->saturation_predictions.empty() && fit->stability_predictions.empty() && fit->stability_transitions.empty());
        CHECK(!fit->covariance.information_margin && fit->covariance.sandwich_se_ratio.empty()
            && fit->covariance.prior_variance_ratio.empty() && fit->covariance.prior_contrast_variance_ratio.empty());
    }
    CHECK(truth("permittivity/worker-identity", cov.data_rank == 2,
        fields({field("rows", request.observations.size()), field("initial_cost", serial.initial_cost),
                field("data_cost", serial.data_cost), field("final_cost", serial.final_cost),
                field("data_rank", cov.data_rank), field("projected_gradient_norm", cov.projected_gradient_norm),
                field("status", serial.status), field("termination", serial.termination),
                field("usable", serial.usable), field("acceptance", serial.acceptance),
                field("covariance", covariance_status(cov)), field("physical_covariance", cov.physical),
                field("iterations", serial.iterations),
                field("jacobian_evaluations", serial.jacobian_evaluations), field("residual_evaluations", serial.residual_evaluations)})));

    const HelmholtzModel model(p, request.coordinates.active_parameters());
    const double density_value = at.predictions[1];
    const auto inactive = HelmholtzModel(p).state(t, density_value, x);
    const auto active = model.state(t, density_value, x);
    CHECK(core::bitwise_equal(active.bulk_relative_permittivity, inactive.bulk_relative_permittivity)
        && core::bitwise_equal(active.pressure, inactive.pressure));
    for (std::size_t k : {0U, 1U}) {
        const DensityActionDirection direction{0, 0, {0, 0, 0},
            {{family, {k}, request.coordinates.coordinates[k].scale}}};
        const auto action = model.density_actions(t, density_value, x, {PropertyObservable::Pressure}, {direction});
        verify_derivative("permittivity/pressure/" + std::to_string(k), [&](double h) {
            std::vector<double> u(2);
            u[k] = h;
            return HelmholtzModel(request.coordinates.apply(p, u)).state(t, density_value, x).pressure;
        }, action.results.front().action.value(), inactive.pressure);
    }
    // The same ion law contributes under component mixing but not solvent weighting.
    p.permittivity_term_component[1] = 1;
    p.relative_permittivity = {60.0, 10.0, 10.0};
    const auto selected = request.coordinates.active_parameters();
    CHECK(recording_support::refusal([&] { (void)HelmholtzModel(p, selected); }).find("not consumed") != std::string::npos);
    for (const auto form : {PermittivityForm::ComponentMixing, PermittivityForm::FullSpeciesMoleWeighting}) {
        p.permittivity_form = form;
        const auto state = HelmholtzModel(p, selected).state(t, density_value, x);
        CHECK(agree(form == PermittivityForm::ComponentMixing ? "permittivity/component" : "permittivity/full",
            "de/db_ion", "1/K", state.permittivity_parameter_derivative[1].value(), x[1] / t, 0, 1e-10, ""));
    }
}

void check_response_observations() {
    auto request = propane_request();
    auto thermal = caloric_specification_checks::records(true);
    thermal.component_intervals[0][0].lower = 290.0;
    request.thermochemistry = thermal;
    auto row = density(290.0, 1e6, {1.0}, DensityBranch::Liquid);
    row.form = ResidualForm::Difference;
    row.scale = 1.0;
    for (auto kind : {O::JouleThomson, O::ThermalExpansivity, O::IsothermalCompressibility, O::SpeedOfSound,
                      O::IsobaricHeatCapacity, O::Density, O::ThermalExpansivity}) {
        row.kind = kind;
        request.observations.push_back(row);
    }
    const auto at = evaluated_columns(request, {0.0, 0.0});
    const auto& y = at.predictions;
    CHECK(agree("response/JT", "mu_JT", "K/Pa", y[0], (row.temperature * y[1] - 1.0) / (y[5] * y[4]), 0.0, 1e-10,
        fields({field("alpha_P", y[1]), field("rho", y[5]), field("cp", y[4])})));
    CHECK(y[1] == y[6] && at.gradient[2] == at.gradient[12] && at.gradient[3] == at.gradient[13]);
    const auto& jt = request.observations[0];
    CHECK(same_state(jt, row));
    row.branch = DensityBranch::Vapor;
    CHECK(!same_state(jt, row));

    const HelmholtzModel model(request.parameters, {}, thermal);
    auto center = predict(model, jt);
    ObservationInputDirection temperature;
    temperature.state.temperature_k = 1.0;
    temperature.state.feed_amounts_mol = {0.0};
    const auto actions = differentiate_group(model, {&jt, &request.observations[1]}, center, {}, {temperature});
    CHECK(actions[0].status == ObservationStatus::ActionUnavailable && actions[0].message.find("thermal_boundary") != std::string::npos);
    CHECK(actions[1].status == ObservationStatus::Available && std::isfinite(actions[1].value.at(0)));
    // A pressure solve normally filters unstable roots. Exercise the projection guard at the singular limit.
    center.state->pressure_density_derivative = 0.0;
    project_prediction(model, jt, center);
    CHECK(center.status == ObservationStatus::DensityUnavailable && !center.value && center.message.find("slope") != std::string::npos);

    auto ions = properties_support::aqueous_electrolyte();
    ions.molar_mass_kg_per_mol[1] = 0.0;
    thermal.component_intervals.resize(3, thermal.component_intervals.front());
    const HelmholtzModel brine(ions, {{ParameterFamily::DispersionEnergyOverK, {1}}}, thermal);
    row = jt;
    row.temperature = 298.15;
    row.pressure = 1e5;
    row.composition = {0.96, 0.02, 0.02};
    temperature.state.feed_amounts_mol.resize(3);
    const auto mixed = [&](const HelmholtzModel& fluid, O refused, ObservationStatus cause, O available) {
        auto bad = row, good = row;
        bad.kind = refused;
        good.kind = available;
        const auto failure = predict(fluid, bad);
        const auto witness = predict(fluid, good);
        CHECK(failure.status == cause && !failure.value && witness.status == ObservationStatus::Available);
        const auto expected = differentiate_group(fluid, {&good}, witness, {}, {temperature}).front();
        CHECK(expected.status == ObservationStatus::Available && expected.value.size() == 2);
        std::vector<const Observation*> rows{&bad, &good};
        for (std::size_t rejected : {0, 1}) {
            auto shared = rejected == 0 ? failure : witness;
            const auto group = differentiate_group(fluid, rows, shared, {}, {temperature});
            const auto& valid = group[1 - rejected];
            const auto& invalid = group[rejected];
            CHECK(valid.status == ObservationStatus::Available && valid.value == expected.value);
            CHECK(invalid.status == cause && invalid.message == failure.message && invalid.value.empty());
            project_prediction(fluid, good, shared);
            CHECK(shared.status == ObservationStatus::Available && shared.value == witness.value);
            std::swap(rows[0], rows[1]);
        }
    };
    mixed(brine, O::SpeedOfSound, ObservationStatus::MissingMolarMass, O::JouleThomson);
    const HelmholtzModel no_thermal(request.parameters, {{ParameterFamily::DispersionEnergyOverK, {0}}});
    row = jt;
    temperature.state.feed_amounts_mol.resize(1);
    mixed(no_thermal, O::JouleThomson, ObservationStatus::ThermochemistryUnavailable, O::IsothermalCompressibility);
    mixed(no_thermal, O::SpeedOfSound, ObservationStatus::ThermochemistryUnavailable, O::ThermalExpansivity);

    FitRequest ethane;
    ethane.parameters = properties_support::ethane();
    ethane.controls = budgeted_controls();
    auto& diameter = ethane.coordinates.coordinates.emplace_back();
    diameter.targets = {{ParameterFamily::SigmaConstant, {0}}};
    diameter.origin = ethane.parameters.sigma_constant[0];
    diameter.scale = 0.1;
    auto alpha = jt;
    alpha.branch = DensityBranch::Vapor;
    alpha.kind = O::ThermalExpansivity;
    alpha.observed = predict(HelmholtzModel(ethane.parameters), alpha).value.value();
    auto missing = alpha;
    missing.kind = O::JouleThomson;
    ethane.observations = {alpha};
    const auto traced = [](const FitRequest& fit_request, const std::vector<Observation>& predictions) {
        core::CalculationWork work;
        auto result = fit(fit_request, predictions);
        CHECK(result.usable && work.counts().root_calls > 0);
        return std::pair{std::move(result), work.counts().root_calls};
    };
    const auto baseline = traced(ethane, {}).second;
    auto measured = ethane;
    measured.uncertainty.emplace().output_sigma = {1.0};
    const auto single_solves = traced(measured, {alpha}).second;
    std::vector<Observation> pair{missing, alpha};
    for (std::size_t bad : {0, 1}) {
        auto checks = ethane;
        checks.observations.insert(checks.observations.end(), pair.begin(), pair.end());
        checks.weights = {1, 0, 0};
        const auto [reported, check_solves] = traced(checks, {});
        CHECK(reported.statuses[1 + bad] == ObservationStatus::ThermochemistryUnavailable);
        CHECK(reported.statuses[2 - bad] == ObservationStatus::Available && reported.predictions[2 - bad] == alpha.observed);
        const auto [predicted, prediction_solves] = traced(ethane, pair);
        const auto& refused = predicted.prediction_uncertainty.at(bad);
        const auto& valid = predicted.prediction_uncertainty.at(1 - bad);
        CHECK(refused.observation_status == ObservationStatus::ThermochemistryUnavailable
            && refused.message == "missing_record" && !refused.value && !refused.variance);
        CHECK(valid.observation_status == ObservationStatus::Available && valid.value == alpha.observed);
        const auto [propagated, column_solves] = traced(measured, pair);
        const auto& variance = propagated.prediction_uncertainty.at(1 - bad);
        // One parameter fitted to one measurement reproduces its declared variance.
        const auto id = "response/report/JT-" + std::to_string(bad);
        CHECK(variance.variance && agree(id, "expansivity variance", "1/K^2", *variance.variance, 1.0, 0, 1e-10,
            fields({field("alpha_P", *valid.value), field("cause", refused.message)})));
        CHECK(truth(id + "/work", check_solves == baseline + 1 && prediction_solves == baseline + 1
            && column_solves == single_solves, fields({field("fit", baseline), field("check", check_solves),
                field("prediction", prediction_solves), field("single", single_solves), field("columns", column_solves)})));
        checks.observations = pair;
        checks.weights.clear();
        const auto rejected = fit(checks);
        CHECK(!rejected.usable && rejected.failures.at(0).observation == bad
            && rejected.failures.at(0).status == ObservationStatus::ThermochemistryUnavailable);
        std::swap(pair[0], pair[1]);
    }
}

void check_virial_observations() {
    auto request = propane_request();
    const auto& p = request.parameters;
    request.coordinates.coordinates.push_back({{{ParameterFamily::SegmentCount, {0}}}, p.segment_count[0], 0.1, 1.0, 4.0});
    for (auto kind : {O::SecondVirial, O::ThirdVirial}) {
        auto& row = request.observations.emplace_back();
        row.kind = kind;
        row.temperature = 300.0;
        row.composition = {1.0};
        row.scale = kind == O::SecondVirial ? 1e-4 : 1e-8;
    }
    const auto at = evaluated_columns(request, {0.0, 0.0, 0.0});
    verify_columns("virial/pure", request, at);
    const auto v = HelmholtzModel(p).virial_coefficients(300.0, {1.0});
    CHECK(core::bitwise_equal(at.predictions, std::vector{v.second, v.third}));
    for (std::size_t i : {0u, 1u}) {
        const double expected = (i ? 6.0 : 3.0) * at.predictions[i] / p.sigma_constant[0];
        CHECK(agree(i ? "virial/scaling/C" : "virial/scaling/B", "dy/dsigma", i ? "m6/mol2/A" : "m3/mol/A",
            at.gradient[3 * i + 1], expected, 0.0, 1e-10, fields({field("sigma", p.sigma_constant[0])})));
    }
    auto polar = p;
    polar.segment_count[0] = 2.0;
    polar.dipole_moment_debye = {2.0};
    polar.dipole_count = {1.0};
    const HelmholtzModel capped(polar, request.coordinates.active_parameters());
    const auto owner = capped.virial_coefficients(300.0, {1.0}, false, true);
    for (const auto& row : request.observations) {
        const auto center = predict(capped, row);
        const auto gradient = differentiate(capped, row, center);
        CHECK(center.status == ObservationStatus::Available && gradient.central_value == center.value);
        CHECK(gradient.status == ObservationStatus::ActionUnavailable && gradient.virial_columns.size() == 3);
        CHECK(gradient.virial_columns[2].status == VirialParameterStatus::DipolarChainCap && std::isnan(gradient.value[2]));
        for (std::size_t k : {0u, 1u}) {
            const auto& column = owner.parameter_columns[k];
            CHECK(gradient.value[k] == (row.kind == O::SecondVirial ? column.second : column.third));
        }
    }
    // An occupied polar component with a pair weight below representable range
    // must keep the owner's unresolved limit distinct from an absent component.
    auto binary = properties_support::neutral_binary();
    binary.dipole_moment_debye = {2.0, 0.0};
    binary.dipole_count = {1.0, 0.0};
    const HelmholtzModel trace(binary);
    auto row = request.observations.front();
    row.composition = {0.0, 1.0};
    CHECK(predict(trace, row).status == ObservationStatus::Available);
    row.composition[0] = 1e-200;
    const auto refused = predict(trace, row);
    CHECK(!refused.value && refused.status == ObservationStatus::CentralSolveUnavailable
        && refused.message.find("zero polar pair coefficient") != std::string::npos);
}

static EquilibriumProblem critical_problem() {
    auto problem = equilibrium_support::flash(1);
    problem.temperature = FreeValue::variable(375.0);
    problem.pressure = FreeValue::variable(1e6);
    problem.critical = equilibrium::CriticalDeclaration{5000.0, {}};
    problem.solver_options.values[policy::row] = 1e-11;
    return problem;
}

void check_critical_observations() {
    auto request = propane_request();
    auto problem = critical_problem();
    request.observations = {solved(O::EquilibriumTemperature, problem), solved(O::EquilibriumPressure, problem), solved(O::PhaseDensity, problem)};

    const HelmholtzModel model(request.parameters);
    const auto state = equilibrium::solve_equilibrium(model, problem);
    CHECK(state.success && state.critical);
    const auto at = evaluated_columns(request, {0.0, 0.0});
    CHECK(core::bitwise_equal(at.predictions, std::vector{*state.temperature, *state.pressure, state.molar_densities[0]}));
    const auto& g = at.gradient;
    const double eps = request.parameters.dispersion_energy_over_k[0], sigma = request.parameters.sigma_constant[0];
    for (const auto& [k, expected] : std::vector<std::pair<std::size_t, double>>{
        {0, *state.temperature / eps}, {1, 0.0}, {2, *state.pressure / eps}, {3, -3.0 * *state.pressure / sigma},
        {5, -3.0 * state.molar_densities[0] / sigma}}) {
        CHECK(agree("critical/scaling/" + std::to_string(k), "dy/dtheta", "native", g[k], expected,
            1e-12, 1e-10, fields({field("state", at.predictions)})));
    }
    verify_columns("critical/jacobian", request, at);
    recover("critical", request, {0.2, -0.3});
}

// Manufactured polar records, with the critical chart and derivative ladder used above.
void check_polar_coordinates() {
    using F = ParameterFamily;
    for (bool quad : {false, true}) {
        const auto family = quad ? F::QuadrupoleMoment : F::DipoleMoment;
        const double moment = quad ? 4.0 : 1.5, power = quad ? 5 : 3;
        const std::string id = quad ? "quadrupole" : "dipole";
        const auto declare = [&](Parameters& p) {
            auto& moments = quad ? p.quadrupole_moment_debye_angstrom : p.dipole_moment_debye;
            auto& counts = quad ? p.quadrupole_count : p.dipole_count;
            moments.assign(p.component_count(), 0.0);
            counts.assign(p.component_count(), 0.0);
            moments[0] = moment;
            counts[0] = 1.0;
        };
        auto request = propane_request();
        declare(request.parameters);
        request.coordinates.coordinates[0] = {{{family, {0}}}, moment, 0.5, 0.5, 6.0, {}};
        auto problem = critical_problem();
        request.observations = {solved(O::EquilibriumTemperature, problem), solved(O::EquilibriumPressure, problem)};
        const auto critical = evaluated_columns(request, {0, 0});
        const auto& g = critical.gradient;
        // q = n M^2/(4 pi eps0 k T m sigma^p) stays fixed under this joint dilation.
        for (std::size_t r : {0U, 1U}) {
            const auto value = critical.predictions[r];
            const double action = request.parameters.sigma_constant[0] * g[2*r + 1] + power/2 * moment * g[2*r];
            CHECK(agree(id + (r ? "/Pc" : "/Tc"), "d/dlog(sigma)", r ? "Pa" : "K", action,
                r ? -3 * value : 0.0, r ? 0.0 : 1e-10 * value, 1e-10, fields({field("critical", value)})));
        }
        verify_columns(id + "/critical", request, critical);

        for (const std::string system : {"pure", "associated", "electrolyte"}) {
            const auto tag = id + "/" + system;
            auto test = request;
            auto& p = test.parameters;
            const bool ions = system == "electrolyte";
            if (ions) {
                p = properties_support::aqueous_electrolyte();
                p.permittivity_form = PermittivityForm::DensityTemperature;
                p.dielectric_volume_m3_per_mol[0] = 3.777e-4;
                p.dielectric_temperature_k[0] = 1403;
            } else {
                if (system == "associated") p = pure_saturation_checks::methanol();
                p.sigma_term_component = {0, 0};
                p.sigma_term_amplitude = {0.15, -0.1};
                p.sigma_term_exponent = {-0.003, -0.005};
            }
            declare(p);
            test.thermochemistry = caloric_specification_checks::records(true);
            auto& intervals = test.thermochemistry->component_intervals;
            intervals.resize(p.component_count(), intervals[0]);
            test.coordinates.coordinates[1].origin = p.sigma_constant[0];
            test.coordinates.coordinates[1].lower = 2.0;
            test.coordinates.coordinates.push_back({{{F::SigmaTermAmplitude, {1}}}, p.sigma_term_amplitude[1], 0.2, -2.0, 1.0, {}});
            const std::vector<double> x = ions ? std::vector{0.98, 0.01, 0.01} : std::vector{1.0};
            auto rho = density(300.0, 2e6, x, DensityBranch::Liquid);
            auto cp = rho;
            cp.kind = O::IsobaricHeatCapacity;
            // The manufactured electrolyte can have negative Cp. Verify the signed action.
            cp.form = ResidualForm::Difference;
            test.observations = {rho, cp};
            if (ions) {
                auto epsilon = rho;
                epsilon.kind = O::BulkRelativePermittivity;
                epsilon.ion_indices = {1, 2};
                epsilon.stoichiometry = {1, 1};
                epsilon.form = ResidualForm::Difference;
                auto reference = epsilon;
                reference.kind = O::SolvationGibbsEnergy;
                reference.species = {1};
                reference.composition = {1, 0, 0};
                test.observations.insert(test.observations.end(), {epsilon, reference});
            }
            const auto at = evaluated_columns(test, {0, 0, 0});
            CHECK(agree(tag + "/amplitude", "drho/dA", "mol/m3/A", at.gradient[2],
                std::exp(p.sigma_term_exponent[1] * rho.temperature) * at.gradient[1], 0, 1e-10, ""));
            verify_columns(tag, test, at);
            if (ions) continue;
            // B and C use the neutral vacuum series, independent of the finite-pressure chart.
            const auto virial = HelmholtzModel(p, test.coordinates.active_parameters()).virial_coefficients(300, x, false, true);
            for (auto k : {0U, 2U}) {
                const auto& column = virial.parameter_columns.at(k);
                for (bool third : {false, true}) {
                    const auto value = [&](double h) {
                        std::vector<double> u(3);
                        u[k] = h;
                        const auto v = HelmholtzModel(test.coordinates.apply(p, u)).virial_coefficients(300, x);
                        return third ? v.third : v.second;
                    };
                    const double exact = (third ? column.third : column.second).value() * test.coordinates.coordinates[k].scale;
                    verify_derivative(tag + (third ? "/C/" : "/B/") + std::to_string(k), value, exact,
                        third ? virial.third : virial.second);
                }
            }
            if (system == "pure") {
                // Fit each family on distinct state groups so both worker counts exercise the same rows.
                rho.temperature = 320;
                test.observations.push_back(rho);
                for (auto k : {0U, 2U}) {
                    if (quad && k == 2) continue;
                    auto single = test;
                    single.coordinates.coordinates = {test.coordinates.coordinates[k]};
                    recover(k ? "amplitude" : id, single, {0.2});
                }
            }
        }
    }
}

void check_caloric_observation_kinds() {
    auto request = propane_request();
    const auto problem = pure_saturation(290.0, 8e5);
    auto vaporization = solved(O::EnthalpyOfVaporization, problem, 1);
    vaporization.denominator_phase = 0;
    request.observations = {vaporization};
    const HelmholtzModel model(request.parameters);
    const auto state = equilibrium::solve_equilibrium(model, problem);
    CHECK(state.success && state.topology_event == equilibrium::TopologyEvent::None);
    const auto h = [&](std::size_t phase) {
        return *model.state(*state.temperature, state.molar_densities[phase], {1.0}).caloric(PropertyObservable::ResidualEnthalpy);
    };
    const auto at = evaluated_columns(request, {0.0, 0.0});
    const double latent_heat = at.predictions[0];
    CHECK(agree("vaporization/enthalpy", "delta_h", "J/mol", latent_heat, h(1) - h(0), 1e-12, 1e-10, ""));
    const auto action = equilibrium::solved_state_actions(equilibrium::compile_problem(model, problem), state,
        {{{Kind::Pressure}}, {{1.0, 0.0, {0.0}, {}}}}).results[0];
    CHECK(action.action);
    const double delta_v = 1.0 / state.molar_densities[1] - 1.0 / state.molar_densities[0];
    CHECK(agree("vaporization/clapeyron", "dP/dT", "Pa/K", *action.action, latent_heat / (*state.temperature * delta_v), 0.0, 1e-7, ""));
    verify_columns("vaporization/jacobian", request, at);
    request.coordinates.coordinates.resize(1);
    recover("vaporization", request, {0.2});

    auto cv = density(290.0, 1e6, {1.0}, DensityBranch::Liquid);
    cv.kind = O::IsochoricHeatCapacity;
    CHECK(predict(model, cv).status == ObservationStatus::ThermochemistryUnavailable);
    request = propane_request();
    request.thermochemistry = caloric_specification_checks::records(true);
    request.observations = {cv};
    const HelmholtzModel thermal_model(request.parameters, {}, request.thermochemistry);
    const auto physical = thermal_model.state_at_pressure(cv.temperature, cv.pressure, cv.composition, cv.branch);
    const auto evaluation = evaluated_columns(request, {0.0, 0.0});
    CHECK(agree("isochoric/state", "cv", "J/(mol K)", evaluation.predictions[0],
        *physical.caloric(PropertyObservable::TotalIsochoricHeatCapacity), 1e-12, 1e-10, ""));
    verify_columns("isochoric/jacobian", request, evaluation);
    request.coordinates.coordinates.resize(1);
    recover("isochoric", request, {0.2});
}
}

namespace regression_checks {
void check_cell_potential() {
    FitRequest request;
    request.parameters = properties_support::aqueous_electrolyte();
    // Manufactured HCl fixture reusing the charged geometry of the aqueous property checks.
    request.parameters.molar_mass_kg_per_mol[1] = 0.00100794;
    request.controls = budgeted_controls();
    auto& options = request.controls.solver_options.values;
    options[policy::function] = 1e-16;
    options[policy::gradient] = 1e-14;
    options[policy::parameter] = 1e-12;
    constexpr double molality = 0.1;
    constexpr std::array coefficients{6.0, 120.0, 1.2, 0.0};
    constexpr std::array scales{1.0, 300.0, 1.0, 0.003};
    const std::string name = "HCl cell";
    request.calibration_laws.emplace(name, ReactionLogPolynomial{coefficients[0], coefficients[1], coefficients[2], coefficients[3],
        300.0, 250.0, 450.0, "Harned"});
    for (std::size_t i = 0; i < coefficients.size(); ++i)
        request.coordinates.coordinates.push_back({{}, coefficients[i], scales[i], -HUGE_VAL, HUGE_VAL,
            ReactionCoordinate{name, static_cast<ReactionCoefficient>(i)}});
    const HelmholtzModel model(request.parameters);
    const auto read = [&](const auto& row) {
        return predict_validated(model, row, {}, nullptr, nullptr, {}, request.calibration_laws);
    };
    for (const double temperature : {280.0, 320.0, 370.0}) {
        auto problem = equilibrium_support::flash(3);
        problem.temperature = FreeValue::fixed(temperature);
        const double salt = molality * request.parameters.molar_mass_kg_per_mol[0];
        problem.feed.values = {1.0, salt, salt};
        auto cell = solved(O::CellPotential, problem);
        cell.form = ResidualForm::Difference;
        cell.electron_count = 1.0;
        cell.reaction = name;
        for (const auto ion : {1U, 2U}) {
            auto term = solved(O::PhaseSoluteActivity, problem, 0, {ion});
            term.form = ResidualForm::Difference;
            term.solvent = 0;
            cell.log_terms.emplace_back(1.0, std::move(term));
        }
        request.observations.push_back(cell);
        const auto voltage = read(cell);
        CHECK(voltage.status == ObservationStatus::Available && voltage.value && voltage.solved && voltage.unit == "V");
        Observation gamma;
        gamma.kind = O::MeanIonicActivityCoefficient;
        gamma.temperature = temperature;
        gamma.pressure = problem.pressure.value;
        gamma.composition = {1, 0, 0};
        gamma.ion_indices = {1, 2};
        gamma.stoichiometry = {1, 1};
        gamma.molality = molality;
        gamma.branch = DensityBranch::Liquid;
        const auto mean = predict(model, gamma);
        CHECK(mean.value);
        const auto expected = GAS_CONSTANT_J_PER_MOL_K * temperature / FARADAY_C_PER_MOL
            * (coefficients[0] + coefficients[1] / temperature + coefficients[2] * std::log(temperature / 300.0) - 2 * std::log(molality * *mean.value));
        CHECK(agree("cell/identity/" + std::to_string(temperature), "potential", "V", *voltage.value, expected, 0, 1e-10, ""));
        const auto liquid = equilibrium::solve_equilibrium(model, problem);
        CHECK(liquid.success && core::bitwise_equal(voltage.solved->mole_fractions, liquid.mole_fractions)
            && core::bitwise_equal(voltage.solved->molar_densities, liquid.molar_densities)
            && core::bitwise_equal(voltage.solved->amounts, liquid.amounts));
    }

    auto derivative_request = request;
    derivative_request.coordinates.coordinates.push_back({{{ParameterFamily::DispersionEnergyOverK, {0}}},
        request.parameters.dispersion_energy_over_k[0], 10.0, -HUGE_VAL, HUGE_VAL, {}});
    auto solvent_cell = request.observations.front();
    solvent_cell.electron_count = 2.0;
    solvent_cell.log_terms.emplace_back(-0.5, solved(O::PhaseSolventActivity, solvent_cell.problem, 0, {0}));
    derivative_request.observations.push_back(solvent_cell);
    verify_columns("cell/jacobian", derivative_request, evaluated_columns(derivative_request, std::vector<double>(5, 0.0)));

    request.observations = observations_at(request, std::vector<double>(4, 0.0), std::vector<double>(3, 0.0));
    const auto deficient = fit_from_start(request, {0.2, -0.2, 0.2, 0.1});
    CHECK(truth("cell/deficient", deficient.usable && deficient.covariance.outcome == FitCovarianceStatus::RankDeficient
        && deficient.covariance.rank == 3, fields({field("rank", deficient.covariance.rank)})));
    request.coordinates.coordinates.resize(3);
    request.controls.workers = 1;
    const auto one = fit_from_start(request, {0.2, -0.2, 0.2});
    request.controls.workers = 2;
    const auto two = fit_from_start(request, {0.2, -0.2, 0.2});
    CHECK(one.usable && one.status == "converged" && one.covariance.rank == 3);
    for (std::size_t i = 0; i < one.physical.size(); ++i)
        CHECK(agree("cell/recovery/" + std::to_string(i), "coefficient", "native", one.physical[i],
            coefficients[i], 0, 1e-6, fields({field("cost", one.final_cost)})));
    check_workers(one, two);

    auto invalid = request.observations.front();
    invalid.log_terms.pop_back();
    CHECK(recording_support::refusal([&] { (void)read(invalid); }).find("charge-neutral") != std::string::npos);
    invalid = request.observations.front();
    invalid.electron_count = 0.0;
    CHECK(recording_support::refusal([&] { (void)read(invalid); }).find("electron count") != std::string::npos);
    invalid = request.observations.front();
    invalid.problem.feed.values = {1.0, 0.0, 0.0};
    for (auto& term : invalid.log_terms) term.second.problem = invalid.problem;
    CHECK(recording_support::refusal([&] { (void)read(invalid); }).find("cell activity is nonpositive") != std::string::npos);
    auto collision = request;
    auto colliding_row = solved(O::PhaseDensity, invalid.problem);
    equilibrium::ReactionSpec reaction;
    reaction.name = name;
    colliding_row.problem.reactions.push_back(reaction);
    collision.observations.push_back(colliding_row);
    CHECK(fit(collision).message.find("collides with an equilibrium reaction") != std::string::npos);
    request.coordinates.coordinates.front().reaction = ReactionCoordinate{name, ReactionCoefficient::EnthalpyShift, 300.0};
    CHECK(fit(request).message.find("shift on a calibration law") != std::string::npos);
}
}

int main(int argc, char** argv) {
    using namespace regression_checks;
    return recording_support::run(argc, argv, {
        {{"native.regression.reference-observations", "reference"}, check_reference_observations},
        {{"native.regression.insertion-batch", "insertion-batch"}, check_insertion_batch},
        {{"native.regression.response-observations", "response"}, check_response_observations},
        {{"native.regression.virial-observations", "virial"}, check_virial_observations},
        {{"native.regression.critical-observations", "critical"}, check_critical_observations},
        {{"native.regression.caloric-observation-kinds", "caloric"}, check_caloric_observation_kinds},
        {{"native.regression.polar-coordinates", "polar"}, check_polar_coordinates},
        {{"native.regression.permittivity-coordinates", "permittivity"}, check_permittivity_coordinates},
        {{"native.regression.cell-potential", "cell"}, check_cell_potential},
    });
}
