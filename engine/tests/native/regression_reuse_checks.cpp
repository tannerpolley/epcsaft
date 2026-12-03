#include "regression_checks_shared.hpp"
#include "regression/bootstrap.hpp"

namespace regression_checks {
void density_origin() {
    HelmholtzModel model(properties_support::ethane());
    const auto row = density(200, properties_support::ethane_two_root_pressure, {1}, DensityBranch::Liquid);
    const auto center = predict(model, row);
    CHECK(center.state);
    ObservationInputDirection d;
    d.state.pressure_pa = 1; d.state.feed_amounts_mol = {0};
    const auto action = [&](const Prediction& p) { return differentiate_group(model, {&row}, p, {}, {d}).front(); };
    auto vapor_row = row; vapor_row.branch = DensityBranch::Vapor;
    const auto vapor = predict(model, vapor_row);
    CHECK(vapor.state && vapor.state->molar_density < center.state->molar_density);
    const auto cold = model.pressure_actions(row.temperature, row.pressure, row.composition, row.branch, {},
        {{0, 1, {0}, {}}});
    const auto warm = action(vapor);
    CHECK(cold.density_action.size() == 1 && warm.value == cold.density_action);
    auto absent = center; absent.state.reset();
    CHECK(action(absent).value == cold.density_action);
}

void full_solute_refusal() {
    HelmholtzModel model(properties_support::aqueous_electrolyte());
    Observation row;
    row.kind = ObservationKind::MeanIonicActivityCoefficient;
    row.finite_solute_molalities = std::vector<double>{0, 0.1, 0.1};
    const Prediction missing;
    const auto expected = differentiate(model, row, missing);
    const auto actual = differentiate_group(model, {&row}, missing, {}, {{}}).front();
    CHECK(expected.status != ObservationStatus::Available && actual.status == expected.status && actual.message == expected.message);
}

// Each overload checks public name access in the C++17 test build.
#define CHECK_PRIVATE(Type, member) \
    template<class T> auto exposes_##member(int) -> decltype(&T::member, std::true_type{}); \
    template<class> auto exposes_##member(...) -> std::false_type; \
    static_assert(!decltype(exposes_##member<Type>(0))::value, #Type "::" #member " is public")
CHECK_PRIVATE(ReferenceCache, infinite_dilution);
CHECK_PRIVATE(ReferenceCache, model_);
CHECK_PRIVATE(ReferenceCache, heat);
CHECK_PRIVATE(ReferenceCache, pressures);
CHECK_PRIVATE(ReferenceCache, bind);
CHECK_PRIVATE(ReferenceCache, reaction_columns);
CHECK_PRIVATE(ReferenceCache, previous_initial);
CHECK_PRIVATE(Prediction, initial_heat_endpoint);
CHECK_PRIVATE(Prediction, feed_heat_endpoint);
#undef CHECK_PRIVATE
static_assert(!std::is_base_of_v<std::vector<std::pair<Observation, InfiniteDilutionReference>>, ReferenceCache>);

void unbound_reference_cache() {
    HelmholtzModel model(properties_support::ethane());
    ReferenceCache cache;
    auto row = density(200, properties_support::ethane_two_root_pressure, {1}, DensityBranch::Liquid);
    CHECK(predict(model, row, {}, {}, &cache).value == predict(model, row).value);
}

Observation addition_row() {
    Observation row;
    row.kind = ObservationKind::AdditionEnthalpy;
    row.temperature = 280; row.pressure = 1e5; row.branch = DensityBranch::Vapor;
    row.composition = {1, 0}; row.feed_amount = 0.2;
    auto& p = row.problem;
    p.temperature = FreeValue::fixed(300); p.pressure = FreeValue::fixed(1e5);
    p.feed.values = {1., 1.}; p.phases = {equilibrium_support::phase("V", PhaseKind::Vapor)};
    row.final_problem = p; row.final_problem.feed.values[0] += row.feed_amount;
    return row;
}

HelmholtzModel addition_model() {
    auto thermo = properties_support::p3_record(properties_support::p3_forms()[0].second);
    thermo.component_intervals.resize(2, thermo.component_intervals.front());
    return HelmholtzModel(properties_support::neutral_binary(), {}, thermo);
}

void transplanted_heat_cache() {
    const auto row = addition_row();
    auto parameters = properties_support::neutral_binary();
    parameters.dispersion_energy_over_k[0] *= 1.1;
    auto thermal = properties_support::p3_record(properties_support::p3_forms()[0].second);
    thermal.component_intervals.resize(2, thermal.component_intervals.front());
    const std::vector<ActiveParameter> active = {{ParameterFamily::DispersionEnergyOverK, {0}}};
    const HelmholtzModel first(properties_support::neutral_binary(), active, thermal), second(parameters, active, thermal);
    ReferenceCache a, b;
    const auto first_value = predict(first, row, {}, {}, &a);
    const auto fresh = predict(second, row);
    CHECK(first_value.value && fresh.value && first_value.value != fresh.value);
    const auto gradient = [&](const auto& model, const auto& prediction, ReferenceCache* cache) {
        return differentiate_group(model, {&row}, prediction, {}, {}, {}, cache).front();
    };
    const auto foreign = gradient(first, first_value, &a), cold = gradient(second, fresh, nullptr);
    CHECK(foreign.status == ObservationStatus::Available && cold.status == ObservationStatus::Available && foreign.value != cold.value);
    CHECK(!recording_support::refusal([&] { (void)gradient(second, fresh, &a); }).empty());
    CHECK(!recording_support::refusal([&] { (void)predict(second, row, {}, {}, &a); }).empty());
    for (int pass = 0; pass < 2; ++pass) {
        const auto reused = predict(second, row, {}, {}, &b);
        CHECK(reused.value == fresh.value && gradient(second, reused, &b).value == cold.value);
    }
}

void transplanted_solvent_cache() {
    auto p = properties_support::aqueous_electrolyte();
    HelmholtzModel first(p);
    p.k_ij[1] += 0.02; p.k_ij[3] += 0.02;
    HelmholtzModel second(p);
    Observation row;
    row.kind = ObservationKind::SolvationGibbsEnergy;
    row.temperature = 298.15; row.pressure = 1e5; row.composition = {1, 0, 0};
    row.ion_indices = {1, 2}; row.stoichiometry = {1, 1}; row.species = {1}; row.branch = DensityBranch::Liquid;
    ReferenceCache a, b;
    const auto older = predict(first, row, {}, {}, &a), fresh = predict(second, row);
    CHECK(older.value && fresh.value && older.value != fresh.value);
    CHECK(!recording_support::refusal([&] { (void)predict(second, row, {}, {}, &a); }).empty());
    const auto initial = predict(second, row, {}, {}, &b), reused = predict(second, row, {}, {}, &b);
    CHECK(initial.value == fresh.value && reused.value == fresh.value);
}

void transplanted_pressure_cache() {
    auto p = properties_support::ethane();
    HelmholtzModel first(p);
    p.dispersion_energy_over_k[0] *= 1.02;
    HelmholtzModel second(p);
    Observation row;
    row.kind = ObservationKind::Stability;
    row.problem.temperature = FreeValue::fixed(200); row.problem.pressure = FreeValue::fixed(1e5);
    row.problem.feed.values = {1}; row.problem.phases = {equilibrium_support::phase("V", PhaseKind::Vapor)};
    row.pressure_reference = pure_saturation(200, properties_support::ethane_two_root_pressure);
    row.pressure_ratio = 0.8;
    const auto ref = pressure_reference_row(row);
    const auto older = predict(first, ref), fresh = predict(second, ref);
    CHECK(older.value && fresh.value && older.value != fresh.value);
    ReferenceCache cache;
    const auto primed = predict(first, row, {}, {}, &cache);
    CHECK(primed.pressure_reference && primed.pressure_reference->value == older.value);
    CHECK(!recording_support::refusal([&] { (void)predict(second, row, {}, {}, &cache); }).empty());
    const auto warmed = predict(first, row, {}, {}, &cache);
    CHECK(warmed.pressure_reference && warmed.pressure_reference->value == older.value);
}

void external_capped_seed() {
    auto model = addition_model();
    const auto row = addition_row();
    const auto expected = predict(model, row);
    CHECK(expected.value && expected.final_solved);
    auto previous = expected;
    previous.saturation = std::make_shared<equilibrium::SaturationSearch>();
    previous.saturation->accepted = 0;
    previous.saturation->candidates.push_back({*expected.solved, {}, true});
    previous.cap_branch = "saturation_cap";
    const auto actual = predict(model, row, {}, {}, nullptr, &previous);
    CHECK(actual.value == expected.value);
}

void addition_endpoint() {
    auto model = addition_model();
    const auto row = addition_row();
    const auto all = predict(model, row);
    CHECK(all.value && all.enthalpy_difference);
    auto missing = all;
    missing.enthalpy_difference.reset();
    const auto evaluate = [&](const auto& center) { return differentiate_group(model, {&row}, center).front(); };
    CHECK(evaluate(missing).status == ObservationStatus::ActionUnavailable);
    missing.final_solved.reset(); missing.final_compiled.reset(); missing.final_solved_request.reset();
    const auto unavailable = evaluate(missing);
    CHECK(unavailable.status == ObservationStatus::ActionUnavailable && unavailable.value.empty());
    missing.status = ObservationStatus::ThermochemistryUnavailable;
    missing.message = "unavailable initial enthalpy";
    const auto refused = evaluate(missing);
    CHECK(refused.status == missing.status && refused.message == missing.message && refused.value.empty());
}

void solve_declaration() {
    auto model = addition_model();
    auto row = addition_row(); row.kind = ObservationKind::PhaseDensity;
    const auto center = predict(model, row);
    CHECK(center.value);
    auto other = row; other.problem.temperature.value += 20;
    auto relabelled = center;
    relabelled.solved_request = std::make_shared<const EquilibriumProblem>(other.problem);
    project_prediction(model, other, relabelled);
    CHECK(!relabelled.value && relabelled.status == ObservationStatus::CentralSolveUnavailable);
    auto mismatched = center;
    mismatched.compiled = equilibrium::compile_problem(model, other.problem);
    project_prediction(model, row, mismatched);
    CHECK(!mismatched.value && mismatched.status == ObservationStatus::CentralSolveUnavailable);
    auto changed = center;
    changed.compiled->problem.temperature = other.problem.temperature;
    changed.solved = equilibrium::solve_compiled(*changed.compiled);
    CHECK(changed.solved->has_state() && changed.solved->temperature == other.problem.temperature.value);
    project_prediction(model, row, changed);
    CHECK(!changed.value && changed.status == ObservationStatus::CentralSolveUnavailable);
}

void changed_compiled_feed() {
    auto model = addition_model();
    auto row = addition_row();
    row.kind = ObservationKind::PhaseMoleFraction;
    row.species = {0};
    row.problem.phases.front().support = {0, 1};
    row.problem.phases.front().support_declared = true;
    auto compiled = equilibrium::compile_problem(model, row.problem);
    compiled.n_feed = {1.5, 0.5};
    equilibrium::admit_trial_feed(compiled);
    equilibrium::normalize_trial_feed(compiled);
    const auto changed = equilibrium::solve_compiled(compiled);
    CHECK(changed.has_state());
    const auto cold = predict(model, row);
    const auto reused = predict(model, row, changed, compiled);
    CHECK(cold.value && reused.value);
    std::cout << "altered feed fraction " << changed.mole_fractions.at(0)
              << ", cold " << *cold.value << ", reused " << *reused.value << std::endl;
    CHECK(std::abs(changed.mole_fractions.at(0) - 0.75) <= 1e-12);
    CHECK(std::abs(*cold.value - 0.50) <= 1e-12 && reused.value == cold.value);
    auto projected = cold;
    projected.solved_request = compiled.source_request();
    projected.compiled = compiled;
    projected.solved = changed;
    project_prediction(model, row, projected);
    CHECK(projected.status == ObservationStatus::CentralSolveUnavailable && !projected.value);
}

void bootstrap_coordinates() {
    auto req = intercept_request({300., 310.}, {1.35, 1.395}, {});
    req.uncertainty.reset(); req.groups = {0, 1};
    auto base = fit(req);
    CHECK(base.usable && base.physical.size() == 1);
    base.physical.front() += .1;
    CHECK(!recording_support::refusal([&] { (void)bootstrap_fit(req, base, {{1, 1}}, {.5}); }).empty());
}
}

int main(int argc, char** argv) {
    using namespace regression_checks;
    return recording_support::run(argc, argv, {
        {{"native.regression.density-row-origin", "density"}, density_origin},
        {{"native.regression.full-solute-refusal", "solute"}, full_solute_refusal},
        {{"native.regression.unbound-reference", "unbound"}, unbound_reference_cache},
        {{"native.regression.transplanted-heat", "heat-cache"}, transplanted_heat_cache},
        {{"native.regression.transplanted-solvent", "base-cache"}, transplanted_solvent_cache},
        {{"native.regression.transplanted-pressure", "pressure-cache"}, transplanted_pressure_cache},
        {{"native.regression.external-capped-seed", "seed"}, external_capped_seed},
        {{"native.regression.required-addition-endpoint", "endpoint"}, addition_endpoint},
        {{"native.regression.actual-solve-declaration", "declaration"}, solve_declaration},
        {{"native.regression.changed-compiled-feed", "changed-feed"}, changed_compiled_feed},
        {{"native.regression.bootstrap-base-coordinates", "bootstrap"}, bootstrap_coordinates},
    });
}
