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

void unbound_reference_cache() {
    HelmholtzModel model(properties_support::ethane());
    for (int store = 0; store < 3; ++store) {
        ReferenceCache cache;
        if (store == 0) cache.emplace_back();
        if (store == 1) cache.pressures.emplace_back();
        if (store == 2) cache.heat.emplace_back();
        CHECK(!recording_support::refusal([&] { cache.bind(model); }).empty());
    }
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
    b.bind(second);
    b.heat = a.heat;
    const auto reused = predict(second, row, {}, {}, &b);
    CHECK(reused.value == fresh.value);
    CHECK(b.heat.size() == a.heat.size());
    for (std::size_t i = 0; i < a.heat.size(); ++i) {
        CHECK(a.heat[i].gradient);
        b.heat[i].gradient = a.heat[i].gradient;
    }
    CHECK(gradient(second, reused, &b).value == cold.value);
    CHECK(b.heat.size() == 2);
    std::swap(b.heat[0].gradient, b.heat[1].gradient);
    CHECK(gradient(second, reused, &b).value == cold.value);
    for (std::size_t i = 0; i < a.heat.size(); ++i) {
        const auto identity = b.heat[i].identity;
        b.heat[i] = a.heat[i];
        b.heat[i].identity = identity;
    }
    CHECK(gradient(second, reused, &b).value == cold.value);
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
    CHECK(older.value && fresh.value && older.value != fresh.value && a.size() == 1);
    b.bind(second);
    b.push_back(a.front());
    const auto reused = predict(second, row, {}, {}, &b);
    CHECK(reused.value == fresh.value && b.size() == 1 && b.front().second.model == second.identity());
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
    cache.bind(second);
    cache.pressures.emplace_back(ref, older);
    const auto warmed = predict(second, row, {}, {}, &cache);
    CHECK(warmed.pressure_reference && warmed.pressure_reference->value == fresh.value
        && cache.pressures.size() == 1 && cache.pressures.front().second.solved->belongs_to(second));
    auto density = ref;
    density.kind = ObservationKind::PhaseDensity;
    const auto wrong_units = predict(second, density);
    CHECK(wrong_units.value && wrong_units.value != fresh.value);
    cache.pressures.front().second = wrong_units;
    const auto corrected = predict(second, row, {}, {}, &cache);
    CHECK(corrected.pressure_reference && corrected.pressure_reference->value == fresh.value);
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
        {{"native.regression.bootstrap-base-coordinates", "bootstrap"}, bootstrap_coordinates},
    });
}
