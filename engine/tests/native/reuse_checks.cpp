#include "equilibrium_support.hpp"
#include "properties_support.hpp"
#include "recording_support.hpp"

using namespace epcsaft;

static_assert(!std::is_default_constructible_v<equilibrium::PreparedSuppliedTrials>);
static_assert(!std::is_copy_constructible_v<equilibrium::PreparedSuppliedTrials>);
template<class T, class = void> struct exposes_model : std::false_type {};
template<class T> struct exposes_model<T, std::void_t<decltype(&T::model)>> : std::true_type {};
template<class T, class = void> struct exposes_paths : std::false_type {};
template<class T> struct exposes_paths<T, std::void_t<decltype(&T::paths)>> : std::true_type {};
static_assert(!exposes_model<ReferenceTaylorBatch>::value);
static_assert(!exposes_paths<ReferenceTaylorBatch>::value);

namespace {
void cold_root() {
    HelmholtzModel model(properties_support::ethane());
    PressureRootSlot slot;
    const auto density = [&](double pressure, auto* cache) {
        std::optional<double> rho;
        model.pressure_actions(300, pressure, {1}, DensityBranch::Vapor, {}, {}, cache,
            [&](const auto& action) { rho = action({}).molar_density; });
        CHECK(rho);
        return *rho;
    };
    const double first = density(1e5, &slot);
    const double reused = density(2e5, &slot);
    decltype(slot)* empty = nullptr;
    const double fresh = density(2e5, empty);
    CHECK(fresh != first && reused == fresh && density(2e5, &slot) == fresh);
}

void reference_partial() {
    HelmholtzModel model(properties_support::ethane());
    const auto state = model.state_at_pressure(300, 1e5, {1}, DensityBranch::Vapor);
    const auto partial = [&](const State& s, double t) {
        return reference_partial_from_state(model, t, {1}, {1}, 0, 0, {}, s);
    };
    CHECK(partial(state, 300).action);
    CHECK(!partial(state, 310).action);
    for (double slope : {0., -1., std::numeric_limits<double>::infinity()}) {
        auto singular = state;
        singular.pressure_density_derivative = slope;
        CHECK(!partial(singular, 300).action);
    }
}

void electrolyte_reference() {
    HelmholtzModel model(properties_support::aqueous_electrolyte());
    const std::vector<double> water{1, 0, 0};
    constexpr double t = 298.15, p = 1e5, molality = 0.1;
    const auto ref = infinite_dilution_reference(model, t, p, water, {1, 2}, {1, 1});
    const auto activity = [&](const auto& reference) {
        return electrolyte_activity(model, t, p, water, {1, 2}, {1, 1}, molality, reference);
    };
    const auto center = activity(ref);
    const auto action = [&](const auto& reference, const auto& value) {
        return electrolyte_input_action(model, t, p, water, {1, 2}, {1, 1}, molality, reference, value, {0, 0, 1});
    };
    CHECK(action(ref, center).status == PropertyActionStatus::Available);
    auto stale = ref;
    stale.solvent_state->requested_pressure = 2*p;
    CHECK(!recording_support::refusal([&] { (void)activity(stale); }).empty());
    CHECK(!recording_support::refusal([&] { (void)action(stale, center); }).empty());
    stale = ref;
    stale.solvent_state.reset();
    CHECK(!recording_support::refusal([&] { (void)action(stale, center); }).empty());
    stale = ref;
    stale.pure_solvent_state->temperature += 1;
    CHECK(!recording_support::refusal([&] { (void)activity(stale); }).empty());
    auto different = center;
    different.state.requested_pressure = 2*p;
    CHECK(!recording_support::refusal([&] { (void)action(ref, different); }).empty());
}

void pure_solvent() {
    HelmholtzModel model(properties_support::aqueous_electrolyte());
    const std::vector<double> water{1, 0, 0};
    const auto ref = solvent_reference(model, 298.15, 1e5, water);
    const auto activity = [&](const auto& r) { return solvent_activity(model, 298.15, 1e5, water, r); };
    CHECK(activity(ref).solvent_activity == 1);
    auto stale = ref;
    stale.model.reset();
    CHECK(!activity(stale).solvent_activity);
    stale = ref;
    stale.pure_solvent_state->requested_pressure = 2e5;
    CHECK(!activity(stale).solvent_activity);
}

void phase_point_origin() {
    using namespace equilibrium;
    auto parameters = equilibrium_support::synthetic_reactive_ternary();
    HelmholtzModel first(parameters);
    parameters.dispersion_energy_over_k[0] *= 1.1;
    HelmholtzModel second(parameters);
    auto request = equilibrium_support::synthetic_reactive_problem();
    const auto producer = compile_problem(first, request);
    const auto at = producer.prepare(producer.generic_point());
    CHECK(producer.evaluate_at(at).values == producer.evaluate(at.point).values);
    const auto foreign_model = compile_problem(second, request);
    request.feed.values.front() *= 1.2;
    const auto other_chart = compile_problem(first, request);
    for (const auto* other : {&foreign_model, &other_chart})
        CHECK(!recording_support::refusal([&] { (void)other->evaluate_at(at); }).empty());
}

void enthalpy_origin() {
    using namespace equilibrium;
    HelmholtzModel model(equilibrium_support::synthetic_reactive_ternary());
    auto problem = equilibrium_support::synthetic_reactive_problem();
    const auto first = compile_problem(model, problem);
    const auto state = solve_compiled(first);
    CHECK(state.has_state());
    problem.temperature.value += 1;
    const auto other = compile_problem(model, problem);
    CHECK(recording_support::refusal([&] { (void)solved_state_enthalpy_value(other, state); })
          == "central result does not match the compiled system");
}
}

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.properties.cold-root-origin", "cold-root"}, cold_root},
        {{"native.properties.reference-partial-origin", "partial"}, reference_partial},
        {{"native.properties.electrolyte-reference-closure", "electrolyte"}, electrolyte_reference},
        {{"native.properties.pure-solvent-origin", "solvent"}, pure_solvent},
        {{"native.equilibrium.phase-point-origin", "phase-point"}, phase_point_origin},
        {{"native.equilibrium.enthalpy-origin", "enthalpy"}, enthalpy_origin},
    });
}
