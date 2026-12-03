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

void enthalpy_origin() {
    using namespace equilibrium;
    HelmholtzModel model(equilibrium_support::synthetic_reactive_ternary());
    auto problem = equilibrium_support::synthetic_reactive_problem();
    const auto first = compile_problem(model, problem);
    const auto state = solve_compiled(first);
    CHECK(state.has_state());
    auto wrong_solids = state;
    wrong_solids.solid_amounts.push_back(1.0);
    CHECK(recording_support::refusal([&] { (void)solid_activities(wrong_solids); })
          == "solid activities require the amounts of the declared solid phases");
    HelmholtzModel other_model(equilibrium_support::synthetic_reactive_ternary());
    const auto foreign_state = solve_compiled(compile_problem(other_model, problem));
    CHECK(state.optimizer_state && foreign_state.optimizer_state);
    auto seed = state;
    seed.optimizer_state.reset();
    const auto physical_only = solve_equilibrium(model, problem, seed);
    CHECK(physical_only.has_state() && physical_only.attempt != Attempt::Warm);
    seed.optimizer_state = foreign_state.optimizer_state;
    for (const auto& result : {solve_equilibrium(model, problem, foreign_state),
                               solve_equilibrium(model, problem, seed, {}, first)}) {
        CHECK(result.has_state() && result.attempt == physical_only.attempt);
        CHECK(result.coordinates == physical_only.coordinates);
    }
    CHECK(solve_equilibrium(model, problem, state).attempt == Attempt::Warm);
    auto perturbed = equilibrium_support::synthetic_reactive_ternary();
    for (double& s : perturbed.sigma_constant) s *= 1.1;
    for (double& e : perturbed.dispersion_energy_over_k) e *= 0.9;
    const HelmholtzModel perturbed_model(perturbed);
    auto bubble = problem;
    bubble.phases[1].kind = PhaseKind::Vapor;
    bubble.phases[1].amount = AmountSpec::pinned(0.0);
    bubble.pressure = FreeValue::variable(1.0e5);
    auto target = bubble;
    target.feed.values[0] += 0.05;
    const auto bubble_seed = solve_equilibrium(model, bubble);
    const auto foreign_bubble = solve_equilibrium(perturbed_model, bubble);
    CHECK(bubble_seed.has_state() && bubble_seed.optimizer_state && foreign_bubble.has_state() && foreign_bubble.optimizer_state);
    auto cleared = bubble_seed;
    cleared.optimizer_state.reset();
    auto spliced = bubble_seed;
    spliced.optimizer_state = foreign_bubble.optimizer_state;
    const auto work_local = solve_equilibrium(model, target, bubble_seed, {}, std::size_t{2000});
    const auto work_cleared = solve_equilibrium(model, target, cleared, {}, std::size_t{2000});
    const auto work_spliced = solve_equilibrium(model, target, spliced, {}, std::size_t{2000});
    CHECK(work_local.has_state() && work_local.attempt == Attempt::Warm);
    CHECK(work_cleared.has_state() && work_cleared.attempt != Attempt::Warm);
    CHECK(work_spliced.has_state() && work_spliced.attempt == work_cleared.attempt
          && work_spliced.coordinates == work_cleared.coordinates);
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
        {{"native.equilibrium.enthalpy-origin", "enthalpy"}, enthalpy_origin},
    });
}
