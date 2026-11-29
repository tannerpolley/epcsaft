#pragma once

#include "core/bitwise_equal.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "equilibrium/problem.hpp"

#include <numeric>

namespace heat_capacity_checks {
using namespace epcsaft;
using namespace epcsaft::equilibrium;

inline const core::Event& event(const core::Trace& trace, std::string_view name) {
    const auto it = std::find_if(trace.events.begin(), trace.events.end(), [&](const auto& e) { return e.name == name; });
    CHECK(it != trace.events.end());
    return *it;
}

inline bool compare(double a, double f, double ea, double ef, const char* quantity) {
    const double error = std::abs(a - f), tolerance = 1e-12 * std::abs(f);
    const bool conditioned = f != 0.0 && ea > tolerance && ef > tolerance && error <= ea + ef;
    std::printf("adjoint %s %a %a %a %a %d\n", quantity, a, f, ea, ef, int(conditioned && error > tolerance));
    return error <= tolerance || conditioned;
}

inline void paired(const CompiledSystem& compiled, const EquilibriumResult& state, const SolvedStateActionDirection& d,
                   std::string_view cause) {
    using Kind = SolvedStateObservableKind;
    const std::vector<SolvedStateObservable> observables{{Kind::EquilibriumIsobaricHeatCapacity}, {Kind::PhaseMolarDensity}};
    const auto control = solved_state_actions(compiled, state, {{observables.front()}, {d}});
    core::Capture capture(true);
    const auto batch = solved_state_first_actions(compiled, state, observables, {d}).front();
    const auto& result = batch.results.front();
    const auto& expected = control.results.front();
    const auto& dispatch = event(capture.trace(), "heat_capacity_adjoint");
    std::printf("adjoint dispatch %s\n", dispatch.reason.c_str());
    CHECK(dispatch.reason == cause);
    CHECK(result.status == expected.status && result.value && expected.value && core::bitwise_equal(*result.value, *expected.value));
    CHECK(result.action && expected.action);
    if (cause != "admitted") {
        CHECK(core::bitwise_equal(*result.action, *expected.action));
        return;
    }

    SolvedStateActionDirection thermal{1.0, 0.0, std::vector<double>(d.feed_amounts_mol.size()),
                                             std::vector<double>(d.active_parameters.size())};
    const auto action = [&](const std::vector<SolvedStateActionDirection>& directions) {
        return solved_state_actions(compiled, state, {{{Kind::SystemEnthalpy}}, directions});
    };
    const auto mixed = action({thermal, d}), T = action({thermal}), ordinary = action({d});
    const auto& contracted = event(capture.trace(), "heat_capacity_adjoint_contractions").values;
    const auto& linear = event(capture.trace(), "heat_capacity_adjoint_linear").values;
    const double floor = std::numeric_limits<double>::epsilon() / 2.0;
    const double kappa = 2.0 * std::max(linear[3], linear[4]);
    const double eta = std::max({linear[0], linear[1], linear[2], floor});
    const double e = kappa * eta * policy::EQUILIBRIUM_HEAT_CAPACITY_ADJOINT_ERROR_FACTOR.value;
    const auto verify = [&](double a, const SolvedStateActionBatch& reference, const char* quantity) {
        CHECK(reference.results[0].action && reference.diagnostics.condition_estimate && reference.diagnostics.maximum_linear_residual);
        const double f = *reference.results[0].action;
        const double ef = 2.0 * *reference.diagnostics.condition_estimate * *reference.diagnostics.maximum_linear_residual;
        CHECK(compare(a, f, e * std::abs(a), ef * std::abs(f), quantity));
    };
    verify(contracted[1], T, "thermal enthalpy");
    verify(contracted[2], ordinary, "directional enthalpy");
    verify(contracted[0], mixed, "mixed enthalpy");
    CHECK(compare(*result.action, *expected.action, e * std::abs(*result.action),
        2.0 * linear[3] * *mixed.diagnostics.maximum_linear_residual * std::abs(*expected.action), "heat capacity"));
}
}
