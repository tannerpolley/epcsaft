#pragma once
#include "caloric_specification_shared.hpp"

namespace caloric_specification_checks {
namespace projection {
using K = SolvedStateObservableKind;
using D = SolvedStateActionDirection;
using O = SolvedStateObservable;
using Values = std::vector<double>;

inline void property_selectors(const CompiledSystem& c, const EquilibriumResult& state, const EquilibriumResult& failed) {
    auto t = direction(c);
    t.temperature_k = 1;
    O share, caloric;
    share.kind = K::PhaseFraction;
    share.phase = 0;
    caloric.kind = K::PhaseProperty;
    const O phi{K::PhaseLogFugacityCoefficient, 0, 0};
    CHECK(!failed.has_state());
    for (const auto* center : {&state, &failed}) {
        const auto read = [&](O o) { return solved_state_first_actions(c, *center, {o}, {t}).at(0).results.at(0); };
        for (auto o : {share, phi}) {
            const auto row = read(o);
            CHECK(row.status == (center == &state ? SolvedStateActionStatus::Available : SolvedStateActionStatus::CentralSolveUnavailable));
            o.property = PropertyObservable::IdealEnthalpy;
            CHECK(recording_support::refusal([&] { read(o); }) == "unexpected solved-state observable selector");
        }
        const auto implicit = read(caloric);
        const auto explicit_h = read({K::PhaseProperty, 0, 0, PropertyObservable::IdealEnthalpy});
        CHECK(solved_state_observable_id(caloric) == "phase[0].property/IdealEnthalpy");
        CHECK(implicit.unit == "J/mol" && explicit_h.unit == implicit.unit);
        CHECK(implicit.value == explicit_h.value && implicit.action == explicit_h.action);
        CHECK(implicit.value.has_value() == center->has_state() && implicit.action.has_value() == center->has_state());
    }
}

struct Sample {
    Values values;
    double error;
};

// Same scaled backward-error propagation as the anchored caloric action check.
inline Sample sample(const SolvedStateActionBatch& batch, unsigned order, const Values& independent) {
    const auto& d = batch.diagnostics;
    constexpr double eps = std::numeric_limits<double>::epsilon();
    const double error = d.condition_estimate.value() *
        (std::max({d.central_residual.value(), d.central_floor.value_or(0), eps})
         + order * std::max(d.maximum_linear_residual.value(), eps));
    CHECK(std::isfinite(error));
    Values values;
    for (const auto& r : batch.results) {
        CHECK(r.status == SolvedStateActionStatus::Available && r.action && r.value);
        values.push_back(order ? *r.action : independent.at(values.size()));
    }
    return {values, error};
}

template<class Read>
void ladder(const std::string& prefix, const std::vector<O>& fields, const Sample& exact, double step, Read read) {
    std::vector<Sample> operands;
    for (double h : {4 * step, 2 * step, step}) {
        operands.push_back(read(h));
        operands.push_back(read(-h));
    }
    for (std::size_t j = 0; j < fields.size(); ++j) {
        const auto id = prefix + "/" + solved_state_observable_id(fields[j]);
        const double a = exact.values[j];
        CHECK(std::isfinite(a) && a != 0);
        const auto value = [&](unsigned k) { return operands[k].values[j]; };
        const auto floor = [&](unsigned k) {
            return std::abs(value(k)) * (1e-12 + operands[k].error);
        };
        const double coarse = (value(0) - value(1)) / (8 * step), mid = (value(2) - value(3)) / (4 * step);
        const double fine = (value(4) - value(5)) / (2 * step), refinement = std::abs(fine - mid);
        const double allowance = refinement + exact.error * std::abs(a);
        const auto check = core::difference_check(id, a, value(4), value(5), floor(4), floor(5), step,
                                                  allowance / std::abs(a), 1);
        recording_support::compare_custom(id, "solved projection", "SI", a, fine, "refinement plus operand error",
            check.status == "passed" && std::abs(fine) > allowance + check.roundoff &&
            refinement <= std::abs(mid - coarse) + 2 * check.roundoff, "centered-differences",
            recording_support::fields({recording_support::field("coarse", coarse), recording_support::field("middle", mid),
                recording_support::field("fine_step", step), recording_support::field("roundoff", check.roundoff),
                recording_support::field("allowance", allowance + check.roundoff)}));
    }
}

inline void pinned_inventory() {
    const HelmholtzModel model(properties_support::identical_ethane_pair());
    auto p = equilibrium_support::boundary();
    constexpr double q = 0.25, a = 2, b = 0.2, k = 0.3;
    p.temperature = FreeValue::fixed(180);
    p.phases[1].amount = AmountSpec::pinned(q);
    p.feed.values = {a, b};
    ReactionSpec reaction;
    reaction.stoichiometry = {-2, 1};
    reaction.correlation = ReactionLogPolynomial{std::log(k), 0, 0, 0, 300, 170, 350, "analytic-source"};
    reaction.reference = ReactionReference{std::nullopt, ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
    p.reactions = {reaction};
    p.source_reference = NeutralReferenceDeclaration{0, {0, 1}, 1, {}};
    const auto c = compile_problem(model, p);
    const auto state = solve_compiled(c);
    CHECK(state.success);
    const double xb = 4 * k / std::pow(1 + std::sqrt(1 + 4 * k), 2);
    const double total = (a + 2 * b) / (1 + xb), vapor = q * (a + b);
    compare("pin/vapor", state.amounts[1], vapor, total, 1e-10);
    compare("pin/fluid", state.fluid_amount_mol().value(), total, total, 1e-10);
    auto db = direction(c);
    db.feed_amounts_mol[1] = 1;
    double derivative = -q * a * (1 + xb) / std::pow(a + 2 * b, 2);
    O phi, share, legacy;
    phi.kind = K::PhaseLogFugacityCoefficient;
    share.kind = K::PhaseFraction;
    legacy.kind = K::PhaseMoleFraction;
    const auto read = [&](O o) { return solved_state_actions(c, state, {{o}, {db}}).results.at(0); };
    for (const auto& o : {phi, O{K::PhaseLogFugacityCoefficient}, share, O{K::PhaseFraction}})
        CHECK(recording_support::refusal([&] { read(o); }) == "solved-state observable phase ordinal");
    phi.phase = share.phase = 0;
    CHECK(recording_support::refusal([&] { read(phi); }) == "solved-state observable component ordinal");
    const auto fraction = read(share);
    CHECK(fraction.value && fraction.value == read({K::PhaseFraction, 0}).value);
    phi.component = 0;
    const auto fugacity = read(phi);
    CHECK(fugacity.value && fugacity.value == read({K::PhaseLogFugacityCoefficient, 0, 0}).value);
    share.component = 0;
    CHECK(recording_support::refusal([&] { read(share); }) == "unexpected solved-state observable selector");
    const auto x = read({K::PhaseMoleFraction, 0, 0});
    for (const auto& o : {legacy, O{K::PhaseMoleFraction}}) {
        CHECK(solved_state_observable_id(o) == "phase[0].mole_fraction[0]");
        CHECK(x.value && read(o).value == x.value);
    }
    const std::vector<O> shares{{K::PhaseFraction, 0}, {K::PhaseFraction, 1}};
    for (unsigned order = 1; order <= 3; ++order) {
        const auto batch = solved_state_actions(c, state, {shares, std::vector<D>(order, db)});
        for (unsigned i : {0, 1}) {
            const auto& r = batch.results[i];
            CHECK(r.status == SolvedStateActionStatus::Available);
            const auto id = "pin/" + solved_state_observable_id(r.observable) + "/" + std::to_string(order);
            compare(id + "/value", r.value.value(), i ? vapor / total : 1 - vapor / total, 1, 1e-10);
            compare(id + "/action", r.action.value(), i ? derivative : -derivative, std::abs(derivative), 1e-10);
        }
        ladder("pin/dB" + std::to_string(order), shares, sample(batch, order, {}), 0.001, [&](double h) {
            auto neighbor = p;
            neighbor.feed.values[1] += h;
            const auto system = compile_problem(model, neighbor);
            const auto solved = solve_compiled(system);
            CHECK(solved.success && solved.topology_event == TopologyEvent::None);
            CHECK(solved.molar_densities[0] > solved.molar_densities[1]);
            CHECK(std::abs(solved.amounts[1] - q * (a + b + h)) <= 1e-10 * total);
            CHECK(std::abs(solved.fluid_amount_mol().value() - (a + 2 * (b + h)) / (1 + xb)) <= 1e-10 * total);
            const auto lower = solved_state_actions(system, solved, {shares, std::vector<D>(std::max(1u, order - 1), db)});
            return sample(lower, order - 1, solved.phase_fractions());
        });
        derivative *= -2.0 * (order + 1) / (a + 2 * b);
    }
}

inline void split(const Parameters& parameters, const ThermochemistryRecord& nasa) {
    std::vector<O> fields;
    for (unsigned ph : {0, 1}) {
        for (K k : {K::PhaseCompressibilityFactor, K::PhaseIsothermalCompressibility, K::PhaseIsobaricExpansivity,
                    K::PhaseSpeedOfSound, K::PhaseJouleThomsonCoefficient, K::PhaseFraction})
            fields.push_back({k, ph});
        for (unsigned i : {0, 1}) fields.push_back({K::PhaseLogFugacityCoefficient, ph, i});
        fields.push_back({K::PhaseMolarDensity, ph});
        fields.push_back({K::PhaseMoleFraction, ph, 0});
    }
    CHECK(solved_state_observable_id(fields[5]) == "phase[0].phase_fraction");
    CHECK(solved_state_observable_id(fields[16]) == "phase[1].log_fugacity_coefficient[0]");
    CHECK(solved_state_observable_id(fields[17]) == "phase[1].log_fugacity_coefficient[1]");
    D t;
    t.feed_amounts_mol = {0, 0};
    t.active_parameters = {0};
    D p = t, theta = t;
    t.temperature_k = theta.active_parameters[0] = 1;
    p.pressure_pa = 1e4;
    const std::vector<std::vector<D>> paths{{t}, {p}, {theta}, {t, p}, {t, p, theta}};
    const auto read = [&](const D& axis, double h, const std::vector<D>& path) {
        auto par = parameters;
        par.k_ij[1] = par.k_ij[2] = 0;
        par.dispersion_energy_over_k[0] += h * axis.active_parameters[0];
        const HelmholtzModel model(par, {{ParameterFamily::DispersionEnergyOverK, {0}}}, nasa);
        auto problem = binary();
        problem.feed.values = {1, 1};
        problem.temperature = FreeValue::fixed(450 + h * axis.temperature_k);
        problem.pressure = FreeValue::fixed(692155.2824229583 + h * axis.pressure_pa);
        const auto c = compile_problem(model, problem);
        const auto state = solve_compiled(c);
        CHECK(state.success && state.topology_event == TopologyEvent::None);
        const std::vector<DensityBranch> branches{DensityBranch::Liquid, DensityBranch::Vapor};
        CHECK(state.identified_phase_states(c) == branches);
        Values independent;
        const auto pressure = solved_state_actions(c, state, {{{K::Pressure}, {K::PhasePressure, 0}, {K::PhasePressure, 1}}, {p}});
        CHECK(pressure.results[0].value == state.pressure && pressure.results[0].action == p.pressure_pa);
        for (unsigned i : {0, 1}) {
            const auto x = state.mole_fractions.begin() + 2 * i;
            const auto rho = state.molar_densities[i];
            const auto s = model.state(*state.temperature, rho, {x[0], x[1]}, true);
            const auto& phi = s.log_fugacity_coefficient.value();
            independent.insert(independent.end(), {s.compressibility_factor, s.isothermal_compressibility.value(),
                s.isobaric_expansivity.value(), s.speed_of_sound.value(), s.joule_thomson_coefficient.value(),
                state.amounts[i] / (state.amounts[0] + state.amounts[1]), phi[0].value(), phi[1].value(), rho, x[0]});
            CHECK(std::abs(s.pressure - *state.pressure) <= 1e-10 * *state.pressure);
            CHECK(std::abs(pressure.results[i + 1].value.value() - s.pressure) <= 1e-10 * *state.pressure);
        }
        const auto batch = solved_state_actions(c, state, {fields, path.empty() ? std::vector<D>{t} : path});
        auto result = sample(batch, path.size(), independent);
        if (!h) {
            const auto prefix = "split/" + std::to_string(path.size()) + "/";
            if (path.size() == 1 && axis.temperature_k)
                for (std::size_t j = 0; j < fields.size(); ++j)
                    compare(prefix + solved_state_observable_id(fields[j]), batch.results[j].value.value(),
                            independent[j], std::abs(independent[j]), 1e-10);
            CHECK(std::abs(result.values[5] + result.values[15]) <= 1e-12);
            CHECK(batch.diagnostics.maximum_energy_order == path.size() + 2);
            auto perm = path;
            for (std::size_t k = 1; k < path.size(); ++k) {
                std::rotate(perm.begin(), perm.begin() + 1, perm.end());
                const auto other = sample(solved_state_actions(c, state, {fields, perm}), path.size(), independent);
                for (std::size_t j = 0; j < fields.size(); ++j)
                    recording_support::compare(prefix + "permutation" + std::to_string(k) + "/" + solved_state_observable_id(fields[j]),
                        "mixed action", batch.results[j].unit.c_str(), other.values[j], result.values[j],
                        recording_support::Rule::ReferenceScale, 1e-12 * std::abs(independent[j]), 1e-10, "permutation");
            }
        }
        return result;
    };
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const auto& path = paths[i];
        const auto& axis = path.back();
        const auto exact = read(axis, 0, path);
        const std::vector<D> lower(path.begin(), path.end() - 1);
        ladder("split/path" + std::to_string(i), fields, exact, 0.01, [&](double h) { return read(axis, h, lower); });
    }
}
}  // namespace projection
}  // namespace caloric_specification_checks
