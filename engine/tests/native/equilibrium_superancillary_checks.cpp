#include "equilibrium/superancillary.hpp"
#include "equilibrium_support.hpp"
#include "caloric_specification_inputs.hpp"

#include <chrono>
#include <fstream>
#include <iomanip>
#include <random>

namespace equilibrium_checks {
namespace {

using namespace epcsaft;
using namespace epcsaft::equilibrium;
using Clock = std::chrono::steady_clock;
using Four = std::array<double, 4>;

struct Fluid final {
    const char* name;
    double lower;
    Parameters parameters;
};

Parameters packet_pure(double segments, double sigma, double dispersion, double mass,
                       double association_energy = 0.0, double association_volume = 0.0) {
    auto p = properties_support::parameters(1);
    p.segment_count = {segments};
    p.sigma_constant = {sigma};
    p.dispersion_energy_over_k = {dispersion};
    p.molar_mass_kg_per_mol = {mass};
    if (association_energy > 0.0) {
        p.site_component = {0, 0};
        p.site_multiplicity = {1, 1};
        p.association_active = {0, 1, 1, 0};
        p.association_energy_over_k = {0, association_energy, association_energy, 0};
        p.association_volume = {0, association_volume, association_volume, 0};
    }
    return p;
}

std::array<Fluid, 5> fluids() {
    // Packet parameters.json SHA256:
    // feos-gross-sadowski-2002/1 10c9e8fb1a65c4e063b34165ef56590e3b6282cbcbbb1de990978c022e80bd73
    // mea-co2-h2o-nine-species-estimation/5 1ba95275f9e23264250e891aee3d6284d801f73205dad255101e6561b29aee5f
    // gross-2005/1 b443666c4e8f29e56a863be8b183819d23a0675df78aebb2553f548c0c70a5ab
    auto carbon_dioxide = packet_pure(1.5131, 3.1869, 163.33, 0.04401);
    carbon_dioxide.quadrupole_moment_debye_angstrom = {4.4};
    carbon_dioxide.quadrupole_count = {1.0};
    return {{
        {"water", 550, packet_pure(1.0656, 3.0007, 366.51, 0.018015, 2500.7, 0.034868)},
        {"ethanol", 430, packet_pure(2.3827, 3.1771, 198.24, 0.046069, 2653.4, 0.032384)},
        {"MEA", 550, packet_pure(3.0353, 3.0435, 277.174, 0.06108, 2586.3, 0.036287)},
        {"CO2", 240, std::move(carbon_dioxide)},
        {"propane", 285, caloric_specification_checks::propane_parameters()},
    }};
}

CompiledSystem fixed_temperature_cell(const HelmholtzModel& model, double temperature) {
    auto request = equilibrium_support::flash(1);
    request.temperature = FreeValue::fixed(temperature);
    request.pressure = FreeValue::variable();
    request.phases.push_back(equilibrium_support::phase("V", PhaseKind::Vapor, AmountSpec::pinned(0)));
    return compile_problem(model, request);
}

void print_four(const char* label, const Four& values) {
    std::printf("%s % .8e % .8e % .8e % .8e\n", label, values[0], values[1], values[2], values[3]);
}

bool qualify(const Fluid& fluid, std::ofstream& retained) {
    const HelmholtzModel model(fluid.parameters);
    const auto s = build_superancillary(model, fluid.lower);
    const auto& stats = s.build_stats();
    std::printf("%s build %.8f s, %zu driver solves, %zu intervals, precision %zu–%zu bits. %s\n",
        fluid.name, stats.build_seconds, stats.driver_solves, stats.intervals,
        stats.minimum_precision_bits, stats.maximum_precision_bits, s.stop_reason().c_str());
    if (!s.domain()) return false;

    const auto domain = *s.domain();
    const double theta = domain.T_max / domain.T_critical;
    std::printf("domain %.12f %.12f K, Tc %.12f K, theta %.15f\n", domain.T_min, domain.T_max, domain.T_critical, theta);
    bool passed = true;
    if (std::string(fluid.name) == "propane")
        passed = theta + std::numeric_limits<double>::epsilon() >= 0.999
            && superancillary_densities(model, domain.T_max).has_value();

    CHECK(s.at_temperature(domain.T_min).value->P_sat == domain.P_min);
    CHECK(s.at_temperature(domain.T_max).value->P_sat == domain.P_max);
    CHECK(s.temperature_at_pressure(domain.P_min).value == domain.T_min);
    CHECK(s.temperature_at_pressure(domain.P_max).value == domain.T_max);
    for (const double t : {std::nextafter(domain.T_min, 0.0), std::nextafter(domain.T_max, INFINITY),
             std::nextafter(domain.T_critical, INFINITY), std::numeric_limits<double>::quiet_NaN()})
        CHECK(s.at_temperature(t).cause == SuperancillaryQueryCause::OutsideCertifiedDomain);
    for (const double p : {std::nextafter(domain.P_min, 0.0), std::nextafter(domain.P_max, INFINITY)})
        CHECK(s.temperature_at_pressure(p).cause == SuperancillaryQueryCause::OutsideCertifiedDomain);

    // Each fluid has 1,000 independent fixed-seed temperatures. Sorting supplies the
    // reference driver a preceding independent solution as a start.
    std::mt19937_64 random(477);
    std::array<double, 1000> temperatures{};
    for (double& t : temperatures)
        t = domain.T_min + std::ldexp(double(random() >> 11), -53) * (domain.T_max - domain.T_min);
    std::sort(temperatures.begin(), temperatures.end());
    const auto original = fixed_temperature_cell(model, domain.T_min);
    std::optional<EquilibriumResult> previous;
    Four discrepancies{}, uncertainties{}, combined{};
    std::array<double, temperatures.size()> pressures{};
    std::size_t unresolved = 0, missed = 0;
    double last_pressure = domain.P_min;
    for (std::size_t i = 0; i < temperatures.size(); ++i) {
        const double t = temperatures[i];
        const auto compiled = original.at_temperature(t);
        auto solved = solve_saturation(compiled, previous, true);
        const auto reference = saturation_reference_uncertainty(compiled, solved);
        const auto query = s.at_temperature(t);
        CHECK(query.value);
        const auto value = *query.value;
        CHECK(value.rho_L > value.rho_V && value.rho_V > 0.0 && value.P_sat > last_pressure && value.P_sat < domain.P_max);
        last_pressure = value.P_sat;
        if (!reference.uncertainty) {
            ++unresolved;
            if (unresolved <= 3) std::printf("reference refused at %.17g K: %s\n", t, reference.cause.c_str());
            if (retained.is_open()) retained << fluid.name << ',' << t << ",unresolved," << std::quoted(reference.cause) << '\n';
            continue;
        }
        pressures[i] = *solved.pressure;
        const auto inverse = s.temperature_at_pressure(pressures[i]);
        if (!inverse.value) {
            ++missed;
            if (retained.is_open()) retained << fluid.name << ',' << t << ",pressure_refused," << pressures[i] << '\n';
            previous = std::move(solved);
            continue;
        }
        const Four actual{value.rho_L, value.rho_V, value.P_sat, *inverse.value};
        const Four exact{solved.molar_densities[0], solved.molar_densities[1], pressures[i], t};
        bool point_passed = true;
        Four discrepancy{};
        for (std::size_t k = 0; k < 4; ++k) {
            discrepancy[k] = std::abs(actual[k] - exact[k]) / std::abs(exact[k]);
            const double uncertainty = (*reference.uncertainty)[k];
            const double error = discrepancy[k] + uncertainty;
            point_passed &= std::isfinite(error) && error <= policy::SUPERANCILLARY_RELATIVE_ERROR.value;
            discrepancies[k] = std::max(discrepancies[k], discrepancy[k]);
            uncertainties[k] = std::max(uncertainties[k], uncertainty);
            combined[k] = std::max(combined[k], error);
        }
        if (retained.is_open()) {
            retained << fluid.name << ',' << t << ',' << (point_passed ? "pass" : "miss");
            for (const auto& column : {exact, actual, discrepancy, *reference.uncertainty})
                for (double datum : column) retained << ',' << datum;
            retained << '\n';
        }
        missed += !point_passed;
        previous = std::move(solved);
    }
    print_four("discrepancy", discrepancies);
    print_four("uncertainty", uncertainties);
    print_four("combined   ", combined);
    std::printf("holdouts %zu, unresolved %zu, missed %zu\n", temperatures.size(), unresolved, missed);

    if (retained.is_open() && unresolved == 0 && missed == 0) {
        std::array<double, 5> driver_times{}, query_times{}, forward_times{};
        double checksum = 0.0;
        constexpr std::size_t samples = 1000000, timed_states = 100;
        const auto at_index = [&](std::size_t i) { return (i % timed_states) * (temperatures.size() / timed_states); };
        for (std::size_t repeat = 0; repeat < query_times.size(); ++repeat) {
            std::optional<EquilibriumResult> warm;
            auto begin = Clock::now();
            for (std::size_t i = 0; i < timed_states; ++i) {
                const auto j = at_index(i);
                const auto compiled = original.at_temperature(temperatures[j]);
                auto state = solve_saturation(compiled, warm, true);
                CHECK(state.success && state.pressure && std::abs(*state.pressure - pressures[j]) <= 1e-12 * pressures[j]);
                checksum += *state.pressure + state.molar_densities[0] + state.molar_densities[1];
                warm = std::move(state);
            }
            driver_times[repeat] = std::chrono::duration<double>(Clock::now() - begin).count() / timed_states;

            begin = Clock::now();
            for (std::size_t i = 0; i < samples; ++i) {
                const auto at = s.at_temperature(temperatures[at_index(i)]).value;
                checksum += at->P_sat + at->rho_L + at->rho_V;
            }
            const auto middle = Clock::now();
            for (std::size_t i = 0; i < samples; ++i)
                checksum += *s.temperature_at_pressure(pressures[at_index(i)]).value;
            const auto end = Clock::now();
            forward_times[repeat] = std::chrono::duration<double>(middle - begin).count() / samples;
            query_times[repeat] = forward_times[repeat] + std::chrono::duration<double>(end - middle).count() / samples;
        }
        CHECK(std::isfinite(checksum) && checksum > 0.0);
        const auto summarize = [](auto& times, const char* label) {
            std::sort(times.begin(), times.end());
            std::printf("%s %.8e seconds, range %.8e %.8e\n", label, times[2], times.front(), times.back());
        };
        summarize(driver_times, "refined driver");
        summarize(forward_times, "forward");
        summarize(query_times, "forward and inverse");
        const double speedup = driver_times[2] / forward_times[2];
        const double break_even = std::ceil(stats.build_seconds / (driver_times[2] - forward_times[2]));
        std::printf("speedup %.2f, break-even %.0f, checksum %.8e\n", speedup, break_even, checksum);
    }
    return passed && unresolved == 0 && missed == 0;
}

} // namespace

void check_superancillary() {
    namespace cheb = properties::chebyshev;
    cheb::Series ordered_endpoints_with_turn{};
    ordered_endpoints_with_turn[1] = 1.0;
    ordered_endpoints_with_turn[3] = 0.5;
    CHECK(cheb::evaluate(ordered_endpoints_with_turn.data(), -1.0) < cheb::evaluate(ordered_endpoints_with_turn.data(), 1.0));
    CHECK(cheb::lower_bound(cheb::derivative(ordered_endpoints_with_turn)) < 0.0);

    std::ofstream retained;
    if (const char* path = std::getenv("EPCSAFT_SUPERANCILLARY_EVIDENCE")) {
        retained.open(path);
        CHECK(retained.is_open());
        retained << std::setprecision(17);
        retained << "fluid,T_K,status,ref_rho_L,ref_rho_V,ref_P,ref_T,rho_L,rho_V,P,T,"
            "err_rho_L,err_rho_V,err_P,err_T,u_rho_L,u_rho_V,u_P,u_T\n";
    }
    bool passed = true;
    for (const auto& fluid : fluids()) passed &= qualify(fluid, retained);
    CHECK(passed);
}

} // namespace equilibrium_checks
