#include <cstdio>

#if defined(__linux__)
#include "core/trace.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "surface/parameter_builder.hpp"
#include "recording_support.hpp"
#include "one_component_two_density_inputs.hpp"

#include <algorithm>
#include <cstdint>
#include <dlfcn.h>
#include <optional>
#include <stdexcept>
#include <string_view>

namespace {
using epcsaft::core::Trace;

bool temperature_source(const Trace& trace, const epcsaft::core::Span& span) {
    return span.parent && std::string_view(span.name) == "solve_equilibrium"
        && std::string_view(trace.spans[*span.parent].name) == "equilibrium_recovery";
}

std::optional<std::uint32_t> failed_source;
enum class Start { None, Recovery, Speciated, Seeded };
Start fail_at = Start::None;
enum class Defect { None, PolishRow, SaturationRow, DiscoveryOption };
Defect defect = Defect::None;
bool injected = false;
constexpr auto polish_error = "injected temperature outside reaction correlation";
constexpr auto saturation_error = "injected saturation full-row logic error";
constexpr auto discovery_error = "Ipopt option rejected: print_level";
}

EPC_API bool Ipopt::TNLP::get_curr_iterate(
    const Ipopt::IpoptData* data, Ipopt::IpoptCalculatedQuantities* quantities,
    bool scaled, Ipopt::Index n, Ipopt::Number* x, Ipopt::Number* lower, Ipopt::Number* upper,
    Ipopt::Index m, Ipopt::Number* g, Ipopt::Number* lambda
) const {
    if (const auto* trace = epcsaft::core::current_trace()) {
        for (auto id = trace->current; id; id = trace->spans[*id].parent) {
            const auto& span = trace->spans[*id];
            if (std::string_view(span.name) != "solve_equilibrium") continue;
            if (fail_at == Start::Recovery && temperature_source(*trace, span)) {
                if (!failed_source) failed_source = id;
                if (failed_source == id) return false;
            }
            const bool speciating = span.parent && std::string_view(trace->spans[*span.parent].name) == "solve_equilibrium";
            if (!failed_source && fail_at != Start::None && fail_at != Start::Recovery && speciating == (fail_at == Start::Speciated)) {
                failed_source = id;
                return false;
            }
            break;
        }
    }
    // The Linux test executable interposes this symbol from Ipopt 3.14.20.
    using GetIterate = bool (*)(const TNLP*, const IpoptData*, IpoptCalculatedQuantities*,
        bool, Index, Number*, Number*, Number*, Index, Number*, Number*);
    static const auto real = reinterpret_cast<GetIterate>(dlsym(RTLD_NEXT,
        "_ZNK5Ipopt4TNLP16get_curr_iterateEPKNS_9IpoptDataEPNS_25IpoptCalculatedQuantitiesEbiPdS6_S6_iS6_S6_"));
    if (!real) throw std::runtime_error("could not resolve Ipopt::TNLP::get_curr_iterate");
    return real(this, data, quantities, scaled, n, x, lower, upper, m, g, lambda);
}

namespace epcsaft::equilibrium {
EPC_API PointEvaluation CompiledSystem::evaluate_at(const PhasePoint& point, std::optional<std::size_t> chemical_phase) const {
    if (!injected) if (const auto* trace = core::current_trace(); trace && trace->current) {
        const auto span = *trace->current;
        if (defect == Defect::SaturationRow && std::string_view(trace->spans[span].name) == "solve_saturation") {
            injected = true;
            throw std::logic_error(saturation_error);
        }
    }
    using Evaluate = PointEvaluation (*)(const CompiledSystem*, const PhasePoint&, std::optional<std::size_t>);
    static const auto real = reinterpret_cast<Evaluate>(dlsym(RTLD_NEXT,
        "_ZNK7epcsaft11equilibrium14CompiledSystem11evaluate_atERKNS0_16PhasePointValuesIdEESt8optionalImE"));
    if (!real) throw std::runtime_error("could not resolve CompiledSystem::evaluate_at");
    return real(this, point, chemical_phase);
}
}

namespace epcsaft {
EPC_API HelmholtzDerivatives HelmholtzModel::evaluate(double temperature, double volume,
    const std::vector<double>& amounts, DerivativeOrder order, bool normalize, bool site_branch, bool rank_only) const {
    if (defect == Defect::PolishRow && !injected) if (const auto* trace = core::current_trace(); trace && trace->current) {
        const auto& prepare = trace->spans[*trace->current];
        // A direction is emitted immediately before the first trial's preparation.
        if (std::string_view(prepare.name) == "equilibrium_prepare" && prepare.parent
            && std::any_of(trace->events.rbegin(), trace->events.rend(), [&](const auto& event) {
                return event.span == *prepare.parent && std::string_view(event.name) == "polish_direction";
            })) {
            injected = true;
            throw std::invalid_argument(polish_error);
        }
    }
    using Evaluate = HelmholtzDerivatives (*)(const HelmholtzModel*, double, double, const std::vector<double>&,
        DerivativeOrder, bool, bool, bool);
    static const auto real = reinterpret_cast<Evaluate>(dlsym(RTLD_NEXT,
        "_ZNK7epcsaft14HelmholtzModel8evaluateEddRKSt6vectorIdSaIdEENS_15DerivativeOrderEbbb"));
    if (!real) throw std::runtime_error("could not resolve HelmholtzModel::evaluate");
    return real(this, temperature, volume, amounts, order, normalize, site_branch, rank_only);
}
}

EPC_API bool Ipopt::OptionsList::SetIntegerValue(const std::string& tag, Index value, bool clobber, bool allow_print) {
    if (defect == Defect::DiscoveryOption && !injected && tag == "print_level")
        if (const auto* trace = epcsaft::core::current_trace())
            for (auto id = trace->current; id; id = trace->spans[*id].parent)
                if (std::string_view(trace->spans[*id].name) == "phase_discovery_declaration") {
                    injected = true;
                    return false;
                }
    using SetOption = bool (*)(OptionsList*, const std::string&, Index, bool, bool);
    static const auto real = reinterpret_cast<SetOption>(dlsym(RTLD_NEXT,
        "_ZN5Ipopt11OptionsList15SetIntegerValueERKNSt7__cxx1112basic_stringIcSt11char_traitsIcESaIcEEEibb"));
    if (!real) throw std::runtime_error("could not resolve Ipopt::OptionsList::SetIntegerValue");
    return real(this, tag, value, clobber, allow_print);
}

namespace {
template <typename Error, typename Solve>
void check_defect(Defect site, const char* message, Solve solve) {
    defect = site;
    injected = false;
    fail_at = Start::None;
    epcsaft::core::Capture capture(true);
    try {
        const auto result = solve();
        std::printf("injected %s, success %s, pressure %.17g Pa, residual %.17g: %s\n", injected ? "yes" : "no",
            result.success ? "yes" : "no", result.pressure.value_or(NAN), result.convergence.residual, result.message.c_str());
    } catch (const Error& error) {
        std::printf("injected %s, threw: %s\n", injected ? "yes" : "no", error.what());
        if (injected && std::string_view(error.what()) == message) return;
        throw;
    }
    throw std::runtime_error("the injected defect must escape the driver fallback");
}

void check_polish_row() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mdea-411-bubble.inc"
    bubble.temperature = FreeValue::fixed(333.15);
    bubble.feed.values = {1.368, 8.615384615384617, 0, 0, 0, 0, 1, 0};
    const auto compiled = compile_problem(model, bubble);
    check_defect<std::invalid_argument>(Defect::PolishRow, polish_error, [&] { return solve_compiled(compiled); });
}

void check_saturation_row() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(pure_saturation_checks::acetone());
    const auto compiled = compile_problem(model, pure_saturation_checks::saturation(300));
    check_defect<std::logic_error>(Defect::SaturationRow, saturation_error, [&] { return solve_saturation(compiled); });
}

void check_discovery_option() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::neutral_binary());
    EquilibriumProblem problem;
    problem.temperature = FreeValue::fixed(190);
    problem.pressure = FreeValue::fixed(1e6);
    problem.feed.values = {0.5, 0.5};
    problem.topology_declared = false;
    problem.discovery = StabilityOptions{};
    // The empty override selects Ipopt instead of the discovery Newton shortcut without loading a file.
    if (setenv("EPCSAFT_IPOPT_OPTIONS_FILE", "", 1) != 0) throw std::runtime_error("could not select Ipopt");
    check_defect<std::invalid_argument>(Defect::DiscoveryOption, discovery_error, [&] { return discover_phases(model, problem); });
}

void check_start(Start start) {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mdea-411-bubble.inc"
    bubble.temperature = FreeValue::fixed(333.15);
    bubble.feed.values = {1.368, 8.615384615384617, 0, 0, 0, 0, 1, 0};
    const auto target = compile_problem(model, bubble);
    fail_at = start;
    failed_source.reset();
    core::Capture capture(true);
    try {
        const auto result = solve_compiled(target);
        std::printf("injected %s, success %s, pressure %.17g Pa, residual %.17g: %s\n", failed_source ? "yes" : "no",
            result.success ? "yes" : "no", result.pressure.value_or(NAN), result.convergence.residual, result.message.c_str());
    } catch (const PhaseAmountStepError& error) {
        std::printf("injected %s, threw: %s\n", failed_source ? "yes" : "no", error.what());
        if (failed_source && std::string_view(error.what()) == "phase amount iterate or complementarity unavailable") return;
        throw;
    }
    throw std::runtime_error("the injected Ipopt iterate failure must escape the start fallback");
}
}
#endif

int main(int argc, char** argv) {
#if defined(__linux__)
    return recording_support::run(argc, argv, {
        {{"native.equilibrium.mdea-bubble-source-iterate", "mdea-bubble-source-iterate"}, [] {
            using namespace epcsaft;
            using namespace epcsaft::equilibrium;
#include "fixtures/mdea-411-bubble.inc"
            bubble.temperature = FreeValue::fixed(333.15);
            bubble.feed.values = {1.368, 8.615384615384617, 0, 0, 0, 0, 1, 0};
            const auto target = compile_problem(model, bubble);
            fail_at = Start::Recovery;
            const auto limits = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(),
                static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value));
            core::Capture capture(true);
            bool propagated = false;
            try {
                const auto reached = recover_from_source(target, limits);
                std::printf("recovery returned: %s\n", reached.message.c_str());
            } catch (const std::logic_error& error) {
                std::printf("recovery threw: %s\n", error.what());
                propagated = std::string_view(error.what()) == "phase amount iterate or complementarity unavailable";
            }
            const auto& trace = capture.trace();
            const auto sources = std::count_if(trace.spans.begin(), trace.spans.end(),
                [&](const auto& span) { return temperature_source(trace, span); });
            std::printf("injected %s, temperature sources entered: %td\n", failed_source ? "yes" : "no", sources);
            if (!failed_source || !propagated || sources != 1)
                throw std::runtime_error("first source's Ipopt iterate failure must propagate before a second source");
        }},
        {{"native.equilibrium.mdea-bubble-speciated-iterate", "mdea-bubble-speciated-iterate"}, [] { check_start(Start::Speciated); }},
        {{"native.equilibrium.mdea-bubble-seeded-iterate", "mdea-bubble-seeded-iterate"}, [] { check_start(Start::Seeded); }},
        {{"native.equilibrium.polish-row-defect", "polish-row-defect"}, check_polish_row},
        {{"native.equilibrium.saturation-row-defect", "saturation-row-defect"}, check_saturation_row},
        {{"native.equilibrium.discovery-option-defect", "discovery-option-defect"}, check_discovery_option},
    });
#else
    (void)argc;
    (void)argv;
    std::puts("Skipped: Ipopt iterate fault injection requires Linux symbol interposition.");
    return 77;
#endif
}
