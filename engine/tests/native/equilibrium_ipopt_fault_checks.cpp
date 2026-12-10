// Linux links this program with --wrap, so the Engine objects in its private archive call the two __wrap_ functions below.
#include "core/trace.hpp"
#include <IpIpoptApplication.hpp>
#include "equilibrium/gibbs_minimizer.hpp"
#include "surface/parameter_builder.hpp"
#include "recording_support.hpp"
#include "properties_support.hpp"
#include "one_component_two_density_inputs.hpp"

#include <IpRegOptions.hpp>

#include <algorithm>
#include <cstdint>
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
bool reject_option = false;
bool injected = false;

// Refuses print_level once inside discovery; every other option keeps Ipopt's registration.
class DiscoveryRegistry final : public Ipopt::RegisteredOptions {
public:
    Ipopt::SmartPtr<const Ipopt::RegisteredOption> GetOption(const std::string& name) override {
        if (reject_option && !injected && name == "print_level")
            if (const auto* trace = epcsaft::core::current_trace())
                for (auto id = trace->current; id; id = trace->spans[*id].parent)
                    if (std::string_view(trace->spans[*id].name) == "phase_discovery_declaration") {
                        injected = true;
                        return nullptr;
                    }
        return Ipopt::RegisteredOptions::GetOption(name);
    }
};
}

namespace {
constexpr auto saturation_error = "injected saturation full-row logic error";
bool fail_saturation_row = false;
void check_saturation_row() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(pure_saturation_checks::acetone());
    const auto compiled = compile_problem(model, pure_saturation_checks::saturation(300));
    core::Capture capture(true);
    fail_saturation_row = true;
    try {
        (void)solve_saturation(compiled);
    } catch (const std::logic_error& error) {
        if (!fail_saturation_row && std::string_view(error.what()) == saturation_error) return;
        throw;
    }
    throw std::runtime_error("the injected defect must escape the driver fallback");
}
}

extern "C" {
using namespace epcsaft::equilibrium;
PointEvaluation __real__ZNK7epcsaft11equilibrium14CompiledSystem11evaluate_atERKNS0_16PhasePointValuesIdEESt8optionalImE(
    const CompiledSystem*, const PhasePoint&, std::optional<std::size_t>);
PointEvaluation __wrap__ZNK7epcsaft11equilibrium14CompiledSystem11evaluate_atERKNS0_16PhasePointValuesIdEESt8optionalImE(
    const CompiledSystem* system, const PhasePoint& point, std::optional<std::size_t> phase) {
    if (fail_saturation_row) if (const auto* trace = epcsaft::core::current_trace(); trace && trace->current
        && std::string_view(trace->spans[*trace->current].name) == "solve_saturation") {
        fail_saturation_row = false;
        throw std::logic_error(saturation_error);
    }
    return __real__ZNK7epcsaft11equilibrium14CompiledSystem11evaluate_atERKNS0_16PhasePointValuesIdEESt8optionalImE(system, point, phase);
}

Ipopt::IpoptApplication* __wrap_IpoptApplicationFactory() {
    const Ipopt::SmartPtr<Ipopt::RegisteredOptions> registry = new DiscoveryRegistry;
    const Ipopt::SmartPtr<Ipopt::Journalist> journalist = new Ipopt::Journalist;
    Ipopt::IpoptApplication::RegisterAllIpoptOptions(registry);
    return new Ipopt::IpoptApplication(registry, new Ipopt::OptionsList(registry, journalist), journalist);
}

// Ipopt::TNLP::get_curr_iterate, whose first argument is the object.
bool __real__ZNK5Ipopt4TNLP16get_curr_iterateEPKNS_9IpoptDataEPNS_25IpoptCalculatedQuantitiesEbiPdS6_S6_iS6_S6_(
    const Ipopt::TNLP* nlp, const Ipopt::IpoptData* data, Ipopt::IpoptCalculatedQuantities* quantities,
    bool scaled, Ipopt::Index n, Ipopt::Number* x, Ipopt::Number* lower, Ipopt::Number* upper,
    Ipopt::Index m, Ipopt::Number* g, Ipopt::Number* lambda);

bool __wrap__ZNK5Ipopt4TNLP16get_curr_iterateEPKNS_9IpoptDataEPNS_25IpoptCalculatedQuantitiesEbiPdS6_S6_iS6_S6_(
    const Ipopt::TNLP* nlp, const Ipopt::IpoptData* data, Ipopt::IpoptCalculatedQuantities* quantities,
    bool scaled, Ipopt::Index n, Ipopt::Number* x, Ipopt::Number* lower, Ipopt::Number* upper,
    Ipopt::Index m, Ipopt::Number* g, Ipopt::Number* lambda) {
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
    return __real__ZNK5Ipopt4TNLP16get_curr_iterateEPKNS_9IpoptDataEPNS_25IpoptCalculatedQuantitiesEbiPdS6_S6_iS6_S6_(
        nlp, data, quantities, scaled, n, x, lower, upper, m, g, lambda);
}
}

namespace {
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
    reject_option = true;
    injected = false;
    core::Capture capture(true);
    try {
        const auto result = discover_phases(model, problem);
        std::printf("injected %s, success %s: %s\n", injected ? "yes" : "no", result.success ? "yes" : "no", result.message.c_str());
    } catch (const std::invalid_argument& error) {
        std::printf("injected %s, threw: %s\n", injected ? "yes" : "no", error.what());
        if (injected && std::string_view(error.what()) == "Ipopt option rejected: print_level") return;
        throw;
    }
    throw std::runtime_error("the injected defect must escape the driver fallback");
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

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.equilibrium.saturation-row-defect", "saturation-row-defect"}, check_saturation_row},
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
        {{"native.equilibrium.discovery-option-defect", "discovery-option-defect"}, check_discovery_option},
    });
}
