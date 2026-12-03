#include <cstdio>

#if defined(__linux__)
#include "core/trace.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "surface/parameter_builder.hpp"
#include "recording_support.hpp"
#include "one_component_two_density_inputs.hpp"

#include <algorithm>
#include <dlfcn.h>
#include <optional>
#include <stdexcept>
#include <string_view>

namespace {
enum class Defect { None, PolishRow, SaturationRow };
Defect defect = Defect::None;
bool injected = false;
constexpr auto polish_error = "injected temperature outside reaction correlation";
constexpr auto saturation_error = "injected saturation full-row logic error";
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

namespace {
template <typename Error, typename Solve>
void check_defect(Defect site, const char* message, Solve solve) {
    defect = site;
    injected = false;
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
}
#endif

int main(int argc, char** argv) {
#if defined(__linux__)
    return recording_support::run(argc, argv, {
        {{"native.equilibrium.polish-row-defect", "polish-row-defect"}, check_polish_row},
        {{"native.equilibrium.saturation-row-defect", "saturation-row-defect"}, check_saturation_row},
    });
#else
    (void)argc;
    (void)argv;
    std::puts("Skipped: Engine row fault injection requires Linux symbol interposition.");
    return 77;
#endif
}
