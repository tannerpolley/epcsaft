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
bool injected = false;
constexpr auto polish_error = "injected temperature outside reaction correlation";
}

namespace epcsaft {
EPC_API HelmholtzDerivatives HelmholtzModel::evaluate(double temperature, double volume,
    const std::vector<double>& amounts, DerivativeOrder order, bool normalize, bool site_branch, bool rank_only) const {
    if (!injected) if (const auto* trace = core::current_trace(); trace && trace->current) {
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
void check_defect(const char* message, Solve solve) {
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
    check_defect<std::invalid_argument>(polish_error, [&] { return solve_compiled(compiled); });
}


}
#endif

int main(int argc, char** argv) {
#if defined(__linux__)
    return recording_support::run(argc, argv, {
        {{"native.equilibrium.polish-row-defect", "polish-row-defect"}, check_polish_row},
    });
#else
    (void)argc;
    (void)argv;
    std::puts("Skipped: Engine row fault injection requires Linux symbol interposition.");
    return 77;
#endif
}
