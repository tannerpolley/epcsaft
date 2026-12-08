#include "properties_checks_shared.hpp"

int main() {
    using namespace epcsaft;
    if constexpr (std::numeric_limits<WiderScalar>::digits > std::numeric_limits<double>::digits) {
        using Wide = WiderScalar;
        const HelmholtzModel model(properties_support::aqueous_electrolyte());
        const std::vector<Wide> a{Wide(0.95), Wide(0.025), Wide(0.025)};
        const std::vector<Wide> b{Wide(0.75), Wide(0.125), Wide(0.125)};
        const auto evaluate = [&](Wide temperature, Wide density, const std::vector<Wide>& composition) {
            const auto result = model.isothermal(temperature, Wide(1) / density, composition);
            CHECK(result.association_refinement && result.association_refinement->criterion);
            const auto& refinement = *result.association_refinement;
            CHECK(refinement.stop == core::Stop::converged || refinement.stop == core::Stop::converged_to_floor);
            CHECK(refinement.residual <= refinement.floor.value());
            return result;
        };
        const auto first = evaluate(Wide(298.15), Wide(54'000), a);
        const auto other = evaluate(Wide(330), Wide(43'000), b);
        const auto resumed = evaluate(Wide(298.15), Wide(54'000), a);
        CHECK(first.gradient != other.gradient);
        CHECK(first.value == resumed.value && first.gradient == resumed.gradient && first.hessian == resumed.hessian);

        const auto close = [&](double pressure) {
            core::CalculationWork work;
            const auto root = solve_density(model, 298.15, pressure, {0.95, 0.025, 0.025}, DensityBranch::Liquid, {});
            return std::pair{root.molar_density, work.counts().root_evaluations};
        };
        const auto cold = close(1e5);
        (void)close(2e5);
        CHECK(cold.second > 0 && cold == close(1e5));
    }
}
