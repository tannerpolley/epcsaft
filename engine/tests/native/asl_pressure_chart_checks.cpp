#include "../../native/bindings/asl_adapter.cpp"
#include "properties_checks_shared.hpp"

namespace {

void check_ionic_reference_masks() {
    auto& records = prepared_records.ionic_reference.contexts;
    auto model = std::make_unique<HelmholtzModel>(properties_support::aqueous_electrolyte());
    eq::AslIonicReference reference{{1.0, 0.0, 0.0}, {1, 2}, {1, 1}};
    const char* strings[]{"ionic-reference-mask-test", "0"};
    records.emplace(strings[0], std::make_unique<IonicReferenceContext>(std::move(model), std::move(reference)));
    int map[]{0, 1, -1, -2};
    double q[]{298.15, 1e5}, gradient[2], hessian[3];
    arglist args{};
    args.n = 4; args.nr = 2; args.at = map; args.ra = q; args.sa = strings;
    const double value = ionic_reference_value(&args);
    CHECK(std::isfinite(value) && !args.Errmsg);
    args.derivs = gradient;
    args.hes = hessian;
    CHECK(ionic_reference_value(&args) == value && !args.Errmsg);
    const std::array all_gradient{gradient[0], gradient[1]};
    const std::array all_hessian{hessian[0], hessian[1], hessian[2]};
    for (std::array<char, 2> fixed : {std::array<char, 2>{0, 1}, {1, 0}, {1, 1}}) {
        args.dig = fixed.data();
        std::fill_n(gradient, 2, invalid_value);
        std::fill_n(hessian, 3, invalid_value);
        CHECK(ionic_reference_value(&args) == value && !args.Errmsg);
        for (int j = 0; j < 2; ++j) {
            CHECK(fixed[j] ? std::isnan(gradient[j]) : gradient[j] == all_gradient[j]);
            for (int i = 0; i <= j; ++i) {
                const auto k = packed_index(i, j);
                CHECK(fixed[i] || fixed[j] ? std::isnan(hessian[k]) : hessian[k] == all_hessian[k]);
            }
        }
    }
    records.erase(strings[0]);
}

}  // namespace

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.regression.asl-pressure-chart", "ASLPressureChart"}, [] {
            PropertyContext context;
            context.model = std::make_unique<HelmholtzModel>(properties_support::identical_ethane_pair());
            std::vector<double> point{300.0, 1e5, 1.0, 0.0};
            const std::vector<bool> live(point.size(), false);
            CHECK(std::isfinite(evaluate_property(context, 1, point, live, 0).values.at(0)));
            point.back() = -0.0;
            CHECK(std::signbit(evaluate_property(context, 1, point, live, 0).q.back()));
            CHECK(evaluate_property(context, 1, point, live, 0).hessians.empty());  // value-only states hold no derivative rows
            CHECK(evaluate_property(context, 1, point, std::vector<bool>(point.size(), true), 2).hessians.size() == 4);
        }},
        {{"native.regression.asl-pressure-center-counts", "ASLPressureCenterCounts"}, [] {
            HelmholtzModel model(properties_support::associating_binary());
            std::vector<std::size_t> factorizations;
            model.pressure_actions(300.0, 1e5, {0.5, 0.5}, epcsaft::DensityBranch::Liquid,
                {epcsaft::PropertyObservable::LogFugacityCoefficient}, std::nullopt, nullptr,
                [&](const HelmholtzModel::PressureAction& evaluate) {
                    for (int k = 0; k < 2; ++k)
                        factorizations.push_back(evaluate({{1.0, 0.0, {0.0, 0.0}, {}}}).diagnostics.site_factorizations);
                });
            CHECK((factorizations == std::vector<std::size_t>{1, 0}));  // one shared association setup, charged once
        }},
        {{"native.regression.asl-ionic-reference-masks", "ASLIonicReferenceMasks"}, check_ionic_reference_masks},
    });
}
