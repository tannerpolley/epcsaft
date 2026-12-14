#include "../../native/bindings/asl_adapter.cpp"
#include "properties_checks_shared.hpp"

namespace {

void check_zero_salt_masks(epcsaft::ElectrolyteForm form) {
    auto& records = prepared_records.property.contexts;
    auto context = std::make_unique<PropertyContext>();
    auto parameters = properties_support::aqueous_electrolyte();
    parameters.electrolyte_form = form;
    context->model = std::make_unique<HelmholtzModel>(std::move(parameters));
    const char* strings[]{"zero-salt-mask-test", "3", "0"};
    records.emplace(strings[0], std::move(context));
    int map[]{0, 1, 2, 3, 4, -1, -2, -3};
    double q[]{298.15, 1e5, 1.0, 0.0, 0.0};
    std::array<double, 5> gradient;
    std::array<double, 15> hessian;
    char fixed[]{0, 0, 0, 1, 1};
    arglist args{};
    args.n = 8; args.nr = 5; args.at = map; args.ra = q; args.sa = strings; args.dig = fixed;
    args.derivs = gradient.data(); args.hes = hessian.data();
    const auto evaluate = [&] { return dispatch(&args, property_kind, EquilibriumOrder::Exact); };
    gradient.fill(9.0);
    hessian.fill(9.0);
    const double value = evaluate();
    CHECK(std::isfinite(value) && !args.Errmsg);
    CHECK(gradient[3] == 9.0 && gradient[4] == 9.0);
    CHECK(std::all_of(hessian.begin() + 6, hessian.end(), [](double entry) { return entry == 9.0; }));
    const auto before_gradient = gradient;
    const auto before_hessian = hessian;

    fixed[3] = 0;
    args.hes = nullptr;
    CHECK(std::isnan(evaluate()) && args.Errmsg && std::string_view(args.Errmsg).find("support_insertion:5:3") != std::string_view::npos);
    CHECK(std::all_of(gradient.begin(), gradient.begin() + 4, [](double entry) { return std::isnan(entry); }));
    CHECK(gradient[4] == 9.0);
    strings[1] = "0";
    CHECK(std::isfinite(evaluate()) && !args.Errmsg && std::isfinite(gradient[3]));
    args.derivs = nullptr;
    args.hes = hessian.data();
    CHECK(std::isnan(evaluate()) && args.Errmsg && std::string_view(args.Errmsg).find("support_insertion:5:density") != std::string_view::npos);
    CHECK(std::all_of(hessian.begin(), hessian.begin() + 10, [](double entry) { return std::isnan(entry); }));
    CHECK(std::all_of(hessian.begin() + 10, hessian.end(), [](double entry) { return entry == 9.0; }));
    fixed[3] = 1;
    args.derivs = gradient.data();
    strings[1] = "3";
    gradient.fill(9.0);
    hessian.fill(9.0);
    CHECK(epcsaft::core::bitwise_equal(evaluate(), value) && !args.Errmsg);
    CHECK(gradient == before_gradient && hessian == before_hessian);
    records.erase(strings[0]);
}

struct PropertyCall {
    const char* strings[3]{"pressure-row-test", nullptr, "0"};
    std::vector<double> q, gradient, hessian;
    std::vector<int> map;
    std::vector<char> fixed;
    arglist args{};

    PropertyCall(std::unique_ptr<HelmholtzModel> model, std::vector<double> point, std::optional<std::size_t> solvent)
        : q(std::move(point)), gradient(q.size()), hessian(packed_index(0, q.size())), fixed(q.size()) {
        auto context = std::make_unique<PropertyContext>();
        context->model = std::move(model);
        context->solvent_index = solvent;
        prepared_records.property.contexts.emplace(strings[0], std::move(context));
        for (int i = 0; i < static_cast<int>(q.size()); ++i) map.push_back(i);
        map.insert(map.end(), {-1, -2, -3});
        args.nr = q.size(); args.n = map.size(); args.at = map.data(); args.sa = strings;
    }
    ~PropertyCall() { prepared_records.property.contexts.erase(strings[0]); }
    PropertyContext& context() { return *prepared_records.property.contexts.at(strings[0]); }

    double read(std::size_t row, int order, EquilibriumOrder mode = EquilibriumOrder::Exact, int kind = property_kind) {
        const auto name = std::to_string(row);
        strings[1] = name.c_str();
        args.ra = q.data(); args.dig = fixed.data();
        args.derivs = order ? gradient.data() : nullptr;
        args.hes = order == 2 ? hessian.data() : nullptr;
        return dispatch(&args, kind, mode);
    }
    void refused(std::size_t row, int order, const std::string& cause) {
        CHECK(std::isnan(read(row, order)) && args.Errmsg && std::string_view(args.Errmsg).find(cause) != std::string_view::npos);
    }
};

void check_caloric_actions() {
    using namespace epcsaft;
    using O = PropertyObservable;
    using properties_checks::close;
    const auto parameters = properties_support::identical_ethane_pair();
    const auto record = properties_support::p3_binary_record();
    const std::vector<ActiveParameter> active{{ParameterFamily::DispersionEnergyOverK, {0}}};
    const double epsilon = parameters.dispersion_energy_over_k[0];
    const std::vector rows{O::TotalEntropy, O::TotalIsobaricHeatCapacity, O::TotalIsochoricHeatCapacity, O::TotalGibbs};
    const PressureActionDirection t{1., 0., {0., 0.}, {}};
    const std::vector<PressureActionDirection> axes{t, {0., 1e5, {0., 0.}, {}}, {0., 0., {1., -1.}, {}},
        {0., 0., {0., 0.}, {{active[0].family, {0}, 1.}}}};
    const HelmholtzModel model(parameters, active, record);
    const auto actions = [&](const auto& directions) {
        return model.pressure_actions(300., 1e6, {.3, .7}, DensityBranch::Vapor, rows, directions).results;
    };
    const auto first = actions(std::vector{t}), second = actions(std::vector{t, t});
    const auto third = actions(std::vector{t, t, t});
    const auto h = model.pressure_actions(300., 1e6, {.3, .7}, DensityBranch::Vapor, {O::TotalEnthalpy}, {t,t,t});
    CHECK(close(third[3].action.value(), h.results[0].action.value() - 300. * third[0].action.value()
                - 3. * second[0].action.value(), 1e-10));
    for (std::size_t i = 0; i < axes.size(); ++i) {
        const auto& d = axes[i];
        const auto neighbor = [&](double step) {
            auto moved = parameters;
            if (i == 3) moved.dispersion_energy_over_k[0] += step;
            return HelmholtzModel(moved, active, record).pressure_actions(300. + step * d.temperature,
                1e6 + step * d.pressure, {.3 + step * d.composition[0], .7 + step * d.composition[1]},
                DensityBranch::Vapor, {O::TotalGibbs}, {t}).results.front();
        };
        for (bool mixed : {false, true}) {
            const auto exact = actions(mixed ? std::vector{t, d} : std::vector{d});
            properties_checks::ladder("asl/caloric/gibbs/" + std::to_string(i) + (mixed ? "/mixed" : "/first"),
                mixed ? "J/(mol K)" : "J/mol", exact[3].action.value(), {.001, .0005, .00025},
                [&](double step) {
                    const auto result = neighbor(step);
                    return (mixed ? result.action : result.value).value();
                }, recording_support::field("axis", i));
        }
    }

    PropertyCall call(std::make_unique<HelmholtzModel>(parameters, active, record), {300., 1e6, .6, 1.4, epsilon}, {});
    call.strings[2] = "1";
    const eq::AslPropertyRows layout(2, 0);
    core::CalculationWork work;
    CHECK(call.read(layout.density, 0) > 0.);
    const auto enthalpy = call.read(layout.molar_enthalpy, 2);
    CHECK(close(first[3].value.value(), enthalpy - 300. * first[0].value.value(), 1e-10));
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto value = call.read(i, 2, EquilibriumOrder::First, caloric_kind);
        CHECK(close(value, first[i].value.value(), 1e-10));
        CHECK(close(call.gradient[0], first[i].action.value(), 1e-10));
        CHECK(std::all_of(call.hessian.begin(), call.hessian.end(), [](double v) { return std::isnan(v); }));
        const auto gradient = call.gradient;
        CHECK(call.read(i, 2, EquilibriumOrder::Exact, caloric_kind) == value && gradient == call.gradient);
        CHECK(close(call.hessian[0], second[i].action.value(), 1e-10));
    }
    const auto hessian = call.hessian;
    call.fixed[2] = 1;
    call.gradient[2] = 9.;
    std::fill(call.hessian.begin(), call.hessian.end(), 9.);
    CHECK(std::isfinite(call.read(3, 2, EquilibriumOrder::Exact, caloric_kind)) && call.gradient[2] == 9.);
    for (std::size_t j = 0; j < call.q.size(); ++j)
        for (std::size_t i = 0; i <= j; ++i) {
            const auto k = packed_index(i, j);
            CHECK(call.hessian[k] == (call.fixed[i] || call.fixed[j] ? 9. : hessian[k]));
        }
    CHECK(work.counts().root_calls == 1);
}

void check_caloric_availability() {
    using namespace epcsaft;
    for (bool outside : {false, true}) {
        std::optional<ThermochemistryRecord> record;
        if (outside) record = properties_support::p3_binary_record();
        PropertyCall call(std::make_unique<HelmholtzModel>(properties_support::identical_ethane_pair(),
            std::vector<ActiveParameter>{}, record), {360., 1e5, 2., 3.}, {});
        call.strings[2] = "1";
        const auto cause = outside ? "epcsaft_property:OutsideInterval" : "epcsaft_property:MissingThermochemistry";
        for (int i = 0; i < 4; ++i) {
            CHECK(std::isnan(call.read(i, 2, EquilibriumOrder::Exact, caloric_kind)));
            CHECK(call.args.Errmsg && std::string_view(call.args.Errmsg).find(cause) != std::string_view::npos);
        }
        const eq::AslPropertyRows layout(2, 0);
        for (auto i : {layout.density, layout.first_ln_fugacity_coefficient, layout.compressibility_factor})
            CHECK(std::isfinite(call.read(i, 2)) && !call.args.Errmsg);
    }
}

void check_osmotic_work() {
    using namespace epcsaft;
    using recording_support::field;
    using recording_support::fields;
    const auto parameters = properties_support::aqueous_electrolyte();
    const std::vector<ActiveParameter> active{{ParameterFamily::DispersionEnergyOverK, {0}}};
    const double epsilon = parameters.dispersion_energy_over_k[0];
    PropertyCall call(std::make_unique<HelmholtzModel>(parameters, active), {298.15, 5e7, 1.84, .08, .08, epsilon}, 0);
    auto& context = call.context();
    context.reference = NeutralReferenceDeclaration{0, {0, 1, 1}, 1., {}};
    context.solids.push_back({"salt", {0, 1, 1}, {},
        ReactionLogPolynomial{0, 0, 0, 0, 298.15, 250., 350., "analytic-source"},
        ReactionReference{1e5, ReferenceSourceBasis::CommonMolalityInfiniteDilution}, 2.7e-5, {}});
    const eq::AslPropertyRows rows(3, 1);
    const auto solid = call.read(rows.first_solid, 0);
    CHECK(std::isfinite(solid));
    core::CalculationWork work;
    const double activity = call.read(rows.ln_solvent_activity, 0);
    const auto common = work.counts().root_calls;
    CHECK(activity < 0. && common == 2);  // solution and pure reference only
    const auto cv = call.read(rows.osmotic_pressure_constant_volume, 2);
    CHECK(cv > 0. && work.counts().root_calls == common);
    const auto cv_hessian = call.hessian;
    const auto pi = call.read(rows.osmotic_pressure, 0);
    const auto exact = work.counts().root_calls;
    CHECK(pi > 0. && pi != cv && exact > common);
    CHECK(call.read(rows.osmotic_pressure_constant_volume, 2) == cv && call.hessian == cv_hessian);
    CHECK(work.counts().root_calls == exact);

    call.q.back() += 1.;
    const auto changed = call.read(rows.osmotic_pressure, 0);
    CHECK(std::isfinite(changed) && changed != pi && work.counts().root_calls > exact);
    auto modified = parameters;
    modified.dispersion_energy_over_k[0] += 1.;
    const auto fresh = osmotic_pressure(HelmholtzModel(modified, active), 298.15, 5e7, {.92, .04, .04}, 0);
    CHECK(properties_checks::close(changed, fresh.value().value(), 1e-10));

    call.q.back() = epsilon;
    core::CalculationWork promotion;
    CHECK(call.read(rows.osmotic_pressure, 2) == pi);
    const auto gradient = call.gradient;
    CHECK(std::isfinite(gradient.back()) && gradient.back() != 0.);
    CHECK(call.read(rows.osmotic_pressure, 1) == pi && call.gradient == gradient);
    const auto hessian = call.hessian;
    CHECK(std::all_of(hessian.begin(), hessian.end(), [](double d) { return std::isfinite(d); }));
    CHECK(call.read(rows.osmotic_pressure, 2, EquilibriumOrder::First) == pi && call.gradient == gradient);
    CHECK(std::all_of(call.hessian.begin(), call.hessian.end(), [](double d) { return std::isnan(d); }));
    const auto promotion_calls = promotion.counts().root_calls;
    call.q.back() += 1.;
    CHECK(properties_checks::close(call.read(rows.compressibility_factor, 0), fresh.solution.value().compressibility_factor, 1e-10));
    const double changed_solid = call.read(rows.first_solid, 0);
    CHECK(std::isfinite(changed_solid) && changed_solid != solid);
    call.q.back() = epsilon;
    core::CalculationWork masks;
    call.fixed[0] = call.fixed[3] = 1;
    std::fill(call.hessian.begin(), call.hessian.end(), 9.);
    CHECK(call.read(rows.osmotic_pressure, 2) == pi);
    for (std::size_t j = 0; j < call.q.size(); ++j)
        for (std::size_t i = 0; i <= j; ++i) {
            const auto k = packed_index(i, j);
            CHECK(call.hessian[k] == (call.fixed[i] || call.fixed[j] ? 9. : hessian[k]));
        }
    CHECK(call.read(rows.ln_solvent_activity, 2) == activity);
    call.fixed[0] = call.fixed[3] = 0;
    CHECK(call.read(rows.osmotic_pressure, 2) == pi && call.hessian == hessian);
    const auto extra = promotion_calls + masks.counts().root_calls;
    recording_support::compare("asl/osmotic/work", "density_calls", "1", exact + extra, exact,
        recording_support::Rule::Absolute, 0., 0., "reuse across orders and masks", fields({
        field("common_density_calls", common), field("exact_density_calls", exact),
        field("promotion_calls", promotion_calls), field("mask_calls", masks.counts().root_calls),
        field("promotion_and_mask_calls", extra), field("Pi", pi), field("Pi_cv", cv)}));
    CHECK(call.read(rows.first_solid, 0) == solid);

    call.fixed[0] = call.fixed[3] = 1;
    call.q[2] = 1.; call.q[3] = call.q[4] = 0.;
    call.refused(rows.osmotic_pressure, 2, "support_insertion:5:");
    CHECK(call.read(rows.osmotic_pressure, 1) == 0. && std::isfinite(call.gradient[4]));
    call.fixed[4] = 1;
    CHECK(call.read(rows.osmotic_pressure, 2) == 0. && std::isfinite(call.hessian.back()));
    call.q[0] = 650.; call.q[1] = 100.;
    call.refused(rows.osmotic_pressure, 0, "PressureLimit:");
}

void check_osmotic_availability() {
    using namespace epcsaft;
    const eq::AslPropertyRows rows(2, 0);
    PropertyCall call(std::make_unique<HelmholtzModel>(properties_support::identical_ethane_pair()), {200., 1e5, 1., 1.}, 1);
    const auto missing = osmotic_pressure(*call.context().model, 200., 1e5, {.5, .5}, 1);
    call.refused(rows.osmotic_pressure, 2, "NoCrossing:4: " + missing.cause);
    core::CalculationWork work;
    CHECK(properties_checks::close(call.read(rows.ln_solvent_activity, 2), std::log(.5), 1e-10));
    CHECK(call.read(rows.osmotic_pressure_constant_volume, 2) > 0.);
    call.refused(rows.osmotic_pressure, 0, "NoCrossing:");
    CHECK(work.counts().root_calls == 0);
    call.strings[2] = "1";
    call.refused(rows.ln_solvent_activity, 0, "liquid phase");
    call.strings[2] = "0";
    call.q[2] = 0.;
    for (const double pressure : {1.5, 2., 1e5}) {
        call.q[1] = pressure;
        CHECK(call.read(rows.osmotic_pressure, 2) == 0.);
        const auto& h = call.hessian;
        const auto curvature = h[packed_index(2, 2)] - 2 * h[packed_index(2, 3)] + h[packed_index(3, 3)];
        const auto pure = call.context().model->state_at_pressure(200., pressure, {0., 1.}, DensityBranch::Liquid);
        const double rt = GAS_CONSTANT_J_PER_MOL_K * 200.;
        CHECK(properties_checks::close(curvature, rt * pure.molar_density * (1. - rt / pure.pressure_density_derivative), 1e-10));
    }
}

void check_unresolved_osmotic() {
    using namespace epcsaft;
    const eq::AslPropertyRows rows(3, 0);
    policy::SolverOptions options;
    options.set(policy::row, std::pow(std::numeric_limits<double>::epsilon(), 2));  // M8 below-resolution equality
    PropertyCall call(std::make_unique<HelmholtzModel>(properties_support::aqueous_electrolyte(),
        std::vector<ActiveParameter>{}, std::nullopt, options), {298.15, 5e7, .9, .05, .05}, 0);
    call.refused(rows.osmotic_pressure, 0, "Unresolved:");
    CHECK(call.read(rows.osmotic_pressure_constant_volume, 1) > 0.);
    CHECK(call.read(rows.ln_solvent_activity, 1) < 0.);
}

void check_response_availability() {
    using namespace epcsaft;
    for (bool thermal : {false, true}) {
        auto parameters = thermal ? properties_support::aqueous_electrolyte() : properties_support::identical_ethane_pair();
        const eq::AslPropertyRows rows(parameters.component_count(), 0);
        std::optional<ThermochemistryRecord> record;
        if (thermal) {
            parameters.molar_mass_kg_per_mol[1] = 0.;  // a missing ionic mass is admissible
            record = properties_support::p3_binary_record();
            record->component_intervals.push_back(record->component_intervals.back());
        }
        PropertyCall call(std::make_unique<HelmholtzModel>(parameters, std::vector<ActiveParameter>{}, record),
            thermal ? std::vector{300., 1e5, 8., 1., 1.} : std::vector{300., 1e5, 2., 3.}, {});
        if (!thermal) call.strings[2] = "1";
        call.refused(rows.osmotic_pressure, 0, "neutral solvent");
        core::CalculationWork work;
        const auto rho = call.read(rows.density, 0);
        CHECK(rho > 0. && work.counts().root_calls == 1);
        const auto z = call.read(rows.compressibility_factor, 0);
        CHECK(properties_checks::close(z, 1e5 / (rho * GAS_CONSTANT_J_PER_MOL_K * 300.), 1e-10));
        CHECK(work.counts().root_calls == 1);
        call.refused(rows.speed_of_sound, 2, thermal ? "MissingMolarMass" : "MissingThermochemistry");
        if (thermal) CHECK(std::isfinite(call.read(rows.joule_thomson_coefficient, 2)));
        else call.refused(rows.joule_thomson_coefficient, 2, "MissingThermochemistry");
        for (auto row : {rows.compressibility_factor, rows.isothermal_compressibility, rows.isobaric_expansivity}) {
            CHECK(std::isfinite(call.read(row, 2)));
            CHECK(std::all_of(call.hessian.begin(), call.hessian.end(), [](double d) { return std::isfinite(d); }));
        }
    }
}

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
            for (const auto form : {epcsaft::ElectrolyteForm::DebyeHuckelBorn, epcsaft::ElectrolyteForm::MsaBorn})
                check_zero_salt_masks(form);
        }},
        {{"native.regression.asl-saturation", "ASLSaturation"}, [] {
            auto& records = prepared_records.saturation.contexts;
            const char* strings[]{"saturation-test", "0"};
            auto& context = records[strings[0]] = std::make_unique<SaturationContext>();
            context->model = std::make_shared<HelmholtzModel>(properties_support::ethane());
            int map[]{0, -1, -2};
            double t = 200, gradient, hessian;
            arglist args{};
            args.nr = 1; args.n = 3; args.at = map; args.ra = &t; args.sa = strings;
            args.derivs = &gradient; args.hes = &hessian;
            CHECK(std::isfinite(saturation_value<EquilibriumOrder::Exact>(&args)) && !args.Errmsg);
            const auto slope = gradient, curvature = hessian;
            const auto before = context->model->counters();
            strings[1] = "1";
            args.hes = nullptr;
            CHECK(bitwise_equal(saturation_value<EquilibriumOrder::First>(&args), slope));
            CHECK(bitwise_equal(gradient, curvature) && !args.Errmsg);
            CHECK(context->states.size() == 1 && context->model->counters().forward == before.forward);
            args.hes = &hessian;
            CHECK(std::isnan(saturation_value<EquilibriumOrder::Exact>(&args)) && args.Errmsg);
            CHECK(std::string_view(args.Errmsg).find("unavailable_derivative") != std::string_view::npos);
            CHECK(std::isnan(saturation_value<EquilibriumOrder::First>(&args)) && args.Errmsg);
            records.erase(strings[0]);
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
        {{"native.regression.asl-caloric-actions", "ASLCaloricActions"}, check_caloric_actions},
        {{"native.regression.asl-caloric-availability", "ASLCaloricAvailability"}, check_caloric_availability},
        {{"native.regression.asl-osmotic-work", "ASLOsmoticWork"}, check_osmotic_work},
        {{"native.regression.asl-osmotic-availability", "ASLOsmoticAvailability"}, check_osmotic_availability},
        {{"native.regression.asl-osmotic-unresolved", "ASLOsmoticUnresolved"}, check_unresolved_osmotic},
        {{"native.regression.asl-response-availability", "ASLResponseAvailability"}, check_response_availability},
        {{"native.regression.asl-ionic-reference-masks", "ASLIonicReferenceMasks"}, check_ionic_reference_masks},
    });
}
