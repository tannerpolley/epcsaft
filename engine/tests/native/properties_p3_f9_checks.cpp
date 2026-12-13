// P3, Issue26, energy and Born actions, F8, F9, reference limits and residual cv.
#include "reference_replay.hpp"
#include "equilibrium_support.hpp"
#include "properties/helmholtz_tape.hpp"
#include "core/bitwise_equal.hpp"
#include "properties_checks_shared.hpp"
#include "regression/fit.hpp"
#include "surface/parameter_builder.hpp"

#include <cstring>
#include <numeric>
#include <tuple>

namespace properties_checks {

std::string p3_inputs(const char* form, double temperature = 320.0) {
    return recording_support::fields({
        recording_support::field("form", form),
        recording_support::field("T", temperature),
        recording_support::field("rho", 1000.0),
        recording_support::field("P0", 1.0e5),
    });
}

void p3_compare(const std::string& id, const char* quantity, const char* unit,
                double model, double reference, const std::string& inputs, double tolerance = 2.0e-12) {
    recording_support::compare(id, quantity, unit, model, reference, recording_support::Rule::ReferenceOrOne, 0.0,
        tolerance, "independent-reference", inputs);
}

void properties_thermochemistry_p3() {
    // A live parameter coordinate retains the exact taped reference for the pure thermal chart.
    for (bool thermal_sigma : {false, true}) {
        auto parameters = properties_support::ethane();
        if (thermal_sigma) {
            parameters.sigma_term_component = {0}; parameters.sigma_term_amplitude = {0.15};
            parameters.sigma_term_exponent = {-0.003};
        }
        for (const auto& [form, correlation] : p3_forms()) {
            const auto record = p3_record(correlation);
            epcsaft::HelmholtzModel model(parameters, {}, record);
            epcsaft::HelmholtzModel taped(parameters, {{epcsaft::ParameterFamily::SegmentCount, {0}}}, record);
            for (double T : {std::nextafter(250.0, 0.0), 250.0, std::nextafter(250.0, 300.0),
                             300.0, std::nextafter(350.0, 300.0), 350.0, std::nextafter(350.0, 400.0)}) {
                for (double rho : {10.0, 10000.0}) {
                    const auto a = model.state(T, rho, {1.0}, true), b = taped.state(T, rho, {1.0}, true);
                    const std::string point = std::string(form) + "/" + epcsaft::core::optional_number(T) + "/"
                        + std::to_string(rho) + "/" + std::to_string(thermal_sigma);
                    const auto inputs = recording_support::fields({recording_support::field("T_K", T),
                        recording_support::field("rho_mol_m3", rho), recording_support::field("thermal_sigma", thermal_sigma)});
                    const auto same = [&](const char* quantity, const char* unit, double value, double reference) {
                        p3_compare("pure-T-V/" + point + "/" + quantity, quantity, unit, value, reference,
                            inputs, 1.0e-10);
                    };
                    same("residual_helmholtz", "1", a.residual_helmholtz, b.residual_helmholtz);
                    same("compressibility_factor", "1", a.compressibility_factor, b.compressibility_factor);
                    same("pressure", "Pa", a.pressure, b.pressure);
                    same("residual_entropy", "J/(mol K)", a.caloric(epcsaft::PropertyObservable::ResidualEntropy).value(), b.caloric(epcsaft::PropertyObservable::ResidualEntropy).value());
                    same("residual_internal_energy", "J/mol", a.caloric(epcsaft::PropertyObservable::ResidualInternalEnergy).value(), b.caloric(epcsaft::PropertyObservable::ResidualInternalEnergy).value());
                    same("residual_enthalpy", "J/mol", a.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value(), b.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value());
                    same("residual_isochoric_heat_capacity", "J/(mol K)", a.caloric(epcsaft::PropertyObservable::ResidualIsochoricHeatCapacity).value(), b.caloric(epcsaft::PropertyObservable::ResidualIsochoricHeatCapacity).value());
                    same("pressure_density_derivative", "J/mol", a.pressure_density_derivative, b.pressure_density_derivative);
                    CHECK(a.thermochemistry_status == b.thermochemistry_status);
                    for (std::size_t i = 0; i < a.calorics.size(); ++i) {
                        CHECK(a.calorics[i].has_value() == b.calorics[i].has_value());
                        if (a.calorics[i]) CHECK(close(*a.calorics[i], *b.calorics[i], 1.0e-10));
                    }
                    for (const auto member : std::array{
                        &epcsaft::State::isothermal_compressibility,
                        &epcsaft::State::isobaric_expansivity,
                        &epcsaft::State::heat_capacity_ratio,
                        &epcsaft::State::isentropic_compressibility,
                        &epcsaft::State::speed_of_sound,
                        &epcsaft::State::joule_thomson_coefficient,
                    }) {
                        CHECK((a.*member).has_value() == (b.*member).has_value());
                        if (a.*member) CHECK(close(*(a.*member), *(b.*member), 1.0e-10));
                    }
                    same("mu_over_RT", "1", *a.residual_chemical_potential_over_rt[0], *b.residual_chemical_potential_over_rt[0]);
                    if (a.log_fugacity_coefficient) same("ln_phi", "1", *(*a.log_fugacity_coefficient)[0], *(*b.log_fugacity_coefficient)[0]);
                    if ((*a.partial_molar_volume)[0]) same("partial_volume", "m3/mol", *(*a.partial_molar_volume)[0], 1.0 / rho);
                    if ((*a.partial_molar_enthalpy)[0]) {
                        same("pure_partial_h", "J/mol", *(*a.partial_molar_enthalpy)[0], *a.caloric(epcsaft::PropertyObservable::TotalEnthalpy));
                        same("pure_partial_s", "J/(mol K)", *(*a.partial_molar_entropy)[0], *a.caloric(epcsaft::PropertyObservable::TotalEntropy));
                        same("h=u+Pv", "J/mol", *a.caloric(epcsaft::PropertyObservable::TotalEnthalpy), *a.caloric(epcsaft::PropertyObservable::TotalInternalEnergy) + a.pressure / rho);
                    }
                }
            }
        }
    }
    const double R = epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    const double temperature = 320.0;
    const double density = 1000.0;
    const double standard_entropy = 50.0 + 30.0 * std::log(temperature / 300.0);
    const double expected_h = 1000.0 + 30.0 * (temperature - 300.0);
    const double expected_u = expected_h - R * temperature;
    const double expected_s = standard_entropy
        - R * std::log(density * R * temperature / 1.0e5);
    const auto forms = p3_forms();


    for (const auto& [name, correlation] : forms) {
        const auto record = p3_record(correlation);
        const auto ideal = epcsaft::evaluate_ideal_properties(record, temperature, density, {1.0});
        CHECK(ideal.value.has_value() && ideal.status == epcsaft::ThermochemistryStatus::Available);
        const auto inputs = p3_inputs(name);
        p3_compare(std::string("p3-form-value/") + name + "/h", "ideal_enthalpy", "J/mol",
                   ideal.value->enthalpy, expected_h, inputs);
        p3_compare(std::string("p3-form-value/") + name + "/u", "ideal_internal_energy", "J/mol",
                   ideal.value->internal_energy, expected_u, inputs);
        p3_compare(std::string("p3-form-value/") + name + "/s", "ideal_entropy", "J/(mol K)",
                   ideal.value->entropy, expected_s, inputs);
        p3_compare(std::string("p3-form-value/") + name + "/cp", "ideal_heat_capacity_cp", "J/(mol K)",
                   ideal.value->isobaric_heat_capacity, 30.0, inputs);
        p3_compare(std::string("p3-form-value/") + name + "/cv", "ideal_heat_capacity_cv", "J/(mol K)",
                   ideal.value->isochoric_heat_capacity, 30.0 - R, inputs);


        epcsaft::HelmholtzModel model(properties_support::ethane(), {}, record);
        const auto state = model.state(temperature, density, {1.0});
        CHECK(state.thermochemistry_status == epcsaft::ThermochemistryStatus::Available);
        CHECK(state.caloric(epcsaft::PropertyObservable::IdealEnthalpy).has_value() && state.caloric(epcsaft::PropertyObservable::IdealInternalEnergy).has_value()
              && state.caloric(epcsaft::PropertyObservable::IdealEntropy).has_value() && state.caloric(epcsaft::PropertyObservable::IdealIsobaricHeatCapacity).has_value()
              && state.caloric(epcsaft::PropertyObservable::IdealIsochoricHeatCapacity).has_value()
              && state.caloric(epcsaft::PropertyObservable::TotalEnthalpy).has_value() && state.caloric(epcsaft::PropertyObservable::TotalInternalEnergy).has_value()
              && state.caloric(epcsaft::PropertyObservable::TotalEntropy).has_value() && state.caloric(epcsaft::PropertyObservable::TotalIsochoricHeatCapacity).has_value());
        // Recorded for the Python transport rows; total = ideal + residual is the Engine's own definition.
        for (const auto& [key, unit, value] : std::array<std::tuple<const char*, const char*, double>, 5>{{
                 {"h", "J/mol", *state.caloric(epcsaft::PropertyObservable::TotalEnthalpy)}, {"u", "J/mol", *state.caloric(epcsaft::PropertyObservable::TotalInternalEnergy)},
                 {"s", "J/(mol K)", *state.caloric(epcsaft::PropertyObservable::TotalEntropy)}, {"cp", "J/(mol K)", *state.caloric(epcsaft::PropertyObservable::TotalIsobaricHeatCapacity)},
                 {"cv", "J/(mol K)", *state.caloric(epcsaft::PropertyObservable::TotalIsochoricHeatCapacity)}}})
            recording_support::observe(std::string("p3-total/") + name + "/" + key, key, unit, value, std::nullopt,
                "state-total", inputs);
    }

    for (const auto& [name, correlation] : forms) {
        for (double endpoint_temperature : {250.0, 350.0}) {
            const auto endpoint_state = epcsaft::evaluate_ideal_properties(
                p3_record(correlation), endpoint_temperature, density, {1.0}
            );
            CHECK(endpoint_state.value.has_value());
            const double h = 1000.0 + 30.0 * (endpoint_temperature - 300.0);
            const double u = h - R * endpoint_temperature;
            const double s = 50.0 + 30.0 * std::log(endpoint_temperature / 300.0)
                - R * std::log(density * R * endpoint_temperature / 1.0e5);
            const auto point = std::string(name) + "/" + recording_support::number(endpoint_temperature);
            const auto endpoint_inputs = p3_inputs(name, endpoint_temperature);
            p3_compare(std::string("p3-endpoint/") + point + "/h", "ideal_enthalpy", "J/mol",
                       endpoint_state.value->enthalpy, h, endpoint_inputs);
            p3_compare(std::string("p3-endpoint/") + point + "/u", "ideal_internal_energy", "J/mol",
                       endpoint_state.value->internal_energy, u, endpoint_inputs);
            p3_compare(std::string("p3-endpoint/") + point + "/s", "ideal_entropy", "J/(mol K)",
                       endpoint_state.value->entropy, s, endpoint_inputs);
            p3_compare(std::string("p3-endpoint/") + point + "/cp", "ideal_heat_capacity_cp", "J/(mol K)",
                       endpoint_state.value->isobaric_heat_capacity, 30.0, endpoint_inputs);
            p3_compare(std::string("p3-endpoint/") + point + "/cv", "ideal_heat_capacity_cv", "J/(mol K)",
                       endpoint_state.value->isochoric_heat_capacity, 30.0 - R, endpoint_inputs);
        }
    }

    {
        using namespace epcsaft;
        const auto nasa = std::find_if(forms.begin(), forms.end(), [](const auto& form) {
            return std::holds_alternative<IdealNASA9>(form.second.form);
        });
        CHECK(nasa != forms.end());
        auto record = p3_record(nasa->second);
        const auto pure = HelmholtzModel(properties_support::ethane(), {}, record).state(temperature, density, {1.0}, true);
        record.component_intervals.emplace_back();
        const std::vector<double> x{1.0, 0.0};
        const std::vector<PropertyObservable> calorics{
            PropertyObservable::TotalEnthalpy, PropertyObservable::TotalEntropy, PropertyObservable::TotalInternalEnergy,
            PropertyObservable::TotalIsobaricHeatCapacity, PropertyObservable::TotalIsochoricHeatCapacity};
        for (const bool outside : {false, true}) {
            if (outside) record.component_intervals[1] = {{400., 500., true, true, nasa->second}};
            HelmholtzModel model(properties_support::identical_ethane_pair(), {}, record);
            const auto state = model.state(temperature, density, x, true);
            CHECK(state.thermochemistry_status == ThermochemistryStatus::Available);
            for (const auto observable : calorics)
                CHECK(close(state.caloric(observable).value(), pure.caloric(observable).value(), 1e-12));
            for (const auto field : {&State::partial_molar_enthalpy, &State::partial_molar_entropy}) {
                const auto& partials = (state.*field).value();
                CHECK(close(partials[0].value(), (pure.*field).value()[0].value(), 1e-12));
                CHECK(!partials[1]);
            }
            for (const PressureActionDirection& direction : {PressureActionDirection{1., 0., {0., 0.}, {}},
                                                           PressureActionDirection{0., 1e4, {0., 0.}, {}}}) {
                const auto checks = model.pressure_action_difference(temperature, state.pressure, x, DensityBranch::Vapor,
                    calorics, direction, 0.01, 1e-6, 10.);
                CHECK(checks.size() == calorics.size());
                for (const auto& check : checks) CHECK(check.status == "passed");
            }
            CHECK(model.state(temperature, density, {0.9, 0.1}).thermochemistry_status ==
                  (outside ? ThermochemistryStatus::OutsideInterval : ThermochemistryStatus::MissingRecord));
            const auto perturbed = model.density_actions(temperature, density, x, calorics, {{0., 0., {-1., 1.}, {}}});
            for (const auto& item : perturbed.results) {
                CHECK(item.value && !item.action);
                CHECK(item.status == (outside ? PropertyActionStatus::OutsideInterval : PropertyActionStatus::MissingThermochemistry));
            }
        }
    }
    const auto binary = epcsaft::evaluate_ideal_properties(
        p3_binary_record(), temperature, density, {0.25, 0.75}
    );
    CHECK(binary.value.has_value());
    const double binary_h = 0.25 * expected_h + 0.75 * (2000.0 + 40.0 * (temperature - 300.0));
    const double binary_u = binary_h - R * temperature;
    const double binary_cp = 0.25 * 30.0 + 0.75 * 40.0;
    const double binary_s = 0.25 * (standard_entropy - R * std::log(
        0.25 * density * R * temperature / 1.0e5))
        + 0.75 * (70.0 + 40.0 * std::log(temperature / 300.0) - R * std::log(
            0.75 * density * R * temperature / 1.0e5));
    p3_compare("p3-mixing/h", "ideal_enthalpy", "J/mol", binary.value->enthalpy, binary_h,
               "x=0.25,0.75,T=320");
    p3_compare("p3-mixing/u", "ideal_internal_energy", "J/mol", binary.value->internal_energy, binary_u,
               "x=0.25,0.75,T=320");
    p3_compare("p3-mixing/s", "ideal_entropy", "J/(mol K)", binary.value->entropy, binary_s,
               "x=0.25,0.75,T=320");
    p3_compare("p3-mixing/cp", "ideal_heat_capacity_cp", "J/(mol K)", binary.value->isobaric_heat_capacity,
               binary_cp, "x=0.25,0.75,T=320");
    p3_compare("p3-mixing/cv", "ideal_heat_capacity_cv", "J/(mol K)", binary.value->isochoric_heat_capacity,
               binary_cp - R, "x=0.25,0.75,T=320");

    const auto endpoint_record = p3_record(forms.front().second);
    const auto outside = epcsaft::HelmholtzModel(
        properties_support::ethane(), {}, endpoint_record
    ).state(400.0, density, {1.0});
    const bool outside_partial = !outside.caloric(epcsaft::PropertyObservable::IdealEnthalpy).has_value()
        && std::isfinite(outside.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value());
    recording_support::compare_custom("p3-boundary/outside", "residual_only", "bool", outside_partial ? 1.0 : 0.0, 1.0,
        "absolute", outside_partial, "interval-owner", "T=400");
    const auto refused = [](const epcsaft::ThermochemistryRecord& record, const char* cause) {
        return recording_support::refusal([&] { epcsaft::validate_thermochemistry(record, 1); }).find(cause)
            != std::string::npos;
    };
    auto gap = endpoint_record;
    gap.component_intervals.front().push_back(epcsaft::IdealInterval{351.0, 360.0, true, true, forms.front().second});
    const bool gap_failed = refused(gap, "ideal anchor outside its correlation interval");
    auto overlap = endpoint_record;
    overlap.component_intervals.front().push_back(
        epcsaft::IdealInterval{250.0, 350.0, true, true, forms.front().second});
    const bool overlap_failed = refused(overlap, "overlapping or gapped ideal intervals");
    auto invalid = endpoint_record;
    invalid.component_intervals.front().front().correlation.source_pressure = 0.0;
    const bool pressure_failed = refused(invalid, "invalid ideal source pressure");
    recording_support::compare_custom("p3-boundary/gap", "gap_rejected", "bool", gap_failed ? 1.0 : 0.0, 1.0,
        "absolute", gap_failed, "interval-owner", "351-360 after 250-350");
    recording_support::compare_custom("p3-boundary/overlap", "overlap_rejected", "bool", overlap_failed ? 1.0 : 0.0,
        1.0, "absolute", overlap_failed, "interval-owner", "250-350 plus 250-350");
    recording_support::compare_custom("p3-boundary/pressure", "invalid_pressure_rejected", "bool",
        pressure_failed ? 1.0 : 0.0, 1.0, "absolute", pressure_failed, "input-validation", "Psrc=0");
    auto missing = endpoint_record;
    missing.component_intervals.clear();
    const bool missing_component_failed = refused(missing, "thermochemistry component order");
    recording_support::compare_custom("p3-boundary/missing-component", "missing_component_rejected", "bool",
        missing_component_failed ? 1.0 : 0.0, 1.0, "absolute", missing_component_failed, "input-validation",
        "component thermal record absent");

    const auto missing_record_state = epcsaft::HelmholtzModel(properties_support::ethane()).state(
        temperature, density, {1.0}
    );
    recording_support::compare_custom("p3-availability/missing-record", "thermochemistry_status", "enum",
        static_cast<double>(missing_record_state.thermochemistry_status), 0.0, "absolute",
        missing_record_state.thermochemistry_status == epcsaft::ThermochemistryStatus::MissingRecord, "status-owner",
        "no record");
    recording_support::compare_custom("p3-availability/outside", "thermochemistry_status", "enum",
        static_cast<double>(outside.thermochemistry_status), 2.0, "absolute",
        outside.thermochemistry_status == epcsaft::ThermochemistryStatus::OutsideInterval, "status-owner",
        "T=400 outside [250,350]");
    auto nonfinite_record = endpoint_record;
    std::get<epcsaft::IdealPolynomial>(
        nonfinite_record.component_intervals.front().front().correlation.form
    ).coefficients[0] = 1.0e308;
    const auto nonfinite = epcsaft::HelmholtzModel(
        properties_support::ethane(), {}, nonfinite_record
    ).state(temperature, density, {1.0});
    recording_support::compare_custom("p3-availability/nonfinite", "thermochemistry_status", "enum",
        static_cast<double>(nonfinite.thermochemistry_status), 3.0, "absolute",
        nonfinite.thermochemistry_status == epcsaft::ThermochemistryStatus::Nonfinite, "status-owner",
        "finite record with nonfinite evaluation");
    const auto negative_d = epcsaft::HelmholtzModel(
        properties_support::ethane(), {}, endpoint_record
    ).state(280.0, 4000.0, {1.0});
    const bool negative_d_partial = negative_d.thermochemistry_status == epcsaft::ThermochemistryStatus::Available
        && !negative_d.caloric(epcsaft::PropertyObservable::TotalIsobaricHeatCapacity).has_value()
        && std::isfinite(negative_d.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value());
    recording_support::compare_custom("p3-availability/negative-D", "partial_state", "bool",
        negative_d_partial ? 1.0 : 0.0, 1.0, "absolute", negative_d_partial, "partial-state", "T=280,rho=4000,D<0");
    const auto available_state = epcsaft::HelmholtzModel(
        properties_support::ethane(), {}, endpoint_record
    ).state(temperature, density, {1.0});
    recording_support::compare_custom("p3-availability/available", "thermochemistry_status", "enum",
        static_cast<double>(available_state.thermochemistry_status), 1.0, "absolute",
        available_state.thermochemistry_status == epcsaft::ThermochemistryStatus::Available, "status-owner",
        "T=320 inside [250,350]");

    auto high_pressure = endpoint_record;
    high_pressure.standard_pressure = 2.0e5;
    const auto low_state = epcsaft::evaluate_ideal_properties(endpoint_record, temperature, density, {1.0});
    const auto high_ideal = epcsaft::evaluate_ideal_properties(high_pressure, temperature, density, {1.0});
    CHECK(low_state.value.has_value() && high_ideal.value.has_value());
    p3_compare("p3-reference/h", "h_pressure_invariance", "J/mol",
               high_ideal.value->enthalpy, low_state.value->enthalpy, "P0=1e5 to 2e5");
    p3_compare("p3-reference/u", "u_pressure_invariance", "J/mol",
               high_ideal.value->internal_energy, low_state.value->internal_energy, "P0=1e5 to 2e5");
    p3_compare("p3-reference/s", "s_pressure_invariance", "J/(mol K)",
               high_ideal.value->entropy, low_state.value->entropy, "P0=1e5 to 2e5");
    p3_compare("p3-reference/cp", "cp_pressure_invariance", "J/(mol K)",
               high_ideal.value->isobaric_heat_capacity, low_state.value->isobaric_heat_capacity,
               "P0=1e5 to 2e5");
    p3_compare("p3-reference/cv", "cv_pressure_invariance", "J/(mol K)",
               high_ideal.value->isochoric_heat_capacity, low_state.value->isochoric_heat_capacity,
               "P0=1e5 to 2e5");
    const auto low_total = epcsaft::HelmholtzModel(
        properties_support::ethane(), {}, endpoint_record
    ).state(temperature, density, {1.0});
    const auto high_total = epcsaft::HelmholtzModel(
        properties_support::ethane(), {}, high_pressure
    ).state(temperature, density, {1.0});
    for (const auto& item : std::array<std::tuple<const char*, double, double, const char*>, 5>{
        std::tuple{"h", *low_total.caloric(epcsaft::PropertyObservable::TotalEnthalpy), *high_total.caloric(epcsaft::PropertyObservable::TotalEnthalpy), "J/mol"},
        {"u", *low_total.caloric(epcsaft::PropertyObservable::TotalInternalEnergy), *high_total.caloric(epcsaft::PropertyObservable::TotalInternalEnergy), "J/mol"},
        {"s", *low_total.caloric(epcsaft::PropertyObservable::TotalEntropy), *high_total.caloric(epcsaft::PropertyObservable::TotalEntropy), "J/(mol K)"},
        {"cp", *low_total.caloric(epcsaft::PropertyObservable::TotalIsobaricHeatCapacity), *high_total.caloric(epcsaft::PropertyObservable::TotalIsobaricHeatCapacity), "J/(mol K)"},
        {"cv", *low_total.caloric(epcsaft::PropertyObservable::TotalIsochoricHeatCapacity), *high_total.caloric(epcsaft::PropertyObservable::TotalIsochoricHeatCapacity), "J/(mol K)"}
    }) {
        const auto [quantity, low, high, unit] = item;
        const auto point = std::string("total-") + quantity;
        p3_compare(std::string("p3-reference/") + point, "total_pressure_invariance", unit,
                   high, low, "State P0=1e5 to 2e5");
    }

    const epcsaft::ReactionLogPolynomial correlation{
        2.0, -1200.0, 0.4, -0.003, 300.0, 293.15, 393.15, "P0"
    };

    // PHREEQC v3.9.0 WATEQ4F, H+ + CO3-2 = HCO3-; pinned LK_SPECIES replay (#790).
    const double ln10 = std::log(10.0), tref_phreeqc = 298.15;
    const epcsaft::ReactionLogPolynomial bicarbonate{ln10 * 107.8871 - 38.92561 * std::log(tref_phreeqc),
        ln10 * -5151.79, -38.92561, ln10 * 0.03252849, tref_phreeqc, 298.15, 423.15,
        "PHREEQC-WATEQ4F", ln10 * 563713.9, 0.0};
    const std::array<double, 6> phreeqc{10.32885437851, 10.17440127629, 10.12525183557,
        10.15523535789, 10.24662341286, 10.38703684093};
    for (std::size_t i = 0; i < phreeqc.size(); ++i) {
        const double t = 298.15 + 25.0 * i;
        const double value = epcsaft::evaluate_reaction_properties(bicarbonate, t).ln_k / ln10;
        recording_support::compare("p3-reaction/bicarbonate/" + std::to_string(i), "log10_K", "1", value, phreeqc[i],
            recording_support::Rule::Absolute, 1e-10, 0.0, "PHREEQC-LK_SPECIES", "T=" + std::to_string(t));
    }
    for (const auto terms : {std::pair{90000.0, 0.0}, std::pair{0.0, 1e-6}, std::pair{90000.0, 1e-6}}) {
        const epcsaft::ReactionLogPolynomial law{0, 0, 0, 0, 350, 300, 400, "basis-verification", terms.first, terms.second};
        for (std::size_t order = 1; order <= 3; ++order) {
            for (const double h : {0.01, 0.005, 0.0025}) {
                const double exact = epcsaft::reaction_log_value(law, 350.0, order);
                const double fd = (epcsaft::reaction_log_value(law, 350.0 + h, order - 1)
                    - epcsaft::reaction_log_value(law, 350.0 - h, order - 1)) / (2.0 * h);
                recording_support::compare("p3-reaction/terms/" + std::to_string(terms.first) + "/"
                    + std::to_string(terms.second) + "/" + std::to_string(order) + "/" + std::to_string(h),
                    "dlnK_dT_order", ("K^-" + std::to_string(order)).c_str(), exact, fd,
                    recording_support::Rule::ReferenceScale, 1e-12, 1e-7, "central-difference",
                    "T=350;h=" + std::to_string(h));
            }
        }
    }
    for (const auto member : {&epcsaft::ReactionLogPolynomial::e, &epcsaft::ReactionLogPolynomial::f}) {
        auto invalid = correlation;
        invalid.*member = std::numeric_limits<double>::infinity();
        CHECK(recording_support::refusal([&] { (void)epcsaft::evaluate_reaction_properties(invalid, 350.0); })
            .find("invalid reaction correlation") != std::string::npos);
    }

    const auto reaction = epcsaft::evaluate_reaction_properties(correlation, 350.0);
    const double expected_ln_k = 2.0 - 1200.0 / 350.0
        + 0.4 * std::log(350.0 / 300.0) - 0.003 * 350.0;
    const double expected_derivative = 1200.0 / (350.0 * 350.0) + 0.4 / 350.0 - 0.003;
    p3_compare("p3-reaction/ln-k", "ln_k", "1", reaction.ln_k, expected_ln_k,
               "T=350");
    CHECK(reaction.k.has_value());
    p3_compare("p3-reaction/dk", "dln_k_dT", "1/K", reaction.derivative, expected_derivative,
               "T=350");
    p3_compare("p3-reaction/h", "reaction_enthalpy", "J/mol", reaction.enthalpy,
               R * 350.0 * 350.0 * expected_derivative, "T=350");

    const auto lower = epcsaft::evaluate_reaction_properties(correlation, correlation.temperature_min);
    const auto upper = epcsaft::evaluate_reaction_properties(correlation, correlation.temperature_max);
    const bool endpoints = lower.k.has_value() && upper.k.has_value();
    const bool finite_k = lower.k.has_value() && upper.k.has_value()
        && std::isfinite(*lower.k) && std::isfinite(*upper.k);
    const bool outside_k = recording_support::refusal([&] { epcsaft::evaluate_reaction_properties(correlation, 280.0); })
        .find("temperature outside reaction correlation") != std::string::npos;
    recording_support::compare_custom("p3-reaction/endpoints", "K_endpoint_available", "bool", endpoints ? 1.0 : 0.0,
        1.0, "absolute", endpoints, "correlation-interval", "Tmin/Tmax inclusive");
    recording_support::compare_custom("p3-reaction/finite-k", "K_finite", "bool", finite_k ? 1.0 : 0.0, 1.0,
        "absolute", finite_k, "finite-K", "Tmin/Tmax");
    const auto overflow = epcsaft::evaluate_reaction_properties(
        {1000.0, 0.0, 0.0, 0.0, 300.0, 293.15, 393.15, "P0"}, 300.0
    );
    const auto underflow = epcsaft::evaluate_reaction_properties(
        {-1000.0, 0.0, 0.0, 0.0, 300.0, 293.15, 393.15, "P0"}, 300.0
    );
    const bool k_separate = !overflow.k.has_value() && !underflow.k.has_value()
        && std::isfinite(overflow.ln_k) && std::isfinite(underflow.ln_k)
        && std::isfinite(overflow.derivative) && std::isfinite(underflow.enthalpy);
    recording_support::compare_custom("p3-reaction/k-unavailable", "K_availability_separate", "bool",
        k_separate ? 1.0 : 0.0, 1.0, "absolute", k_separate, "finite-K", "ln K=+/-1000");
    recording_support::compare_custom("p3-reaction/outside", "K_outside_rejected", "bool", outside_k ? 1.0 : 0.0, 1.0,
        "absolute", outside_k, "correlation-interval", "T=280 outside [293.15,393.15]");


    const double tref = correlation.reference_temperature;
    const double species_h_ref = R * (-correlation.b + correlation.c * tref + correlation.d * tref * tref);
    const auto species_h = [=](double t) {
        return species_h_ref + R * (correlation.c * (t - tref) + correlation.d * (t * t - tref * tref));
    };
    p3_compare("p3-reaction/species-vanthoff", "species_delta_h", "J/mol",
               species_h(350.0), reaction.enthalpy, "supplied h_i(Tref),cp_i(T)");
    constexpr int integration_steps = 1000;
    const double integration_step = (350.0 - tref) / integration_steps;
    double species_integral = species_h(tref) / (R * tref * tref) + species_h(350.0) / (R * 350.0 * 350.0);
    for (int i = 1; i < integration_steps; ++i) {
        const double t = tref + i * integration_step;
        species_integral += (i % 2 == 0 ? 2.0 : 4.0) * species_h(t) / (R * t * t);
    }
    species_integral *= integration_step / 3.0;
    p3_compare("p3-reaction/species-integral", "ln_k_species_integral", "1",
               species_integral, reaction.ln_k
                   - epcsaft::evaluate_reaction_properties(correlation, tref).ln_k,
               "supplied h_i(Tref),cp_i(T),Simpson-1000", 1.0e-8);
    auto without_state = correlation;
    without_state.standard_state_id.clear();
    const bool missing_standard_state = recording_support::refusal([&] {
        epcsaft::evaluate_reaction_properties(without_state, 350.0);
    }).find("missing standard-state identity") != std::string::npos;
    recording_support::compare_custom("p3-reaction/missing-standard-state", "standard_state_required", "bool",
        missing_standard_state ? 1.0 : 0.0, 1.0, "absolute", missing_standard_state, "input-validation",
        "correlation identity absent and no gauge substitute");
}


void mixed_solvent_suppression_actions(epcsaft::ParameterDocument document) {
    using namespace epcsaft;
    document.permittivity_choice = "solvent-volume-weighting-ion-specific-suppression";
    document.entries.insert(document.entries.end(), {
        {"a/Na", "ion_solvent_suppression_coefficient", {0, 2}, 3.62, "dimensionless"},
        {"a/Cl", "ion_solvent_suppression_coefficient", {0, 3}, 6.80, "dimensionless"},
        {"b/Na", "ion_solvent_suppression_coefficient", {1, 2}, 17.78, "dimensionless"},
        {"b/Cl", "ion_solvent_suppression_coefficient", {1, 3}, 13.29, "dimensionless"},
        {"a/T", "permittivity_term_coefficient", {0, 0, 1}, -0.25, "1 / kelvin"},
        {"a/T0", "permittivity_reference_temperature", {0}, 298.15, "kelvin"},
    });
    const HelmholtzModel model(build_parameters(document));
    using AD = CppAD::AD<double>;
    std::vector<AD> path{0.0};
    CppAD::Independent(path);
    const AD t = 298.15 + 10.0 * path[0], salt = .02 + .03 * path[0];
    const AD a = .6 - .2 * path[0], b = 1.0 - a - 2.0 * salt;
    const auto epsilon = bulk_relative_permittivity(t, AD(9000.0), {a, b, salt, salt}, model.parameters());
    CppAD::ADFun<double> tape(path, std::vector<AD>{epsilon});
    const auto derivative = [&](double point, int order) {
        double value = tape.Forward(0, std::vector<double>{point})[0];
        for (int k = 1; k <= order; ++k)
            value = tape.Forward(k, std::vector<double>{k == 1 ? 1.0 : 0.0})[0];
        return value * (order == 3 ? 6.0 : order == 2 ? 2.0 : 1.0);
    };
    const std::vector<double> steps{.04, .02, .01, .005, .0025, .00125, .000625, .0003125};
    for (int order : {1, 2, 3}) {
        const double exact = derivative(0.0, order);
        std::vector<double> differences, errors;
        for (double h : steps) {
            const double difference = (derivative(h, order - 1) - derivative(-h, order - 1)) / (2.0 * h);
            differences.push_back(difference);
            errors.push_back(std::abs(difference - exact) / std::max(1.0, std::abs(exact)));
        }
        const auto best = std::min_element(errors.begin(), errors.end()) - errors.begin();
        CHECK(errors[0] <= 1e-6 || errors[1] <= .35 * errors[0]);
        recording_support::compare("mixed-solvent-suppression/order-" + std::to_string(order),
            "permittivity directional derivative", "1", differences[best], exact, recording_support::Rule::ReferenceOrOne,
            0.0, 1e-6, "central differences of preceding derivative",
            recording_support::fields({recording_support::field("steps", steps),
                recording_support::field("normalized_errors", errors),
                recording_support::field("rung_ratio", errors[1] / errors[0])}));
    }
}

void solvent_mixture_permittivity() {
    const auto document = [](const char* choice, double mass_a, double mass_b) {
        epcsaft::ParameterDocument doc;
        doc.component_ids = {"solvent-a", "solvent-b", "Na+", "Cl-"};
        doc.base_choice = "pc-saft";
        doc.association_choice = "none";
        doc.electrolyte_choice = "fully-dissociated-debye-huckel";
        doc.ionic_dispersion_choice = "all-ion-pairs";
        doc.permittivity_choice = choice;
        const std::array<double, 4> charge{0., 0., 1., -1.};
        for (std::size_t i = 0; i < charge.size(); ++i) {
            doc.entries.push_back({"charge", "charge_number", {i}, charge[i], "elementary-charge"});
            doc.entries.push_back({"segments", "segment_count", {i}, 1., "dimensionless"});
            doc.entries.push_back({"diameter", "sigma_constant", {i}, 3., "angstrom"});
            doc.entries.push_back({"dispersion", "dispersion_energy_over_k", {i}, 200., "kelvin"});
            if (charge[i] != 0.) {
                doc.entries.push_back({"packing", "packing_diameter", {i}, 3., "angstrom"});
                doc.entries.push_back({"screening", "debye_huckel_diameter", {i}, 3., "angstrom"});
            }
            for (std::size_t j = 0; j < i; ++j)
                doc.entries.push_back({"kij", "k_ij", {j, i}, 0., "dimensionless"});
        }
        doc.entries.push_back({"mass", "molar_mass", {0}, mass_a, "gram / mole"});
        doc.entries.push_back({"mass", "molar_mass", {1}, mass_b, "gram / mole"});
        return doc;
    };
    constexpr double temperature = 298.15, density = 9000.;
    constexpr double fraction = 0.65, dx = 1.e-5, dT = 1.e-3;
    // Absolute allowances for double-precision evaluation and the central-difference truncation and roundoff.
    constexpr double value_allowance = 1.e-12, slope_allowance = 1.e-8;
    const auto check = [&](const char* id, const char* unit, double actual, double expected,
                           const char* reference, double allowance, double T) {
        recording_support::compare(id, id, unit, actual, expected, recording_support::Rule::Absolute,
            allowance, 0., reference, recording_support::field("temperature_K", T));
    };
    const auto value = [&](const epcsaft::HelmholtzModel& model, double T, double x) {
        return model.state(T, density, {x, 1. - x, 0., 0.}).bulk_relative_permittivity;
    };
    const auto derivative = [&](const epcsaft::HelmholtzModel& model, double T, double x, double T_step, double x_step) {
        return model.bulk_relative_permittivity_series({T, T_step}, {density, 0.},
            {{x, x_step}, {1. - x, -x_step}, {0., 0.}, {0., 0.}})[1];
    };
    const auto composition_difference = [&](const epcsaft::HelmholtzModel& model) {
        return (value(model, temperature, fraction + dx) - value(model, temperature, fraction - dx)) / (2. * dx);
    };

    // Novak et al., Eq. (1) and Table 3. Rounded test volumes in L/mol at 298.15 K, 1 bar.
    const double methanol = std::pow(10., 1.514), butanol = 17.58;
    constexpr double v_a = 0.0407, v_b = 0.0920;
    auto volume_doc = document("solvent-volume-weighting", 32.04186, 74.1216);
    volume_doc.entries.insert(volume_doc.entries.end(), {
        {"methanol", "relative_permittivity", {0}, methanol, "dimensionless"},
        {"1-butanol", "relative_permittivity", {1}, butanol, "dimensionless"},
        {"methanol", "solvent_molar_volume", {0}, v_a, "liter / mole"},
        {"1-butanol", "solvent_molar_volume", {1}, v_b, "liter / mole"},
        {"volume T", "solvent_volume_reference_temperature", {}, temperature, "kelvin"},
        {"volume P", "solvent_volume_reference_pressure", {}, 1.e5, "pascal"},
    });
    mixed_solvent_suppression_actions(volume_doc);
    const epcsaft::HelmholtzModel volume(epcsaft::build_parameters(volume_doc));
    const double phi = 1. / (1. + (1. - fraction) / fraction * v_b / v_a);
    const double volume_reference = butanol + phi * (methanol - butanol);
    check("solvent-volume/value", "1", value(volume, temperature, fraction), volume_reference,
        "Novak Eq. 1, Table 3", value_allowance, temperature);
    check("solvent-volume/composition", "1", derivative(volume, temperature, fraction, 0., 1.),
        composition_difference(volume), "central difference h=1e-5", slope_allowance, temperature);
    constexpr double s = 0.8, ion = (1. - s) / 2.;
    const std::vector<double> salted{s * fraction, s * (1. - fraction), ion, ion};
    std::vector<std::vector<double>> salted_series;
    for (double x : salted) salted_series.push_back({x, 0.});
    const double denominator = salted[0] * v_a + salted[1] * v_b;
    const std::array<double, 4> partials{
        v_a * (methanol - volume_reference) / denominator,
        v_b * (butanol - volume_reference) / denominator, 0., 0.};
    const std::array<const char*, 4> names{"solvent-volume/partial-methanol", "solvent-volume/partial-butanol",
        "solvent-volume/partial-cation", "solvent-volume/partial-anion"};
    for (std::size_t i = 0; i < salted.size(); ++i) {
        salted_series[i][1] = 1.;
        const auto series = volume.bulk_relative_permittivity_series({temperature, 0.}, {density, 0.}, salted_series);
        check(names[i], "1", series[1], partials[i], "analytical partial of Novak Eq. 1", value_allowance, temperature);
        salted_series[i][1] = 0.;
    }
    for (std::size_t order : {1U, 2U}) {
        const auto message = recording_support::refusal([&] {
            const std::vector<std::vector<double>> ions_only{{0., 1.}, {0., -1.}, {0.5, 0.}, {0.5, 0.}};
            volume.bulk_relative_permittivity_series(std::vector<double>(order, temperature),
                std::vector<double>(order, density), ions_only);
        });
        CHECK(message.find("permittivity has no solvent denominator") != std::string::npos);
    }

    // Perdomo et al., Eqs. (75)-(77), Table 2. Acetone and acetic acid on the Engine solvent partial-density basis.
    auto arithmetic_doc = document("solvent-density-temperature-arithmetic", 58.0791, 60.0520);
    arithmetic_doc.entries.insert(arithmetic_doc.entries.end(), {
        {"acetone", "dielectric_volume", {0}, 0.2391, "liter / mole"},
        {"acetone", "dielectric_temperature", {0}, 2221.700, "kelvin"},
        {"acetic acid", "dielectric_volume", {1}, -0.7275, "liter / mole"},
        {"acetic acid", "dielectric_temperature", {1}, 177.4429, "kelvin"},
    });
    const epcsaft::HelmholtzModel arithmetic(epcsaft::build_parameters(arithmetic_doc));
    arithmetic_doc.permittivity_choice = "solvent-density-temperature";
    const epcsaft::HelmholtzModel separate(epcsaft::build_parameters(arithmetic_doc));
    const double d_a = 0.2391 * (2221.700 / temperature - 1.), d_b = -0.7275 * (177.4429 / temperature - 1.);
    const double d_ab = (d_a + d_b) / 2., other = 1. - fraction;
    const double pair_mix = fraction * fraction * d_a + 2. * fraction * other * d_ab + other * other * d_b;
    check("arithmetic-density/pure", "1", value(arithmetic, temperature, 1.), value(separate, temperature, 1.),
        "Perdomo Eq. 74, pure limit of both forms", value_allowance, temperature);
    check("arithmetic-density/binary", "1", value(arithmetic, temperature, fraction), 1. + density / 1000. * pair_mix,
        "Perdomo Eqs. 75-77, Table 2", value_allowance, temperature);
    check("arithmetic-density/salted-value", "1", arithmetic.state(temperature, density, salted).bulk_relative_permittivity,
        1. + density * s / 1000. * pair_mix, "Perdomo pair mean at Engine solvent partial density", value_allowance, temperature);
    const double slope_salted = -density / (1000. * temperature * temperature)
        * (salted[0] * 0.2391 * 2221.700 - salted[1] * 0.7275 * 177.4429);
    check("arithmetic-density/salted-temperature", "1/K",
        arithmetic.bulk_relative_permittivity_series({temperature, 1.}, {density, 0.}, salted_series)[1],
        slope_salted, "analytical fixed-density derivative", value_allowance, temperature);
    check("arithmetic-density/temperature", "1/K", derivative(arithmetic, temperature, fraction, 1., 0.),
        (value(arithmetic, temperature + dT, fraction) - value(arithmetic, temperature - dT, fraction)) / (2. * dT),
        "central difference h=1e-3 K", slope_allowance, temperature);
    check("arithmetic-density/composition", "1", derivative(arithmetic, temperature, fraction, 0., 1.),
        composition_difference(arithmetic), "central difference h=1e-5", slope_allowance, temperature);

    // Zuo and Furst water correlation as reproduced in Novak et al., Table 3.
    auto water_doc = document("solvent-only", 18.01528, 32.04186);
    water_doc.entries.insert(water_doc.entries.end(), {
        {"water", "relative_permittivity", {0}, -19.2905, "dimensionless"},
        {"water", "permittivity_reference_temperature", {0}, 0., "kelvin"},
        {"water/T", "permittivity_reciprocal_temperature_coefficient", {0, 0}, 29814.5, "kelvin"},
        {"water*T", "permittivity_term_coefficient", {1, 0, 1}, -0.019678, "1 / kelvin"},
        {"water*T^2", "permittivity_term_coefficient", {2, 0, 2}, 1.3189e-4, "1 / kelvin ** 2"},
        {"water*T^3", "permittivity_term_coefficient", {3, 0, 3}, -3.1144e-7, "1 / kelvin ** 3"},
    });
    const epcsaft::HelmholtzModel water(epcsaft::build_parameters(water_doc));
    for (double T : {288.15, 323.15, 403.15}) {
        const double source = 29814.5 / T - 19.2905 + T * (-0.019678 + T * (1.3189e-4 - 3.1144e-7 * T));
        const double slope = -29814.5 / (T * T) - 0.019678 + T * (2.6378e-4 - 9.3432e-7 * T);
        check("reciprocal-temperature/value", "1", value(water, T, 1.), source,
            "Novak Table 3", value_allowance, T);
        check("reciprocal-temperature/slope", "1/K", derivative(water, T, 1., 1., 0.), slope,
            "analytical derivative of Novak Table 3", value_allowance, T);
    }

    // Bulow et al., section 2.3 and Table 5. Methanol + ethanol + NaCl with explicit ionic values.
    auto mole_doc = document("full-species-mole-weighting", 32.04186, 46.06844);
    const double e_meoh = 90.09 - 0.192 * temperature, e_etoh = 68.47 - 0.146 * temperature;
    mole_doc.entries.insert(mole_doc.entries.end(), {
        {"methanol", "relative_permittivity", {0}, e_meoh, "dimensionless"},
        {"ethanol", "relative_permittivity", {1}, e_etoh, "dimensionless"},
        {"Na+", "relative_permittivity", {2}, 8., "dimensionless"},
        {"Cl-", "relative_permittivity", {3}, 8., "dimensionless"},
    });
    const epcsaft::HelmholtzModel mole(epcsaft::build_parameters(mole_doc));
    const std::vector<double> salt{0.55, 0.25, 0.1, 0.1};
    const double actual = mole.state(temperature, density, salt).bulk_relative_permittivity;
    check("full-species-mole/value", "1", actual, 0.55 * e_meoh + 0.25 * e_etoh + 1.6,
        "Bulow section 2.3, Table 5", value_allowance, temperature);
    mole_doc.permittivity_choice = "component-permittivity-mixing";
    const epcsaft::HelmholtzModel mass(epcsaft::build_parameters(mole_doc));
    const double solvent_mole = 0.55 * e_meoh + 0.25 * e_etoh;
    CHECK(std::abs(actual - mass.state(temperature, density, salt).bulk_relative_permittivity) > value_allowance);
    CHECK(std::abs(actual - solvent_mole) > value_allowance);
    CHECK(std::abs(actual - solvent_mole / 0.8) > value_allowance);
}

// The aqueous 2B-water Na+/Cl- liquid under the component-mixing, density-temperature and dipolar permittivity forms.
std::array<epcsaft::Parameters, 3> permittivity_variants() {
    auto component_mixing = properties_support::aqueous_electrolyte();
    component_mixing.permittivity_form = epcsaft::PermittivityForm::ComponentMixing;
    component_mixing.relative_permittivity = {78.09, 8.0, 8.0};
    auto density_temperature = properties_support::aqueous_electrolyte();  // Yang2024 water d_V, d_T (full EOS 6.2)
    density_temperature.permittivity_form = epcsaft::PermittivityForm::DensityTemperature;
    density_temperature.dielectric_volume_m3_per_mol = {3.777e-4, 0.0, 0.0};
    density_temperature.dielectric_temperature_k = {1403.0, 0.0, 0.0};
    auto dipolar = properties_support::aqueous_electrolyte();  // Rueben2024 PT2 records (full EOS 6.4)
    dipolar.permittivity_form = epcsaft::PermittivityForm::DipolarPerturbation;
    dipolar.dipole_scaling_debye2 = {5.199, 5.407, 2.563};
    dipolar.correlation_integral_parameter = {0.1276, 0.215, 0.138};
    return {component_mixing, density_temperature, dipolar};
}

// Issue 26: every native permittivity form on the aqueous 2B-water Na+/Cl- liquid.
// A density-dependent eps_r enters pressure, the closure and every pressure-chart chain.
void modular_permittivity_actions() {
    auto ion_suppression = properties_support::aqueous_electrolyte();
    const auto [component_mixing, density_temperature, dipolar] = permittivity_variants();
    const std::array<std::pair<const char*, epcsaft::Parameters>, 4> forms = {{
        {"ion-suppression", ion_suppression}, {"component-mixing", component_mixing},
        {"density-temperature", density_temperature}, {"dipolar", dipolar}}};
    const std::vector<epcsaft::ActiveParameter> active = {
        {epcsaft::ParameterFamily::Kij, {1, 3}},
        {epcsaft::ParameterFamily::AssociationEnergyOverK, {1, 2}}};
    const std::vector<epcsaft::PropertyObservable> observables = {
        epcsaft::PropertyObservable::ResidualEnthalpy,
        epcsaft::PropertyObservable::ResidualEntropy,
        epcsaft::PropertyObservable::ResidualIsobaricHeatCapacity};
    const auto parameter = [](double kij, double energy) {
        return std::vector<epcsaft::ParameterActionDirection>{
            {epcsaft::ParameterFamily::Kij, {1, 3}, kij},
            {epcsaft::ParameterFamily::AssociationEnergyOverK, {1, 2}, energy}};
    };
    const std::array<std::vector<epcsaft::ParameterActionDirection>, 3> theta = {
        parameter(0.01, 20.0), parameter(-0.005, -10.0), parameter(0.002, 5.0)};
    const std::array<double, 3> temperature_direction = {1.0, -0.5, 0.2};
    const std::array<std::vector<double>, 3> composition_direction = {{
        {-0.02, 0.01, 0.01}, {0.01, -0.005, -0.005}, {0.004, -0.002, -0.002}}};
    const std::array<double, 3> density_direction = {200.0, -100.0, 50.0};
    const std::array<double, 3> pressure_direction = {3.0e5, -2.0e5, 1.0e5};  // every stencil P > 0
    const std::array<double, 3> tolerances = {5.0e-6, 5.0e-5, 5.0e-4};
    const std::vector<double> x = {0.96, 0.02, 0.02};
    // 2 MPa: at least 1 MPa from the ion-bearing vapor-root fold of every form (scan below).
    constexpr double temperature = 298.15, pressure = 2.0e6;
    const std::array<double, 12> scan = {
        2e3, 1e4, 2e4, 5e4, 9e4, 9.5e4, 1e5, 2e5, 5e5, 1e6, 2e6, 5e6};
    const auto actions_match = [&](const char* name, const epcsaft::Parameters& parameters,
            const std::vector<epcsaft::ActiveParameter>& active,
            const std::array<std::vector<epcsaft::ParameterActionDirection>, 3>& theta, const std::vector<double>& x,
            const std::array<std::vector<double>, 3>& composition_direction, double pressure) {
        const epcsaft::HelmholtzModel model(parameters, active);
        const auto root = model.state_at_pressure(
            temperature, pressure, x, epcsaft::DensityBranch::Liquid);
        const double rho = root.molar_density;
        // Z - 1 = rho d(a_res)/d(rho) at fixed T, x: a dropped d(eps_r)/d(rho) fails it.
        const double h = 1.0e-5 * rho;
        const double slope = (model.state(temperature, rho + h, x).residual_helmholtz
            - model.state(temperature, rho - h, x).residual_helmholtz) / (2.0 * h);
        const double identity_reference = 1.0 + rho * slope;
        const bool identity_ok = std::abs(root.compressibility_factor - identity_reference)
            <= 1.0e-8 * std::abs(identity_reference - 1.0);
        recording_support::compare_custom(std::string("issue26/pressure/") + name, "compressibility_factor", "1",
            root.compressibility_factor, identity_reference, "relative", identity_ok, "central-difference",
            recording_support::fields({recording_support::field("form", name),
                recording_support::field("rho", rho),
                recording_support::field("epsilon_r", root.bulk_relative_permittivity),
                recording_support::field("relative_step", 1.0e-5)}));
        for (const bool pressure_chart : {false, true}) {
            for (std::size_t order = 1; order <= 3; ++order) {
                std::vector<epcsaft::DensityActionDirection> density_request;
                std::vector<epcsaft::PressureActionDirection> pressure_request;
                for (std::size_t k = 0; k < order; ++k) {
                    density_request.push_back({temperature_direction[k], density_direction[k],
                        composition_direction[k], theta[k]});
                    pressure_request.push_back({temperature_direction[k], pressure_direction[k],
                        composition_direction[k], theta[k]});
                }
                const auto batch = pressure_chart
                    ? model.pressure_actions(temperature, pressure, x,
                        epcsaft::DensityBranch::Liquid, observables, pressure_request)
                    : model.density_actions(temperature, rho, x, observables, density_request);
                const auto action_reference = pressure_chart
                    ? property_action_reference(parameters, active, std::nullopt, temperature, pressure, x,
                        observables, pressure_request, epcsaft::DensityBranch::Liquid)
                    : property_action_reference(parameters, active, std::nullopt, temperature, rho, x,
                        observables, density_request);
                for (std::size_t index = 0; index < observables.size(); ++index) {
                    const double fine = action_reference.value[index];
                    const double middle = action_reference.middle[index];
                    const double allowance = tolerances[order - 1] * action_reference.scale[index];
                    const auto& result = batch.results[index];
                    const bool ok = result.status == epcsaft::PropertyActionStatus::Available
                        && result.action.has_value()
                        && std::abs(*result.action - fine) <= allowance
                        && action_reference.uncertainty[index] <= allowance;
                    const std::string point = std::string(name) + (pressure_chart ? "/P/" : "/rho/")
                        + std::to_string(order) + "/" + std::to_string(index);
                    recording_support::compare_custom("issue26/action/" + point, "action", "native",
                        result.action.value_or(std::numeric_limits<double>::quiet_NaN()), fine,
                        "tolerance_times_chart_term_scale", ok, "central-difference-refinement",
                        recording_support::fields({recording_support::field("form", name),
                            recording_support::field("chart", pressure_chart ? "T,P,x,theta" : "T,rho,x,theta"),
                            recording_support::field("order", order),
                            recording_support::field("observable", index),
                            recording_support::field("status", static_cast<int>(result.status)),
                            recording_support::field("reference_fine", fine),
                            recording_support::field("reference_middle", middle),
                            recording_support::field("tolerance", tolerances[order - 1]),
                            recording_support::field("term_scale", action_reference.scale[index]),
                            recording_support::field("reference_uncertainty", action_reference.uncertainty[index]),
                            recording_support::field("allowance", allowance)}));
                }
            }
        }
        return root.bulk_relative_permittivity;
    };
    for (const auto& [name, parameters] : forms) {
        const epcsaft::HelmholtzModel model(parameters, active);
        double previous_liquid = 0.0;
        std::size_t scan_index = 0;
        // Independent native 4096/16384-cell diagnostics retained for #513, at the same declared inputs.
        const std::array<double, 12> liquid_reference = {56247.49942614573, 56247.597994176765, 56247.72120232484,
            56248.09081416554, 56248.583600548125, 56248.64519648327, 56248.70679189342, 56249.93858986418,
            56253.63272468506, 56259.7854243374, 56272.075143997776, 56308.81964538034};
        const std::array<double, 3> vapor_reference = {0.8503966976383335, 4.685632278617003, 10.471760503385712};
        for (const double scan_pressure : scan) {
            const auto liquid = model.state_at_pressure(
                temperature, scan_pressure, x, epcsaft::DensityBranch::Liquid);
            const auto vapor = model.state_at_pressure(
                temperature, scan_pressure, x, epcsaft::DensityBranch::Vapor);
            const int roots = liquid.stable_root_count.value_or(-1);
            // One stable root: both requests return it unlabelled. Two: liquid is the denser.
            // The liquid root rises monotonically in P, so no request switched branch.
            const bool ok = liquid.molar_density > previous_liquid
                && vapor.stable_root_count == liquid.stable_root_count
                && (roots == 1 ? close(vapor.molar_density, liquid.molar_density, 1e-10)
                        && liquid.density_branch == epcsaft::DensityBranch::Unspecified
                    : roots == 2 && vapor.molar_density < 1.0e-2 * liquid.molar_density
                        && liquid.density_branch == epcsaft::DensityBranch::Liquid)
                && std::abs(liquid.pressure - scan_pressure) <= epcsaft::policy::DENSITY_ROOT_RESIDUAL.value
                    * liquid.molar_density * epcsaft::GAS_CONSTANT_J_PER_MOL_K * temperature;
            if (parameters.permittivity_form.is(epcsaft::PermittivityForm::DensityTemperature)) {
                CHECK(close(liquid.molar_density, liquid_reference[scan_index], 1e-10));
                CHECK(close(vapor.molar_density, scan_index < 3 ? vapor_reference[scan_index] : liquid_reference[scan_index], 1e-10));
                CHECK(roots == (scan_index < 3 ? 2 : 1));
                CHECK(vapor.density_branch == (scan_index < 3 ? epcsaft::DensityBranch::Vapor : epcsaft::DensityBranch::Unspecified));
                CHECK(vapor.pressure_density_derivative > 0.0 && liquid.pressure_density_derivative > 0.0);
            }
            ++scan_index;
            previous_liquid = liquid.molar_density;
            const std::string point = std::string(name) + "/" + recording_support::number(scan_pressure);
            recording_support::compare_custom("issue26/branch/" + point, "liquid_molar_density", "mol/m3",
                liquid.molar_density, vapor.molar_density, "custom", ok, "declared-branch-scan",
                recording_support::fields({recording_support::field("form", name),
                    recording_support::field("P", scan_pressure),
                    recording_support::field("stable_roots", roots),
                    recording_support::field("epsilon_r_liquid", liquid.bulk_relative_permittivity),
                    recording_support::field("epsilon_r_vapor", vapor.bulk_relative_permittivity),
                    recording_support::field("liquid_pressure_residual", liquid.pressure - scan_pressure)}));
        }
        actions_match(name, parameters, active, theta, x, composition_direction, pressure);
    }
    auto quotient = density_temperature;
    quotient.permittivity_form = epcsaft::PermittivityForm::DensityTemperatureIonSuppression;
    quotient.ion_suppression_coefficient = {0.0, 3.62, 6.80};  // Zuber 2014 Table 2
    for (bool susceptibility : {false, true}) {
        if (susceptibility)
            quotient.permittivity_form = epcsaft::PermittivityForm::DensityTemperatureSusceptibilitySuppression;
        const char* name = susceptibility ? "density-temperature-susceptibility-suppression" : "density-temperature-ion-suppression";
        const epcsaft::HelmholtzModel model(quotient);
        const auto root = epcsaft::solve_density(model, temperature, pressure, x, epcsaft::DensityBranch::Liquid, {});
        CHECK(root.density_loop.negative_slope_density && root.molar_density > *root.density_loop.negative_slope_density);
        const auto epsilon = actions_match(name, quotient, active, theta, x, composition_direction, pressure);
        const double solvent = 1.0 + root.molar_density * x[0] * 3.777e-4 * (1403.0 / temperature - 1.0);
        p3_compare(std::string(name) + "/aqueous", "epsilon_r", "1", epsilon, susceptibility ? 1 + (solvent - 1)/1.2084 : solvent/1.2084,
            recording_support::fields({recording_support::field("T_K", temperature), recording_support::field("P_Pa", pressure),
                recording_support::field("rho_mol_m3", root.molar_density),
                recording_support::field("negative_slope_density_mol_m3", *root.density_loop.negative_slope_density),
                recording_support::field("pressure_residual_Pa", root.pressure_residual)}),
            16.0 * std::numeric_limits<double>::epsilon());
    }
    // Issue 409: Bulow 2021 Fig. 9 [C4mim][TfO] + NaCl, every species charged; 1 bar liquid.
    auto il = properties_support::parameters(4);
    il.segment_count = {2.4805, 3.7432, 1.0, 1.0};
    il.sigma_constant = {3.6371, 3.8771, 2.8232, 2.756};
    il.dispersion_energy_over_k = {218.1441, 509.3113, 230.0, 170.0};
    il.molar_mass_kg_per_mol = {0.13922, 0.14907, 0.02298977, 0.035453};
    il.charge_number = {1, -1, 1, -1};
    il.packing_diameter_angstrom = {3.588496, 3.874333, 2.8232, 2.756};  // IL ions: PC-SAFT d(298.15 K)
    il.debye_huckel_diameter_angstrom = il.born_diameter_angstrom = il.sigma_constant;
    il.relative_permittivity = {13.2, 13.2, 8.0, 8.0};  // Bulow 2021 Table 5
    il.k_ij[11] = il.k_ij[14] = 0.317;  // Na+-Cl-, Bulow 2021 Table 4
    il.electrolyte_form = epcsaft::ElectrolyteForm::DebyeHuckelBorn;
    il.ionic_dispersion = epcsaft::IonicDispersion::AllIonPairs;
    il.permittivity_form = epcsaft::PermittivityForm::ComponentMixing;
    il.ionic_region_relative_permittivity = 1.0;
    const double salt = 0.001509;  // n_salt / (n_salt + n_IL)
    const epcsaft::HelmholtzModel ionic_liquid(il);
    const std::vector<double> ionic_composition{(1 - salt) / 2, (1 - salt) / 2, salt / 2, salt / 2};
    for (double pressure : {1e-6, 1e-3, 1.0, 10.0})
        check_low_pressure_branch("ionic-liquid", ionic_liquid, 298.15, ionic_composition, 8814.62, pressure, false);
    const auto kij = [](double value) {  // Na+-TfO-
        return std::vector<epcsaft::ParameterActionDirection>{{epcsaft::ParameterFamily::Kij, {6, 9}, value}};
    };
    // Normalized, electroneutral, and every salt fraction stays positive over the reference steps.
    const double epsilon = actions_match("all-ion-component-mixing", il, {{epcsaft::ParameterFamily::Kij, {6, 9}}},
        {kij(0.01), kij(-0.005), kij(0.002)}, {(1 - salt) / 2, (1 - salt) / 2, salt / 2, salt / 2},
        {{{-1e-3, -1e-3, 1e-3, 1e-3}, {5e-4, 5e-4, -5e-4, -5e-4}, {-2e-4, -2e-4, 2e-4, 2e-4}}}, 1.0e5);
    const double expected = 13.2 * (1 - salt) + 8.0 * salt;
    recording_support::compare_custom("issue409/epsilon", "bulk_relative_permittivity", "1", epsilon, expected,
        "relative", std::abs(epsilon - expected) <= 1e-12 * expected, "source-equation",
        recording_support::fields({recording_support::field("x_salt", salt)}));
    // The forms that average over neutral solvents, or whose ion records are aqueous, still refuse.
    il.ion_suppression_coefficient = {7.01, 7.01, 7.01, 7.01};
    for (const auto form : {epcsaft::PermittivityForm::IonSuppression, epcsaft::PermittivityForm::DensityTemperature,
                            epcsaft::PermittivityForm::DipolarPerturbation}) {
        il.permittivity_form = form;
        CHECK(recording_support::refusal([&] { const epcsaft::HelmholtzModel model(il); }) == "invalid dielectric solvent");
    }
}

// Issue 26: implicit-association E3/E4 energy actions against a centered difference of the
// next-lower exact order (u^T H v for E3, E3 for E4) along the last direction, Richardson h, h/2, h/4.
struct EnergyCase final {
    const char* name;
    epcsaft::Parameters parameters;
    std::vector<epcsaft::ActiveParameter> active;
    double temperature, molar_density;
    std::vector<double> composition;
    std::vector<std::vector<double>> directions;  // width 2 + C + A: T, V, n, theta
};

double shifted_energy(const EnergyCase& item, const std::vector<std::vector<double>>& lower,
                      const std::vector<double>& along, double t) {
    const std::size_t components = item.composition.size();
    std::vector<double> shift(item.active.size()), amounts(components);
    for (std::size_t a = 0; a < shift.size(); ++a) shift[a] = t * along[2 + components + a];
    for (std::size_t i = 0; i < components; ++i) amounts[i] = item.composition[i] + t * along[2 + i];
    const epcsaft::HelmholtzModel model(
        p4_shifted_parameters(item.parameters, item.active, shift), item.active);
    const double temperature = item.temperature + t * along[0];
    const double volume = 1.0 / item.molar_density + t * along[1];
    if (lower.size() == 3) return model.residual_energy_action(temperature, volume, amounts, lower).action.value();
    const auto derivatives = model.evaluate(temperature, volume, amounts, epcsaft::DerivativeOrder::Hessian);
    const std::size_t width = along.size();
    CHECK(derivatives.gradient.size() == width);
    double sum = 0.0;
    for (std::size_t i = 0; i < width; ++i)
        for (std::size_t j = 0; j < width; ++j)
            sum += lower[0][i] * derivatives.hessian[i * width + j] * lower[1][j];
    return sum;
}

void energy_action_ladders() {
    const auto [component_mixing, density_temperature, dipolar] = permittivity_variants();
    const std::vector<epcsaft::ActiveParameter> aqueous_active = {
        {epcsaft::ParameterFamily::Kij, {1, 3}},
        {epcsaft::ParameterFamily::AssociationEnergyOverK, {1, 2}}};
    const double aqueous_volume = 1.0 / 56000.0;
    // Charge-neutral amount directions; V, T, k_ij and association-energy components nonzero.
    const std::vector<std::vector<double>> aqueous_directions = {
        {0.5, 1.0e-2 * aqueous_volume, -0.02, 0.01, 0.01, 0.01, 10.0},
        {-0.3, -0.5e-2 * aqueous_volume, 0.01, -0.005, -0.005, -0.004, -6.0},
        {0.2, 0.3e-2 * aqueous_volume, 0.004, -0.002, -0.002, 0.002, 4.0},
        {-0.1, 0.2e-2 * aqueous_volume, -0.006, 0.003, 0.003, -0.003, -3.0}};
    const std::vector<double> aqueous_x = {0.96, 0.02, 0.02};
    const double binary_volume = 1.0 / properties_support::associating_binary_density;
    const std::vector<EnergyCase> cases = {
        {"ion-suppression", properties_support::aqueous_electrolyte(), aqueous_active, 298.15, 56000.0, aqueous_x, aqueous_directions},
        {"component-mixing", component_mixing, aqueous_active, 298.15, 56000.0, aqueous_x, aqueous_directions},
        {"density-temperature", density_temperature, aqueous_active, 298.15, 56000.0, aqueous_x, aqueous_directions},
        {"dipolar", dipolar, aqueous_active, 298.15, 56000.0, aqueous_x, aqueous_directions},
        {"cross-associating-binary", properties_support::associating_binary(),
         {{epcsaft::ParameterFamily::AssociationEnergyOverK, {1, 4}},
          {epcsaft::ParameterFamily::AssociationVolume, {1, 4}}},
         313.15, properties_support::associating_binary_density, {0.25, 0.75}, {
            {0.5, 1.0e-2 * binary_volume, -0.01, 0.01, 10.0, 1.0e-3},
            {-0.3, -0.5e-2 * binary_volume, 0.005, -0.004, -6.0, -5.0e-4},
            {0.2, 0.3e-2 * binary_volume, 0.003, -0.002, 4.0, 3.0e-4},
            {-0.1, 0.2e-2 * binary_volume, -0.004, 0.003, -3.0, 2.0e-4}}},
    };
    for (const auto& item : cases) {
        const auto& d = item.directions;
        const std::array<std::pair<const char*, std::vector<std::vector<double>>>, 3> requests = {{
            {"E3", {d[0], d[1], d[2]}}, {"E3-repeated", {d[0], d[0], d[2]}}, {"E4", {d[0], d[1], d[2], d[3]}}}};
        const epcsaft::HelmholtzModel model(item.parameters, item.active);
        for (const auto& [label, request] : requests) {
            const auto action = model.residual_energy_action(
                item.temperature, 1.0 / item.molar_density, item.composition, request);
            const std::vector<std::vector<double>> lower(request.begin(), request.end() - 1);
            const auto difference = [&](double h) {
                // NOLINTNEXTLINE(clang-analyzer-core.CallAndMessage): clang-tidy 18 misreads a lambda's reference capture of a structured binding as uninitialized.
                return (shifted_energy(item, lower, request.back(), h)
                    - shifted_energy(item, lower, request.back(), -h)) / (2.0 * h);
            };
            // Two Richardson extrapolations (h, h/2) and (h/2, h/4): their difference is an
            // asymptotic, conservative estimate of the finer one's error (about 15x it for an h^4
            // remainder), not a bound. It must resolve 1e-7 relative, a decade below the 1e-6
            // agreement criterion that this falsifier uses to expose a missing chain.
            const double d1 = difference(1.0e-2), d2 = difference(5.0e-3), d3 = difference(2.5e-3);
            const double r1 = (4.0 * d2 - d1) / 3.0, reference = (4.0 * d3 - d2) / 3.0;
            const double scale = std::abs(reference);
            const double uncertainty = std::abs(reference - r1);
            const bool resolved = uncertainty <= 1.0e-7 * scale;
            const bool ok = action.status == epcsaft::PropertyActionStatus::Available
                && action.action.has_value() && resolved
                && std::abs(*action.action - reference) <= 1.0e-6 * scale;
            const std::string point = std::string(item.name) + "/" + label;
            recording_support::compare_custom("issue26/energy/" + point, "energy_action", "extensive residual scalar",
                action.action.value_or(std::numeric_limits<double>::quiet_NaN()), reference, "relative", ok,
                "centered-difference-richardson",
                recording_support::fields({recording_support::field("case", item.name),
                    recording_support::field("action", label),
                    recording_support::field("status", static_cast<int>(action.status)),
                    recording_support::field("difference_h", d1),
                    recording_support::field("difference_h_over_2", d2),
                    recording_support::field("difference_h_over_4", d3),
                    recording_support::field("reference_uncertainty", uncertainty),
                    recording_support::field("association_residual", action.diagnostics.association_residual)}));
        }
    }
}

// C4 (issue #224 B): exact E5 F5[w,w,w,a,b] against the centered difference of exact E4 F4[w,w,w,a] along b,
// w = (0, 0, sqrt(n0), -sqrt(n1)); directions scaled by T, V and each amount, plus one mixed pair.
void energy_e5_ladder() {
    struct Case { const char* name; epcsaft::Parameters parameters; double temperature; std::vector<double> n; };
    for (const auto& item : std::vector<Case>{{"nonassociating", properties_support::neutral_binary(), 260.0, {0.27, 0.73}},
                                              {"associating", properties_support::associating_binary(), 376.88, {0.1385, 0.8615}}}) {
        const epcsaft::HelmholtzModel model(item.parameters);
        const double T = item.temperature, V = 1.0e-4;
        const std::vector<double> w = {0, 0, std::sqrt(item.n[0]), -std::sqrt(item.n[1])};
        std::vector<std::vector<double>> axes = {{T, 0, 0, 0}, {0, V, 0, 0}, {0, 0, item.n[0], 0}, {0, 0, 0, item.n[1]}};
        std::vector<std::pair<std::vector<double>, std::vector<double>>> pairs;
        for (std::size_t a = 0; a < 4; ++a) for (std::size_t b = a; b < 4; ++b) pairs.push_back({axes[a], axes[b]});
        pairs.push_back({{0.3 * T, 0.2 * V, 0.5 * item.n[0], -0.4 * item.n[1]}, {-0.2 * T, 0.4 * V, -0.3 * item.n[0], 0.6 * item.n[1]}});
        const auto E = [&](const std::vector<std::vector<double>>& d, double t, const std::vector<double>& b) {
            std::vector<double> n = {item.n[0] + t * b[2], item.n[1] + t * b[3]};
            return model.residual_energy_action(T + t * b[0], V + t * b[1], n, d);
        };
        for (std::size_t k = 0; k < pairs.size(); ++k) {
            const auto& [a, b] = pairs[k];
            const auto exact = E({w, w, w, a, b}, 0.0, b);
            CHECK(exact.action.has_value());
            double magnitude = 0.0;  // fixed chart sub-direction contractions, the scale near a zero action
            for (std::size_t i = 0; i < 4; ++i) {
                auto unit = std::vector<double>(4, 0.0);
                unit[i] = b[i];
                if (b[i] != 0.0) magnitude += std::abs(E({w, w, w, a, unit}, 0.0, b).action.value());
            }
            const double scale = std::max(std::abs(*exact.action), magnitude);
            std::vector<double> errors;
            for (const double h : {1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5})
                errors.push_back(std::abs(*exact.action - (E({w, w, w, a}, h, b).action.value() - E({w, w, w, a}, -h, b).action.value()) / (2 * h)) / scale);
            const double best = *std::min_element(errors.begin(), errors.end());
            const std::string id = std::string("C4/") + item.name + "/" + std::to_string(k);
            recording_support::compare_custom(id, "e5_energy_action", "extensive residual scalar", *exact.action,
                scale, "action or sub-direction magnitude", best <= 1e-5, "issue-224",
                recording_support::fields({recording_support::field("errors_over_scale", errors), recording_support::field("error", best),
                    recording_support::field("criterion", 1e-5), recording_support::field("site_residual", exact.diagnostics.association_residual)}));
        }
    }
}

// Copied anchor compositions from 2026-born-unavailable-states/inputs, reordered
// CO2/MEA/water -> properties_support's water/MEA/CO2. EqIDs own the radial work.
void born_parameter_columns() {
    const std::array<std::vector<double>, 2> anchors = {{{0.8863734508600574, 0.07827110880066358, 3.8480681348098447e-08, 0.01818111244399814, 0.015766643324345936, 0.0003959814177106597, 0.0010068230563202352, 1.3460805650294977e-11, 4.841602761876763e-06},
        {0.8448866085505489, 0.004900981383765356, 0.0002933071241251476, 0.07818889597821514, 0.029096076931579815, 0.03617530531138919, 0.006458693289371563, 2.1372510655078036e-09, 1.2929375400277957e-07}}};
    for (std::size_t case_index = 0; case_index < anchors.size(); ++case_index)
    for (const double c : {0.0, 1.0}) for (const double epsilon : {2.0, 8.0}) {
        auto p = properties_support::nine_species();
        p.born_c_shell = 1.0; p.born_c_dielectric = c;
        p.ionic_region_relative_permittivity = epsilon;
        const auto& x = anchors[case_index];
        const epcsaft::HelmholtzModel model(p, {{epcsaft::ParameterFamily::BornCDielectric, {0}},
            {epcsaft::ParameterFamily::IonicRegionRelativePermittivity, {0}}});
        const double t = 313.15, rho = 45000.0;
        const auto state = model.state(t, rho, x);
        const auto derivatives = model.evaluate(t, 1.0 / rho, x, epcsaft::DerivativeOrder::Gradient);
        double solvation = 0.0, total = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) { solvation += x[i] * p.solvation_factor[i]; total += x[i]; }
        solvation /= total;
        double shell_sum = 0.0, correction = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) if (p.charge_number[i]) {
            const double z = p.charge_number[i], d = p.born_diameter_angstrom[i] * epcsaft::ANGSTROM_M;
            const double outer = d * (1.0 + (solvation - 1.0) / std::abs(z));
            shell_sum += x[i] * z * z / outer;
            correction += x[i] * z * z * (1.0 / d - 1.0 / outer);
        }
        const double prefactor = -epcsaft::ELEMENTARY_CHARGE_C * epcsaft::ELEMENTARY_CHARGE_C
            / (4.0 * epcsaft::PI * epcsaft::VACUUM_PERMITTIVITY_F_PER_M * epcsaft::BOLTZMANN_J_PER_K * t);
        const std::array<double, 3> reference = {
            prefactor * ((1.0 - 1.0 / state.bulk_relative_permittivity) * shell_sum + c * (1.0 - 1.0 / epsilon) * correction),
            prefactor * (1.0 - 1.0 / epsilon) * correction,
            prefactor * c * correction / (epsilon * epsilon)};
        const std::array<double, 3> actual = {state.born, derivatives.gradient[2 + x.size()], derivatives.gradient[3 + x.size()]};
        for (std::size_t column = 0; column < actual.size(); ++column) {
            const auto id = std::to_string(case_index + 1) + "/" + std::to_string(c) + "/" + std::to_string(epsilon) + "/" + std::to_string(column);
            const double atol = reference[column] == 0.0 ? 1e-12 : 0.0;
            recording_support::compare("born-parameter/" + id, "Born radial work and first columns", "dimensionless",
                actual[column], reference[column], recording_support::Rule::ReferenceScale, atol, 1e-12,
                "born_radial_charging_work",
                recording_support::fields({recording_support::field("epsilon", epsilon), recording_support::field("c", c)}));
        }
    }
}

void born_solvation_subset() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-nominally-unloaded.inc"
    constexpr double temperature = 318.15, volume = 1.0 / 40000.0;
    // CO2, MEA, water, MEAH+, MEACOO-, HCO3-, then the three absent ions.
    const std::vector<double> n{0.025, 0.080, 0.815, 0.040, 0.030, 0.010, 0., 0., 0.};
    const std::size_t width = n.size() + 2;
    auto inputs = recording_support::fields({recording_support::field("T_K", temperature),
        recording_support::field("V_m3", volume), recording_support::field("n_mol", n)});
    const auto compare = [&](const std::string& id, double actual, double expected, double tolerance, const char* source) {
        recording_support::compare("born-solvation/" + id, "reduced Born energy or derivative", "coordinate basis",
            actual, expected, recording_support::Rule::ReferenceOrOne, 0.0, tolerance, source, inputs);
    };
    const auto evaluate = [&](const HelmholtzModel& eos) {
        return eos.evaluate(temperature, volume, n, DerivativeOrder::Hessian);
    };
    const auto check_identical = [&](const std::string& id, const HelmholtzDerivatives& a, const HelmholtzDerivatives& b) {
        double gradient_error = 0.0, hessian_error = 0.0;
        for (std::size_t i = 0; i < width; ++i)
            gradient_error = std::max(gradient_error, std::abs(a.gradient.at(i) - b.gradient.at(i)));
        for (std::size_t i = 0; i < width * width; ++i)
            hessian_error = std::max(hessian_error, std::abs(a.hessian.at(i) - b.hessian.at(i)));
        compare(id + "/energy", a.value, b.value, 0.0, "same state");
        compare(id + "/gradient-error", gradient_error, 0.0, 0.0, "same state");
        compare(id + "/hessian-error", hessian_error, 0.0, 0.0, "same state");
        CHECK(a.gradient == b.gradient && a.hessian == b.hessian);
    };
    // Declare all neutrals as solvents; the ions need no entries.
    for (std::size_t i : {1, 2, 0})
        parameters.entries.push_back({{}, "born_solvent", {i}, 1.0, "dimensionless"});
    const HelmholtzModel all_solvents(build_parameters(parameters));
    check_identical("all-components", evaluate(all_solvents), evaluate(model));

    auto nonunit_ion = parameters;
    for (auto& entry : nonunit_ion.entries)
        if (entry.identity == "component/protonated-monoethanolamine/solvation_factor") entry.magnitude = 1.5;
    std::string refusal;
    try {
        (void)build_parameters(nonunit_ion);
    } catch (const std::invalid_argument& error) {
        refusal = error.what();
    }
    CHECK(refusal == "component/protonated-monoethanolamine/solvation_factor must equal 1 when born_solvent is declared");
    nonunit_ion.entries.erase(std::remove_if(nonunit_ion.entries.begin(), nonunit_ion.entries.end(),
        [](const auto& entry) { return entry.field == "born_solvent"; }), nonunit_ion.entries.end());
    CHECK(build_parameters(nonunit_ion).solvation_factor[3] == 1.5);

    parameters.entries.pop_back();
    const auto p = build_parameters(parameters);
    const HelmholtzModel subset(p);
    auto changed = parameters;
    for (auto& entry : changed.entries)
        if (entry.field == "solvation_factor" && entry.index == std::vector<std::size_t>{0}) entry.magnitude = 1.5;
    const HelmholtzModel changed_co2(build_parameters(changed));
    const auto exact = evaluate(subset);
    check_identical("excluded-co2-1-to-1.5", evaluate(changed_co2), exact);
    std::vector<double> direction(width, 0.0);
    direction[0] = 1.0;
    direction[2] = 0.01;
    direction[4] = -0.01;
    for (std::size_t order : {3, 4, 5}) {
        const std::vector<std::vector<double>> directions(order, direction);
        const auto original = subset.residual_energy_action(temperature, volume, n, directions);
        const auto altered = changed_co2.residual_energy_action(temperature, volume, n, directions);
        CHECK(original.action && altered.action);
        compare("excluded-co2-1-to-1.5/order-" + std::to_string(order), *altered.action, *original.action,
            0.0, "same state and direction");
    }

    auto no_born = p;
    no_born.electrolyte_form = ElectrolyteForm::DebyeHuckel;
    const HelmholtzModel screening_only(no_born);
    const auto other = evaluate(screening_only);
    const auto born = [&](double t, double v, const std::vector<double>& amounts) {
        const double total = std::accumulate(amounts.begin(), amounts.end(), 0.0);
        auto x = amounts;
        for (auto& fraction : x) fraction /= total;
        const double bulk = bulk_relative_permittivity(t, total / v, x, p);
        // The Eq. (9) oracle excludes CO2 explicitly, independent of the compiled membership.
        double weighted = 0.0, included = 0.0;
        for (std::size_t i = 1; i < n.size(); ++i) {
            weighted += x[i] * p.solvation_factor[i];
            included += x[i];
        }
        double work = 0.0;
        for (std::size_t i = 3; i < n.size(); ++i)
            work += x[i] * born_radial_charging_work(i, p, weighted / included, bulk);
        return -work * ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C
            / (4.0 * PI * VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K * t);
    };
    const auto state = subset.state(temperature, 1.0 / volume, n);
    compare("a", state.born, born(temperature, volume, n), 1e-12, "Figiel Eq. 9 and Born radial work");
    const auto changed_state = changed_co2.state(temperature, 1.0 / volume, n);
    compare("excluded-co2-1-to-1.5/a", changed_state.born, state.born, 0.0, "same state");
    compare("dA/dV", exact.gradient[1] - other.gradient[1], 0.0, 0.0, "density-independent permittivity");

    // M4 uses central differences and a 1e-6 relative tolerance with a unit floor.
    constexpr double tolerance = 1e-6;
    for (std::size_t j : {0, 2, 3, 4, 5, 6, 7}) {
        const double step = j == 0 ? temperature * 1e-5 : 1e-5;
        auto plus = n, minus = n;
        if (j >= 2) {
            plus[j - 2] += step;
            minus[j - 2] -= step;
        }
        const double tp = temperature + (j == 0 ? step : 0.0), tm = temperature - (j == 0 ? step : 0.0);
        // Differentiate a = A/n_total at n_total = 1 mol, then check the extensive derivative separately.
        const double ap = born(tp, volume, plus), am = born(tm, volume, minus);
        const double dA = exact.gradient[j] - other.gradient[j];
        const std::string column = std::to_string(j);
        compare("da/" + column, dA - (j >= 2 ? state.born : 0.0), (ap - am) / (2 * step),
            tolerance, "central difference of molar Born energy");
        if (j >= 2)
            compare("mu/" + column, dA, ((1 + step) * ap - (1 - step) * am) / (2 * step),
                tolerance, "central difference of extensive Born energy");
        const auto gp = subset.evaluate(tp, volume, plus, DerivativeOrder::Gradient).gradient;
        const auto gm = subset.evaluate(tm, volume, minus, DerivativeOrder::Gradient).gradient;
        const auto op = screening_only.evaluate(tp, volume, plus, DerivativeOrder::Gradient).gradient;
        const auto om = screening_only.evaluate(tm, volume, minus, DerivativeOrder::Gradient).gradient;
        for (std::size_t i : {0, 2, 3, 4, 5, 6, 7}) {
            const auto k = i * width + j;
            compare("d2A/" + std::to_string(i) + "/" + column, exact.hessian[k] - other.hessian[k],
                ((gp[i] - op[i]) - (gm[i] - om[i])) / (2 * step), tolerance, "central difference of Born gradient");
        }
    }

    // Evaluate an already recorded tape at a pure CO2 phase, including the MEAH+ insertion direction.
    using AD = CppAD::AD<double>;
    std::vector<AD> ax(n.begin(), n.end());
    CppAD::Independent(ax);
    constexpr double bulk = 2.0;
    const auto& changed_p = changed_co2.parameters();
    const std::vector<AD> outputs{born_contribution(AD(temperature), ax, changed_p, AD(bulk))};
    CppAD::ADFun<double> tape(ax, outputs);
    std::vector<double> vapor(n.size(), 0.0);
    vapor[0] = 1.0;
    inputs = recording_support::fields({recording_support::field("T_K", temperature),
        recording_support::field("mole_fractions", vapor), recording_support::field("bulk_relative_permittivity", bulk)});
    compare("pure-co2/direct", born_contribution(temperature, vapor, changed_p, bulk), 0.0, 0.0, "empty subset");
    compare("pure-co2/tape", tape.Forward(0, vapor)[0], 0.0, 0.0, "empty subset");
    const double insertion = -ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C
        * born_radial_charging_work(3, changed_p, 1.0, bulk)
        / (4.0 * PI * VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K * temperature);
    compare("pure-co2/ion-insertion", tape.Jacobian(vapor)[3], insertion, 1e-12, "unexpanded Born shell");
}

void density_correlated_ion_suppression() {
    using namespace epcsaft;
    using detail::AD;
    constexpr double T = 353.0;
    const std::vector<double> x{0.80, 0.18, 0.01, 0.01}, u{-3.0/64, 1.0/64, 1.0/64, 1.0/64};
    auto solvent = properties_support::parameters(4);
    solvent.segment_count = {1.2, 1.8, 1, 1};
    solvent.sigma_constant = {2.8, 3.2, 2.6, 3.4};
    solvent.dispersion_energy_over_k = {354, 240, 180, 220};
    solvent.molar_mass_kg_per_mol = {0.018, 0.061, 0.062, 0.104};
    solvent.charge_number = {0, 0, 1, -1};
    solvent.packing_diameter_angstrom = {0, 0, 2.1, 3.2};
    solvent.debye_huckel_diameter_angstrom = solvent.packing_diameter_angstrom;
    solvent.born_diameter_angstrom = solvent.packing_diameter_angstrom;
    solvent.ionic_dispersion = IonicDispersion::ExcludeSameSign;
    solvent.electrolyte_form = ElectrolyteForm::DebyeHuckel;
    solvent.permittivity_form = PermittivityForm::DensityTemperature;
    // Historical #390 fixed-state probe, endpoint.json, SHA-256 ae17803e…defed.
    constexpr double vw = 0.3777e-3, vm = 0.7309865858310542e-3, tw = 1403.0, tm = 1019.0802597119892;
    solvent.dielectric_volume_m3_per_mol = {vw, vm, 0, 0};
    solvent.dielectric_temperature_k = {tw, tm, 0, 0};
    auto quotient = solvent;
    quotient.permittivity_form = PermittivityForm::DensityTemperatureIonSuppression;
    const std::vector<ActiveParameter> active{
        {ParameterFamily::DielectricVolume, {0}}, {ParameterFamily::DielectricVolume, {1}},
        {ParameterFamily::DielectricTemperature, {0}}, {ParameterFamily::DielectricTemperature, {1}},
        {ParameterFamily::IonSuppressionCoefficient, {2}}, {ParameterFamily::IonSuppressionCoefficient, {3}}};
    const HelmholtzModel original(solvent, active);
    for (bool susceptibility : {false, true}) {
        auto parameters = quotient;
        if (susceptibility) parameters.permittivity_form = PermittivityForm::DensityTemperatureSusceptibilitySuppression;
        const char* form = susceptibility ? "susceptibility" : "quotient";
        const HelmholtzModel zero(parameters, active);
        const auto same_bits = [](double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; };
        constexpr double rounding = 32.0 * std::numeric_limits<double>::epsilon();
        for (double rho : {45000.0, 40000.0}) {
            const auto inputs = recording_support::fields({recording_support::field("T_K", T), recording_support::field("rho_mol_m3", rho),
                recording_support::field("x", x), recording_support::field("u", u)});
            const auto check = [&](const char* quantity, double value, double reference, double scale) {
                recording_support::compare("density-correlated-ion-suppression/" + std::to_string(static_cast<int>(rho)) + "/" + form + "/" + quantity,
                    quantity, "native", value, reference, recording_support::Rule::Absolute, rounding * scale, 0.0,
                    "quotient/product rule and floating-point roundoff", inputs);
            };
            const auto a = original.state(T, rho, x), b = zero.state(T, rho, x);
            CHECK(same_bits(a.bulk_relative_permittivity, b.bulk_relative_permittivity));
            check("historical-epsilon", b.bulk_relative_permittivity, rho == 45000 ? 55.15795653250771 : 49.14040580667352,
                b.bulk_relative_permittivity);
            const auto left = original.evaluate(T, 1 / rho, x, DerivativeOrder::Hessian);
            const auto right = zero.evaluate(T, 1 / rho, x, DerivativeOrder::Hessian);
            CHECK(same_bits(left.value, right.value));
            constexpr std::size_t shared = 10, width = 12;
            for (std::size_t j = 0; j < shared; ++j) {
                CHECK(same_bits(left.gradient[j], right.gradient[j]));
                for (std::size_t k = 0; k < shared; ++k)
                    CHECK(same_bits(left.hessian[j * width + k], right.hessian[j * width + k]));
            }
            const std::vector<std::vector<double>> directions{
                {1, 0, 0, 0, 0, 0, vw, vm, 0, 0, 0, 0},
                {0, 1 / rho, 0, 0, 0, 0, 0, 0, tw, tm, 0, 0},
                {0, 0, u[0], u[1], u[2], u[3], 0, 0, 0, 0, 0, 0}};
            const auto la = original.residual_energy_action(T, 1/rho, x, directions),
                       ra = zero.residual_energy_action(T, 1/rho, x, directions);
            CHECK(la.action && ra.action && same_bits(*la.action, *ra.action));
            check("zero-mixed-residual-action", *ra.action, *la.action, 0.0);

            const double S = x[0] + x[1], A = x[0]*vw + x[1]*vm, B = x[0]*tw + x[1]*tm, C = B / (S*T) - 1;
            const double Au = u[0]*vw + u[1]*vm, Bu = u[0]*tw + u[1]*tm, Su = u[0] + u[1];
            const double F = 1 + rho*A*C, Fu = rho*(Au*C + A*(Bu*S - B*Su)/(S*S*T)), Fr = A*C;
            for (double alpha : {0.0, 2.0}) {
                std::vector<AD> q{0.0, 0.0, 0.0, 0.0};
                CppAD::Independent(q);
                detail::RecordingOwner owner;
                auto mapped = detail::make_tape_parameters<AD>(parameters, {active[4], active[5]}, {alpha + q[1], 2*alpha + q[2]});
                // q[0] moves normalized composition. q[3] uses n_u = x + u at V = 1/rho.
                std::vector<AD> composition;
                const AD total = 1.0 + q[3];
                for (std::size_t j = 0; j < x.size(); ++j) composition.push_back((x[j] + q[0]*u[j] + q[3]*(x[j]+u[j])) / total);
                const auto eps = bulk_relative_permittivity(AD(T), total * rho, composition, mapped);
                CppAD::ADFun<double> tape(q, std::vector<AD>{eps});
                owner.active = false;
                const std::vector<double> point(4, 0.0);
                const auto value = tape.Forward(0, point).front();
                const auto grad = tape.Jacobian(point);
                const double D = 1 + alpha*x[2] + 2*alpha*x[3], Du = alpha*u[2] + 2*alpha*u[3];
                const double numerator = susceptibility ? F - 1 : F;
                const double e = numerator/D, eu = (Fu - e*Du)/D, ea = -numerator*x[2]/(D*D);
                const double epsilon = susceptibility ? 1 + e : e;
                const char* coefficients = alpha == 0 ? "zero" : "nonzero";
                check((std::string(coefficients) + "-epsilon").c_str(), value, epsilon, std::abs(epsilon));
                check((std::string(coefficients) + "-cation-column").c_str(), grad[1], ea, std::abs(ea));
                check((std::string(coefficients) + "-anion-column").c_str(), grad[2], -numerator*x[3]/(D*D), std::abs(ea));
                if (alpha != 0) {
                    check("composition-action", grad[0], eu, (std::abs(Fu) + std::abs(e*Du))/D);
                    check("fixed-volume-amount-action", grad[3], eu + rho*Fr/D, (std::abs(Fu) + std::abs(e*Du) + std::abs(rho*Fr))/D);
                    const auto hessian = tape.Hessian(point, 0);
                    check("composition-coefficient-action", hessian[1], (-eu*x[2] - ea*Du - e*u[2])/D,
                        (std::abs(eu*x[2]) + std::abs(ea*Du) + std::abs(e*u[2]))/D);
                }
            }
        }
        if (susceptibility) {
            const double A = x[0]*vw + x[1]*vm, B = x[0]*tw + x[1]*tm;
            for (const auto& [cation, anion] : {std::pair{0.0, 0.0}, std::pair{2.0, 4.0}, std::pair{-20.0, -20.0}}) {
                parameters.ion_suppression_coefficient = {0, 0, cation, anion};
                const double D = 1 + cation*x[2] + anion*x[3];
                const double expected = 1 + 1e-3*A*(B/((x[0] + x[1])*T) - 1)/D;
                CHECK(bulk_relative_permittivity(T, 0.0, x, parameters) == 1.0);
                recording_support::compare("susceptibility-suppression/vacuum/" + std::to_string(D),
                    "relative permittivity", "1", bulk_relative_permittivity(T, 1e-3, x, parameters), expected,
                    recording_support::Rule::Absolute, rounding*expected, 0.0, "fixed-composition dilute-density limit");
            }
        }
        parameters.dielectric_volume_m3_per_mol = {1e-3, 1e-3, 0, 0};
        parameters.dielectric_temperature_k = {300, 300, 0, 0};
        parameters.ion_suppression_coefficient = {0, 0, -100, -100};
        const HelmholtzModel invalid(parameters, active);
        const std::vector<double> admitted{0.80, 0.196, 0.002, 0.002};
        const auto at = [&](const auto& model, double density, const std::vector<double>& w) {
            return model.evaluate(600.0, 1/density, w, DerivativeOrder::Hessian).value;
        };
        const double before = at(invalid, 1000, admitted);
        const auto count = invalid.counters().recordings;
        const std::string denominator = "invalid permittivity suppression denominator";
        CHECK(recording_support::refusal([&] { at(invalid, 4000, x); }) == denominator);
        CHECK(invalid.counters().recordings == count);
        CHECK(same_bits(before, at(invalid, 1000, admitted)));
        CHECK(recording_support::refusal([&] { (void)invalid.isothermal(WiderScalar(600), WiderScalar(1)/4000,
            std::vector<WiderScalar>(x.begin(), x.end())); }) == denominator);
        const auto state = invalid.states({600}, {4000}, {x}, false, DensityBranch::Unspecified);
        CHECK(!state.rows[0] && state.cause[0] == denominator);
        core::Capture trace(true);
        const auto pressure = invalid.pressure_actions(600, 1e5, x, DensityBranch::Liquid,
            {PropertyObservable::ResidualEnthalpy}, {{1, 0, {0, 0, 0, 0}, {}}});
        CHECK(pressure.density_status == PropertyActionStatus::DensityUnavailable && !pressure.molar_density && pressure.density_action.empty());
        CHECK(!pressure.results.front().action);
        for (const char* stage : {"structured_broken", "density_scan_failure"})
            CHECK(std::any_of(trace.trace().events.begin(), trace.trace().events.end(), [&](const auto& event) {
                return std::string_view(event.name) == stage && event.reason == denominator;
            }));
        CHECK(pressure.density_structure_refused && pressure.density_message.find(denominator) != std::string::npos);
        CHECK(pressure.diagnostics.first_numerical_failure
            && pressure.diagnostics.first_numerical_failure->cause.find(denominator) != std::string::npos);
        recording_support::observe(std::string("density-correlated-ion-suppression/density-refusal/") + form, "available", "1", 0.0,
            std::nullopt, "property-action-batch", recording_support::fields({
                recording_support::field("cause", pressure.density_message),
                recording_support::field("first_failure", pressure.diagnostics.first_numerical_failure->cause)}));

        const auto check_refusal = [&](const std::vector<double>& w, double density, double alpha, const std::string& cause) {
            parameters.ion_suppression_coefficient = {0, 0, alpha, alpha};
            const double temperature = density == std::numeric_limits<double>::max() ? 0.1 : 600.0;
            CHECK(recording_support::refusal([&] { (void)bulk_relative_permittivity(temperature, density, w, parameters); }) == cause);
        };
        check_refusal({0, 0, .5, .5}, 1000, 0, "invalid permittivity solvent fraction");
        check_refusal(x, 1000, -50, denominator);
        check_refusal(x, 4000, 0, "invalid bulk relative permittivity");
        check_refusal(x, std::numeric_limits<double>::max(), 0, "invalid bulk relative permittivity");
    }
}

void pressure_closed_ion_suppression_fit() {
    using namespace epcsaft;
    using namespace epcsaft::regression;
    const auto aqueous = properties_support::aqueous_electrolyte();
    ParameterDocument base;
    base.component_ids = {"water", "sodium", "chloride"};
    base.site_ids = {"water/a", "water/b"};
    base.site_component = {0, 0};
    base.site_multiplicity = {1, 1};
    base.base_choice = "pc-saft";
    base.association_choice = "general-site";
    base.electrolyte_choice = "fully-dissociated-debye-huckel";
    base.ionic_dispersion_choice = "exclude-same-sign-ion-pairs";
    for (bool susceptibility : {false, true}) {
        auto document = base;
        document.permittivity_choice = susceptibility ? "solvent-density-temperature-ion-specific-susceptibility-suppression"
            : "solvent-density-temperature-ion-specific-suppression";
        const auto row = [&](const char* family, std::vector<std::size_t> indices, double value, const char* unit) {
            document.entries.push_back({family, family, std::move(indices), value, unit});
        };
        const char* ion = "ion_suppression_coefficient";
        for (std::size_t i = 0; i < 3; ++i) {
            row("charge_number", {i}, aqueous.charge_number[i], "elementary-charge");
            row("molar_mass", {i}, aqueous.molar_mass_kg_per_mol[i], "kilogram / mole");
            row("segment_count", {i}, aqueous.segment_count[i], "dimensionless");
            row("sigma_constant", {i}, aqueous.sigma_constant[i], "angstrom");
            row("dispersion_energy_over_k", {i}, aqueous.dispersion_energy_over_k[i], "kelvin");
            if (i != 0) {
                row("packing_diameter", {i}, aqueous.packing_diameter_angstrom[i], "angstrom");
                row("debye_huckel_diameter", {i}, aqueous.debye_huckel_diameter_angstrom[i], "angstrom");
            }
            for (std::size_t j = i + 1; j < 3; ++j)
                row("k_ij", {i, j}, aqueous.k_ij[3*i+j], "dimensionless");
        }
        row("association_energy_over_k", {0, 1}, 2425.7, "kelvin");
        row("association_volume", {0, 1}, 0.04509, "dimensionless");
        row("dielectric_volume", {0}, 0.3777, "liter / mole");
        row("dielectric_temperature", {0}, 1403, "kelvin");
        row(ion, {2}, 6.80, "dimensionless");
        CHECK(recording_support::refusal([&] { build_parameters(document); }).find("missing component/sodium") != std::string::npos);
        for (const auto& slot : std::vector<std::vector<std::size_t>>{{}, {0}}) {
            row(ion, slot, 0, "dimensionless");
            CHECK(recording_support::refusal([&] { build_parameters(document); }).find("unconsumed") != std::string::npos);
            document.entries.pop_back();
        }
        row(ion, {1}, 0, "dimensionless");

        FitRequest request;
        request.parameters = build_parameters(document);
        request.controls.maximum_iterations = 100;
        request.controls.maximum_elapsed_time_seconds = 30;
        request.controls.solver_options.values[policy::function] = 1e-15;
        request.controls.solver_options.values[policy::gradient] = 1e-14;
        request.controls.solver_options.values[policy::parameter] = 1e-14;
        request.coordinates.coordinates = {{{{ParameterFamily::IonSuppressionCoefficient, {1}}}, 0, 1, -10, 10}};
        constexpr double T = 298.15, rho = 56500, alpha = 3.62, D = 1.2084;
        const std::vector<double> x{0.96, 0.02, 0.02};
        auto parameters = request.parameters;
        parameters.ion_suppression_coefficient[1] = alpha;
        const HelmholtzModel truth(parameters, request.coordinates.active_parameters());
        const auto state = truth.state(T, rho, x);
        CHECK(state.pressure > 0.0 && state.pressure_density_derivative > 0.0);
        const double slope = x[0]*3.777e-4*(1403/T - 1);
        const double F = 1 + rho*slope;
        Observation observation;
        observation.kind = ObservationKind::BulkRelativePermittivity;
        observation.temperature = T;
        observation.pressure = state.pressure;
        observation.composition = x;
        observation.ion_indices = {1, 2};
        observation.stoichiometry = {1, 1};
        observation.branch = DensityBranch::Liquid;
        observation.observed = susceptibility ? 1 + (F - 1)/D : F/D;
        observation.form = ResidualForm::Difference;
        observation.scale = 1;
        const auto exact = predict(truth, observation);
        CHECK(exact.value && exact.state);
        const double density_error = std::abs(exact.state->molar_density - rho);
        const double rounding = 32 * std::numeric_limits<double>::epsilon();
        const double observation_error = slope/D*density_error + rounding*observation.observed;
        const double jacobian = differentiate(truth, observation, exact).value.at(0);
        const double fixed = -((susceptibility ? 0 : 1) + exact.state->molar_density*slope)*x[1]/(D*D);
        const double closure = slope/D*exact.state->density_parameter_derivative.at(0).value();
        const auto inputs = recording_support::fields({recording_support::field("rho_mol_m3", rho),
            recording_support::field("P_Pa", observation.pressure), recording_support::field("fixed_column", fixed),
            recording_support::field("density_closure", closure), recording_support::field("density_error_mol_m3", density_error)});
        const auto verify = [&](const char* quantity, double actual, double reference, double limit) {
            recording_support::compare(document.permittivity_choice + "/pressure-closed-fit/" + quantity, quantity, "native",
                actual, reference, recording_support::Rule::Absolute, limit, 0, "manufactured pressure-closed observation", inputs);
        };
        verify("epsilon", *exact.value, observation.observed, observation_error);
        verify("Jacobian", jacobian, fixed + closure, rounding*(std::abs(fixed) + std::abs(closure)));
        request.observations = {observation};
        const auto fitted = fit(request);
        CHECK(fitted.usable && fitted.status == "converged");
        verify("alpha", fitted.physical.at(0), alpha, observation_error / std::abs(jacobian));
        const auto written = fitted_document(document, fitted.parameters);
        CHECK(written.entries.back().magnitude == fitted.physical[0]);
        const HelmholtzModel reloaded(build_parameters(written));
        verify("roundtrip-epsilon", predict(reloaded, observation).value.value(), observation.observed, observation_error);
        using namespace equilibrium;
        Observation phase;
        phase.kind = ObservationKind::PhaseBulkRelativePermittivity;
        phase.problem.temperature = FreeValue::fixed(T);
        phase.problem.pressure = FreeValue::fixed(observation.pressure);
        phase.problem.feed.values = x;
        phase.problem.phases = {{"L", PhaseKind::Liquid}};
        phase.observed = observation.observed;
        const auto closed = predict_validated(truth, phase);
        CHECK(closed.status == ObservationStatus::Available && closed.value && closed.solved && closed.unit == "1");
        const double solved_density_error = std::abs(closed.solved->molar_densities[0] - exact.state->molar_density);
        verify("solved-phase-epsilon", *closed.value, *exact.value,
               std::abs(slope / D) * solved_density_error + rounding * std::abs(*exact.value));

        auto refused_parameters = parameters;
        refused_parameters.ion_suppression_coefficient = {0, -30, -30};
        const HelmholtzModel refused_model(refused_parameters);
        // #79 protects the rank probe's denominator. A negative solvent susceptibility
        // still produces a raw domain refusal there, before density closure can wrap it.
        auto invalid_bulk_parameters = refused_parameters;
        invalid_bulk_parameters.dielectric_temperature_k[0] = T / 2;
        const HelmholtzModel invalid_bulk(invalid_bulk_parameters);
        phase.problem.pressure = FreeValue::fixed(101325);
        FitRequest refused_request = request;
        refused_request.parameters = refused_parameters;
        refused_request.coordinates.coordinates.front().lower = -100;
        constexpr auto cause = "invalid permittivity suppression denominator";
        bool compile_refused = false;
        try {
            (void)compile_problem(refused_model, phase.problem);
        } catch (const std::domain_error& error) {
            CHECK(std::string(error.what()) == cause);
            compile_refused = true;
        }
        for (const auto kind : {ObservationKind::PhaseDensity, ObservationKind::PhaseBulkRelativePermittivity}) {
            phase.kind = kind;
            const auto check_unavailable = [](const Prediction& result, const char* reason) {
                CHECK(result.status == ObservationStatus::CentralSolveUnavailable && !result.value &&
                      result.message.find(reason) != std::string::npos);
                CHECK(result.first_numerical_failure &&
                      result.first_numerical_failure->cause.find(reason) != std::string::npos);
            };
            check_unavailable(predict(refused_model, phase), cause);
            check_unavailable(predict(invalid_bulk, phase), "invalid bulk relative permittivity");
            const auto unavailable = predict_validated(refused_model, phase);
            check_unavailable(unavailable, cause);
            const auto gradient = differentiate(refused_model, phase, unavailable);
            CHECK(gradient.status == unavailable.status && gradient.message == unavailable.message && gradient.value.empty());
            refused_request.observations = {phase};
            const auto result = fit(refused_request);
            CHECK(!result.usable && result.predictions.empty());
            if (compile_refused) {
                bool validation_refused = false;
                try {
                    validate(phase, refused_model);
                } catch (const std::domain_error& error) {
                    CHECK(std::string(error.what()) == cause);
                    validation_refused = true;
                }
                CHECK(validation_refused && result.status == "invalid_setup");
                CHECK(result.message == std::string("observation 0: central_solve_unavailable: ") + cause);
                CHECK(result.residual_evaluations == 0);
            } else {
                // A rank probe that admits the model still leaves the fixed feed outside the law's domain.
                CHECK(result.status == "initial_evaluation_failed" && !result.failures.empty());
                CHECK(result.failures.front().observation == 0 &&
                      result.failures.front().status == ObservationStatus::CentralSolveUnavailable &&
                      result.failures.front().message.find(cause) != std::string::npos);
            }
            recording_support::observe(document.permittivity_choice + (kind == ObservationKind::PhaseDensity ? "/phase-density/refusal" : "/phase-permittivity/refusal"),
                "available", "1", 0, std::nullopt, "native-observation",
                recording_support::fields({recording_support::field("cause", result.message), recording_support::field("status", result.status)}));
        }

        phase.kind = ObservationKind::PhaseBulkRelativePermittivity;
        phase.problem.feed.values = {1};
        const HelmholtzModel no_permittivity(properties_support::ethane());
        constexpr auto no_form = "observation bulk relative permittivity requires a declared permittivity form";
        CHECK(recording_support::refusal([&] { (void)predict_validated(no_permittivity, phase); }) == no_form);
        refused_request.parameters = no_permittivity.parameters();
        refused_request.coordinates.coordinates = {{{{ParameterFamily::DispersionEnergyOverK, {0}}}}};
        refused_request.observations = {phase};
        const auto missing = fit(refused_request);
        CHECK(!missing.usable && missing.status == "invalid_setup" && missing.message == no_form && missing.residual_evaluations == 0);

        parameters.ion_suppression_coefficient = {0, -100, -100};
        const HelmholtzModel inadmissible(parameters);
        const auto refusal = predict(inadmissible, observation);
        CHECK(!refusal.value && refusal.message.find("suppression denominator") != std::string::npos);
        CHECK(refusal.first_numerical_failure && refusal.first_numerical_failure->cause.find("suppression denominator") != std::string::npos);
        recording_support::observe(document.permittivity_choice + "/pressure-closed-fit/refusal", "available", "1", 0,
            std::nullopt, "native-observation", recording_support::fields({recording_support::field("cause", refusal.message)}));
    }
}

using PO = epcsaft::PropertyObservable;
using PD = epcsaft::PressureActionDirection;
using PF = epcsaft::ParameterFamily;
constexpr double reference_nan = std::numeric_limits<double>::quiet_NaN();
// Source-pressure liquid root at a fixed terminal composition, then the runtime reference partial.
epcsaft::ResidualEnergyAction anchored_reference_partial(const epcsaft::HelmholtzModel& model, double T, double P,
    const std::vector<double>& x, const std::vector<double>& nu, std::size_t a, std::size_t b,
    std::optional<std::size_t> parameter, std::optional<double> anchor = std::nullopt) {
    return epcsaft::reference_partial_from_state(model, T, x, nu, a, b, parameter,
        model.state_at_pressure(T, P, x, epcsaft::DensityBranch::Liquid, anchor),
        [&] { for (std::size_t i=0;i<x.size();++i) if (x[i]>0 && model.parameters().charge_number[i]) return false; return true; }());
}
double factorial(unsigned n) { double v = 1; for (unsigned k=2; k<=n; ++k) v *= k; return v; }
double binomial(unsigned n, unsigned k) { return factorial(n)/(factorial(k)*factorial(n-k)); }

// Independent P4 generator: C_T=(h_res+RT)/(RT^2).
double pure_reference_thermal(const epcsaft::HelmholtzModel& model, double T, double P,
    unsigned a, unsigned b, bool theta, double rho) {
    const double ps=model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid,rho).pressure_density_derivative
        *model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid,rho).molar_density;
    const auto h = [&](unsigned thermal) {
        std::vector<PD> d;
        for (unsigned j=0; j<thermal; ++j) { PD q; q.composition={0.0}; q.temperature=T; d.push_back(q); }
        for (unsigned j=0; j<b; ++j) { PD q; q.composition={0.0}; q.pressure=ps; d.push_back(q); }
        if (theta) { PD q; q.composition={0.0}; q.parameter={{PF::DispersionEnergyOverK,{0},191.42}}; d.push_back(q); }
        if (d.empty()) return model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid,rho).caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value();
        // Heat capacity first/second actions independently supply h thermal derivatives.
        const auto observable = thermal ? PO::ResidualIsobaricHeatCapacity : PO::ResidualEnthalpy;
        if (thermal) d.erase(d.begin());
        if (d.empty()) return *model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid,rho).caloric(epcsaft::PropertyObservable::ResidualIsobaricHeatCapacity);
        return model.pressure_actions(T,P,{1},epcsaft::DensityBranch::Liquid,{observable},d,rho)
            .results.front().action.value_or(reference_nan) / (std::pow(T,int(thermal?thermal-1:0))*std::pow(ps,int(b))*(theta?191.42:1));
    };
    double value=0;
    for (unsigned j=0; j<a; ++j)
        value += binomial(a-1,j) * (j%2 ? -1:1) * factorial(j+1)
            * h(a-1-j)/std::pow(T,int(j+2))/epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    if (!b && !theta) value += ((a-1)%2 ? -1:1)*factorial(a-1)/std::pow(T,int(a));
    return value;
}

// Independent pressure-volume inverse through E4; no reference Taylor path.
double pure_reference_pressure(const epcsaft::HelmholtzModel& model, double T, double P,
    unsigned b, bool theta, double rho) {
    rho=model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid,rho).molar_density;
    const double V=1/rho, rt=epcsaft::GAS_CONSTANT_J_PER_MOL_K*T;
    const auto e=model.evaluate(T,V,{1},epcsaft::DerivativeOrder::Hessian);
    const auto w=e.gradient.size();
    std::vector<double> v(w,0), k(w,0); v[1]=1; k[w-1]=1;
    const auto energy=[&](std::vector<std::vector<double>> d) {
        return model.residual_energy_action(T,V,{1},d).action.value_or(reference_nan);
    };
    const double pv=rt*(-1/(V*V)-e.hessian[w+1]);
    const double pvv=rt*(2/(V*V*V)-energy({v,v,v}));
    const double pvvv=rt*(-6/std::pow(V,4)-energy({v,v,v,v}));
    double value=V;
    if (theta) {
        const double vk=rt*e.hessian[w+w-1]/pv;
        const double pvk=-rt*energy({v,v,k})+pvv*vk;
        const double pvvk=-rt*energy({v,v,v,k})+pvvv*vk;
        if (b==1) value=vk;
        if (b==2) value=-pvk/(pv*pv);
        if (b==3) value=-pvvk/std::pow(pv,3)+3*pvv*pvk/std::pow(pv,4);
    } else {
        if (b==2) value=1/pv;
        if (b==3) value=-pvv/std::pow(pv,3);
        if (b==4) value=3*pvv*pvv/std::pow(pv,5)-pvvv/std::pow(pv,4);
    }
    return -value/rt;
}

void reference_f8() {
    epcsaft::HelmholtzModel model(properties_support::ethane(),{{PF::DispersionEnergyOverK,{0}}});
    const double T=260, R=epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    for (double P : {3e6,5e6}) {
        const auto state=model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid);
        for (unsigned c=0; c<=1; ++c) for (unsigned degree=1; degree<=4; ++degree)
            for (unsigned b=0; b<=degree-c; ++b) {
                const unsigned a=degree-b-c;
                const double scale=R*std::pow(T,int(a))*std::pow(P,int(b))*(c?191.42:1);
                const auto exact=anchored_reference_partial(model,T,P,{1},{-1},a,b,c?std::optional<std::size_t>(0):std::nullopt,state.molar_density);
                const double oracle=(c && !a && !b) ? -model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid,state.molar_density).log_fugacity_parameter_derivative[0].value() : a ? pure_reference_thermal(model,T,P,a,b,c,state.molar_density)
                    : pure_reference_pressure(model,T,P,b,c,state.molar_density);
                const double x=scale*exact.action.value_or(reference_nan), y=scale*oracle;
                const double target=1e-7+1e-9*std::abs(y);
                const bool ok=exact.status==epcsaft::PropertyActionStatus::Available && std::abs(x-y)<=target;
                const std::string id="F8/"+std::to_string(int(P))+"/"+std::to_string(a)+std::to_string(b)+std::to_string(c);
                recording_support::compare_custom(id, "scaled reference partial", "J/mol/K", x, y, "absolute+relative",
                    ok, "pure-P4-identities",
                    recording_support::fields({recording_support::field("T",T),recording_support::field("P_source",P),
                    recording_support::field("a",double(a)),recording_support::field("b",double(b)),recording_support::field("theta",double(c)),
                    recording_support::field("target",target),recording_support::field("error",std::abs(x-y)),recording_support::field("error_over_target",std::abs(x-y)/target),
                    recording_support::field("site_residual",exact.diagnostics.association_residual),
                    recording_support::field("pressure_series_residual",exact.diagnostics.pressure_residual)}));
            }
    }
    const auto parameters=properties_support::identical_ethane_pair();
    epcsaft::HelmholtzModel pair(parameters,{{PF::DispersionEnergyOverK,{0}},{PF::DispersionEnergyOverK,{1}}});
    for (double P:{3e6,5e6}) for(double molality:{1e-10,1e-12,1e-14}) {
        const double solute=molality*0.03007;
        const std::vector<double> composition{1/(1+solute),solute/(1+solute)};
        const auto state=pair.state_at_pressure(T,P,composition,epcsaft::DensityBranch::Liquid);
        for (const auto& column:std::vector<std::array<unsigned,3>>{{1,0,0},{2,0,0},{0,0,1},{1,0,1},{1,1,0}}) {
            const auto a=column[0],b=column[1],c=column[2];
            auto exact=anchored_reference_partial(pair,T,P,composition,{-2,1},a,b,c?std::optional<std::size_t>(0):std::nullopt,state.molar_density);
            if (c) {
                const auto other=anchored_reference_partial(pair,T,P,composition,{-2,1},a,b,1,state.molar_density);
                if(exact.action && other.action) *exact.action+=*other.action;else exact.action.reset();
            }
            const auto pure=model.state_at_pressure(T,P,{1},epcsaft::DensityBranch::Liquid);
            const double oracle=a?pure_reference_thermal(model,T,P,a,b,c,pure.molar_density)
                :-pure.log_fugacity_parameter_derivative[0].value();
            const double scale=R*std::pow(T,int(a))*std::pow(P,int(b))*(c?191.42:1);
            const double value=scale*exact.action.value_or(reference_nan), expected=scale*oracle;
            const double target=1e-7+1e-9*std::abs(expected);
            const bool ok=exact.action && std::abs(value-expected)<=target;
            const std::string id="F8/lower-terminal/"+std::to_string(int(P))+"/"+std::to_string(int(-std::log10(molality)))
                +"/"+std::to_string(a)+std::to_string(b)+std::to_string(c);
            recording_support::compare_custom(id, "scaled reference partial", "J/mol/K", value, expected,
                "absolute+relative", ok, "pure-P4-identities",
                recording_support::fields({recording_support::field("T",T),recording_support::field("P_source",P),
                    recording_support::field("molality",molality),recording_support::field("a",a),recording_support::field("b",b),
                    recording_support::field("theta",c),recording_support::field("target",target),
                    recording_support::field("error_over_target",std::abs(value-expected)/target),
                    recording_support::field("density",state.molar_density),recording_support::field("pressure_root_residual",state.pressure-P),
                    recording_support::field("site_residual",exact.diagnostics.association_residual)}));
        }
    }

}

// E2/E3 Hessian-chain oracle at a literal fixed composition. No limiting selection.
double reference_lower(const epcsaft::HelmholtzModel& m, double T,
    const std::vector<double>& x, unsigned a, unsigned b,
    const epcsaft::State& s, const epcsaft::HelmholtzDerivatives& e,
    const std::vector<double>& reaction = {-1,1,1}) {
    const double V=1/s.molar_density, R=epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    const auto w=e.gradient.size();
    std::vector<double> nu(w,0), ev(w,0); ev[1]=1;
    double delta=0, value=0;
    for (std::size_t i=0; i<reaction.size(); ++i) {
        nu[2+i]=reaction[i];delta+=reaction[i];
        value+=reaction[i]*(std::log(s.molar_density)+s.residual_chemical_potential_over_rt[i].value());
    }
    if (a+b==0) return value;
    const double pv=R*T*(-1/(V*V)-e.hessian[w+1]);
    const double pt=R*(1/V-e.gradient[1])-R*T*e.hessian[w];
    double cv=-delta/V;
    for (std::size_t i=2; i<2+reaction.size(); ++i) cv+=nu[i]*e.hessian[i*w+1];
    std::vector<std::vector<double>> path;
    for (unsigned j=0; j<a+b; ++j) {
        std::vector<double> d(w,0);
        if (j<a) { d[0]=1;d[1]=-pt/pv; } else d[1]=1/pv;
        path.push_back(d);
    }
    if (a+b==1) {
        double val=cv*path[0][1];
        for (std::size_t i=2; i<2+reaction.size(); ++i) val+=nu[i]*e.hessian[i*w]*path[0][0];
        return val;
    }
    const auto& u=path[0];const auto& v=path[1];
    const auto mixed=[&](const std::vector<double>& q) {
        // Size both noncomposition motions before half-sign polarization.
        const auto norm=[&](const auto& d) { return std::max(std::abs(d[0])/T,std::abs(d[1])/V); };
        const double alpha=norm(v)/norm(u);
        auto plus=v,minus=v;
        for(std::size_t i=0;i<w;++i){plus[i]+=alpha*u[i];minus[i]-=alpha*u[i];}
        const auto p=m.residual_energy_action(T,V,x,{q,plus,plus});
        const auto n=m.residual_energy_action(T,V,x,{q,minus,minus});
        return (p.action.value_or(reference_nan)-n.action.value_or(reference_nan))/(4*alpha);
    };
    const auto hv=[&](const auto& d){double v=0;for(std::size_t i=0;i<w;++i)v+=e.hessian[w+i]*d[i];return v;};
    const double p2=R*(u[0]*(-v[1]/(V*V)-hv(v))+v[0]*(-u[1]/(V*V)-hv(u)))
        +R*T*(2*u[1]*v[1]/std::pow(V,3)-mixed(ev));
    return mixed(nu)+delta*u[1]*v[1]/(V*V)-cv*p2/pv;
}

void reference_f9() {
    const double T=298.15,R=epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    auto params=properties_support::aqueous_electrolyte();
    for (const auto family : {PF::DispersionEnergyOverK, PF::BornDiameter}) {
    const std::size_t index = family == PF::BornDiameter ? 1 : 0;
    const double theta = index ? 3.445 : 353.95;
    epcsaft::HelmholtzModel model(params,{{family,{index}}});
    // Each parameter offset owns one model; T/P shifts use the unchanged model.
    std::map<double, std::unique_ptr<epcsaft::HelmholtzModel>> shifted_models;
    const auto shifted_model = [&](double step) -> const epcsaft::HelmholtzModel& {
        auto& cached = shifted_models[step];
        if (!cached) {
            auto p = params;
            if (index) p.born_diameter_angstrom[index] += step;
            else p.dispersion_energy_over_k[index] += step;
            cached = std::make_unique<epcsaft::HelmholtzModel>(p,
                std::vector<epcsaft::ActiveParameter>{{family,{index}}});
        }
        return *cached;
    };
    for(double P:{1e5,2e5}) for(double ratio:{1.0,2.0}) {
        std::optional<double> anchor;
        for(double molality:{0.0,1e-10,1e-12,1e-14}) {
            const double salt=molality*params.molar_mass_kg_per_mol[0]*ratio;
            const std::vector<double> x{1/(1+2*salt),salt/(1+2*salt),salt/(1+2*salt)};
            const auto state=model.state_at_pressure(T,P,x,epcsaft::DensityBranch::Liquid,anchor);
            anchor=state.molar_density;
            // The lower-column oracle uses the same state and Hessian for every
            // column at a given shifted model, temperature and pressure.
            using LowerPoint = std::tuple<double, double, double>;
            std::map<LowerPoint, std::pair<epcsaft::State, epcsaft::HelmholtzDerivatives>> lower_states;
            for(unsigned c=0;c<=1;++c) for(unsigned d=1;d<=4;++d) for(unsigned b=0;b<=d-c;++b) {
                const unsigned a=d-b-c;
                if(d==1 && b)continue;
                if(d==2 && !(a==2 || (a==1 && b==1) || (a==1 && c==1) || (c && b)))continue;
                const auto exact=anchored_reference_partial(model,T,P,x,{-1,1,1},a,b,
                    c?std::optional<std::size_t>(0):std::nullopt,*anchor);
                const double scale=R*std::pow(T,int(a))*std::pow(P,int(b))*(c?theta:1);
                const double value=scale*exact.action.value_or(reference_nan);
                const auto lower=[&](double step) {
                    double t=T,pressure=P;
                    unsigned la=a,lb=b;
                    if(!c && a){t+=step;--la;}else if(!c){pressure+=step;--lb;}
                    const auto& perturbed = c ? shifted_model(step) : model;
                    if(molality != 0.0 && la+lb<=2) {
                        const LowerPoint key{c ? step : 0.0, t, pressure};
                        auto found = lower_states.find(key);
                        if (found == lower_states.end()) {
                            const auto state = perturbed.state_at_pressure(t, pressure, x,
                                epcsaft::DensityBranch::Liquid, *anchor);
                            auto energy = perturbed.evaluate(t, 1/state.molar_density, x,
                                epcsaft::DerivativeOrder::Hessian);
                            found = lower_states.emplace(key, std::make_pair(state, std::move(energy))).first;
                        }
                        return reference_lower(perturbed,t,x,la,lb,
                            found->second.first, found->second.second);
                    }
                    return anchored_reference_partial(perturbed,t,pressure,x,{-1,1,1},la,lb,std::nullopt,*anchor).action.value_or(reference_nan);
                };
                double h=c?(index?0.002:0.02):a?0.2:2e4;
                bool accepted=false;
                double coarse=scale*(lower(h)-lower(-h))/(2*h);
                for(unsigned halving=0;halving<=6;++halving) {
                    const double plus=lower(h/2),minus=lower(-h/2);
                    const double fine=scale*(plus-minus)/h;
                    const double rich=(4*fine-coarse)/3,refine=std::abs(fine-coarse)/3;
                    const double sigma=std::abs(value); // One reference-chart basis monomial.
                    const double target=1e-7+1e-6*std::max(std::abs(rich),sigma);
                    const bool resolved=refine<=target/4;
                    accepted=resolved&&std::abs(value-rich)<=target;
                    const std::string id="F9/partial/"+std::to_string(int(P))+"/"+std::to_string(int(ratio))+"/"+std::to_string(molality==0?0:int(-std::log10(molality)))+"/"+std::to_string(index)
                        +"/"+std::to_string(a)+std::to_string(b)+std::to_string(c);
                    const auto inputs=recording_support::fields({recording_support::field("T",T),recording_support::field("P_source",P),
                        recording_support::field("molality",molality),recording_support::field("ratio",ratio),
                        recording_support::field("a",double(a)),recording_support::field("b",double(b)),recording_support::field("theta",double(c)),
                        recording_support::field("h",h),recording_support::field("coarse",coarse),recording_support::field("fine",fine),
                        recording_support::field("refinement",refine),recording_support::field("target",target),recording_support::field("sigma",sigma),
                        recording_support::field("error",std::abs(value-rich)),recording_support::field("error_over_target",std::abs(value-rich)/target),recording_support::field("resolved",resolved?1:0),
                        recording_support::field("site_residual",exact.diagnostics.association_residual),
                        recording_support::field("density",state.molar_density),recording_support::field("pressure_root_residual",state.pressure-P),
                        recording_support::field("pressure_density_slope",state.pressure_density_derivative),
                        recording_support::field("site_pivot_ratio",exact.diagnostics.site_pivot_ratio),
                        recording_support::field("rounding_over_step",64*std::numeric_limits<double>::epsilon()*scale*(std::abs(plus)+std::abs(minus))/h),
                        recording_support::field("pressure_series_residual",exact.diagnostics.pressure_residual)});
                    if (!resolved && halving < 6)
                        recording_support::observe("F9/refinement/"+id.substr(11)+"/"+std::to_string(halving),
                            "scaled reference partial", "J/mol/K", value, rich, "fixed-composition-Richardson", inputs);
                    else recording_support::compare_custom(id, "scaled reference partial", "J/mol/K", value, rich,
                        "absolute+relative", accepted, "fixed-composition-Richardson", inputs);
                    if(resolved)break;
                    h/=2;coarse=fine;
                }
            }
        }
    }
}
}
static_assert(!std::is_invocable_v<decltype(&epcsaft::HelmholtzModel::evaluate),
    const epcsaft::HelmholtzModel&, double, double, const std::vector<double>&, epcsaft::DerivativeOrder,
    bool, bool, bool, const epcsaft::HelmholtzDerivatives*>);

void phase_hessian_producer() {
    using namespace epcsaft;
    const auto parameters = properties_support::ethane();
    const auto owned_gradient = [&] {
        const HelmholtzModel source(parameters);
        return source.evaluate(300., .01, {1.}, DerivativeOrder::PhaseGradient);
    }();
    const HelmholtzModel replacement(parameters);
    auto destination = owned_gradient;
    const auto refuses = [&]<class Completion>(const Completion& completion) {
        if constexpr (std::is_invocable_v<const Completion&, const HelmholtzModel&, HelmholtzDerivatives&>)
            return !recording_support::refusal([&] { completion(replacement, destination); }).empty();
        else
            return !completion;
    };
    CHECK(std::isfinite(owned_gradient.gradient.at(1)) && owned_gradient.hessian.empty());
    CHECK(refuses(owned_gradient.complete_hessian));
}

void isothermal_phase_hessian() {
    using namespace epcsaft;
    // Ten occupied species exceed the batched width; two ions and eight copies of one polarizable solvent.
    auto ten = properties_support::parameters(10);
    ten.segment_count.assign(10, 1.5);
    ten.sigma_constant.assign(10, 3.0);
    ten.dispersion_energy_over_k.assign(10, 200.0);
    ten.molar_mass_kg_per_mol.assign(10, 0.03);
    ten.relative_permittivity = {30, 30, 30, 30, 30, 30, 30, 30, 0, 0};
    ten.charge_number = {0, 0, 0, 0, 0, 0, 0, 0, 1, -1};
    ten.packing_diameter_angstrom = ten.debye_huckel_diameter_angstrom = ten.born_diameter_angstrom
        = {0, 0, 0, 0, 0, 0, 0, 0, 3.0, 3.0};
    ten.electrolyte_form = ElectrolyteForm::DebyeHuckelBorn;
    ten.ionic_dispersion = IonicDispersion::ExcludeSameSign;
    ten.permittivity_form = PermittivityForm::IonSuppression;
    ten.ionic_region_relative_permittivity = 8.0;
    const HelmholtzModel nine_model(properties_support::nine_species()), ten_model(ten);
    constexpr double temperature = 318.15;
    struct Point {
        std::size_t occupied_width;
        double volume;
        std::vector<double> amounts;
        const char* trace_ions = nullptr;
    };
    // The width-4 and width-10 points come from the #360 B MEA flash; every other ionic point is electroneutral.
    for (const auto& [occupied_width, volume, amounts, trace_ions] : std::vector<Point>{
        {4, 1.0 / 2.244181378057523, {0.9959611222423302, 0.004038877719488047, 3.818175748914909e-11, 0, 0, 0, 0, 0, 0}},
        {6, 1.0 / 40000.0, {0.850, 0.080, 0.010, 0.030, 0.030, 0, 0, 0, 0}},
        {6, 2.5e-5, {0.91, 0.08, 0.01, 1e-24, 1e-24, 0, 0, 0, 0}, "/ions-1e-24"},
        {6, 2.5e-5, {0.91, 0.08, 0.01, 1e-30, 1e-30, 0, 0, 0, 0}, "/ions-1e-30"},
        {10, 1.0 / 48155.79787930154, {0.7367007453843413, 0.06886454654154225, 1.851533967449117e-15,
            0.1219783795623116, 3.659288688189287e-06, 9.793717016700109e-08,
            0.04952280282088023, 3.7588518587111475e-07, 0.022929392579878655}},
        {3, 1.0 / 40000.0, {0.9, 0.1, 0, 0, 0, 0, 0, 0, 0}},
        {5, 1.0 / 40000.0, {0.860, 0.080, 0, 0.030, 0.030, 0, 0, 0, 0}},
        {7, 1.0 / 40000.0, {0.810, 0.080, 0.010, 0.050, 0.030, 0.020, 0, 0, 0}},
        {8, 1.0 / 40000.0, {0.790, 0.080, 0.010, 0.060, 0.030, 0.020, 0, 0, 0.010}},
        {9, 1.0 / 40000.0, {0.760, 0.080, 0.010, 0.080, 0.030, 0.020, 0.010, 0, 0.010}},
        {11, 1.0 / 10000.0, {0.20, 0.15, 0.12, 0.11, 0.10, 0.09, 0.08, 0.07, 0.04, 0.04}},
    }) {
        const auto& model = amounts.size() == 10 ? ten_model : nine_model;
        const auto incumbent = model.evaluate(temperature, volume, amounts, DerivativeOrder::IsothermalPhaseHessian);
        auto deferred = model.evaluate(temperature, volume, amounts, DerivativeOrder::IsothermalPhaseGradient, true);
        CHECK(deferred.hessian.empty() && deferred.complete_hessian);
        const auto gradient = deferred.gradient, sites = deferred.site_fractions;
        const double value = deferred.value, floor = deferred.gradient_floor;
        model.reset_counters();
        deferred.complete_hessian(model, deferred);
        const auto sweeps = model.counters();
        CHECK(sweeps.hessian_calls == 1);
        const bool batched = occupied_width >= 4 && occupied_width <= 10;
        const auto reverse = batched && !trace_ions ? 0 : occupied_width;
        CHECK(sweeps.reverse == reverse);
        CHECK(sweeps.forward == reverse + (batched ? 2 : 0));
        const auto direct = model.evaluate(temperature, volume, amounts, DerivativeOrder::IsothermalPhaseHessian, true);
        CHECK(core::bitwise_equal(value, deferred.value) && core::bitwise_equal(value, direct.value));
        CHECK(core::bitwise_equal(gradient, deferred.gradient) && core::bitwise_equal(gradient, direct.gradient));
        CHECK(core::bitwise_equal(sites, deferred.site_fractions) && core::bitwise_equal(sites, direct.site_fractions));
        CHECK(core::bitwise_equal(floor, deferred.gradient_floor) && core::bitwise_equal(floor, direct.gradient_floor));
        CHECK(core::bitwise_equal(deferred.hessian, direct.hessian));
        CHECK(core::bitwise_equal(deferred.volume_second_derivative, direct.volume_second_derivative));
        if (reverse) CHECK(core::bitwise_equal(incumbent.hessian, direct.hessian));
        const auto inputs = recording_support::fields({recording_support::field("T_K", temperature),
            recording_support::field("V_m3", volume), recording_support::field("n_mol", amounts)});
        auto id = "width-" + std::to_string(occupied_width);
        if (trace_ions) id += trace_ions;
        const auto size = direct.gradient.size();
        for (std::size_t i = 0; i < size; ++i) {
            double contraction = 0.0, scale = 0.0;
            for (std::size_t j = 0; j < size; ++j) {
                const auto index = i * size + j;
                const double entry = direct.hessian.at(index);
                recording_support::compare(id + "/hessian/" + std::to_string(index),
                    "residual Helmholtz Hessian", "coordinate basis", entry, incumbent.hessian.at(index),
                    recording_support::Rule::SymmetricClose, 1e-12, 1e-10, "reverse Hessian sweep", inputs);
                const double term = entry * (j == 0 ? 0.0 : j == 1 ? volume : amounts[j - 2]);
                contraction += term;
                scale += std::abs(term);
            }
            recording_support::compare(id + "/euler/" + std::to_string(i),
                "Euler Hessian contraction", "coordinate basis", contraction, 0.0,
                recording_support::Rule::Absolute, std::max(1e-12, 1e-10 * scale), 0.0, "degree-one homogeneity", inputs);
        }
    }
}

void pressure_state_model() {
    using namespace epcsaft;
    static_assert(!std::is_invocable_v<decltype(&HelmholtzModel::state_at_pressure),
        const HelmholtzModel&, double, double, const std::vector<double>&, DensityBranch,
        std::optional<double>, bool, bool, const State*>);
    constexpr double T = 298.15, P = 1e5;
    const std::vector<double> composition{0.98, .01, .01};
    const auto parameters = properties_support::aqueous_electrolyte();
    const std::vector<ActiveParameter> active{{ParameterFamily::Kij, {1, 3}}};
    const HelmholtzModel model(parameters, active), fresh_model(parameters, active);
    const auto fixed = model.state_at_pressure(T, P, composition, DensityBranch::Liquid, {}, false, true);
    const auto warm = model.state_at_pressure(T, P, composition, DensityBranch::Liquid);
    const auto fresh = fresh_model.state_at_pressure(T, P, composition, DensityBranch::Liquid);
    CHECK(fixed.density_parameter_derivative.empty());
    CHECK(fresh.density_parameter_derivative.size() == 1 && fresh.density_parameter_derivative[0]);
    CHECK(warm.density_parameter_derivative == fresh.density_parameter_derivative);
}

void solvent_activity_state_model() {
    using namespace epcsaft;
    constexpr double T = 298.15, P = 1e5;
    const std::vector<double> composition{0.98, .01, .01}, water{1., 0., 0.};
    auto parameters = properties_support::aqueous_electrolyte();
    HelmholtzModel first(parameters);
    parameters.k_ij[1] += 0.01;
    parameters.k_ij[3] += 0.01;
    HelmholtzModel second(parameters);
    const auto reference = solvent_reference(second, T, P, water);
    const auto cold = solvent_activity(second, T, P, composition, reference);
    const auto warm = solvent_activity(second, T, P, composition, reference,
        first.state_at_pressure(T, P, composition, DensityBranch::Liquid));
    CHECK(cold.solvent_activity && warm.solvent_activity == cold.solvent_activity);

    const HelmholtzModel active(parameters, {{ParameterFamily::Kij, {1, 3}}});
    const auto active_reference = solvent_reference(active, T, P, water);
    const auto expected = solvent_activity(active, T, P, composition, active_reference);
    const auto fixed = active.state_at_pressure(T, P, composition, DensityBranch::Liquid, {}, false, true);
    const auto actual = solvent_activity(active, T, P, composition, active_reference, fixed);
    CHECK(expected.solvent_activity && actual.solvent_activity == expected.solvent_activity);
    CHECK(expected.solvent_activity_parameter_derivative.size() == 1 && expected.solvent_activity_parameter_derivative[0]);
    CHECK(actual.solvent_activity_parameter_derivative == expected.solvent_activity_parameter_derivative);
}

void electrolyte_reference_model() {
    using namespace epcsaft;
    constexpr double T = 298.15, P = 1e5, molality = 1e-10;
    const std::vector<double> water{1.0, 0.0, 0.0};
    auto parameters = properties_support::aqueous_electrolyte();
    HelmholtzModel first(parameters);
    const auto reference = infinite_dilution_reference(first, T, P, water, {1, 2}, {1, 1});
    parameters.k_ij[1] += 0.01;
    parameters.k_ij[3] += 0.01;
    HelmholtzModel second(parameters);
    const auto fresh = infinite_dilution_reference(second, T, P, water, {1, 2}, {1, 1});
    const auto activity = [&](const auto& ref) {
        return electrolyte_activity(second, T, P, water, {1, 2}, {1, 1}, molality, ref).mean_ionic_molality_scale;
    };
    const auto expected = activity(fresh);
    const auto refusal = recording_support::refusal([&] {
        std::cout << "foreign reference / fresh activity " << activity(reference) << ' ' << expected << '\n';
    });
    CHECK(refusal == "electrolyte reference model, temperature, pressure or solvent mismatch");
}

void reference_taylor_batch_model() {
    using namespace epcsaft;
    auto parameters = properties_support::ethane();
    std::optional<HelmholtzModel> model(std::in_place, parameters);
    const auto* storage = &*model;
    ReferenceTaylorBatch batch{model->identity()};
    PressureActionDirection direction;
    direction.pressure = 1e5;
    const auto evaluate = [&](ReferenceTaylorBatch* paths) {
        return model->reference_taylor(300.0, 0.01, {1.0}, {1.0}, direction, 1, false, nullptr, paths);
    };
    const auto first = evaluate(&batch);
    parameters.dispersion_energy_over_k[0] *= 1.02;
    model.emplace(parameters);
    CHECK(&*model == storage);
    const auto refusal = recording_support::refusal([&] {
        const auto reused = evaluate(&batch);
        const HelmholtzModel cold(parameters);
        const auto fresh = cold.reference_taylor(300.0, 0.01, {1.0}, {1.0}, direction, 1);
        std::cout << "first / reused / fresh volume action " << first.volume.at(1)
                  << ' ' << reused.volume.at(1) << ' ' << fresh.volume.at(1) << '\n';
    });
    CHECK(refusal.find("reference batch model") != std::string::npos);
}

void reference_taylor_signed_zero() {
    using namespace epcsaft;
    HelmholtzModel warm(properties_support::ethane()), cold(properties_support::ethane());
    constexpr double temperature = 300.0, volume = 0.01;
    PressureActionDirection direction;
    ReferenceTaylorBatch batch{warm.identity()};
    const auto positive = warm.reference_taylor(temperature, volume, {1.0}, {1.0}, direction, 1, false, nullptr, &batch);
    direction.pressure = -0.0;
    const auto expected = cold.reference_taylor(temperature, volume, {1.0}, {1.0}, direction, 1, false);
    const auto cached = warm.reference_taylor(temperature, volume, {1.0}, {1.0}, direction, 1, false, nullptr, &batch);
    // A different insertion misses the whole-series cache but exercises the same pressure path.
    const auto batched = warm.reference_taylor(temperature, volume, {1.0}, {2.0}, direction, 1, false, nullptr, &batch);
    for (const auto* result : {&positive, &expected, &cached, &batched})
        CHECK(result->status == PropertyActionStatus::Available && result->volume.at(1) == 0.0);
    CHECK(std::signbit(positive.volume[1]) && !std::signbit(expected.volume[1]));
    std::cout << "volume coefficient sign bits, cached / batch / cold "
        << std::signbit(cached.volume[1]) << ' ' << std::signbit(batched.volume[1]) << ' ' << std::signbit(expected.volume[1]) << '\n';
    CHECK(!std::signbit(cached.volume[1]) && !std::signbit(batched.volume[1]));
}
void reference_limits() {
    {
        using namespace epcsaft;
        using namespace epcsaft::equilibrium;
        const auto p = properties_support::ethane();
        HelmholtzModel ethane(p);
        const double volume = 1 / ethane.state_at_pressure(280, 3e6, {1}, DensityBranch::Liquid).molar_density;
        PressureActionDirection direction;
        direction.temperature = 280;
        ReferenceTaylorError e;
        const auto value = ethane.reference_taylor(280, volume, {1}, {1}, direction, 1, false, &e);
        CHECK(value.status == PropertyActionStatus::Available && e.temperature_coefficient == 280);
        using Q = reference_replay::Quad;
        const auto ref = reference_replay::ethane(p, {280, 280, volume, value.volume[1]});
        const std::array<Q, 4> centers{-Q(value.contraction[0]), -Q(value.contraction[1]) / 280,
            Q(e.pressure[0]), Q(e.pressure[1])};
        const std::array<Q, 4> radii{Q(e.fixed[0]), Q(e.fixed[1]) / 280, Q(e.pressure_floor[0]), Q(e.pressure_floor[1])};
        for (std::size_t i = 0; i < ref.size(); ++i) {
            using std::abs;
            CHECK(std::isfinite(double(radii[i])) && abs(centers[i] - ref[i]) < radii[i]);
        }
        for (std::size_t k = 0; k < 2; ++k) {
            CHECK(e.fixed[k] == std::nextafter(double(e.fixed_arithmetic[k]), INFINITY));
            CHECK(e.pressure_floor[k] == std::nextafter(double(e.pressure_arithmetic[k]), INFINITY));
        }
        direction.temperature = -560;
        ReferenceTaylorError reverse;
        const auto second = ethane.reference_taylor(280, volume, {1}, {1}, direction, 2, false, &reverse);
        CHECK(second.status == PropertyActionStatus::Available && !reverse.cause.empty());
        const auto reversed = ethane.reference_taylor(280, volume, {1}, {1}, direction, 1, false, &reverse);
        CHECK(reversed.status == PropertyActionStatus::Available && reverse.cause.empty() && reverse.temperature_coefficient == -560);
        CHECK(reverse.pressure[1] == -2 * e.pressure[1] && reversed.contraction[1] == -2 * value.contraction[1]);
        CHECK(reverse.fixed[1] == 2 * e.fixed[1] && reverse.pressure_floor[1] == 2 * e.pressure_floor[1]);
        const auto overflow = ethane.reference_taylor(280, volume, {1}, {std::numeric_limits<double>::max()},
                                                      {}, 0, false, &reverse);
        CHECK(overflow.status == PropertyActionStatus::Nonfinite && !reverse.cause.empty());
        const auto methanol = pure_saturation_checks::methanol();
        HelmholtzModel model(methanol);
        const auto endpoint = solve_saturation(compile_problem(model, pure_saturation_checks::saturation(300)));
        CHECK(endpoint.success);
        CHECK(reference_replay::check_sites(methanol, 300, 1 / endpoint.molar_densities[0], std::cout, 2));
    }
    // An uncached contraction is the independent numerical path for batch reuse.
    const auto check_paths = [](const epcsaft::Parameters& parameters) {
        using namespace epcsaft;
        HelmholtzModel model(parameters, {{PF::DispersionEnergyOverK, {0}}});
        ReferenceTaylorBatch batch{model.identity()};
        auto shifted = parameters; shifted.dispersion_energy_over_k[0] *= 1.02;
        HelmholtzModel other(shifted, {{PF::DispersionEnergyOverK, {0}}});
        ReferenceTaylorBatch other_batch{other.identity()};
        for (double temperature : {318.15, 323.15}) for (double pressure : {1e5, 2e5})
            for (const auto& x : {std::vector<double>{0.9,0.1,0,0,0,0,0,0,0},
                                  std::vector<double>{1,0,0,0,0,0,0,0,0}})
                for (double sign : {1.0,-1.0}) for (std::size_t order : {0ul,1ul,2ul}) {
                    const double volume = 1.0 / model.state_at_pressure(temperature, pressure, x, DensityBranch::Liquid).molar_density;
                    const double other_volume = 1.0 / other.state_at_pressure(temperature, pressure, x, DensityBranch::Liquid).molar_density;
                    PressureActionDirection direction; direction.temperature = sign * temperature;
                    direction.pressure = sign * 1e5;
                    direction.parameter.push_back({PF::DispersionEnergyOverK, {0}, sign});
                    for (const auto& nu : {std::vector<double>{-1,0,-1,0,0,1,0,1,0},
                                           std::vector<double>{0,-1,-1,0,1,0,0,1,0}}) {
                        ReferenceTaylorError expected_error, actual_error;
                        auto* expected_pointer = order < 2 ? &expected_error : nullptr;
                        auto* actual_pointer = order < 2 ? &actual_error : nullptr;
                        const auto expected = model.reference_taylor(temperature, volume, x, nu, direction, order, true, expected_pointer);
                        const auto interleaved = other.reference_taylor(temperature, other_volume, x, nu, direction, order, true, nullptr, &other_batch);
                        CHECK(interleaved.status == PropertyActionStatus::Available);
                        const auto actual = model.reference_taylor(temperature, volume, x, nu, direction, order, true, actual_pointer, &batch);
                        CHECK(expected.status == PropertyActionStatus::Available && actual.status == expected.status);
                        for (std::size_t k = 0; k <= order; ++k) {
                            CHECK(std::abs(actual.contraction[k]-expected.contraction[k]) <= 1e-10*std::max(1.0,std::abs(expected.contraction[k])));
                            CHECK(actual.volume[k] == expected.volume[k]);
                            if (actual_pointer) {
                                CHECK(actual_error.fixed[k] == expected_error.fixed[k]);
                                CHECK(actual_error.pressure_floor[k] == expected_error.pressure_floor[k]);
                            }
                        }
                        CHECK(actual.diagnostics.site_rank == expected.diagnostics.site_rank);
                        CHECK(actual.diagnostics.site_pivot_ratio == expected.diagnostics.site_pivot_ratio);
                        CHECK(actual.diagnostics.pressure_residual == expected.diagnostics.pressure_residual);
                    }
                }
    };
    auto path_parameters = properties_support::nine_species();
    check_paths(path_parameters);
    path_parameters.dispersion_energy_over_k[0] *= 1.01;
    check_paths(path_parameters);
    const double T=298.15,P=1e5,R=epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    const auto params=properties_support::aqueous_electrolyte();
    epcsaft::HelmholtzModel model(params,{{PF::DispersionEnergyOverK,{0}}});
    for(bool fixed:{false,true}) {
        const double src=fixed?2e5:P;
        epcsaft::NeutralReferenceDeclaration declaration{0,{0,1,1},1};
        epcsaft::ReactionReference reference{fixed?std::optional<double>(src):std::nullopt,
            epcsaft::ReferenceSourceBasis::CommonMolalityInfiniteDilution};
        const auto jet=epcsaft::reaction_references(model,T,P,declaration,{{-1,1,1}},{reference},4,std::nullopt,2,{0},4)[0];
        CHECK(jet.status==epcsaft::NeutralReferenceStatus::Available);
        const std::vector<std::array<unsigned,3>> lower_columns{{1,0,0},{2,0,0},{0,0,1},{1,0,1},{1,1,0}};
        for(const auto& column:lower_columns) {
            const auto a=column[0],b=column[1],c=column[2];
            std::array<double,3> values{};
            unsigned rung=0;
            for(double molality:{1e-10,1e-12,1e-14}) {
                const double salt=molality*params.molar_mass_kg_per_mol[0];
                const std::vector<double> terminal{1/(1+2*salt),salt/(1+2*salt),salt/(1+2*salt)};
                values[rung++]=anchored_reference_partial(model,T,src,terminal,{-1,1,1},a,b,
                    c?std::optional<std::size_t>(0):std::nullopt).action.value_or(reference_nan);
            }
            const double scale=std::pow(T,int(a))*std::pow(src,int(b))*(c?353.95:1)*(a==2?R:1);
            const double tolerance=a==2?0.01:5e-5;
            const auto admitted=a==2?jet.partial(2)
                :c?jet.partial(a, 0, 0)
                :b?jet.partial(1, 1):jet.partial(1);
            CHECK(admitted);
            for(unsigned k=0;k<2;++k) {
                const double change=scale*std::abs(values[k+1]-values[k]);
                const std::string id="F9/lower-limit/"+std::to_string(fixed)+"/"+std::to_string(a)+std::to_string(b)+std::to_string(c)+"/"+std::to_string(k);
                const bool ok=change<=tolerance;
                recording_support::compare_custom(id, "scaled lower reference change", a==2?"J/mol/K":"dimensionless",
                    change, 0, "absolute", ok, "terminal-ladder",
                    recording_support::fields({recording_support::field("target",tolerance),recording_support::field("source_pressure",src),
                        recording_support::field("lower_molality",k?1e-12:1e-10),recording_support::field("upper_molality",k?1e-14:1e-12)}));
            }
            const double limit=(10*values[2]-values[1])/9;  // sqrt(m) Richardson limit of the terminal pair (#353)
            CHECK(scale*std::abs(*admitted-(fixed && b?0:limit))<=tolerance);
        }
        auto doubled=declaration;doubled.solute_molality_ratios={0,2,2};
        const auto jet2=epcsaft::reaction_references(model,T,P,doubled,{{-1,1,1}},{reference},4,std::nullopt,2,{0},4)[0];
        CHECK(jet2.status==epcsaft::NeutralReferenceStatus::Available);
        for(std::size_t i=0;i<jet.derivatives.size();++i) {
            const auto& column=jet.derivatives[i];const auto& second=jet2.derivatives[i];
            CHECK(column.value && second.value);
            const double scale=R*std::pow(T,int(column.temperature_order))*std::pow(src,int(column.pressure_order))
                *(column.parameter?353.95:1);
            const double change=scale*std::abs(*column.value-*second.value);
            const std::string id="F9/doubled/"+std::to_string(fixed)+"/"+std::to_string(i);
            recording_support::compare_custom(id, "doubled terminal concentration change", "J/mol/K", change, 0,
                "absolute", change<=0.01, "same-neutral-curve",
                recording_support::fields({recording_support::field("target",0.01)}));
            if(fixed && column.pressure_order) {
                const std::string zero="F8/system-P-zero/"+std::to_string(i);
                recording_support::compare_custom(zero, "fixed-source system-pressure derivative", "raw SI",
                    *column.value, 0, "absolute", *column.value==0, "analytic-zero", "{}");
            }
        }

        for(const auto& column:jet.derivatives) {
            CHECK(column.value);
            if(fixed && column.pressure_order) continue;
            std::array<double,3> values{};
            unsigned rung=0;
            for(double molality:{1e-10,1e-12,1e-14}) {
                const double salt=molality*params.molar_mass_kg_per_mol[0];
                const std::vector<double> x{1/(1+2*salt),salt/(1+2*salt),salt/(1+2*salt)};
                values[rung++]=anchored_reference_partial(model,T,src,x,{-1,1,1},column.temperature_order,
                    column.pressure_order,column.parameter).action.value_or(reference_nan);
            }
            const double limit=(10*values[2]-values[1])/9;
            const double scale=R*std::pow(T,int(column.temperature_order))*std::pow(src,int(column.pressure_order))
                *(column.parameter?353.95:1);
            const double gap=scale*(*column.value-limit);
            const std::string id="F9/limit/"+std::to_string(fixed)+"/"+std::to_string(column.temperature_order)
                +std::to_string(column.pressure_order)+std::to_string(column.parameter.has_value());
            recording_support::compare_custom(id, "scaled analytic-minus-ladder reference", "J/mol/K", gap, 0,
                "absolute", std::abs(gap)<=0.01, "terminal-ladder",
                recording_support::fields({recording_support::field("target",0.01)}));
        }
        // Existing equilibrium driver supplies only the case-center composition.
        // This independent verification completion never supplies runtime calorics.
        auto problem=equilibrium_support::flash(3);
        problem.temperature=epcsaft::equilibrium::FreeValue::fixed(T);
        problem.pressure=epcsaft::equilibrium::FreeValue::fixed(P);
        problem.feed.values={1,1e-6,1e-6};problem.source_reference=declaration;
        problem.reactions={{"H2O=Na++Cl-",{-1,1,1},1e-8,std::nullopt,std::nullopt,reference}};
        const auto solved=epcsaft::equilibrium::solve_equilibrium(model,problem);
        CHECK(solved.success);
        const auto& x=solved.mole_fractions;
        const auto center=model.state_at_pressure(T,P,x,epcsaft::DensityBranch::Liquid);
        PD dt,dp;dt.temperature=1;dp.pressure=1;dt.composition=dp.composition={0,0,0};
        const auto thermal=model.pressure_actions(T,P,x,epcsaft::DensityBranch::Liquid,{}, {dt},center.molar_density);
        const auto pressure=model.pressure_actions(T,P,x,epcsaft::DensityBranch::Liquid,{}, {dp},center.molar_density);
        const double v=1/center.molar_density, vt=-thermal.density_action[0]*v*v,vp=-pressure.density_action[0]*v*v;
        const double y=(x[1]+x[2])/2,anchor_weight=x[0]+y;
        std::array<double,3> cp{},cv{},u{};
        for(unsigned k=0;k<3;++k) {
            const double molality=k==0?1e-10:k==1?1e-12:1e-14;
            const double salt=molality*params.molar_mass_kg_per_mol[0];
            const std::vector<double> base{1/(1+2*salt),salt/(1+2*salt),salt/(1+2*salt)};
            const auto partial=[&](unsigned a,unsigned b) {
                return *anchored_reference_partial(model,T,src,base,{-1,1,1},a,b,std::nullopt).action;
            };
            const double ct=partial(1,0),ctt=partial(2,0);
            const double cpref=fixed?0:partial(0,1),ctpref=fixed?0:partial(1,1),cppref=fixed?0:partial(0,2);
            const double vg=v-y*R*T*cpref, vgt=vt-y*R*(cpref+T*ctpref),vgp=vp-y*R*T*cppref;
            const double h=anchor_weight*(-241826-R*T)+y*R*T*T*ct+R*T+center.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value();
            cp[k]=anchor_weight*(33.59-R)+y*R*(2*T*ct+T*T*ctt)+R+*center.caloric(epcsaft::PropertyObservable::ResidualIsobaricHeatCapacity);
            cv[k]=cp[k]+T*vgt*vgt/vgp;u[k]=h-P*vg;
            const std::string id="F9/completion/"+std::to_string(fixed)+"/"+std::to_string(k);
            recording_support::observe(id, "completed frozen cv", "J/mol/K", cv[k], std::nullopt,
                "independent-anchored-completion",
                recording_support::fields({recording_support::field("cp",cp[k]),recording_support::field("u_G",u[k]),
                recording_support::field("v_G",vg),recording_support::field("v_G_T",vgt),recording_support::field("v_G_P",vgp),
                recording_support::field("quotient_magnitude",std::abs(T*vgt*vgt/vgp)),
                recording_support::field("x_water",x[0]),recording_support::field("x_Na",x[1]),recording_support::field("x_Cl",x[2]),
                recording_support::field("equilibrium_residual",solved.residual_norm()),
                recording_support::field("molality",molality),recording_support::field("source_pressure",src)}));
            CHECK(vg>0 && vgp<0 && std::isfinite(cv[k]));
        }
        for(unsigned k=0;k<2;++k)for(bool is_cv:{false,true}) {
            const double change=std::abs((is_cv?cv:cp)[k+1]-(is_cv?cv:cp)[k]);
            const std::string id="F9/completed-change/"+std::to_string(fixed)+"/"+std::to_string(is_cv)+"/"+std::to_string(k);
            const bool ok=change<=0.01;
            recording_support::compare_custom(id, is_cv?"completed cv change":"completed cp change", "J/mol/K", change,
                0, "absolute", ok, "completed-ladder",
                recording_support::fields({recording_support::field("u_G_change",std::abs(u[k+1]-u[k])),recording_support::field("target",0.01)}));
        }
    }
    // Parameter jets at temperature order zero request dC/dtheta and no temperature column: the lookup names the column
    // that was not requested and the one that was refused as different states. A model that has not stored a
    // higher-order reference, which would serve this request with its temperature columns.
    using Column=epcsaft::ReferenceColumnState;
    const epcsaft::HelmholtzModel unused(params,{{PF::DispersionEnergyOverK,{0}}});
    auto jets=epcsaft::reaction_references(unused,T,P,{0,{0,1,1},1},{{-1,1,1}},{{}},0,std::nullopt,0,{0},0)[0];
    CHECK(jets.status==epcsaft::NeutralReferenceStatus::Available);
    CHECK(jets.column(1,0,std::nullopt).state==Column::NotRequested);
    const auto admitted=jets.column(0,0,0);
    CHECK(admitted.state==Column::Available && std::isfinite(admitted.value));
    for(auto& record:jets.derivatives) if(record.parameter && record.temperature_order==0) {
        record.value.reset();
        record.message="reference action status 12";
    }
    const auto refused=jets.column(0,0,0);
    CHECK(refused.state==Column::Refused && *refused.cause=="reference action status 12");
}
// Frozen N-P-fix vapor center and normalized tangent from the independently
// differentiated binary128 cv action in f6-a1-extraction/states.tsv.
void residual_cv_temperature_extraction() {
    using namespace epcsaft;
    constexpr double T = 260.0, V = 0.000390185267693186768959;
    const std::vector<double> x = {0.517913560605011924487,
        0.4700137196266039874, 0.012072719768384160971};
    const HelmholtzModel model(properties_support::neutral_ternary(),
        {{ParameterFamily::DispersionEnergyOverK, {1}}});
    const DensityActionDirection direction{T, 0.00371339890091887002074 / (V * V),
        {-0.194749819139095670106, 0.0800169602891089848384,
         0.114732858849986685268}, {}};
    const auto batch = model.density_actions(T, 1.0 / V, x,
        {PropertyObservable::ResidualIsochoricHeatCapacity}, {direction});
    CHECK(batch.results.front().action);
    const double action = *batch.results.front().action / T; // restore the 1 K action
    recording_support::compare("residual-cv/temperature-extraction/A1", "residual cv A1", "J/(mol K)", action,
        0.04758556315383267, recording_support::Rule::Absolute, 1e-12, 0.0, "binary128 nested exact T derivatives",
        recording_support::fields({recording_support::field("T_K", T),
            recording_support::field("V_m3_per_mol", V), recording_support::field("x", x),
            recording_support::field("normalized_delta_T_K", direction.temperature),
            recording_support::field("normalized_delta_rho_mol_per_m3", direction.molar_density),
            recording_support::field("normalized_delta_x", direction.composition),
            recording_support::field("physical_delta_T_K", 1.0)}));
}

}  // namespace properties_checks
