// Temperature laws q(T) = sum_p a_p (T - T_r)^p + s (1/T - 1/T_r) for k_ij, l_ij, association energy and
// volume, and the Wolbach--Sandler volume correction (#567): published values, the pinned four-site case,
// exact derivatives against step-refined central differences (verification only) and the domain failure.
#include "properties_checks_shared.hpp"
#include "properties/helmholtz_kernels.hpp"
#include <cppad/cppad.hpp>
#include "regression/observations.hpp"
#include "regression/fit.hpp"
#include "surface/parameter_builder.hpp"

namespace properties_checks {
namespace {

using epcsaft::ParameterEntry;
using epcsaft::ParameterFamily;
using recording_support::number;

constexpr std::array<double, 3> TEMPERATURES = {300.0, 320.0, 340.0};
constexpr double RHO = 100.0;  // mol/m3
const std::vector<double> X = {0.4, 0.6};

// |model - reference| <= tolerance max(scale, |reference|), recorded with its inputs.
void normalized(const std::string& id, const char* quantity, const char* unit, double model, double reference,
                double scale, double tolerance, const std::string& inputs) {
    const double allowance = tolerance * std::max(scale, std::abs(reference));
    recording_support::compare(id, quantity, unit, model, reference, recording_support::Rule::Absolute, allowance, 0.0,
        "temperature_law", inputs);
}

ParameterEntry entry(std::string identity, std::string field, std::vector<std::size_t> index, double magnitude,
                     std::string unit) {
    return {std::move(identity), std::move(field), std::move(index), magnitude, std::move(unit)};
}

// Units of a_0..a_3 and s for a dimensionless law and for an energy law (K).
const std::array<const char*, 5> DIMENSIONLESS = {"dimensionless", "1 / kelvin", "1 / kelvin ** 2", "1 / kelvin ** 3", "kelvin"};
const std::array<const char*, 5> ENERGY = {"kelvin", "dimensionless", "1 / kelvin", "1 / kelvin ** 2", "kelvin ** 2"};

// One law [law, a, b] of `field` with the listed coefficients (a_0..a_3, then s; NaN omits a term).
void add_law(std::vector<ParameterEntry>& entries, const std::string& name, const std::string& field, std::size_t law,
             std::size_t a, std::size_t b, double reference, const std::array<double, 5>& coefficients) {
    entries.push_back(entry(name, field + "_temperature_law", {law, a, b}, reference, "kelvin"));
    const auto& units = field == "association_energy_over_k" ? ENERGY : DIMENSIONLESS;
    for (std::size_t p = 0; p < 5; ++p) {
        if (std::isnan(coefficients[p])) continue;
        entries.push_back(p < 4 ? entry(name + "/a" + std::to_string(p), "temperature_law_coefficient", {law, p}, coefficients[p], units[p])
                                : entry(name + "/s", "temperature_law_reciprocal_slope", {law}, coefficients[p], units[p]));
    }
}

epcsaft::ParameterDocument binary_document(bool sites) {
    epcsaft::ParameterDocument document;
    document.component_ids = {"0", "1"};
    document.base_choice = "pc-saft";
    document.association_choice = sites ? "general-site" : "none";
    document.electrolyte_choice = document.permittivity_choice = "none";
    const double m[] = {4.5354, 2.1945}, sigma[] = {2.6019, 2.229}, eps[] = {204.0438, 141.66}, mass[] = {0.06108, 0.01801528};
    for (std::size_t i = 0; i < 2; ++i) {
        auto& e = document.entries;
        e.push_back(entry("", "molar_mass", {i}, mass[i], "kilogram / mole"));
        e.push_back(entry("", "charge_number", {i}, 0.0, "elementary-charge"));
        e.push_back(entry("", "segment_count", {i}, m[i], "dimensionless"));
        e.push_back(entry("", "sigma_constant", {i}, sigma[i], "angstrom"));
        e.push_back(entry("", "dispersion_energy_over_k", {i}, eps[i], "kelvin"));
    }
    if (sites) {
        document.site_component = {0, 0, 1, 1};
        document.site_multiplicity = {2, 1, 2, 2};
    }
    return document;
}

const double NAN_TERM = std::numeric_limits<double>::quiet_NaN();
constexpr double T_R = 300.0;
// The design's six law vectors [a0, a1, a2, a3, s]; slot of coefficient p of law n is 5 n + p.
const std::array<double, 5> K01 = {-0.052, 1e-4, 2e-6, 1e-8, 10.0}, L01 = {0.01, 2e-5, 1e-7, -1e-9, 1.0},
    E00 = {2383.4744, 0.8, 0.002, 1e-5, 3000.0}, V00 = {0.118488, 2e-4, -5e-7, 2e-9, 0.05},
    E11 = {1804.17, -0.4, 0.001, -3e-6, 1500.0}, C01 = {0.15, 1e-3, -2e-6, 1e-8, 3.0};
const std::array<double, 5> DIMENSIONLESS_SCALE = {0.01, 1e-3, 1e-5, 1e-7, 10.0}, ENERGY_SCALE = {100.0, 1.0, 0.01, 1e-4, 3000.0};
const std::array<const char*, 6> LAW_NAMES = {"k01", "l01", "E00", "v00", "E11", "c01"};

// The pinned four-site mixture: explicit self edges (0,1), (2,3); thermal Wolbach--Sandler cross edges
// (0,3), (1,2) sharing c01. `legacy` replaces every law by the given constants and drops c01.
epcsaft::Parameters four_site(const std::array<double, 5>& correction, const std::array<double, 6>* legacy = nullptr) {
    auto document = binary_document(true);
    auto& e = document.entries;
    if (legacy == nullptr) {
        add_law(e, "manufactured/k01", "k_ij", 0, 0, 1, T_R, K01);
        add_law(e, "manufactured/l01", "l_ij", 1, 0, 1, T_R, L01);
        add_law(e, "manufactured/E00", "association_energy_over_k", 2, 0, 1, T_R, E00);
        add_law(e, "manufactured/v00", "association_volume", 3, 0, 1, T_R, V00);
        add_law(e, "manufactured/E11", "association_energy_over_k", 4, 2, 3, T_R, E11);
        add_law(e, "manufactured/c01", "association_volume_correction", 5, 0, 3, T_R, correction);
        e.push_back(entry("manufactured/c01", "association_volume_correction_temperature_law", {5, 1, 2}, T_R, "kelvin"));
    } else {
        const auto& v = *legacy;  // k, l, E00, v00, E11 constants
        e.push_back(entry("k01", "k_ij", {0, 1}, v[0], "dimensionless"));
        e.push_back(entry("l01", "l_ij", {0, 1}, v[1], "dimensionless"));
        e.push_back(entry("E00", "association_energy_over_k", {0, 1}, v[2], "kelvin"));
        e.push_back(entry("v00", "association_volume", {0, 1}, v[3], "dimensionless"));
        e.push_back(entry("E11", "association_energy_over_k", {2, 3}, v[4], "kelvin"));
    }
    e.push_back(entry("v11", "association_volume", {2, 3}, 0.2039, "dimensionless"));
    e.push_back(entry("wolbach-sandler", "association_combining_rule", {0, 3, 0, 1, 2, 3}, 0.0, "dimensionless"));
    e.push_back(entry("wolbach-sandler", "association_combining_rule", {1, 2, 0, 1, 2, 3}, 0.0, "dimensionless"));
    return epcsaft::build_parameters(document);
}

double law_scale(std::size_t slot) { return (slot / 5 == 2 || slot / 5 == 4 ? ENERGY_SCALE : DIMENSIONLESS_SCALE)[slot % 5]; }

std::vector<epcsaft::ActiveParameter> coefficients() {
    std::vector<epcsaft::ActiveParameter> result;
    for (std::size_t slot = 0; slot < 30; ++slot) result.push_back({ParameterFamily::TemperatureLawCoefficient, {slot}});
    return result;
}

// One output (A^res/(nRT), P/Pa, h^res/(J/mol)) and its exact actions d_T^n and d_u, d_T d_u per coefficient
// coordinate u = (a - origin)/scale, from the model's own derivative owners.
struct Actions final {
    std::array<double, 3> value{};
    std::array<std::array<double, 3>, 3> thermal{};  // [output][order - 1]
    std::array<std::array<double, 30>, 3> coefficient{}, mixed{};
};

Actions actions(const epcsaft::HelmholtzModel& model, double T) {
    using epcsaft::PropertyObservable;
    constexpr double R = epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    const double V = 1.0 / RHO;
    Actions out;
    const auto state = model.state(T, RHO, X);
    const auto d = model.evaluate(T, V, X, epcsaft::DerivativeOrder::Hessian);
    const std::size_t width = d.gradient.size();
    const auto unit = [&](std::size_t i) { std::vector<double> e(width, 0.0); e[i] = 1.0; return e; };
    const auto energy = [&](std::vector<std::vector<double>> directions) {
        return model.residual_energy_action(T, V, X, directions).action.value();
    };
    const auto h = [&](std::vector<epcsaft::DensityActionDirection> directions) {
        return model.density_actions(T, RHO, X, {PropertyObservable::ResidualEnthalpy}, directions).results.front().action.value();
    };
    const epcsaft::DensityActionDirection along_t{1.0, 0.0, {0.0, 0.0}, {}};
    const double phi_v = d.gradient[1], phi_tv = d.hessian[1], phi_ttv = energy({unit(0), unit(0), unit(1)});
    out.value = {d.value, state.pressure, state.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value()};
    out.thermal[0] = {d.gradient[0], d.hessian[0], energy({unit(0), unit(0), unit(0)})};
    out.thermal[1] = {R / V - R * phi_v - R * T * phi_tv, -2.0 * R * phi_tv - R * T * phi_ttv,
                      -3.0 * R * phi_ttv - R * T * energy({unit(0), unit(0), unit(0), unit(1)})};
    out.thermal[2] = {h({along_t}), h({along_t, along_t}), h({along_t, along_t, along_t})};
    for (std::size_t slot = 0; slot < 30; ++slot) {
        const std::size_t u = 4 + slot;
        const double scale = law_scale(slot), phi_vu = d.hessian[1 * width + u];
        const epcsaft::DensityActionDirection along_u{0.0, 0.0, {0.0, 0.0},
            {{ParameterFamily::TemperatureLawCoefficient, {slot}, scale}}};
        out.coefficient[0][slot] = scale * d.gradient[u];
        out.mixed[0][slot] = scale * d.hessian[u];
        out.coefficient[1][slot] = -R * T * scale * phi_vu;
        out.mixed[1][slot] = scale * (-R * phi_vu - R * T * energy({unit(0), unit(1), unit(u)}));
        out.coefficient[2][slot] = h({along_u});
        out.mixed[2][slot] = h({along_t, along_u});
    }
    return out;
}

// Central differences of `f` over the step ladder; the best normalized error must be <= 1e-6 and the second
// rung must improve on the first as second-order differencing does, unless the first is already at that floor.
void ladder(const std::string& id, const char* unit, double exact, const std::vector<double>& steps,
            const std::function<double(double)>& f, const std::string& inputs) {
    std::vector<double> differences, errors;
    for (const double step : steps) {
        differences.push_back((f(step) - f(-step)) / (2.0 * step));
        errors.push_back(std::abs(differences.back() - exact) / std::max(1.0, std::abs(exact)));
    }
    const auto best = static_cast<std::size_t>(std::min_element(errors.begin(), errors.end()) - errors.begin());
    const bool second_order = errors[0] <= 1.0e-6 || errors[1] <= 0.35 * errors[0];
    CHECK(second_order);
    normalized(id, "derivative", unit, differences[best], exact, 1.0, 1.0e-6,
        recording_support::fields({inputs, recording_support::field("steps", steps),
            recording_support::field("differences", differences), recording_support::field("normalized_errors", errors)}));
}

epcsaft::Parameters shifted(epcsaft::Parameters parameters, std::size_t slot, double u) {
    parameters.temperature_law_coefficient[slot] += law_scale(slot) * u;
    return parameters;
}

void association_volume_scale() {
    constexpr double T0 = 298.15, V = 1.0 / RHO;
    constexpr double limit = 1e-12;
    auto document = binary_document(true);
    document.entries.push_back(entry("k", "k_ij", {0, 1}, -0.03, "dimensionless"));
    document.entries.push_back(entry("E", "association_energy_over_k", {0, 3}, 2500.0, "kelvin"));
    document.entries.push_back(entry("v", "association_volume", {0, 3}, 0.034, "dimensionless"));
    const epcsaft::HelmholtzModel legacy(epcsaft::build_parameters(document));
    document.association_volume_scale = "sigma-cubed";
    const epcsaft::HelmholtzModel sigma(epcsaft::build_parameters(document));
    document.association_volume_scale = "diameter-cubed";
    const epcsaft::HelmholtzModel diameter(epcsaft::build_parameters(document));
    const auto& p = sigma.parameters();
    const auto ratio = [&](double t) {
        const auto d = [&](std::size_t i) {
            return p.sigma_constant[i] * (1 - 0.12 * std::exp(-3 * p.dispersion_energy_over_k[i] / t));
        };
        return std::pow((d(0) + d(1)) / (p.sigma_constant[0] + p.sigma_constant[1]), 3);
    };
    document.association_volume_scale = "sigma-cubed";
    document.entries.back().magnitude *= ratio(T0);
    const epcsaft::HelmholtzModel rescaled(epcsaft::build_parameters(document));
    const auto strength = [](double t, const epcsaft::Parameters& parameters) {
        const auto s = epcsaft::segment_sigma(t, parameters);
        const auto d = epcsaft::segment_diameter(t, parameters, s);
        return epcsaft::association_delta(t, RHO, X, parameters, s, d)[3];
    };
    const auto values = [](const epcsaft::State& state) {
        auto out = state.site_fractions;
        out.insert(out.end(), {state.association, state.pressure});
        for (const auto& phi : *state.log_fugacity_coefficient) out.push_back(phi.value());
        return out;
    };
    for (double t : {T0 - 25.0, T0, T0 + 25.0}) {
        const auto tag = "association-volume-scale/T=" + number(t);
        const auto inputs = model_inputs(diameter.parameters(), t, V, X);
        const auto actual = strength(t, diameter.parameters());
        normalized(tag + "/unscaled-strength-ratio", "strength ratio", "1", actual / strength(t, p), ratio(t), 1.0, limit, inputs);
        normalized(tag + "/rescaled-strength-ratio", "strength ratio", "1", actual / strength(t, rescaled.parameters()),
            ratio(t) / ratio(T0), 1.0, limit, inputs);
        CHECK(epcsaft::core::bitwise_equal(values(legacy.state(t, RHO, X)), values(sigma.state(t, RHO, X))));
        const auto selected = values(diameter.state(t, RHO, X));
        const auto reference = values(rescaled.state(t, RHO, X));
        const std::array names = {"X0", "X1", "X2", "X3", "a_assoc", "pressure", "ln_phi0", "ln_phi1"};
        for (std::size_t i : {0, 3, 4, 5, 6, 7}) {
            if (t == T0)
                normalized(tag + "/" + names[i], names[i], i == 5 ? "Pa" : "1", selected[i], reference[i], 1.0, limit, inputs);
            else
                CHECK(!close(selected[i], reference[i], limit));
        }
    }

    // Scale the directions by T0 and V so a missing diameter chain cannot hide below the unit error floor.
    const std::vector<double> along_t{T0, 0.0, 0.0, 0.0};
    const auto difference = [&](double t, epcsaft::DerivativeOrder order) {
        const auto a = diameter.evaluate(t, V, X, order);
        const auto b = rescaled.evaluate(t, V, X, order);
        return std::array{a.value - b.value, T0 * (a.gradient[0] - b.gradient[0]), T0 * T0 * (a.hessian[0] - b.hessian[0]),
            -V * (a.gradient[1] - b.gradient[1]), (a.gradient[2] - b.gradient[2]) - (a.gradient[3] - b.gradient[3]),
            -T0 * V * (a.hessian[1] - b.hessian[1]), T0 * ((a.hessian[2] - b.hessian[2]) - (a.hessian[3] - b.hessian[3]))};
    };
    const auto inputs = model_inputs(diameter.parameters(), T0, V, X);
    const auto hessian = epcsaft::DerivativeOrder::Hessian;
    const auto center = difference(T0, hessian);
    const std::vector<double> steps{0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125, 0.000625, 0.0003125};
    const std::vector<std::vector<double>> directions(3, along_t);
    const auto third = diameter.residual_energy_action(T0, V, X, directions).action.value()
        - rescaled.residual_energy_action(T0, V, X, directions).action.value();
    const std::array labels{"T", "TT", "TTT", "T-rho", "T-x"};
    const std::array exact{center[1], center[2], third, center[5], center[6]};
    for (std::size_t i = 0; i < exact.size(); ++i)
        ladder(std::string("association-volume-scale/") + labels[i], "1", exact[i], steps,
            [&](double h) { return difference(T0 * (1 + h), hessian)[i]; }, inputs);
}

void rule_edge(epcsaft::ParameterDocument& document, const char* rule, std::vector<std::size_t> indices) {
    document.entries.push_back(entry(rule, "association_combining_rule", std::move(indices), 0.0, "dimensionless"));
}

void self_edge(epcsaft::ParameterDocument& document, std::size_t a, double energy, double volume) {
    document.entries.push_back(entry("energy/" + std::to_string(a), "association_energy_over_k", {a, a + 1}, energy, "kelvin"));
    document.entries.push_back(entry("volume/" + std::to_string(a), "association_volume", {a, a + 1}, volume, "dimensionless"));
}

auto strengths(const epcsaft::Parameters& p, double t, double rho) {
    const auto sigma = epcsaft::segment_sigma(t, p);
    return epcsaft::association_delta(t, rho, X, p, sigma, epcsaft::segment_diameter(t, p, sigma));
}

auto association_state(const epcsaft::State& state) {
    auto values = state.site_fractions;
    values.insert(values.end(), {state.residual_helmholtz, state.association, state.pressure});
    for (const auto& phi : *state.log_fugacity_coefficient) values.push_back(phi.value());
    return values;
}

void rule_actions(const char* rule, const epcsaft::HelmholtzModel& model) {
    const std::string tag = std::string("association-rule/") + rule;
    const auto inputs = model_inputs(model.parameters(), 320.0, 1.0 / RHO, X);
    const epcsaft::DensityActionDirection direction{320.0, RHO, {0.0, 0.0}, {}};
    const auto action = [&](unsigned order, double h) {
        const auto result = model.density_actions(320.0 * (1 + h), RHO * (1 + h), X,
            {epcsaft::PropertyObservable::ResidualEnthalpy},
            std::vector<epcsaft::DensityActionDirection>(order, direction)).results.front();
        return order ? result.action.value() : result.value.value();
    };
    const auto energy = [&](unsigned order, double h) {
        const double t = 320.0 * (1 + h);
        if (order < 3) {
            const auto d = model.evaluate(t, 1.0 / RHO, X, epcsaft::DerivativeOrder::Hessian);
            return order == 0 ? d.value : order == 1 ? 320.0 * d.gradient[0] : 320.0 * 320.0 * d.hessian[0];
        }
        const std::vector<double> temperature{320.0, 0.0, 0.0, 0.0};
        return model.residual_energy_action(t, 1.0 / RHO, X,
            std::vector<std::vector<double>>(order, temperature)).action.value();
    };
    // The induced second action still has O(h^2) truncation error above the floor at h = 0.0003125.
    const std::vector<double> steps{0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125, 0.000625, 0.0003125, 0.00015625, 0.000078125};
    for (unsigned order = 1; order <= 3; ++order) {
        const auto suffix = "/order" + std::to_string(order);
        ladder(tag + "/tape" + suffix, "1", energy(order, 0.0), steps,
            [&](double h) { return energy(order - 1, h); }, inputs);
        ladder(tag + "/enthalpy" + suffix, "J/mol", action(order, 0.0), steps,
            [&](double h) { return action(order - 1, h); }, inputs);
    }
}

void held_association_correction() {
    auto document = binary_document(true);
    document.site_multiplicity = {1, 1, 1, 1};
    auto& rows = document.entries;
    const double geometry[][3] = {{1.2047, 2.7927, 353.95}, {2.7515, 3.6139, 259.59}};
    for (auto& row : rows) {
        const auto* values = geometry[row.index.front()];
        if (row.field == "segment_count") row.magnitude = values[0];
        if (row.field == "sigma_constant") row.magnitude = values[1];
        if (row.field == "dispersion_energy_over_k") row.magnitude = values[2];
    }
    rows.push_back(entry("k", "k_ij", {0, 1}, -0.01289, "dimensionless"));
    rows.push_back(entry("l", "l_ij", {0, 1}, -0.0044, "dimensionless"));
    rows.push_back(entry("sigma/A0", "sigma_term_amplitude", {0, 0}, 10.11, "angstrom"));
    rows.push_back(entry("sigma/B0", "sigma_term_exponent", {0, 0}, -0.01775, "1 / kelvin"));
    rows.push_back(entry("sigma/A1", "sigma_term_amplitude", {1, 0}, -1.417, "angstrom"));
    rows.push_back(entry("sigma/B1", "sigma_term_exponent", {1, 0}, -0.01146, "1 / kelvin"));
    self_edge(document, 0, 2425.67, 0.0451);
    self_edge(document, 2, 2544.7, 0.0067);
    const auto baseline = document;
    for (const auto& pair : {std::vector<std::size_t>{0, 3}, {1, 2}}) {
        auto indices = pair;
        indices.insert(indices.end(), {0, 1, 2, 3});
        rule_edge(document, "wolbach-sandler", std::move(indices));
        rows.push_back(entry("Held/Eq17", "association_energy_correction", {0, pair[0], pair[1]}, 0.026, "dimensionless"));
    }
    const epcsaft::HelmholtzModel corrected(epcsaft::build_parameters(document));
    auto frozen = baseline;
    for (const auto& pair : {std::vector<std::size_t>{0, 3}, {1, 2}}) {
        frozen.entries.push_back(entry("frozen energy", "association_energy_over_k", pair, 2420.57019, "kelvin"));
        frozen.entries.push_back(entry("frozen volume", "association_volume", pair, 0.016961463679297416, "dimensionless"));
    }
    const epcsaft::HelmholtzModel reference(epcsaft::build_parameters(frozen));
    const auto kappa = [](double t) {
        const double water = 2.7927 + 10.11 * std::exp(-0.01775 * t) - 1.417 * std::exp(-0.01146 * t);
        return std::sqrt(0.0451 * 0.0067) * std::pow(std::sqrt(water * 3.6139) / (0.5 * (water + 3.6139)), 3);
    };
    constexpr double T0 = 298.15, limit = 1e-12;
    const auto& p = corrected.parameters();
    for (double t : {273.15, T0, 323.15}) {
        const auto input = model_inputs(p, t, 1.0 / RHO, X);
        const auto tag = "association-rule/Held/T=" + number(t);
        const auto sigma = epcsaft::segment_sigma(t, p), diameter = epcsaft::segment_diameter(t, p, sigma);
        epcsaft::association_edges(t, p, sigma, diameter, [&](const auto& e) {
            if (e.slot != 3) return;
            normalized(tag + "/energy", "cross energy", "K", t * std::log1p(e.energy_factor), 2420.57019, 1.0, limit, input);
            const double unlike = 0.5 * (sigma[0] + sigma[1]) * (1.0 + 0.0044);
            normalized(tag + "/volume", "cross volume", "1", e.volume * std::pow(e.size / unlike, 3), kappa(t), kappa(t), limit, input);
        });
        normalized(tag + "/strength-ratio", "strength ratio", "1", strengths(p, t, RHO)[3] / strengths(reference.parameters(), t, RHO)[3],
            kappa(t) / kappa(T0), 1.0, limit, input);
        const auto actual = association_state(corrected.state(t, RHO, X));
        const auto expected = association_state(reference.state(t, RHO, X));
        for (std::size_t i = 0; i < actual.size(); ++i) {
            if (t == T0)
                normalized(tag + "/state" + std::to_string(i), "state property", i == 6 ? "Pa" : "1", actual[i], expected[i], 1.0, limit, input);
            else
                recording_support::compare_custom(tag + "/state" + std::to_string(i), "state property", i == 6 ? "Pa" : "1",
                    actual[i], expected[i], "normalized difference > 1e-12",
                    std::isfinite(actual[i]) && std::isfinite(expected[i]) && !close(actual[i], expected[i], limit), "size factor", input);
        }
    }
    struct SourceEnergyCase { const char* name; double water, butanol, expected; };
    for (const SourceEnergyCase& item : {
            SourceEnergyCase{"Ascani", 2425.7, 2544.56, 2420.51662},
            SourceEnergyCase{"Held", 2425.7, 2544.6, 2420.53610}}) {
        auto source = document;
        for (auto& row : source.entries) {
            if (row.identity == "energy/0") row.magnitude = item.water;
            if (row.identity == "energy/2") row.magnitude = item.butanol;
        }
        const auto parameters = epcsaft::build_parameters(source);
        const auto sigma = epcsaft::segment_sigma(T0, parameters);
        epcsaft::association_edges(T0, parameters, sigma, epcsaft::segment_diameter(T0, parameters, sigma), [&](const auto& e) {
            if (e.slot == 3)
                normalized(std::string("association-rule/source/") + item.name, "cross energy", "K", T0 * std::log1p(e.energy_factor),
                    item.expected, 1.0, limit, {});
        });
    }
}

void clapeyron_association_rules() {
    // Clapeyron 0.6.28 PCSAFT, methanol + ethanol, 320 K, V=1/rho, x=[0.4, 0.6].
    const char* rules[] = {"geometric-mean-strength", "arithmetic-energy-geometric-volume", "wolbach-sandler"};
    const double reference[3][2][4] = {
        {{-0.07422856185330012, 49508.763723023614, -0.10571514024837608, -0.04900257144010965},
         {-6.307645661754976, 2.1471914981304023e8, -5.470365238542345, -4.584889172978152}},
        {{-0.07423231936099565, 49508.589180954456, -0.10572040623447274, -0.049004914307310084},
         {-6.307683714204181, 2.1471970872174364e8, -5.470417310263838, -4.584906303407339}},
        {{-0.07422897806174018, 49508.74443951958, -0.10571572384019455, -0.04900283087540223},
         {-6.307637060866419, 2.1471991926323214e8, -5.470345905376874, -4.584871790469083}},
    };
    const double values[][4] = {{0.032042, 1.5255, 3.23, 188.9}, {0.046069, 2.3827, 3.1771, 198.24}};
    for (std::size_t k = 0; k < 3; ++k) {
        auto doc = binary_document(true);
        doc.site_multiplicity = {1, 1, 1, 1};
        for (auto& row : doc.entries) {
            const auto* v = values[row.index.front()];
            if (row.field == "molar_mass") row.magnitude = v[0];
            if (row.field == "segment_count") row.magnitude = v[1];
            if (row.field == "sigma_constant") row.magnitude = v[2];
            if (row.field == "dispersion_energy_over_k") row.magnitude = v[3];
        }
        doc.entries.push_back(entry("k", "k_ij", {0, 1}, 0.0, "dimensionless"));
        self_edge(doc, 0, 2899.5, 0.035176);
        self_edge(doc, 2, 2653.4, 0.032384);
        rule_edge(doc, rules[k], {0, 3, 0, 1, 2, 3});
        rule_edge(doc, rules[k], {1, 2, 0, 1, 2, 3});
        const epcsaft::HelmholtzModel model(epcsaft::build_parameters(doc));
        for (std::size_t j = 0; j < 2; ++j) {
            const double rho = j == 0 ? 20.0 : 22000.0;
            const auto tag = std::string("association-rule/Clapeyron/") + rules[k] + "/" + number(rho);
            const auto input = model_inputs(model.parameters(), 320.0, 1.0 / rho, X);
            const auto state = model.state(320.0, rho, X);
            const auto& phi = state.log_fugacity_coefficient.value();
            const std::array actual{state.residual_helmholtz, state.pressure, phi[0].value(), phi[1].value()};
            const std::array labels{"a_res", "pressure", "ln_phi0", "ln_phi1"};
            for (std::size_t i = 0; i < actual.size(); ++i)
                normalized(tag + "/" + labels[i], labels[i], i == 1 ? "Pa" : "1", actual[i], reference[k][j][i], 0.0, 1e-8, input);
        }
        if (k != 0) continue;
        for (const char* scale : {"sigma-cubed", "diameter-cubed"}) {
            doc.association_volume_scale = scale;
            const auto fixed = epcsaft::build_parameters(doc);
            auto changed = doc;
            changed.entries.push_back(entry("l", "l_ij", {0, 1}, 0.08, "dimensionless"));
            const auto p = epcsaft::build_parameters(changed);
            for (const double rho : {20.0, 22000.0}) {
                const auto d = strengths(p, 320.0, rho);
                const auto expected = d[1] * d[11];
                normalized(std::string("association-rule/strength-identity/") + scale + "/" + number(rho),
                    "squared strength", "angstrom ** 6", d[3] * d[3], expected, 0.0, 1e-12, {});
                CHECK(d[3] == strengths(fixed, 320.0, rho)[3]);
            }
        }
        for (const auto& row : doc.entries) {
            if (row.identity != "energy/0" && row.identity != "volume/0") continue;
            const auto field = row.field;
            const auto index = static_cast<std::size_t>(&row - doc.entries.data());
            for (const double bad : {0.0, -1.0}) {
                auto constants = doc;
                constants.entries[index].magnitude = bad;
                bool refused = false;
                try { (void)epcsaft::build_parameters(constants); }
                catch (const std::invalid_argument& e) { refused = std::string(e.what()).find("strictly positive") != std::string::npos; }
                CHECK(refused);
                auto laws = doc;
                laws.entries.erase(laws.entries.begin() + index);
                add_law(laws.entries, "law", field, 0, 0, 1, 320.0, {bad, 1.0, NAN_TERM, NAN_TERM, NAN_TERM});
                const epcsaft::HelmholtzModel invalid(epcsaft::build_parameters(laws));
                refused = false;
                try { (void)invalid.state(320.0, RHO, X); }
                catch (const epcsaft::core::FluidDomainError& e) { refused = std::string(e.what()).find("invalid evaluated ") != std::string::npos; }
                CHECK(refused);
            }
        }
    }
}

void induced_and_derivative_rules() {
    auto base = binary_document(true);
    auto& rows = base.entries;
    rows.push_back(entry("k", "k_ij", {0, 1}, 0.0, "dimensionless"));
    add_law(rows, "partner/energy", "association_energy_over_k", 0, 2, 3, T_R, E11);
    add_law(rows, "partner/volume", "association_volume", 1, 2, 3, T_R, V00);
    auto induced = base;
    rule_edge(induced, "induced-association", {0, 3, 2, 3, 2, 3});
    rule_edge(induced, "induced-association", {1, 2, 2, 3, 2, 3});
    auto dummy = base;
    dummy.entries.push_back(entry("dummy energy", "association_energy_over_k", {0, 1}, 0.0, "kelvin"));
    dummy.entries.push_back(entry("dummy volume", "association_volume_temperature_law", {1, 0, 1}, T_R, "kelvin"));
    rule_edge(dummy, "wolbach-sandler", {0, 3, 0, 1, 2, 3});
    rule_edge(dummy, "wolbach-sandler", {1, 2, 0, 1, 2, 3});
    const epcsaft::HelmholtzModel model(epcsaft::build_parameters(induced)), reference(epcsaft::build_parameters(dummy));
    constexpr double t = 320.0, limit = 1e-12;
    const auto& p = model.parameters();
    const auto d = strengths(p, t, RHO), expected = strengths(reference.parameters(), t, RHO);
    normalized("association-rule/induced/dummy-strength", "strength", "angstrom ** 3", d[3], expected[3], 0.0, limit, {});
    const auto values = association_state(model.state(t, RHO, X)), targets = association_state(reference.state(t, RHO, X));
    for (std::size_t i = 0; i < values.size(); ++i)
        normalized("association-rule/induced/dummy-state" + std::to_string(i), "state property", i == 6 ? "Pa" : "1",
            values[i], targets[i], 1.0, limit, {});

    // A third component lends its self volume independently of the partner.
    auto ternary = induced;
    ternary.component_ids.push_back("volume source");
    ternary.site_component.insert(ternary.site_component.end(), {2, 2});
    ternary.site_multiplicity.insert(ternary.site_multiplicity.end(), {1, 1});
    for (auto row : binary_document(false).entries) {
        if (row.index != std::vector<std::size_t>{0}) continue;
        row.index.front() = 2;
        ternary.entries.push_back(std::move(row));
    }
    for (std::size_t i : {0U, 1U}) {
        ternary.entries.push_back(entry("third k", "k_ij", {i, 2}, 0.0, "dimensionless"));
        ternary.entries.push_back(entry("third inactive cross", "no_cross_association", {i, 2}, 0.0, "dimensionless"));
    }
    for (auto& row : ternary.entries)
        if (row.field == "association_combining_rule") {
            row.index[4] = 4;
            row.index[5] = 5;
        }
    constexpr double source_volume = 0.07;
    self_edge(ternary, 4, 1900.0, source_volume);
    const auto separate = epcsaft::build_parameters(ternary);
    using AD = CppAD::AD<double>;
    std::vector<AD> q{E11[0], V00[0]};
    CppAD::Independent(q);
    const auto mapped = epcsaft::detail::make_tape_parameters<AD>(separate,
        {{ParameterFamily::TemperatureLawCoefficient, {0}}, {ParameterFamily::TemperatureLawCoefficient, {5}}}, q);
    const auto sigma = epcsaft::segment_sigma(AD(t), mapped), diameter = epcsaft::segment_diameter(AD(t), mapped, sigma);
    const AD size_factor = epcsaft::scalar_sqrt(sigma[0] * sigma[1]) / (AD(0.5) * (sigma[0] + sigma[1]));
    std::vector<AD> outputs(2);
    epcsaft::association_edges(AD(t), mapped, sigma, diameter, [&](const auto& edge) {
        if (edge.slot == 3) outputs = {AD(t) * epcsaft::scalar_log1p(edge.energy_factor),
            edge.volume * size_factor * size_factor * size_factor};
    });
    CppAD::ADFun<double> tape(q, outputs);
    const auto jac = tape.Jacobian(std::vector<double>{E11[0], V00[0]});
    const auto ratio = std::sqrt(p.sigma_constant[0] * p.sigma_constant[1]) / (0.5 * (p.sigma_constant[0] + p.sigma_constant[1]));
    const auto shift = t - T_R;
    const auto partner_volume = V00[0] + shift * (V00[1] + shift * (V00[2] + shift * V00[3])) + V00[4] * (1 / t - 1 / T_R);
    normalized("association-rule/induced/energy-chain", "cross energy slope", "1", jac[0], 0.5, 0.0, limit, {});
    normalized("association-rule/induced/volume-chain", "cross volume slope", "1", jac[3],
        0.5 * std::sqrt(source_volume / partner_volume) * ratio * ratio * ratio, 0.0, limit, {});
    rule_actions("induced-association", model);

    self_edge(base, 0, 2383.4744, 0.118488);
    auto geometric = base;
    rule_edge(geometric, "geometric-mean-strength", {0, 3, 0, 1, 2, 3});
    rule_edge(geometric, "geometric-mean-strength", {1, 2, 0, 1, 2, 3});
    rule_actions("geometric-mean-strength", epcsaft::HelmholtzModel(epcsaft::build_parameters(geometric)));
    rule_edge(base, "wolbach-sandler", {0, 3, 0, 1, 2, 3});
    rule_edge(base, "wolbach-sandler", {1, 2, 0, 1, 2, 3});
    add_law(rows, "energy correction", "association_energy_correction", 2, 0, 3, T_R, C01);
    auto corrected = epcsaft::build_parameters(base);
    const auto size = epcsaft::segment_sigma(t, corrected);
    epcsaft::association_edges(t, corrected, size, epcsaft::segment_diameter(t, corrected, size), [&](const auto& edge) {
        if (edge.slot == 3)
            normalized("association-rule/energy-correction/law", "cross energy", "K", t * std::log1p(edge.energy_factor),
                0.5 * (2383.4744 + 1796.2335) * (1.0 - 0.168655), 0.0, limit, {});
    });
    rule_actions("energy-correction", epcsaft::HelmholtzModel(corrected));
    corrected.temperature_law_coefficient[10] = 1.1;
    bool refused = false;
    try { (void)epcsaft::HelmholtzModel(corrected).state(t, RHO, X); }
    catch (const epcsaft::core::FluidDomainError& e) {
        refused = std::string(e.what()).find("invalid evaluated association_energy_over_k") != std::string::npos;
    }
    CHECK(refused);
}

void asymmetric_rule_keys() {
    using epcsaft::AssociationPlan;
    using epcsaft::AssociationRuleKind;
    auto doc = binary_document(true);
    doc.site_multiplicity = {1, 1, 1, 1};
    doc.entries.push_back(entry("k", "k_ij", {0, 1}, 0.0, "dimensionless"));
    self_edge(doc, 0, 2200.0, 0.08);
    self_edge(doc, 2, 2400.0, 0.04);
    rule_edge(doc, "wolbach-sandler", {0, 3, 0, 1, 2, 3});
    rule_edge(doc, "wolbach-sandler", {1, 2, 0, 1, 2, 3});
    for (const auto& pair : {std::vector<std::size_t>{0, 3}, {1, 2}})
        doc.entries.push_back(entry("same correction", "association_energy_correction", {0, pair[0], pair[1]}, 0.1, "dimensionless"));
    auto p = epcsaft::build_parameters(doc);
    const auto classify = [&](const auto& parameters) { return epcsaft::classify_association(parameters, [](auto) { return false; }); };
    CHECK(classify(p).strategy == AssociationPlan::BalancedBinary);
    auto different = doc;
    different.entries.back() = entry("distinct correction", "association_energy_correction", {1, 1, 2}, 0.2, "dimensionless");
    const auto compare = [&](const char* name, const epcsaft::Parameters& parameters) {
        constexpr double t = 320.0;
        const auto plan = classify(parameters);
        CHECK(plan.strategy == AssociationPlan::General);
        const auto sigma = epcsaft::segment_sigma(t, parameters), d = epcsaft::segment_diameter(t, parameters, sigma);
        const auto delta = strengths(parameters, t, RHO);
        CHECK(!close(delta[3], delta[6], 1e-12));
        const auto general = epcsaft::solve_site_fractions(t, RHO, X, parameters, sigma, d);
        const auto planned = epcsaft::solve_site_fractions(t, RHO, X, parameters, sigma, d,
            nullptr, nullptr, nullptr, false, {}, nullptr, nullptr, nullptr, nullptr, &plan);
        for (std::size_t i = 0; i < general.size(); ++i)
            normalized(std::string("association-rule/shortcut/") + name + "/" + std::to_string(i),
                "site fraction", "1", planned[i], general[i], 1.0, 1e-12, {});
    };
    compare("energy-correction", epcsaft::build_parameters(different));

    // A physical induced pair cannot have two self edges. Keep the balanced mask
    // in this classifier fixture to isolate the effect of changing the volume source.
    for (auto& rule : p.association_thermal_rule) {
        rule.kind = AssociationRuleKind::Induced;
        rule.first_self = rule.volume_source = 11;
        rule.second_self = rule.energy_correction = -1;
    }
    CHECK(classify(p).strategy == AssociationPlan::BalancedBinary);
    p.association_thermal_rule.back().volume_source = 1;
    compare("volume-source", p);
}

void fitted_pathway_weight_document() {
    auto without_weight = binary_document(true);
    without_weight.entries.push_back(entry("k01", "k_ij", {0, 1}, 0.0, "dimensionless"));
    without_weight.entries.push_back(entry("no-cross", "no_cross_association", {0, 1}, 0.0, "dimensionless"));
    self_edge(without_weight, 0, 2200.0, 0.08);
    self_edge(without_weight, 2, 2400.0, 0.04);
    auto document = without_weight;
    for (std::size_t site = 0; site < 4; ++site)
        document.entries.push_back(entry("", "site_pathway", {site}, site < 2 ? 1.0 : 2.0, "dimensionless"));
    document.entries.push_back(entry("loading", "pathway_loading", {0, 1}, 0.0, "dimensionless"));
    for (const std::size_t term : {2, 0, 1})
        document.entries.push_back(entry("weight/" + std::to_string(term), "pathway_weight", {term}, 0.5, "dimensionless"));
    auto parameters = epcsaft::build_parameters(document);
    parameters.pathway_weight = {1.7, -10.0, -0.0};
    const auto written = epcsaft::fitted_document(document, parameters);
    const auto reloaded = epcsaft::build_parameters(written);
    CHECK(reloaded.pathway_weight == parameters.pathway_weight);
    CHECK(std::signbit(reloaded.pathway_weight.at(2)));
    CHECK(recording_support::refusal([&] { (void)epcsaft::fitted_document(without_weight, parameters); })
          .find("fitted pathway_weight slot count differs") != std::string::npos);
}

}  // namespace

void temperature_laws() {
    using recording_support::field;
    association_volume_scale();
    held_association_correction();
    clapeyron_association_rules();
    induced_and_derivative_rules();
    asymmetric_rule_keys();
    fitted_pathway_weight_document();
    using recording_support::fields;
    // 1. Published laws. Held 2014 Table 2 water/Na+ 2.37999 - 0.007981 T/K is recentred exactly at 298.15 K:
    // a0 = 2.37999 - 0.007981(298.15) = 0.00045485. Derived values are equation values, not observations.
    struct Source final { const char* id; double reference; std::array<double, 5> law; double T, expected, tolerance; };
    const std::vector<Source> sources = {
        {"held2014/water-benzene/298.15", 298.15, {0.0255, 6.07e-4, NAN_TERM, NAN_TERM, NAN_TERM}, 298.15, 0.0255, 1e-14},
        {"held2014/water-benzene/273.15", 298.15, {0.0255, 6.07e-4, NAN_TERM, NAN_TERM, NAN_TERM}, 273.15, 0.010325, 1e-12},
        {"held2014/water-na/273.15", 298.15, {0.00045485, -0.007981, NAN_TERM, NAN_TERM, NAN_TERM}, 273.15, 0.19997985, 1e-12},
        {"held2014/water-na/298.15", 298.15, {0.00045485, -0.007981, NAN_TERM, NAN_TERM, NAN_TERM}, 298.15, 0.00045485, 1e-12},
        {"uyan2015/co2-water/304", 298.0, {-0.022, 0.00042, -0.0000017, NAN_TERM, NAN_TERM}, 304.0, -0.0195412, 1e-12},
        {"uyan2015/co2-water/348", 298.0, {-0.022, 0.00042, -0.0000017, NAN_TERM, NAN_TERM}, 348.0, -0.00525, 1e-12},
        {"uyan2015/co2-water/422", 298.0, {-0.022, 0.00042, -0.0000017, NAN_TERM, NAN_TERM}, 422.0, 0.0039408, 1e-12},
        {"uyan2015/mdea-water/313", 298.0, {-0.015275, -0.0000524, 0.0000079, NAN_TERM, NAN_TERM}, 313.0, -0.0142835, 1e-12},
        {"uyan2015/mdea-water/353", 298.0, {-0.015275, -0.0000524, 0.0000079, NAN_TERM, NAN_TERM}, 353.0, 0.0057405, 1e-12},
        {"bulow2021/water-mdea/298.15", 298.15, {-0.118, -7.59e-4, -1.32e-5, 1.25e-7, NAN_TERM}, 298.15, -0.118, 1e-14},
        {"bulow2021/water-mdea/333.15", 298.15, {-0.118, -7.59e-4, -1.32e-5, 1.25e-7, NAN_TERM}, 333.15, -0.155375625, 1e-12},
    };
    for (const auto& source : sources) {
        auto document = binary_document(false);
        add_law(document.entries, source.id, "k_ij", 0, 0, 1, source.reference, source.law);
        const auto parameters = epcsaft::build_parameters(document);
        const double k = epcsaft::temperature_law_values(source.T, parameters).at(0);
        recording_support::compare(source.id, "k_ij", "1", k, source.expected, recording_support::Rule::Absolute,
            source.tolerance, 0.0, "temperature_law", field("T_K", source.T));
    }
    // Uyan 2015 Table 5: constant water/MDEA volume correction c = 0.015 on a Wolbach--Sandler edge.
    {
        auto document = binary_document(true);
        auto& e = document.entries;
        e.push_back(entry("E00", "association_energy_over_k", {0, 1}, 2383.4744, "kelvin"));
        e.push_back(entry("v00", "association_volume", {0, 1}, 0.118488, "dimensionless"));
        e.push_back(entry("E11", "association_energy_over_k", {2, 3}, 1804.17, "kelvin"));
        e.push_back(entry("v11", "association_volume", {2, 3}, 0.2039, "dimensionless"));
        e.push_back(entry("k01", "k_ij", {0, 1}, 0.0, "dimensionless"));
        e.push_back(entry("uyan2015/water-mdea/c", "association_volume_correction", {0, 0, 3}, 0.015, "dimensionless"));
        e.push_back(entry("wolbach-sandler", "association_combining_rule", {0, 3, 0, 1, 2, 3}, 0.0, "dimensionless"));
        const auto parameters = epcsaft::build_parameters(document);
        const double c = epcsaft::temperature_law_values(298.0, parameters).at(0);
        recording_support::compare("uyan2015/water-mdea/c", "c", "1", c, 0.015, recording_support::Rule::Absolute,
            1e-14, 0.0, "temperature_law", field("T_K", 298.0));
    }

    // 2. Pinned four-site case at 320 K: law values, absolute Delta_03 and the corrected/legacy ratio.
    const auto parameters = four_site(C01);
    const double T = 320.0;
    const auto laws = epcsaft::temperature_law_values(T, parameters);
    const std::array<double, 6> at_320 = {-0.0512033333333333333333333333333333, 0.0102236666666666666666666666666667,
                                          2399.7294, 1467523.0 / 12000000.0, 1796.2335, 0.168655};
    for (std::size_t law = 0; law < 6; ++law)
        normalized(std::string("four-site/law/") + LAW_NAMES[law], LAW_NAMES[law], law == 2 || law == 4 ? "K" : "1",
                   laws[law], at_320[law], 1.0, 1e-12, field("T_K", T));
    const auto sigma = epcsaft::segment_sigma(T, parameters), diameter = epcsaft::segment_diameter(T, parameters, sigma);
    const double delta_03 = epcsaft::association_delta(T, RHO, X, parameters, sigma, diameter)[3];
    const double d0 = 2.6019 * (1.0 - 0.12 * std::exp(-3.0 * 204.0438 / 320.0));
    const double d1 = 2.229 * (1.0 - 0.12 * std::exp(-3.0 * 141.66 / 320.0));
    const double rho_hat = 100.0 * 6.02214076e-7, pi = 3.14159265358979323846;
    const double zeta2 = pi * rho_hat / 6.0 * (0.4 * 4.5354 * d0 * d0 + 0.6 * 2.1945 * d1 * d1);
    const double zeta3 = pi * rho_hat / 6.0 * (0.4 * 4.5354 * d0 * d0 * d0 + 0.6 * 2.1945 * d1 * d1 * d1);
    const double u = d0 * d1 / (d0 + d1), b = 1.0 - zeta3;
    const double g01 = 1.0 / b + 3.0 * u * zeta2 / (b * b) + 2.0 * u * u * zeta2 * zeta2 / (b * b * b);
    const double size = std::sqrt(2.6019 * 2.229) * 2969329.0 / 3000000.0;
    const double reference = g01 * (std::exp(2097.98145 / 320.0) - 1.0) * size * size * size
        * std::sqrt(1467523.0 / 12000000.0 * 0.2039) * 0.831345;
    normalized("four-site/delta03/absolute", "Delta_03", "angstrom^3", delta_03, reference, 1.0, 1e-12,
        fields({field("T_K", T), field("rho_mol_m3", RHO), field("reference_angstrom3", reference)}));
    const std::array<double, 6> legacy = {-0.052, 30671.0 / 3000000.0, 2399.7294, 1467523.0 / 12000000.0, 1796.2335};
    const auto legacy_parameters = four_site(C01, &legacy);
    const double legacy_delta = epcsaft::association_delta(T, RHO, X, legacy_parameters, sigma, diameter)[3];
    normalized("four-site/delta03/ratio", "ratio", "1", delta_03 / legacy_delta, 0.831345, 1.0, 1e-12,
        field("legacy_delta_angstrom3", legacy_delta));

    // Scalar law derivatives on the tape against q^(n) = sum_{p>=n} p!/(p-n)! a_p d^(p-n) + (-1)^n n! s/T^(n+1),
    // dq/da_p = d^p, dq/ds = 1/T - 1/T_r and their T derivatives, d = T - T_r.
    for (const double temperature : TEMPERATURES) {
        using AD = CppAD::AD<double>;
        std::vector<double> point = {temperature};
        point.insert(point.end(), parameters.temperature_law_coefficient.begin(), parameters.temperature_law_coefficient.end());
        std::vector<AD> independent(point.begin(), point.end());
        CppAD::Independent(independent);
        const auto record = epcsaft::detail::make_tape_parameters<AD>(parameters, coefficients(), {independent.begin() + 1, independent.end()});
        CppAD::ADFun<double> tape(independent, epcsaft::temperature_law_values(independent[0], record));
        std::vector<double> along_t(point.size(), 0.0), zero(point.size(), 0.0);
        along_t[0] = 1.0;
        (void)tape.Forward(0, point);
        const std::array<std::vector<double>, 3> taylor = {tape.Forward(1, along_t), tape.Forward(2, zero), tape.Forward(3, zero)};
        const auto jacobian = tape.Jacobian(point);
        const double d = temperature - T_R;
        for (std::size_t law = 0; law < 6; ++law) {
            const auto tag = "law-derivative/T=" + number(temperature) + "/" + LAW_NAMES[law];
            std::vector<double> weight(6, 0.0);
            weight[law] = 1.0;
            const auto hessian = tape.Hessian(point, weight);
            const std::array<const std::array<double, 5>*, 6> vectors = {&K01, &L01, &E00, &V00, &E11, &C01};
            const auto* a = vectors[law];
            const char* unit = law == 2 || law == 4 ? "K/K^n" : "1/K^n";
            for (int n = 1, factorial = 1; n <= 3; factorial *= ++n) {
                double analytic = (n % 2 ? -1.0 : 1.0) * factorial * (*a)[4] / std::pow(temperature, n + 1);
                for (int q = n; q <= 3; ++q) {
                    double falling = 1.0;
                    for (int k = 0; k < n; ++k) falling *= q - k;
                    analytic += falling * (*a)[static_cast<std::size_t>(q)] * std::pow(d, q - n);
                }
                normalized(tag + "/dT" + std::to_string(n), "d^n q/dT^n", unit, factorial * taylor[n - 1][law], analytic, 1.0,
                           1e-12, field("T_K", temperature));
            }
            for (std::size_t p = 0; p < 5; ++p) {
                const std::size_t column = 1 + 5 * law + p;
                const double basis = p < 4 ? std::pow(d, static_cast<double>(p)) : 1.0 / temperature - 1.0 / T_R;
                const double thermal = p < 4 ? (p == 0 ? 0.0 : p * std::pow(d, static_cast<double>(p) - 1.0))
                                             : -1.0 / (temperature * temperature);
                const auto name = tag + "/" + (p < 4 ? "a" + std::to_string(p) : std::string("s"));
                normalized(name + "/dq", "dq/dc", "1", jacobian[law * point.size() + column], basis, 1.0, 1e-12,
                           field("T_K", temperature));
                normalized(name + "/dTdq", "d2q/dTdc", "1/K", hessian[column], thermal, 1.0, 1e-12,
                           field("T_K", temperature));
            }
        }
    }

    // 3. Sites, exact actions and central differences at every temperature; pressure witnesses at 320 K.
    const auto active = coefficients();
    const epcsaft::HelmholtzModel model(parameters, active);
    const epcsaft::HelmholtzModel fixed(parameters);
    const std::array<const char*, 3> outputs = {"a_res", "P", "h_res"}, units = {"1", "Pa", "J/mol"};
    const std::vector<double> t_steps = {0.4, 0.2, 0.1, 0.05, 0.025}, u_steps = {1e-3, 5e-4, 2.5e-4, 1.25e-4};
    // At T = T_r the a2/a3 mixed actions vanish and their T differences carry pure h^2 truncation, so this
    // ladder continues halving to 0.00625 K (lead decision 2026-10-16); the tolerance is unchanged.
    const std::vector<double> mixed_t_steps = {0.4, 0.2, 0.1, 0.05, 0.025, 0.0125, 0.00625};
    for (const double temperature : TEMPERATURES) {
        const auto taped = fixed.evaluate(temperature, 1.0 / RHO, X, epcsaft::DerivativeOrder::IsothermalPhaseHessian, false, true);
        const auto selected = fixed.evaluate(temperature, 1.0 / RHO, X, epcsaft::DerivativeOrder::IsothermalPhaseHessian, true, true);
        const auto& p = fixed.parameters();
        const auto sigma = epcsaft::segment_sigma(temperature, p);
        const auto diameter = epcsaft::segment_diameter(temperature, p, sigma);
        epcsaft::core::Convergence sites;
        const auto fractions = epcsaft::solve_site_fractions(temperature, RHO, X, p, sigma, diameter, &sites);
        for (const auto* derivative : {&taped, &selected}) {
            CHECK(derivative->site_fractions == fractions);
            double amplification = 0.0;
            for (Eigen::Index col = 0; col < derivative->site_sensitivity.cols(); ++col) {
                double column = 0.0;
                for (std::size_t site = 0; site < fractions.size(); ++site) {
                    const double weight = X[p.site_component[site]] * p.site_multiplicity[site] / fractions[site];
                    column += std::abs(weight * derivative->site_sensitivity(site, col));
                }
                amplification = std::max(amplification, column);
            }
            const double propagated = amplification * std::max(sites.residual, sites.floor.value_or(0.0));
            // Both sums contain positive terms. Allow roundoff from each summation and final product.
            const double rounding = std::numeric_limits<double>::epsilon() * (fractions.size() + 1) * propagated;
            CHECK(std::abs(derivative->gradient_floor - propagated) <= rounding);
        }
        for (std::size_t i = 1; i < 4; ++i) for (std::size_t j = 1; j < 4; ++j)
            CHECK(close(selected.hessian[4 * i + j], taped.hessian[4 * i + j], 1e-10));
        const auto tag = "four-site/T=" + number(temperature);
        const auto state = model.state(temperature, RHO, X);
        const auto s = epcsaft::segment_sigma(temperature, parameters), dd = epcsaft::segment_diameter(temperature, parameters, s);
        const auto residuals = epcsaft::association_residuals(RHO, X, parameters, state.site_fractions,
            epcsaft::association_delta(temperature, RHO, X, parameters, s, dd));
        double worst = 0.0;
        for (const double r : residuals) worst = std::max(worst, std::abs(r));
        recording_support::compare(tag + "/site-residual", "max|F_a|", "1", worst, 0.0,
            recording_support::Rule::Absolute, 1e-12, 0.0, "temperature_law",
            field("site_fractions", state.site_fractions));
        for (const double fraction : state.site_fractions) CHECK(fraction > 0.0 && fraction <= 1.0);
        const auto inputs = fields({field("T_K", temperature), field("rho_mol_m3", RHO), field("site_fractions", state.site_fractions)});

        const auto exact = actions(model, temperature);
        std::map<double, Actions> thermal_shift;
        const auto at_t = [&](double step) -> const Actions& {
            auto found = thermal_shift.find(step);
            if (found == thermal_shift.end()) found = thermal_shift.emplace(step, actions(model, temperature + step)).first;
            return found->second;
        };
        if (temperature == 320.0) {
            // Nonzero witnesses through the implicit site chain: a lost dependency cannot pass by returning zero.
            const double floor = 1e-6 * std::max(1.0, std::abs(exact.value[1]));
            for (const std::size_t slot : {25u, 10u, 15u, 5u}) {
                const double first = exact.coefficient[1][slot], mixed = temperature * exact.mixed[1][slot];
                const bool ok = std::abs(first) > floor && std::abs(mixed) > floor;
                const auto id = tag + "/witness/" + LAW_NAMES[slot / 5] + "/a0";
                recording_support::compare(id, "verdict", "bool", ok ? 1.0 : 0.0, 1.0,
                    recording_support::Rule::Absolute, 0.0, 0.0, "temperature_law",
                    fields({inputs, field("dP_du_Pa", first), field("T_dTdu_P_Pa", mixed), field("floor_Pa", floor)}));
            }
        }
        for (std::size_t o = 0; o < 3; ++o) {
            const auto value = [&](double t) {
                return o == 0 ? model.evaluate(t, 1.0 / RHO, X, epcsaft::DerivativeOrder::Value).value
                    : o == 1 ? model.state(t, RHO, X).pressure : model.state(t, RHO, X).caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value();
            };
            ladder(tag + "/" + outputs[o] + "/dT", units[o], exact.thermal[o][0], t_steps,
                [&](double step) { return value(temperature + step); }, inputs);
            for (std::size_t n = 1; n < 3; ++n)
                ladder(tag + "/" + outputs[o] + "/dT" + std::to_string(n + 1), units[o], exact.thermal[o][n], t_steps,
                    [&](double step) { return at_t(step).thermal[o][n - 1]; }, inputs);
        }
        for (std::size_t slot = 0; slot < 30; ++slot) {
            std::map<double, std::array<std::array<double, 2>, 3>> rebuilt;  // [output] {value, d_T}
            const auto at_u = [&](double step) -> const auto& {
                auto found = rebuilt.find(step);
                if (found == rebuilt.end()) {
                    const epcsaft::HelmholtzModel other(shifted(parameters, slot, step));
                    const auto other_state = other.state(temperature, RHO, X);
                    const auto d = other.evaluate(temperature, 1.0 / RHO, X, epcsaft::DerivativeOrder::Hessian);
                    constexpr double R = epcsaft::GAS_CONSTANT_J_PER_MOL_K;
                    const epcsaft::DensityActionDirection along_t{1.0, 0.0, {0.0, 0.0}, {}};
                    const double h_t = other.density_actions(temperature, RHO, X, {epcsaft::PropertyObservable::ResidualEnthalpy},
                        {along_t}).results.front().action.value();
                    found = rebuilt.emplace(step, std::array<std::array<double, 2>, 3>{{
                        {d.value, d.gradient[0]},
                        {other_state.pressure, R * RHO - R * d.gradient[1] - R * temperature * d.hessian[1]},
                        {other_state.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value(), h_t}}}).first;
                }
                return found->second;
            };
            const auto name = tag + "/" + LAW_NAMES[slot / 5] + "/" + (slot % 5 == 4 ? "s" : "a" + std::to_string(slot % 5));
            for (std::size_t o = 0; o < 3; ++o) {
                ladder(name + "/" + outputs[o] + "/du", units[o], exact.coefficient[o][slot], u_steps,
                    [&](double step) { return at_u(step)[o][0]; }, inputs);
                ladder(name + "/" + outputs[o] + "/dTdu/over-u", units[o], exact.mixed[o][slot], u_steps,
                    [&](double step) { return at_u(step)[o][1]; }, inputs);
                ladder(name + "/" + outputs[o] + "/dTdu/over-T", units[o], exact.mixed[o][slot], mixed_t_steps,
                    [&](double step) { return at_t(step).coefficient[o][slot]; }, inputs);
            }
        }
    }

    // The fit's density columns: P* = P(T, 100 mol/m3, x), vapor branch, observed 101, Difference scale 100.
    // r(u=0) = -0.01 when the closure reselects the same root; dr/du against rebuilt-model differences.
    for (const double temperature : TEMPERATURES) {
        using namespace epcsaft::regression;
        Observation observation;
        observation.kind = ObservationKind::Density;
        observation.temperature = temperature;
        observation.pressure = model.state(temperature, RHO, X).pressure;
        observation.composition = X;
        observation.branch = epcsaft::DensityBranch::Vapor;
        observation.observed = 101.0;
        observation.scale = 100.0;
        const auto prediction = predict(model, observation);
        CHECK(prediction.status == ObservationStatus::Available && prediction.state->pressure_density_derivative > 0.0);
        const auto tag = "density-column/T=" + number(temperature);
        const auto inputs = fields({field("P_star_Pa", observation.pressure), field("rho_mol_m3", *prediction.value),
                                    field("dP_drho", prediction.state->pressure_density_derivative)});
        recording_support::compare(tag + "/residual", "r", "1", *prediction.residual, -0.01,
            recording_support::Rule::Absolute, 1e-10, 0.0, "temperature_law", inputs);
        const auto gradient = differentiate(model, observation, prediction);
        CHECK(gradient.status == ObservationStatus::Available && gradient.value.size() == 30);
        for (std::size_t slot = 0; slot < 30; ++slot)
            ladder(tag + "/" + LAW_NAMES[slot / 5] + "/" + std::to_string(slot % 5) + "/dr_du", "1",
                   law_scale(slot) * gradient.value[slot] / observation.scale, u_steps, [&](double step) {
                       const auto other = predict(epcsaft::HelmholtzModel(shifted(parameters, slot, step)), observation);
                       if (other.status != ObservationStatus::Available) throw std::runtime_error("rebuilt density prediction failed");
                       return *other.residual;
                   }, inputs);
    }

    // 4. A law crossing to negative volume on a replayed model is refused with its target and temperature.
    const auto refused = [&](const std::string& id, const std::function<void()>& call, const std::string& cause) {
        const auto message = recording_support::refusal(call);
        const bool ok = message.find(cause) != std::string::npos;
        recording_support::compare(id, "verdict", "bool", ok ? 1.0 : 0.0, 1.0, recording_support::Rule::Absolute, 0.0,
            0.0, "temperature_law", field("message", message));
    };
    {
        auto document = binary_document(true);
        document.association_volume_scale = "diameter-cubed";
        document.entries.push_back(entry("k01", "k_ij", {0, 1}, 0.0, "dimensionless"));
        document.entries.push_back(entry("E00", "association_energy_over_k", {0, 1}, 2500.0, "kelvin"));
        document.entries.push_back(entry("v00", "association_volume", {0, 1}, 0.034, "dimensionless"));
        add_law(document.entries, "l01", "l_ij", 0, 0, 1, T_R, {0.0, 0.0, NAN_TERM, NAN_TERM, 0.0});
        document.entries.push_back(entry("", "no_cross_association", {0, 1}, 0.0, "dimensionless"));
        const auto inactive_pair = epcsaft::build_parameters(document);
        document.entries.pop_back();
        document.entries.push_back(entry("E01", "association_energy_over_k", {0, 3}, 2500.0, "kelvin"));
        document.entries.push_back(entry("v01", "association_volume", {0, 3}, 0.034, "dimensionless"));
        const epcsaft::HelmholtzModel fixed_law(epcsaft::build_parameters(document));
        document.association_volume_scale = "sigma-cubed";
        const auto sigma = epcsaft::build_parameters(document);
        for (std::size_t slot = 0; slot < 3; ++slot) {
            const std::vector<epcsaft::ActiveParameter> coordinate{{ParameterFamily::TemperatureLawCoefficient, {slot}}};
            refused("refuse/diameter-cubed/lij-coefficient/" + std::to_string(slot),
                [&] { (void)epcsaft::HelmholtzModel(fixed_law.parameters(), coordinate); },
                "diameter-cubed requires constant zero l_ij on active site pairs");
            CHECK(epcsaft::HelmholtzModel(inactive_pair, coordinate).active_parameters().size() == 1);
            CHECK(epcsaft::HelmholtzModel(sigma, coordinate).active_parameters().size() == 1);
        }
    }
    {
        const epcsaft::HelmholtzModel crossing(four_site({0.9, 0.01, NAN_TERM, NAN_TERM, NAN_TERM}));
        (void)crossing.state(300.0, RHO, X);
        refused("domain/negative-volume", [&] { (void)crossing.state(320.0, RHO, X); },
                "invalid evaluated association_volume for pair 0/3 at T = 320");
    }
    {   // l01 = 0.5 + 0.01 (T - 300 K) reaches 1.1 at 360 K on a pair without sites: no double site solve precedes the replay.
        auto document = binary_document(false);
        document.entries.push_back(entry("k01", "k_ij", {0, 1}, 0.0, "dimensionless"));
        add_law(document.entries, "l01", "l_ij", 0, 0, 1, T_R, {0.5, 0.01, NAN_TERM, NAN_TERM, NAN_TERM});
        const epcsaft::HelmholtzModel crossing(epcsaft::build_parameters(document));
        const auto h = epcsaft::PropertyObservable::ResidualEnthalpy;
        (void)crossing.density_actions(300.0, RHO, X, {h}, {{1.0, 0.0, {0.0, 0.0}, {}}});
        refused("domain/l-crossing/density-actions", [&] { (void)crossing.density_actions(360.0, RHO, X, {h}, {{1.0, 0.0, {0.0, 0.0}, {}}}); },
                "invalid evaluated l_ij for pair 0/1 at T = 360");
        refused("domain/l-crossing/pressure-actions", [&] { (void)crossing.pressure_actions(360.0, 1.0e5, X,
                    epcsaft::DensityBranch::Vapor, {h}, {{1.0, 0.0, {0.0, 0.0}, {}}}, std::nullopt); },
                "invalid evaluated l_ij for pair 0/1 at T = 360");
    }
    {   // A balanced composition direction of size 1e7 keeps a floating-point sum defect above the absolute 1e-12; it is
        // admitted against 1e-12 sum|d| and acts linearly, while a unit defect still refuses.
        auto document = binary_document(false);
        document.entries.push_back(entry("k01", "k_ij", {0, 1}, 0.0, "dimensionless"));
        const epcsaft::HelmholtzModel model(epcsaft::build_parameters(document));
        const auto h = [&](const std::vector<double>& d) { return model.density_actions(300.0, RHO, X,
            {epcsaft::PropertyObservable::ResidualEnthalpy}, {{0.0, 0.0, d, {}}}).results.front().action.value(); };
        const std::vector<double> large = {5e6, -(5e6 - 1e-9)};
        const double defect = large[0] + large[1], criterion = 1e-12 * (std::abs(large[0]) + std::abs(large[1]));
        CHECK(defect > 1e-12 && defect <= criterion);
        normalized("direction/roundoff-balanced", "residual enthalpy action", "J/mol", h(large), 5e6 * h({1.0, -1.0}), 0.0,
            1e-9, fields({field("direction", large), field("balance_defect", defect), field("relative_criterion", criterion)}));
        refused("direction/unit-defect", [&] { (void)h({5e6, 1.0 - 5e6}); }, "direction composition balance");
    }
    // Identical ethane components: constants and power-zero laws have the same positive-diameter domain.
    auto pair = properties_support::identical_ethane_pair();
    for (double l : {0.0, 0.99, 1.0, 2.0}) {
        pair.l_ij[1] = pair.l_ij[2] = l;
        auto law = pair;
        law.temperature_law_reference_k = {300.0}; law.temperature_law_term_law = {0};
        law.temperature_law_term_power = {0}; law.temperature_law_coefficient = {l};
        law.temperature_law_slot = {{static_cast<int>(epcsaft::TemperatureLaw::Lij), 1, 0}};
        const auto constant_state = [&] { return epcsaft::HelmholtzModel(pair).state(300, 1000, {0.5, 0.5}); };
        const auto law_state = [&] { return epcsaft::HelmholtzModel(law).state(300, 1000, {0.5, 0.5}); };
        if (l >= 1) {
            refused("domain/constant/" + number(l), [&] { (void)constant_state(); }, "invalid l_ij for pair 0/1");
            refused("domain/law/" + number(l), [&] { (void)law_state(); }, "invalid evaluated l_ij");
        } else {
            normalized("domain/valid/" + number(l), "pressure", "Pa", constant_state().pressure,
                law_state().pressure, 0.0, 1e-10, field("l_ij", l));
        }
    }
    // Reuse the fitting evaluator across a valid center, invalid active trials, and a valid return.
    pair.l_ij[1] = pair.l_ij[2] = 0;
    epcsaft::regression::FitRequest request; request.parameters = pair;
    request.coordinates.coordinates = {{{{ParameterFamily::Lij, {1, 2}}}, 0, 1, -1, 2}};
    epcsaft::regression::Observation row;
    row.kind = epcsaft::regression::ObservationKind::Density; row.temperature = 300; row.pressure = 1e5;
    row.composition = {0.5, 0.5}; row.branch = epcsaft::DensityBranch::Vapor; row.observed = 40;
    request.observations = {row};
    epcsaft::regression::FitResult failures;
    epcsaft::regression::ObservationEvaluator evaluator(request, failures, {0});
    epcsaft::regression::ObservationEvaluation evaluation;
    CHECK(evaluator.evaluate({0}, true, evaluation));
    for (double l : {1.0, 2.0}) {
        CHECK(!evaluator.evaluate({l}, true, evaluation));
        CHECK(failures.failures.back().message.find("invalid l_ij for pair 0/1") != std::string::npos);
    }
    CHECK(evaluator.evaluate({0.99}, true, evaluation));
    // 5. Law-owned constants are unconsumed; one of value or law per quantity; declared units.
    refused("refuse/kij-under-law", [&] { (void)epcsaft::HelmholtzModel(parameters, {{ParameterFamily::Kij, {1, 2}}}); },
            "unconsumed law-owned coordinate");
    refused("refuse/rule-volume", [&] { (void)epcsaft::HelmholtzModel(parameters, {{ParameterFamily::AssociationVolume, {3, 12}}}); },
            "unconsumed law-owned coordinate");
    const auto document_with = [](const std::function<void(std::vector<ParameterEntry>&)>& edit) {
        auto document = binary_document(false);
        edit(document.entries);
        return [document] { (void)epcsaft::build_parameters(document); };
    };
    refused("refuse/value-and-law", document_with([](auto& e) {
        add_law(e, "k", "k_ij", 0, 0, 1, T_R, {0.01, NAN_TERM, NAN_TERM, NAN_TERM, NAN_TERM});
        e.push_back(entry("k-value", "k_ij", {1, 0}, 0.01, "dimensionless")); }), "duplicate");
    refused("refuse/large-power", document_with([](auto& e) {
        add_law(e, "k", "k_ij", 0, 0, 1, T_R, {0.01, NAN_TERM, NAN_TERM, NAN_TERM, NAN_TERM});
        e.back().index[1] = 4294967296ULL; }), "invalid temperature law term");
    refused("refuse/coefficient-unit", document_with([](auto& e) {
        add_law(e, "k", "k_ij", 0, 0, 1, T_R, {0.01, NAN_TERM, NAN_TERM, NAN_TERM, NAN_TERM});
        e.push_back(entry("k/a1", "temperature_law_coefficient", {0, 1}, 1e-4, "dimensionless")); }), "expected 1 / kelvin");
    refused("refuse/shared-coefficient-identity", document_with([](auto& e) {
        add_law(e, "shared", "k_ij", 0, 0, 1, T_R, {0.03, NAN_TERM, NAN_TERM, NAN_TERM, NAN_TERM});
        e.push_back(entry("l", "l_ij_temperature_law", {1, 0, 1}, T_R, "kelvin"));
        e.push_back(entry("shared/a0", "temperature_law_coefficient", {1, 0}, 0.01, "dimensionless")); }),
        "repeated temperature law coefficient shared/a0");
}

}  // namespace properties_checks
