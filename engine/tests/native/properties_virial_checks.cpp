#include "properties_checks_shared.hpp"
#include "fixtures/hong_pathway_weight.hpp"

namespace properties_checks {
namespace {
using namespace epcsaft;
using recording_support::field;
using recording_support::fields;
using recording_support::observe;
using recording_support::compare;
using recording_support::Rule;
using Family = ParameterFamily;
using Status = VirialParameterStatus;
constexpr double T = 300.0;

// With B and C fixed, extrapolate (Z-1-B rho-C rho²)/rho³ linearly to vacuum.
// Three fits leave quadratic error, estimated from the last refinement. Propagate
// the rounding of the near-unit Z through both subtraction and extrapolation.
void fourth_check(const std::string& name, const HelmholtzModel& model, const std::vector<double>& x,
    const VirialCoefficients& v, double rho) {
    double previous = 0.0, fit = 0.0, change = 0.0, floor = 0.0;
    for (int level = 0; level <= 3; ++level, rho /= 2.0) {
        const double z = model.state(T, rho, x).compressibility_factor;
        const double estimate = ((z - 1.0) / rho - v.second - rho * v.third) / (rho * rho);
        if (level) {
            const double next = 2.0 * estimate - previous;
            change = std::abs(next - fit);
            fit = next;
            floor = (2.0 + 1.0 / 8.0) * std::numeric_limits<double>::epsilon() / (rho * rho * rho);
            observe(name + "/fit/" + std::to_string(level), "D", "m9/mol3", fit, v.fourth, "linear extrapolation",
                fields({field("rho", rho), field("Z", z), field("B", v.second), field("C", v.third), field("floor", floor)}));
        }
        previous = estimate;
    }
    compare(name + "/D", "D", "m9/mol3", *v.fourth, fit, Rule::Absolute, change + floor, 0.0, "last refinement and Z rounding");
}

void regular(const std::string& name, const Parameters& p, const std::vector<double>& x,
    const std::vector<ActiveParameter>& active, double rho) {
    const HelmholtzModel model(p, active);
    const auto v = model.virial_coefficients(T, x, true, true);
    const auto legacy = model.virial_coefficients(T, x);
    CHECK(v.second == legacy.second && v.third == legacy.third && v.fourth && v.parameter_columns.size() == active.size());
    fourth_check(name, model, x, v, rho);
    for (std::size_t i = 0; i < active.size(); ++i) {
        const auto& column = v.parameter_columns[i];
        CHECK(column.status == Status::Available && column.second && column.third);
        const auto& coordinate = active[i];
        const auto at = [&](double step) {
            auto shifted = p;
            for (auto slot : coordinate.indices) detail::family_values(shifted, coordinate.family).first[slot] += step;
            return HelmholtzModel(shifted).virial_coefficients(T, x);
        };
        double h = 0.001 * std::abs(model.active_parameter_values()[i]);
        std::array<double, 2> previous{};
        for (int level = 0; level < 3; ++level, h /= 2.0) {
            const auto plus = at(h), minus = at(-h);
            for (int k : {0, 1}) {
                const double exact = k ? *column.third : *column.second;
                const double a = k ? plus.third : plus.second, b = k ? minus.third : minus.second;
                const auto id = name + "/" + std::to_string(i) + (k ? "/C/" : "/B/") + std::to_string(level);
                // The last change is three times the leading centered error.
                // Use the whole change to include higher terms and the normalized arithmetic floor.
                const double tau = std::abs(((a - b) / (2 * h) - previous[k]) / exact);
                const auto d = core::difference_check(id, exact, a, b, 1e-12 * std::abs(a), 1e-12 * std::abs(b), h, tau, 1.0);
                const auto inputs = fields({field("h", h), field("plus", a), field("minus", b), field("roundoff", d.roundoff)});
                const auto unit = k ? "m6/mol2 per native unit" : "m3/mol per native unit";
                if (level < 2) observe(id, "derivative", unit, exact, d.difference, "central difference", inputs);
                else compare(id, "derivative", unit, exact, d.difference, Rule::Absolute,
                    tau * std::abs(exact) + d.roundoff, 0.0, "central difference", inputs);
                previous[k] = d.difference;
            }
        }
    }
}
}  // namespace

void virial() {
    const auto ethane = properties_support::ethane();
    auto sphere = ethane;
    sphere.segment_count[0] = 1.0;
    sphere.dispersion_energy_over_k[0] = 0.0;
    const double volume = PI / 6.0 * NUMBER_DENSITY_PER_ANGSTROM3 * std::pow(0.88 * sphere.sigma_constant[0], 3);
    compare("sphere/D", "D", "m9/mol3", *HelmholtzModel(sphere).virial_coefficients(T, {1.0}, true).fourth,
        18 * volume * volume * volume, Rule::SymmetricClose, 0, 1e-10, "Carnahan-Starling");
    const ActiveParameter sigma{Family::SigmaConstant, {0}}, m{Family::SegmentCount, {0}}, energy{Family::DispersionEnergyOverK, {0}};
    regular("ethane", ethane, {1.0}, {sigma, m, energy}, 80.0);
    const auto pure = HelmholtzModel(ethane, {sigma}).virial_coefficients(T, {1.0}, false, true);
    compare("scaling/B", "B_sigma", "m3/mol/A", *pure.parameter_columns[0].second, 3 * pure.second / ethane.sigma_constant[0],
        Rule::SymmetricClose, 0, 1e-10, "diameter scaling");
    compare("scaling/C", "C_sigma", "m6/mol2/A", *pure.parameter_columns[0].third, 6 * pure.third / ethane.sigma_constant[0],
        Rule::SymmetricClose, 0, 1e-10, "diameter scaling");
    regular("association", properties_support::associating_binary(), {0.25, 0.75},
        {{Family::AssociationEnergyOverK, {3, 12}}, {Family::AssociationVolume, {3, 12}}, {Family::Kij, {1, 2}}}, 0.4);
    auto polar = ethane;
    polar.dipole_moment_debye = {2.0};
    polar.dipole_count = {1.0};
    regular("dipole", polar, {1.0}, {m, energy}, 24.0);
    auto quad = ethane;
    quad.quadrupole_moment_debye_angstrom = {4.0};
    quad.quadrupole_count = {1.0};
    regular("quadrupole", quad, {1.0}, {sigma}, 24.0);

    const auto blend = hong_pathway_weight::hong(hong_pathway_weight::Form::Blend, {1.7, 0.0, -1.5});
    const auto face = HelmholtzModel(blend, {{Family::PathwayWeight, {1}}, {Family::SigmaConstant, {1}}})
        .virial_coefficients(T, {0.0, 1.0, 0.0}, false, true);
    CHECK(face.parameter_columns[0].status == Status::UndefinedLoading && face.parameter_columns[1].status == Status::Available);

    polar.segment_count[0] = 2.0;
    polar.dispersion_energy_over_k[0] = T;
    auto binary = properties_support::neutral_binary();
    binary.dispersion_energy_over_k[0] = 0.0;
    for (bool cap : {true, false}) {
        auto p = cap ? polar : binary;
        const std::vector<double> x = cap ? std::vector<double>{1.0} : std::vector<double>{0.5, 0.5};
        const auto v = HelmholtzModel(p, {cap ? m : energy, sigma}).virial_coefficients(T, x, true, true);
        const auto& affected = v.parameter_columns[0];
        CHECK(affected.status == (cap ? Status::DipolarChainCap : Status::UnlikeEnergyRoot));
        CHECK(!affected.second && !affected.third && v.parameter_columns[1].status == Status::Available);
        const auto plain = HelmholtzModel(p, {sigma}).virial_coefficients(T, x, true, true);
        CHECK(v.second == plain.second && v.third == plain.third && v.fourth == plain.fourth);
        CHECK(v.parameter_columns[1].second == plain.parameter_columns[0].second && v.parameter_columns[1].third == plain.parameter_columns[0].third);
        auto& value = cap ? p.segment_count[0] : p.dispersion_energy_over_k[0];
        const double center = value;
        std::array<double, 3> slopes{};
        std::size_t level = 0;
        for (double h : {1e-4, 2.5e-5, 6.25e-6}) {
            value = center + h;
            const double right = (HelmholtzModel(p).virial_coefficients(T, x).second - v.second) / h;
            value = center - h;
            const double left = cap ? (v.second - HelmholtzModel(p).virial_coefficients(T, x).second) / h : 0.0;
            slopes[level] = right - left;
            observe((cap ? "cap/" : "root/") + std::to_string(level++), "B slope", cap ? "m3/mol" : "m3/mol/K", right,
                cap ? std::optional<double>(left) : std::nullopt, "one sided", fields({field("h", h)}));
        }
        if (cap) {
            // A first-order one-sided error falls fourfold. Resolve the jump above the last change.
            CHECK(std::isfinite(slopes[2]) && std::abs(slopes[2]) > std::abs(slopes[2] - slopes[1]));
        } else {
            // A square-root term doubles the slope at each refinement. The regular
            // O(1) part gives an O(sqrt(h)) ratio error, halving on refinement.
            const double coarse = slopes[1] / slopes[0], fine = slopes[2] / slopes[1];
            compare("root/growth", "slope ratio", "1", fine, 2.0, Rule::Absolute,
                2.0 * std::abs(fine - coarse), 0.0, "successive quotient refinement");
        }
    }
}
}  // namespace properties_checks
