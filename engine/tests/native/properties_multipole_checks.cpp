#include "properties_checks_shared.hpp"
#include "properties/helmholtz_tape.hpp"
#include "regression/coordinates.hpp"
#include "equilibrium/problem.hpp"
#include "one_component_two_density_inputs.hpp"

namespace properties_checks {
namespace {
using namespace epcsaft;
using recording_support::compare;
using recording_support::refusal;
using recording_support::Rule;
using Vector = std::vector<double>;
using F = ParameterFamily;
using Order = DerivativeOrder;
constexpr double T = 330, rho = 8000;
const Vector binary{0.2, 0.8};

Parameters fixture(bool ternary = false) {
    auto p = properties_support::parameters(ternary ? 3 : 2);
    p.polar_family = PolarFamily::DipoleQuadrupole;
    p.molar_mass_kg_per_mol.assign(p.component_count(), .04);
    p.segment_count = {1.25, 1.75};
    p.sigma_constant = {3.2, 3.9};
    p.dispersion_energy_over_k = {220, 270};
    p.dipole_moment_debye = {1.5, 0};
    p.quadrupole_moment_debye_angstrom = {0, 3.1};
    p.dipole_count = {1, 0};
    p.quadrupole_count = {0, 1};
    if (ternary) {
        p.segment_count.push_back(1);
        p.sigma_constant.push_back(3.5);
        p.dispersion_energy_over_k.push_back(300);
        p.dipole_moment_debye.push_back(1);
        p.quadrupole_moment_debye_angstrom.push_back(2);
        p.dipole_count.push_back(1);
        p.quadrupole_count.push_back(1);
    }
    return p;
}

MultipoleTerms<double> terms(const Parameters& p, const Vector& x, double t = T, double density = rho) {
    const auto geometry = detail::admitted_segment_geometry(t, p);
    return multipole_helmholtz(t, density * NUMBER_DENSITY_PER_ANGSTROM3,
        packing_fraction_from_geometry(density, x, p, geometry.diameter), x, p, geometry.sigma);
}

void reference(const std::string& id, double value, double expected, const char* unit = "1") {
    compare(id, "multipole", unit, value, expected, Rule::SymmetricClose, 0, 1e-10, "#466 matched arithmetic");
}

void legacy() {
    const auto acetone = pure_saturation_checks::acetone();
    auto benzene = properties_support::parameters(1);
    benzene.segment_count = {2.2463};
    benzene.sigma_constant = {3.7852};
    benzene.dispersion_energy_over_k = {296.24};
    benzene.quadrupole_moment_debye_angstrom = {5.5907};
    benzene.quadrupole_count = {1};
    // Pre-extraction Engine bits. The independent teqp/Clapeyron rows differ at rounding precision.
    const auto dd = terms(acetone, {1}, 300, 13300).dd.value, qq = terms(benzene, {1}, 400, 9000).qq.value;
    CHECK(core::bitwise_equal(dd, -1.0058669706645278));
    CHECK(core::bitwise_equal(qq, -0.12881001685751114));
    reference("acetone/DD", dd, -1.0058669706645276);
    reference("benzene/QQ", qq, -0.12881001685751126);
    benzene.quadrupole_count.clear();
    benzene.quadrupole_moment_debye_angstrom.clear();
    const auto none = residual_helmholtz(400., 9000., {1.}, benzene, benzene.sigma_constant,
        segment_diameter(400., benzene, benzene.sigma_constant), {}, {});
    CHECK(none.dipolar == 0 && core::bitwise_equal(none.hard_chain + none.dispersion, -3.3724984381849241));
}

void identities(const std::string& id, const HelmholtzModel& model, const Vector& x, double density) {
    const auto state = model.state(T, density, x);
    const auto energy = model.evaluate(T, 1/density, x, Order::Hessian);
    double euler = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        euler += x[i] * state.residual_chemical_potential_over_rt[i].value();
        for (std::size_t j = 0; j < i; ++j) {
            const auto width = energy.gradient.size();
            reference(id + "/Maxwell/" + std::to_string(i) + std::to_string(j),
                energy.hessian[(2+i)*width+2+j], energy.hessian[(2+j)*width+2+i]);
        }
    }
    reference(id + "/Euler", euler, state.residual_helmholtz + state.compressibility_factor - 1);
    Taylor<1> radial(density);
    radial.c[1] = density;
    const auto& p = model.parameters();
    const auto geometry = detail::admitted_segment_geometry(T, p);
    const auto terms = residual_helmholtz(T, radial, x, p, geometry.sigma, geometry.diameter, {}, {});
    const auto a = extensive_residual_helmholtz(1., terms, Taylor<1>(0), Taylor<1>(0), p);
    reference(id + "/Z", state.compressibility_factor - 1, a.c[1]);
    if (density != 100) return; // The dilute rows share the stable vapor branch.
    const Vector dx = x.size() == 2 ? Vector{1,-1} : Vector{1,-.25,-.75};
    const auto batch = model.pressure_actions(T, state.pressure, x, DensityBranch::Vapor,
        {PropertyObservable::LogFugacityCoefficient}, {{0,0,dx,{}}}, density);
    CHECK(batch.results.size() == x.size());
    double sum = 0, scale = 0;
    for (const auto& row : batch.results) {
        const double term = x[row.component.value()] * row.action.value();
        sum += term;
        scale += std::abs(term);
    }
    CHECK(std::isfinite(scale) && scale > 0);
    compare(id + "/Gibbs-Duhem", "sum x dln(phi)", "1", sum, 0., Rule::Absolute, 1e-10*scale, 0,
        "fixed T,P balanced composition action");
}

void dq_rows() {
    // FeOs 0.10.1 DQ35, #466 Addendum 1 unit bridge. F at (mu,Q)
    // multipliers (1,1), (1/2,1/2), (2,1), (1,2), respectively.
    struct Row { double m; Vector x; double density, full, half, twice_d, twice_q; };
    const Row rows[] = {
        {1.25, binary, 100, -.00017541401779075431, -1.096718744435258e-5, -.0007008162646312566, -.0007015215478279366},
        {1.25, binary, 8000, -.015897633720265432, -.001072299945225214, -.05283522479977702, -.0583397658682029},
        {1.25, {.8,.2}, 100, -.0001752401593575791, -1.0965631486496259e-5, -.0006976535963067028, -.0007009282649031769},
        {1.25, {.8,.2}, 8000, -.012141077118070897, -.000894544119995675, -.030490293331035836, -.04788765362803566},
        {3, binary, 100, -6.292655279910253e-5, -3.93150071919323e-6, -.00025185520426532063, -.00025191827469596916},
        {3, binary, 8000, -.004897720099936746, -.0003067003620338074, -.019798723054939935, -.019240135937907882},
        {3, {.8,.2}, 100, -6.297512420907366e-5, -3.933410445539264e-6, -.00025249819982542946, -.00025195355134399364},
        {3, {.8,.2}, 8000, -.0048581840405355105, -.0003000324114866623, -.0204926239616995, -.019361657636393737},
        {1.25, {.2,.5,.3}, 100, -.0002872977402527798, -1.7985131467635648e-5, -.0011436137753185226, -.001147380380546415},
        {1.25, {.2,.5,.3}, 8000, -.025272214093059357, -.001863721940993091, -.06969569682563431, -.08717947660859086},
        {3, {.2,.5,.3}, 100, -.00017576486117688327, -1.0996477124092532e-5, -.0007012146271875521, -.0007020530996854799},
        {3, {.2,.5,.3}, 8000, -.016664813318675014, -.0011810540422088442, -.05135830156076209, -.056753274489459236},
    };
    for (const auto& row : rows) {
        const auto& x = row.x;
        const double density = row.density, m = row.m, full = row.full;
        auto input = fixture(x.size() == 3);
        input.segment_count[0] = m;
        const std::string id = "A4/" + std::to_string(x.size()) + "/" + std::to_string(m) + "/"
            + std::to_string(x[0]) + "/" + std::to_string(int(density));
        const auto a = terms(input, x, T, density);
        // Halving both moments divides A2 by 16 and A3 by 64.
        const double ratio = 16*row.half/full, t = (1-ratio)/(1-ratio/4);
        reference(id + "/A2", a.dq.a2, full*(1-t));
        reference(id + "/A3", a.dq.a3, t*full*(1-t));
        reference(id + "/F", a.dq.value, full);
        const HelmholtzModel model(input);
        reference(id + "/sum", model.state(T, density, x).dipolar, a.total());
        const auto residual = [&](bool d, bool q) {
            auto p = input;
            if (!d) p.dipole_count.assign(x.size(), 0);
            if (!q) p.quadrupole_count.assign(x.size(), 0);
            return HelmholtzModel(p).state(T, density, x).residual_helmholtz;
        };
        reference(id + "/isolated", residual(true,true) - residual(true,false) - residual(false,true) + residual(false,false), full);
        for (bool d : {true, false}) {
            auto counted = input, doubled = input;
            for (auto& count : d ? counted.dipole_count : counted.quadrupole_count) count *= 4;
            for (auto& moment : d ? doubled.dipole_moment_debye : doubled.quadrupole_moment_debye_angstrom) moment *= 2;
            const auto perturbed = terms(doubled, x, T, density);
            const std::string role = id + (d ? "/DDQ" : "/DQQ");
            reference(role, perturbed.dq.value, d ? row.twice_d : row.twice_q);
            const auto by_count = terms(counted, x, T, density);
            reference(role + "/count", by_count.dq.value, perturbed.dq.value);
            reference(role + "/total", by_count.total(), perturbed.total());
        }
        auto permuted = input;
        for (auto* v : {&permuted.segment_count, &permuted.sigma_constant, &permuted.dispersion_energy_over_k,
            &permuted.dipole_count, &permuted.quadrupole_count, &permuted.dipole_moment_debye,
            &permuted.quadrupole_moment_debye_angstrom}) std::swap(v->front(), v->back());
        reference(id + "/permuted", terms(permuted, Vector(x.rbegin(), x.rend()), T, density).total(), a.total());
        identities(id, model, x, density);
    }
    auto pure = properties_support::parameters(1);
    pure.polar_family = PolarFamily::DipoleQuadrupole;
    pure.molar_mass_kg_per_mol = {.04};
    pure.segment_count = {1};
    pure.sigma_constant = {3.5};
    pure.dispersion_energy_over_k = {300};
    pure.dipole_count = pure.quadrupole_count = pure.dipole_moment_debye = {1};
    pure.quadrupole_moment_debye_angstrom = {2};
    const auto virials = [&](double d, double q) {
        pure.dipole_count = {d};
        pure.quadrupole_count = {q};
        return HelmholtzModel(pure).virial_coefficients(300, {1});
    };
    const auto both = virials(1, 1), dd = virials(1, 0), qq = virials(0, 1), none = virials(0, 0);
    reference("pure/B2", both.second - dd.second - qq.second + none.second, -4.02614177779e-6, "m3/mol");
    reference("pure/B3", both.third - dd.third - qq.third + none.third, 1.76840842702e-10, "m6/mol2");
}

void faces() {
    auto p = fixture(true);
    const HelmholtzModel model(p);
    const Vector inside{0.2, 0.5, 0.3};
    const auto warm = model.evaluate(T, 1 / rho, inside, Order::Hessian);
    for (std::size_t host : {0, 1}) {
        Vector face(3);
        face[host] = 1;
        const auto center = model.state(T, rho, face);
        const auto fresh = HelmholtzModel(p).state(T, rho, face);
        const auto& mu = center.residual_chemical_potential_over_rt;
        for (std::size_t i = 0; i < face.size(); ++i)
            CHECK(core::bitwise_equal(mu[i].value(), fresh.residual_chemical_potential_over_rt[i].value()));
        for (auto order : {Order::Gradient, Order::Hessian, Order::FixedParameterHessian})
            CHECK(refusal([&] { model.evaluate(T, 1/rho, face, order); }).find("multiple entering carriers") != std::string::npos);
        const Vector both = host ? Vector{.5,-1,.5} : Vector{-1,.5,.5};
        if (host == 0) {
            const auto slope = [&](double h) {
                const auto value = model.evaluate(T, 1/rho, {1-h,h/2,h/2}, Order::Value).value;
                return (value - center.residual_helmholtz) / h;
            };
            const double coarse = 2*slope(5e-5) - slope(1e-4), fine = 2*slope(2.5e-5) - slope(5e-5);
            const double separate = (mu[1].value() + mu[2].value())/2 - mu[0].value();
            CHECK(std::isfinite(fine) && std::abs(fine-separate) > 2*std::abs(coarse-fine));
            recording_support::observe("face/joint", "joint slope", "1", fine, separate,
                "one-sided Richardson versus mean of individual insertions");
        }
        const auto transverse = model.density_actions(T, rho, face, {PropertyObservable::Pressure}, {{0,0,both,{}}});
        CHECK(transverse.results.front().status == PropertyActionStatus::SupportChange && !transverse.results.front().action);
        const Vector dt{1,0,0,0,0}, mixed{0,0,both[0],both[1],both[2]};
        const auto rejected = model.residual_energy_action(T, 1/rho, face, {mixed,dt,dt});
        CHECK(rejected.status == PropertyActionStatus::SupportChange && !rejected.action);
        const auto again = model.evaluate(T, 1 / rho, inside, Order::Hessian);
        CHECK(core::bitwise_equal(again.hessian, warm.hessian));
        for (std::size_t enter : {1 - host, std::size_t(2)}) {
            Vector dx(3);
            dx[host] = -1;
            dx[enter] = 1;
            const auto v = model.virial_coefficient_actions(T, face, 0, dx);
            const std::string id = "face/" + std::to_string(host) + "/" + std::to_string(enter);
            const double ftt = model.evaluate(T, 1/rho, face, Order::PhaseHessian).hessian[0];
            const auto slopes = [&](double h) {
                Vector x = face;
                x[host] -= h;
                x[enter] += h;
                const auto a = model.evaluate(T, 1 / rho, x, Order::PhaseHessian);
                const auto b = model.virial_coefficients(T, x);
                return Vector{(a.value - center.residual_helmholtz) / h, (b.second - v.second) / h, (b.third - v.third) / h,
                    (model.state(T, rho, x).pressure - center.pressure) / h, (a.hessian[0] - ftt) / h};
            };
            const auto motion = model.density_actions(T, rho, face, {PropertyObservable::Pressure}, {{0, 0, dx, {}}});
            const Vector dn{0,0,dx[0],dx[1],dx[2]};
            const auto e3 = model.residual_energy_action(T, 1/rho, face, {dn,dt,dt});
            const Vector exact{mu[enter].value() - mu[host].value(), v.second_action, v.third_action,
                motion.results.front().action.value(), e3.action.value()};
            const auto a = slopes(1e-4), b = slopes(5e-5), c = slopes(2.5e-5);
            for (std::size_t k = 0; k < exact.size(); ++k) {
                const double coarse = 2 * b[k] - a[k], fine = 2 * c[k] - b[k];
                CHECK(std::abs(coarse - fine) < 1e-7 * std::abs(fine));
                compare(id + "/" + std::to_string(k), "insertion", k == 0 ? "1" : k == 1 ? "m3/mol" : k == 2 ? "m6/mol2" : k == 3 ? "Pa" : "1/K2",
                    exact[k], fine, Rule::SymmetricClose, 0, 1e-7, "one-sided Richardson");
            }
        }
    }
    const Vector host{1,0,0};
    const auto state = model.state(T, rho, host);
    const auto decomposition = model.log_fugacity_terms(T, rho, host);
    for (std::size_t i : {1,2}) {
        reference("face/log-phi/" + std::to_string(i), state.log_fugacity_coefficient->at(i).value(),
            decomposition.hard_chain[i].value() + decomposition.dispersion[i].value() + decomposition.dipolar[i].value()
                - decomposition.log_compressibility_factor);
        Vector dx{-1,0,0};
        dx[i] = 1;
        const auto action = model.density_actions(T, rho, host, {PropertyObservable::LogFugacityCoefficient}, {{0,0,dx,{}}});
        CHECK(action.results[i].action && action.results[0].action);
        CHECK(action.results[3-i].status == PropertyActionStatus::SupportChange && !action.results[3-i].action);
    }
    p.dipole_count[2] = p.quadrupole_count[2] = 0;
    auto neutral = p;
    neutral.dipole_count = neutral.quadrupole_count = Vector(3);
    const Vector inert{0, 0, 1};
    CHECK(HelmholtzModel(p).evaluate(T, 1 / rho, inert, Order::Gradient).gradient
        == HelmholtzModel(neutral).evaluate(T, 1 / rho, inert, Order::Gradient).gradient);
}
void modifiers() {
    auto gross = properties_support::parameters(2);
    gross.segment_count = {1.5131, 1.1504};
    gross.sigma_constant = {3.1869, 3.3848};
    gross.dispersion_energy_over_k = {163.33, 91.4};
    gross.quadrupole_count = {1, 1};
    gross.quadrupole_moment_debye_angstrom = {4.4, 1.43};
    gross.k_ij_qq_declared = {0, 1, 1, 0};
    gross.k_ij_qq = Vector(4);
    reference("CO2-N2/QQ", terms(gross, {.7,.3}, 240, 15000).qq.value, -.34307990637160435);
    auto p = fixture();
    p.quadrupole_count[0] = p.dipole_count[1] = 1;
    p.quadrupole_moment_debye_angstrom[0] = 2.3;
    p.dipole_moment_debye[1] = 0.9;
    const auto base = terms(p, binary);
    const auto isolate = [&](std::size_t i) {
        auto one = p;
        one.dipole_count[i] = one.quadrupole_count[i] = 0;
        return terms(one, binary);
    };
    const auto first = isolate(1), last = isolate(0);
    const std::vector<ActiveParameter> active{{F::KijQQ, {1, 2}}, {F::KijMuQ, {1, 2}}};
    CHECK(refusal([&] { (void)HelmholtzModel(p, active); }).find("undeclared polar pair") != std::string::npos);
    const auto identity = p.form_identity();
    p.k_ij_qq_declared = p.k_ij_mu_q_declared = {0, 1, 1, 0};
    p.k_ij_qq = p.k_ij_mu_q = Vector(4);
    CHECK(p.form_identity() != identity);
    p.temperature_law_reference_k = {300};
    p.temperature_law_term_law = {0, 0};
    p.temperature_law_term_power = {0, 1};
    p.temperature_law_coefficient = {0.1, -0.001};
    p.temperature_law_slot = {{int(TemperatureLaw::Kij), 1, 0}};
    const HelmholtzModel zero(p, active);
    CHECK(zero.active_parameter_values() == Vector({0, 0}));
    CHECK(terms(p, binary).total() == base.total());
    CHECK(refusal([&] { (void)HelmholtzModel(p, {{F::Kij, {1, 2}}}); }).find("law-owned") != std::string::npos);
    regression::CoordinateSet coordinates;
    for (const auto& a : active) {
        regression::Coordinate c;
        c.targets.push_back({a.family, a.indices});
        c.scale = 0.04;
        coordinates.coordinates.push_back(c);
    }
    const auto mapped = coordinates.apply(p, Vector{2, -1});
    CHECK(mapped.k_ij_qq == Vector({0, .08, .08, 0}) && mapped.k_ij_mu_q == Vector({0, -.04, -.04, 0}));
    CHECK(HelmholtzModel(mapped, active).active_parameter_values() == Vector({.08, -.04}));
    CHECK(mapped.k_ij == p.k_ij && mapped.form_identity() == p.form_identity());
    const auto self = terms(coordinates.apply(p, Vector{25, 25}), binary);
    reference("QQ/self", self.qq.a2, first.qq.a2 + last.qq.a2);
    reference("DQ/self", self.dq.a2, first.dq.a2 + last.dq.a2);
    const std::vector<PropertyObservable> observables{PropertyObservable::Pressure, PropertyObservable::LogFugacityCoefficient};
    for (const auto& a : active) {
        const std::vector<DensityActionDirection> motion{{0, 0, Vector(2), {{a.family, a.indices, .04}}}};
        const auto batch = zero.density_actions(T, 1000, binary, observables, motion);
        CHECK(batch.results.size() == 3);
        for (std::size_t i = 0; i < batch.results.size(); ++i) {
            const auto value = [&](double h) {
                const auto shifted = coordinates.apply(p, a.family == F::KijQQ ? Vector{h, 0} : Vector{0, h});
                const auto state = HelmholtzModel(shifted).state(T, 1000, binary);
                return i ? state.log_fugacity_coefficient->at(i - 1).value() : state.pressure;
            };
            ladder(std::string(a.family == F::KijQQ ? "QQ/" : "DQ/") + "property/" + std::to_string(i),
                i ? "1" : "Pa", batch.results[i].action.value(), {.1, .05, .025}, value, "");
        }
    }
    for (int sign : {-1, 0, 1}) {
        const auto trial = coordinates.apply(p, Vector{2. * sign, -1. * sign});
        const auto a = terms(trial, binary);
        const HelmholtzModel model(trial, active);
        const auto exact = model.evaluate(T, 1 / rho, binary, Order::Gradient);
        CHECK(a.dd.value == base.dd.value && a.dq.a3 == base.dq.a3 && a.qq.a3 == base.qq.a3);
        for (bool dq : {false, true}) {
            const auto& f = dq ? a.dq : a.qq;
            const double B = dq ? base.dq.a2 - self.dq.a2 : base.qq.a2 - self.qq.a2;
            const double expected = -B * f.a2 * (f.a2 - 2 * f.a3) / std::pow(f.a2 - f.a3, 2);
            reference(std::string(dq ? "DQ/" : "QQ/") + std::to_string(sign), exact.gradient[4 + dq], expected);
        }
    }
    auto invalid = p;
    invalid.k_ij_qq_declared[2] = 0;
    CHECK(refusal([&] { (void)HelmholtzModel(invalid); }).find("k_ij_qq") != std::string::npos);
    invalid = p;
    invalid.quadrupole_count[1] = 0;
    CHECK(refusal([&] { (void)HelmholtzModel(invalid); }).find("k_ij_qq") != std::string::npos);
    invalid = p;
    invalid.dipole_count = {0, 0};
    CHECK(refusal([&] { (void)HelmholtzModel(invalid); }).find("k_ij_mu_q") != std::string::npos);
    invalid = p;
    invalid.charge_number[0] = 1;
    CHECK(refusal([&] { (void)HelmholtzModel(invalid); }).find("neutral") != std::string::npos);
}

void caps() {
    auto p = fixture();
    p.segment_count = {3, 1};
    p.dipole_count[1] = p.dipole_moment_debye[1] = 1;
    const std::vector<ActiveParameter> m{{F::SegmentCount, {0}}};
    const auto dd = terms(p, binary).dd;
    // Gross & Vrabec 2006. At vacuum the unlike J2 uses sqrt(3), the 11 term uses 2.
    const auto pair = [&](double length, int i, int j) {
        const auto& e = p.dispersion_energy_over_k;
        const double f = (length - 1) / length, g = f * (length - 2) / length;
        const double j2 = .3043504 + .9534641*f - 1.1610080*g
            + (.2187939 - .5873164*f + 3.4869576*g) * std::sqrt(e[i] * e[j]) / T;
        const double size = (p.sigma_constant[i] + p.sigma_constant[j]) / 2;
        return -PI * NUMBER_DENSITY_PER_ANGSTROM3 * binary[i] * binary[j] * j2 / std::pow(size, 3)
            * std::pow(p.dipole_moment_debye[i] * p.dipole_moment_debye[j] * DEBYE_SQUARED_J_ANGSTROM3
                / BOLTZMANN_J_PER_K / T, 2) / (p.segment_count[i] * p.segment_count[j]);
    };
    p.quadrupole_count[1] = 0;
    const auto polar = HelmholtzModel(p).virial_coefficients(T, binary);
    auto none = p;
    none.dipole_count = {0, 0};
    reference("DD/mixed", polar.second - HelmholtzModel(none).virial_coefficients(T, binary).second,
        pair(2, 0, 0) + 2 * pair(std::sqrt(3.), 0, 1) + pair(1, 1, 1), "m3/mol");
    // Finite-density pre-extraction result also includes the mixed 112 triplet capped at two.
    CHECK(core::bitwise_equal(dd.value, -0.045184416098385576));
    auto strict = p;
    strict.dipole_chain_policy = DipoleChainPolicy::RequireAtMostTwo;
    CHECK(refusal([&] { (void)HelmholtzModel(strict, m); }).find("at most two") != std::string::npos);
    regression::Coordinate length;
    length.targets.push_back({m.front().family, m.front().indices});
    length.scale = 1;
    regression::CoordinateSet trial;
    trial.coordinates.push_back(length);
    strict.segment_count[0] = 1.8;
    CHECK(refusal([&] { trial.apply(strict, {2.1}); }).find("at most two") != std::string::npos);
    strict.segment_count[0] = 3;
    strict.dipole_count[0] = 0;
    strict.quadrupole_count[0] = strict.quadrupole_moment_debye_angstrom[0] = 1;
    CHECK(std::isfinite(HelmholtzModel(strict, m).evaluate(T, 1 / rho, binary, Order::Gradient).gradient.back()));
    for (int kind : {0, 1, 2, 3}) {
        auto input = kind < 2 ? p : fixture();
        const std::size_t i = kind == 3 ? 1 : 0;
        input.segment_count[i] = kind == 0 ? 4 : kind == 1 ? 8 : 2;
        const std::vector<ActiveParameter> column{{F::SegmentCount, {i}}};
        const HelmholtzModel model(input, column);
        const auto center = model.evaluate(T, 1 / rho, binary, Order::FixedParameterHessian);
        const auto cause = refusal([&] { model.evaluate(T, 1 / rho, binary, Order::Gradient); });
        CHECK(cause.find(kind == 0 ? "DD chain cap at pair" : kind == 1 ? "DD chain cap at triplet" :
            "DQ chain cap at carrier") != std::string::npos);
        CHECK(model.virial_coefficients(T, binary, false, true).parameter_columns[0].status == VirialParameterStatus::DipolarChainCap);
        const auto side = [&](double shift) {
            auto shifted = input;
            shifted.segment_count[i] += shift;
            return HelmholtzModel(shifted, column).evaluate(T, 1 / rho, binary, Order::Gradient);
        };
        const auto jump = [&](double h) { return (side(h).value - 2 * center.value + side(-h).value) / h; };
        const double fine = jump(1e-5);
        CHECK(std::isfinite(fine) && std::abs(fine) > 2 * std::abs(fine - jump(2e-5)));
        for (double shift : {-.01, .01})
            ladder("cap/" + std::to_string(kind) + "/" + std::to_string(shift), "1", side(shift).gradient.back(),
                {1e-3, 5e-4, 2.5e-4}, [&](double h) { return side(shift + h).value; }, "");
    }
}

void cap_face() {
    auto p = fixture();
    p.segment_count[1] = 2;
    const Vector x{0,1};
    const HelmholtzModel model(p, {{F::SegmentCount,{1}}});
    const std::vector<DensityActionDirection> dm{{0,0,{0,0},{{F::SegmentCount,{1},1}}}};
    const auto batch = model.density_actions(T, 1000, x,
        {PropertyObservable::Pressure, PropertyObservable::LogFugacityCoefficient}, dm);
    const auto& result = batch.results.front();
    CHECK(batch.results.at(1).status == PropertyActionStatus::SupportChange && !batch.results[1].action);
    CHECK(batch.results.at(2).action);
    reference("face/mQ/pressure", result.value.value(), 1254408.128507, "Pa");
    const auto pressure = [&](double h) {
        auto trial = p;
        trial.segment_count[1] += h;
        return HelmholtzModel(trial).state(T, 1000, x).pressure;
    };
    reference("face/mQ/left", pressure(-1e-5), 1254422.057929, "Pa");
    reference("face/mQ/right", pressure(1e-5), 1254394.199035, "Pa");
    ladder("face/mQ/action", "Pa", result.action.value(), {4e-5,2e-5,1e-5}, pressure, "");
    const auto center = model.state(T, 1000, x);
    recording_support::observe("face/mQ/slope", "dP/drho", "Pa m3/mol", center.pressure_density_derivative, {},
        "fixed-density action center");
    const auto vapor = model.state(T, 100, x);
    CHECK(vapor.pressure_density_derivative > 0);
    CHECK(!vapor.log_fugacity_parameter_derivative.at(0) && vapor.log_fugacity_parameter_derivative.at(1));
    for (auto order : {Order::Hessian, Order::StateHessian})
        CHECK(refusal([&] { model.evaluate(T, .001, x, order); }).find("DQ chain cap at carrier 1") != std::string::npos);
}

void qq_poles() {
    auto p = properties_support::parameters(2);
    p.segment_count = {1,1};
    p.molar_mass_kg_per_mol = {.04,.04};
    p.sigma_constant = {3.5,3.5};
    p.dispersion_energy_over_k = {T,T};
    p.quadrupole_count = {1,1};
    p.quadrupole_moment_debye_angstrom.assign(2,
        std::sqrt(4 * T * BOLTZMANN_J_PER_K * std::pow(3.5,5) / DEBYE_SQUARED_J_ANGSTROM3));
    p.k_ij_qq_declared = {0,1,1,0};
    p.k_ij_qq = {0,1.92,1.92,0};
    const Vector x{.5,.5};
    const auto geometry = detail::admitted_segment_geometry(T, p);
    const double packing = packing_fraction_from_geometry(1., x, p, geometry.diameter);
    const auto gap = [&](double eta) {
        const auto a = terms(p, x, T, eta/packing).qq;
        return a.a2 - a.a3;
    };
    for (double eta : {.002,.05,.096,.19}) {
        const auto difference = gap(eta);
        recording_support::observe("QQ/pole/" + std::to_string(eta), "A2-A3", "1", difference, {}, "two-node interval");
        CHECK(std::isfinite(difference) && (eta == .05 ? difference > 0 : difference < 0));
    }
    DensityDiagnosticRequest request;
    request.nodes = {.002/packing, .19/packing};
    const auto scan = HelmholtzModel(p).density_diagnostics(T, 1e5, x, request);
    CHECK(scan.stop.find("QQ Pade pole") != std::string::npos && scan.pressure_roots.empty());
}

void poles() {
    for (double a : {0., 1.}) {
        const auto cause = refusal([&] { polar_pade("DQ", T, .01, binary, 1., 1., a, 100*a, true); });
        for (const char* text : {"DQ", "support=11", "T=", "rho_m=", "A_2=", "A_3=", "denominator="})
            CHECK(cause.find(text) != std::string::npos);
    }
    CHECK(polar_pade("DQ", T, .01, binary, 1., 1., 0., 1., true).value == 0);
    // An occupied trace whose weights underflow must diagnose a simultaneous
    // zero even on replay. An unresolved entrant leaves the host state intact.
    const HelmholtzModel replay(fixture());
    (void)replay.evaluate(T, 1/rho, binary, Order::Value);
    const auto cause = refusal([&] { replay.evaluate(T, 1/rho, {1e-200, 1}, Order::Value); });
    CHECK(cause.find("DD unresolved simultaneous zero") != std::string::npos);
    auto trace = fixture();
    trace.dipole_moment_debye[0] = 1e-200;
    // The review pressure is the upper end of the m_Q stencil. Verify
    // both it and the exact cap against the host without the trace dipole.
    for (double m : {2., 2.00001}) {
        trace.segment_count[1] = m;
        auto regular = trace;
        regular.dipole_count[0] = 0;
        const HelmholtzModel traced(trace);
        const auto host = traced.state(T, 100, {0,1}, true);
        const std::string id = "trace/" + std::to_string(m);
        reference(id + "/pressure", host.pressure, HelmholtzModel(regular).state(T, 100, {0,1}).pressure, "Pa");
        reference(id + "/state-pressure", traced.state_pressure(T, 100, {0,1}).value(), host.pressure, "Pa");
        if (m > 2) reference(id + "/review", host.pressure, 257584.693528, "Pa");
        CHECK(host.component_property_status[0] == PropertyActionStatus::SupportChange);
        CHECK(!host.residual_chemical_potential_over_rt[0] && host.residual_chemical_potential_over_rt[1]);
        CHECK(!host.log_fugacity_coefficient->at(0) && host.log_fugacity_coefficient->at(1));
        CHECK(!host.partial_molar_volume->at(0) && host.partial_molar_volume->at(1));
        const auto decomposition = traced.log_fugacity_terms(T, 100, {0,1});
        CHECK(!decomposition.dipolar[0] && decomposition.dipolar[1]);
    }
    auto pair = fixture();
    pair.k_ij_mu_q_declared = {0,1,1,0};
    pair.k_ij_mu_q = Vector(4);
    const auto unmodified = terms(pair, binary).dq;
    const double pole = 1 - unmodified.a3/unmodified.a2;
    const auto gap = [&](double k) {
        pair.k_ij_mu_q[1] = pair.k_ij_mu_q[2] = k;
        const auto term = terms(pair, binary).dq;
        return term.a2 - term.a3;
    };
    CHECK(gap(pole - .01) * gap(pole + .01) < 0);
    auto p = properties_support::parameters(1);
    p.polar_family = PolarFamily::DipoleQuadrupole;
    p.molar_mass_kg_per_mol.assign(p.component_count(), .04);
    p.segment_count = {2};
    p.sigma_constant = {3.5};
    p.dispersion_energy_over_k = {T};
    p.dipole_count = p.quadrupole_count = {1};
    const double factor = 2 * T * BOLTZMANN_J_PER_K / DEBYE_SQUARED_J_ANGSTROM3;
    p.dipole_moment_debye = {std::sqrt(6 * factor * std::pow(3.5, 3))};
    p.quadrupole_moment_debye_angstrom = {std::sqrt(2 * factor * std::pow(3.5, 5))};
    const auto geometry = detail::admitted_segment_geometry(T, p);
    const double packing = packing_fraction_from_geometry(1., {1.}, p, geometry.diameter);
    DensityDiagnosticRequest request;
    for (double eta : {.066, .067}) {
        request.nodes.push_back(eta / packing);
        const auto a = terms(p, {1}, T, request.nodes.back()).dq;
        compare("pole/" + std::to_string(eta), "1-A3/A2", "1", 1 - a.a3/a.a2, eta == .066 ? .001318 : -.014556,
            Rule::Absolute, 5e-7, 0, "#466 Addendum 1 printed digits");
    }
    const auto scan = HelmholtzModel(p).density_diagnostics(T, 1e5, {1}, request);
    CHECK(scan.stop.find("DQ Pade pole") != std::string::npos && scan.pressure_roots.empty());
}

void actions() {
    auto p = fixture(true);
    p.k_ij_qq = p.k_ij_mu_q = Vector(9);
    p.k_ij_qq_declared = {0,0,0, 0,0,1, 0,1,0};
    p.k_ij_mu_q_declared = {0,1,0, 1,0,0, 0,0,0};
    p.sigma_term_component = {1};
    p.sigma_term_amplitude = {.2};
    p.sigma_term_exponent = {-.003};
    const std::vector<ActiveParameter> active{{F::KijQQ, {5,7}}, {F::KijMuQ, {1,3}}, {F::SegmentCount, {0}},
        {F::SigmaConstant, {1}}, {F::DispersionEnergyOverK, {2}}};
    const Vector x{.2,.5,.3}, d{10, .05/rho, .02, -.05, .03, .03, -.04, .08, .1, -10};
    const auto energy = [&](int order, double h) {
        const Vector shift{h*d[5],h*d[6],h*d[7],h*d[8],h*d[9]};
        const HelmholtzModel model(p4_shifted_parameters(p, active, shift), active);
        const double t = T + d[0]*h, v = 1/rho + d[1]*h;
        const Vector n{x[0]+d[2]*h, x[1]+d[3]*h, x[2]+d[4]*h};
        if (order >= 3) return model.residual_energy_action(t, v, n, std::vector<Vector>(order, d)).action.value();
        const auto a = model.evaluate(t, v, n, Order::Hessian);
        if (order == 0) return a.value;
        if (order == 1) return std::inner_product(d.begin(), d.end(), a.gradient.begin(), 0.);
        double result = 0;
        for (std::size_t i = 0; i < d.size(); ++i) for (std::size_t j = 0; j < d.size(); ++j)
            result += d[i] * d[j] * a.hessian[i*d.size()+j];
        return result;
    };
    for (int k = 1; k <= 5; ++k) {
        const double exact = energy(k, 0);
        const auto diff = [&](double h) { return (energy(k-1, h) - energy(k-1, -h)) / (2*h); };
        const double a = diff(.01), b = diff(.005), c = diff(.0025), fine = (4*c-b)/3;
        CHECK(std::abs(fine - (4*b-a)/3) < 1e-7 * std::abs(fine));
        compare("DQ/E" + std::to_string(k), "energy action", "1", exact, fine, Rule::SymmetricClose,
            0, k == 5 ? 1e-5 : 1e-6, "centered Richardson of preceding order",
            recording_support::fields({recording_support::field("differences", Vector{a,b,c})}));
    }
    const HelmholtzModel model(p, active);
    Vector m(d.size()), pair(d.size());
    m[7] = pair[6] = 1;
    const auto mixed = model.residual_energy_action(T, 1/rho, x, {m,d,d,pair,d}).action.value();
    reference("mixed/E5", mixed, model.residual_energy_action(T, 1/rho, x, {pair,m,d,d,d}).action.value());
    Vector point{T, 1/rho, x[0], x[1], x[2], 0, 0, p.segment_count[0], p.sigma_constant[1], p.dispersion_energy_over_k[2]};
    auto tape = detail::HelmholtzTape::record(model, point, {}, {});
    for (double length : {1.8, 2.3, 1.9}) {
        point[7] = length;
        auto shifted = p;
        shifted.segment_count[0] = length;
        const auto cold = HelmholtzModel(shifted, active).evaluate(T, 1/rho, x, Order::Gradient);
        const auto& y = tape->forward_zero(point);
        CHECK(core::bitwise_equal(y[0], cold.value));
        Vector weights(y.size());
        weights[0] = 1;
        const auto gradient = tape->function.Reverse(1, weights);
        reference("replay/" + std::to_string(length), gradient[7], cold.gradient[7]);
    }
}
} // namespace
void multipole() {
    using Series = Taylor<2, WiderScalar>;
    Series support[] = {Series(0), Series(1)};
    support[0].c[1] = 1;
    CHECK(support[0] == 0.0 && support[1] > 0.0);
    const PolarGuard guard{"DD", std::nullopt};
    CHECK(guard.diagnostic(T, rho, support, support + 2, 1, 1).find(" support=01 ") != std::string::npos);
    legacy();
    dq_rows();
    faces();
    modifiers();
    caps();
    cap_face();
    qq_poles();
    actions();
    poles();
}
} // namespace properties_checks
