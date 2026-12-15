// #468 G2. Included beside the P4 centered action ladder.
namespace grouped {
using G = SegmentGroups;

Parameters model_input(G groups, std::size_t n = 1) {
    auto p = properties_support::parameters(n);
    p.segment_count.clear();
    p.sigma_constant.clear();
    p.dispersion_energy_over_k.clear();
    p.molar_mass_kg_per_mol.assign(n, .06);
    p.groups = std::make_shared<const G>(std::move(groups));
    return p;
}

Values observables(const HelmholtzModel& model, double density, const Values& x) {
    const auto s = model.state(300, density, x);
    Values out{s.hard_chain, s.dispersion, s.association, s.dipolar, s.residual_helmholtz, s.pressure};
    for (const auto& phi : s.log_fugacity_coefficient.value()) out.push_back(phi.value());
    const auto d = model.evaluate(300, 1 / density, x, DerivativeOrder::Hessian);
    out.insert(out.end(), d.gradient.begin(), d.gradient.end());
    out.insert(out.end(), d.hessian.begin(), d.hessian.end());
    CHECK(all_finite(out));
    return out;
}

void equivalent_rows() {
    auto p = properties_support::associating_binary();
    p.dipole_count = {1, 1};
    p.dipole_moment_debye = {.9, 1.2};
    p.l_ij[1] = p.l_ij[2] = .035;
    G g;
    for (std::size_t i = 0; i < 2; ++i) {
        g.rows.push_back({i, p.segment_count[i], p.sigma_constant[i], p.dispersion_energy_over_k[i], p.dipole_moment_debye[i]});
        g.bonds.push_back({i, i, p.segment_count[i] - 1});
    }
    g.site_rows = {0, 0, 1, 1};
    g.pairs[{0, 1}] = {p.k_ij[1], p.l_ij[1]};
    const Values x{.3, .7};
    const auto ordinary = observables(HelmholtzModel(p), 100, x);
    const auto active = HelmholtzModel(p, {{ParameterFamily::SegmentCount, {0}}}).evaluate(
        300, 1. / 100, x, DerivativeOrder::Gradient);
    CHECK(std::isfinite(active.gradient.back()) && active.gradient.back() != 0);
    p.k_ij[1] = p.k_ij[2] = p.l_ij[1] = p.l_ij[2] = 0;
    p.groups = std::make_shared<const G>(g);
    CHECK(core::bitwise_equal(ordinary, observables(HelmholtzModel(p), 100, x)));
    CHECK(recording_support::refusal([&] { HelmholtzModel m(p, {{ParameterFamily::SegmentCount, {0}}}); }).find("#475") != std::string::npos);

    for (double m : {3., 10000.}) {
        auto pure = properties_support::ethane();
        pure.segment_count = {m};
        // The long chain needs a dense state with positive pressure for ln phi.
        const double rho = m == 3. ? 1200. / (m * m) : 4.;
        const auto expected = observables(HelmholtzModel(pure), rho, {1.});
        G split;
        split.rows.assign(2, {0, m / 2, pure.sigma_constant[0], pure.dispersion_energy_over_k[0]});
        split.bonds = {{0, 0, (m - 1) / 4}, {0, 1, (m - 1) / 2}, {1, 1, (m - 1) / 4}};
        const auto actual = observables(HelmholtzModel(model_input(split)), rho, {1.});
        for (std::size_t i = 0; i < actual.size(); ++i)
            CHECK(std::abs(actual[i] - expected[i]) <= std::max(i < 5 ? 1e-12 / (300 * GAS_CONSTANT_J_PER_MOL_K) : 0.,
                1e-13 * std::max(std::abs(actual[i]), std::abs(expected[i]))));
    }
    auto ethane = properties_support::ethane();
    CHECK(superancillary_densities(HelmholtzModel(ethane), 200));
    G single;
    single.rows = {{0, ethane.segment_count[0], ethane.sigma_constant[0], ethane.dispersion_energy_over_k[0]}};
    single.bonds = {{0, 0, ethane.segment_count[0] - 1}};
    ethane.groups = std::make_shared<const G>(single);
    CHECK(!superancillary_densities(HelmholtzModel(ethane), 200));
}

G alcohol(bool propane = false) {
    G g;
    if (propane) {
        g.rows = {{0, 2 * .77247, 3.6937, 181.49}, {0, .7912, 3.0207, 157.23}};
        g.bonds = {{0, 1, 2}};
    } else {
        g.rows = {{0, .77247, 3.6937, 181.49}, {0, 2 * .7912, 3.0207, 157.23}, {0, 1.0231, 2.7702, 334.29}};
        g.bonds = {{0, 1, 1}, {1, 1, 1}, {1, 2, 1}};
    }
    return g;
}

void pressure_sentinels() {
    // FeOs af84e3f9, gc_pcsaft/eos/{hard_chain,dispersion}.rs. Isolate the bond by subtraction.
    for (bool propane : {true, false}) {
        auto g = alcohol(propane);
        const auto pressure = [&] {
            const HelmholtzModel model(model_input(g));
            const auto& p = model.parameters();
            const auto geometry = detail::admitted_segment_geometry(300., p);
            Taylor<1> density(1.5);
            density.c[1] = 1.;
            const auto a = residual_helmholtz(300., density, {1.}, p, geometry.sigma, geometry.diameter, {}, {});
            const double factor = GAS_CONSTANT_J_PER_MOL_K * 300 * 1.5 * 1.5;
            return std::pair{factor * a.hard_chain.c[1], factor * a.dispersion.c[1]};
        };
        const auto [hc, dispersion] = pressure();
        g.bonds.clear();
        const double bond = hc - pressure().first;
        const double b = propane ? -.7991735636207462 : -1.2831486124723626;
        const double d = propane ? -2.846724434944439 : -5.432173507270732;
        CHECK(std::abs(bond / b - 1) <= 1e-10);
        CHECK(std::abs(dispersion / d - 1) <= 1e-6);
        std::printf("A4 propane=%d bond=%.17g dispersion=%.17g diagnostic=%.9g\n",
            propane, bond, dispersion, dispersion / d - 1);
    }
}

void liquid_derivatives() {
    auto g = alcohol();
    g.rows.push_back({1, 2 * .77247, 3.6937, 181.49});
    g.rows.push_back({1, 4 * .7912, 3.0207, 157.23});
    g.bonds.insert(g.bonds.end(), {{3, 4, 2}, {4, 4, 3}});
    for (int i : {0, 1, 2}) for (int j : {3, 4}) g.pairs[{i, j}] = {};
    g.site_rows = {2, 2};
    auto p = model_input(g, 2);
    p.site_component = {0, 0};
    p.site_multiplicity = {1, 1};
    p.association_active = {0, 1, 1, 0};
    p.association_energy_over_k = {0, 2575.9, 2575.9, 0};
    p.association_volume = {0, .009583, .009583, 0};
    const HelmholtzModel model(p);
    const Values x{.5, .5};
    const auto terms = detail::packing_terms(model.parameters(), 300., x);
    Values expected(2);
    double slope = 0.;
    for (const auto& row : g.rows) {
        const double e = .12 * std::exp(-3 * row.epsilon / 300), d = row.sigma * (1 - e);
        const double dt = -row.sigma * e * 3 * row.epsilon / (300 * 300);
        const double w = PI / 6 * NUMBER_DENSITY_PER_ANGSTROM3 * x[row.component] * row.m;
        expected[row.component] += w * d * d * d;
        slope += 3 * w * d * d * dt;
    }
    CHECK(std::abs(terms.temperature_derivative / slope - 1) < 1e-13);
    CHECK(std::abs(terms.coefficient / (expected[0] + expected[1]) - 1) < 1e-13);
    for (int i : {0, 1}) CHECK(std::abs(terms.component[i] / expected[i] - 1) < 1e-13);
    const double rho = model.state_at_pressure(300, 1e5, x, DensityBranch::Liquid).molar_density;
    const double residual = (model.state(300, rho, x).pressure - 1e5) / (rho * GAS_CONSTANT_J_PER_MOL_K * 300);
    CHECK(std::abs(residual) <= policy::DENSITY_ROOT_RESIDUAL.value);
    const double v = 1 / rho;
    const Values u{8., -.02 * v, .05, -.03};
    const double exact = model.residual_energy_action(300, v, x, {u, u, u}).action.value();
    std::printf("A5 rho=%.17g residual=%.17g third=%.17g\n", rho, residual, exact);
    action_ladder("grouped-third", {exact}, 1e-3, [&](double h) {
        const auto d = model.evaluate(300 + h * u[0], v + h * u[1], {x[0] + h * u[2], x[1] + h * u[3]},
                                      DerivativeOrder::Hessian);
        CHECK(d.site_fractions.size() == 2 && all_finite(d.site_fractions));
        double action = 0;
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) action += u[i] * d.hessian[4 * i + j] * u[j];
        return Values{action};
    });
}

void pair_rules() {
    G g;
    g.rows = {{0, .77247, 3.6937, 181.49}, {0, .7912, 3.0207, 157.23}, {0, 1.0231, 2.7702, 334.29},
              {1, .77247, 3.6937, 181.49}, {1, 2 * .7912, 3.0207, 157.23}, {1, 1.0231, 2.7702, 334.29}};
    for (int i : {0, 1, 2}) for (int j : {3, 4, 5}) g.pairs[{i, j}] = {};
    g.pairs[{0, 5}].k = -.0087;
    const auto energy = [&](int i, int j) { return group_dispersion_energy(g, i, j, g.pair(i, j).k); };
    const auto close = [](double a, double b) { CHECK(std::abs(a - b) <= 2 * (std::nextafter(b, INFINITY) - b)); };
    close(energy(0, 4), std::sqrt(181.49 * 157.23));
    close(energy(0, 5), std::sqrt(181.49 * 334.29) * 1.0087);
    close(energy(3, 5), std::sqrt(181.49 * 334.29));
    g.phi = {1.1, .8};
    const double scaled = std::sqrt(181.49 * 334.29) * 1.0087 * std::sqrt(1.1 * .8);
    close(energy(0, 5), scaled);
    close(energy(5, 0), scaled);
    G pure = alcohol();
    const auto moments = [&] {
        const auto p = model_input(pure);
        return composition_moments(300., {1.}, p, segment_sigma(300., p));
    };
    const auto base = moments();
    pure.phi = {1.25};
    const auto changed = moments();
    CHECK(std::abs(changed[0] / base[0] - 1.25) <= 1e-13);
    CHECK(std::abs(changed[1] / base[1] - 1.25 * 1.25) <= 1e-13);

    g.site_rows = {2, 4};
    g.pairs[{2, 4}].l = .09;
    auto p = model_input(g, 2);
    p.site_component = {0, 1};
    p.site_multiplicity = {1, 1};
    p.association_active = {0, 1, 1, 0};
    p.association_energy_over_k = {0, 1200, 1200, 0};
    p.association_volume = {0, .03, .03, 0};
    const HelmholtzModel model(p);
    const auto& admitted = model.parameters();
    const auto geo = detail::admitted_segment_geometry(300., admitted);
    const Values x{.4, .6};
    const auto delta = association_delta(300., 800., x, admitted, geo.sigma, geo.diameter);
    const auto zeta = packing_moments(800., x, admitted, geo.diameter);
    const double u = 1 - zeta[3], t = zeta[2] / (1 / geo.diameter[2] + 1 / geo.diameter[4]);
    const double contact = 1 / u + 3 * t / (u * u) + 2 * t * t / (u * u * u);
    const double expected = contact * std::expm1(4.) * std::pow(.5 * (2.7702 + 3.0207) * .91, 3) * .03;
    CHECK(std::abs(delta[1] / expected - 1) <= 1e-12);
    std::printf("group delta=%.17g expected=%.17g\n", delta[1], expected);
    p.association_volume_scale = AssociationVolumeScale::DiameterCubed;
    CHECK(recording_support::refusal([&] { HelmholtzModel m(p); }).find("zero group l_ij") != std::string::npos);
}

void mixed_cap() {
    // Gross-Vrabec Eqs. 7-9. Sum the distinct pairs and triplets with
    // multiplicities 1,2,1 and 1,3,3,1. Keep the actual m in the reduced moment.
    G g;
    g.rows = {{0, 1., 3.4, 210., 1.2}, {1, 4., 3.8, 240., 1.6}};
    g.pairs[{0, 1}] = {};
    const Values x{.4, .6};
    const auto state = HelmholtzModel(model_input(g, 2)).state(300., 1000., x);
    const double r = 1000 * NUMBER_DENSITY_PER_ANGSTROM3;
    double eta = 0;
    Values q(2);
    for (int i : {0, 1}) {
        const auto& a = g.rows[i];
        const double diameter = a.sigma * (1 - .12 * std::exp(-a.epsilon / 100));
        eta += PI / 6 * r * x[i] * a.m * std::pow(diameter, 3);
        q[i] = x[i] * a.dipole * a.dipole * DEBYE_SQUARED_J_ANGSTROM3 / (a.m * BOLTZMANN_J_PER_K * 300);
    }
    const auto integral = [&](const auto& coefficients, double m) {
        double sum = 0;
        for (int n = 0; n < 5; ++n)
            sum += std::pow(eta, n) * (coefficients[0][n] + (1 - 1/m) * coefficients[1][n]
                + (1 - 1/m) * (1 - 2/m) * coefficients[2][n]);
        return sum;
    };
    const auto dd = [&](double pair, double first, double second) {
        const auto j = [&](double m, double e) { return integral(DIPOLE_A, m) + e / 300 * integral(DIPOLE_B, m); };
        const double a2 = -PI * r * (q[0] * q[0] * j(1, 210) / std::pow(3.4, 3)
            + 2 * q[0] * q[1] * j(pair, std::sqrt(210. * 240)) / std::pow(3.6, 3)
            + q[1] * q[1] * j(2, 240) / std::pow(3.8, 3));
        const double a3 = -4 * PI * PI * r * r / 3 * (
            std::pow(q[0] / 3.4, 3) * integral(DIPOLE_C, 1)
            + 3 * q[0] * q[0] * q[1] * integral(DIPOLE_C, first) / (3.4 * 3.6 * 3.6)
            + 3 * q[0] * q[1] * q[1] * integral(DIPOLE_C, second) / (3.8 * 3.6 * 3.6)
            + std::pow(q[1] / 3.8, 3) * integral(DIPOLE_C, 2));
        return a2 / (1 - a3 / a2);
    };
    const auto expected = dd(2, std::cbrt(4.), 2);
    const auto component_cap = dd(std::sqrt(2.), std::cbrt(2.), std::cbrt(4.));
    CHECK(std::abs(state.dipolar / expected - 1) < 1e-12);
    CHECK(std::abs(state.dipolar / component_cap - 1) > 1e-6);
    std::printf("A28 DD=%.17g component-cap=%.17g Z=%.17g ln_phi=%.17g %.17g\n",
        state.dipolar * GAS_CONSTANT_J_PER_MOL_K * 300, component_cap * GAS_CONSTANT_J_PER_MOL_K * 300,
        state.compressibility_factor, state.log_fugacity_coefficient->at(0).value(), state.log_fugacity_coefficient->at(1).value());
}

void admission() {
    const auto rejects = [](Parameters p, const char* cause) {
        CHECK(recording_support::refusal([&] { HelmholtzModel model(p); }).find(cause) != std::string::npos);
    };
    const auto fresh = [] { return model_input(alcohol()); };
    auto p = fresh();
    p.pathway_weight = {1., 0., 0.};
    rejects(p, "pathway");
    p = fresh();
    p.cation_mixing.emplace_back(0, 0, 0, 0);
    rejects(p, "cation mixing");
    p = fresh();
    p.sigma_term_component = {0};
    rejects(p, "sigma(T)");
    p = fresh();
    p.molecular_ion = {1};
    rejects(p, "charged");
    p = fresh();
    p.quadrupole_count = {1.};
    rejects(p, "quadrupole");
    auto g = alcohol();
    g.pairs[{0, 1}] = {.03, .01};
    rejects(model_input(g), "unlike");
    g = alcohol();
    g.rows.push_back({1, 1., 3., 100.});
    rejects(model_input(g, 2), "missing unlike");
    g = {};
    g.rows = {{0, 2., 1., 100.}, {0, -1., 1.24, 190.}};
    const HelmholtzModel invalid(model_input(g));
    CHECK(recording_support::refusal([&] { invalid.evaluate(300, .01, {1.}, DerivativeOrder::Hessian); }).find("packing moment") != std::string::npos);
    CHECK(recording_support::refusal([&] { invalid.molar_density_upper_bound(300, {1.}); }).find("packing moment") != std::string::npos);
    const HelmholtzModel regular(fresh());
    CHECK(std::isfinite(regular.virial_coefficients(300, {1.}).second));
}
} // namespace grouped
