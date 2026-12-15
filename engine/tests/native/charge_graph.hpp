// #603. Included with the P4 action refinement harness.
namespace localized {
using Graph = ChargeGraph;
using Bond = SegmentGroups::Bond;
using Form = ElectrolyteForm;
using Status = PropertyActionStatus;
using Order = DerivativeOrder;

void close(double actual, double reference, double scale = 1.) {
    CHECK(std::isfinite(actual) && std::isfinite(reference));
    CHECK(std::abs(actual - reference) <=
          std::max(1e-12 * scale, 1e-10 * std::max(std::abs(actual), std::abs(reference))));
}

void sequence() {
    for (std::size_t n : {1, 2, 4, 8, 56, 128}) {
        Graph::Chain chain{0, 3, {}, {}};
        for (std::size_t i = 0; i < n; ++i) {
            chain.centers.push_back({0, i % 2 ? -2. : 2., .2 + i * .003});
            if (i) chain.links.push_back({1.7 + i * .01, {}});
        }
        for (long double k : {0.L, .01L, .3L, 1.5L}) {
            const auto weight = [&](std::size_t i) {
                const auto &c = chain.centers[i];
                const auto t = k * *c.gaussian_width;
                return c.numerator * std::exp(-t * t / 2) / chain.denominator;
            };
            long double expected = 0;
            for (std::size_t i = 0; i < n; ++i) {
                expected += weight(i) * weight(i);
                long double product = 1;
                for (std::size_t j = i + 1; j < n; ++j) {
                    const auto t = k * chain.links[j - 1].length;
                    product *= t ? std::sin(t) / t : 1;
                    expected += 2 * weight(i) * weight(j) * product;
                }
            }
            std::size_t steps = 0;
            const double omega = chain_form_factor(chain, double(k), &steps);
            CHECK(steps == n - 1);
            close(omega, double(expected));
            auto reverse = chain;
            std::reverse(reverse.centers.begin(), reverse.centers.end());
            std::reverse(reverse.links.begin(), reverse.links.end());
            close(chain_form_factor(reverse, double(k)), omega);
        }
    }
    // Direct series for the exact dumbbell 2(1-sinc k), differentiated termwise.
    Graph::Chain pair{0, 1, {{0, 1, {}}, {0, -1, {}}}, {{1, {}}}};
    using AD = CppAD::AD<double>;
    std::vector<AD> input{0.};
    CppAD::Independent(input);
    CppAD::ADFun<double> tape(input, {chain_form_factor(pair, input[0])});
    for (double k : {0., 1e-10, std::nextafter(.5, 0.), .5, std::nextafter(.5, 1.), 1.7, -.5, 0.}) {
        for (int order = 0; order <= 3; ++order) {
            long double expected = 0;
            for (int j = 2; j < 60; j += 2)
                if (j >= order)
                    expected += (j % 4 ? 2.L : -2.L) * std::pow((long double)k, j - order) /
                                ((j + 1) * std::tgamma((long double)(j - order + 1)));
            const double got = tape.Forward(order, Values{order == 0   ? k
                                                          : order == 1 ? 1.
                                                                       : 0.})[0] *
                               std::tgamma(order + 1.);
            close(got, double(expected), 0);
        }
    }
}

void dilute() {
    const Values x{.43, .56, .01};
    for (auto form : {Form::DebyeHuckel, Form::Msa}) {
        auto p = properties_support::aqueous_electrolyte();
        p.electrolyte_form = form;
        p.charge_number[2] = -56;
        p.segment_count[2] = 56;
        p.ion_suppression_coefficient.assign(3, 0.);
        if (msa_screening(form)) p.msa_diameter_angstrom = {0, 3, 4};
        Graph::Chain chain{2, 1, {}, {}};
        chain.centers.assign(56, {2, -1, {}});
        chain.links.assign(55, {4., Bond{2, 2, 1}});
        Graph graph{Graph::Energy::ChargedHardChain, {chain}};
        p.charge_graph = std::make_shared<const Graph>(graph);
        const HelmholtzModel model(p);
        CHECK(model.charge_form_factor(0., 1., x, 3).omega[2] == 3136);
        const double rho = 1e-22;
        const double lb = ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C /
                          (4 * PI * VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K * 300 * 78.09 * ANGSTROM_M);
        const double kappa = std::sqrt(4 * PI * lb * rho * NUMBER_DENSITY_PER_ANGSTROM3 * (x[1] + 3136 * x[2]));
        const auto electro = electrolyte_contribution(300., rho, x, x, p);
        const double screening = electro.inverse_length * (msa_screening(form) ? 2 : 1);
        close(screening, kappa, 0);
        const auto on = model.state(300, rho, x);
        graph.energy = Graph::Energy::FormFactorOnly;
        p.charge_graph = std::make_shared<const Graph>(graph);
        const auto off = HelmholtzModel(p).state(300, rho, x);
        const double correction = on.hard_chain - off.hard_chain;
        close(correction, -lb * screening * x[2] * 55, 0);
        const double shift = correction / (-lb * kappa * (x[1] + 3136 * x[2]) / 3);
        close(shift, 3. * 55 / (3136 + 56), 0);
        std::printf("NaPMA-56 MSA=%d correction=%.12g shift=%.12g\n", msa_screening(form), correction, shift);
    }
}

Parameters heterogeneous(bool reverse, Form form) {
    auto p = properties_support::aqueous_electrolyte();
    p.electrolyte_form = form;
    p.molecular_ion = {0, 1, 0};
    p.sigma_term_component.clear();
    p.sigma_term_amplitude.clear();
    p.sigma_term_exponent.clear();
    p.segment_count.clear();
    p.sigma_constant.clear();
    p.dispersion_energy_over_k.clear();
    p.k_ij.assign(9, 0.);
    if (msa_screening(form)) p.msa_diameter_angstrom = {0, 3.3, 3.6};
    SegmentGroups g;
    g.rows = {{1, 1, 3.5, 180}, {0, 1.2047, 2.8, 353.95}, {1, 1, 4.1, 220}, {2, 1, 2.8, 170}, {1, 1, 3.1, 260}};
    if (reverse) std::swap(g.rows[0], g.rows[4]);
    g.site_rows = {1, 1};
    g.bonds = {{0, 2, 1}, {2, 4, 1}, {1, 1, .2047}};
    for (std::size_t i = 0; i < 5; ++i)
        for (std::size_t j = i + 1; j < 5; ++j)
            if (g.rows[i].component != g.rows[j].component)
                g.pairs[{i, j}] = {.01 * (g.rows[i].sigma + g.rows[j].sigma), .01};
    p.groups = std::make_shared<const SegmentGroups>(g);
    Graph::Chain chain{1, 3, {{0, 2, .2}, {2, 2, .4}, {4, -1, .6}}, {{2., Bond{0, 2, .8}}, {3., Bond{2, 4, .5}}}};
    if (reverse) {
        std::swap(chain.centers[0].numerator, chain.centers[2].numerator);
        std::swap(chain.centers[0].gaussian_width, chain.centers[2].gaussian_width);
        std::swap(chain.links[0].length, chain.links[1].length);
        std::swap(chain.links[0].charged_bond->count, chain.links[1].charged_bond->count);
    }
    p.charge_graph = std::make_shared<const Graph>(Graph{Graph::Energy::ChargedHardChain, {chain}});
    return p;
}

void actions() {
    const Values x{.98, .01, .01};
    for (auto form : {Form::DebyeHuckelBorn, Form::MsaBorn}) {
        const HelmholtzModel model(heterogeneous(false, form)), reverse(heterogeneous(true, form));
        const auto &p = model.parameters();
        const auto packing = detail::packing_terms(p, 300., x);
        const auto other = detail::packing_terms(reverse.parameters(), 300., x);
        close(packing.coefficient, other.coefficient, 0);
        close(packing.temperature_derivative, other.temperature_derivative, 0);
        double volume = 0;
        for (const auto &row : p.groups->rows)
            if (row.component == 1) volume += std::pow(row.sigma * (1 - .12 * std::exp(-row.epsilon / 100)), 3);
        close(packing.component[1], x[1] * PI / 6 * NUMBER_DENSITY_PER_ANGSTROM3 * volume, 0);
        const auto state = model.state_at_pressure(300, 1e5, x, DensityBranch::Liquid);
        const auto rho = state.molar_density, v = 1 / rho;
        const auto raw = model.state(300, rho, x), reversed = reverse.state(300, rho, x);
        const double residual = (raw.pressure - 1e5) / (rho * GAS_CONSTANT_J_PER_MOL_K * 300);
        CHECK(std::abs(residual) <= policy::DENSITY_ROOT_RESIDUAL.value);
        close(raw.pressure, reversed.pressure);
        close(raw.hard_chain, reversed.hard_chain);
        close(raw.residual_helmholtz, reversed.residual_helmholtz);
        close(model.charge_form_factor(.4, rho, x, 0).Q, reverse.charge_form_factor(.4, rho, x, 0).Q, 0);
        const Values u{8., -.02 * v, .05, .002, .002};
        const double exact = model.residual_energy_action(300, v, x, {u, u, u}).action.value();
        close(exact, reverse.residual_energy_action(300, v, x, {u, u, u}).action.value());
        const auto wide =
            model.isothermal(WiderScalar(300), WiderScalar(v), std::vector<WiderScalar>(x.begin(), x.end()));
        close(double(wide.value), raw.residual_helmholtz);
        const auto replay = properties::wider_pressure(model, 300, rho, x);
        CHECK(std::abs(replay.pressure - raw.pressure) / (rho * GAS_CONSTANT_J_PER_MOL_K * 300) <=
              policy::DENSITY_ROOT_RESIDUAL.value);
        const auto h = model.evaluate(300, v, x, Order::Hessian);
        for (std::size_t i = 1; i < 5; ++i)
            for (std::size_t j = 1; j < 5; ++j) close(double(wide.hessian[5 * i + j]), h.hessian[5 * i + j]);
        const auto electro = electrolyte_contribution(300., rho, x, x, p);
        const auto departure = [&](double d) {
            const auto z = electro.inverse_length * d;
            return (1 - (msa_screening(form) ? std::pow(1 + z, -2) : std::exp(-z))) / d;
        };
        const auto diameter = detail::admitted_segment_geometry(300., p).diameter;
        auto control = p;
        control.charge_graph.reset();
        const double delta = raw.hard_chain - HelmholtzModel(control).state(300, rho, x).hard_chain;
        close(delta,
              -x[1] * electro.bjerrum_length / 9 *
                  (3.2 * departure((diameter[0] + diameter[2]) / 2) - departure((diameter[2] + diameter[4]) / 2)));
        std::printf("charged rows MSA=%d rho=%.12g residual=%.12g delta=%.12g "
                    "third=%.12g\n",
                    msa_screening(form), rho, residual, delta, exact);
        action_ladder(msa_screening(form) ? "graph-msa" : "graph-dh", {exact}, 1e-3, [&](double h) {
            const auto d = model.evaluate(300 + h * u[0], v + h * u[1],
                                          {x[0] + h * u[2], x[1] + h * u[3], x[2] + h * u[4]}, Order::Hessian);
            double sum = 0;
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < 5; ++j) sum += u[i] * u[j] * d.hessian[5 * i + j];
            return Values{sum};
        });
    }
    auto p = heterogeneous(false, Form::Msa);
    p.msa_diameter_angstrom.clear();
    CHECK(recording_support::refusal([&] { HelmholtzModel m(p); }).find("msa_diameter") != std::string::npos);
}

void face() {
    auto p = properties_support::aqueous_electrolyte();
    Graph::Chain chain{0, 1, {{0, 1, {}}, {0, -1, {}}}, {{2, Bond{0, 0, .1}}}};
    p.charge_graph = std::make_shared<const Graph>(Graph{Graph::Energy::ChargedHardChain, {chain}});
    const HelmholtzModel m(p);
    const Values x{1, 0, 0}, u{1., .0001, 0., 0., 0.};
    const double v = .001;
    const auto refused = [](auto evaluate) {
        CHECK(recording_support::refusal(evaluate).find("charged bond ionic insertion") != std::string::npos);
    };
    refused([&] { m.isothermal(300., v, x); });
    refused([&] { m.evaluate(300, v, x, Order::FixedParameterHessian); });
    const std::vector<std::size_t> ionic{0, 1};
    refused([&] { m.isothermal(300., v, x, nullptr, nullptr, nullptr, nullptr, &ionic); });
    refused([&] { m.evaluate(300, v, x, Order::FixedParameterHessian, false, false, false, &ionic); });
    refused([&] { detail::HelmholtzTape::record(m, {300, v, 1, 0, 0}, {1, 1}, {}); });
    CHECK(m.reference_taylor(300, v, x, {0, 1, 0}, {}, 0, true).status == Status::IonicInsertion);
    const auto salt = m.density_actions(300, 1 / v, x, {O::Pressure}, {{0, 0, {-2, 1, 1}, {}}});
    CHECK(salt.results[0].status == Status::IonicInsertion && !salt.results[0].action);
    p.charge_graph.reset();
    const HelmholtzModel neutral(p);
    CHECK(m.evaluate(300, v, x, Order::Value).value == neutral.evaluate(300, v, x, Order::Value).value);
    CHECK(m.residual_energy_action(300, v, x, {u, u, u}).action.value() ==
          neutral.residual_energy_action(300, v, x, {u, u, u}).action.value());
    auto pure = properties_support::ethane();
    pure.charge_graph = std::make_shared<const Graph>(Graph{Graph::Energy::FormFactorOnly, {chain}});
    CHECK(!superancillary_densities(HelmholtzModel(pure), 200.));
    CHECK(recording_support::refusal([&] {
              HelmholtzModel model(pure, {{ParameterFamily::SegmentCount, {0}}});
          }).find("#475") != std::string::npos);
}
} // namespace localized
