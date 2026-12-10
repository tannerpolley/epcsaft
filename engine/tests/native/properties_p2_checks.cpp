// P2: association actions.
#include "properties_checks_shared.hpp"
#include "properties_reference_tensor.hpp"

namespace properties_checks {

enum class P2AssociationDirection { Temperature, Volume, AssociationEnergy };

double p2_pressure_slope_floor_reference(
    double temperature, double volume, const std::vector<double>& composition,
    const epcsaft::Parameters& parameters, const std::vector<double>& sites
) {
    const double density = 1.0 / volume;
    const auto conditioning = p2_association_conditioning(
        temperature, density, composition, parameters, sites
    );
    if (sites.empty()) return 0.0;
    const double step = volume * 1.0e-6;
    const auto plus = p2_association_residuals(
        temperature, volume + step, composition, parameters, sites
    );
    const auto minus = p2_association_residuals(
        temperature, volume - step, composition, parameters, sites
    );
    Eigen::VectorXd potential_cross(static_cast<Eigen::Index>(sites.size()));
    for (std::size_t site = 0; site < sites.size(); ++site) {
        const auto component = static_cast<std::size_t>(parameters.site_component[site]);
        const double mass = composition[component] * parameters.site_multiplicity[site];
        const double f_volume = (plus[site] - minus[site]) / (2.0 * step);
        potential_cross(static_cast<Eigen::Index>(site)) =
            -mass / sites[site] * f_volume;
    }
    const Eigen::VectorXd ones =
        Eigen::VectorXd::Ones(static_cast<Eigen::Index>(sites.size()));
    Eigen::FullPivLU<Eigen::MatrixXd> factorization(conditioning.jacobian);
    // The floor propagates the achieved site residual, bounded below by eps per site.
    double achieved = std::numeric_limits<double>::epsilon() * static_cast<double>(sites.size());
    for (const double value : p2_association_residuals(temperature, volume, composition, parameters, sites))
        achieved = std::max(achieved, std::abs(value));
    return std::abs(potential_cross.dot(factorization.solve(ones))) * achieved;
}

struct P2PressureChain final {
    double measured = 0.0;
    double predicted = 0.0;
    double pressure_density_derivative = 0.0;
    double reduced_residual = 0.0;
    std::size_t stable_root_count = 0;
    epcsaft::DensityBranch branch = epcsaft::DensityBranch::Unspecified;
    std::size_t association_rank = 0;
    double association_pivot_ratio = 1.0;
};

P2PressureChain p2_fixed_pressure_chain(
    const epcsaft::HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& composition, epcsaft::DensityBranch branch,
    double step, bool enthalpy
) {
    const auto central = model.state_at_pressure(
        temperature, pressure, composition, branch
    );
    const auto plus = model.state_at_pressure(
        temperature + step, pressure, composition, branch
    );
    const auto minus = model.state_at_pressure(
        temperature - step, pressure, composition, branch
    );
    const auto fixed_plus = model.state(
        temperature + step, central.molar_density, composition
    );
    const auto fixed_minus = model.state(
        temperature - step, central.molar_density, composition
    );
    const double pressure_temperature =
        (fixed_plus.pressure - fixed_minus.pressure) / (2.0 * step);
    const double density_temperature =
        -pressure_temperature / central.pressure_density_derivative;
    const double density_step = central.molar_density * 1.0e-5;
    const auto density_plus = model.state(
        temperature, central.molar_density + density_step, composition
    );
    const auto density_minus = model.state(
        temperature, central.molar_density - density_step, composition
    );
    const auto quantity = [enthalpy](const epcsaft::State& state) {
        return enthalpy ? state.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value() : state.molar_density;
    };
    const double quantity_temperature = quantity(fixed_plus) - quantity(fixed_minus);
    const double quantity_density = quantity(density_plus) - quantity(density_minus);
    const double predicted = quantity_temperature / (2.0 * step)
        + quantity_density / (2.0 * density_step) * density_temperature;
    const double measured = (quantity(plus) - quantity(minus)) / (2.0 * step);
    const auto conditioning = p2_association_conditioning(
        temperature, central.molar_density, composition,
        model.parameters(), central.site_fractions
    );
    return {
        measured, predicted, central.pressure_density_derivative,
        central.density_convergence.has_value()
            ? central.density_convergence->residual : std::numeric_limits<double>::infinity(),
        central.stable_root_count.value_or(0), central.density_branch,
        conditioning.rank, conditioning.pivot_ratio
    };
}

// ALG-DENSITY: independent tape derivatives and verification-only log-volume stencils.
void p2_density_series() {
    struct Case { const char* name; epcsaft::Parameters parameters; double temperature, density; std::vector<double> composition; };
    auto density_temperature = properties_support::aqueous_electrolyte();
    density_temperature.permittivity_form = epcsaft::PermittivityForm::DensityTemperature;
    density_temperature.dielectric_volume_m3_per_mol = {3.777e-4, 0.0, 0.0};
    density_temperature.dielectric_temperature_k = {1403.0, 0.0, 0.0};
    auto dipolar = properties_support::neutral_binary();
    dipolar.dipole_moment_debye = {1.5, 0.0};
    dipolar.dipole_count = {1.0, 0.0};
    const std::vector<Case> cases = {
        {"pure-neutral", properties_support::ethane(), 280.0, 800.0, {1.0}},
        {"neutral", properties_support::neutral_binary(), 250.0, 800.0, {0.5, 0.5}},
        {"association", properties_support::associating_binary(), 300.0, 35000.0, {0.1, 0.9}},
        {"absent-species", properties_support::associating_binary(), 300.0, 35000.0, {0.0, 1.0}},
        {"electrolyte", properties_support::aqueous_electrolyte(), 298.15, 55000.0, {0.98, 0.01, 0.01}},
        {"trace-ion", properties_support::aqueous_electrolyte(), 298.15, 55000.0, {1.0-2e-10, 1e-10, 1e-10}},
        {"density-permittivity", density_temperature, 298.15, 55000.0, {0.98, 0.01, 0.01}},
        {"dipolar", dipolar, 250.0, 800.0, {0.5, 0.5}}};
    for (const auto& item : cases) {
        epcsaft::HelmholtzModel model(item.parameters);
        const double volume = 1.0/item.density;
        double floor = 0.0;
        const auto series = epcsaft::properties::density_volume_taylor(model, item.temperature, item.density, item.composition, floor);
        const auto tape = model.evaluate(item.temperature, volume, item.composition, epcsaft::DerivativeOrder::Hessian);
        std::vector<double> direction(item.composition.size()+2, 0.0); direction[1] = 1.0;
        const auto third = model.residual_energy_action(item.temperature, volume, item.composition, {direction,direction,direction});
        CHECK(third.action.has_value());
        const std::array<double,3> exact = {volume*tape.gradient[1], volume*volume*tape.hessian[tape.gradient.size()+1],
            volume*volume*volume*third.action.value_or(std::numeric_limits<double>::quiet_NaN())};
        const std::array<double,3> calculated = {volume*series.c[1], 2*volume*volume*series.c[2], 6*volume*volume*volume*series.c[3]};
        const auto inputs = recording_support::fields({model_inputs(item.parameters,item.temperature,volume,item.composition),
            recording_support::field("site_fractions",tape.site_fractions), recording_support::field("series_gradient_floor",floor),
            recording_support::field("tape_gradient_floor",tape.gradient_floor)});
        for (std::size_t k=0;k<3;++k) {
            recording_support::compare(std::string("volume-series/")+item.name+"/"+std::to_string(k+1),
                "scaled_volume_derivative", "1", calculated[k], exact[k], recording_support::Rule::ReferenceOrOne, 0.0,
                1e-10, "independent-tape", inputs);
            double best = std::numeric_limits<double>::infinity(), best_step = 0.0, previous = best;
            bool decreasing = false;
            std::vector<double> steps, errors;
            for (double h : {1e-2,3e-3,1e-3,3e-4,1e-4,3e-5}) {
                const auto plus=model.evaluate(item.temperature,volume*std::exp(h),item.composition,epcsaft::DerivativeOrder::Hessian);
                const auto minus=model.evaluate(item.temperature,volume*std::exp(-h),item.composition,epcsaft::DerivativeOrder::Hessian);
                const auto lower = [&](const epcsaft::HelmholtzDerivatives& d) {
                    return k==0 ? d.value : k==1 ? d.gradient[1] : d.hessian[d.gradient.size()+1]; };
                const double measured=std::pow(volume,static_cast<int>(k))*(lower(plus)-lower(minus))/(2*h);
                const double error=std::abs(measured-exact[k])/std::max(1.0,std::abs(exact[k]));
                decreasing = decreasing || (std::isfinite(previous) && std::isfinite(error) && error < previous); previous=error;
                steps.push_back(h); errors.push_back(error);
                if(error<best) { best=error; best_step=h; }
            }
            const double limit=k==2 ? 1e-5 : 1e-6;
            recording_support::compare(std::string("volume-stencil/")+item.name+"/"+std::to_string(k+1),
                "scaled_error", "1", best, 0.0, recording_support::Rule::Absolute, limit, 0.0,
                "symmetric-log-volume-stencil",
                recording_support::fields({inputs,recording_support::field("log_volume_step",best_step),
                    recording_support::field("log_volume_steps",steps), recording_support::field("scaled_errors",errors)}));
            CHECK(decreasing);
        }
        const std::array<double,3> series_pressure={1-calculated[0],1+calculated[1],-calculated[2]-2*calculated[1]};
        const std::array<double,2> tape_pressure={1-volume*tape.gradient[1],1+volume*volume*tape.hessian[tape.gradient.size()+1]};
        if (item.composition.size()==1) {
            const auto pressure=model.neutral_property(item.temperature,item.density,epcsaft::NeutralProperty::Pressure,epcsaft::DerivativeOrder::Hessian);
            const double curvature=item.density*pressure.hessian[3]/(epcsaft::GAS_CONSTANT_J_PER_MOL_K*item.temperature);
            recording_support::compare("pressure-hessian/pure-neutral", "scaled_pressure_curvature", "1",
                series_pressure[2], curvature, recording_support::Rule::ReferenceOrOne, 0.0, 1e-10,
                "neutral-pressure-Hessian", inputs);
        }
        for(std::size_t k=0;k<2;++k)
            recording_support::compare(std::string("pressure-series/")+item.name+"/"+std::to_string(k),
                "scaled_pressure_derivative", "1", series_pressure[k], tape_pressure[k],
                recording_support::Rule::ReferenceOrOne, 0.0, 1e-10, "pressure-chain", inputs);
    }
}

// The finer native diagnostic resolves two positive-slope roots on this isotherm.
void p2_decane_fallback() {
    auto parameters=properties_support::parameters(1);
    parameters.segment_count={4.6627}; parameters.sigma_constant={3.8384};
    parameters.dispersion_energy_over_k={243.87}; parameters.molar_mass_kg_per_mol={0.142286};
    epcsaft::HelmholtzModel model(parameters);
    const std::vector<double> composition{1.0};
    constexpr double reference=0.9036845021232383, dense_reference=6174.3912350690825;
    CHECK(model.state(135.0,dense_reference,composition).pressure_density_derivative>0.0);
    for(const auto branch : {epcsaft::DensityBranch::Vapor,epcsaft::DensityBranch::Liquid}) {
        for (const bool request_sibling : {false, true}) {
            epcsaft::core::Capture capture(true);
            epcsaft::DensityRoot sibling;
            const auto root=epcsaft::solve_density(model,135.0,1000.0,composition,branch,std::nullopt,request_sibling ? &sibling : nullptr);
            const auto trace=capture.take();
            bool fallback=false;
            for(const auto& e:trace.events) fallback=fallback||(std::string(e.name)=="structured_broken"&&e.reason=="curvature or slope order");
            const double expected = branch == epcsaft::DensityBranch::Vapor ? reference : dense_reference;
            const double other = branch == epcsaft::DensityBranch::Vapor ? dense_reference : reference;
            const bool ok=close(root.molar_density,expected,1e-10)&&root.stable_root_count==2
                &&root.branch==branch && root.pressure_density_derivative > 0.0
                &&(!request_sibling || (sibling.branch!=root.branch && sibling.stable_root_count==2
                    && sibling.pressure_density_derivative > 0.0 && close(sibling.molar_density,other,1e-10)))&&fallback;
            recording_support::compare(branch==epcsaft::DensityBranch::Vapor
                    ? (request_sibling ? "decane/vapor-sibling" : "decane/vapor")
                    : (request_sibling ? "decane/liquid-sibling" : "decane/liquid"),
                "molar_density", "mol/m3", root.molar_density, expected, recording_support::Rule::ReferenceOrOne, 0.0,
                1e-10, "current-main-scan", recording_support::fields({
                    model_inputs(parameters,135.0,1.0/root.molar_density,composition),recording_support::field("P_star",1000.0),
                    recording_support::field("dense_diagnostic_root",dense_reference),recording_support::field("stable_root_count",root.stable_root_count.value_or(0)),
                    recording_support::field("fallback",fallback), recording_support::field("request_sibling",request_sibling)}));
            CHECK(ok);
        }
    }
    const auto cause = recording_support::refusal([&] {
        epcsaft::solve_density(model,135.0,1000.0,composition,epcsaft::DensityBranch::Unspecified,std::nullopt);
    });
    CHECK(cause.find("ambiguous") != std::string::npos);
    const auto batch = model.pressure_actions(135.0,1000.0,composition,epcsaft::DensityBranch::Unspecified, {},
        {epcsaft::PressureActionDirection{0.0,1.0,{0.0},{}}});
    CHECK(batch.density_structure_refused && batch.density_status == epcsaft::PropertyActionStatus::DensityUnavailable
        && !batch.molar_density && batch.density_message == cause);

    // #513 R1: the refined crossing can publish a nonzero-residual interval endpoint.
    constexpr double endpoint_pressure = 118697451.59547403, endpoint_reference = 6744.38451784218;
    for (const auto branch : {epcsaft::DensityBranch::Vapor, epcsaft::DensityBranch::Liquid}) {
        const auto root = epcsaft::solve_density(model, 135.0, endpoint_pressure, composition, branch, std::nullopt);
        recording_support::compare(branch == epcsaft::DensityBranch::Vapor ? "decane/endpoint-vapor" : "decane/endpoint-liquid",
            "molar_density", "mol/m3", root.molar_density, endpoint_reference, recording_support::Rule::ReferenceOrOne,
            0.0, 1e-10, "native-4096-and-16384-cell-diagnostics",
            recording_support::fields({model_inputs(parameters, 135.0, 1.0 / root.molar_density, composition),
                recording_support::field("P_star", endpoint_pressure), recording_support::field("stable_root_count", root.stable_root_count.value_or(0))}));
        CHECK(root.stable_root_count == 1 && root.branch == epcsaft::DensityBranch::Unspecified && root.pressure_density_derivative > 0.0);
    }
}

void check_low_pressure_branch(const char* name, const epcsaft::HelmholtzModel& model, double t,
    const std::vector<double>& x, double center, double pressure, bool association) {
    using namespace epcsaft;
    // Independent binary search over the retained branch neighborhood.
    double lo = center - 0.01, hi = center + 0.01;
    const auto evaluate = [&](double rho) { return properties::wider_pressure(model, t, rho, x); };
    CHECK(evaluate(lo).pressure < pressure);
    CHECK(evaluate(hi).pressure > pressure);
    for (double mid = lo + (hi - lo) / 2; lo < mid && mid < hi; mid = lo + (hi - lo) / 2)
        (evaluate(mid).pressure < pressure ? lo : hi) = mid;
    const auto lower = evaluate(lo), upper = evaluate(hi);
    const auto best = pressure - lower.pressure < upper.pressure - pressure ? lower : upper;
    const auto root = solve_density(model, t, pressure, x, DensityBranch::Liquid, {});
    const auto state = model.state_at_pressure(t, pressure, x, DensityBranch::Liquid);
    const double limit = std::min(model.solver_options().value(policy::density) * state.molar_density *
        GAS_CONSTANT_J_PER_MOL_K * t, policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value * pressure);
    const auto& closure = *state.density_pressure_closure;
    CHECK(root.pressure_density_derivative > 0);
    CHECK(state.pressure == closure.achieved_pressure_pa);
    CHECK(model.state(t, state.molar_density, x).pressure == state.pressure);
    CHECK(std::abs(closure.signed_residual_pa) <= std::max(limit, std::abs(best.pressure - pressure) + best.uncertainty));
    CHECK(closure.requested_tolerance_met == (root.convergence.stop == core::Stop::converged));
    if (!closure.requested_tolerance_met) {
        CHECK(root.convergence.stop == core::Stop::converged_to_floor);
        CHECK(closure.witness.has_value());
        if (closure.witness) {
            const auto& witness = *closure.witness;
            CHECK(witness.lower_density == lo && witness.upper_density == hi);
            CHECK(witness.lower_residual_pa + witness.pressure_uncertainty_pa < -limit);
            CHECK(witness.upper_residual_pa - witness.pressure_uncertainty_pa > limit);
        }
    }
    CHECK(association ? best.association_refinement && best.site_uncertainty > 0 && std::isfinite(best.site_uncertainty)
                      : best.site_uncertainty == 0);
    recording_support::compare_custom(std::string("low-pressure/") + name + "/" + recording_support::number(pressure),
        "signed_pressure_residual", "Pa", closure.signed_residual_pa, best.pressure - pressure, "closure-or-signed-floor",
        root.convergence.stop == core::Stop::converged || root.convergence.stop == core::Stop::converged_to_floor,
        "native-wider-bisection", recording_support::fields({recording_support::field("rho", root.molar_density),
            recording_support::field("site_pressure_error", best.site_uncertainty),
            recording_support::field("absolute_pressure_limit", limit)}));
}

void p2_cold_liquid_pressure() {
    using namespace epcsaft;
    const auto pure = [](double m, double sigma, double epsilon, double mass) {
        auto p = properties_support::parameters(1);
        p.segment_count = {m}; p.sigma_constant = {sigma}; p.dispersion_energy_over_k = {epsilon};
        p.molar_mass_kg_per_mol = {mass};
        return p;
    };
    HelmholtzModel propylene(pure(1.9597, 3.5356, 207.19, 0.042081));
    HelmholtzModel toluene(pure(2.8149, 3.7169, 285.69, 0.092141));
    HelmholtzModel ether(pure(2.9686, 3.5147, 220.09, 0.074123));
    check_low_pressure_branch("propylene", propylene, 87.48019017432647, {1}, 18276.58, 0.0007837213701088095, false);
    check_low_pressure_branch("toluene", toluene, 200.6339144215531, {1}, 10273.5, 1.1644664297394498, false);
    check_low_pressure_branch("ether", ether, 155.94294770206022, {1}, 11549.606, 0.4981536008213194, false);
    {
        const double t = 200.6339144215531, p = 2.0;
        const auto state = toluene.state_at_pressure(t, p, {1}, DensityBranch::Liquid);
        const auto replay = toluene.state(t, state.molar_density, {1});
        CHECK(state.density_convergence && state.density_convergence->stop == core::Stop::converged);
        CHECK(state.density_pressure_closure && state.density_pressure_closure->requested_tolerance_met);
        CHECK(replay.pressure == state.pressure && replay.compressibility_factor == state.compressibility_factor);
        CHECK(std::isnan(replay.requested_pressure) && !replay.density_convergence && !replay.density_pressure_closure);
    }
    {
        const auto batch = propylene.pressure_actions(87.48019017432647, 0.0007837213701088095, {1},
            DensityBranch::Liquid, {PropertyObservable::ResidualEnthalpy}, {{0.0, 1.0, {0.0}, {}}});
        CHECK(batch.density_convergence && batch.density_convergence->stop == core::Stop::converged_to_floor);
        CHECK(batch.density_pressure_closure && batch.density_pressure_closure->witness);
        CHECK(batch.density_status == PropertyActionStatus::DensityUnavailable && batch.density_action.empty());
        const auto& row = batch.results.at(0);
        // Half a unit in the last digit of the retained review value, in J/mol.
        CHECK(row.value && std::abs(*row.value - (-23975.40247)) <= 5e-6);
        CHECK(row.status == PropertyActionStatus::DensityUnavailable && !row.action && batch.diagnostics.pressure_solves == 0);
    }
    for (const auto& [model, t, p] : {
        std::tuple{&propylene, 87.48019017432647, 0.0007837213701088095},
        std::tuple{&toluene, 200.6339144215531, 1.1644664297394498},
        std::tuple{&ether, 155.94294770206022, 0.4981536008213194}}) {
        DensityRoot vapor;
        const auto liquid = solve_density(*model, t, p, {1}, DensityBranch::Liquid, {}, &vapor);
        CHECK(liquid.molar_density > vapor.molar_density);
        CHECK(vapor.branch == DensityBranch::Vapor && vapor.pressure_density_derivative > 0);
        CHECK(vapor.convergence.stop == core::Stop::converged && vapor.pressure_closure.requested_tolerance_met);
        CHECK(liquid.pressure_closure.requested_tolerance_met || liquid.pressure_closure.witness.has_value());
    }
    auto sites = pure(1.2047, 2.7927, 353.95, 0.0180153);
    sites.site_component = {0, 0}; sites.site_multiplicity = {1, 1};
    sites.association_active = {0, 1, 1, 0};
    sites.association_energy_over_k = {0, 2425.7, 2425.7, 0};
    sites.association_volume = {0, 0.04509, 0.04509, 0};
    HelmholtzModel water(sites), eicosane(pure(7.9849, 3.9869, 257.75, 0.282553));
    for (double p : {1e-6, 1e-3, 1.0, 10.0}) {
        check_low_pressure_branch("water", water, 273.15, {1}, 56511.05, p, true);
        check_low_pressure_branch("eicosane", eicosane, 309, {1}, 2746.01, p, false);
    }
    const auto cold = solve_density(water, 273.15, 1e-6, {1}, DensityBranch::Liquid, {});
    const auto point = properties::wider_pressure(water, 273.15, cold.molar_density, {1});
    const double ambiguous_target = point.pressure + point.uncertainty / 2;
    const auto unresolved = solve_density(water, 273.15, ambiguous_target, {1}, DensityBranch::Liquid, {});
    CHECK(unresolved.convergence.stop == core::Stop::stalled);
    CHECK(unresolved.first_numerical_failure.has_value());
    CHECK(!unresolved.pressure_closure.witness && !unresolved.pressure_closure.requested_tolerance_met);

    const HelmholtzModel ethane(properties_support::ethane());
    for (const auto& [target, branch, expected] : {
        std::tuple{1e-3, DensityBranch::Vapor, 14U}, std::tuple{1e6, DensityBranch::Liquid, 8U}}) {
        core::Capture capture(true);
        const auto state = ethane.state_at_pressure(280, target, {1}, branch);
        (void)ethane.state(280, state.molar_density, {1});
        const auto count = [&](const char* name) {
            return std::count_if(capture.trace().spans.begin(), capture.trace().spans.end(),
                [&](const auto& span) { return std::string_view(span.name) == name; });
        };
        CHECK(count("wider_pressure") == 0);
        CHECK(count("pressure_series_residual") == expected);
    }
}

void p2_dense_density_admission() {
    using namespace epcsaft;
    const auto sentinel = [](const auto& trace) {
        return std::find_if(trace.events.begin(), trace.events.end(), [](const auto& event) {
            return std::string_view(event.name) == "density_spinodal_sentinel";
        });
    };
    const auto no_enumeration = [](const auto& trace) {
        return std::none_of(trace.events.begin(), trace.events.end(), [](const auto& event) {
            return std::string_view(event.name) == "density_full_enumeration";
        });
    };
    auto pure = properties_support::parameters(1);
    pure.segment_count = {1.0}; pure.sigma_constant = {3.8}; pure.dispersion_energy_over_k = {200.0};
    pure.molar_mass_kg_per_mol = {0.016};
    const HelmholtzModel hot(pure);
    const double rho = 0.6 / hot.packing_fraction_coefficient(600, {1.0});
    const auto state = hot.state(600, rho, {1.0});
    for (const auto anchor : {std::optional<double>{}, std::optional{rho}}) {
        core::Capture capture(true);
        const auto root = solve_density(hot, 600, state.pressure, {1.0}, DensityBranch::Liquid, anchor);
        CHECK(std::abs(root.molar_density - 39707.780593) <= 0.0005);
        CHECK(root.pressure_density_derivative > 0 && root.pressure_closure.requested_tolerance_met);
        const auto inspected = sentinel(capture.trace());
        CHECK(inspected != capture.trace().events.end() && inspected->values[2] <= 12);
    }
    auto charged = properties_support::aqueous_electrolyte();
    charged.segment_count[0] = 8.0; charged.sigma_constant[0] = 3.8;
    charged.dispersion_energy_over_k[0] = 200.0; charged.molar_mass_kg_per_mol[0] = 0.016;
    charged.sigma_term_component.clear(); charged.sigma_term_amplitude.clear(); charged.sigma_term_exponent.clear();
    charged.site_component.clear(); charged.site_multiplicity.clear(); charged.association_active.clear();
    charged.association_energy_over_k.clear(); charged.association_volume.clear();
    charged.k_ij.assign(9, 0.0);
    const HelmholtzModel electrolyte(charged);
    const std::vector<double> x{0.998, 0.001, 0.001};
    constexpr double t = 140, p = 344e6, screened = 5187.112786;
    core::Capture capture(true);
    const auto root = solve_density(electrolyte, t, p, x, DensityBranch::Liquid, {});
    CHECK(std::abs(root.molar_density - 4855.719877) <= 0.0005);
    CHECK(root.stable_root_count == 1 && root.pressure_closure.requested_tolerance_met);
    bool refused = false;
    try {
        (void)electrolyte.state_at_pressure(t, p, x, DensityBranch::Liquid, screened);
    } catch (const DensityStructureError& error) {
        refused = std::string_view(error.what()).find("density anchor on screened secondary liquid branch") == 0;
    }
    CHECK(refused && no_enumeration(capture.trace()));
}

void properties_p2() {
    p2_density_series();
    p2_cold_liquid_pressure();
    p2_decane_fallback();
    p2_dense_density_admission();

    {
        using namespace epcsaft;
        Parameters ideal_parameters;
        ideal_parameters.ideal_gas = true;
        ideal_parameters.molar_mass_kg_per_mol = {0.03007};
        ideal_parameters.charge_number = {0};
        policy::SolverOptions options;
        options.set(policy::density, 1e-15);
        const HelmholtzModel ideal(ideal_parameters, {}, {}, options);
        const double t = 300.0, p = GAS_CONSTANT_J_PER_MOL_K * t;
        const auto root = solve_density(ideal, t, p, {1}, DensityBranch::Vapor, {});
        CHECK(root.convergence.stop == core::Stop::converged && root.pressure_residual == 0.0);
        const auto batch = ideal.states({t}, {p}, {{1}}, true, DensityBranch::Vapor, false);
        CHECK(batch.status.at(0) == StateStatus::Available);
        const auto& state = batch.rows.at(0);
        CHECK(state && state->molar_density == 1.0 && state->pressure == p);
        CHECK(state && state->density_convergence && state->density_convergence->stop == core::Stop::converged);
        CHECK(state && state->density_pressure_closure && state->density_pressure_closure->requested_tolerance_met &&
            state->density_pressure_closure->signed_residual_pa == 0.0);
    }

    const auto associating_parameters = properties_support::associating_binary();
    epcsaft::HelmholtzModel associating(associating_parameters);
    {
        const double temperature = 330.0, volume = 6e-5;
        const std::vector<double> composition{0.3, 0.7};
        const auto at = associating.evaluate(temperature, volume, composition, epcsaft::DerivativeOrder::Hessian);
        const auto errors = associating.residual_coefficient_errors(
            {{temperature, volume, 0.3, 0.7}, {0.0, 1.0, 0.0, 0.0}}, at.site_fractions);
        const bool covered = errors[1] >= at.gradient_floor;
        recording_support::compare_custom("coefficient-volume-floor", "volume_derivative_error", "mol/m^3", errors[1],
            at.gradient_floor, "absolute", covered, "achieved-site-residual",
            recording_support::fields({model_inputs(associating_parameters, temperature, volume, composition)}));
        // #1000: the row's active segment count (10 x 4.5354) puts half the stored cap above that geometry's cap.
        const epcsaft::HelmholtzModel active(associating_parameters, {{epcsaft::ParameterFamily::SegmentCount, {0}}});
        const double rho = 0.5 * active.molar_density_upper_bound(temperature, composition);
        const auto center = active.evaluate(temperature, 1.0 / rho, composition, epcsaft::DerivativeOrder::Value);
        CHECK(recording_support::refusal([&] {
            (void)active.residual_coefficient_errors({{temperature, 1.0 / rho, 0.3, 0.7,
                10.0 * associating_parameters.segment_count[0]}}, center.site_fractions);
        }).find("packing fraction outside the fluid domain") != std::string::npos);
    }
    const auto record_zero_support = [&](const char* point,
                                         const epcsaft::HelmholtzModel& model,
                                         double temperature_value, double density_value,
                                         const std::vector<double>& composition) {
        const auto state = model.state(temperature_value, density_value, composition);
        const auto residuals = p2_association_residuals(
            temperature_value, 1.0 / density_value, composition,
            model.parameters(), state.site_fractions
        );
        double residual = 0.0;
        bool finite = finite_state_without_cp(state);
        for (const double value : state.site_fractions) finite = finite && std::isfinite(value);
        for (const double value : residuals) residual = std::max(residual, std::abs(value));
        recording_support::compare_custom(std::string("support-residual/") + point, "association_residual_infinity",
            "1", residual, 0.0, "absolute", residual <= 2e-13 && finite, "mass-action", recording_support::fields({
                model_inputs(model.parameters(), temperature_value, 1.0 / density_value, composition),
                recording_support::field("support", point),
                recording_support::field("site_fractions", state.site_fractions),
            }));
    };
    const std::array<std::vector<double>, 2> supports = {{{1.0, 0.0}, {0.0, 1.0}}};
    for (std::size_t support = 0; support < supports.size(); ++support) {
        const auto& composition = supports[support];
        constexpr double temperature = 300.0;
        constexpr double density = 5000.0;
        const auto state = associating.state(temperature, density, composition);
        const auto residuals = p2_association_residuals(
            temperature, 1.0 / density, composition,
            associating.parameters(), state.site_fractions
        );
        double residual = 0.0;
        bool finite = finite_state_without_cp(state);
        for (const double value : state.site_fractions) finite = finite && std::isfinite(value);
        for (const double value : residuals) residual = std::max(residual, std::abs(value));
        double gradient_floor = 0.0;
        const auto series = epcsaft::properties::density_volume_taylor(associating, temperature, density, composition, gradient_floor);
        const auto tape = associating.evaluate(temperature, 1.0 / density, composition, epcsaft::DerivativeOrder::Hessian);
        const double expected_floor = p2_pressure_slope_floor_reference(
            temperature, 1.0 / density, composition,
            associating.parameters(), state.site_fractions
        );
        const auto inputs = recording_support::fields({
            model_inputs(associating.parameters(), temperature, 1.0 / density, composition),
            recording_support::field("support", support),
            recording_support::field("site_fractions", state.site_fractions),
            recording_support::field("association_floor", gradient_floor),
            recording_support::field("expected_floor", expected_floor),
        });
        const auto point = std::to_string(support);
        const std::array<double, 2> calculated{series.c[1], 2.0 * series.c[2]};
        const std::array<double, 2> reference{tape.gradient[1], tape.hessian[tape.gradient.size() + 1]};
        for (std::size_t k = 0; k < calculated.size(); ++k)
            recording_support::compare("support-series/" + point + "/" + std::to_string(k + 1), "volume_derivative",
                "1", calculated[k], reference[k], recording_support::Rule::ReferenceOrOne, 0.0, 1e-12,
                "independent-tape", inputs);
        recording_support::compare_custom(std::string("support-residual/") + point, "association_residual_infinity",
            "1", residual, 0.0, "absolute", residual <= 2e-13 && finite, "mass-action", inputs);
        const double floor_scale = std::max(expected_floor, 1.0e-300);
        const double floor_error = std::abs(gradient_floor - expected_floor);
        const bool floor_ok = floor_error <= 1.0e-6 * floor_scale;
        recording_support::compare_custom(std::string("support-floor/") + point, "gradient_floor", "1", gradient_floor,
            expected_floor, "relative", floor_ok, "mass-action-residual-bound", inputs);
    }
    record_zero_support(
        "aqueous-zero-ion", epcsaft::HelmholtzModel(properties_support::aqueous_electrolyte()),
        298.15, 5000.0, {1.0, 0.0, 0.0}
    );
    record_zero_support(
        "nine-zero-ion", epcsaft::HelmholtzModel(properties_support::nine_species()),
        313.15, 5000.0, {0.80, 0.10, 0.05, 0.02, 0.02, 0.005, 0.0, 0.005, 0.0}
    );

    const std::array<double, 5> association_trace = {
        1e-2, 1e-3, 1e-4, 1e-5, 0.0
    };
    std::array<double, 5> trace_to_zero_errors{};
    const auto zero_derivatives = associating.evaluate(
        300.0, 1.0 / 5000.0, {1.0, 0.0}, epcsaft::DerivativeOrder::Hessian
    );
    for (std::size_t trace_index = 0; trace_index < association_trace.size(); ++trace_index) {
        const double trace = association_trace[trace_index];
        const std::vector<double> composition = {1.0 - trace, trace};
        const auto state = associating.state(300.0, 5000.0, composition);
        const auto derivatives = associating.evaluate(
            300.0, 1.0 / 5000.0, composition, epcsaft::DerivativeOrder::Hessian
        );
        const auto reference = properties_support::reference_tensor(
            associating.parameters(), 300.0, 1.0 / 5000.0, composition,
            state.site_fractions
        );
        double hessian_error = 0.0;
        double trace_to_zero_error = 0.0;
        for (std::size_t index = 0; index < derivatives.hessian.size(); ++index) {
            hessian_error = std::max(
                hessian_error,
                std::abs(derivatives.hessian[index] - reference.hessian[index])
                    / std::max(1.0, std::abs(reference.hessian[index]))
            );
            trace_to_zero_error = std::max(
                trace_to_zero_error,
                std::abs(derivatives.hessian[index] - zero_derivatives.hessian[index])
                    / std::max(1.0, std::abs(zero_derivatives.hessian[index]))
            );
        }
        trace_to_zero_errors[trace_index] = trace_to_zero_error;
        const auto point = std::to_string(trace);
        recording_support::compare(std::string("support-hessian/") + point, "relative_hessian_error", "1",
            hessian_error, 0.0, recording_support::Rule::Absolute, 1e-12, 0.0, "AD-reference",
            recording_support::fields({
                model_inputs(associating.parameters(), 300.0, 1.0 / 5000.0, composition),
                recording_support::field("trace_amount", trace),
                recording_support::field("trace_to_zero_error", trace_to_zero_error),
                recording_support::field("scaled_trace_to_zero_error",
                    trace == 0.0 ? 0.0 : trace_to_zero_error / trace),
            }));
    }
    const bool trace_refines = trace_to_zero_errors[0] >= trace_to_zero_errors[1]
        && trace_to_zero_errors[1] >= trace_to_zero_errors[2]
        && trace_to_zero_errors[2] >= trace_to_zero_errors[3]
        && trace_to_zero_errors[3] >= trace_to_zero_errors[4];
    recording_support::compare_custom("support-hessian/trace-to-zero", "refinement", "bool", trace_refines ? 1.0 : 0.0,
        1.0, "absolute", trace_refines, "scaled-trace-ladder", recording_support::fields({
            recording_support::field("trace_errors", std::vector<double>(
                trace_to_zero_errors.begin(), trace_to_zero_errors.end())),
            recording_support::field("terminal_error", trace_to_zero_errors.back()),
            recording_support::field("scaled_terminal_error",
                trace_to_zero_errors[3] / association_trace[3]),
        }));

    const std::vector<double> action_composition = {0.4, 0.6};
    const std::array<P2AssociationDirection, 3> directions = {
        P2AssociationDirection::Temperature,
        P2AssociationDirection::Volume,
        P2AssociationDirection::AssociationEnergy
    };
    const std::array<const char*, 3> direction_names = {
        "temperature", "volume", "association-energy"
    };
    const std::array<double, 3> direction_steps = {
        1e-3, 1.0 / 5000.0 * 1e-3, 1e-3
    };
    const auto action_state = associating.state(300.0, 5000.0, action_composition);
    for (std::size_t index = 0; index < directions.size(); ++index) {
        std::vector<epcsaft::ActiveParameter> active;
        if (directions[index] == P2AssociationDirection::AssociationEnergy) {
            active.push_back({epcsaft::ParameterFamily::AssociationEnergyOverK, {1, 4}});
        }
        const epcsaft::HelmholtzModel production_model(
            associating_parameters, active
        );
        const auto production = production_model.evaluate(
            300.0, 1.0 / 5000.0, action_composition, epcsaft::DerivativeOrder::Hessian
        );
        const auto reference = properties_support::reference_tensor(
            associating_parameters, 300.0, 1.0 / 5000.0, action_composition,
            action_state.site_fractions, active
        );
        const std::size_t coordinate = directions[index] == P2AssociationDirection::Temperature
            ? 0 : directions[index] == P2AssociationDirection::Volume
                ? 1 : 2 + action_composition.size();
        const double production_error = std::abs(
            production.hessian[coordinate * production.gradient.size() + coordinate]
            - reference.hessian[coordinate * reference.gradient.size() + coordinate]
        ) / std::max(1.0, std::abs(reference.hessian[coordinate * reference.gradient.size() + coordinate]));
        const auto action = p2_association_conditioning(
            300.0, 1.0 / (1.0 / 5000.0), action_composition,
            associating.parameters(), action_state.site_fractions
        );
        const bool action_ok = production_error <= 1e-10
            && action.rank == action_state.site_fractions.size()
            && std::isfinite(action.pivot_ratio)
            && action.pivot_ratio > epcsaft::policy::ASSOCIATION_JACOBIAN_CONDITION.value;
        const auto inputs = recording_support::fields({
            model_inputs(associating.parameters(), 300.0, 1.0 / 5000.0, action_composition),
            recording_support::field("direction", direction_names[index]),
            recording_support::field("production_hessian_coordinate", coordinate),
            recording_support::field("production_reference_error", production_error),
            recording_support::field("step", direction_steps[index]),
            recording_support::field("rank", action.rank),
            recording_support::field("pivot_ratio", action.pivot_ratio),
        });
        recording_support::compare_custom(std::string("association-action/") + direction_names[index],
            "production_action_error", "1", production_error, 0.0, "absolute", action_ok, "production-vs-raw-residual",
            inputs);
    }

    const auto dense_state = associating.state_at_pressure(
        353.15, 1e5, {0.25, 0.75}, epcsaft::DensityBranch::Liquid);
    const double dense_pressure_closure = std::abs(dense_state.pressure - 1e5) / 1e5;
    recording_support::compare("root-residual/associating-dense", "relative_pressure_residual", "1",
        dense_pressure_closure, 0.0, recording_support::Rule::Absolute, 1e-10, 0.0, "density-publication",
        recording_support::fields({
            model_inputs(associating.parameters(), 353.15, 1.0 / dense_state.molar_density, {0.25, 0.75}),
            recording_support::field("P_star", 1e5),
            recording_support::field("P_published", dense_state.pressure),
        }));

    epcsaft::HelmholtzModel ethane(properties_support::ethane());
    constexpr double temperature = 200.0;
    constexpr double pressure = properties_support::ethane_two_root_pressure;
    const std::vector<double> composition = {1.0};
    const auto vapor_root = epcsaft::solve_density(
        ethane, temperature, pressure, composition, epcsaft::DensityBranch::Vapor, std::nullopt
    );
    const auto liquid_root = epcsaft::solve_density(
        ethane, temperature, pressure, composition, epcsaft::DensityBranch::Liquid, std::nullopt
    );
    epcsaft::DensityRoot sibling;
    const auto paired_vapor = epcsaft::solve_density(
        ethane, temperature, pressure, composition, epcsaft::DensityBranch::Vapor, std::nullopt, &sibling
    );
    const auto sibling_state = ethane.state(temperature, sibling.molar_density, composition);
    const double sibling_residual = std::abs(sibling_state.pressure - pressure)
        / (sibling.molar_density * epcsaft::GAS_CONSTANT_J_PER_MOL_K * temperature);
    const bool sibling_refined = close(paired_vapor.molar_density, vapor_root.molar_density, 1e-10)
        && close(sibling.molar_density, liquid_root.molar_density, 1e-10)
        && sibling.branch == epcsaft::DensityBranch::Liquid && sibling.stable_root_count == 2
        && paired_vapor.branch == epcsaft::DensityBranch::Vapor && paired_vapor.stable_root_count == 2
        && sibling_state.pressure_density_derivative > 0.0 && sibling_residual <= 1e-12;
    recording_support::compare("root-sibling/liquid", "molar_density", "mol/m3", sibling.molar_density,
        liquid_root.molar_density, recording_support::Rule::ReferenceOrOne, 0.0, 1e-10, "pressure-closure",
        recording_support::fields({
            model_inputs(ethane.parameters(), temperature, 1.0 / sibling.molar_density, composition),
            recording_support::field("P_star", pressure), recording_support::field("reduced_residual", sibling_residual)}));
    CHECK(sibling_refined);
    const auto vapor_state = ethane.state_at_pressure(
        temperature, pressure, composition, epcsaft::DensityBranch::Vapor
    );
    const auto liquid_state = ethane.state_at_pressure(
        temperature, pressure, composition, epcsaft::DensityBranch::Liquid
    );
    const std::array<const epcsaft::DensityRoot*, 2> roots = {&vapor_root, &liquid_root};
    const std::array<const epcsaft::State*, 2> states = {&vapor_state, &liquid_state};
    const std::array<const char*, 2> names = {"vapor", "liquid"};
    const std::array<epcsaft::DensityBranch, 2> branches = {
        epcsaft::DensityBranch::Vapor, epcsaft::DensityBranch::Liquid
    };
    for (std::size_t index = 0; index < roots.size(); ++index) {
        const auto& root = *roots[index];
        const auto& state = *states[index];
        const auto root_state = ethane.state(temperature, root.molar_density, composition);
        const double root_pressure = root_state.pressure - pressure;
        const auto inputs = recording_support::fields({
            model_inputs(ethane.parameters(), temperature, 1.0 / root.molar_density, composition),
            recording_support::field("P_star", pressure),
            recording_support::field("requested_branch", names[index]),
            recording_support::field("stable_root_count", root.stable_root_count.value_or(0)),
            recording_support::field("density", root.molar_density),
            recording_support::field("root_pressure_residual_Pa", root.pressure_residual),
            recording_support::field("reduced_convergence_residual", root.convergence.residual),
            recording_support::field("pressure_density_derivative", root_state.pressure_density_derivative),
            recording_support::field("D", root_state.pressure_density_derivative
                / (epcsaft::GAS_CONSTANT_J_PER_MOL_K * temperature)),
            recording_support::field("stop", epcsaft::core::stop_name(root.convergence.stop)),
            recording_support::field("criterion", root.convergence.criterion->name),
            recording_support::field("association_rank", std::size_t{0}),
            recording_support::field("association_pivot_ratio", 1.0),
        });
        recording_support::compare(std::string("root-residual/") + names[index], "pressure_residual", "Pa",
            root.pressure_residual, root_pressure, recording_support::Rule::Absolute, 1e-7, 0.0, "state-replay", inputs);
        recording_support::compare(std::string("root-convergence/") + names[index], "reduced_residual", "1",
            root.convergence.residual, 0.0, recording_support::Rule::Absolute, 1e-12, 0.0, "density-policy", inputs);
        const double reuse_error = std::abs(state.molar_density - root.molar_density);
        const bool metadata = root.branch == branches[index]
            && root.stable_root_count == std::optional<std::size_t>{2}
            && state.density_branch == branches[index]
            && state.stable_root_count == std::optional<std::size_t>{2}
            && reuse_error <= 1e-12 * std::max(1.0, root.molar_density);
        const auto metadata_inputs = recording_support::fields({
            inputs,
            recording_support::field("state_branch", names[index]),
            recording_support::field("state_count", state.stable_root_count.value_or(0)),
            recording_support::field("state_density", state.molar_density),
            recording_support::field("density_reuse_error", reuse_error),
        });
        recording_support::compare(std::string("root-metadata/") + names[index], "molar_density", "mol/m3",
            state.molar_density, root.molar_density, recording_support::Rule::ReferenceOrOne, 0.0, 1e-12,
            "state-propagation", metadata_inputs);
        CHECK(metadata);
    }

    const bool ambiguous = recording_support::refusal([&] {
        (void)epcsaft::solve_density(ethane, temperature, pressure, composition, epcsaft::DensityBranch::Unspecified,
            std::nullopt);
    }).find("ambiguous") != std::string::npos;
    recording_support::compare_custom("density-selection/ambiguous", "selected", "bool", ambiguous ? 1.0 : 0.0, 1.0,
        "absolute", ambiguous, "bounded-scan", recording_support::fields({
            recording_support::field("T", temperature),
            recording_support::field("P_star", pressure),
            recording_support::field("requested_branch", "unspecified"),
            recording_support::field("stable_root_count", 2U),
            recording_support::field("outcome", "ambiguous"),
        }));

    constexpr double coalescing_temperature = 320.0;
    const double coalescing_upper = ethane.molar_density_upper_bound(
        coalescing_temperature, composition
    ) * epcsaft::policy::DENSITY_UPPER_FRACTION.value;
    double coalescing_pressure = 1e6;
    double coalescing_density = 0.0;
    for (std::size_t iteration = 0; iteration < 40; ++iteration) {
        const double ideal_density = coalescing_pressure
            / (epcsaft::GAS_CONSTANT_J_PER_MOL_K * coalescing_temperature);
        const double lower_density = ideal_density
            * epcsaft::policy::DENSITY_LOWER_FRACTION.value;
        coalescing_density = std::exp(
            std::log(lower_density) + 0.5
            * (std::log(coalescing_upper) - std::log(lower_density))
        );
        coalescing_pressure = ethane.state(
            coalescing_temperature, coalescing_density, composition
        ).pressure;
    }
    const auto coalescing_root = epcsaft::solve_density(
        ethane, coalescing_temperature, coalescing_pressure, composition,
        epcsaft::DensityBranch::Vapor,
        std::nullopt
    );
    const double coalescing_alignment = std::abs(
        coalescing_root.molar_density - coalescing_density
    ) / std::max(1.0, coalescing_density);
    const bool coalesced = close(
        coalescing_root.molar_density, coalescing_density, 1e-12
    ) && coalescing_root.stable_root_count == std::optional<std::size_t>{1};
    recording_support::compare_custom("root-coalescing/grid", "grid_alignment", "1", coalescing_alignment, 0.0,
        "absolute", coalesced, "bounded-scan", recording_support::fields({
            recording_support::field("T", coalescing_temperature),
            recording_support::field("P_star", coalescing_pressure),
            recording_support::field("grid_index", std::size_t{20}),
            recording_support::field("grid_density", coalescing_density),
            recording_support::field("root_density", coalescing_root.molar_density),
            recording_support::field("stable_root_count",
                coalescing_root.stable_root_count.value_or(0)),
        }));

    const auto supercritical_vapor = ethane.state_at_pressure(
        320.0, 1e6, composition, epcsaft::DensityBranch::Vapor
    );
    const auto supercritical_liquid = ethane.state_at_pressure(
        320.0, 1e6, composition, epcsaft::DensityBranch::Liquid
    );
    const auto supercritical_root = epcsaft::solve_density(
        ethane, 320.0, 1e6, composition, epcsaft::DensityBranch::Vapor, std::nullopt
    );
    const auto supercritical_inputs = recording_support::fields({
        model_inputs(ethane.parameters(), 320.0, 1.0 / supercritical_vapor.molar_density, composition),
        recording_support::field("P", 1e6),
        recording_support::field("vapor_density", supercritical_vapor.molar_density),
        recording_support::field("liquid_density", supercritical_liquid.molar_density),
        recording_support::field("root_density", supercritical_root.molar_density),
        recording_support::field("root_branch", "unspecified"),
        recording_support::field("root_count", supercritical_root.stable_root_count.value_or(0)),
        recording_support::field("state_branch", "unspecified"),
        recording_support::field("state_count", supercritical_vapor.stable_root_count.value_or(0)),
    });
    recording_support::compare("single-metadata/root", "molar_density", "mol/m3", supercritical_root.molar_density,
        supercritical_vapor.molar_density, recording_support::Rule::ReferenceOrOne, 0.0, 1e-12, "single-root",
        supercritical_inputs);
    CHECK(supercritical_root.branch == epcsaft::DensityBranch::Unspecified && supercritical_root.stable_root_count == std::optional<std::size_t>{1} && supercritical_vapor.density_branch == epcsaft::DensityBranch::Unspecified && supercritical_vapor.stable_root_count == std::optional<std::size_t>{1} && supercritical_liquid.density_branch == epcsaft::DensityBranch::Unspecified && supercritical_liquid.stable_root_count == std::optional<std::size_t>{1} && supercritical_vapor.requested_density_branch == epcsaft::DensityBranch::Vapor && supercritical_liquid.requested_density_branch == epcsaft::DensityBranch::Liquid && supercritical_vapor.returned_density_branch() == epcsaft::DensityBranch::Unspecified && supercritical_liquid.returned_density_branch() == epcsaft::DensityBranch::Unspecified && !supercritical_vapor.density_branch_mismatch() && !supercritical_liquid.density_branch_mismatch());

    const auto cold_vapor = ethane.state_at_pressure(
        280.0, 1e6, composition, epcsaft::DensityBranch::Vapor
    );
    const auto cold_liquid = ethane.state_at_pressure(
        280.0, 1e6, composition, epcsaft::DensityBranch::Liquid
    );
    const auto anchored_vapor = ethane.state_at_pressure(
        280.0, 1e6, composition, epcsaft::DensityBranch::Vapor,
        cold_vapor.molar_density
    );
    const auto anchored_liquid = ethane.state_at_pressure(
        280.0, 1e6, composition, epcsaft::DensityBranch::Liquid,
        cold_liquid.molar_density
    );
    const auto anchor_inputs = recording_support::fields({
        recording_support::field("T", 280.0), recording_support::field("P", 1e6),
        recording_support::field("requested_branch", "vapor/liquid"),
        recording_support::field("returned_branch", "vapor/liquid"),
        recording_support::field("stable_root_count", "absent"),
        recording_support::field("envelope_log_half_width",
            epcsaft::policy::DENSITY_ANCHOR_LOG_WINDOW.value),
        recording_support::field("scan_intervals",
            static_cast<std::size_t>(epcsaft::policy::DENSITY_ANCHOR_SCAN_INTERVALS.value)),
        recording_support::field("cold_vapor_density", cold_vapor.molar_density),
        recording_support::field("cold_liquid_density", cold_liquid.molar_density),
        recording_support::field("vapor_density", anchored_vapor.molar_density),
        recording_support::field("liquid_density", anchored_liquid.molar_density),
        recording_support::field("vapor_reduced_residual",
            anchored_vapor.density_convergence->residual),
        recording_support::field("liquid_reduced_residual",
            anchored_liquid.density_convergence->residual),
        recording_support::field("association_rank", std::size_t{0}),
        recording_support::field("association_pivot_ratio", 1.0),
    });
    recording_support::compare("anchor/vapor", "molar_density", "mol/m3", anchored_vapor.molar_density,
        cold_vapor.molar_density, recording_support::Rule::ReferenceOrOne, 0.0, 1e-12, "local-continuation",
        anchor_inputs);
    recording_support::compare("anchor/liquid", "molar_density", "mol/m3", anchored_liquid.molar_density,
        cold_liquid.molar_density, recording_support::Rule::ReferenceOrOne, 0.0, 1e-12, "local-continuation",
        anchor_inputs);

    // The certificate covers only the offered local window, including its final bracket.
    for (const double offset : {-1e-11, 1e-13}) {
        const double offered=cold_vapor.molar_density*std::exp(-epcsaft::policy::DENSITY_ANCHOR_LOG_WINDOW.value+offset);
        const double edge=offered*std::exp(epcsaft::policy::DENSITY_ANCHOR_LOG_WINDOW.value);
        bool returned=false, confined=false;
        double density=0.0, bracket_lower=0.0, bracket_upper=0.0, residual=0.0;
        epcsaft::core::Capture capture(true);
        try {
            const auto root=epcsaft::solve_density(ethane,280.0,1e6,composition,epcsaft::DensityBranch::Vapor,offered);
            returned=true; density=root.molar_density; residual=root.convergence.residual;
            confined=density<=edge&&close(density,cold_vapor.molar_density,1e-10);
            for(const auto& event:capture.trace().events)
                if(std::string(event.name)=="density_root_bracket") {
                    bracket_lower=event.values[0]; bracket_upper=event.values[1];
                    confined=confined&&event.values[1]<=edge;
                }
        } catch(const std::runtime_error&) {}
        const bool inside=offset>0.0, ok=inside ? returned&&confined : !returned;
        recording_support::compare_custom(std::string("anchor/window-edge/")+(offset>0.0?"inside":"outside"),
            "admitted", "bool", returned?1.0:0.0, inside?1.0:0.0, "absolute", ok, "local-window",
            recording_support::fields({anchor_inputs,
                recording_support::field("offered_density",offered),recording_support::field("upper_edge",edge),
                recording_support::field("offset",offset),recording_support::field("returned_density",density),
                recording_support::field("bracket_lower",bracket_lower),recording_support::field("bracket_upper",bracket_upper),
                recording_support::field("residual",residual)}));
    }

    // An above-critical isotherm cannot use positive slope tangents to certify no hidden loop.
    for(const double target:{1e6*(1-1e-6),1e6,1e6*(1+1e-6)}) {
        double lo=1.0,hi=2000.0;
        CHECK(ethane.state(320.0,lo,composition).pressure<target);
        CHECK(ethane.state(320.0,hi,composition).pressure>target);
        for(std::size_t i=0;i<100&&std::nextafter(lo,hi)<hi;++i) {
            const double mid=0.5*(lo+hi);
            (ethane.state(320.0,mid,composition).pressure<target?lo:hi)=mid;
        }
        const double reference=0.5*(lo+hi);
        for(const auto branch:{epcsaft::DensityBranch::Vapor,epcsaft::DensityBranch::Liquid}) {
            epcsaft::core::Capture capture(true);
            const auto root=epcsaft::solve_density(ethane,320.0,target,composition,branch,std::nullopt);
            bool fallback=false;
            for(const auto& event:capture.trace().events)
                fallback=fallback||(std::string(event.name)=="structured_broken"&&event.reason=="loop absence unresolved");
            const bool ok=fallback&&root.branch==epcsaft::DensityBranch::Unspecified&&root.stable_root_count==1
                &&root.pressure_density_derivative>0.0&&close(root.molar_density,reference,1e-10);
            recording_support::compare(std::string("sole-root/fallback/")+std::to_string(target)+
                (branch==epcsaft::DensityBranch::Vapor?"/vapor":"/liquid"),
                "molar_density", "mol/m3", root.molar_density, reference, recording_support::Rule::ReferenceOrOne, 0.0,
                1e-10, "fixed-density-bisection",
                recording_support::fields({recording_support::field("T",320.0),recording_support::field("P_star",target),
                    recording_support::field("fallback",fallback),recording_support::field("stable_root_count",root.stable_root_count.value_or(0)),
                    recording_support::field("slope",root.pressure_density_derivative)}));
            CHECK(ok);
        }
    }

    const auto association_anchor = associating.state_at_pressure(
        376.88, 101330.0, {0.1385, 0.8615}, epcsaft::DensityBranch::Liquid
    );
    bool branch_unreachable = false;
    bool typed_failure = false;
    epcsaft::core::Stop failure_stop = epcsaft::core::Stop::stalled;
    double failure_residual = 0.0;
    try {
        (void)associating.state_at_pressure(
            376.88, 101330.0, {0.99, 0.01}, epcsaft::DensityBranch::Liquid,
            association_anchor.molar_density
        );
    } catch (const epcsaft::core::ConvergenceFailure& error) {
        typed_failure = true;
        branch_unreachable = error.record.stop == epcsaft::core::Stop::left_domain;
        failure_stop = error.record.stop;
        failure_residual = error.record.residual;
    }
    const auto unreachable_inputs = recording_support::fields({
        recording_support::field("T", 376.88), recording_support::field("P", 101330.0),
        recording_support::field("anchor_x", std::vector<double>{0.1385, 0.8615}),
        recording_support::field("target_x", std::vector<double>{0.99, 0.01}),
        recording_support::field("anchor_density", association_anchor.molar_density),
        recording_support::field("typed_failure", typed_failure ? 1U : 0U),
        recording_support::field("stop", epcsaft::core::stop_name(failure_stop)),
        recording_support::field("residual", failure_residual),
        recording_support::field("envelope_log_half_width", epcsaft::policy::DENSITY_ANCHOR_LOG_WINDOW.value),
        recording_support::field("scan_intervals", static_cast<std::size_t>(epcsaft::policy::DENSITY_ANCHOR_SCAN_INTERVALS.value)),
    });
    recording_support::compare_custom("anchor/unreachable", "branch_reachable", "bool", branch_unreachable ? 1.0 : 0.0,
        1.0, "absolute", branch_unreachable && typed_failure, "local-continuation", unreachable_inputs);

    const bool invalid_anchor = recording_support::refusal([&] {
        (void)epcsaft::solve_density(ethane, temperature, pressure, composition, epcsaft::DensityBranch::Vapor, -1.0);
    }).find("invalid density anchor") != std::string::npos;
    recording_support::compare_custom("anchor-invalid/negative", "accepted", "bool", invalid_anchor ? 1.0 : 0.0, 1.0,
        "absolute", invalid_anchor, "trust-boundary", recording_support::fields({
            recording_support::field("T", temperature),
            recording_support::field("P_star", pressure),
            recording_support::field("anchor_density", -1.0),
            recording_support::field("outcome", "invalid-anchor"),
        }));

    struct P2ChainCase final {
        const epcsaft::HelmholtzModel* model;
        double temperature;
        double pressure;
        std::vector<double> composition;
        epcsaft::DensityBranch branch;
        const char* branch_name;
        const char* point;
        const char* quantity;
        const char* unit;
        bool enthalpy;
    };
    const std::array<double, 3> delta_temperatures = {1e-2, 3e-3, 1e-3};
    const std::array<P2ChainCase, 3> chain_cases = {{
        {&ethane, 320.0, 1e6, composition, epcsaft::DensityBranch::Vapor,
            "vapor", "one-root-density", "density_temperature_derivative", "mol/m3/K", false},
        {&ethane, 200.0, pressure, composition, epcsaft::DensityBranch::Liquid,
            "liquid", "multi-root-enthalpy", "residual_enthalpy_temperature_derivative", "J/mol/K", true},
        {&associating, 313.15, 1e5, {0.1385, 0.8615}, epcsaft::DensityBranch::Liquid,
            "liquid", "associating-enthalpy", "residual_enthalpy_temperature_derivative", "J/mol/K", true},
    }};
    const auto record_chain = [&](const char* point, const char* quantity,
                                  const char* unit, double temperature_value,
                                  double pressure_value,
                                  const char* requested_branch,
                                  double delta_temperature,
                                  const P2PressureChain& chain) {
        const bool ok = close(chain.measured, chain.predicted, 5e-6)
            && chain.pressure_density_derivative > 0.0
            && std::isfinite(chain.reduced_residual);
        recording_support::compare(std::string("fixed-pressure/") + point, quantity, unit, chain.measured,
            chain.predicted, recording_support::Rule::ReferenceOrOne, 0.0, 5e-6, "implicit-chain",
            recording_support::fields({
                recording_support::field("T", temperature_value),
                recording_support::field("P_star", pressure_value),
                recording_support::field("requested_branch", requested_branch),
                recording_support::field("returned_branch",
                    chain.branch == epcsaft::DensityBranch::Unspecified
                        ? "unspecified" : requested_branch),
                recording_support::field("stable_root_count", chain.stable_root_count),
                recording_support::field("P_rho", chain.pressure_density_derivative),
                recording_support::field("D", chain.pressure_density_derivative
                    / (epcsaft::GAS_CONSTANT_J_PER_MOL_K * temperature_value)),
                recording_support::field("reduced_residual", chain.reduced_residual),
                recording_support::field("association_rank", chain.association_rank),
                recording_support::field("association_pivot_ratio",
                    chain.association_pivot_ratio),
                recording_support::field("delta_T", delta_temperature),
            }));
        CHECK(ok);
    };
    for (const auto& item : chain_cases) {
        for (const double delta_temperature : delta_temperatures) {
            const auto chain = p2_fixed_pressure_chain(
                *item.model, item.temperature, item.pressure, item.composition,
                item.branch, delta_temperature, item.enthalpy
            );
            const std::string point = std::string(item.point) + "/"
                + std::to_string(delta_temperature);
            record_chain(point.c_str(), item.quantity, item.unit, item.temperature,
                item.pressure, item.branch_name, delta_temperature, chain);
        }
    }

    // #89: a van der Waals loop narrower than one 40-cell scan interval. The reference is
    // independent of solve_density: sign changes of P(T,rho)-P* on a 4000-point log grid at
    // fixed density, bisected to machine precision, classified by the analytic slope.
    // The 300 K state sits within 0.05 % of the liquid spinodal pressure: the liquid root lies
    // 1.1 % above the unstable one and the residual dip between them is far narrower than a cell.
    // The eighth state is 1e-4 K below the critical point: the negative-slope dip is about 0.002 wide
    // in log density, narrower than any fixed search width, and the pressure extrema differ by 0.021 Pa.
    // The ninth lies 7.4 Pa above it, near the vapor-side spinodal pressure: the vapor and unstable
    // roots are 3 mol/m3 apart (hence the denser reference grid) and the vapor root's residual
    // tolerance band is 0.05 mol/m3 wide, where a shared cell endpoint inside the band was once
    // reported as a third stable root. Near-tangent roots are compared at the solver's first-order
    // accuracy tol |d rho/d r| when that exceeds 1e-7 relative, and that accuracy must stay far
    // below the branch separation.
    // The final three inputs put the liquid root exactly on the former scan grid and one
    // pressure ULP on either side. A grid coincidence must not erase or duplicate a branch.
    struct LoopCase final {
        double temperature, pressure; std::size_t reference_points; const char* suffix = "";
        double reference_lower = 1000.0, reference_upper = 0.0;
    };
    const std::array<LoopCase, 13> loop_cases = {{
        {300.0, 3916073.568, 4000}, {305.0, 4758116.154, 4000}, {306.0, 4862786.389, 4000},
        {307.0, 4965901.440, 4000}, {308.0, 5067464.963, 4000}, {308.8, 5147500.0, 4000},
        {308.9, 5157549.110, 4000}, {308.9554032139963, 5163053.740696311, 4000},
        {308.95547769995335, 5163061.1390785752, 16000},
        {308.0, 5057915.461281232, 4000, "/grid"},
        {308.0, std::nextafter(5057915.461281232, 0.0), 4000, "/grid-below"},
        {308.0, std::nextafter(5057915.461281232, 1e7), 4000, "/grid-above"},
        // Residual-only stopping overshot its local sensitivity radius on the liquid branch.
        {308.9554732140194, 5163060.690898801, 1000, "/radius", 6380.0, 6400.0}}};
    for (const auto& item : loop_cases) {
        const double reference_upper = item.reference_upper > 0.0 ? item.reference_upper
            : ethane.molar_density_upper_bound(item.temperature, composition)
                * epcsaft::policy::DENSITY_UPPER_FRACTION.value;
        const auto residual_at = [&](double density) {
            return ethane.state(item.temperature, density, composition).pressure - item.pressure;
        };
        std::vector<std::pair<double, double>> references;
        double previous_density = item.reference_lower, previous_residual = residual_at(previous_density);
        for (std::size_t index = 1; index <= item.reference_points; ++index) {
            const double density = item.reference_lower * std::pow(reference_upper / item.reference_lower,
                                                     static_cast<double>(index) / static_cast<double>(item.reference_points));
            const double residual = residual_at(density);
            if (previous_residual * residual < 0.0) {
                double lower = previous_density, upper = density, lower_residual = previous_residual;
                for (std::size_t bisection = 0; bisection < 80; ++bisection) {
                    const double middle = 0.5 * (lower + upper), value = residual_at(middle);
                    if (lower_residual * value <= 0.0) upper = middle; else { lower = middle; lower_residual = value; }
                }
                const double root = 0.5 * (lower + upper);
                references.emplace_back(root, ethane.state(item.temperature, root, composition).pressure_density_derivative);
            }
            previous_density = density;
            previous_residual = residual;
        }
        CHECK(references.size() == 3 && references[0].second > 0.0 && references[1].second < 0.0
              && references[2].second > 0.0);
        const std::string label = std::to_string(item.temperature) + item.suffix;
        const auto loop_inputs = recording_support::fields({
            recording_support::field("T", item.temperature), recording_support::field("P_star", item.pressure),
            recording_support::field("reference_vapor", references[0].first),
            recording_support::field("reference_unstable", references[1].first),
            recording_support::field("reference_liquid", references[2].first),
            recording_support::field("loop_log_width", std::log(references[2].first / references[0].first)),
        });
        const std::array<std::pair<epcsaft::DensityBranch, const char*>, 2> branches = {{
            {epcsaft::DensityBranch::Vapor, "loop-vapor/"}, {epcsaft::DensityBranch::Liquid, "loop-liquid/"}}};
        for (std::size_t side = 0; side < 2; ++side) {
            const auto root = epcsaft::solve_density(
                ethane, item.temperature, item.pressure, composition, branches[side].first, std::nullopt);
            const double reference = references[side == 0 ? 0 : 2].first;
            const double accuracy = std::max(1e-7 * reference, epcsaft::policy::DENSITY_ROOT_RESIDUAL.value
                * root.convergence.amplification.value_or(0.0));
            CHECK(accuracy < 1e-2 * (references[2].first - references[0].first));
            const bool ok = std::abs(root.molar_density - reference) <= accuracy && root.branch == branches[side].first
                && root.stable_root_count == std::optional<std::size_t>{2} && root.pressure_density_derivative > 0.0
                && root.convergence.stop == epcsaft::core::Stop::converged;
            recording_support::compare(branches[side].second + label, "molar_density", "mol/m3", root.molar_density,
                reference, recording_support::Rule::Absolute, accuracy, 0.0, "independent-bisection",
                recording_support::fields({loop_inputs,
                    recording_support::field("stable_root_count", root.stable_root_count.value_or(0)),
                    recording_support::field("pressure_density_derivative", root.pressure_density_derivative),
                    recording_support::field("first_order_accuracy", epcsaft::policy::DENSITY_ROOT_RESIDUAL.value
                        * root.convergence.amplification.value_or(0.0))}));
            CHECK(ok);
        }
        const bool loop_ambiguous = recording_support::refusal([&] {
            (void)epcsaft::solve_density(ethane, item.temperature, item.pressure, composition,
                                         epcsaft::DensityBranch::Unspecified, std::nullopt);
        }).find("ambiguous") != std::string::npos;
        recording_support::compare_custom("loop-ambiguous/" + label, "selected", "bool", loop_ambiguous ? 1.0 : 0.0,
            1.0, "absolute", loop_ambiguous, "bounded-scan", loop_inputs);
        if (item.temperature != 308.8) continue;
        for (std::size_t side = 0; side < 2; ++side) {
            const auto batch = ethane.pressure_actions(item.temperature, item.pressure, composition,
                branches[side].first, {}, {epcsaft::PressureActionDirection{0.0, 1.0, {0.0}, {}}});
            const double reference = 1.0 / references[side == 0 ? 0 : 2].second;
            const bool ok = batch.density_status == epcsaft::PropertyActionStatus::Available
                && batch.density_action.size() == 1 && close(batch.density_action[0], reference, 1e-6);
            recording_support::compare(std::string("loop-action/") + (side == 0 ? "vapor" : "liquid"),
                "density_action", "mol/(m3 Pa)", batch.density_action.empty() ? 0.0 : batch.density_action[0],
                reference, recording_support::Rule::ReferenceOrOne, 0.0, 1e-6, "reciprocal-slope", loop_inputs);
            CHECK(ok);
        }
    }
    // Independently locate the vapor-side fold at 308 K from its analytic fixed-density slope.
    // A pressure indistinguishable from this maximum cannot certify two nonsingular branches.
    double fold_lower = 5000.0, fold_upper = 6400.0;
    CHECK(ethane.state(308.0, fold_lower, composition).pressure_density_derivative > 0.0);
    CHECK(ethane.state(308.0, fold_upper, composition).pressure_density_derivative < 0.0);
    for (std::size_t i = 0; i < 80; ++i) {
        const double middle = 0.5 * (fold_lower + fold_upper);
        if (ethane.state(308.0, middle, composition).pressure_density_derivative > 0.0)
            fold_lower = middle;
        else fold_upper = middle;
    }
    const auto fold = ethane.state(308.0, 0.5 * (fold_lower + fold_upper), composition);
    CHECK(std::abs(fold.pressure_density_derivative) < 1e-8);
    const auto liquid_sibling = epcsaft::solve_density(ethane, 308.0, fold.pressure, composition,
        epcsaft::DensityBranch::Liquid, std::nullopt);
    const auto vapor_fallback = ethane.state_at_pressure(308.0, fold.pressure, composition,
        epcsaft::DensityBranch::Vapor);
    const bool sibling_only = liquid_sibling.stable_root_count == 1 && vapor_fallback.stable_root_count == 1
        && liquid_sibling.molar_density > fold_upper && liquid_sibling.pressure_density_derivative > 0.0
        && vapor_fallback.molar_density == liquid_sibling.molar_density
        && vapor_fallback.returned_density_branch() == epcsaft::DensityBranch::Liquid;
    recording_support::compare_custom("fold-resolution/liquid-sibling", "separate_regular_root", "bool",
        sibling_only ? 1.0 : 0.0, 1.0,
        "absolute", sibling_only, "independent-slope-bisection", recording_support::fields({
            recording_support::field("T", 308.0), recording_support::field("P_star", fold.pressure),
            recording_support::field("fold_density", fold.molar_density),
            recording_support::field("fold_bracket_lower", fold_lower),
            recording_support::field("fold_bracket_upper", fold_upper),
            recording_support::field("pressure_density_derivative", fold.pressure_density_derivative)}));

    // #391: Gross & Sadowski (2001) propylene at its coexistence pressure. The last cold-scan cell,
    // 9394-27094 mol/m3, has negative slopes at both ends (spinodals 14133 and 24347 mol/m3) but its
    // pressure rises through the target; the liquid root inside it was once discarded. References
    // are independent bisections of P(rho)-P* inside each positive-slope interval.
    auto propylene_parameters = properties_support::parameters(1);
    propylene_parameters.segment_count[0] = 1.9597;
    propylene_parameters.sigma_constant[0] = 3.5356;
    propylene_parameters.dispersion_energy_over_k[0] = 207.19;
    propylene_parameters.molar_mass_kg_per_mol[0] = 0.042081;
    epcsaft::HelmholtzModel propylene(propylene_parameters);
    constexpr double cold_temperature = 87.48019017432647, cold_pressure = 7.837213701088098e-4;
    const auto bisect = [&](double lower, double upper) {
        for (std::size_t i = 0; i < 200 && std::nextafter(lower, upper) < upper; ++i) {
            const double middle = 0.5 * (lower + upper);
            (propylene.state(cold_temperature, middle, composition).pressure < cold_pressure ? lower : upper) = middle;
        }
        return lower;
    };
    const std::array<double, 2> cold_references = {bisect(1e-7, 1e-5), bisect(15000.0, 24000.0)};
    const auto cold_inputs = recording_support::fields({recording_support::field("T", cold_temperature),
        recording_support::field("P_star", cold_pressure), recording_support::field("reference_vapor", cold_references[0]),
        recording_support::field("reference_liquid", cold_references[1])});
    for (std::size_t side = 0; side < 2; ++side) {
        const double reference = cold_references[side];
        bool ok = propylene.state(cold_temperature, reference, composition).pressure_density_derivative > 0.0;
        double density = 0.0;
        for (const auto anchor : {std::optional<double>{}, std::optional<double>{reference}}) {
            const auto root = epcsaft::solve_density(propylene, cold_temperature, cold_pressure, composition,
                                                     side ? epcsaft::DensityBranch::Liquid : epcsaft::DensityBranch::Vapor, anchor);
            ok = ok && std::abs(root.molar_density - reference) <= std::max(1e-7 * reference,
                    epcsaft::policy::DENSITY_ROOT_RESIDUAL.value * root.convergence.amplification.value_or(0.0))
                && root.branch == (side ? epcsaft::DensityBranch::Liquid : epcsaft::DensityBranch::Vapor)
                && root.pressure_density_derivative > 0.0
                && (anchor || root.stable_root_count == std::optional<std::size_t>{2});
            if (!anchor) density = root.molar_density;
        }
        recording_support::compare(std::string("hidden-crossing/") + (side ? "liquid" : "vapor"), "molar_density",
            "mol/m3", density, reference, recording_support::Rule::Absolute, 1e-7 * reference, 0.0,
            "independent-bisection", cold_inputs);
        CHECK(ok);
    }
    const bool cold_ambiguous = recording_support::refusal([&] {
        (void)epcsaft::solve_density(propylene, cold_temperature, cold_pressure, composition,
                                     epcsaft::DensityBranch::Unspecified, std::nullopt);
    }).find("ambiguous") != std::string::npos;
    recording_support::compare_custom("hidden-crossing/ambiguous", "selected", "bool", cold_ambiguous ? 1.0 : 0.0, 1.0,
        "absolute", cold_ambiguous, "bounded-scan", cold_inputs);
}

}  // namespace properties_checks
