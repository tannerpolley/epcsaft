// Issue 224: manufactured calorics on the Gross (2001) methane/ethane and propane packets.
#include "equilibrium_checks_shared.hpp"
#include "caloric_specification_inputs.hpp"
#include "caloric_specification_shared.hpp"
#include "solved_projection_checks.hpp"
#include "heat_capacity_adjoint_checks.hpp"
#include <cstdlib>
#include <filesystem>
namespace caloric_specification_checks {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
inline EquilibriumProblem condition(EquilibriumProblem p, bool h, double target, double seed) {
    p.temperature=FreeValue::variable(seed); p.solver_options.values[epcsaft::policy::row] = 1e-11;
    if(h) p.enthalpy_j=target; else p.entropy_j_per_k=target;
    return p;
}
inline EquilibriumResult recovered(const HelmholtzModel& m,const EquilibriumProblem& p,const EquilibriumResult& ref,
                      bool h,double seed,const std::string& id) {
    const double target=total(m,ref,h), feed=std::accumulate(p.feed.values.begin(),p.feed.values.end(),0.0);
    const auto request=condition(p,h,target,seed); const auto result=solve_equilibrium(m,request);
    if(!result.has_state()) throw std::runtime_error(id+": "+result.message);
    compare(id+"/T",*result.temperature,*ref.temperature,*ref.temperature,1e-8);
    compare(id+"/closure",total(m,result,h),target,feed*GAS_CONSTANT_J_PER_MOL_K*(h?*result.temperature:1),1e-10);
    for(std::size_t i=0;i<result.amounts.size();++i) compare(id+"/split-"+std::to_string(i),result.amounts[i],ref.amounts[i],feed,1e-9);
    for(std::size_t i=0;i<result.mole_fractions.size();++i) compare(id+"/x-"+std::to_string(i),result.mole_fractions[i],ref.mole_fractions[i],1,1e-8);
    return result;
}
void roundtrips() {
    const HelmholtzModel m(properties_support::neutral_binary(),{},records());
    auto p=binary();const auto base=solve_equilibrium(m,p);CHECK(base.has_state());
    const auto missing = std::filesystem::current_path() / "build/issue-1164/missing-ipopt-options.opt";
    CHECK(!std::filesystem::exists(missing));
    const char* const options_file = "EPCSAFT_IPOPT_OPTIONS_FILE";
    const auto set_options_file = [options_file](const char* value) {
#ifdef _WIN32
        return _putenv_s(options_file, value ? value : "");
#else
        return value ? setenv(options_file, value, 1) : unsetenv(options_file);
#endif
    };
    const char* setting = std::getenv(options_file);
    const auto previous = setting ? std::optional<std::string>(setting) : std::nullopt;
    CHECK(set_options_file(missing.string().c_str()) == 0);
    EquilibriumStart complete; complete.coordinates = base.coordinates;
    const auto failed = solve_equilibrium_starts(m, p, {complete}, {});
    CHECK(set_options_file(previous ? previous->c_str() : nullptr) == 0);
    CHECK(!failed.selected && failed.results[0]);
    const auto& diagnostic = *failed.results[0];
    const bool retained = diagnostic.diagnostic_options_file == missing.string()
        && diagnostic.solver_status == "UNASSIGNED"
        && diagnostic.ipopt_diagnostics && diagnostic.solver_settings.empty() && diagnostic.linear_solver.empty()
        && diagnostic.message.find("EPCSAFT_IPOPT_OPTIONS_FILE must name a readable regular file: " + missing.string()) != std::string::npos;
    recording_support::compare("ipopt-options/missing", "retained-diagnostics", "1", retained ? 1.0 : 0.0, 1.0,
        recording_support::Rule::Absolute, 0.0, 0.0, "driver-diagnostics",
        recording_support::fields({recording_support::field("cause", diagnostic.message),
            recording_support::field("options_file", diagnostic.diagnostic_options_file),
            recording_support::field("solver_status", diagnostic.solver_status)}));
    for(bool h:{true,false}) for(double n:{1.0,2.5}) {
        auto q=p;q.feed.values={0.5*n,0.5*n};const auto ref=solve_equilibrium(m,q);CHECK(ref.has_state());
        recovered(m,q,ref,h,165,(h?"PH1/":"PS1/")+std::to_string(n));
        for(std::size_t i=0;i<ref.amounts.size();++i) compare((h?"PH1/":"PS1/")+std::to_string(n)+"/amount-"+std::to_string(i),ref.amounts[i],n*base.amounts[i],n,1e-9);
    }
    // #610: the fixed-T seed at 240 K fails and the feed has only a vapor root there (phases_coincide before).
    recovered(m,p,base,true,240,"PH1/240");
    const HelmholtzModel pure(propane_parameters(),{},records(true));
    for(bool vapor:{false,true}) {
        auto q=equilibrium_support::flash(1);q.phases[0].kind=vapor?PhaseKind::Vapor:PhaseKind::Liquid;
        q.temperature=FreeValue::fixed(vapor?350:250);q.pressure=FreeValue::fixed(vapor?1e5:1e6);q.solver_options.values[epcsaft::policy::row] = 1e-11;
        const auto ref=solve_equilibrium(pure,q);CHECK(ref.has_state());
        for(bool h:{true,false}) recovered(pure,q,ref,h,vapor?330:240,(h?"PH2/":"PS2/")+std::string(vapor?"vapor":"liquid"));
    }
    auto sat=equilibrium_support::flash(1);sat.feed.values={2.5};sat.temperature=FreeValue::variable(300);
    sat.pressure=FreeValue::fixed(1e6);sat.solver_options.values[epcsaft::policy::row] = 1e-11;
    sat.phases.push_back(equilibrium_support::phase("V",PhaseKind::Vapor,AmountSpec::pinned(0)));
    auto ref=solve_equilibrium(pure,sat);CHECK(ref.has_state());ref.amounts={2.5*0.65,2.5*0.35};
    auto q=sat;q.phases[1].amount=AmountSpec{};
    const auto liquid=pure.state(*ref.temperature,ref.molar_densities[0],{1});
    const auto vapor=pure.state(*ref.temperature,ref.molar_densities[1],{1});
    const double hl=*liquid.caloric(epcsaft::PropertyObservable::TotalEnthalpy),hv=*vapor.caloric(epcsaft::PropertyObservable::TotalEnthalpy),sl=*liquid.caloric(epcsaft::PropertyObservable::TotalEntropy),sv=*vapor.caloric(epcsaft::PropertyObservable::TotalEntropy);
    for(bool h:{true,false}) {
        const auto result=recovered(pure,q,ref,h,300,h?"PH3":"PS3");
        for(std::size_t i=0;i<2;++i) CHECK(pure.state(*result.temperature,result.molar_densities[i],{1}).pressure_density_derivative>0);
        compare(std::string(h?"PH3":"PS3")+"/H-lever",(total(pure,result,true)/2.5-hl)/(hv-hl),0.35,1,1e-8);
        compare(std::string(h?"PH3":"PS3")+"/S-lever",(total(pure,result,false)/2.5-sl)/(sv-sl),0.35,1,1e-8);
    }
    // #579: Gross (2001) pure benzene and toluene, k_ij -0.003 from hda-pc-saft/1 (Yu 2026, Table 2), NASA Glenn (2002)
    // NASA9 calorics at 1 bar. The start 1.05 x 370 K lies above the dew point, so the fixed-T seed has no liquid; it
    // stops at its own budget and is discarded (66 -> 24).
    auto bt=properties_support::parameters(2);
    bt.segment_count={2.4653,2.8149};bt.sigma_constant={3.6478,3.7169};bt.dispersion_energy_over_k={287.35,285.69};
    bt.molar_mass_kg_per_mol={0.078114,0.092141};bt.k_ij[1]=bt.k_ij[2]=-0.003;
    ThermochemistryRecord nasa;nasa.standard_pressure=100000.0;
    for(auto a:std::vector<std::array<double,9>>{
            {-167734.0902,4404.50004,-37.1737791,0.1640509559,-0.0002020812374,1.307915264e-07,-3.4442841e-11,-10354.55401,216.9853345},
            {-287796.222,6133.94152,-45.7470676,0.1936895724,-0.0002304305304,1.459301178e-07,-3.7907961e-11,-23084.02499,269.3915042}}) {
        for(auto& v:a) v*=8.31451/GAS_CONSTANT_J_PER_MOL_K;  // the record's gas constant to the Engine's
        nasa.component_intervals.push_back({{200,1000,true,true,{IdealNASA9{a},100000}}});
    }
    projection::split(bt, nasa);
    projection::pinned_inventory();
    projection::property_selectors(compile_problem(m, p), base, diagnostic);
    const HelmholtzModel aromatics(bt,{},nasa);
    auto flash=binary();flash.temperature=FreeValue::fixed(370);flash.pressure=FreeValue::fixed(1e5);
    const auto at370=solve_equilibrium(aromatics,flash);CHECK(at370.has_state());
    const auto ph=recovered(aromatics,flash,at370,true,1.05*370,"PH5/benzene-toluene");
    CHECK(ph.iterations<=26);
}

namespace {
using Kind = SolvedStateObservableKind;

// Directions use the physical scale of T and P and unit log-composition / log-volume moves.
struct ChartDirection {
    std::vector<double> state, control;
};

void flash_row_derivatives(const CompiledSystem& c, const EquilibriumResult& r, const std::string& id) {
    constexpr double tolerance = 1e-6;
    const auto& point = r.coordinates;
    const auto at = c.prepare_values(point, true, nullptr);
    const auto n = point.size();
    const ChartDirection zero{std::vector<double>(n), std::vector<double>(c.control_width())};
    auto t = zero, p = zero;
    if (c.problem.temperature.free) t.state[c.primal_size - c.free_intensive_count] = at.temperature;
    else t.control[0] = at.temperature;
    if (c.problem.pressure.free) p.state[c.primal_size - 1] = at.pressure;
    else p.control[1] = at.pressure;
    std::vector<std::pair<std::string, ChartDirection>> directions{{"P", p}, {"T", t}};
    if (c.problem.pressure.free)
        for (std::size_t phase = 0; phase < c.shape.size(); ++phase) {
            auto v = zero;
            v.state[c.shape[phase].volume] = 1;
            directions.emplace_back("v" + std::to_string(phase), v);
            for (std::size_t species = 0; species < c.shape[phase].x.size(); ++species) {
                auto x = zero;
                x.state[c.shape[phase].x[species]] = 1;
                directions.emplace_back("x" + std::to_string(phase) + "-" + std::to_string(species), x);
            }
        }
    const auto series = [&](const ChartDirection& d, std::size_t order) {
        std::vector<std::vector<double>> path{point, d.state};
        if (order == 2) path.push_back(zero.state);
        return c.row_series(at, path, d.control, order).rows[order];
    };
    const auto center_P = series(p, 1), center_T = series(t, 1), pp = series(p, 2);
    const auto jacobian = c.jacobian_at(at);
    const auto perturb = [&](const ChartDirection& d, double step) {
        auto y = point;
        for (std::size_t i = 0; i < n; ++i) y[i] += step * d.state[i];
        auto q = c.declaration();
        q.temperature.value += step * d.control[0];
        q.pressure.value += step * d.control[1];
        auto system = compile_problem(*c.model, q);
        const auto state = system.prepare(y);
        return std::pair{system.evaluate_at(state).values, system.row_series(state, {y, p.state}, p.control, 1).rows[1]};
    };
    std::vector<std::size_t> rows;
    std::vector<std::vector<double>> hessians, constraints;
    for (std::size_t row = 0; row < c.rows.size(); ++row) if (caloric_row(c.rows[row].kind)) {
        rows.push_back(row);
        auto weights = std::vector<double>(c.rows.size());
        weights[row] = 1;
        hessians.push_back(c.hessian_at(at, weights));
        constraints.push_back(c.constraint_hessian_at(at, weights));
    }
    for (const auto& [label, d] : directions) {
        // Richardson extrapolation of two centered differences at fixed remaining chart coordinates.
        constexpr double step = 0.00025;
        const auto plus = perturb(d, step), minus = perturb(d, -step);
        const auto near_plus = perturb(d, step / 2), near_minus = perturb(d, -step / 2);
        auto both = d;
        for (std::size_t i = 0; i < n; ++i) both.state[i] += p.state[i];
        for (std::size_t i = 0; i < both.control.size(); ++i) both.control[i] += p.control[i];
        const auto dd = series(d, 2), dp = series(both, 2);
        const auto difference = [step](const auto& a, const auto& b, const auto& c, const auto& d, std::size_t row) {
            return (8 * (c[row] - d[row]) - (a[row] - b[row])) / (6 * step);
        };
        for (std::size_t k = 0; k < rows.size(); ++k) {
            const auto row = rows[k];
            const std::string tag = id + "/" + row_kind_name(c.rows[row].kind) + "/" + label;
            if (label == "P" || label == "T") {
                const double fd = difference(plus.first, minus.first, near_plus.first, near_minus.first, row);
                const double scale = std::max(1.0, std::abs(fd));
                compare(tag + "/gradient", (label == "P" ? center_P : center_T)[row], fd, scale, tolerance);
                if (label == "P" ? c.problem.pressure.free : c.problem.temperature.free) {
                    const double value = std::inner_product(d.state.begin(), d.state.end(), jacobian.begin() + row * n, 0.0);
                    compare(tag + "/jacobian", value, fd, scale, tolerance);
                }
            }
            const double fd = difference(plus.second, minus.second, near_plus.second, near_minus.second, row);
            const double scale = std::max(1.0, std::abs(fd));
            compare(tag + "/series-P", dp[row] - pp[row] - dd[row], fd, scale, tolerance);
            if (c.problem.pressure.free && (label != "T" || c.problem.temperature.free)) {
                const auto column = c.primal_size - 1;
                for (const auto* hessian : {&hessians[k], &constraints[k]}) {
                    const auto begin = hessian->begin() + column * n;
                    const double value = at.pressure * std::inner_product(d.state.begin(), d.state.end(), begin, 0.0);
                    compare(tag + (hessian == &hessians[k] ? "/hessian" : "/constraint-hessian"),
                        value, fd, scale, tolerance);
                }
            }
        }
    }
}
}

void flash_pairs() {
    constexpr double equivalence = 1e-10, derivative_tolerance = 1e-6;
    const HelmholtzModel pure(propane_parameters(), {}, records(true));
    const HelmholtzModel mixture(properties_support::neutral_binary(), {}, records());
    for (const std::string regime : {"liquid", "vapor", "supercritical", "binary", "pure-split"}) {
        const auto& model = regime == "binary" ? mixture : pure;
        auto base = regime == "binary" ? binary() : equilibrium_support::flash(1);
        const bool split = regime == "pure-split";
        if (regime != "binary") {
            base.temperature = FreeValue::fixed(split ? 300 : regime == "liquid" ? 250 : regime == "vapor" ? 350 : 420);
            base.pressure = FreeValue::fixed(regime == "vapor" ? 3e5 : regime == "supercritical" ? 5e6 : 1e6);
            if (regime == "vapor") base.phases[0].kind = PhaseKind::Vapor;
            if (split) {
                base.pressure = FreeValue::variable(1e6);
                base.phases.push_back(equilibrium_support::phase("V", PhaseKind::Vapor, AmountSpec::pinned(0.3)));
            }
        }
        base.solver_options.values[epcsaft::policy::row] = 1e-11;
        const auto tp = compile_problem(model, base);
        const auto reference = solve_compiled(tp);
        if (!reference.has_state()) throw std::runtime_error(regime + " reference: " + reference.message);
        const auto value = [&](Kind observable) { return reference.system_property(tp, observable).value.value(); };
        const double v = value(Kind::SystemVolume), u = value(Kind::SystemInternalEnergy);
        const double h = value(Kind::SystemEnthalpy), s = value(Kind::SystemEntropy);
        auto t = direction(tp), p = direction(tp);
        t.temperature_k = *reference.temperature;
        p.pressure_pa = *reference.pressure;
        for (const std::string pair : {"PV", "P-rho", "PU", "TH", "TS", "TU", "HS", "PH", "PS"}) {
            if (split && (pair == "PH" || pair == "PS")) continue;
            auto request = base;
            if (split) request.phases[1].amount = AmountSpec{};
            request.temperature = pair[0] == 'T' ? FreeValue::fixed(*reference.temperature) : FreeValue::variable(*reference.temperature * 1.01);
            request.pressure = pair[0] == 'P' ? FreeValue::fixed(*reference.pressure) : FreeValue::variable(*reference.pressure * 0.99);
            if (pair.find('V') != std::string::npos) request.volume_m3 = v;
            if (pair == "P-rho") request.volume_m3_per_mol = v / tp.feed_total;
            if (pair.find('U') != std::string::npos) request.internal_energy_j = u;
            if (pair.find('H') != std::string::npos) request.enthalpy_j = h;
            if (pair.find('S') != std::string::npos) request.entropy_j_per_k = s;
            const auto c = compile_problem(model, request);
            const auto solved = solve_compiled(c);
            const auto id = "S4/" + regime + "/" + pair;
            if (!solved.has_state()) throw std::runtime_error(id + ": " + solved.message);
            compare(id + "/T", *solved.temperature, *reference.temperature, *reference.temperature, equivalence);
            compare(id + "/P", *solved.pressure, *reference.pressure, *reference.pressure, equivalence);
            for (std::size_t i = 0; i < solved.amounts.size(); ++i)
                compare(id + "/amount-" + std::to_string(i), solved.amounts[i], reference.amounts[i], tp.feed_total, equivalence);
            if (solved.amounts.size() > 1) {
                const auto fraction = [](const auto& result) { return result.amounts[1] / sum(result.amounts); };
                compare(id + "/vapor-fraction", fraction(solved), split ? 0.3 : fraction(reference), fraction(reference), equivalence);
            }
            for (std::size_t i = 0; i < solved.mole_fractions.size(); ++i)
                compare(id + "/x-" + std::to_string(i), solved.mole_fractions[i], reference.mole_fractions[i], 1.0, equivalence);
            compare(id + "/rows", maximum_abs(solved.classified_residuals), 0, 1, epcsaft::policy::EQUILIBRIUM_ROW_RESIDUAL.value);
            if (split) continue;
            if (c.has_caloric_condition()) flash_row_derivatives(c, solved, id);
            auto map_direction = [&](const SolvedStateActionDirection& input) {
                auto d = direction(c);
                if (!request.temperature.free) d.temperature_k = input.temperature_k;
                if (!request.pressure.free) d.pressure_pa = input.pressure_pa;
                if (request.volume_m3) d.volume_m3 = action(tp, reference, {input}, Kind::SystemVolume);
                if (request.volume_m3_per_mol)
                    d.volume_m3_per_mol = action(tp, reference, {input}, Kind::SystemVolume) / tp.feed_total;
                if (request.internal_energy_j) d.internal_energy_j = action(tp, reference, {input}, Kind::SystemInternalEnergy);
                if (request.enthalpy_j) d.enthalpy_j = action(tp, reference, {input}, Kind::SystemEnthalpy);
                if (request.entropy_j_per_k) d.entropy_j_per_k = action(tp, reference, {input}, Kind::SystemEntropy);
                return d;
            };
            const auto from_t = map_direction(t), from_p = map_direction(p);
            for (const auto& [mapped, input] : {std::pair{from_t, t}, std::pair{from_p, p}}) {
                const auto tag = id + (input.temperature_k ? "/from-T" : "/from-P");
                compare(tag + "/T", action(c, solved, {mapped}), input.temperature_k, *reference.temperature, derivative_tolerance);
                compare(tag + "/P", action(c, solved, {mapped}, Kind::Pressure), input.pressure_pa, *reference.pressure, derivative_tolerance);
            }
            if (regime == "binary" || !c.has_caloric_condition()) continue;
            const double v_p = action(tp, reference, {p}, Kind::SystemVolume) / p.pressure_pa;
            const double v_tp = action(tp, reference, {t, p}, Kind::SystemVolume) / (t.temperature_k * p.pressure_pa);
            const double v_tt = action(tp, reference, {t, t}, Kind::SystemVolume) / (t.temperature_k * t.temperature_k);
            const double v_t = action(tp, reference, {t}, Kind::SystemVolume) / t.temperature_k;
            const double v_pp = action(tp, reference, {p, p}, Kind::SystemVolume) / (p.pressure_pa * p.pressure_pa);
            for (const bool mixed : {false, true}) {
                const double scale = p.pressure_pa * (mixed ? t.temperature_k : p.pressure_pa);
                const auto tag = id + (mixed ? "/TP-identity" : "/PP-identity");
                auto second = direction(c);
                if (request.enthalpy_j)
                    second.enthalpy_j = scale * (mixed ? -*reference.temperature * v_tt : v_p - *reference.temperature * v_tp);
                if (request.entropy_j_per_k) second.entropy_j_per_k = -scale * (mixed ? v_tt : v_tp);
                if (request.internal_energy_j)
                    second.internal_energy_j = -scale * (mixed ? v_t + *reference.temperature * v_tt + *reference.pressure * v_tp
                        : v_p + *reference.temperature * v_tp + *reference.pressure * v_pp);
                const auto& first = mixed ? from_t : from_p;
                const auto& tp_first = mixed ? t : p;
                for (const auto& [observable, expected] : {std::pair{Kind::SystemEnthalpy, second.enthalpy_j},
                    std::pair{Kind::SystemEntropy, second.entropy_j_per_k}, std::pair{Kind::SystemInternalEnergy, second.internal_energy_j}}) {
                    const bool enabled = observable == Kind::SystemEnthalpy ? bool(request.enthalpy_j)
                        : observable == Kind::SystemEntropy ? bool(request.entropy_j_per_k) : bool(request.internal_energy_j);
                    if (enabled) compare(tag + "/target-" + std::to_string(static_cast<int>(observable)),
                        action(tp, reference, {tp_first, p}, observable), expected, std::max(1.0, std::abs(expected)), derivative_tolerance);
                }
                for (const auto observable : {Kind::Temperature, Kind::Pressure}) {
                    if (!(observable == Kind::Temperature ? request.temperature.free : request.pressure.free)) continue;
                    const double defect = action(c, solved, {first, from_p}, observable) + action(c, solved, {second}, observable);
                    compare(tag + (observable == Kind::Temperature ? "/T" : "/P"),
                        defect, 0, observable == Kind::Temperature ? *reference.temperature : *reference.pressure, derivative_tolerance);
                }
            }
        }
    }
    Parameters ideal_parameters;
    ideal_parameters.ideal_gas = true;
    ideal_parameters.molar_mass_kg_per_mol = {0.044096};
    ideal_parameters.charge_number = {0};
    const HelmholtzModel ideal(ideal_parameters, {}, records(true));
    auto q = equilibrium_support::flash(1);
    q.phases[0].kind = PhaseKind::Vapor;
    q.temperature = FreeValue::fixed(350);
    q.pressure = FreeValue::variable(1e5);
    const auto ideal_state = [&](const HelmholtzModel& model) {
        return model.state(350, 1e5 / (GAS_CONSTANT_J_PER_MOL_K * 350), {1.0});
    };
    const auto check_rank = [](const HelmholtzModel& model, const EquilibriumProblem& request,
        const std::string& pair, std::initializer_list<RowKind> targets) {
        const auto c = compile_problem(model, request);
        const auto refused = solve_compiled(c);
        CHECK(!refused.has_state());
        CHECK(refused.convergence.stop == core::Stop::singular);
        CHECK(refused.convergence.cause == "flash_pair_rank");
        CHECK(refused.last_rank);
        compare("S4/rank/" + pair, refused.last_rank->rank + 1, c.unknown_count(), 1, 0);
        for (const auto kind : targets) CHECK(refused.message.find(row_kind_name(kind)) != std::string::npos);
        const auto actions = solved_state_actions(c, refused, {{{Kind::Pressure}}, {direction(c)}});
        CHECK(actions.results.at(0).status == SolvedStateActionStatus::RankDeficient);
    };
    for (const auto kind : {RowKind::Enthalpy, RowKind::InternalEnergy}) {
        q.enthalpy_j = kind == RowKind::Enthalpy ? ideal_state(ideal).caloric(PropertyObservable::TotalEnthalpy) : std::nullopt;
        q.internal_energy_j = kind == RowKind::InternalEnergy ? ideal_state(ideal).caloric(PropertyObservable::TotalInternalEnergy) : std::nullopt;
        check_rank(ideal, q, kind == RowKind::Enthalpy ? "TH" : "TU", {kind});
    }
    auto constant_cp = records(true);
    constant_cp.component_intervals[0][0].correlation.form = IdealPolynomial{{GAS_CONSTANT_J_PER_MOL_K}, 350,
        GAS_CONSTANT_J_PER_MOL_K * 350, 0};
    const HelmholtzModel zero_cv(ideal_parameters, {}, constant_cp);
    q.temperature = FreeValue::variable(350);
    q.pressure = FreeValue::fixed(1e5);
    q.internal_energy_j = ideal_state(zero_cv).caloric(PropertyObservable::TotalInternalEnergy);
    check_rank(zero_cv, q, "PU", {RowKind::InternalEnergy});

    // Manufactured negative Cv distinguishes fixed-TP Gibbs admission from the UV entropy criterion.
    constant_cp.component_intervals[0][0].correlation.form = IdealPolynomial{{GAS_CONSTANT_J_PER_MOL_K / 2}, 350, 0, 0};
    const HelmholtzModel negative_cv(ideal_parameters, {}, constant_cp);
    q.temperature = FreeValue::variable(345);
    q.internal_energy_j = ideal_state(negative_cv).caloric(PropertyObservable::TotalInternalEnergy);
    const auto pu = solve_compiled(compile_problem(negative_cv, q));
    if (!pu.has_state()) throw std::runtime_error("S4/PU/Gibbs admission: " + pu.message);
    compare("S4/negative-Cv/PU/T", *pu.temperature, 350, 350, equivalence);

    constant_cp.component_intervals[0][0].correlation.form = IdealPolynomial{{0}, 298.15, 0, 0};
    const HelmholtzModel zero_cp(ideal_parameters, {}, constant_cp);
    q.internal_energy_j.reset();
    q.enthalpy_j = 0.0;
    q.entropy_j_per_k = 0.0;
    q.pressure = FreeValue::variable(1e5);
    check_rank(zero_cp, q, "HS", {RowKind::Enthalpy, RowKind::Entropy});
    auto reacting = binary();
    reacting.reactions = {ReactionSpec{"source isomerization", {-1, 1}, 1.0, {}, {}, ReactionReference{}}};
    for (const bool energy : {false, true}) {
        auto request = reacting;
        request.temperature = FreeValue::variable(181);
        if (energy) request.internal_energy_j = 1000;
        else request.volume_m3_per_mol = 0.001;
        const auto refused = recording_support::refusal([&] { compile_problem(mixture, request); });
        CHECK(refused.find("system-pressure reaction reference with a volume or internal-energy specification: source isomerization") != std::string::npos);
        request.reactions[0].reference->reference_pressure_pa = 1e5;
        const auto fixed = recording_support::refusal([&] { compile_problem(mixture, request); });
        CHECK(fixed.find("neutral nonreacting free phases") != std::string::npos);
    }
}
// The identical ethane pair A=B at 300 K, 1 MPa: h_B-h_A = 5000 J/mol and equal c_p; the reaction law by kind
// (0 affinity, 1 constant K, 2 ln K polynomial on the EOS standard state).
std::pair<ThermochemistryRecord,EquilibriumProblem> ethane_reaction(int kind) {
    auto r=records();const double R=GAS_CONSTANT_J_PER_MOL_K;
    for(auto& species:r.component_intervals) species[0].correlation={IdealPolynomial{{40},298.15,0,0},100000};
    r.component_intervals[1][0].correlation={IdealPolynomial{{40},298.15,kind==1?0.:5000.,kind==0?0.:R*std::log(2.)},100000};
    auto p=equilibrium_support::flash(2);p.temperature=FreeValue::fixed(300);p.pressure=FreeValue::fixed(1e6);
    p.phases[0].kind=PhaseKind::Vapor;  // vapor-side sole root at 300 K, 1 MPa (#423)
    p.feed.values={2.5,0};p.solver_options.values[epcsaft::policy::row] = 1e-11;
    ReactionSpec rx;rx.name="A=B";rx.stoichiometry={-1,1};
    if(kind==0) rx.affinity_j_per_mol=5000;else if(kind==1) rx.equilibrium_constant=2;
    else rx.correlation=ReactionLogPolynomial{std::log(2.),-5000/R,0,0,298.15,100,550,EOS_STANDARD_STATE_ID};
    p.reactions={rx};return {r,p};
}
void reactions() {
    for(int kind=0;kind<3;++kind) {
        auto [r,p]=ethane_reaction(kind);const double R=GAS_CONSTANT_J_PER_MOL_K;const auto rx=p.reactions[0];
        const HelmholtzModel m(e2::identical_ethane_pair(),{},r);
        const auto ref=solve_equilibrium(m,p);CHECK(ref.has_state());
        for(bool h:{true,false}) recovered(m,p,ref,h,280,(h?"PH5/":"PS5/")+std::to_string(kind));
        const auto target=reaction_target_series(300,p.reactions,2);
        const auto thermal=reaction_thermochemistry_density(r,rx.stoichiometry,300);CHECK(thermal.status==ThermochemistryStatus::Available);
        compare("PH5/"+std::to_string(kind)+"/gibbs",thermal.gibbs,target[0][0],5000,1e-8);
        compare("PH5/"+std::to_string(kind)+"/enthalpy",thermal.enthalpy,target[0][0]-300*target[1][0],5000,1e-8);
        compare("PH5/"+std::to_string(kind)+"/cp",thermal.heat_capacity,-300*target[2][0],40,1e-8);
        auto& polynomial=std::get<IdealPolynomial>(r.component_intervals[1][0].correlation.form);polynomial.reference_enthalpy+=100;
        const HelmholtzModel wrong(e2::identical_ethane_pair(),{},r);
        const auto request = condition(p, true, total(m, ref, true), 280);
        const bool rejected=recording_support::refusal([&]{(void)compile_problem(wrong,request);})
            .find("reference inconsistency")!=std::string::npos;
        compare("PH5/"+std::to_string(kind)+"/wrong-anchor",rejected?1:0,1,1,1e-10);
    }
}
void actions() {
    const HelmholtzModel m(properties_support::neutral_binary(),{},records());
    auto p=binary();const auto tp=solve_equilibrium(m,p);const auto tc=compile_problem(m,p);
    auto endpoint=p;endpoint.temperature.value=185;const auto end_tp=solve_equilibrium(m,endpoint);CHECK(end_tp.has_state());
    for(bool h:{true,false}) {
        auto q=condition(p,h,total(m,tp,h),165);const auto c=compile_problem(m,q);const auto r=solve_equilibrium(m,q);
        auto d=direction(c);if(h)d.enthalpy_j=c.feed_total*GAS_CONSTANT_J_PER_MOL_K*180;else d.entropy_j_per_k=c.feed_total*GAS_CONSTANT_J_PER_MOL_K;
        auto pressure=direction(c);pressure.pressure_pa=1e5;auto feed=direction(c);feed.feed_amounts_mol={0.13,0.09};
        if(h) {
            auto thermal=direction(tc);thermal.temperature_k=1;
            compare("PH4/inverse",action(c,r,{d})/d.enthalpy_j,1/action(tc,tp,{thermal},SolvedStateObservableKind::SystemEnthalpy),1/std::abs(action(tc,tp,{thermal},SolvedStateObservableKind::SystemEnthalpy)),1e-8);
        }
        for(int order=2;order<=3;++order) {
            std::vector<SolvedStateActionDirection> ds={d,pressure};if(order==3)ds.push_back(feed);
            const double exact=action(c,r,ds);double chart_scale=std::abs(exact);
            if(order==3) {
                chart_scale=0;
                for(std::size_t i=0;i<feed.feed_amounts_mol.size();++i) {
                    auto basis=direction(c);basis.feed_amounts_mol[i]=feed.feed_amounts_mol[i];
                    chart_scale+=std::abs(action(c,r,{d,pressure,basis}));
                }
            }
            const auto moving=ds.back();ds.pop_back();
            double previous=0,previous_richardson=0,best=std::numeric_limits<double>::infinity();bool resolved=false;
            for(int rung=0;rung<6;++rung) {
                const double step=std::ldexp(0.02,-rung);double shifted[2];
                for(int sign:{-1,1}) {
                    auto v=q;v.pressure.value+=sign*step*moving.pressure_pa;
                    for(std::size_t i=0;i<v.feed.values.size();++i)v.feed.values[i]+=sign*step*moving.feed_amounts_mol[i];
                    if(h)v.enthalpy_j=*q.enthalpy_j+sign*step*moving.enthalpy_j;else v.entropy_j_per_k=*q.entropy_j_per_k+sign*step*moving.entropy_j_per_k;
                    const auto cc=compile_problem(m,v);const auto rr=solve_equilibrium_from_coordinates(m,v,r.coordinates);
                    shifted[sign==1]=action(cc,rr,ds);
                }
                const double reference=(shifted[1]-shifted[0])/(2*step),scale=std::max(chart_scale,std::abs(reference));
                const double error=std::abs(exact-reference)/scale;best=std::min(best,error);
                recording_support::observe((h?"PH4/":"PS4/")+std::to_string(order)+"/rung-"+std::to_string(rung),
                    "action-ladder", "K", exact, reference, "lower-exact-action-difference",
                    recording_support::fields({recording_support::field("step",step),recording_support::field("error",error),recording_support::field("scale",scale)}));
                if(rung>0) {
                    const double richardson=(4*reference-previous)/3;
                    best=std::min(best,std::abs(exact-richardson)/scale);
                    if(rung>1&&std::abs(richardson-previous_richardson)/scale<2.5e-7)resolved=true;
                    recording_support::observe((h?"PH4/":"PS4/")+std::to_string(order)+"/Richardson-"+std::to_string(rung),
                        "refined-action", "K", exact, richardson, "centered-second-order-extrapolation",
                        recording_support::fields({recording_support::field("step",step),recording_support::field("scale",scale),recording_support::field("refinement",std::abs(richardson-previous_richardson)/scale)}));
                    previous_richardson=richardson;
                }
                previous=reference;
            }
            compare((h?"PH4/":"PS4/")+std::to_string(order)+"/refined",best,0,1,1e-6);CHECK(resolved);
        }
        auto end=q;
        if(h)end.enthalpy_j=total(m,end_tp,true);else end.entropy_j_per_k=total(m,end_tp,false);
        ContinuationRequest path{q,end,r,{0.5,1e-5,10,3},{}};
        const auto traced=continue_equilibrium(m,path);
        if(!traced.success || traced.states.empty())throw std::runtime_error("PH/PS target continuation: "+traced.message);
        const auto& last=traced.states.back();
        compare(h?"PH4/continuation-T":"PS4/continuation-T",*last.temperature,185,185,1e-8);
        compare(h?"PH4/continuation-split":"PS4/continuation-split",last.amounts[1],end_tp.amounts[1],1,1e-8);
        compare(h?"PH4/continuation-closure":"PS4/continuation-closure",total(m,last,h),total(m,end_tp,h),GAS_CONSTANT_J_PER_MOL_K*(h?185:1),1e-10);
    }
    const HelmholtzModel pure(propane_parameters(),{},records(true));
    auto vapor=equilibrium_support::flash(1);vapor.phases[0].kind=PhaseKind::Vapor;vapor.temperature.value=350;vapor.pressure.value=1e5;
    const auto ref=solve_equilibrium(pure,vapor);const auto q=condition(vapor,false,total(pure,ref,false),330);const auto c=compile_problem(pure,q);const auto r=solve_equilibrium(pure,q);
    auto pd=direction(c);pd.pressure_pa=1;
    const auto e=pure.evaluate(350,1/ref.molar_densities[0],{1},DerivativeOrder::Hessian);
    // alpha/cp identity: P_T = R/v - R F_V - RT F_TV, alpha = P_T/(rho P_rho).
    const auto state=pure.state(350,ref.molar_densities[0],{1});
    const double pt=GAS_CONSTANT_J_PER_MOL_K*(ref.molar_densities[0]-e.gradient[1]-350*e.hessian[3]);
    const double expected=350*pt/(ref.molar_densities[0]*ref.molar_densities[0]*state.pressure_density_derivative* *state.caloric(epcsaft::PropertyObservable::TotalIsobaricHeatCapacity));
    compare("PS4/isentropic",action(c,r,{pd}),expected,std::abs(expected),1e-8);
    auto sat=vapor;sat.phases={equilibrium_support::phase("L",PhaseKind::Liquid),equilibrium_support::phase("V",PhaseKind::Vapor,AmountSpec::pinned(0))};
    sat.pressure.value=1e6;sat.temperature=FreeValue::variable(300);sat.feed.values={2.5};sat.solver_options.values[epcsaft::policy::row] = 1e-11;
    auto sr=solve_equilibrium(pure,sat);const auto sc=compile_problem(pure,sat);auto sp=direction(sc);sp.pressure_pa=1;
    const double tangent=action(sc,sr,{sp});sr.amounts={1.625,0.875};sat.phases[1].amount={};
    const auto ps=condition(sat,false,total(pure,sr,false),300);const auto pc=compile_problem(pure,ps);const auto pr=solve_equilibrium(pure,ps);
    compare("PS4/saturation-tangent",action(pc,pr,{sp}),tangent,std::abs(tangent),1e-8);
}
// Assembled off-solution Jacobian and weighted-Hessian ladder (F5): centered row and weighted-gradient
// differences, the alternating weights and each condition row alone, objective factors 0, 0.5 and 1
// (only 0 for a feasibility cell, whose objective gradient is zero).
void curvature() {
    const HelmholtzModel m(properties_support::neutral_binary(),{},records());
    auto p=binary();const auto reference=solve_equilibrium(m,p);CHECK(reference.has_state());p.feed.values={0.27,0.73};
    for(bool h:{true,false}) {
        auto q=condition(p,h,total(m,reference,h),180);q.pressure.value*=1.03;const auto c=compile_problem(m,q);
        auto y=c.generic_point();const auto prepared=c.prepare(y);
        y[c.primal_size-1]*=1.02;
        for(const auto& l:prepared.shape)y[l.volume]+=0.01;
        y[prepared.shape[0].x[0]]+=0.02;
        for(std::size_t j=c.primal_size;j<y.size();++j)y[j]=0.11+0.13*j;
        std::vector<double> scale(y.size(),1);scale[c.primal_size-1]=y[c.primal_size-1];
        ladder(c,y,scale,h?"PH":"PS");
    }
}

void admission() {
    const auto params=propane_parameters();auto p=equilibrium_support::flash(1);p.temperature.value=250;p.pressure.value=1e6;
    const HelmholtzModel m(params,{},records(true));const auto ref=solve_equilibrium(m,p);CHECK(ref.has_state());
    for(int cause=0;cause<2;++cause) {
        const HelmholtzModel broken(params,{},cause?std::optional<ThermochemistryRecord>(records(true)):std::nullopt);
        const auto q=condition(p,true,total(m,ref,true),cause?600:240);
        const bool rejected=recording_support::refusal([&]{(void)compile_problem(broken,q);})
            .find(cause?"outside interval":"missing thermochemistry")!=std::string::npos;
        compare("admission/"+std::to_string(cause),rejected?1:0,1,1,1e-10);
        CHECK(broken.state(250,ref.molar_densities[0],{1}).pressure>0);
        CHECK(solve_equilibrium(broken,p).has_state());
    }
    // Saturation at 1 MPa (300.053 K, PH3) lies outside [100,300] K while the 300 K seed lies inside.
    auto narrow=records(true);narrow.component_intervals[0][0].upper=300;const HelmholtzModel outside(params,{},narrow);
    auto two=p;two.feed.values={2.5};two.phases.push_back(equilibrium_support::phase("V",PhaseKind::Vapor));
    const std::string cause=recording_support::refusal([&]{solve_equilibrium(outside,condition(two,true,0,300));});
    compare("admission/saturation-outside",cause.find("outside interval: species 0 at 300.05")!=std::string::npos?1:0,1,1,1e-10,recording_support::field("cause",cause));
    ThermochemistryRecord joined;joined.standard_pressure=100000;
    joined.component_intervals={{{100,250,true,true,{IdealPolynomial{{40},200,0,0},100000}},
        {250,550,false,true,{IdealPolynomial{{50},300,100,1},100000}}}};
    const HelmholtzModel discontinuous(params,{},joined);const auto tp=solve_equilibrium(discontinuous,p);CHECK(tp.has_state());
    const auto q=condition(p,true,total(discontinuous,tp,true),240);const auto r=solve_equilibrium(discontinuous,q);CHECK(r.has_state());
    const auto c=compile_problem(discontinuous,q);auto d=direction(c);d.enthalpy_j=1;
    // Use the exact owned join coordinates so proximity cannot change its availability meaning.
    auto at=r.coordinates;const auto layout=c.prepare(at).shape[0];
    at[layout.x[0]]=0;at[*layout.amount]=1;at[layout.volume]=std::log(discontinuous.packing_fraction_coefficient(250,{1})*tp.molar_densities[0]);at[c.primal_size-1]=250;
    for(std::size_t j=0;j<c.rank;++j)at[c.primal_size+j]=tp.multipliers[j];
    auto join=r;join.coordinates=at;const auto evaluated=c.evaluate(at);join.residuals=evaluated.values;
    const auto actions=solved_state_actions(c,join,{{{SolvedStateObservableKind::Temperature}},{d}});
    compare("admission/join",actions.results[0].status==SolvedStateActionStatus::ThermalBoundary?1:0,1,1,1e-10);
    CHECK(actions.results[0].value.has_value());
}

// Paterson (2023), Table 2: conserved total volume, pressure as its solved multiplier.
void volume_specification() {
    const HelmholtzModel model(properties_support::neutral_binary());
    const std::array<std::array<double,6>,3> references = {{{180,0.00047042881945383514,1e6,0.2945375955329262,0.9244914722077252,0.32615467905619605},
        {190,0.0006523810823353041,1e6,0.21537559277082224,0.8647803491384229,0.43828506711469967},
        {220,0.00044242974279205897,2e6,0.2160681158366867,0.7337137610815471,0.5485062740728838}}};
    for(const auto& ref:references) {
        auto p=binary();p.temperature=FreeValue::fixed(ref[0]);p.pressure=FreeValue::variable(ref[2]);p.volume_m3=ref[1];
        auto r=solve_equilibrium(model,p);
        if(!r.has_state())throw std::runtime_error("TV: "+r.message);
        const std::string id="TV/"+std::to_string(ref[0]);
        compare(id+"/P",*r.pressure,ref[2],ref[2],1e-8);
        compare(id+"/x",r.mole_fractions[0],ref[3],ref[3],1e-8);
        compare(id+"/y",r.mole_fractions[2],ref[4],ref[4],1e-8);
        compare(id+"/N-vapor",r.amounts[1],ref[5],1,1e-8);
        compare(id+"/V",volume(r),ref[1],ref[1],1e-10);
        for(std::size_t i=0;i<2;++i)compare(id+"/n"+std::to_string(i),r.amounts[0]*r.mole_fractions[i]+r.amounts[1]*r.mole_fractions[2+i],0.5,0.5,1e-10);
        CHECK(r.reduced_hessian_minimum>0);
        recording_support::observe(id+"/curvature", "reduced-Helmholtz-curvature", "chart", r.reduced_hessian_minimum,
            std::nullopt, "exact-Lagrangian-Hessian");
        const auto c=compile_problem(model,p);auto d=direction(c);d.volume_m3=ref[1];
        std::vector<SolvedStateObservable> o={{SolvedStateObservableKind::Pressure},{SolvedStateObservableKind::PhaseAmount,1},
            {SolvedStateObservableKind::PhaseMoleFraction,0,0},{SolvedStateObservableKind::PhaseMoleFraction,1,0},
            {SolvedStateObservableKind::PhaseMolarDensity,0},{SolvedStateObservableKind::PhaseMolarDensity,1}};
        const auto a=solved_state_actions(c,r,{o,{d}});
        for(double h:{1e-4,5e-5}) {
            auto plus=p,minus=p;plus.volume_m3=ref[1]*(1+h);minus.volume_m3=ref[1]*(1-h);
            const auto rp=solve_equilibrium(model,plus),rm=solve_equilibrium(model,minus);
            CHECK(rp.has_state()&&rm.has_state());
            const std::array<double,6> vp={*rp.pressure,rp.amounts[1],rp.mole_fractions[0],rp.mole_fractions[2],rp.molar_densities[0],rp.molar_densities[1]};
            const std::array<double,6> vm={*rm.pressure,rm.amounts[1],rm.mole_fractions[0],rm.mole_fractions[2],rm.molar_densities[0],rm.molar_densities[1]};
            for(std::size_t j=0;j<a.results.size();++j){CHECK(a.results[j].action);const double fd=(vp[j]-vm[j])/(2*h);
                compare(id+"/action/"+std::to_string(j)+"/"+std::to_string(h),*a.results[j].action,fd,std::abs(fd),1e-6);}
        }
        if(ref[0]==180) {
            const auto tp=solve_equilibrium(model,binary());CHECK(tp.has_state());
            auto inverse=p;inverse.volume_m3=volume(tp);const auto back=solve_equilibrium(model,inverse);CHECK(back.has_state());
            compare("TV/TP-roundtrip/P",*back.pressure,*tp.pressure,*tp.pressure,1e-8);
            for(std::size_t i=0;i<tp.mole_fractions.size();++i)compare("TV/TP-roundtrip/x"+std::to_string(i),back.mole_fractions[i],tp.mole_fractions[i],1,1e-8);
            // The total-volume row and its optimizer-weighted Hessian away from the root.
            auto y=r.coordinates;y[0]+=0.01;auto scale=std::vector<double>(y.size(),1.0);scale[c.primal_size-1]=ref[2];
            ladder(c,y,scale,"TV/curvature",{0.});
            auto twice=p;twice.feed.values={1,1};twice.volume_m3=2*ref[1];const auto rr=solve_equilibrium(model,twice);CHECK(rr.has_state());
            compare("TV/extensive/P",*rr.pressure,*r.pressure,*r.pressure,1e-10);
            for(std::size_t i=0;i<2;++i)compare("TV/extensive/N"+std::to_string(i),rr.amounts[i],2*r.amounts[i],2,1e-10);
        }
    }
    auto p=binary();p.temperature=FreeValue::fixed(220);p.volume_m3=0.002;p.pressure=FreeValue::variable();p.phases.erase(p.phases.begin());
    // Clapeyron 0.6.29, matched Gross (2001) parameters, one mole and rho=500 mol/m3.
    const auto r=solve_equilibrium(model,p);CHECK(r.has_state());compare("TV/homogeneous/P",*r.pressure,830502.7179639882,830502.7179639882,1e-8);
    const auto c=compile_problem(model,p);auto d=direction(c);d.volume_m3=*p.volume_m3;
    const auto state=model.state(220,500,{0.5,0.5});
    compare("TV/homogeneous/dP",action(c,r,{d},SolvedStateObservableKind::Pressure),-500*state.pressure_density_derivative,500*state.pressure_density_derivative,1e-10);
    for(bool dew:{false,true}) {
        const double vb=5.2524821398533176e-5,vd=0.00557698412667614;
        auto q=binary();q.temperature=FreeValue::fixed(190);q.pressure=FreeValue::variable(dew?270991.0143801206:2095823.2840843329);
        q.volume_m3=dew?vd:vb;q.phases={q.phases[dew?1:0]};
        const auto endpoint=solve_equilibrium(model,q);CHECK(endpoint.has_state());
        compare(dew?"TV/dew/P":"TV/bubble/P",*endpoint.pressure,q.pressure.value,q.pressure.value,1e-8);
        double previous=1.0;
        for(double f:{1e-3,1e-4}) {
            auto near=binary();near.temperature=q.temperature;near.pressure=FreeValue::variable(q.pressure.value*(dew?1.01:0.99));near.volume_m3=dew?vd-f*(vd-vb):vb+f*(vd-vb);
            const auto rr=solve_equilibrium(model,near);if(!rr.has_state())throw std::runtime_error("TV boundary: "+rr.message);
            compare("TV/boundary/V",volume(rr),*near.volume_m3,*near.volume_m3,1e-10);
            const double absent=rr.amounts[dew?0:1];CHECK(absent>0&&absent<previous);previous=absent;
            recording_support::observe(dew?"TV/dew/limit":"TV/bubble/limit", "absent-phase-amount", "mol", absent,
                std::nullopt, "volume-limit",
                recording_support::fields({recording_support::field("fractional_volume_distance",f),recording_support::field("P_Pa",*rr.pressure),recording_support::field("V_m3",*near.volume_m3),recording_support::field("mole_fractions",rr.mole_fractions)}));
        }
    }

    const HelmholtzModel pure(propane_parameters());
    auto sat=equilibrium_support::flash(1);sat.temperature=FreeValue::fixed(300);sat.pressure=FreeValue::variable(1e6);
    sat.phases.push_back(equilibrium_support::phase("V",PhaseKind::Vapor,AmountSpec::pinned(0)));
    const auto s=solve_equilibrium(pure,sat);CHECK(s.has_state());
    sat.phases[1].amount=AmountSpec::free();sat.volume_m3=0.65/s.molar_densities[0]+0.35/s.molar_densities[1];
    const auto tv=solve_equilibrium(pure,sat);if(!tv.has_state())throw std::runtime_error("pure TV: "+tv.message);
    compare("TV/pure/P",*tv.pressure,*s.pressure,*s.pressure,1e-8);
    compare("TV/pure/split",tv.amounts[1],0.35,1,1e-8);CHECK(tv.reduced_hessian_minimum>0);
    recording_support::observe("TV/pure/curvature", "reduced-Helmholtz-curvature", "chart", tv.reduced_hessian_minimum,
        std::nullopt, "exact-Lagrangian-Hessian");
}
// Apparent Cp under PH (free T, fixed P, enthalpy target) on the PH5/2 state, read from solved_state_actions of the
// PH-compiled problem, against central differences of the driven equilibrium enthalpy along T (F1) and of the driven
// apparent Cp at the re-solved T over epsilon/k at fixed H, P and feed (F2); each extrapolated ladder within its criterion.
void apparent_heat_capacity() {
    const double R=GAS_CONSTANT_J_PER_MOL_K;const auto reaction=ethane_reaction(2);const auto& r=reaction.first;const auto& tp=reaction.second;
    const std::vector<ActiveParameter> active={{ParameterFamily::DispersionEnergyOverK,{0}}};
    const auto model=[&](double shift){auto q=e2::identical_ethane_pair();q.dispersion_energy_over_k[0]+=shift;return std::make_shared<HelmholtzModel>(q,active,r);};
    const auto owner=model(0); const auto& m=*owner;
    const auto read=[](const CompiledSystem& c,const EquilibriumResult& x,SolvedStateObservableKind kind,std::vector<SolvedStateActionDirection> d) {
        const auto item=solved_state_actions(c,x,{{{kind}},d}).results[0];
        if(!item.value) throw std::runtime_error("apparent Cp read: "+item.diagnostic_message.value_or("unavailable"));
        return item;
    };
    const auto driven=[&](const HelmholtzModel& model,double T,SolvedStateObservableKind kind) {
        auto q=tp;q.temperature=FreeValue::fixed(T);const auto c=compile_problem(model,q);const auto x=solve_equilibrium(model,q);CHECK(x.has_state());
        if (kind == SolvedStateObservableKind::EquilibriumIsobaricHeatCapacity) {
            auto motion = direction(c);
            motion.active_parameters[0] = 1.0;
            heat_capacity_checks::paired(c, x, motion, "calorics unavailable");
        }
        return *read(c,x,kind,{direction(c)}).value;
    };
    constexpr auto Cp=SolvedStateObservableKind::EquilibriumIsobaricHeatCapacity,H=SolvedStateObservableKind::SystemEnthalpy;
    const auto tp_compiled = compile_problem(m, tp);
    const auto tp_solved = solve_equilibrium(m, tp);
    auto motion = direction(tp_compiled);
    motion.active_parameters[0] = 1.0;
    heat_capacity_checks::paired(tp_compiled, tp_solved, motion, "calorics unavailable");
    const auto cp_action = [&](const auto& state, auto& center) {
        auto motion = direction(tp_compiled);
        motion.active_parameters[0] = 1.0;
        return solved_state_first_actions(tp_compiled, state, {{Cp}}, {motion}, &center).front().results.front();
    };
    std::shared_ptr<const SolvedStateCaloricCenter> retained, empty;
    const auto admitted = cp_action(tp_solved, retained);
    CHECK(retained && admitted.status == SolvedStateActionStatus::Available && admitted.value && admitted.action);
    auto refused = tp_solved;
    refused.success = false;
    const auto warm = cp_action(refused, retained), fresh = cp_action(refused, empty);
    recording_support::observe("apparent-cp/refused-center", "Cp", "J/(mol K)", warm.value.value_or(NAN),
        fresh.value, "admission",
        recording_support::fields({recording_support::field("warm_Cp", warm.value.value_or(NAN)),
            recording_support::field("fresh_has_value", bool(fresh.value)),
            recording_support::field("warm_has_action", bool(warm.action)),
            recording_support::field("fresh_has_action", bool(fresh.action))}));
    CHECK(warm.status == SolvedStateActionStatus::CentralSolveUnavailable && warm.status == fresh.status
        && !fresh.value && !fresh.action && !warm.value && !warm.action);
    CHECK(!retained && !empty);
    const auto ph=condition(tp,true,driven(m,300,H),280);
    const auto c=compile_problem(m,ph);const auto x=solve_equilibrium(m,ph);CHECK(x.has_state());
    const double T=*x.temperature,feed=c.feed_total;auto wq=direction(c);wq.active_parameters[0]=1;
    const double cp=*read(c,x,Cp,{direction(c)}).value;
    const auto parameter=read(c,x,Cp,{wq});CHECK(parameter.status==SolvedStateActionStatus::Available&&parameter.action);
    const double dcp=*parameter.action;
    compare("PH6/T",T,300,300,1e-8);
    // Cross-checks: the driven-T/P apparent Cp at this T, and c_p,frozen + (h_B-h_A)^2 K/((1+K)^2 R T^2) for identical species.
    compare("PH6/driven-cp",cp,driven(m,T,Cp),cp,1e-12);
    const double K=std::exp(std::log(2.)-5000/(R*T));SolvedStateObservable frozen{SolvedStateObservableKind::PhaseProperty};
    frozen.property=PropertyObservable::TotalIsobaricHeatCapacity;
    const double analytic=*solved_state_actions(c,x,{{frozen},{direction(c)}}).results[0].value+25e6*K/((1+K)*(1+K))/(R*T*T);
    compare("PH6/analytic-cp",cp,analytic,cp,1e-12);
    const auto ladder=[&](const std::string& id,double exact,double h0,double tolerance,const auto& difference) {
        double fd[3];
        for(int i=0;i<3;++i) {
            fd[i]=difference(h0*std::ldexp(1.,-i));
            recording_support::observe(id+"/step-"+std::to_string(i), "apparent-cp-difference", "J/(mol-feed K)",
                exact, fd[i], "centered-difference",
                recording_support::fields({recording_support::field("step",h0*std::ldexp(1.,-i)),recording_support::field("error",std::abs(exact-fd[i])/std::abs(exact))}));
        }
        for(int i=0;i<2;++i) compare(id+"/ratio-"+std::to_string(i),std::abs(exact-fd[i])/std::abs(exact-fd[i+1]),4,1,0.5);
        compare(id+"/Richardson",exact,(4*fd[2]-fd[1])/3,exact,tolerance);
    };
    ladder("PH6/F1",cp,0.4,1e-10,[&](double h){return (driven(m,T+h,H)-driven(m,T-h,H))/(2*h*feed);});
    ladder("PH6/F2",dcp,0.2,1e-9,[&](double d){
        double v[2];
        for(int side=0;side<2;++side) {
            const auto shifted=model(side?d:-d);const auto xs=solve_equilibrium_from_coordinates(*shifted,ph,x.coordinates);CHECK(xs.has_state());
            v[side]=driven(*shifted,*xs.temperature,Cp);
        }
        return (v[1]-v[0])/(2*d);
    });
    CHECK(recording_support::refusal([&]{(void)solved_state_actions(c,x,{{{Cp}},{wq,wq}});}).find("fixed-P enthalpy target")
          !=std::string::npos);
}
} // namespace caloric_specification_checks
