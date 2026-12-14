#include "equilibrium/boundary_event.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium_support.hpp"
#include "caloric_specification_inputs.hpp"

#include <array>
#include <cstdio>
#include <initializer_list>
#include <numeric>

namespace {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
using O = SolvedStateObservableKind;
using D = SolvedStateActionDirection;

D direction(double temperature, double pressure, std::vector<double> feed, double parameter) {
    D d;
    d.temperature_k = temperature;
    d.pressure_pa = pressure;
    d.feed_amounts_mol = std::move(feed);
    d.active_parameters = {parameter};
    return d;
}

EquilibriumResult solve(const HelmholtzModel& model, const EquilibriumProblem& p) {
    auto r = solve_equilibrium(model, p);
    if (!r.success) std::printf("solve: %s, residual %.17g\n", r.message.c_str(), r.residual_norm());
    CHECK(r.success && r.residual_norm() <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    return r;
}

struct Operand { double value, error = 0; };

// #473 chord in physical coordinates. Only phases present in the neighbor
// contribute, including the incipient vapor on the two-phase side.
Operand arclength(const EquilibriumResult& b, const EquilibriumNumericalEstimates& base,
                  const EquilibriumResult& r, const EquilibriumNumericalEstimates& u,
                  double step, Operand solid = {}) {
    const auto& initial = b.declaration->feed.values;
    const double feed = std::accumulate(initial.begin(), initial.end(), 0.);
    Operand norm{};
    // The norm of the coordinate errors bounds the error in the chord length.
    const auto add = [&](double delta, double error) {
        norm.value = std::hypot(norm.value, delta);
        norm.error = std::hypot(norm.error, error);
    };
    const auto log_change = [&](double a, double z, double ea, double ez) {
        add(std::log1p((z-a)/a), ea/a + ez/z);
    };
    log_change(*b.temperature, *r.temperature, base.temperature.absolute, u.temperature.absolute);
    log_change(*b.pressure, *r.pressure, base.pressure.absolute, u.pressure.absolute);
    for (std::size_t i = 0; i < r.mole_fractions.size(); ++i)
        log_change(b.mole_fractions[i], r.mole_fractions[i], base.composition[i].absolute, u.composition[i].absolute);
    for (std::size_t p = 0; p < r.amounts.size(); ++p) {
        log_change(b.packing_fractions[p], r.packing_fractions[p], base.packing[p].absolute, u.packing[p].absolute);
        add((r.amounts[p]-b.amounts[p])/feed, (base.amounts[p].absolute+u.amounts[p].absolute)/feed);
    }
    for (std::size_t i = 0; i < initial.size(); ++i)
        add((r.declaration->feed.values[i]-initial[i])/feed, 0);
    add(solid.value/feed, solid.error/feed);
    CHECK(norm.value > norm.error);
    return {std::copysign(norm.value, step), norm.error};
}

struct Refinement {
    std::string label;
    double exact;
    bool centered = false;
    std::array<double,3> slopes{}, floors{};

    void sample(int i, Operand a, Operand b, Operand interval) {
        if (interval.value < 0) std::swap(a,b);
        const double step = std::abs(interval.value);
        slopes[i] = (a.value - b.value) / step;
        floors[i] = (a.error + b.error + std::abs(slopes[i])*interval.error + std::numeric_limits<double>::epsilon() *
            (std::abs(a.value) + std::abs(b.value))) / (step-interval.error);
        std::printf("%s: step %.17g operands %.17g %.17g estimate %.17g exact %.17g floor %.17g\n",
                    label.c_str(), step, a.value, b.value, slopes[i], exact, floors[i]);
    }

    void verify() const {
        // Richardson: one-sided O(h), centered O(h^2). Compare the extrapolate
        // within the observed fine-step truncation plus propagated solve error.
        const double ratio = centered ? 4 : 2;
        const double correction = (slopes[2] - slopes[1]) / (ratio - 1);
        const double refined = slopes[2] + correction;
        const double arithmetic = (ratio * floors[2] + floors[1]) / (ratio - 1);
        CHECK(std::abs(slopes[2]-slopes[1]) <= std::abs(slopes[1]-slopes[0]) + floors[0] + 2*floors[1] + floors[2]);
        const auto check = core::difference_check(label, exact, refined, 0, arithmetic, 0, .5,
                                                 std::abs(correction / exact), 1);
        recording_support::compare_custom(label, "derivative", "per path unit", refined, exact, "refinement + closure",
            check.status == "passed" && std::abs(exact) > arithmetic, "Richardson", recording_support::fields({
                recording_support::field("correction", correction), recording_support::field("roundoff", arithmetic)}));
    }
};

// In both fixtures T is imposed and composition has a single independent
// coordinate (the second component, moving both ions together in brine).
void request_phase(std::vector<SolvedStateObservable>& reads, std::size_t ph) {
    for (auto k : {O::PhaseCompressibilityFactor, O::PhaseIsothermalCompressibility, O::PhaseIsobaricExpansivity,
                   O::PhaseSpeedOfSound, O::PhaseJouleThomsonCoefficient})
        reads.push_back({k,ph});
    for (unsigned i : {0,1}) reads.push_back({O::PhaseLogFugacityCoefficient,ph,i});
    reads.push_back({O::PhaseFraction,ph});
}

using PhaseValues = std::array<Operand,8>;
PhaseValues phase_values(const HelmholtzModel& model, const EquilibriumResult& r,
                         const EquilibriumNumericalEstimates& u, std::size_t ph) {
    const auto n = model.parameters().component_count();
    const auto start = r.mole_fractions.begin() + n * ph;
    const std::vector<double> x(start, start + n);
    const double rho = r.molar_densities[ph];
    const auto state = model.state(*r.temperature, rho, x, true);
    const auto& phi = state.log_fugacity_coefficient.value();
    CHECK(state.speed_of_sound.has_value() == model.thermochemistry().has_value());
    CHECK(state.joule_thomson_coefficient.has_value() == model.thermochemistry().has_value());
    const double sum = std::accumulate(r.amounts.begin(), r.amounts.end(), 0.);
    PhaseValues values{{{state.compressibility_factor}, {state.isothermal_compressibility.value()},
        {state.isobaric_expansivity.value()}, {state.speed_of_sound.value_or(NAN)},
        {state.joule_thomson_coefficient.value_or(NAN)}, {phi[0].value()}, {phi[1].value()}, {r.amounts[ph]/sum}}};
    // Propagate the independent solves' radii through the homogeneous reads.
    using P = PropertyObservable;
    for (bool density : {true,false}) {
        DensityActionDirection d;
        d.molar_density = density ? 1 : 0;
        d.composition.assign(n, density ? 0 : 1);
        if (!density) d.composition[0] = 1. - n;
        const auto columns = model.density_actions(*r.temperature, rho, x, {P::CompressibilityFactor,
            P::IsothermalCompressibility, P::IsobaricExpansivity, P::SpeedOfSound, P::JouleThomsonCoefficient,
            P::LogFugacityCoefficient}, {d});
        const auto radius = density ? u.densities[ph].absolute : u.composition[n*ph+1].absolute;
        for (std::size_t i = 0; i < 7; ++i)
            if (std::isfinite(values[i].value)) values[i].error += std::abs(columns.results.at(i).action.value()) * radius;
    }
    auto& share = values.back();
    for (std::size_t j = 0; j < r.amounts.size(); ++j)
        share.error += std::abs(double(j == ph) - share.value) * u.amounts[j].absolute / sum;
    for (auto& v : values) v.error += 1e-12 * std::abs(v.value);
    return values;
}

struct PhaseChecks {
    PhaseValues center;
    std::vector<std::pair<std::size_t,Refinement>> moving;

    PhaseChecks(const std::string& label, const BoundaryBranch& side, std::size_t offset,
                PhaseValues values, bool fixed_composition = false) : center(values) {
        for (std::size_t i = 0; i < center.size(); ++i) {
            const auto& row = side.actions->results.at(offset+i);
            const auto& o = row.observable;
            const auto id = label + "/" + solved_state_observable_id(o);
            const bool fraction = o.kind == O::PhaseFraction;
            const bool absent = o.phase >= side.declaration->phases.size();
            if (absent && !fraction) {
                CHECK(!row.action && !row.value && row.status == SolvedStateActionStatus::PhaseBoundaryNotDifferentiable);
                continue;
            }
            if (!std::isfinite(center[i].value)) {
                CHECK(!row.action && !row.value && row.status == SolvedStateActionStatus::MissingThermochemistry);
                continue;
            }
            CHECK(row.status == SolvedStateActionStatus::Available && row.value && row.action);
            recording_support::compare(id + "/center", "phase limit", row.unit.c_str(), *row.value, center[i].value,
                recording_support::Rule::SymmetricClose, fraction ? 1e-12 : 1e-12 * std::abs(center[i].value), 1e-10, "state");
            if (fraction && side.declaration->phases.size() == 1) {
                CHECK(row.value == (absent ? 0 : 1) && std::abs(*row.action) <= 1e-12);
            } else if (fixed_composition) {
                // At fixed T and P, dilution before exhaustion changes only the amounts.
                CHECK(std::abs(*row.action) <= 1e-10 * std::abs(center[i].value));
            } else moving.push_back({i, {id,*row.action}});
        }
    }

    void sample(int i, const PhaseValues& neighbor, Operand sigma) {
        for (auto& [j,row] : moving) row.sample(i,neighbor[j],center[j],sigma);
    }
};

void verify_refinements(std::vector<const Refinement*> rows, std::initializer_list<const PhaseChecks*> phases) {
    for (auto* phase : phases)
        for (const auto& entry : phase->moving) rows.push_back(&entry.second);
    std::string failures;
    for (const auto* row : rows) {
        try {
            row->verify();
        } catch (const recording_support::Failure&) {
            failures += " " + row->label;
        }
    }
    if (!failures.empty()) throw recording_support::Failure("failed refinements:" + failures);
}

void evidence(const BoundaryActions& a) {
    const auto& e = a.event;
    std::printf("event %s: %s\n", e.name.c_str(), e.cause.c_str());
    const auto show = [](const BoundaryIndicator& q) {
        std::printf("%s value %.17g slope %.17g error %.17g (correction %.17g floor %.17g defect %.17g center %.17g inner %.17g arithmetic %.17g)\n",
            solved_state_status_name(q.status), q.value.value_or(NAN), q.slope.value_or(NAN), q.error.value_or(NAN),
            q.correction, q.floor, q.defect, q.center, q.inner, q.arithmetic);
        CHECK(q.error && *q.error == q.correction + q.floor + q.defect + q.center + q.inner + q.arithmetic);
        CHECK(q.value && std::abs(*q.value) <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    };
    show(e.before.indicator);
    show(e.after.indicator);
    if (a.location) {
        show(a.location->denominator);
        show(a.location->numerator);
    }
}

// Gross (2005) Table A1, gross-2005/1 parameters.json
// b443666c4e8f29e56a863be8b183819d23a0675df78aebb2553f548c0c70a5ab
HelmholtzModel gas(double delta = 0) {
    auto p = properties_support::parameters(2);
    p.segment_count = {1.5131, 1.1504};
    p.molar_mass_kg_per_mol = {.04401,.02801};
    p.sigma_constant = {3.1869, 3.3848};
    p.dispersion_energy_over_k = {163.33 + delta, 91.4};
    p.quadrupole_count = {1,1};
    p.quadrupole_moment_debye_angstrom = {4.4, 1.43};
    // Manufactured caloric records exercise the response projections only.
    return HelmholtzModel(p, {{ParameterFamily::DispersionEnergyOverK, {0}}}, caloric_specification_checks::records());
}

Operand gap(const CompiledSystem& c, const EquilibriumResult& r, PhaseSpec vapor, const EquilibriumResult& bubble) {
    StabilityOptions options;
    options.trials = std::vector{vapor};
    const auto report = stability_test(c, r, options);
    Operand minimum{INFINITY, NAN};
    for (const auto& t : report.trials) {
        const auto& q = t.quantities;
        std::printf("stationary trial %s success %d rho %.17g x_CO2 %.17g D %.17g %s\n", t.seed.c_str(),
                    t.optimizer.success, q.count("molar_density_mol_m3") ? q.at("molar_density_mol_m3") : NAN,
                    t.composition.empty() ? NAN : t.composition[0], q.count("tpd_over_rt") ? q.at("tpd_over_rt") : NAN,
                    t.message.c_str());
        if (!t.optimizer.success || t.disposition != StabilityTrial::Disposition::Distinct || !q.count("tpd_over_rt")) continue;
        // A neutral vapor search can also converge to the parent minimum.
        // Track the incipient vapor's root and composition across the step.
        if (std::abs(std::log(q.at("molar_density_mol_m3")/bubble.molar_densities[1])) > policy::DENSITY_ANCHOR_LOG_WINDOW.value ||
            std::abs(t.composition[0]-bubble.mole_fractions[2]) >= std::abs(t.composition[0]-r.mole_fractions[0])) continue;
        if (q.at("tpd_over_rt") < minimum.value) minimum = {q.at("tpd_over_rt"), q.at("tpd_error_estimate_over_rt")};
    }
    CHECK(std::isfinite(minimum.value) && minimum.value > minimum.error);
    return minimum;
}

void bubble() {
    auto model = gas();
    auto p = equilibrium_support::bubble_at(240);
    p.feed.values = {.95,.05};
    p.pressure.value = 5154111.945793322;
    p.solver_options.values[policy::row] = 1e-12;
    auto c = compile_problem(model,p);
    BoundaryEvent event{};
    event.kind = BoundaryKind::PhaseAppears;
    event.name = "V";
    auto& b = event.boundary;
    b = solve(model,p);
    CHECK(b.amounts[1] == 0 && b.molar_densities[0] > b.molar_densities[1]);
    const auto temp = direction(1,0,{0,0},0), pressure = direction(0,1,{0,0},0), parameter = direction(0,0,{0,0},1);
    const auto derivative = solved_state_actions(c,b,{{{O::Pressure}},{temp}}).results.front();
    CHECK(derivative.action);
    std::printf("bubble P %.17g dP/dT %.17g y %.17g\n", *b.pressure, *derivative.action, b.mole_fractions[2]);
    auto& path = event.path.direction;
    path = temp;
    path.pressure_pa = *derivative.action;
    const std::vector<SolvedStateObservable> reads{{O::PhaseMolarDensity,0},{O::PhaseAmount,1},{O::PhaseMoleFraction,1,0}};
    const auto grazing = boundary_actions(c,event,reads);
    evidence(grazing);
    CHECK(grazing.event.status == BoundaryStatus::GrazingEvent);
    CHECK(!grazing.event.before.actions && !grazing.event.after.actions);
    BoundaryLocation location{};
    location.coordinate = "temperature along bubble tangent";
    location.lambda = event.path;
    location.theta.direction = parameter;
    path.pressure_pa -= std::abs(*derivative.action) / 10;
    const auto trap = boundary_actions(c,event,reads,location);
    evidence(trap);
    CHECK(trap.event.status == BoundaryStatus::Transverse && !trap.location->action);
    CHECK(!trap.location->denominator.resolved() && trap.event.before.actions && trap.event.after.actions);
    location.coordinate = "pressure_pa";
    location.lambda.direction = pressure;
    const auto reject = [&](SolvedStateObservable o) {
        return recording_support::refusal([&] { boundary_actions(c,event,{o}); });
    };
    CHECK(reject({O::PhaseFraction}) == "solved-state observable phase ordinal");
    CHECK(reject({O::PhaseLogFugacityCoefficient,1}) == "solved-state observable component ordinal");
    CHECK(reject({O::PhaseLogFugacityCoefficient,1,2}) == "solved-state observable component ordinal");
    CHECK(reject({O::PhaseSpeedOfSound,0,0}) == "unexpected solved-state observable selector");
    auto projections = reads;
    request_phase(projections,0);
    request_phase(projections,1);
    const auto crossed = boundary_actions(c,event,projections,location);
    evidence(crossed);
    CHECK(crossed.event.status == BoundaryStatus::Transverse && crossed.location->action);
    CHECK(crossed.event.center_radii->pressure_pa > 0 && crossed.event.center_radii->temperature_k == 0);
    const auto& a = crossed.event.before;
    const auto& z = crossed.event.after;
    CHECK(a.declaration && z.declaration && a.path_rate && z.path_rate);
    CHECK(*a.indicator.slope < 0 && *z.indicator.slope > 0);
    CHECK(!a.actions->results[2].value && !a.actions->results[2].action && z.actions->results[2].action);
    CHECK(a.actions->results[1].action == 0 && z.actions->results[1].action > 0);
    CHECK(*a.indicator.slope == *trap.event.before.indicator.slope && *a.indicator.error == *trap.event.before.indicator.error);
    // The pinned pressure is free, but both adjacent limits are driven at T,P.
    const auto cp = boundary_actions(c,crossed.event,{{O::EquilibriumIsobaricHeatCapacity}});
    CHECK(cp.event.status == BoundaryStatus::Transverse);
    for (const auto* side : {&cp.event.before, &cp.event.after})
        CHECK(side->actions && side->actions->results.front().action);
    CHECK(recording_support::refusal([&] {
        solved_state_actions(c,b,{{{O::EquilibriumIsobaricHeatCapacity}},{temp}});
    }).find("apparent Cp requires") == 0);
    for (auto status : {BoundaryStatus::InconsistentEventSide, BoundaryStatus::Unlocated, BoundaryStatus::GrazingEvent,
                        BoundaryStatus::SimultaneousEvents, BoundaryStatus::CoalescedPhases,
                        BoundaryStatus::SingularJacobian, BoundaryStatus::Unavailable}) {
        auto rejected = crossed.event;
        rejected.status = status;
        rejected.cause = "driver_refusal";
        rejected.after.indicator.cause = "inadmissible_neighbor";
        const auto result = boundary_actions(c,rejected,reads,crossed.location);
        CHECK(result.event.status == status && result.event.cause == rejected.cause);
        CHECK(result.event.after.indicator.cause == rejected.after.indicator.cause);
        CHECK(result.event.before.indicator.slope == a.indicator.slope && result.event.after.path_rate == z.path_rate);
        CHECK(!result.event.before.actions && !result.event.after.actions && !result.location->action);
    }
    auto uncertain = crossed.event;
    uncertain.path.uncertainty = direction(0,std::abs(*derivative.action),{0,0},0);
    const auto band = boundary_actions(c,uncertain,reads);
    CHECK(band.event.status == BoundaryStatus::GrazingEvent);
    CHECK(band.event.before.indicator.slope == a.indicator.slope && !band.event.before.indicator.resolved());
    CHECK(band.event.after.indicator.slope == z.indicator.slope && !band.event.after.indicator.resolved());
    CHECK(!band.event.before.actions && !band.event.after.actions);
    auto wrong = crossed.event;
    wrong.after.declaration->phases[1].name = "untracked";
    const auto mismatch = boundary_actions(c,wrong,{{O::EquilibriumIsobaricHeatCapacity}});
    CHECK(mismatch.event.status == BoundaryStatus::InconsistentEventSide && mismatch.event.cause == "inconsistent_event_side");
    CHECK(recording_support::refusal([&] { boundary_actions(c,mismatch.event,{{O::PhaseLogFugacityCoefficient,1,2}}); }) ==
          "solved-state observable component ordinal");
    wrong = crossed.event;
    wrong.after.declaration.reset();
    auto& discovery = *wrong.before.declaration;
    discovery.phases.clear();
    discovery.topology_declared = false;
    discovery.discovery.emplace();
    const auto refused = boundary_actions(c,wrong,reads,location);
    CHECK(refused.event.status == BoundaryStatus::InconsistentEventSide);
    CHECK(!refused.event.after.declaration && refused.event.before.declaration);
    CHECK(refused.event.before.declaration->discovery && refused.event.before.declaration->phases.empty());
    CHECK(!refused.event.before.actions && !refused.event.after.actions && !refused.location->action);
    discovery.discovery.reset();
    CHECK(boundary_actions(c,wrong,reads).event.status == BoundaryStatus::InconsistentEventSide);
    wrong = event;
    wrong.path.direction.pressure_pa = *derivative.action + std::abs(*derivative.action) / 10;
    CHECK(boundary_actions(c,wrong,reads).event.status == BoundaryStatus::InconsistentEventSide);
    const auto base = equilibrium_numerical_estimates(c,b);
    const auto liquid = phase_values(model,b,base,0), vapor = phase_values(model,b,base,1);
    PhaseChecks incoming("bubble/before",a,reads.size(),liquid), outgoing("bubble/after",z,reads.size(),liquid),
        absent("bubble/before",a,reads.size()+liquid.size(),vapor), appearing("bubble/after",z,reads.size()+liquid.size(),vapor);
    Refinement before{"bubble/tpd",*a.indicator.slope}, after{"bubble/vapor",*z.indicator.slope},
        before_rate{"bubble/path-rate-before",*a.path_rate}, after_rate{"bubble/path-rate-after",*z.path_rate},
        left{"bubble/liquid-density-before",*a.actions->results[0].action},
        right{"bubble/liquid-density-after",*z.actions->results[0].action}, position{"bubble/pressure",*crossed.location->action,true};
    for (int i = 0; i < 3; ++i) {
        const double h = std::ldexp(.02,-i);
        for (bool on : {false,true}) {
            auto q = *(on ? z : a).declaration;
            const double step = on ? h : -h;
            q.temperature.value += step;
            q.pressure.value += step * path.pressure_pa;
            if (on) q.phases[1].composition_guess = {b.mole_fractions[2], b.mole_fractions[3]};
            const auto r = solve(model,q);
            const auto compiled = compile_problem(model,q);
            const auto err = equilibrium_numerical_estimates(compiled,r);
            const auto sigma = arclength(b,base,r,err,step);
            (on ? after_rate : before_rate).sample(i,{step,0},{0,0},sigma);
            (on ? outgoing : incoming).sample(i,phase_values(model,r,err,0),sigma);
            if (on) {
                appearing.sample(i,phase_values(model,r,err,1),sigma);
                CHECK(r.amounts[1] > 0 && r.molar_densities[0] > r.molar_densities[1]);
                after.sample(i,{r.amounts[1],err.amounts[1].absolute},{0,0},sigma);
            } else before.sample(i,gap(compiled,r,p.phases[1],b),{*a.indicator.value, b.residual_norm()},sigma);
            (on ? right : left).sample(i,{r.molar_densities[0],err.densities[0].absolute},
                                       {b.molar_densities[0],base.densities[0].absolute},sigma);
        }
        const auto relocated = [&](double step) {
            auto m = gas(step);
            const auto r = solve(m,p);
            CHECK(r.amounts[1] == 0 && r.molar_densities[0] > r.molar_densities[1]);
            return Operand{*r.pressure,equilibrium_numerical_estimates(m,r).pressure.absolute};
        };
        position.sample(i,relocated(h),relocated(-h),{2*h,0});
    }
    verify_refinements({&before,&after,&left,&right,&before_rate,&after_rate,&position},{&incoming,&outgoing,&appearing});
}

// Held 2014, strategy 2, held-2014-strategy2/1 parameters.json
// 49e5dce5503979d157ec0a8251cf89f233d2bc8f190ac9102a4dfd1519f0ab71
HelmholtzModel brine(double delta = 0) {
    auto p = properties_support::aqueous_electrolyte();
    p.molar_mass_kg_per_mol[0] = .01801528;
    p.electrolyte_form = ElectrolyteForm::DebyeHuckel;
    p.debye_huckel_diameter_angstrom = {0,2.8232,2.756};
    p.ion_suppression_coefficient = {0,0,0};
    p.k_ij[1] = p.k_ij[3] = .00045485000000011766;
    p.k_ij[2] = p.k_ij[6] = -.25;
    p.k_ij[5] = p.k_ij[7] = .317;
    p.association_volume[1] = p.association_volume[2] = .0451;
    p.dispersion_energy_over_k[1] += delta;
    return HelmholtzModel(p, {{ParameterFamily::DispersionEnergyOverK,{1}}});
}

// Clarke & Glew 1985, Table 34, nist-janaf-1998-halite/1 parameters.json
// a0ba3d01eac9d50b1ea33b70af783196582e8b3170a835b1b1ef75305d502255
EquilibriumProblem salt(double molality) {
    auto p = equilibrium_support::flash(3);
    p.temperature.value = 298.15;
    p.pressure.value = 101325.;
    p.feed.values = {1/.01801528,molality,molality};
    p.source_reference = NeutralReferenceDeclaration{0,{0.,1.,1.},1.,{}};
    SolidSpec s;
    s.name = "halite";
    s.stoichiometry = {0,1,1};
    const double T = p.temperature.value, R = GAS_CONSTANT_J_PER_MOL_K, B = -(3858.4 + 134.03*T)/R;
    s.correlation = ReactionLogPolynomial{9038.7/(R*T)-B/T,B,-134.03/R,0,T,288.15,308.15,"molality-infinite-dilution"};
    s.reference = ReactionReference{p.pressure.value};
    s.molar_volume_m3_per_mol = 27.1e-6;
    p.solids = {s};
    return p;
}

struct WaterClosure {
    State pure;
    double dp, cp, ctp, floor, fixed_floor;
};

WaterClosure water_closure(const HelmholtzModel& model, const EquilibriumProblem& problem,
                           const NeutralReferenceReactionDiagnostic& source) {
    const auto& nu = problem.solids[0].stoichiometry;
    const double t = problem.temperature.value, p = problem.pressure.value, rt = GAS_CONSTANT_J_PER_MOL_K * t;
    const auto cp = std::abs(source.partial(0,1).value()), ctp = std::abs(source.partial(0,1,0).value());
    const std::vector<double> water{1,0,0};
    const auto pure = model.state_at_pressure(t, p, water, DensityBranch::Liquid, {}, false, true);
    const auto& closure = *pure.density_pressure_closure;
    const double rho = pure.molar_density;
    const double dp = std::abs(closure.signed_residual_pa) +
        properties::pressure_roundoff(rt, rho, rho - closure.achieved_pressure_pa / rt) +
        rt * rho * pure.density_convergence->floor.value_or(0);
    PressureActionDirection theta;
    theta.parameter.push_back({ParameterFamily::DispersionEnergyOverK,{1},1});
    ReferenceTaylorError raw;
    const auto path = model.reference_taylor(t, 1/rho, water, nu, theta, 1, true, &raw);
    CHECK(path.status == PropertyActionStatus::Available);
    // On a pure-water volume path there is no ionic insertion. The regular site
    // equations give the same pressure adjoint, independent of the dilute tape.
    const double volume = 1/rho;
    const auto site = model.residual_coefficient_errors({{t,volume,1,0,0},{0,volume,0,0,0}}, pure.site_fractions);
    CHECK(site[1] > 0 && raw.pressure_floor[0] >= rt * site[1] / volume);
    CHECK(raw.pressure_floor[0] > properties::pressure_roundoff(rt, rho, rho - raw.pressure[0]/rt));
    const double floor = raw.fixed[1] + ctp * dp + cp * (std::abs(raw.pressure[1]) + raw.pressure_floor[1]);
    CHECK(ctp * dp > 0 && cp > 0);
    return {pure, dp, cp, ctp, floor, raw.fixed[0] + cp * dp};
}

void reference_errors() {
    const auto model = brine();
    const auto problem = salt(6.5);
    const auto& nu = problem.solids[0].stoichiometry;
    const double t = problem.temperature.value, p = problem.pressure.value;
    const auto moving = [&](bool errors) {
        return reaction_references(model, t, p, *problem.source_reference, {nu}, {{}}, 2, {}, 1, {0}, 2,
                                   nullptr, {}, true, errors).front();
    };
    // Get independent source-pressure partials before warming the error-bearing cache.
    const auto source = moving(false);
    CHECK(!source.column(0,0,0).error);
    const auto [pure, dp, cp, ctp, floor, fixed_floor] = water_closure(model, problem, source);
    const double rho = pure.molar_density, volume = 1/rho;
    const std::vector<double> water{1,0,0};
    ReferenceJets jets;
    jets.parameters = {0};
    jets.temperature_order = 1;
    jets.errors = true;
    const auto fixed = solid_log_k(model, t, 2*p, problem.source_reference, problem.solids, jets).at(0).reference;
    const auto regular = moving(true);
    CHECK(fixed.partial(0,1) == 0 && fixed.column(0,1,{}).error == 0);
    // A relative-density pressure path has a large Pa scale. Only the differentiated
    // defect and fixed-path terms need conversion back to one Pa.
    PressureActionDirection pressure;
    pressure.pressure = rho * pure.pressure_density_derivative;
    ReferenceTaylorError lifted;
    const auto pp = model.reference_taylor(t, volume, water, nu, pressure, 1, true, &lifted);
    CHECK(pp.status == PropertyActionStatus::Available);
    const double dp1 = std::abs(lifted.pressure[1]/pressure.pressure - 1) + lifted.pressure_floor[1]/pressure.pressure;
    const double up = std::abs(source.partial(0,2).value()) *
        std::max(dp, std::abs(lifted.pressure[0]-p) + lifted.pressure_floor[0]) +
        cp * dp1 + lifted.fixed[1]/pressure.pressure + 2*std::numeric_limits<double>::epsilon()*cp;
    CHECK(up > 0 && std::abs(regular.column(0,1,{}).error.value() - up) <= 1e-10 * up);
    CHECK(regular.column(0,1,0).error_cause && !regular.column(0,1,0).error);
    for (const auto* ref : {&fixed, &regular}) {
        const auto action = ref->column(0,0,0);
        std::printf("halite C_theta %.17g +/- %.17g per K, source %.17g Pa, mixed %.17g per Pa K, "
                    "reconstructed %.17g per K, %.17g decades/K\n",
                    action.value, action.error.value(), dp, ctp, floor, floor/std::log(10.0));
        CHECK(action.value == source.partial(0,0,0) && action.error.value() >= floor);
        CHECK(ref->column(0,0,{}).error.value() >= fixed_floor);
        CHECK(ref->column(1,0,{}).error.value() > 0);
    }
    CHECK(!moving(false).column(0,0,0).error);

    // Strong asymmetric bonding makes the second-order site adjoint lose accuracy
    // while the first temperature derivative remains regular.
    auto strong = properties_support::associating_binary();
    strong.association_energy_over_k[11] = strong.association_energy_over_k[14] = 32*t;
    strong.association_energy_over_k[3] = strong.association_energy_over_k[12] = 24*t;
    const HelmholtzModel binary(strong);
    const auto thermal = [&](bool errors) {
        return reaction_references(binary, t, 1e7, {1,{1,0},1,{}}, {{1,0}}, {{}}, 0, {}, 1, {}, 1,
                                   nullptr, {}, true, errors).front();
    };
    const auto nominal = thermal(false), measured = thermal(true);
    const auto derivative = measured.column(1,0,{});
    const auto& work = measured.derivatives.at(1).diagnostics;
    const auto& base = nominal.derivatives.at(1).diagnostics;
    std::printf("binary C_T %.17g per K, residual %.17g with errors %.17g, %s\n",
                nominal.partial(1,0).value(), base.association_residual, work.association_residual,
                derivative.error_cause ? derivative.error_cause->c_str() : measured.derivatives[1].message.c_str());
    CHECK(derivative.state == ReferenceColumnState::Available && derivative.value == nominal.partial(1,0));
    CHECK(!derivative.error && derivative.error_cause && measured.column(0,0,{}).error);
    CHECK(work.association_residual == base.association_residual && work.site_solves > base.site_solves);

    // Identical species cancel both the insertion and the log-volume gauge, in a single
    // dilute contraction and across separate solvent and pure-liquid pressure closures.
    const HelmholtzModel pair(properties_support::identical_ethane_pair());
    const ReactionReference basis{{}, ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
    NeutralReferenceDeclaration declaration{0,{0,1},1,{}};
    for (bool separate : {false,true}) {
        if (separate) declaration.species_reference = {SpeciesReference::InfiniteDilution, SpeciesReference::PureLiquid};
        const auto rows = reaction_references(pair, 200, properties_support::ethane_two_root_pressure, declaration,
            {{-1,1},{-1,0},{0,1}}, {basis,basis,basis}, 1, {}, 1, {}, 0, nullptr, {}, true, true);
        for (const auto& orders : {std::pair{0,0}, std::pair{1,0}, std::pair{0,1}}) {
            const auto [a,b] = orders;
            const auto sum = rows[0].column(a,b,{});
            const double parts = std::abs(rows[1].partial(a,b).value()) + std::abs(rows[2].partial(a,b).value());
            CHECK(parts > 0 && std::abs(sum.value) <= sum.error.value());
            CHECK(sum.error.value() >= std::numeric_limits<double>::epsilon() * parts);
            if (separate) CHECK(sum.error.value() >= rows[1].column(a,b,{}).error.value() +
                                                      rows[2].column(a,b,{}).error.value());
        }
    }
}

// A manufactured charge-neutral reaction with nu = (-2,1,1) has the
// minimum-norm inverse nu^T/6. The solid reads the sum of the last two rows.
void row_errors() {
    const auto model = brine();
    auto p = salt(6.5);
    const auto& solid = p.solids.front();
    p.reactions = {solid_law(solid)};
    p.reactions[0].stoichiometry = {-2,1,1};
    auto c = compile_problem(model, p);
    c.solids[0].present = true;
    const auto at = c.prepare(c.generic_point(), false, nullptr, {}, {}, true);
    RowSeriesWorkspace work(at);
    const auto refs = reaction_references(model, at.temperature, at.pressure, *p.source_reference,
        {p.reactions[0].stoichiometry, solid.stoichiometry}, {*solid.reference, *solid.reference},
        0, {}, 1, {0}, 0, nullptr, {}, false, true);
    const auto row = std::find_if(c.rows.begin(), c.rows.end(), [](const auto& r) { return r.kind == RowKind::SolidAffinity; });
    CHECK(row != c.rows.end());
    const auto r = std::size_t(row - c.rows.begin());
    std::vector<double> d(c.extended_control_width()), tangent(at.point.size());
    RowSeriesErrors errors;
    c.row_series(work, {at.point}, d, 0, false, false, {}, true, &errors);
    CHECK(errors.reference_cause.empty());
    CHECK(errors.rows[r].inner >= *refs[1].column(0,0,{}).error + *refs[0].column(0,0,{}).error/3);
    d[0] = -1;
    d[c.control_width()-1] = 2;
    d[c.control_width()] = 1;
    d[c.control_width()+4] = -1;
    const auto path = c.row_series(work, {at.point,tangent}, d, 1, false, false, {}, true, &errors);
    CHECK(errors.reference_cause.empty());
    const auto expected = [&](const auto& ref) {
        return -(*ref.partial(1) + reaction_log_value(*solid.correlation, at.temperature, 1)) + 2 * *ref.partial(0,0,0);
    };
    const auto radius = [&](const auto& ref) {
        return *ref.column(1,0,{}).error + 2 * *ref.column(0,0,0).error;
    };
    const double nominal = expected(refs[1]) - 1 - (expected(refs[0]) + 1)/3;
    const double bound = radius(refs[1]) + radius(refs[0])/3;
    CHECK(std::abs(path.rows[1][r] - nominal) <= errors.rows[r].radius());
    CHECK(errors.rows[r].inner >= bound && bound > radius(refs[1]));
    std::printf("reacting solid source slope %.17g floor %.17g inner %.17g\n", nominal, bound, errors.rows[r].inner);
    c.solids[0].present = false;
    RowSeriesWorkspace absent(at);
    RowSeriesErrors projected;
    projected.projected_solid = 0;
    const auto off = c.row_series(absent, {at.point,tangent}, d, 1, false, false, {}, true, &projected);
    CHECK(projected.reference_cause.empty());
    CHECK(off.solid_affinity[0][1] == -path.rows[1][r] && off.rows[1][r] == 0);
    CHECK(projected.solid_affinity[0].radius() == errors.rows[r].radius());
    // Opposite a and b/T increments have zero slope but nonzero operand error.
    d.assign(d.size(), 0);
    d[c.control_width()] = 1;
    d[c.control_width()+1] = -at.temperature;
    const auto cancel = c.row_series(absent, {at.point,tangent}, d, 1, false, false, {}, true, &projected);
    CHECK(projected.reference_cause.empty());
    CHECK(std::abs(cancel.solid_affinity[0][1]) <= projected.solid_affinity[0].radius());
    CHECK(projected.solid_affinity[0].inner >= 2 * std::numeric_limits<double>::epsilon()/3);

    // A unit decrease of log packing gives v' = v. The two pressure
    // polarizations reduce to 2v and zero, and v' F_v still needs its own floor.
    d.assign(d.size(), 0);
    tangent[c.shape[0].volume] = -1;
    const auto motion = c.row_series(absent, {at.point,tangent}, d, 1, false, false, {}, true, &projected);
    const auto& q = motion.phase[0].point;
    const auto& sites = at.derivative[0].site_fractions;
    std::vector<double> v(q[0].size()), twice(v);
    v[1] = q[0][1];
    twice[1] = 2 * v[1];
    const double first = model.residual_coefficient_errors({q[0], v}, sites)[1];
    const double second = model.residual_coefficient_errors({q[0], twice, std::vector<double>(v.size())}, sites)[2];
    const auto pressure = std::find_if(c.rows.begin(), c.rows.end(), [](const auto& r) { return r.kind == RowKind::Pressure; });
    CHECK(pressure != c.rows.end() && first > 0 && second > 0);
    // Hold the gradient, Hessian and geometry fixed. Removing only the site
    // replay isolates its two contributions from the larger arithmetic floor.
    auto frozen = at;
    frozen.derivative[0].site_fractions.clear();
    RowSeriesWorkspace baseline(frozen);
    RowSeriesErrors arithmetic;
    arithmetic.projected_solid = projected.projected_solid;
    const auto same = c.row_series(baseline, {at.point,tangent}, d, 1, false, false, {}, true, &arithmetic);
    CHECK(projected.reference_cause.empty() && arithmetic.reference_cause.empty() && same.rows == motion.rows);
    const auto& cost = projected.rows[pressure - c.rows.begin()];
    const double background = arithmetic.rows[pressure - c.rows.begin()].inner;
    const double expected_inner = background + first + second/2;
    std::printf("pressure v' F_v site %.17g, v H_v q' site %.17g, background %.17g, inner %.17g\n",
                first, second/2, background, cost.inner);
    CHECK(std::abs(cost.inner - expected_inner) <= 1e-10 * expected_inner);

    // The strong binary from reference_errors, now with both species present
    // so the chemical row consumes the regular EOS tape's site adjoint.
    auto fluid = equilibrium_support::flash(2);
    const double t = 298.15;
    fluid.temperature.value = t;
    fluid.pressure.value = 1e7;
    fluid.feed.values = {1e-12, 1-1e-12};
    auto strong = properties_support::associating_binary();
    strong.association_energy_over_k[11] = strong.association_energy_over_k[14] = 32*t;
    strong.association_energy_over_k[3] = strong.association_energy_over_k[12] = 24*t;
    const HelmholtzModel binary(strong);
    const auto system = compile_problem(binary, fluid);
    auto point = system.generic_point();
    for (std::size_t i = 0; i < 2; ++i) point[system.shape[0].x[i]] = std::log(fluid.feed.values[i]);
    const auto center = system.prepare(point, false, nullptr, {}, {}, true);
    RowSeriesWorkspace series(center);
    std::vector<double> thermal(system.extended_control_width()), fixed(point.size());
    thermal[0] = 1;
    const auto ordinary = system.row_series(series, {point,fixed}, thermal, 1, false, false, {}, true);
    RowSeriesErrors uncertainty;
    const auto before = binary.counters();
    const auto measured = system.row_series(series, {point,fixed}, thermal, 1, false, false, {}, true, &uncertainty);
    const auto after = binary.counters();
    std::printf("regular EOS slope %.17g, forward %zu, reverse %zu, %s\n", measured.rows[1][0],
                after.forward-before.forward, after.reverse-before.reverse, uncertainty.reference_cause.c_str());
    CHECK(measured.energy == PropertyActionStatus::Available && std::isfinite(measured.rows[1][0]));
    CHECK(measured.rows == ordinary.rows);
    CHECK(after.forward > before.forward && after.reverse > before.reverse);
    CHECK(uncertainty.reference_cause.find("EOS site adjoint residual") != std::string::npos);
    CHECK(uncertainty.rows.empty());
}

Operand saturation(const HelmholtzModel& model) {
    const auto r = solve(model,salt(6.5));
    CHECK(r.solid_amounts[0] > 0 && std::abs(r.solid_affinity_decades[0]) <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    const auto u = equilibrium_numerical_estimates(model,r);
    const double dissolved = r.amounts[0]*r.mole_fractions[1];
    return {dissolved, r.amounts[0]*u.composition[1].absolute + r.mole_fractions[1]*u.amounts[0].absolute
        + std::numeric_limits<double>::epsilon()*dissolved};
}

void halite() {
    auto model = brine();
    const auto ms = saturation(model);
    std::printf("halite saturation %.17g +/- %.17g mol/kg\n", ms.value, ms.error);
    auto p = salt(ms.value);
    p.solids[0].amount = AmountSpec::pinned(0);
    const auto c = compile_problem(model,p);
    BoundaryEvent event{};
    event.kind = BoundaryKind::SolidExhausted;
    event.name = "halite";
    auto& b = event.boundary;
    b = solve(model,p);
    CHECK(b.solid_amounts[0] == 0 && std::abs(b.solid_affinity_decades[0]) <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    const auto water = p.feed.values[0];
    event.path.direction = direction(0,0,{water,0,0},0);
    BoundaryLocation location{};
    location.coordinate = "water_kg";
    location.lambda = event.path;
    location.theta.direction = direction(0,0,{0,0,0},1);
    const std::vector<SolvedStateObservable> reads{{O::PhaseAmount},{O::SolidAmount},{O::SolidSaturationIndex}};
    event.status = BoundaryStatus::Located;
    const auto missing = boundary_actions(c,event,reads,location);
    CHECK(missing.event.status == BoundaryStatus::Unavailable && missing.event.cause == "missing_solid_locator");
    CHECK(!missing.event.before.actions && !missing.event.after.actions && !missing.location->action);
    event.locator_radii = BoundaryControls{0,0,{0,ms.error,ms.error}};
    auto projections = reads;
    request_phase(projections,0);
    auto crossed = boundary_actions(c,event,projections,location);
    evidence(crossed);
    CHECK(crossed.event.status == BoundaryStatus::Transverse && crossed.location->action);
    // Recover the independent pure-water floor in the reported decades/K.
    const auto source = reaction_references(model, p.temperature.value, p.pressure.value, *p.source_reference,
        {p.solids[0].stoichiometry}, {{}}, 2, {}, 1, {0}, 2, nullptr, {}, true).front();
    const double ctheta = *source.partial(0,0,0);
    const double floor = water_closure(model, p, source).floor / std::log(10.);
    const auto& theta = crossed.location->numerator;
    ReferenceJets jets;
    jets.parameters = {0};
    jets.errors = true;
    const auto law = solid_log_k(model, p.temperature.value, p.pressure.value, p.source_reference, p.solids, jets).front();
    const auto closed = law.reference.column(0,0,0).error.value();
    CHECK(theta.inner >= floor && floor > 0);
    CHECK(std::abs(theta.inner * std::log(10.) - closed) <= 1e-10 * closed);
    auto cancel = location;
    cancel.theta.direction.solid_log_k = {-ctheta};
    const auto shifted = boundary_actions(c, event, {}, cancel);
    const auto& zero = shifted.location->numerator;
    CHECK(zero.status == SolvedStateActionStatus::Available && zero.inner == theta.inner);
    CHECK(std::abs(*zero.slope - *theta.slope + ctheta/std::log(10.)) <= *theta.error + *zero.error);
    CHECK(zero.arithmetic > theta.arithmetic);
    CHECK(zero.arithmetic >= std::numeric_limits<double>::epsilon() * 2 * std::abs(ctheta) / std::log(10.));
    std::printf("halite theta water %.17g projected %.17g decades/K, cancelling ln K %.17g slope %.17g "
                "inner %.17g arithmetic %.17g total %.17g\n",
                floor, theta.inner, -ctheta, *zero.slope, zero.inner, zero.arithmetic, *zero.error);

    const auto& l = crossed.event.before;
    const auto& r = crossed.event.after;
    CHECK(l.declaration && r.declaration && l.path_rate && r.path_rate);
    CHECK(l.actions && r.actions && *l.indicator.slope < 0 && *r.indicator.slope > 0);
    CHECK(r.actions->results[1].action == 0 && *l.actions->results[1].action < 0);
    CHECK(*r.actions->results[2].action < 0);
    const double m = ms.value, n = water + 2*m, length = std::sqrt(n*n + m*m + water*water);
    const double located = water * (n+water) * ms.error / (length*length*length);
    CHECK(std::abs(*l.indicator.slope + m/length) <= 1e-10 * m/length);
    CHECK(crossed.event.center_radii->feed_amounts_mol == event.locator_radii->feed_amounts_mol);
    CHECK(*l.indicator.error >= located);
    // The absent-side length has both a water feed rate and a liquid amount rate.
    const double fraction = water * *r.path_rate / n;
    const double metric = *r.indicator.slope * 2*fraction*fraction * 2*ms.error/n;
    CHECK(r.indicator.center >= metric && metric > 0);
    auto exact = event;
    exact.locator_radii = BoundaryControls{};
    const auto fixed = boundary_actions(c,exact,reads,location);
    CHECK(*l.indicator.error - *fixed.event.before.indicator.error >= located);
    CHECK(*r.indicator.error > *fixed.event.after.indicator.error);
    CHECK(*crossed.location->numerator.error > *fixed.location->numerator.error);
    CHECK(*crossed.location->denominator.error > *fixed.location->denominator.error);
    // A numerical root from a paired salt lever, relocated by water instead.
    auto root = event;
    root.locator_radii.reset();
    root.locator = BoundaryControls{0,0,{0,1,1}};
    const auto bordered = boundary_actions(c,root,reads,location);
    CHECK(bordered.event.status == BoundaryStatus::Transverse && bordered.location->action == crossed.location->action);
    const auto& radii = bordered.event.center_radii->feed_amounts_mol;
    CHECK(radii[0] == 0 && radii[1] > 0 && radii[1] == radii[2]);
    CHECK(bordered.event.boundary.solid_amounts[0] == 0);
    CHECK(*bordered.event.before.indicator.error >= located * radii[1] / ms.error);
    std::printf("halite locator floor %.17g per arc, absent metric %.17g per arc, bordered salt %.17g mol\n",
                located, metric, radii[1]);
    auto onset = crossed.event;
    onset.kind = BoundaryKind::SolidOnset;
    onset.side = BoundarySide::After;
    onset.path.direction.feed_amounts_mol[0] = -water;
    std::swap(onset.before, onset.after);
    const auto reversed = boundary_actions(c,onset,reads);
    CHECK(reversed.event.status == BoundaryStatus::Transverse);
    CHECK(!reversed.event.before.actions && reversed.event.after.actions);
    CHECK(*reversed.event.before.indicator.slope == -*r.indicator.slope);
    CHECK(*reversed.event.after.indicator.slope == -*l.indicator.slope);
    const auto base = equilibrium_numerical_estimates(c,b);
    const auto liquid = phase_values(model,b,base,0);
    PhaseChecks saturated("halite/before",l,reads.size(),liquid,true), diluted("halite/after",r,reads.size(),liquid);
    Refinement before{"halite/amount",*l.indicator.slope}, after{"halite/negative-si",*r.indicator.slope},
        before_rate{"halite/path-rate-before",*l.path_rate}, after_rate{"halite/path-rate-after",*r.path_rate},
        left{"halite/liquid-amount-before",*l.actions->results[0].action},
        right{"halite/liquid-amount-after",*r.actions->results[0].action}, position{"halite/water",*crossed.location->action,true};
    for (int i = 0; i < 3; ++i) {
        const double h = std::ldexp(.01,-i);
        for (bool on : {true,false}) {
            auto q = *(on ? l : r).declaration;
            const double step = on ? -h : h;
            q.feed.values[0] += water * step;
            const auto state = solve(model,q);
            const auto u = equilibrium_numerical_estimates(model,state);
            const double salt_error = on ? u.amounts[0].absolute * state.mole_fractions[1]
                + u.composition[1].absolute * state.amounts[0] : 0;
            const auto sigma = arclength(b,base,state,u,step,{state.solid_amounts[0],salt_error});
            (on ? before_rate : after_rate).sample(i,{step,0},{0,0},sigma);
            if (on) {
                CHECK(state.solid_amounts[0] > 0 && std::abs(state.solid_affinity_decades[0]) <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
                const double total = c.feed_total + water * step;
                before.sample(i,{state.solid_amounts[0]/total,salt_error/total},{0,0},sigma);
            } else {
                CHECK(state.solid_amounts[0] == 0 && state.solid_affinity_decades[0] < 0);
                diluted.sample(i,phase_values(model,state,u,0),sigma);
                const auto compiled = compile_problem(model,q);
                SolvedStateObservable na{O::SpeciesStandardMinusPlane,0,1}, cl{O::SpeciesStandardMinusPlane,0,2};
                na.plane_uncertainty = cl.plane_uncertainty = true;
                const auto plane = solved_state_actions(compiled,state,{{na,cl},{event.path.direction}});
                CHECK(plane.results[0].numerical_error && plane.results[1].numerical_error);
                const auto error = (*plane.results[0].numerical_error + *plane.results[1].numerical_error)/std::log(10.);
                after.sample(i,{-state.solid_affinity_decades[0],error},{-b.solid_affinity_decades[0],b.residual_norm()},sigma);
            }
            (on ? left : right).sample(i,{state.amounts[0],u.amounts[0].absolute},{b.amounts[0],base.amounts[0].absolute},sigma);
        }
        const auto relocated = [&](double step) {
            auto m = brine(step);
            const auto shifted = saturation(m);
            const double kg = ms.value/shifted.value;
            auto q = p;
            q.feed.values[0] = water*kg;
            const auto state = solve(m,q);
            CHECK(state.solid_amounts[0] == 0 && std::abs(state.solid_affinity_decades[0]) <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
            return Operand{kg,(ms.error + kg*shifted.error)/shifted.value};
        };
        position.sample(i,relocated(h),relocated(-h),{2*h,0});
    }
    verify_refinements({&before,&after,&left,&right,&before_rate,&after_rate,&position},{&diluted});
}

void solid_bounds() {
    const auto model = brine();
    const auto ms = saturation(model);
    const std::vector<SolvedStateObservable> reads{{O::SolidAmount},{O::SolidSaturationIndex}};
    for (bool thermal : {false,true}) {
        auto p = salt(ms.value);
        auto& solid = p.solids[0];
        solid.amount = AmountSpec::pinned(0);
        if (thermal) solid.correlation->temperature_min = p.temperature.value;
        else solid.pressure_max_pa = p.pressure.value;
        const std::string cause = thermal ? "solid halite: temperature_min" : "solid halite: pressure_max_pa";
        const auto c = compile_problem(model,p);
        BoundaryEvent e{};
        e.kind = BoundaryKind::SolidExhausted;
        e.name = "halite";
        e.boundary = solve(model,p);
        e.locator_radii = BoundaryControls{0,0,{0,ms.error,ms.error}};
        const auto water = p.feed.values[0];
        e.path.direction = direction(thermal ? -1 : 0, thermal ? 0 : 1, {water,0,0},0);
        const auto check = [&](bool before) {
            const auto result = boundary_actions(c,e,reads);
            const auto& event = result.event;
            const auto& valid = before ? event.before : event.after;
            const auto& invalid = before ? event.after : event.before;
            std::printf("%s valid %s slope %.17g rejected %s\n", e.name.c_str(), before ? "before" : "after",
                        valid.indicator.slope.value_or(NAN), invalid.indicator.cause.c_str());
            CHECK(event.status == BoundaryStatus::InconsistentEventSide && event.cause == cause);
            CHECK(valid.actions && valid.indicator.resolved() && !invalid.actions);
            CHECK(invalid.indicator.status == SolvedStateActionStatus::OutsideInterval && invalid.indicator.cause == cause);
            CHECK(invalid.indicator.value && event.boundary.solid_amounts[0] == 0);
        };
        check(true);
        e.kind = BoundaryKind::SolidOnset;
        e.path.direction = direction(thermal ? 1 : 0, thermal ? 0 : -1, {-water,0,0},0);
        check(false);
        if (thermal) continue;
        e.kind = BoundaryKind::SolidExhausted;
        e.path.direction = direction(0,0,{water,0,0},0);
        BoundaryLocation location{};
        location.coordinate = "pressure_pa";
        location.lambda.direction = direction(0,1,{0,0,0},0);
        location.theta.direction = direction(0,0,{0,0,0},1);
        const auto partial = [&](bool lambda) {
            const auto result = boundary_actions(c,e,reads,location);
            const auto& l = *result.location;
            CHECK(result.event.status == BoundaryStatus::Transverse && result.event.before.actions && result.event.after.actions);
            CHECK(!l.action && l.cause == cause);
            CHECK((lambda ? l.denominator : l.numerator).status == SolvedStateActionStatus::OutsideInterval);
            CHECK((lambda ? l.numerator : l.denominator).status == SolvedStateActionStatus::Available);
        };
        partial(true);
        location.coordinate = "water_kg";
        location.lambda = e.path;
        location.theta.uncertainty = direction(0,1,{0,0,0},0);
        partial(false);
        e.path.uncertainty = location.theta.uncertainty;
        const auto uncertain = boundary_actions(c,e,reads);
        CHECK(uncertain.event.cause == cause && !uncertain.event.before.actions && !uncertain.event.after.actions);
    }
}

void solid_complementarity() {
    const std::vector<std::vector<double>> m{{2,1},{1,2}};
    const auto both = solid_lcp({-1,-1}, m);
    CHECK(both.complete && !both.nonunique && !both.degenerate && both.branches.size() == 1);
    const auto& pair = both.branches.front();
    CHECK(pair.rank == 2 && pair.backward_error <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value);
    for (std::size_t i = 0; i < 2; ++i) {
        CHECK(std::isfinite(pair.amount_slopes[i]) && std::abs(pair.amount_slopes[i]-1./3) <= 1e-10);
        CHECK(std::isfinite(pair.dual_slopes[i]) && std::abs(pair.dual_slopes[i]) <= 1e-10);
    }
    const auto one = solid_lcp({-1,-.25}, m);
    CHECK(one.complete && !one.nonunique && !one.degenerate && one.branches.size() == 1);
    CHECK(one.branches.front().amount_slopes == std::vector<double>({.5,0}));
    CHECK(one.branches.front().dual_slopes == std::vector<double>({0,.25}));
    const auto scaled = solid_lcp({-1,-1e-16}, {{1,0},{0,1e-16}});
    CHECK(scaled.complete && !scaled.nonunique && !scaled.degenerate && scaled.branches.size() == 1);
    CHECK(scaled.branches[0].amount_slopes == std::vector<double>({1,1}));
    CHECK(scaled.branches[0].dual_slopes == std::vector<double>({0,0}));
    const auto face = solid_lcp({-1,-1}, {{1,1},{1,1}});
    CHECK(face.complete && face.nonunique && face.degenerate && face.branches.size() == 2);
    CHECK(face.families.size() == 1 && face.families[0].vertices.size() == 2);
    CHECK(face.families[0].invariants == std::vector<std::vector<double>>({{1,1}}));
    CHECK(face.families[0].totals == std::vector<double>{1});
    const auto grazing = solid_lcp({0,1}, m);
    CHECK(grazing.complete && grazing.degenerate && !grazing.nonunique);
    const auto ray = solid_lcp({0,1}, {{0,0},{0,1}});
    CHECK(ray.nonunique && ray.families.size() == 1 && ray.families.front().null_space.size() == 1);
    const auto blocked = solid_lcp({-1,1e-16}, {{1,0},{0,0}});
    CHECK(blocked.complete && !blocked.nonunique && blocked.families.empty() && blocked.branches.size() == 1);
    CHECK(blocked.branches.front().amount_slopes == std::vector<double>({1,0}));
    const auto impossible = solid_lcp({-1,1}, {{0,0},{0,1}});
    CHECK(impossible.branches.empty() && impossible.cause == "no_feasible_incident_branch");
    core::CalculationWork::Limit limit{1};
    core::CalculationWork work(true, &limit);
    const auto partial = solid_lcp({1,1}, m);
    CHECK(!partial.complete && partial.cause == "solid_support_budget_exhausted" && partial.branches.size() == 1);
}

void solid_selection(const HelmholtzModel& model) {
    const auto ms = saturation(model).value;
    // Seed the actual Newton driver with a closed liquid and prescribed
    // provisional support, before the optimizer can select the final face.
    for (bool repair : {true, false}) {
        auto p = salt(ms + (repair ? 1e-11 : 2.4e-10));
        p.solids[0].amount = AmountSpec::pinned(0);
        auto seed = solve(model, p).coordinates;
        p.solids[0].amount = AmountSpec::free();
        if (repair) {
            auto stable = p.solids.front();
            stable.name = "stable";
            stable.correlation->a -= .01;
            p.solids.push_back(stable);
        }
        const auto c = compile_problem(model, p);
        for (const auto& solid : c.solids) seed.insert(seed.begin() + *solid.column, 0.);
        if (repair) seed[*c.solids[0].column] = 1e-11;
        core::Capture capture(true);
        core::Scope scope("solid_selection");
        const auto result = run_driver(c, seed, structural_result(c, scope), scope, nullptr, nullptr, Attempt::Newton);
        if (repair) {
            // First remove the unresolved halite, then add the cheaper polymorph.
            std::vector<double> sizes;
            for (const auto& e : capture.trace().events)
                if (std::string_view(e.name) == "solid_support_correction") sizes.push_back(e.values.front());
            CHECK(sizes == std::vector<double>({0.,1.}));
            CHECK(result.success && result.solid_amounts[0] == 0 && result.solid_amounts[1] > 0);
            CHECK(result.solid_affinity_decades[0] < 0 && result.residual_norm() <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
        } else {
            CHECK(!result.success && result.convergence.cause == "solid_classification");
            CHECK(result.message.find("unresolved solid affinity") != std::string::npos);
            CHECK(result.coordinates.empty() && result.solid_diagnostic_coordinates.size() == c.unknown_count());
            const auto at = c.prepare(result.solid_diagnostic_coordinates);
            const double affinity = c.solid_affinity(at, 0);
            CHECK(affinity > policy::EQUILIBRIUM_ROW_RESIDUAL.value && affinity <= result.solid_classification_errors[0]);
            CHECK(result.solid_present == std::vector<bool>{false});
            CHECK(result.residuals == c.evaluate_at(at).values);
            CHECK(result.classified_residuals == c.classified_residuals(at, result.residuals));
            CHECK(result.last_rank && result.last_rank->basis == "canonical" && result.last_rank->rank == c.unknown_count());
        }
    }
}

void solid_inventory() {
    auto model = brine();
    solid_selection(model);
    auto p = salt(6);
    auto copy = p.solids.front();
    copy.name = "copy";
    p.solids.push_back(copy);
    auto c = compile_problem(model,p);
    auto at = c.prepare(c.generic_point());
    at.amount[0] = c.feed_total;
    for (std::size_t i = 0; i < 3; ++i) at.composition[0][i] = p.feed.values[i] / c.feed_total;
    // Two individually possible withdrawals compete for the same 6 mol
    // chloride. The more favorable one must take it all.
    const auto x = solid_donor_transfer(c, at, {0,1}, {-1,-2});
    CHECK(x.status == InventoryStatus::Optimal && x.amounts[0] == 0 && std::abs(x.amounts[1]-6) <= 6e-10);
    const auto tie = solid_donor_transfer(c, at, {0,1}, {-1,-1});
    CHECK(tie.status == InventoryStatus::Optimal && std::abs(tie.amounts[0]-6) <= 6e-10 && tie.amounts[1] == 0);
    c.solids[0].present = true;
    at.point[*c.solids[0].column] = 1;
    const auto exchange = solid_donor_transfer(c, at, {1}, {-1});
    CHECK(exchange.status == InventoryStatus::Optimal && exchange.amounts[0] == 0);
    CHECK(std::abs(exchange.amounts[1]-7) <= 7e-10);
    c.solids[1].present = true;
    at.point[*c.solids[1].column] = 2;
    EquilibriumResult diagnostic;
    CHECK(reduce_solid_face(c, at.point, {0,1}, diagnostic) == InventoryStatus::Optimal);
    CHECK(at.point[*c.solids[0].column] == 3 && at.point[*c.solids[1].column] == 0);
    c.solids[1].log_k -= .01;
    CHECK(reduce_solid_face(c, at.point, {0,1}, diagnostic) == InventoryStatus::Optimal);
    CHECK(at.point[*c.solids[0].column] == 0 && at.point[*c.solids[1].column] == 3);
}

void pure_saturation() {
    const HelmholtzModel model(properties_support::ethane());
    auto p = equilibrium_support::bubble_at(250);
    p.feed.values = {1};
    p.pressure.value = 1.3e6;
    const auto c = compile_problem(model,p);
    BoundaryEvent event{};
    event.kind = BoundaryKind::PhaseAppears;
    event.name = "V";
    event.boundary = solve(model,p);
    CHECK(c.rank == 1 && event.boundary.amounts[1] == 0);
    event.path.direction.pressure_pa = -1;
    const auto result = boundary_actions(c,event,{{O::PhaseAmount,1},{O::EquilibriumIsobaricHeatCapacity}});
    CHECK(result.event.status == BoundaryStatus::SingularJacobian && result.event.cause == "singular_jacobian");
    CHECK(!result.event.before.actions && !result.event.after.actions);
}

void coalescence() {
    const HelmholtzModel model(properties_support::aqueous_electrolyte());
    EquilibriumProblem p;
    p.temperature = FreeValue::fixed(298.15);
    p.pressure = FreeValue::variable(1e5);
    p.prescribed_liquid_composition = std::vector<double>{.98,.01,.01};
    for (const auto* name : {"a", "b"}) {
        PhaseSpec liquid;
        liquid.name = name;
        liquid.kind = PhaseKind::Liquid;
        liquid.composition_guess = *p.prescribed_liquid_composition;
        p.phases.push_back(liquid);
    }
    const auto c = compile_problem(model,p);
    BoundaryEvent e{};
    e.kind = BoundaryKind::PhaseAppears;
    e.name = "b";
    e.boundary = solve_compiled(c);
    CHECK(e.boundary.topology_event == TopologyEvent::PhasesCoalesced);
    CHECK(recording_support::refusal([&] { boundary_actions(c,e,{{O::PhaseFraction}}); }) ==
          "solved-state observable phase ordinal");
    const auto r = boundary_actions(c,e,{{O::PhaseAmount,1}});
    CHECK(r.event.status == BoundaryStatus::CoalescedPhases && r.event.cause == "phases_coalesced");
    CHECK(!r.event.before.actions && !r.event.after.actions);
    CHECK(recording_support::refusal([&] { boundary_actions(c,r.event,{{O::PhaseFraction}}); }) ==
          "solved-state observable phase ordinal");
}
} // namespace

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.boundary-event.solid-lcp", "solid-lcp"}, solid_complementarity},
        {{"native.boundary-event.solid-inventory", "solid-inventory"}, solid_inventory},
        {{"native.boundary-event.bubble", "bubble"}, bubble},
        {{"native.boundary-event.halite", "halite"}, halite},
        {{"native.boundary-event.solid-bounds", "solid-bounds"}, solid_bounds},
        {{"native.boundary-event.reference-errors", "reference-errors"}, reference_errors},
        {{"native.boundary-event.row-errors", "row-errors"}, row_errors},
        {{"native.boundary-event.pure-saturation", "pure-saturation"}, pure_saturation},
        {{"native.boundary-event.coalescence", "coalescence"}, coalescence},
    });
}
