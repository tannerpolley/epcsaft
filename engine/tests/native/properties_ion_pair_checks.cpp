// #467 IP1. Manufactured divalent salt on the aqueous model. No fitted chemistry.
#include "equilibrium_support.hpp"
#include "properties_checks_shared.hpp"
#include "properties/helmholtz_tape.hpp"
#include <cppad/utility/romberg_one.hpp>

namespace properties_checks {
namespace {
using namespace epcsaft;
using Vector = std::vector<double>;
constexpr double T = 298.15, P = 1e5, a = 4.25;
constexpr double vacuum = ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C /
    (4 * PI * VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K * ANGSTROM_M);

void relative(double actual, double expected) {
    CHECK(std::isfinite(actual) && std::isfinite(expected) && std::abs(actual - expected) <= 1e-12 * std::abs(expected));
}

// Silva et al. (2026) Eq. 23 after u=a/r, differentiated under the integral.
// For small q use the exp remainder at zero to avoid subtracting terms through q².
double integral(double b, int k = 0) {
    const auto integrand = [=](long double u) {
        const long double q = b * u;
        if (q < .5L) {
            long double sum = 0;
            for (int j = 4; j <= 22; j += 2)
                if (j >= k) sum += 2 * std::pow(static_cast<long double>(b), j-k) * std::pow(u, j-4)
                                  / std::tgamma(static_cast<long double>(j-k+1));
            return sum;
        }
        const long double subtraction = k == 0 ? 2 + q*q : k == 1 ? 2*q : k == 2 ? 2 : 0;
        return std::pow(u, k-4) * ((k % 2 ? 2 * std::sinh(q) : 2 * std::cosh(q)) - subtraction);
    };
    long double error;
    const auto value = CppAD::RombergOne(integrand, 0.L, 1.L, 12, 9, error);
    CHECK(error <= 1e-12L * value);
    return double(4 * PI * a*a*a * value);
}

void series() {
    const int last = int(policy::EBELING_LAST_M.value);
    const long double cap = policy::EBELING_MAX_B.value;
    for (int k = 0; k <= 5; ++k) {
        const auto term = [&](int m) {
            return 2*m < k ? 0.L : std::pow(cap, 2*m-k) / (std::tgamma(2*m-k+1.L) * (2*m-3));
        };
        long double sum = 0;
        for (int m = 2; m <= last; ++m) sum += term(m);
        const auto ratio = cap*cap / ((2*last+4-k)*(2*last+3-k));
        const auto bound = term(last+1) / ((1-ratio)*sum);
        std::printf("Ebeling order=%d relative-tail=%.12g\n", k, double(bound));
        CHECK(ratio < 1 && bound <= std::numeric_limits<double>::epsilon() / 2);
    }
    using AD = CppAD::AD<double>;
    std::vector<AD> input{1.0};
    CppAD::Independent(input);
    CppAD::ADFun<double> tape(input, {ebeling_volume(input[0], AD(a))});
    CHECK(ebeling_volume(0., a) == 0.);
    for (double b : {1., std::nextafter(2., 1.), 2., std::nextafter(2., 3.), 7., 30.}) {
        double factorial = 1;
        for (int k = 0; k <= 5; ++k) {
            if (k) factorial *= k;
            const double value = tape.Forward(k, Vector{k == 0 ? b : k == 1 ? 1. : 0.})[0] * factorial;
            const double expected = integral(b, k);
            std::printf("Ebeling b=%.17g order=%d K=%.15g relative-error=%.6g\n", b,k,value,value/expected-1);
            CHECK(value > 0);
            relative(value, expected);
        }
    }
    CHECK(recording_support::refusal([&] { (void)ebeling_volume(std::nextafter(30., 31.), a); }).find("Ebeling b") != std::string::npos);
}

Parameters salt(bool pair, ElectrolyteForm form = ElectrolyteForm::DebyeHuckel) {
    auto p = properties_support::aqueous_electrolyte();
    p.charge_number = {0, 2, -2};
    p.electrolyte_form = form;
    if (msa_screening(form)) p.msa_diameter_angstrom = {0, 3.25, 5.75};
    p.ion_suppression_coefficient = {0, 0, 0};
    if (pair) {
        p.site_component = {0, 0, 1, 2};
        p.site_multiplicity.assign(4, 1);
        p.association_active.assign(16, 0);
        p.association_active[1] = p.association_active[4] = 1;
        p.association_energy_over_k.resize(16);
        p.association_volume.resize(16);
        for (auto* values : {&p.association_energy_over_k, &p.association_volume})
            std::swap((*values)[2], (*values)[4]);
        p.association_active[11] = p.association_active[14] = ASSOCIATION_ION_PAIR_EDGE;
        p.contact_distance_angstrom.assign(16, 0.);
        p.contact_distance_angstrom[11] = p.contact_distance_angstrom[14] = a;
    }
    return p;
}

void admission() {
    const auto refuse = [](Parameters p, const char* name, std::vector<ActiveParameter> active = {}) {
        const auto cause = recording_support::refusal([&] { (void)HelmholtzModel(p, active); });
        CHECK(cause.find(name) != std::string::npos);
    };
    auto p = salt(true);
    for (int count : {0, -1}) {
        auto bad = p;
        bad.site_multiplicity.back() = count;
        refuse(bad, "site_multiplicity");
    }
    for (int z : {0, 1}) {
        auto bad = p;
        bad.charge_number[2] = z;
        refuse(bad, "opposite-sign");
    }
    auto bad = p;
    bad.site_pathway = {0,0,1,2};
    refuse(bad, "pathway");
    bad = p;
    bad.permittivity_form = {};
    refuse(bad, "permittivity_form");
    bad = p;
    bad.electrolyte_form = {};
    refuse(bad, "electrolyte_form");
    refuse(p, "contact_distance", {{ParameterFamily::ContactDistance, {1,4}}});
    refuse(p, "contact_distance", {{ParameterFamily::AssociationVolume, {11,14}}});
    for (double d : {0., -1., std::numeric_limits<double>::infinity()}) {
        bad = p;
        bad.contact_distance_angstrom[11] = bad.contact_distance_angstrom[14] = d;
        refuse(bad, "contact_distance");
    }
    p.contact_distance_angstrom[11] = p.contact_distance_angstrom[14] = .5;
    CHECK(recording_support::refusal([&] { (void)HelmholtzModel(p).state(T, 55000, {.98,.01,.01}); })
          .find("Ebeling b") != std::string::npos);
}

// Independent BMCSL contact and derivative when n+ and n- increase together at fixed solvent density.
std::pair<double,double> contact(const Parameters& p, double rho, const Vector& x) {
    const auto d = segment_diameter(T, p, segment_sigma(T, p));
    const double r = d[1]*d[2]/(d[1]+d[2]);
    double eta = 0, z = 0, deta = 0, dz = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double c = PI/6 * p.segment_count[i]*d[i]*d[i];
        const double ni = rho * NUMBER_DENSITY_PER_ANGSTROM3 * x[i];
        eta += ni*c*d[i];
        z += ni*c*r;
        if (i) { deta += c*d[i]; dz += c*r; }
    }
    const double w = 1/(1-eta), u = z*w;
    return {w*(1+u)*(1+2*u), w*w*(deta*(1+6*u+6*u*u) + dz*(3+4*u))};
}

void states(ElectrolyteForm form) {
    const bool msa = msa_screening(form);
    const std::string prefix = msa ? "ip/msa/" : "ip/dh/";
    auto p = salt(true, form);
    p.permittivity_form = PermittivityForm::DensityTemperature;
    p.dielectric_volume_m3_per_mol[0] = .0005;
    p.dielectric_temperature_k[0] = 1100;
    const Vector x{.98,.01,.01};
    constexpr double rho = 60000, V = 1/rho;
    const double n = rho * x[1] * NUMBER_DENSITY_PER_ANGSTROM3;
    const std::vector<ActiveParameter> active{{ParameterFamily::ContactDistance,{11,14}}};
    const HelmholtzModel model(p, active);
    const auto state = model.state(T, rho, x);
    auto off = salt(false, form);
    off.permittivity_form = p.permittivity_form;
    off.dielectric_volume_m3_per_mol = p.dielectric_volume_m3_per_mol;
    off.dielectric_temperature_k = p.dielectric_temperature_k;
    const auto plain = HelmholtzModel(off).state(T, rho, x);
    CHECK(state.debye_huckel == plain.debye_huckel && state.msa == plain.msa && state.born == plain.born);
    CHECK(state.bulk_relative_permittivity == plain.bulk_relative_permittivity);
    const auto sigma = segment_sigma(T,p), diameter = segment_diameter(T,p,sigma);
    const double central = association_delta(T, rho, x, p, sigma, diameter)[11];
    const double ell = vacuum / (T*(1+rho*x[0]*.0005*(1100/T-1))), b = 4*ell/a;
    const double kappa = std::sqrt(32*PI*ell*n);
    double exponent = -b*kappa*a/(1+kappa*a);
    if (msa) {
        const double d = 3.25, e = 5.75;
        const double gamma = electrolyte_contribution(T,rho,x,x,p).inverse_length;
        const double c = PI/(2*(1-PI*n*(d*d*d+e*e*e)/6));
        const double u = 1/(1+gamma*d), v = 1/(1+gamma*e);
        const double pn = 2*n*(d*u-e*v)/(1+c*n*(d*d*d*u+e*e*e*v));
        const double qi = (2-c*pn*d*d)*u, qj = (-2-c*pn*e*e)*v;
        relative(gamma*gamma, PI*ell*n*(qi*qi+qj*qj));
        exponent = -2*ell*(qi*qj+4)/(d+e);
        auto matched = p;
        matched.msa_diameter_angstrom = {0,a,a};
        const double restricted = (std::sqrt(1+2*kappa*a)-1)/(2*a);
        const double amplitude = 1/(1+restricted*a);
        relative(association_delta(T,rho,x,matched,sigma,diameter)[11],
                 integral(b)*contact(matched,rho,x).first*std::exp(b*(amplitude*amplitude-1)));
    }
    relative(central, integral(b) * contact(p,rho,x).first * std::exp(exponent));
    const double X = 2/(1+std::sqrt(1+4*n*central));
    relative(state.site_fractions[2], X);
    relative(state.site_fractions[3], X);
    // With X=1 the tape's mass-action residual in row 2 is n Delta.
    const Vector point{T,V,x[0],x[1],x[2],a};
    const auto tape = detail::HelmholtzTape::record(model, point, Vector(4,1), {});
    Vector input = point;
    input.resize(point.size()+4, 1.);
    const double taped = tape->forward_zero(input)[3]/n;
    Taylor<2> density(rho);
    density.c[1] = rho;
    const auto electro = electrolyte_contribution(T,density,x,x,p,&sigma);
    const auto series_delta = association_delta(T,density,x,p,sigma,diameter,&electro);
    std::printf("%sDelta central=%.15g tape=%.15g Taylor=%.15g X=%.15g P=%.12g\n",
        prefix.c_str(),central,taped,series_delta[11].c[0],X,state.pressure);
    relative(taped,central);
    relative(series_delta[11].c[0],central);
    const auto d = model.evaluate(T,V,x,DerivativeOrder::Hessian);
    const auto isothermal = model.isothermal(T,V,x);
    relative(isothermal.value,d.value);
    relative(isothermal.gradient[1],d.gradient[1]);
    relative(state.pressure,GAS_CONSTANT_J_PER_MOL_K*T*(rho-isothermal.gradient[1]));
    relative(d.value, std::inner_product(point.begin()+1,point.begin()+5,d.gradient.begin()+1,0.));
    const Vector steps{.004,.002,.001,.0005,.00025,.000125,.0000625,.00003125};
    const auto context = model_inputs(p,T,V,x);
    const Vector thermal{T,0,0,0,0,0}, volume{0,V,0,0,0,0}, salt_direction{0,0,-.02,.01,.01,0}, distance{0,0,0,0,0,a};
    const auto energy = [&](const Vector& q, const std::vector<Vector>& axes) {
        auto changed = p;
        changed.contact_distance_angstrom[11] = changed.contact_distance_angstrom[14] = q.back();
        const HelmholtzModel shifted(changed, active);
        const Vector amounts(q.begin()+2,q.end()-1);
        if (axes.size() >= 3) return shifted.residual_energy_action(q[0], q[1], amounts, axes).action.value();
        const auto center = shifted.evaluate(q[0],q[1],amounts,DerivativeOrder::Hessian);
        if (axes.empty()) return center.value;
        if (axes.size() == 1) return std::inner_product(axes[0].begin(),axes[0].end(),center.gradient.begin(),0.);
        double value = 0;
        for (std::size_t i = 0; i < q.size(); ++i)
            for (std::size_t j = 0; j < q.size(); ++j)
                value += axes[0][i]*axes[1][j]*center.hessian[i*q.size()+j];
        return value;
    };
    const auto verify = [&](const std::string& id, std::vector<Vector> axes, std::optional<double> target = {}) {
        const double exact = target ? *target : energy(point,axes);
        const Vector axis = axes.back();
        axes.pop_back();
        ladder(prefix+id,"1",exact,steps,[&](double h) {
            Vector q = point;
            for (std::size_t i=0; i<q.size(); ++i) q[i] += h*axis[i];
            return energy(q,axes);
        },context);
    };
    verify("pressure",{volume},1-state.compressibility_factor);
    for (std::size_t i=0; i<x.size(); ++i) {
        Vector axis(point.size());
        axis[2+i] = x[i];
        verify("ln-phi/"+std::to_string(i),{axis},x[i]*(state.log_fugacity_coefficient.value()[i].value()
                                                  + std::log(state.compressibility_factor)));
    }
    for (const auto& [name,axis] : std::map<std::string,Vector>{{"T",thermal},{"V",volume},{"x",salt_direction},{"a",distance}})
        for (int order = 1; order <= 3; ++order)
            verify(name+std::to_string(order), std::vector<Vector>(order,axis));
    verify("Vx",{volume,salt_direction});
    verify("TVx",{thermal,volume,salt_direction});
    verify("Tva",{thermal,volume,distance});
    const auto pressure = [&](double h, int order) {
        const DensityActionDirection direction{0.,rho,{0.,0.,0.},{}};
        const auto row = model.density_actions(T,rho*(1+h),x,{PropertyObservable::Pressure},
                                              std::vector<DensityActionDirection>(order,direction)).results.front();
        return order ? row.action.value() : row.value.value();
    };
    for (int k=1; k<=3; ++k)
        ladder(prefix+"P-rho"+std::to_string(k),"Pa",pressure(0,k),steps,[&](double h) { return pressure(h,k-1); },context);
    // The third action of Cv consumes fifth derivatives of the Helmholtz energy.
    const auto cv = [&](double h, int order) {
        const DensityActionDirection direction{T,0.,{0.,0.,0.},{}};
        const auto result = model.density_actions(T*(1+h),rho,x,{PropertyObservable::ResidualIsochoricHeatCapacity},
                                                   std::vector<DensityActionDirection>(order,direction));
        CHECK(result.maximum_energy_order == std::size_t(order+2));
        return result.results.front().action.value();
    };
    ladder(prefix+"Cv-T3","J/mol/K",cv(0,3),steps,[&](double h) { return cv(h,2); },context);
}

void insertion() {
    // A charged background is a finite state. Keep the salt-free Reference convention.
    auto p = properties_support::li_mg_cl_water(false);
    const Vector x{.97,0.,.01,.02};
    const double rho = 45000;
    const auto base = HelmholtzModel(p).state(T,rho,x);
    p.site_component = {1,3};
    p.site_multiplicity = {1,1};
    p.association_energy_over_k = p.association_volume = Vector(4);
    p.association_active = {0,ASSOCIATION_ION_PAIR_EDGE,ASSOCIATION_ION_PAIR_EDGE,0};
    p.contact_distance_angstrom = {0,a,a,0};
    const auto paired = HelmholtzModel(p).state(T,rho,x);
    const auto sigma = segment_sigma(T,p);
    const double delta = association_delta(T,rho,x,p,sigma,segment_diameter(T,p,sigma))[1];
    const double s = x[3]*rho*NUMBER_DENSITY_PER_ANGSTROM3*delta;
    const double shift = paired.residual_chemical_potential_over_rt[1].value()-base.residual_chemical_potential_over_rt[1].value();
    std::printf("insertion s=%.15g shift=%.15g expected=%.15g\n",s,shift,-std::log1p(s));
    CHECK(std::abs(shift + std::log1p(s)) <= 1e-12);
    relative(paired.site_fractions[0],1/(1+s));
    relative(paired.site_fractions[1],1.);
}

// Propagate the achieved pressure error through d(mu/RT)/d(log rho) = 1 - V F_Vi
// for both ions. Include the absolute roundoff scale of the mu and log Z subtraction.
double numerical_error(const HelmholtzModel& model, const State& state) {
    const double v = 1/state.molar_density;
    const auto d = model.evaluate(T,v,state.composition,DerivativeOrder::Hessian);
    const double dr = std::abs(state.pressure-P)*v/state.pressure_density_derivative;
    double error = 0;
    for (std::size_t i : {3,4}) {
        const double slope = 1 - v*d.hessian[d.gradient.size()+i];
        error += std::abs(slope)*dr + std::numeric_limits<double>::epsilon()
            * (std::abs(d.gradient[i]) + std::abs(std::log(P*v/(GAS_CONSTANT_J_PER_MOL_K*T))) + 1);
    }
    return error/2;
}

void pressure_domain() {
    auto p = salt(true);
    p.permittivity_form = PermittivityForm::DensityTemperature;
    p.dielectric_temperature_k[0] = 1100;
    p.dielectric_volume_m3_per_mol[0] = .00012;
    const Vector solvent{1,0,0};
    auto plain = salt(false);
    plain.permittivity_form = p.permittivity_form;
    plain.dielectric_temperature_k = p.dielectric_temperature_k;
    plain.dielectric_volume_m3_per_mol = p.dielectric_volume_m3_per_mol;
    const auto off = HelmholtzModel(plain).state_at_pressure(T,P,solvent,DensityBranch::Liquid);
    const HelmholtzModel model(p);
    const auto root = model.state(T,off.molar_density,solvent);
    std::printf("solvent rho=%.15g P=%.15g b=%.12g\n",root.molar_density,root.pressure,
                4*vacuum/(T*a*root.bulk_relative_permittivity));
    CHECK(recording_support::refusal([&] { (void)model.state(T,40000,solvent); }).find("Ebeling b") != std::string::npos);
    const auto ref = infinite_dilution_reference(model,T,P,solvent,{1,2},{1,1});
    relative(ref.solvent_state.value().molar_density,off.molar_density);

    p.dielectric_volume_m3_per_mol[0] = .0005;
    const Vector x{.98,.01,.01};
    for (auto form : {ElectrolyteForm::DebyeHuckelBorn, ElectrolyteForm::MsaBorn}) {
        p.electrolyte_form = form;
        if (msa_screening(form)) p.msa_diameter_angstrom = {0,3.25,5.75};
        const HelmholtzModel fluid(p);
        const auto state = fluid.state_at_pressure(T,P,x,DensityBranch::Liquid);
        const auto replay = fluid.state(T,state.molar_density,x);
        std::printf("liquid msa=%d rho=%.15g P=%.15g epsilon=%.12g b=%.12g\n",msa_screening(form),
                    state.molar_density,replay.pressure,replay.bulk_relative_permittivity,
                    4*vacuum/(T*a*replay.bulk_relative_permittivity));
        CHECK(state.density_pressure_closure->requested_tolerance_met && replay.pressure_density_derivative > 0);
        CHECK(state.returned_density_branch() == DensityBranch::Liquid);
    }
}

void dipolar_domain() {
    const Vector solvent{1,0,0};
    auto p = salt(true);
    p.permittivity_form = PermittivityForm::DipolarPerturbation;
    p.dipole_scaling_debye2[0] = 3.3;
    p.correlation_integral_parameter[0] = .25;
    p.contact_distance_angstrom[11] = p.contact_distance_angstrom[14] = 3.35;
    const HelmholtzModel model(p);
    const double rho = HelmholtzModel(salt(false)).state_at_pressure(T,P,solvent,DensityBranch::Liquid).molar_density;
    const auto direct = model.state(T,rho,solvent);
    CHECK(model.state(T,50000,solvent).pressure < P && model.state(T,60000,solvent).pressure > P);
    CHECK(direct.pressure_density_derivative > 0 && std::abs(direct.pressure-P) <= 1e-10*P);
    const auto state = model.state_at_pressure(T,P,solvent,DensityBranch::Liquid);
    const auto ref = infinite_dilution_reference(model,T,P,solvent,{1,2},{1,1});
    std::printf("dipolar rho=%.15g ref=%.15g P=%.15g slope=%.12g b=%.12g\n",state.molar_density,
        ref.solvent_state.value().molar_density,direct.pressure,direct.pressure_density_derivative,
        4*vacuum/(T*3.35*direct.bulk_relative_permittivity));
    relative(state.molar_density,rho);
    relative(ref.solvent_state.value().molar_density,rho);
    for (double amount : {std::nextafter(1.,0.), std::nextafter(1.,2.)})
        relative(model.state_at_pressure(T,P,{amount,0,0},DensityBranch::Liquid).molar_density,rho);

    // A monotone law clips only the low end. The inward endpoints must pass
    // both the direct and volume lanes, the adjacent outward densities must fail.
    const auto intervals = [&] { return properties::ion_pair_density_domain(T,solvent,p,1,90000).intervals; };
    const auto admitted = [&](double r) {
        for (double value : {r,1/(1/r)}) {
            const double eps = bulk_relative_permittivity(T,value,solvent,p);
            if (!(eps > 0 && 4*bjerrum_length_angstrom(T,eps)/p.contact_distance_angstrom[11] <= 30)) return false;
        }
        return true;
    };
    const auto check = [&](double in, double out) {
        CHECK(admitted(in) && !admitted(std::nextafter(in,out)));
    };
    auto domain = intervals();
    CHECK(domain.size() == 1 && domain[0][0] < rho && domain[0][1] > rho);
    check(domain[0][0],0.);
    check(domain[0][1],INFINITY);
    p.correlation_integral_parameter[0] = 0.;
    domain = intervals();
    CHECK(domain.size() == 1 && domain[0][1] == 90000);
    check(domain[0][0],0.);

    // At y=0 epsilon=1. With y=-rho/20000 and a2=0, epsilon(-1/2)<1/2
    // while epsilon(-1)>1/2, separating vapor and liquid by an excluded band.
    p.dipole_scaling_debye2[0] = 0.;
    p.contact_distance_angstrom[11] = p.contact_distance_angstrom[14] = 4*vacuum/(T*30*.5);
    domain = intervals();
    CHECK(domain.size() == 1 && domain[0][0] == 1 && domain[0][1] == 90000);
    p.polarizability_scaling_angstrom3[0] = -3/(4*PI*NUMBER_DENSITY_PER_ANGSTROM3*20000);
    domain = intervals();
    CHECK(domain.size() == 2 && domain[0][1] < 10000 && domain[1][0] > 10000);
    check(domain[0][1],INFINITY);
    check(domain[1][0],0.);
    const HelmholtzModel split(p);
    // With a positive integral parameter the upper tail turns down again.
    // Equal derivative signs at the two ends now hide both stationary points.
    p.correlation_integral_parameter[0] = .01;
    const auto bounded = intervals();
    CHECK(bounded.size() == 2 && bounded[1][0] < 40000 && bounded[1][1] > 40000);
    check(bounded[0][1],INFINITY);
    check(bounded[1][0],0.);
    check(bounded[1][1],INFINITY);
    DensityRoot vapor;
    const auto liquid = solve_density(split,T,3000,solvent,DensityBranch::Liquid,{},&vapor,nullptr,true);
    std::printf("signed gap=(%.15g,%.15g) vapor=%.15g liquid=%.15g\n",domain[0][1],domain[1][0],
                vapor.molar_density,liquid.molar_density);
    CHECK(vapor.molar_density < domain[0][1] && liquid.molar_density > domain[1][0]);
    for (const auto& root : {liquid,vapor}) {
        const auto anchored = split.state_at_pressure(T,3000,solvent,root.branch,root.molar_density);
        relative(anchored.molar_density,root.molar_density);
    }
    CHECK(recording_support::refusal([&] {
        (void)split.state_at_pressure(T,3000,solvent,DensityBranch::Liquid,10000);
    }).find("outside the admitted density domain") != std::string::npos);
}

void dilute() {
    const auto p = salt(true);
    const HelmholtzModel paired(p), plain(salt(false));
    const Vector solvent{1,0,0};
    const auto on = infinite_dilution_reference(paired,T,P,solvent,{1,2},{1,1});
    const auto off = infinite_dilution_reference(plain,T,P,solvent,{1,2},{1,1});
    for (int i : {0,1}) CHECK(std::abs(on.log_fugacity[i]-off.log_fugacity[i]) <= 1e-12);
    const double ell = vacuum/(T*p.relative_permittivity[0]), b = 4*ell/a;
    const double K = integral(b), infinity = K*contact(p,on.solvent_state.value().molar_density,solvent).first;
    bool resolved = false, passed = true;
    for (double m : {1e-3,1e-4,1e-5,1e-6,1e-7}) {
        const auto ip = electrolyte_activity(paired,T,P,solvent,{1,2},{1,1},m,on);
        const auto zero = electrolyte_activity(plain,T,P,solvent,{1,2},{1,1},m,off);
        const auto& x = ip.state.composition;
        const double rho = ip.state.molar_density, n = rho*x[1]*NUMBER_DENSITY_PER_ANGSTROM3;
        const double denominator = n*infinity;
        const double shift = ip.mean_ionic_log_molality_scale - zero.mean_ionic_log_molality_scale;
        const double R = shift/denominator;
        const auto mean = [](const State& state) {
            const auto& mu = state.residual_chemical_potential_over_rt;
            return (mu[1].value()+mu[2].value())/2 + std::log(state.molar_density);
        };
        const double bp = std::abs(mean(plain.state(T,rho,x))-mean(zero.state))/denominator;
        const double numerical = (numerical_error(paired,ip.state)+numerical_error(plain,zero.state)
            + (std::abs(on.log_fugacity[0]-off.log_fugacity[0])+std::abs(on.log_fugacity[1]-off.log_fugacity[1]))/2)/denominator;
        const auto [g,dg] = contact(p,rho,x);
        const double G = K*g/infinity, ka = a*std::sqrt(32*PI*ell*n), h = b*ka, v = h/(1+ka);
        const double y = std::exp(-v), d = G*y, s = denominator*d;
        // Constant solvent permittivity, so 2 n h' = h exactly.
        const double nd = n*K*dg*y/infinity - d*h/(2*(1+ka)*(1+ka));
        double quadratic = 0;
        for (int k=22; k>=2; --k) quadratic = (v*v - v*quadratic)/k;
        const double E = (G-1)*y + quadratic + h-v;
        const double bound = std::abs(E) + .5*std::abs(nd+h/2) + 1.5*s*s/denominator + s*std::abs(nd) + bp + numerical;
        const double defect = std::abs(R+1-1.25*h);
        std::printf("dilute m=%g rho=%.15g rho0=%.15g slope=%.12g slope0=%.12g R=%.12g (R+1)/h=%.12g "
                    "defect=%.8g bound=%.8g h/8=%.8g B_P=%.8g numerical=%.8g\n",m,rho,zero.state.molar_density,
                    ip.mean_ionic_log_molality_scale/std::sqrt(m),zero.mean_ionic_log_molality_scale/std::sqrt(m),
                    R,(R+1)/h,defect,bound,h/8,bp,numerical);
        passed &= std::isfinite(bound) && defect <= bound;
        resolved |= m < 1e-6 && bound < h/8;
    }
    CHECK(passed && resolved);
}

void bubble() {
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(salt(true));
    auto request = equilibrium_support::bubble_at(T);
    request.feed.values = {.98,.01,.01};
    request.phases[0].support = {0,1,2};
    request.phases[0].composition_guess = request.feed.values;
    request.phases[1].support = {0};
    request.phases[1].composition_guess = {1.};
    const auto result = solve_equilibrium(model,request);
    std::printf("bubble success=%d pressure=%.15g iterations=%zu evaluations=%zu Hessians=%zu residual=%.9g %s\n",
                result.success,result.pressure.value_or(NAN),result.iterations,result.evaluations,
                result.hessian_calls,result.convergence.residual,result.message.c_str());
    CHECK(result.success && result.pressure.value() > 0 && result.requested_tolerance_met.value());
    for (std::size_t phase : {0,1}) {
        const double charge = 2*(result.mole_fractions.at(3*phase+1)-result.mole_fractions.at(3*phase+2));
        std::printf("bubble phase=%zu charge=%.15g tolerance=%.8g\n",phase,charge,result.convergence.criterion->value);
        CHECK(std::abs(charge) <= result.convergence.criterion->value);
    }
}
}  // namespace

void ion_pair() {
    series();
    admission();
    states(epcsaft::ElectrolyteForm::DebyeHuckelBorn);
    states(epcsaft::ElectrolyteForm::MsaBorn);
    insertion();
    dilute();
    bubble();
    pressure_domain();
    dipolar_domain();
}
}  // namespace properties_checks
