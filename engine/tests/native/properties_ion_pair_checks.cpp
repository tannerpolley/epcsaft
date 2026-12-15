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

// #602 D7. The primitive and aqueous tests use no fitted chemistry.
namespace bimsa {
using W = WiderScalar;
constexpr double D = 4.75;
const Vector x{.98,.01,.01};
const std::vector<ActiveParameter> active{{ParameterFamily::ContactDistance,{11,14}},
    {ParameterFamily::MsaDiameter,{1,2}}, {ParameterFamily::Kij,{1,3}}};

Parameters aqueous() {
    auto p = salt(true, ElectrolyteForm::SymmetricBiMsa);
    p.msa_diameter_angstrom = {0,D,D};
    p.ion_suppression_coefficient = {0,3,3};
    return p;
}

void refused(const Parameters& p, const char* reason, const std::vector<ActiveParameter>& coordinates = {}) {
    const auto cause = recording_support::refusal([&] { (void)HelmholtzModel(p, coordinates); });
    CHECK(cause.find(reason) != std::string::npos);
}

void excluded_crossing() {
    // §4.4. At fixed b_D = 40 vary only a/D, so b = 40/(a/D).
    const W level = W(81)/625, c = level/(80*W(PI)), u = W(1)/5;
    const W ck = 6*wide_math::exp(W(110)/9);
    const auto strength = [&](W ratio) {
        return c*ratio*ratio*ratio*integral(double(40/ratio))/(a*a*a);
    };
    W lo = W(8)/5, hi = 4;
    CHECK(strength(lo) > ck && strength(hi) < ck);
    for (int i=0; i<60; ++i) {
        const W mid = (lo+hi)/2;
        if (strength(mid) > ck) lo = mid;
        else hi = mid;
    }
    relative(double(strength(hi)), double(ck));
    const auto fraction = [&](W v) {
        return 2/(1+wide_math::sqrt(1+4*ck*wide_math::exp(40*(1/((1+v)*(1+v))-1))));
    };
    const auto h = [&](W v) { return v*v*(1+v)*(1+v)*(1+v)/(v+fraction(v)); };
    const W f = fraction(u), df = 80*f*(1-f)/((2-f)*(1+u)*(1+u)*(1+u));
    const W dh = h(u)*(2/u+3/(1+u)-(1+df)/(u+f));
    relative(double(f),1./3);
    relative(double(df),500./81);
    relative(double(h(u)),81./625);
    relative(double(dh),-.123);
    CHECK(h(0) < level && h(W(.19)) > level && h(W(.21)) < level && h(1) > level);
    auto p = aqueous();
    p.msa_diameter_angstrom = {0,1,1};
    p.contact_distance_angstrom[11] = p.contact_distance_angstrom[14] = double(hi);
    refused(p,"0 < a <= D");
    std::printf("BiMSA excluded a/D=%.12g b=%.12g X=%.12g X'=%.12g H'=%.12g\n",
        double(hi), double(40/hi), double(f), double(df), double(dh));
}

void domain() {
    const auto p = aqueous();
    for (auto indices : std::vector<std::vector<std::size_t>>{{1},{2},{2,1},{1,1},{0,2},{1,3}}) {
        refused(p,"common msa_diameter",{{ParameterFamily::MsaDiameter,indices}});
        const HelmholtzModel model(p,active);
        const auto failure = recording_support::refusal([&] {
            (void)model.density_actions(T,60000,x,{PropertyObservable::Pressure},
                {{0,0,{0,0,0},{{ParameterFamily::MsaDiameter,indices,1}}}});
        });
        CHECK(failure.find("common msa_diameter") != std::string::npos);
    }
    refused(p,"common msa_diameter",{{ParameterFamily::MsaDiameter,{1}},{ParameterFamily::MsaDiameter,{2}}});
    auto bad = p;
    bad.site_pathway = {0,0,1,1};
    bad.pathway_weight = {1,0,0};
    bad.pathway_loading = {1,0};
    refused(bad,"unweighted");
    for (int i : {2,3}) {
        bad = p;
        bad.site_correction.assign(4,0);
        bad.site_correction[i] = 1;
        refused(bad,"uncorrected");
    }
    bad = p;
    bad.site_correction = {1};
    refused(bad,"site arrays");
    bad = p;
    bad.charge_number[1] = 1;
    refused(bad,"equal-magnitude");
    bad = p;
    bad.site_multiplicity[2] = 2;
    refused(bad,"unit ion");
    bad = p;
    bad.association_active[2] = bad.association_active[8] = 1;
    refused(bad,"one opposite");
    bad = p;
    bad.msa_diameter_angstrom.clear();
    refused(bad,"explicit msa_diameter");
    for (double diameter : {a, double(NAN)}) {
        bad = p;
        bad.msa_diameter_angstrom[1] = diameter;
        refused(bad,"msa_diameter");
    }
    bad = p;
    bad.contact_distance_angstrom[11] = bad.contact_distance_angstrom[14] = std::nextafter(D,INFINITY);
    refused(bad,"0 < a <= D");
    for (const auto& entry : std::vector<std::pair<ParameterFamily, std::size_t>>{
            {ParameterFamily::BornDiameter, 1}, {ParameterFamily::BornCDielectric, 0},
            {ParameterFamily::IonicRegionRelativePermittivity, 0}}) {
        const auto family = entry.first;
        const auto slot = entry.second;
        const auto error = recording_support::refusal([&] { (void)HelmholtzModel(p, {{family, {slot}}}); });
        CHECK(error.find("Born") != std::string::npos);
    }
    require_bimsa_contact(1.,30.,30.);
    for (const auto& trial : std::vector<std::array<double,3>>{{std::nextafter(1.,0.),30,30},
            {1,std::nextafter(30.,31.),30},{1,29,30},{NAN,1,1},{1,NAN,1},{1,1,NAN}})
        CHECK(!recording_support::refusal([&] { require_bimsa_contact(trial[0],trial[1],trial[2]); }).empty());

    // A trial is a fully mapped point. Reject before replay and leave the accepted jet intact.
    const HelmholtzModel model(p,active);
    const Vector center{T,1./60000,.98,.01,.01,a,D,p.k_ij[1]};
    auto tape = detail::HelmholtzTape::record(model, center, Vector(4,1), {});
    Vector point = center;
    point.resize(12,1);
    tape->forward_zero(point);
    point[6] = a;
    const auto valid = tape->forward_zero(point);
    Vector direction(12);
    direction[6] = 1;
    const auto tangent = tape->function.Forward(1,direction);
    for (int slot : {5,6}) {
        auto trial = point;
        trial[slot] = std::nextafter(a,slot == 5 ? INFINITY : 0.);
        const auto error = recording_support::refusal([&] { (void)tape->forward_zero(trial); });
        CHECK(error.find("0 < a <= D") != std::string::npos);
        CHECK(tape->forward_zero(point) == valid && tape->function.Forward(1,direction) == tangent);
    }
    auto equal = p;
    equal.msa_diameter_angstrom = {0,a,a};
    const HelmholtzModel fresh(equal,active);
    const auto replay = detail::HelmholtzTape::record(fresh, Vector(point.begin(),point.begin()+8),Vector(4,1),{});
    CHECK(replay->forward_zero(point) == valid && replay->function.Forward(1,direction) == tangent);
}

void limits() {
    auto p = aqueous();
    for (const auto& pair : std::vector<BiMsaInputs<double>>{{.001,.001,30,1,integral(30)/(a*a*a)},
            {.001,.001,7,1,0},{.001,0,7,1,100},{0,.001,7,1,100}}) {
        const auto& [np,nm,lambda,d,k] = pair;
        const double u = bimsa_root(pair), c = (np+nm)/2;
        const auto field = bimsa_field(u,pair);
        CHECK(field.slope > 0 && std::abs(field.residual/u) <= 1e-12);
        if (np*nm*k == 0) {
            CHECK(field.bonds == 0);
            relative(u,bimsa_unpaired(c,lambda,d));
        }
    }
    const Vector pure{1,0,0};
    const auto solvent = HelmholtzModel(p).state(T,55000,pure);
    CHECK(solvent.msa == 0 && solvent.site_fractions[2] == 1 && solvent.site_fractions[3] == 1);
    auto plain = p;
    plain.electrolyte_form = ElectrolyteForm::Msa;
    const HelmholtzModel bimsa_model(p), plain_model(plain);
    const double rho_one = 55000., c_one = .5 * 550. * NUMBER_DENSITY_PER_ANGSTROM3;
    const double lambda_one = 4. * vacuum * (1. + 3. * .01) / (T * p.relative_permittivity[0]);
    const double u0_one = bimsa_unpaired(c_one, lambda_one, D);
    const double y0_one = std::exp((lambda_one / D) * (1. / ((1. + u0_one) * (1. + u0_one)) - 1.));
    const double ke_one = integral(lambda_one / a);
    for (const auto& [one, present, missing] : std::vector<std::tuple<Vector, int, int>>{
            {Vector{.99,.01,0}, 2, 3}, {Vector{.99,0,.01}, 3, 2}}) {
        const auto bimsa_state = bimsa_model.state(T, rho_one, one);
        const auto plain_state = plain_model.state(T, rho_one, one);
        relative(bimsa_state.msa, plain_state.msa);
        const double delta_ref = ke_one * contact(p, rho_one, one).first * y0_one;
        relative(bimsa_state.site_fractions[missing], 1. / (1. + 550. * NUMBER_DENSITY_PER_ANGSTROM3 * delta_ref));
        relative(bimsa_state.site_fractions[present], 1.);
    }
    // Dilution in sqrt(c). Extrapolate the normalized leading shift to zero.
    const W k = 200;
    const auto shift = [&](W r) {
        const W c = r*r;
        const W u0 = bimsa_unpaired(c,W(7),W(4));
        return (bimsa_root(BiMsaInputs<W>{c,c,7,4,k})/u0-1)/(-k*c/2);
    };
    const W coarse = shift(W(1e-5)), fine = shift(W(1e-6));
    CHECK(wide_math::abs(fine-1) < wide_math::abs(coarse-1) && wide_math::abs(fine-1) < W(.001));
    std::printf("BiMSA dilute shift/(-Kc/2) %.12g %.12g\n",double(coarse),double(fine));
}

// Wider independent check. Solve the *two* unreduced stationarity equations by
// bisection at neutrality and the same central 2x2 inverse at every positive degree.
// Only the unchanged hard-chain and dispersion terms use the Engine kernels.
using Jet = Taylor<3,W>;
Jet reference(const Parameters& p, double v, const Vector& direction) {
    std::array<Jet,8> y{Jet(T),Jet(v),Jet(x[0]),Jet(x[1]),Jet(x[2]),Jet(a),Jet(D),Jet(p.k_ij[1])};
    for (std::size_t i=0; i<y.size(); ++i) y[i].c[1] = direction[i];
    const auto& [t,volume,water,plus,minus,distance,d,kij] = y;
    const Jet total = water+plus+minus, scale = NUMBER_DENSITY_PER_ANGSTROM3/volume;
    const Jet np = plus*scale, nm = minus*scale, c = (np+nm)/2;
    const Jet lambda = 4*vacuum*(1+3*(plus+minus)/total)/(t*p.relative_permittivity[0]);
    const Jet b = lambda/distance;
    const auto mapped = detail::make_tape_parameters<Jet>(p,{{ParameterFamily::Kij,{1,3}}},{kij});
    const auto sigma = segment_sigma(t,mapped), diam = segment_diameter(t,mapped,sigma);
    const std::vector<Jet> fractions{water/total,plus/total,minus/total};
    const auto terms = residual_helmholtz(t,total/volume,fractions,mapped,sigma,diam,{},{});
    Jet z2, eta;
    for (int i=0; i<3; ++i) {
        const Jet z = (PI/6)*scale*y[i+2]*p.segment_count[i]*diam[i]*diam[i];
        z2 += z;
        eta += z*diam[i];
    }
    const auto g = [&](Jet reduced) {
        const Jet r = reduced*z2/(1-eta);
        return (1+r)*(1+2*r)/(1-eta);
    };
    const Jet ww = water*scale*g(diam[0]/2)*p.association_volume[1]*sigma[0]*sigma[0]*sigma[0]
        *scalar_expm1(p.association_energy_over_k[1]/t);
    const Jet xw = 2/(1+scalar_sqrt(1+4*ww));
    // Independently integrate K and its b derivatives, compose with b(t).
    const Jet db = b-b.c[0];
    Jet volume_k;
    for (int i=3; i>=0; --i) volume_k = volume_k*db + integral(double(b.c[0]),i)/std::tgamma(i+1.);
    const Jet ratio = distance/a, K = volume_k*ratio*ratio*ratio*g(diam[1]*diam[2]/(diam[1]+diam[2]));
    const Jet factor = 2*PI*lambda*d*d, bd = lambda/d;
    const Jet u0 = (scalar_sqrt(1+4*scalar_sqrt(factor*c))-1)/2;
    const auto unbound = [&](W z) {
        const W delta = K.c[0]*wide_math::exp(bd.c[0]*(1/((1+z)*(1+z))-1));
        return 2/(1+wide_math::sqrt(1+4*c.c[0]*delta));
    };
    W lo = 0, hi = u0.c[0];
    for (int i=0; i<80; ++i) {
        const W mid = (lo+hi)/2, h = 1+mid;
        if (mid*mid*h*h*h > factor.c[0]*c.c[0]*(mid+unbound(mid))) hi = mid;
        else lo = mid;
    }
    Jet u(hi), q(c.c[0]*(1-unbound(hi)));
    const W h = 1+hi, A = 2/unbound(hi)-1, B = 2*bd.c[0]*q.c[0]/(h*h*h);
    const W C = factor.c[0], E = hi*h*h*(2+5*hi)-C*c.c[0], det = A*E-B*C;
    CHECK(det > 0);
    for (int j=1; j<=3; ++j) {
        const Jet one = 1+u, delta = K*scalar_exp(bd*(1/(one*one)-1));
        const W f = (q-delta*(np-q)*(nm-q)).c[j];
        const W r = (u*u*one*one*one-factor*(c*one-q)).c[j];
        q.c[j] = (B*r-E*f)/det;
        u.c[j] = (C*f-A*r)/det;
    }
    // Gamma_MSA - Gamma0 is quadratic in the imbalance. Stationarity therefore
    // makes evaluation of the primitive potential at Gamma0 exact through degree 3.
    const Jet h0 = 1+u0, diff = (np-nm)*d/h0;
    const Jet transverse = -lambda*diff*diff/(2/PI+2*c*d*d*d*(1/h0-W(1)/3));
    const Jet gamma = u/d, field = gamma*gamma*gamma/(3*PI)-2*c*lambda*gamma/(1+u);
    const Jet edge = np*scalar_log(1-q/np)+nm*scalar_log(1-q/nm)+q;
    return total*(terms.hard_chain+terms.dispersion) + water*(2*scalar_log(xw)+1-xw)
        + (field+edge+transverse)/scale;
}

void derivatives() {
    const auto p = aqueous();
    const HelmholtzModel model(p,active);
    const auto ref = solvent_reference(model,T,P,{1,0,0});
    const auto activity = solvent_activity(model,T,P,x,ref);
    CHECK(activity.solvent_activity && activity.state.pressure_density_derivative > 0);
    const auto& state = activity.state;
    const double rho = state.molar_density, v = 1/rho;
    const auto center = model.evaluate(T,v,x,DerivativeOrder::Hessian);
    const Vector scales{T,v,.98,.01,.01,a,D,1};
    const auto axis = [&](int i) { Vector e(8); e[i] = scales[i]; return e; };
    const auto check = [](double got, double expected, double cancellation = 0.) {
        const double norm = std::max({std::abs(got),std::abs(expected),cancellation});
        if (!(std::isfinite(got) && std::isfinite(expected) && std::abs(got-expected) <= 1e-10*norm))
            std::printf("BiMSA mismatch got=%.17g expected=%.17g scale=%.12g\n",got,expected,norm);
        CHECK(std::isfinite(got) && std::isfinite(expected) && std::abs(got-expected) <= 1e-10*norm);
    };
    const auto direct = electrolyte_contribution(T,rho,x,x,p);
    const double c = rho*x[1]*NUMBER_DENSITY_PER_ANGSTROM3, lambda = 4*direct.bjerrum_length;
    const double u = direct.inverse_length*D, X = state.site_fractions[2], h = 1+u;
    const double bare = integral(lambda/a)*contact(p,rho,x).first;
    const double delta = bare*std::exp(lambda/D*(1/(h*h)-1));
    const double bond = X*(1+c*delta*X)-1, field = u*u*h*h*h/(2*PI*lambda*D*D*c)-(X+u);
    CHECK(std::abs(bond) <= 1e-12 && std::abs(field)/(X+u) <= 1e-12);
    CHECK(std::abs(field+u) > u/2);
    const auto stationary = [&](W z) {
        const W h = 1+z;
        const W strength = bare*wide_math::exp(W(lambda/D)*(1/(h*h)-1));
        const W unbound = 2/(1+wide_math::sqrt(1+4*c*strength));
        return z*z*h*h*h-2*PI*lambda*D*D*c*(unbound+z);
    };
    W lower = 0, upper = (wide_math::sqrt(1+2*D*wide_math::sqrt(W(8*PI*lambda*c)))-1)/2;
    CHECK(stationary(lower) < 0 && stationary(upper) > 0);
    for (int i=0; i<80; ++i) {
        const W z = (lower+upper)/2;
        if (stationary(z) < 0) lower = z;
        else upper = z;
    }
    relative(u,double(upper));
    auto ip = p;
    ip.electrolyte_form = ElectrolyteForm::Msa;
    const auto frozen = HelmholtzModel(ip).state(T,rho,x);
    CHECK(state.msa+state.association < frozen.msa+frozen.association);
    std::printf("BiMSA rho=%.15g X=%.15g u=%.15g Rbond=%.4g Rfield=%.4g F-IP1=%.12g aw=%.15g\n",
        rho,X,u,bond,field,state.msa+state.association-frozen.msa-frozen.association,*activity.solvent_activity);
    const auto hessian = [&](int i, int j) { return center.hessian.at(8*i+j)*scales[i]*scales[j]; };
    double euler = 0;
    for (int i=1; i<=4; ++i) euler += center.gradient[i]*scales[i];
    check(euler,center.value);
    // Fixed T,P neutral composition tangent. The pressure equation closes V.
    const double dv = -(hessian(1,3)+hessian(1,4)-.02/.98*hessian(1,2))/(1+hessian(1,1));
    double gd = 0, norm = 0;
    for (int i=2; i<=4; ++i) {
        const double term = hessian(i,3)+hessian(i,4)-.02/.98*hessian(i,2)+dv*(hessian(i,1)-scales[i]);
        gd += term;
        norm += std::abs(term);
    }
    check(gd,0,norm);
    double floor;
    const auto density = properties::density_volume_taylor(model,T,rho,x,floor);
    std::array<Jet,8> jets;
    for (int i=0; i<8; ++i) jets[i] = reference(p,v,axis(i));
    check(center.value,double(jets[0].c[0]));
    double worst = 0;
    const auto compare = [&](double got, W expected, double scale = 0.) {
        check(got,double(expected),scale);
        const double norm = std::max(std::abs(double(expected)),scale);
        if (norm > 0) worst = std::max(worst,std::abs(got-double(expected))/norm);
    };
    const auto mixed = [&](int i, int j) {
        auto path = axis(i);
        path[j] += scales[j];
        return double(reference(p,v,path).c[2]-jets[i].c[2]-jets[j].c[2]);
    };
    for (int i=0; i<8; ++i) {
        compare(center.gradient[i]*scales[i],jets[i].c[1]);
        compare(hessian(i,i),2*jets[i].c[2]);
        for (int j=0; j<i; ++j) {
            const double expected = mixed(i,j);
            const bool independent = i == 7 && (j == 5 || j == 6);
            const double scale = independent ? double(wide_math::abs(jets[i].c[2])+wide_math::abs(jets[j].c[2])) : 0;
            compare(hessian(i,j),expected,scale);
            compare(hessian(j,i),expected,scale);
        }
    }
    for (const auto& indices : std::vector<std::array<int,3>>{{0,0,0},{1,1,1},{2,2,2},{3,3,3},{4,4,4},{5,5,5},
            {6,6,6},{1,6,6},{3,5,6},{0,1,4},{2,3,4},{0,2,7},{0,5,6},{3,3,4}}) {
        auto order = indices;
        W expected = 0;
        for (int mask=1; mask<8; ++mask) {
            Vector path(8);
            int sign = 1;
            for (int i=0; i<3; ++i)
                if (mask & (1<<i)) path[indices[i]] += scales[indices[i]];
                else sign = -sign;
            expected += sign*reference(p,v,path).c[3];
        }
        do {
            const auto exact = model.residual_energy_action(T,v,x,{axis(order[0]),axis(order[1]),axis(order[2])});
            CHECK(exact.action);
            compare(*exact.action,expected);
        } while (std::next_permutation(order.begin(),order.end()));
    }
    const Vector neutral{0,0,-.02,.01,.01,0,0,0};
    compare(model.residual_energy_action(T,v,x,{neutral,neutral,neutral}).action.value(),6*reference(p,v,neutral).c[3]);
    for (int j=0; j<=3; ++j) compare(density.c[j]*std::pow(v,j),jets[1].c[j]);
    for (int i=5; i<=7; ++i) {
        const double vprime = -mixed(1,i)/(1+double(2*jets[1].c[2]));
        const double log_aw = mixed(2,i)/x[0]+vprime*(mixed(2,1)/x[0]-1);
        compare(*state.density_parameter_derivative.at(i-5)*scales[i],-rho*vprime);
        compare(*activity.solvent_activity_parameter_derivative.at(i-5)*scales[i],*activity.solvent_activity*log_aw);
    }
    std::printf("BiMSA worst scaled jet error=%.4g Euler=%.4g Gibbs-Duhem=%.4g drho/dD=%.12g daw/dD=%.12g\n",
        worst,euler-center.value,gd,*state.density_parameter_derivative[1],*activity.solvent_activity_parameter_derivative[1]);
}
}  // namespace bimsa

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
Parameters field_salt(bool pair = false) {
    auto p = salt(pair);
    p.charge_number = {0, 1, -1};
    p.permittivity_form = PermittivityForm::LocalFieldDensity;
    p.local_field_order = {0, 1, 2};
    p.local_field_orientation_law = {OrientationLaw::IapwsR897, OrientationLaw::None, OrientationLaw::None};
    p.local_field_dipole = {6.138e-30, 0, 0};
    p.local_field_polarizability = {1.636e-40, 0, 0};
    p.local_field_reducing_volume = p.local_field_b = p.local_field_d = p.local_field_e =
        p.local_field_reference_temperature = p.solvation_factor = p.relative_permittivity =
        p.permittivity_reference_temperature_k = Vector(3);
    p.local_field_cross_even = p.local_field_cross_odd = p.local_field_suppression_volume =
        p.born_shell_loading_volume = p.born_shell_thickness = Vector(9);
    p.ionic_region_relative_permittivity = 0;
    return p;
}

void field_switch() {
    using AD = CppAD::AD<double>;
    using Series = Taylor<4>;
    std::vector<AD> z{0., .125};
    CppAD::Independent(z);
    const auto root = local_field_root(z[0], z[1]);
    CppAD::ADFun<double> tape(z, {root.epsilon, root.q});
    for (double base : {.25, 1.875-8e-16, 1.875-4e-16, 1.875, 1.875+4e-16, 1.875+8e-16, 100., .25}) {
        Series a(base), b(.125);
        a.c[1] = .8;
        b.c[1] = -.03;
        b.c[2] = .05;
        const auto response = local_field_root(a, b);
        const auto c = a + 9*b;
        const auto q = response.q, e = response.epsilon;
        const auto check = [&](const Series& first, const Series& second, const Series& third) {
            for (int i = 0; i <= 4; ++i) {
                const double scale = std::abs(first.c[i]) + std::abs(second.c[i]) + std::abs(third.c[i]);
                CHECK(std::abs(first.c[i] + second.c[i] + third.c[i]) <= 1e-10 * scale);
            }
        };
        check(2*(1-b)*q*q, (3-c)*q, -c);
        check(2*(1-b)*e*e, -(1+a+5*b)*e, -(1+2*b));
        for (int i = 0; i <= 4; ++i) {
            const auto values = tape.Forward(i, Vector{a.c[i], b.c[i]});
            CHECK(close(values[0], e.c[i], 1e-10) && close(values[1], q.c[i], 1e-10));
        }
    }
}

void field_limits() {
    auto p = field_salt();
    const Vector wet{.96, .02, .02};
    const auto vacuum_response = local_field_response(T, 0., wet, p);
    CHECK(vacuum_response.epsilon == 1 && vacuum_response.q == 0);
    CHECK(local_field_response(T, 10., Vector{0, .5, .5}, p).q == 0);
    relative(local_field_root(0., .125).epsilon, 1.25/.875);
    for (const Vector& x : {Vector{1,0,0}, wet}) {
        const double mu = p.local_field_dipole[0];
        const double slope = AVOGADRO_PER_MOL*x[0]/VACUUM_PERMITTIVITY_F_PER_M *
            (p.local_field_polarizability[0]+mu*mu/(3*BOLTZMANN_J_PER_K*T));
        const double rho = std::ldexp(1., -55)/slope;
        const auto v = local_field_response(T, rho, x, p);
        CHECK(v.epsilon == 1 && v.q > 0 && v.q < std::ldexp(1., -53));
        relative(v.q/rho, slope);
        p.electrolyte_form = ElectrolyteForm::DebyeHuckelBorn;
        p.born_shell_loading_volume[1] = p.born_shell_loading_volume[3] = 1e-4;
        p.born_shell_thickness[1] = p.born_shell_thickness[3] = .7;
        p.born_shell_dielectric_fraction = .2;
        Taylor<2> density(0.);
        density.c[1] = 1;
        Taylor<2> direct;
        for (auto work : {BornWorkForm::DirectGasSafe, BornWorkForm::C1Shell}) {
            p.born_work_form = work;
            const auto at = [&](auto r) {
                const auto response = local_field_response(T, r, x, p);
                return born_contribution(T, r, x, p, response.epsilon, response.q);
            };
            const double expected = -vacuum/T * slope * (x[1]/p.born_diameter_angstrom[1]+x[2]/p.born_diameter_angstrom[2]);
            // Hold the solvent response fixed and isolate each ion's weight,
            // including insertion on the ion-free ray where epsilon rounds to one.
            for (auto i : {1, 2}) {
                Vector weights{x[0], 0., 0.};
                weights[i] = 1.;
                const double single = born_contribution(T, rho, weights, p, v.epsilon, v.q);
                relative(-single * T * p.born_diameter_angstrom[i] / (vacuum * rho), slope);
            }
            relative(at(rho)/rho, expected);
            auto series = at(density);
            CHECK(series.c[0] == 0);
            relative(series.c[1], expected);
            if (work == BornWorkForm::DirectGasSafe) direct = series;
            else if (x[1] > 0) {
                const double correction = vacuum/T * slope * x[1]/p.born_diameter_angstrom[1] * .8*.7*1e-4*x[0];
                relative(series.c[2] - direct.c[2], correction);
                const double loaded = at(50000.);
                p.born_shell_dielectric_fraction = 1;
                const double transparent = at(50000.);
                p.born_shell_dielectric_fraction = .2;
                p.born_shell_thickness[1] = p.born_shell_thickness[3] = 0;
                const double empty = at(50000.);
                p.born_work_form = BornWorkForm::DirectGasSafe;
                relative(transparent, at(50000.));
                relative(empty, at(50000.));
                CHECK(loaded > empty);
            }
        }
    }
}

void field_neutral_face() {
    for (auto form : {PermittivityForm::LocalFieldDensity, PermittivityForm::LocalFieldDensityIonSuppression})
        for (auto reduction : {LocalFieldReduction::PartialDensity, LocalFieldReduction::CommonReducedDensity}) {
            auto p = field_salt();
            p.permittivity_form = form;
            p.local_field_reduction = reduction;
            if (reduction == LocalFieldReduction::CommonReducedDensity) p.local_field_reducing_volume[0] = 1/55340.;
            if (local_field_ion_suppression(form))
                p.local_field_suppression_volume[1] = p.local_field_suppression_volume[3] = .00016;
            auto neutral = p;
            neutral.local_field_order = {0};
            neutral.charge_number = {0};
            neutral.electrolyte_form = {};
            neutral.ionic_dispersion = {};
            Taylor<4> rho(55000.);
            rho.c[1] = 1000;
            const Vector x{1,0,0}, pure{1};
            auto parent = electrolyte_contribution(T, rho, x, x, p);
            auto selected = electrolyte_contribution(T, rho, pure, pure, neutral);
            CHECK(parent.susceptibility.c == selected.susceptibility.c);
            CHECK(parent.bulk_relative_permittivity.c == selected.bulk_relative_permittivity.c);
            CHECK(parent.screening.c == selected.screening.c && parent.screening.c[0] == 0);
            // Mixed temperature/density through nested Taylor lanes versus polarization.
            using Dual = Taylor<1>;
            Dual t(T);
            t.c[1] = 10;
            Taylor<1, Dual> density(Dual(55000.));
            density.c[1] = Dual(1000.);
            const auto mixed = local_field_response(t, density, std::vector<Dual>{Dual(1)}, neutral).q.c[1].c[1];
            const auto along = [&](double dr) {
                Taylor<2> temp(T), r(55000.);
                temp.c[1] = 10;
                r.c[1] = dr;
                return local_field_response(temp, r, std::vector<Taylor<2>>{Taylor<2>(1.)}, neutral).q.c[2];
            };
            CHECK(close(mixed, (along(1000.) - along(-1000.))/2, 1e-10));
        }
}

void field_response_paths() {
    auto p = field_salt();
    const Vector wet{.96,.02,.02};
    p.permittivity_form = PermittivityForm::LocalFieldDensityIonSuppression;
    p.local_field_suppression_volume[1] = p.local_field_suppression_volume[3] = .00016;
    using AD = CppAD::AD<double>;
    std::vector<AD> input{T,10,.02};
    CppAD::Independent(input);
    std::vector<AD> x{1-2*input[2], input[2], input[2]};
    const auto v = local_field_response(input[0], input[1], x, p);
    CppAD::ADFun<double> tape(input, {v.epsilon, v.q});
    for (double rho : {10., 55000., 2000., 1.}) {
        Taylor<4> t(T), density(rho), ion(.02);
        t.c[1] = 10;
        density.c[1] = 100.;
        ion.c[1] = .01;
        const std::vector<Taylor<4>> fractions{1-2*ion,ion,ion};
        const auto response = local_field_response(t, density, fractions, p);
        for (int k = 0; k <= 4; ++k) {
            const auto point = tape.Forward(k, Vector{t.c[k],density.c[k],ion.c[k]});
            CHECK(close(response.epsilon.c[k],point[0],1e-10) && close(response.q.c[k],point[1],1e-10));
        }
    }
    // Independent D2 law from the defining quadratic, with no optical background.
    p.local_field_polarizability[0] = 0;
    Taylor<4> density(55000.);
    density.c[1] = 55000.;
    const auto e = local_field_response(T,density,wet,p).epsilon;
    const auto recovered = (2*e+1)*(e-1)/e;
    p.permittivity_form = PermittivityForm::LocalFieldDensity;
    p.local_field_suppression_volume.assign(9, 0);
    const auto base = local_field_response(T,density,wet,p).epsilon;
    const auto unsuppressed = (2*base+1)*(base-1)/base;
    const auto expected = unsuppressed/(1+.00016*wet[1]*density);
    for (int k = 0; k <= 4; ++k) CHECK(close(expected.c[k],recovered.c[k],1e-10));
    // Release normalization preserves the two optical invariants with Engine constants.
    const double ratio = (6.0221367e23/AVOGADRO_PER_MOL)*VACUUM_PERMITTIVITY_F_PER_M*4e-7*PI*
        SPEED_OF_LIGHT_M_PER_S*SPEED_OF_LIGHT_M_PER_S;
    p.local_field_polarizability[0] = ratio*1.636e-40;
    p.local_field_dipole[0] = 6.138e-30*std::sqrt(ratio*BOLTZMANN_J_PER_K/1.380658e-23);
    CHECK(std::abs(local_field_response(300.,55317.35,Vector{1,0,0},p).epsilon - 77.74735) < 5e-6);
    p.electrolyte_form = ElectrolyteForm::Msa;
    p.msa_diameter_angstrom = {0,20,20};
    const double contact = 6/(PI*.04*8000*NUMBER_DENSITY_PER_ANGSTROM3);
    relative(HelmholtzModel(p).molar_density_upper_bound(T, wet), contact);
}

void field_actions() {
    auto p = field_salt();
    p.electrolyte_form = ElectrolyteForm::DebyeHuckelBorn;
    p.permittivity_form = PermittivityForm::LocalFieldDensityIonSuppression;
    p.local_field_suppression_volume[1] = p.local_field_suppression_volume[3] = .00016;
    const Vector x{.96,.02,.02};
    const std::vector<std::vector<double>> composition{{x[0],0},{x[1],0},{x[2],0}};
    for (auto work : {BornWorkForm::DirectGasSafe, BornWorkForm::C1Shell}) {
        p.born_work_form = work;
        if (work == BornWorkForm::C1Shell) {
            p.born_shell_loading_volume[1] = p.born_shell_loading_volume[3] = .00002;
            p.born_shell_thickness[1] = p.born_shell_thickness[3] = .5;
            p.born_shell_dielectric_fraction = .1;
        }
        const HelmholtzModel model(p, {{ParameterFamily::BornDiameter, {1}}});
        const auto state = model.state_at_pressure(T, P, x, DensityBranch::Liquid);
        const double rho = state.molar_density;
        std::printf("local-field work=%d rho=%.15g P=%.15g slope=%.15g\n", int(work), rho, state.pressure,
                    state.pressure_density_derivative);
        CHECK(state.pressure_density_derivative > 0 && state.density_parameter_derivative.at(0));
        const double rho_d = *state.density_parameter_derivative[0];
        const auto action = model.density_actions(T, rho, x, {PropertyObservable::Pressure},
            {{0,0,{0,0,0},{{ParameterFamily::BornDiameter,{1},1}}}});
        CHECK(action.results.at(0).action && state.permittivity_parameter_derivative.at(0));
        const double pd = *action.results[0].action;
        CHECK(pd != 0);
        relative(rho_d, -pd/state.pressure_density_derivative);
        const auto slope = model.bulk_relative_permittivity_series({T,0}, {rho,1}, composition, {0})[1];
        CHECK(model.bulk_relative_permittivity_series({T,0}, {rho,0}, composition, {1})[1] == 0);
        const double expected = slope * rho_d;
        relative(state.permittivity_parameter_derivative.at(0).value(), expected);
        Vector gradient(6);
        gradient[1] = -slope * rho * rho;
        for (const auto& g : {Vector{}, gradient})
            relative(detail::pressure_permittivity_derivative(model, T, rho, x, g, 0, rho_d), expected);
    }
}

void field_density_domain() {
    auto p = field_salt();
    const Vector pure{1,0,0};
    auto packing = salt(false);
    // Move close packing above the R8 zero at both control temperatures.
    packing.sigma_constant[0] = p.sigma_constant[0] = 2.5;
    for (double t : {T, 320.}) {
        const HelmholtzModel model(p);
        const auto bound = model.molar_density_upper_bound(t, pure);
        const auto poly = iapws_orientation_coefficients(t);
        const auto g = [&](double rho) {
            double sum = 0;
            for (int i = 0; i <= 10; ++i) sum += poly[i]*std::pow(rho/IAPWS_CRITICAL_MOLAR_DENSITY,i);
            return sum;
        };
        auto geometric = HelmholtzModel(packing).molar_density_upper_bound(t, pure);
        CHECK(g(geometric) < 0 && bound < geometric);
        double lo = 0;
        properties::finite_boundary(lo, geometric, [&](double rho) { return g(rho) > 0; });
        relative(bound, lo);
        const auto target = model.state(t, 10., pure);
        CHECK(target.pressure_density_derivative > 0);
        for (auto anchor : {std::optional<double>{}, std::optional<double>{10.05}})
            CHECK(close(model.state_at_pressure(t, target.pressure, pure, DensityBranch::Vapor, anchor).molar_density, 10., 1e-10));
    }
    p.local_field_polarizability[0] = 3*VACUUM_PERMITTIVITY_F_PER_M/(AVOGADRO_PER_MOL*10000);
    relative(HelmholtzModel(p).molar_density_upper_bound(T,pure), 10000);
    CHECK(!recording_support::refusal([&] { (void)local_field_response(T, 10001., pure, p); }).empty());
    p = field_salt(true);
    // Isolate the dielectric maximum on a stable repulsive solvent.
    p.dispersion_energy_over_k[0] = 0;
    for (int slot : {1, 4}) {
        p.association_active[slot] = 0;
        p.association_energy_over_k[slot] = p.association_volume[slot] = 0;
    }
    p.local_field_orientation_law[0] = OrientationLaw::LogReducedDensity;
    p.local_field_polarizability[0] = 0;
    p.local_field_dipole[0] = 3e-29;
    p.local_field_reference_temperature[0] = T;
    p.local_field_b[0] = -1;
    const Vector x{.99999998,1e-8,1e-8};
    const double peak = 1000;
    p.local_field_reducing_volume[0] = 1/(x[0]*peak);
    const double maximum = local_field_response(T,peak,x,p).epsilon;
    const double k = .8*policy::EBELING_MAX_B.value*maximum;
    p.contact_distance_angstrom[11] = p.contact_distance_angstrom[14] = vacuum/(T*k);
    const auto intervals = properties::ion_pair_density_domain(T,x,p,1,20000);
    CHECK(!intervals.unresolved && intervals.intervals.size() == 1);
    relative(intervals.minimum_b, k/maximum);
    const auto independent = [&](double rho) {
        const double u = rho/peak;
        const double a = AVOGADRO_PER_MOL*x[0]*peak*9e-58/(VACUUM_PERMITTIVITY_F_PER_M*BOLTZMANN_J_PER_K*T)*u*std::exp(-u);
        const double epsilon = (1+a+std::sqrt((1+a)*(1+a)+8))/4;
        return k/epsilon <= policy::EBELING_MAX_B.value;
    };
    for (int i : {0,1}) {
        double inside = peak, outside = i ? 20000 : 1;
        CHECK(independent(inside) && !independent(outside));
        properties::finite_boundary(inside,outside,independent);
        relative(intervals.intervals[0][i], inside);
    }
    const HelmholtzModel model(p);
    const auto target = model.state(T, peak, x);
    CHECK(target.pressure_density_derivative > 0);
    for (auto anchor : {std::optional<double>{}, std::optional<double>{peak}})
        CHECK(close(model.state_at_pressure(T,target.pressure,x,DensityBranch::Vapor,anchor).molar_density,peak,1e-10));
    CHECK(recording_support::refusal([&] { (void)model.state_at_pressure(T,target.pressure,x,DensityBranch::Vapor,1.); })
          .find("outside the admitted") != std::string::npos);
    p.local_field_b[0] = -1e6;
    const auto unresolved = properties::ion_pair_density_domain(T,x,p,peak,std::nextafter(peak, INFINITY));
    CHECK(unresolved.unresolved && unresolved.intervals.empty());
}
}  // namespace

void local_field() {
    field_switch();
    field_limits();
    field_neutral_face();
    field_response_paths();
    field_actions();
    field_density_domain();
}

void ion_pair() {
    bimsa::excluded_crossing();
    bimsa::domain();
    bimsa::limits();
    bimsa::derivatives();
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
