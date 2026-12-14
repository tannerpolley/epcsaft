// #467 E3: Pitzer (1975), Eqs. 18–25, with the integral as numerical reference.
#include "properties_checks_shared.hpp"
#include "regression/fit.hpp"
#include <cppad/cppad.hpp>
#include <cppad/utility/romberg_one.hpp>

namespace properties_checks {
namespace {
using namespace epcsaft;
using AD = CppAD::AD<double>;

// Independent integral of x^k j^(k) in log(y). In q<3 sum the differentiated
// cubic remainder. Otherwise integrate its Laplace representation by parts.
long double reference(long double x, int k) {
    const auto integrand = [=](long double u) {
        const long double y = std::exp(u), q = x * std::exp(-y) / y;
        long double s = 0;
        if (q < 3) {
            long double term = std::pow(-q, k) / ((k+1)*(k+2)*(k+3));
            for (int n = 0; n < 48; ++n) {
                s += term;
                term *= -q * (n+k+1) / ((n+1)*(n+k+4));
            }
        } else {
            const long double e = std::exp(-q);
            long double g = (1 - e) / q;  // gamma(1,q)/q
            for (int n = 1; n <= k; ++n) g = n * g - std::pow(q, n-1) * e;
            const long double h = ((k+1)*g - std::pow(q, k)*e) / q;
            const long double l = ((k+2)*h - std::pow(q, k)*e) / q;
            s = (k % 2 ? -0.5L : 0.5L) * (g - 2*h + l);
        }
        return std::exp(-3*y) * s;
    };
    // R3 tail cutoffs. Width <= 2 resolves q near one even for trace x.
    long double result = 0;
    const long double end = std::log(60.L);
    for (long double a = std::log(std::min(x, 1.L)) - 90; a < end; a += 2) {
        long double error, value;
        for (int n = 5; ; ++n) {
            value = CppAD::RombergOne(integrand, a, std::min(end, a+2), n, n-2, error);
            if (error <= 64 * std::numeric_limits<long double>::epsilon() / std::max(1.L, x)) break;
            CHECK(n < 14);
            if (n >= 14) break;
        }
        result += value;
    }
    return result;
}

void integral_checks() {
    std::vector<AD> input{1.0};
    CppAD::Independent(input);
    CppAD::ADFun<double> tape(input, {scaled_mixing_integral(input[0])});
    // Table II subset transcribed in R3. Report printed deviations separately.
    struct Row { double x, j0, derivative, last_digit; };
    const Row table[] = {{.01,.0000706,.0127,1e-7}, {.02,.0002387,.0207,1e-7}, {.03,.0004806,.0275,1e-7},
        {.1,.0036028,.0586,1e-7}, {1,.11644,.1605,1e-5}, {2,.29416,.1906,1e-5}, {10,2.06328,.2342,1e-5},
        {24,5.57865,.2374,1e-5}, {32,7.38429,.2455,1e-5}, {100,24.23861,.2489,1e-5},
        {1000,249.07101,.2500,1e-5}, {10000,2499.01659,.2500,1e-5}};
    std::vector<double> grid{1e-100, 1e-32, 1e-16};
    for (int decade = -12; decade <= 4; ++decade) grid.push_back(std::pow(10., decade));
    for (double join : {.5, 1., 2.})
        for (double offset : {-1e-8, 0., 1e-8}) grid.push_back(join * (1 + offset));
    for (auto row : table) grid.push_back(row.x);
    std::array<double, 4> worst{};
    for (double x : grid) {
        double scaled[4];
        for (int k = 0; k <= 3; ++k) {
            scaled[k] = tape.Forward(k, std::vector<double>{k < 2 ? x : 0.})[0] * (k == 3 ? 6 : k == 2 ? 2 : 1);
            const double expected = reference(x,k);
            const double error = std::abs(scaled[k]/expected - 1);
            worst[k] = std::max(worst[k], error);
            std::printf("scaled-j,%.17g,%d,%.17g,%.17g,%.17g\n", x,k,scaled[k],expected,error);
            // R3 continuous relative estimates plus the 1e-12 normalized roundoff floor.
            CHECK(std::isfinite(error) && error <= (k == 3 ? 8e-12 : 1e-12));
        }
        if (x <= 1e-16) CHECK(close(-6*scaled[0] - std::log(x), .41971028513784208, 1e-12));
        for (auto row : table) if (row.x == x) {
            const double j0 = x*x*scaled[0], jp = x*(2*scaled[0] + scaled[1]);
            std::printf("printed,x=%.8g,J=%.17g,Jprime=%.17g,J1=%.17g,units=%.8g,%.8g\n",
                x,j0,jp,x*jp,(j0-row.j0)/row.last_digit,(jp-row.derivative)/1e-4);
            if (x != 24 && x != .02 && x != .03) CHECK(std::abs(j0-row.j0) <= row.last_digit);
            if (x != 24 && x != .01) CHECK(std::abs(jp-row.derivative) <= 1e-4);
        }
    }
    std::printf("max-relative-j,%.8g,%.8g,%.8g,%.8g\n",worst[0],worst[1],worst[2],worst[3]);

    std::vector<AD> strength{1.};
    CppAD::Independent(strength);
    CppAD::ADFun<double> mixing(strength, {electrostatic_mixing(1,2,AD(.39),strength[0])});
    for (double I : {1e-4, .1, 2.}) {
        const auto combination = [=](int k) {
            const auto j = [=](double z) {
                const double x = 6*z*.39*std::sqrt(I);
                return x*x*reference(x,k);
            };
            return (j(2) - (j(1)+j(4))/2) / (2*I);
        };
        const double theta = mixing.Forward(0, std::vector<double>{I})[0];
        const double slope = mixing.Forward(1, std::vector<double>{1})[0];
        std::printf("pair,%.17g,%.17g,%.17g\n", I, theta, slope);
        CHECK(std::abs(theta/combination(0)-1) <= 1e-12);
        CHECK(std::abs(slope/(combination(1)/(2*I))-1) <= 1e-12);
    }
    // d(theta)/d ln I approaches the exact coefficient of ln I for a 1:2 pair.
    for (double I : {1e-40, 1e-150, 1e-300}) {
        const double theta = mixing.Forward(0, std::vector<double>{I})[0];
        const double slope = mixing.Forward(1, std::vector<double>{I})[0];
        std::printf("trace,%.17g,%.17g,%.17g\n", I, theta, slope);
        CHECK(std::isfinite(theta) && close(slope, 3./8 * 2 * .39 * .39 * 9, 1e-12));
    }
}

Parameters asymmetric() {
    auto p = properties_support::li_mg_cl_water();
    auto& r = p.cation_mixing.front();
    r.form = ElectrostaticMixing::Unsymmetrical;
    r.reference_solvent = 0;
    r.slope_law = 0;
    p.temperature_law_reference_k = {298.15};
    p.temperature_law_term_law = {0,0,0};
    p.temperature_law_term_power = {0,1,2};
    p.temperature_law_coefficient = {.39,.002,.00001}; // manufactured temperature response
    p.temperature_law_coefficient_identity = {"intercept","linear","quadratic"};
    return p;
}

void thermodynamics() {
    const auto p = asymmetric();
    const double T = 308.15, V = 1./30000;
    const std::vector<double> x{.95,.01,.01,.03};
    const std::vector<ActiveParameter> active{{ParameterFamily::TemperatureLawCoefficient,{0}}};
    const HelmholtzModel model(p,active);
    const auto center = model.evaluate(T,V,x,DerivativeOrder::Hessian);
    const auto width = center.gradient.size();
    const std::vector<double> extensive{0,V,x[0],x[1],x[2],x[3],0};
    const double euler = std::inner_product(extensive.begin(),extensive.end(),center.gradient.begin(),0.) - center.value;
    double gd = 0;
    for (std::size_t row=1; row<=5; ++row) {
        const double residual = std::inner_product(extensive.begin(), extensive.end(),
            center.hessian.begin()+row*width, 0.) * extensive[row];
        CHECK(std::isfinite(residual));
        gd = std::max(gd,std::abs(residual));
    }
    std::printf("Euler,%.17g,Gibbs-Duhem,%.17g\n",euler,gd);
    CHECK(close(euler,0,1e-10) && gd <= 1e-10);

    // A charge-balanced, zero-sum motion. Include the active slope to check
    // the parameter chain independently of the thermal and composition paths.
    for (const auto& d : std::vector<std::vector<double>>{{40,0,0,0,0,0,0}, {0,0,-.05,.01,.01,.03,0},
                                                         {30,0,-.05,.01,.01,.03,.1}}) {
        const auto derivatives = [&](double step) {
            auto pp = p;
            pp.temperature_law_coefficient[0] += step*d.back();
            auto xx = x;
            for (std::size_t i=0; i<xx.size(); ++i) xx[i] += step*d[2+i];
            const auto f = HelmholtzModel(pp,active).evaluate(T+step*d[0], V, xx, DerivativeOrder::Hessian);
            std::array<double,3> result{f.value,0,0};
            for (std::size_t i=0; i<width; ++i) {
                result[1] += d[i]*f.gradient[i];
                for (std::size_t j=0; j<width; ++j) result[2] += d[i]*f.hessian[i*width+j]*d[j];
            }
            return result;
        };
        const auto base = derivatives(0);
        const auto third = model.residual_energy_action(T,V,x,{d,d,d});
        const double exact[]{base[1],base[2],third.action.value()};
        std::array<double,3> first{}, best{INFINITY,INFINITY,INFINITY};
        for (double h : {.01,.005,.0025,.00125,.000625,.0003125}) {
            const auto up = derivatives(h), down = derivatives(-h);
            for (int k=0; k<3; ++k) {
                const double fd = (up[k]-down[k])/(2*h);
                const double error = std::abs(fd-exact[k])/std::max(1.,std::abs(exact[k]));
                std::printf("ladder,%.0f,%d,%.8g,%.17g,%.17g,%.8g\n",d[0],k+1,h,exact[k],fd,error);
                CHECK(std::isfinite(error));
                if (h == .01) first[k] = error;
                if (h == .005) CHECK(first[k] <= 1e-6 || error <= .35*first[k]);
                best[k] = std::min(best[k],error);
            }
        }
        for (double error : best) CHECK(error <= 1e-6);
    }
    // Vary a spectator ion at fixed solvent mass and fixed pair amounts.
    // Its insertion enters only through I, never through the declared triple.
    auto extra = p;
    extra.charge_number.push_back(-2);
    std::vector<double> amounts{1./p.molar_mass_kg_per_mol[0], .1, .2, .1, .2};
    const double strength = .5*(.1+4*.2+.1+4*.2);
    std::vector<AD> n(amounts.begin(), amounts.end());
    CppAD::Independent(n);
    CppAD::ADFun<double> isolated(n, {cation_mixing_helmholtz(n,extra,AD(298.15))});
    const auto term = [](double z, double I, int k) {
        const double b = 6*z*.39;
        return b*b*reference(b*std::sqrt(I),k);
    };
    const auto theta = [&](double I, int k) {
        return .5*(term(2,I,k) - .5*(term(1,I,k)+term(4,I,k)));
    };
    // One kg of solvent at I=.09 puts the 1:1 and 1:2 arguments inside
    // the legacy degree-seven blend. Differentiate the quadrature in molality.
    const std::vector<double> blend{amounts[0],.01,.02,.01,.02};
    const double pair = 2*.01*.02*(-.2+theta(.09,0)), triple = .02*.01*.02*.01;
    const double slope = .01*.02*theta(.09,1)/.09;
    const std::vector<double> gradient{
        -p.molar_mass_kg_per_mol[0]*(pair+2*triple+.09*slope),
        (pair+triple)/.01+.5*slope, (pair+triple)/.02+2*slope, triple/.01+.5*slope, 2*slope};
    CHECK(std::abs(isolated.Forward(0,blend)[0]/(pair+triple)-1) <= 1e-12);
    const auto actual = isolated.Jacobian(blend);
    for (std::size_t i = 0; i < gradient.size(); ++i) CHECK(std::abs(actual[i]/gradient[i]-1) <= 1e-12);
    const auto mu = isolated.Jacobian(amounts);
    CHECK(close(mu[4], 2*.1*.2*theta(strength,1)/strength, 1e-12));
    amounts[1] = 0;
    amounts[3] = 0;
    CHECK(close(isolated.Jacobian(amounts)[1], 2*.2*(-.2+theta(.8,0)), 1e-12));

    auto negative = p;
    for (auto& z : negative.charge_number) z = -z;
    const auto reversed = HelmholtzModel(negative,active).evaluate(T,V,x,DerivativeOrder::Hessian);
    CHECK(cation_mixing_helmholtz(x,negative,T) == cation_mixing_helmholtz(x,p,T));
    const auto compare = [](const auto& left, const auto& right) {
        double worst = 0;
        for (std::size_t j=0; j<left.size(); ++j) {
            const auto relative = std::abs(left[j]-right[j])/std::max(1.,std::abs(right[j]));
            if (relative > worst) {
                std::printf("sign-reversal,%zu,%.17g,%.17g,%.17g\n",j,left[j],right[j],relative);
                worst = relative;
            }
            CHECK(std::isfinite(relative) && relative <= 1e-10);
        }
    };
    CHECK(close(reversed.value, center.value, 1e-10));
    compare(reversed.gradient,center.gradient);
    compare(reversed.hessian,center.hessian);
    auto equal = p;
    equal.charge_number[2] = 1;
    auto legacy = properties_support::li_mg_cl_water();
    legacy.charge_number[2] = 1;
    const std::vector<double> symmetric{.96,.01,.01,.02};
    const auto a = HelmholtzModel(equal).evaluate(T,V,symmetric,DerivativeOrder::Hessian);
    const auto b = HelmholtzModel(legacy).evaluate(T,V,symmetric,DerivativeOrder::Hessian);
    CHECK(a.value == b.value && a.gradient == b.gradient && a.hessian == b.hessian);
    const std::vector<double> pure{1,0,0,0};
    const auto neutral = model.evaluate(T,V,pure,DerivativeOrder::Hessian);
    const auto plain = HelmholtzModel(properties_support::li_mg_cl_water(false)).evaluate(T,V,pure,DerivativeOrder::Hessian);
    CHECK(neutral.value == plain.value);
    for (std::size_t i=0; i<plain.gradient.size(); ++i) CHECK(neutral.gradient[i] == plain.gradient[i]);
    const DensityActionDirection salt{0,0,{-.05,.01,.01,.03},{}}, heat{1,0,{0,0,0,0},{}};
    for (auto path : std::vector<std::vector<DensityActionDirection>>{{salt},{heat,heat},{salt,heat},{salt,salt},{heat,heat,salt}}) {
        const auto row = model.density_actions(T,30000,pure,{PropertyObservable::ResidualEnthalpy},path).results.front();
        const bool refuse = path.size() > 1 && std::any_of(path.begin(),path.end(),[](const auto& u){return u.composition[1]!=0;});
        CHECK(row.status == (refuse ? PropertyActionStatus::IonicInsertion : PropertyActionStatus::Available));
        CHECK(row.action.has_value() != refuse);
    }
    double previous = std::numeric_limits<double>::infinity();
    for (double scale : {1e-6,1e-12,1e-24}) {
        const std::vector<double> n{1,scale,scale,3*scale};
        const double correction = cation_mixing_helmholtz(n,p,T);
        const double reduced = std::abs(correction)/(scale*std::sqrt(scale));
        std::printf("dilute,%.8g,%.17g,%.17g\n",scale,correction,reduced);
        CHECK(std::isfinite(reduced) && correction < 0 && reduced < previous);
        previous = reduced;
    }
}

void solvent_subset() {
    auto p = properties_support::parameters(5);
    p.molar_mass_kg_per_mol = {.01801528,.00694,.024305,.035453,.17034};
    p.charge_number = {0,1,2,-1,0};
    p.cation_mixing = {{0,1,2,3}};
    p.cation_mixing[0].form = ElectrostaticMixing::None;
    p.cation_mixing[0].additional_solvents = {4};
    p.cation_pair_mixing = {-.2205};
    p.cation_triple_mixing = {.024};
    const auto lithium = [&](double water) {
        const std::vector<double> x{water,1e-6,1e-6,3e-6,1-5e-6-water};
        std::vector<AD> n(x.begin(),x.end());
        CppAD::Independent(n);
        CppAD::ADFun<double> tape(n,{cation_mixing_helmholtz(n,p)});
        const double W = .01801528*water + .17034*x.back();
        const double expected = -2*.2205*1e-6/W + .024*1e-6*3e-6/(W*W);
        const double mu = tape.Jacobian(x)[1];
        std::printf("organic,%.8g,%.17g,%.17g,%.17g\n",water,W,mu,expected);
        CHECK(std::abs(mu/expected-1) <= 1e-12);
        return mu;
    };
    lithium(.001);
    const double limit = lithium(0);
    CHECK(std::abs(lithium(1e-14)/limit - 1) <= 1e-12);
    const std::vector<double> dry{0,.2,.2,.6,0};
    CHECK(!recording_support::refusal([&]{(void)cation_mixing_helmholtz(dry,p);}).empty());
}
using Vector = std::vector<double>;

Parameters brine(IonMixingKernel kernel, bool local = false) {
    auto p = properties_support::li_mg_cl_water();
    auto& pair = p.cation_mixing.front();
    pair.participants[3] = -1;
    pair.counter_ions = {3};
    pair.kernel = kernel;
    pair.reference_density_kg_per_m3 = 500;
    pair.form = local ? ElectrostaticMixing::Local : ElectrostaticMixing::None;
    return p;
}

void kernel_limits() {
    auto legacy = properties_support::li_mg_cl_water();
    CHECK(legacy.form_identity() == std::vector<int>({0,1,2,1,0,1,2,3}));
    auto declared = legacy;
    declared.cation_mixing.front().form = ElectrostaticMixing::None;
    CHECK(declared.form_identity() == std::vector<int>({0,1,2,1,0,1,2,3,-3,1,-1,-1,0}));
    const Vector wet{.95,.01,.01,.03};
    const auto old = HelmholtzModel(legacy).evaluate(298.15,1./30000,wet,DerivativeOrder::Hessian);
    const auto equal = HelmholtzModel(declared).evaluate(298.15,1./30000,wet,DerivativeOrder::Hessian);
    CHECK(core::bitwise_equal(old.value,equal.value) && core::bitwise_equal(old.gradient,equal.gradient));
    auto distinct = brine(IonMixingKernel::X);
    const auto identity = distinct.form_identity();
    distinct.cation_mixing.front().reference_density_kg_per_m3 = std::nextafter(500.,501.);
    CHECK(distinct.form_identity() != identity);
    // Same tape crosses the polynomial, reciprocal and inactive arms.
    std::vector<AD> a{.25};
    CppAD::Independent(a);
    CppAD::ADFun<double> tape(a, {liquid_mixing_kernel(a[0],1), liquid_mixing_kernel(a[0],2),
                                 mixing_polynomial(a[0]), scaled_mixing_integral(a[0],true)});
    const double integer[2][5] = {{1,-1,2,-6,24}, {1,-2,6,-24,120}};
    for (double x : {2.000001, 2., 1.999999, 1.000001, 1., std::nextafter(1.,0.), .999999, .500001, .5, .499999, .25}) {
        double factorial = 1;
        for (int k = 0; k <= 4; ++k) {
            if (k) factorial *= k;
            const auto y = tape.Forward(k, Vector{k == 0 ? x : k == 1 ? 1. : 0.});
            if (x == 1) {
                for (int p = 0; p < 2; ++p) CHECK(y[p]*factorial == integer[p][k]);
                CHECK(y[2]*factorial == integer[0][k]);
            }
            if (x == std::nextafter(1.,0.))
                for (int p = 0; p < 2; ++p) CHECK(close(y[p]*factorial,integer[p][k],1e-10));
            // Differentiating the overlap four times amplifies cancellation between the two approximants.
            const double oracle = reference(x,k);
            CHECK(std::abs(y[3]*factorial*std::pow(x,k)/oracle - 1) <= (k == 3 ? 8e-12 : 1e-12));
        }
    }
    const double t = 298.15, length = 7e-10;
    const Vector x{.95,.01,.01,.03};
    for (auto kernel : {IonMixingKernel::L, IonMixingKernel::X}) {
        for (int term : {1,2,3}) {
            auto p = brine(kernel, term == 3);
            if (term != 1) p.cation_pair_mixing[0] = 0;
            if (term != 2) p.cation_triple_mixing[0] = 0;
            const auto energy = [&](const Vector& fractions, auto rho) {
                using S = decltype(rho);
                return cation_mixing_helmholtz(fractions,p,t,rho,S(length));
            };
            Taylor<4> vacuum;
            vacuum.c[1] = 1;
            for (double coefficient : energy(x,vacuum).c) CHECK(coefficient == 0);
            const double rho = 30000;
            const auto dry = [&](double w) { return energy(Vector{w,.2,.2,.6-w},rho); };
            CHECK(dry(0) == 0);
            CHECK(std::abs(dry(2e-8)/dry(1e-8) - (term == 3 ? 32 : 16)) < 1e-4);
            const auto dilute = [&](double d) { return energy(Vector{1-5*d,d,d,3*d},rho); };
            // Logarithmic terms become affine in log(d) after division by the leading power.
            for (bool liquid : {true,false}) {
                const auto reduced = [&](double d) {
                    const int power = (liquid ? (term == 2 ? 3 : 2) : (term == 1 ? 5 : 6));
                    return (liquid ? dilute(d) : energy(x,d)) / std::pow(d,power);
                };
                const double lo = reduced(1e-24), mid = reduced(1e-20), hi = reduced(1e-16);
                CHECK(std::isfinite(lo) && lo != 0);
                if (term != 3) CHECK(std::abs(hi/lo-1) < 1e-12);
                else CHECK(std::abs((lo-mid)/(mid-hi)-1) < 1e-5 && std::abs(lo) > std::abs(mid));
            }
            if (term == 3) continue;
            const double join = 32768;
            p.cation_mixing[0].reference_density_kg_per_m3 = join * (p.molar_mass_kg_per_mol[0] * x[0]);
            Taylor<1> density(join);
            density.c[1] = join;
            const auto value = energy(x,density);
            CHECK(close(value.c[1]/value.c[0],kernel == IonMixingKernel::L ? 0 : term+2,1e-12));
        }
    }
}

void join_availability() {
    using Status = PropertyActionStatus;
    using O = PropertyObservable;
    const Vector x{.875,.025,.025,.075};
    const double t = 298.15;
    // The tape recovers 103.00000000000001 from the supplied density's reciprocal.
    auto liquid = brine(IonMixingKernel::L);
    liquid.molar_mass_kg_per_mol[0] = .0180153;
    liquid.cation_mixing[0].reference_density_kg_per_m3 = 1.6236289125000003;
    const HelmholtzModel rounded(liquid);
    const DensityActionDirection radial{0,103,Vector(4),{}};
    for (int order : {1,2,3}) {
        const auto row = rounded.density_actions(t,103,x,{O::ResidualIsobaricHeatCapacity},
            std::vector<DensityActionDirection>(order,radial)).results.front();
        CHECK(row.status == (order == 3 ? Status::EnergyOrderUnavailable : Status::Available));
        CHECK(row.action.has_value() == (order < 3));
    }
    for (double target : {0.,-1.,.5,2.}) {
        auto p = brine(target ? IonMixingKernel::X : IonMixingKernel::L, target != 0);
        double rho = 128;
        if (target <= 0) p.cation_mixing[0].reference_density_kg_per_m3 = rho * (p.molar_mass_kg_per_mol[0] * x[0]);
        else {
            // Hit the upper endpoint with y_12, where neither self argument is a join.
            const double product = target == 2 ? 2 : 4;
            if (target == 2) p.relative_permittivity[0] /= 2;
            const double l = bjerrum_length_angstrom(t,bulk_relative_permittivity(t,rho,x,p)) * ANGSTROM_M;
            const double wave = target/(product*l);
            const double factor = 8*PI*AVOGADRO_PER_MOL*l;
            rho = wave*wave/(factor*mixing_ionic_density(x,p.charge_number,1.));
            const auto y = [&] { return product*l*std::sqrt(factor*mixing_ionic_density(x,p.charge_number,1/(1/rho))); };
            for (int n = 0; n < 8 && y() != target; ++n) rho = std::nextafter(rho,y() < target ? INFINITY : 0.);
            CHECK(y() == target);
            rho = 1/(1/rho);
        }
        const HelmholtzModel model(p);
        for (double factor : {.99,1.,1.01,1.}) {
            const double r = rho*factor, v = 1/r;
            const auto expected = factor == 1 ? Status::EnergyOrderUnavailable : Status::Available;
            const Vector d{0,v,0,0,0,0};
            const auto fifth = model.residual_energy_action(t,v,x,{d,d,d,d,d});
            CHECK(fifth.status == expected && fifth.action.has_value() == (factor != 1));
            CHECK(model.residual_energy_action(t,v,x,{d,d,d,d}).action.has_value());
            const DensityActionDirection u{0,r,Vector(4),{}};
            const auto rows = model.density_actions(t,r,x,{O::ResidualIsochoricHeatCapacity,O::Pressure},{u,u,u}).results;
            CHECK(rows[0].value && rows[0].status == expected && rows[0].action.has_value() == (factor != 1));
            CHECK(rows[1].action && rows[1].status == Status::Available);
            PressureActionDirection heat{};
            heat.temperature = 1;
            const auto ref = model.reference_taylor(t,v,x,{1,0,0,0},heat,4);
            CHECK(ref.status == expected);
            CHECK(model.reference_taylor(t,v,x,{1,0,0,0},heat,3).status == Status::Available);
        }
    }
}

// On the L plateau use the molality representation with the responsive
// bulk dielectric. Expand j about each argument using independent quadrature.
void local_derivatives(const Parameters& p, const HelmholtzModel& model, double t, double rho, const Vector& x) {
    using Series = Taylor<3>;
    auto plain = p;
    plain.cation_mixing[0].form = ElectrostaticMixing::None;
    const HelmholtzModel off(plain);
    const auto check = [](double actual, double expected) {
        CHECK(std::abs(actual-expected) <= std::max(1e-12,1e-10*std::abs(expected)));
    };
    for (const Vector& d : {Vector{t,0,0,0,0,0}, Vector{0,0,-.05,.01,.01,.03}}) {
        Series temperature(t);
        temperature.c[1] = d[0];
        std::vector<Series> n(x.begin(),x.end());
        for (int i = 0; i < 4; ++i) n[i].c[1] = d[i+2];
        const auto eps = local_field_response(temperature,Series(rho),n,p).epsilon;
        const auto l = bjerrum_length_angstrom(temperature,eps)*ANGSTROM_M;
        const auto mass = n[0]*p.molar_mass_kg_per_mol[0];
        const auto strength = (n[1]+4*n[2]+n[3])/(2*mass);
        const auto term = [&](double z) {
            const auto b = 2*z*sqrt(2*PI*AVOGADRO_PER_MOL*rho*mass*l*l*l);
            const auto y = b*sqrt(strength);
            const auto delta = (y-y.c[0])/y.c[0];
            const auto j = [&](int k) { return double(reference(y.c[0],k)); };
            return b*b*(j(0)+delta*(j(1)+delta*(j(2)/2+delta*(j(3)/6))));
        };
        const auto a = n[1]*n[2]/mass*(term(2)-.5*(term(1)+term(4)));
        const auto derivatives = [&](const HelmholtzModel& m) {
            const auto e = m.evaluate(t,1/rho,x,DerivativeOrder::Hessian);
            double first = 0, second = 0;
            for (int i = 0; i < 6; ++i) {
                first += d[i]*e.gradient[i];
                for (int j = 0; j < 6; ++j) second += d[i]*e.hessian[6*i+j]*d[j];
            }
            return Vector{first,second,m.residual_energy_action(t,1/rho,x,{d,d,d}).action.value()};
        };
        const auto on = derivatives(model), base = derivatives(off);
        check(on[0]-base[0],a.c[1]);
        check(on[1]-base[1],2*a.c[2]);
        check(on[2]-base[2],6*a.c[3]);
        if (d[0]) {
            const auto cv = [&](const HelmholtzModel& m) {
                return m.density_actions(t,rho,x,{PropertyObservable::ResidualIsochoricHeatCapacity},
                    {{t,0,Vector(4),{}}}).results.front().action.value();
            };
            check((cv(model)-cv(off))/GAS_CONSTANT_J_PER_MOL_K,-2*a.c[1]-8*a.c[2]-6*a.c[3]);
        }
    }
}

void local_response() {
    const double t = 298.15, rho = 40000;
    const Vector x{.95,.01,.01,.03};
    for (bool msa : {false,true}) for (int form : {0,1,2,3}) {
        auto p = brine(IonMixingKernel::L,true);
        p.cation_pair_mixing[0] = p.cation_triple_mixing[0] = 0;
        if (msa) {
            p.electrolyte_form = ElectrolyteForm::Msa;
            p.msa_diameter_angstrom = {0,3,3,3};
            p.debye_huckel_diameter_angstrom.assign(4,0);
        }
        if (form) {
            p.permittivity_form = form == 3 ? PermittivityForm::LocalFieldDensityIonSuppression : PermittivityForm::LocalFieldDensity;
            p.local_field_order = {0,1,2,3};
            p.local_field_orientation_law.assign(4,OrientationLaw::None);
            p.local_field_orientation_law[0] = OrientationLaw::IapwsR897;
            p.local_field_dipole = {6.138e-30,0,0,0};
            p.local_field_polarizability = {1.636e-40,0,0,0};
            p.local_field_reducing_volume = p.local_field_b = p.local_field_d = p.local_field_e =
                p.local_field_reference_temperature = p.solvation_factor = p.relative_permittivity =
                p.permittivity_reference_temperature_k = Vector(4);
            p.local_field_cross_even = p.local_field_cross_odd = p.local_field_suppression_volume =
                p.born_shell_loading_volume = p.born_shell_thickness = Vector(16);
            if (form == 2) {
                p.local_field_reduction = LocalFieldReduction::CommonReducedDensity;
                p.local_field_reducing_volume[0] = 1/55340.;
            }
            if (form == 3) p.local_field_suppression_volume[1] = p.local_field_suppression_volume[4] = .00016;
        }
        const HelmholtzModel model(p);
        const auto state = model.state(t,rho,x);
        const double l = bjerrum_length_angstrom(t,state.bulk_relative_permittivity) * ANGSTROM_M;
        const double mass = p.molar_mass_kg_per_mol[0]*x[0], r = rho*mass, I = .04/mass;
        const double slope = std::sqrt(2*PI*AVOGADRO_PER_MOL*r)*std::pow(l,1.5)/3;
        const auto term = [&](double z) {
            const double b = 6*z*slope;
            return b*b*reference(b*std::sqrt(I),0);
        };
        const double expected = x[1]*x[2]/mass*(term(2)-.5*(term(1)+term(4)));
        CHECK(std::abs(state.cation_mixing/expected-1) < 1e-11);
        if (!msa && form == 3) local_derivatives(p,model,t,rho,x);
        const auto series = properties::wider_pressure(model,t,rho,x);
        const auto tape = model.evaluate(t,1/rho,x,DerivativeOrder::Gradient);
        CHECK(close(series.pressure,GAS_CONSTANT_J_PER_MOL_K*t*(rho-tape.gradient[1]),1e-10));
        const DensityActionDirection salt{0,0,{-.05,.01,.01,.03},{}};
        const auto row = model.density_actions(t,rho,{1,0,0,0},{PropertyObservable::ResidualEnthalpy},{salt,salt}).results.front();
        CHECK(row.status == PropertyActionStatus::IonicInsertion);
    }
}
void sparse_triples() {
    auto p = properties_support::parameters(5);
    p.segment_count = {1.2047,1,1,1,1};
    p.sigma_constant = {2.7927,2.8,3,2.756,3};
    p.dispersion_energy_over_k = {353.95,230,230,170,170};
    p.molar_mass_kg_per_mol = {.01801528,.00694,.024305,.035453,.09606};
    p.charge_number = {0,1,2,-1,-2};
    p.packing_diameter_angstrom = {0,2.5,2.5,2.5,3};
    p.debye_huckel_diameter_angstrom = {0,3,3,3,3};
    p.relative_permittivity[0] = 78.09;
    p.electrolyte_form = ElectrolyteForm::DebyeHuckel;
    p.ionic_dispersion = IonicDispersion::ExcludeSameSign;
    p.permittivity_form = PermittivityForm::IonSuppression;
    p.cation_mixing = brine(IonMixingKernel::L).cation_mixing;
    p.cation_mixing.front().counter_ions.push_back(4);
    p.cation_pair_mixing = {-.2};
    p.cation_triple_mixing = {.02,-.03};
    const double t = 298.15, rho = 40000;
    const std::vector<ActiveParameter> active{{ParameterFamily::CationTripleMixing,{0}},
                                              {ParameterFamily::CationTripleMixing,{1}}};
    const HelmholtzModel model(p,active);
    regression::FitRequest fit;
    fit.parameters = p;
    fit.parameters.cation_triple_mixing = {0,0};
    for (const auto& target : active) {
        regression::Coordinate coordinate;
        coordinate.targets = {{target.family,target.indices,1.0}};
        coordinate.origin = 0;
        coordinate.scale = 1;
        fit.coordinates.coordinates.push_back(coordinate);
    }
    for (double sulfate : {0.,.005,.01,.015}) {
        const Vector x{.95+sulfate,.01,.01,.03-2*sulfate,sulfate};
        const double mass = x[0]*p.molar_mass_kg_per_mol[0];
        const auto value = model.evaluate(t,1/rho,x,DerivativeOrder::Gradient);
        const double product = x[1]*x[2]/(mass*mass);
        CHECK(close(value.gradient[7],product*x[3],1e-12));
        CHECK(close(value.gradient[8],product*x[4],1e-12));
        if (sulfate == 0) {
            auto single = p;
            single.cation_mixing[0].counter_ions.pop_back();
            single.cation_triple_mixing.pop_back();
            const auto deleted = HelmholtzModel(single).evaluate(t,1/rho,x,DerivativeOrder::Gradient);
            CHECK(value.value == deleted.value && value.gradient[8] == 0);
            CHECK(close(value.gradient[6]-deleted.gradient[6],-.03*product,1e-12));
        }
        regression::Observation ob;
        ob.kind = regression::ObservationKind::MixtureOsmoticCoefficient;
        ob.temperature = t;
        ob.pressure = 1e5;
        ob.composition = x;
        ob.branch = DensityBranch::Liquid;
        ob.observed = regression::predict(model,ob).value.value();
        fit.observations.push_back(ob);
    }
    fit.controls.maximum_iterations = 30;
    fit.controls.maximum_elapsed_time_seconds = 30;
    fit.controls.workers = 1;
    const auto recovered = regression::fit(fit);
    CHECK(recovered.usable);
    CHECK(close(recovered.parameters.cation_triple_mixing[0],.02,1e-8));
    CHECK(close(recovered.parameters.cation_triple_mixing[1],-.03,1e-8));

    auto& anions = p.cation_mixing.emplace_back(0,3,4,-1);
    anions.kernel = IonMixingKernel::L;
    anions.form = ElectrostaticMixing::None;
    anions.reference_density_kg_per_m3 = 500;
    p.cation_pair_mixing.push_back(.1);
    const Vector x{.96,.01,.01,.01,.01};
    const double mass = x[0]*p.molar_mass_kg_per_mol[0];
    CHECK(close(HelmholtzModel(p).state(t,rho,x).cation_mixing-model.state(t,rho,x).cation_mixing,
                .2*x[3]*x[4]/mass,1e-12));
    // Dry neutral spectator is outside the dielectric and solvent sets.
    p.cation_mixing.pop_back();
    p.cation_pair_mixing.pop_back();
    p.cation_mixing[0].counter_ions.pop_back();
    p.cation_mixing[0].form = ElectrostaticMixing::Local;
    p.cation_triple_mixing.pop_back();
    p.charge_number[4] = 0;
    p.packing_diameter_angstrom[4] = p.debye_huckel_diameter_angstrom[4] = 0;
    // With only the second solvent present, its mass alone sets the scale.
    // The skipped dry legacy pair still owns its original triple slot.
    auto blend = p;
    blend.cation_mixing.front().additional_solvents = {4};
    blend.cation_mixing.front().form = ElectrostaticMixing::None;
    blend.cation_mixing.insert(blend.cation_mixing.begin(),IonMixing(0,1,5,3));
    blend.cation_pair_mixing.insert(blend.cation_pair_mixing.begin(),.9);
    blend.cation_triple_mixing.insert(blend.cation_triple_mixing.begin(),.8);
    blend.charge_number.push_back(1);
    const Vector organic{0,.01,.01,.03,.95,0};
    const double w = organic[4]*blend.molar_mass_kg_per_mol[4];
    CHECK(close(cation_mixing_helmholtz(organic,blend,t,rho),.0001*(-.4/w+.03*.02/(w*w)),1e-12));
    auto plain = p;
    plain.cation_mixing.clear();
    plain.cation_pair_mixing.clear();
    plain.cation_triple_mixing.clear();
    const HelmholtzModel dry(p), off(plain);
    const Vector vapor{0,0,0,0,1};
    const auto state = dry.state(t,10,vapor);
    CHECK(state.bulk_relative_permittivity == 0 && state.cation_mixing == 0);
    CHECK(std::isfinite(state.pressure) && state.pressure == off.state(t,10,vapor).pressure);
    const auto a = dry.evaluate(t,.1,vapor,DerivativeOrder::Hessian);
    const auto b = off.evaluate(t,.1,vapor,DerivativeOrder::Hessian);
    CHECK(std::isfinite(a.value) && a.value == b.value && a.gradient == b.gradient && a.hessian == b.hessian);
}

void contact_actions() {
    auto p = brine(IonMixingKernel::X);
    auto& pair = p.cation_mixing[0];
    pair.contact = IonMixingContact::Additive;
    pair.reference_packing_fraction = .25;
    pair.counter_ions.clear();
    p.cation_triple_mixing.clear();
    const double t = 298.15, rho = 30000, v = 1/rho;
    const Vector x{.95,.01,.01,.03};
    const std::vector<ActiveParameter> active{{ParameterFamily::SegmentCount,{0}},{ParameterFamily::PackingDiameter,{1}}};
    const HelmholtzModel model(p,active);
    auto plain = p;
    plain.cation_pair_mixing[0] = 0;
    const HelmholtzModel off(plain,active);
    const auto a = model.evaluate(t,v,x,DerivativeOrder::Hessian), b = off.evaluate(t,v,x,DerivativeOrder::Hessian);
    const auto mu = [&](int i) { return a.gradient[i]-b.gradient[i]; };
    const auto h = [&](int i,int j) { return a.hessian[8*i+j]-b.hessian[8*i+j]; };
    // Independent concentration chart for Eq. 3.28. The undeclared chloride
    // spectator enters only through D2 and D3 when concentrations are fixed.
    const auto f = [&](const Vector& point) {
        const auto d = segment_diameter(point[0],p,segment_sigma(point[0],p));
        double d2 = 0, d3 = 0;
        for (int i = 0; i < 4; ++i) {
            const double diameter = i == 1 ? point[6] : d[i];
            const double m = i == 0 ? point[5] : p.segment_count[i];
            const double moment = point[i+1]*m*diameter*diameter;
            d2 += moment;
            d3 += moment*diameter;
        }
        const double reduced = point[6]*d[2]/(point[6]+d[2]);
        const auto g = [&](double eta) {
            const double y = reduced*eta*d2/d3/(1-eta);
            return (1+3*y+2*y*y)/(1-eta);
        };
        const double u = point[1]*p.molar_mass_kg_per_mol[0]/500;
        return 2*point[2]*point[3]*(-.2)/500*std::pow(2*u/(1+u),4)
            *g(PI/6*NUMBER_DENSITY_PER_ANGSTROM3*d3)/g(.25);
    };
    const Vector center{t,rho*x[0],rho*x[1],rho*x[2],rho*x[3],p.segment_count[0],p.packing_diameter_angstrom[1]};
    CHECK(close((a.value-b.value)*rho,f(center),1e-11));
    for (int i = 0; i < 7; ++i) {
        const double exact = center[i]*(i == 0 ? rho*mu(0) : i <= 4 ? mu(i+1) : rho*mu(i+1));
        CHECK(std::abs(exact) > 1e-6);
        const auto central = [&](double step) {
            auto up = center, down = center;
            up[i] *= 1+step;
            down[i] *= 1-step;
            return (f(up)-f(down))/(2*step);
        };
        const double richardson = (4*central(.001)-central(.002))/3;
        CHECK(std::abs(richardson/exact-1) <= 1e-10);
    }
    const auto state = model.state(t,rho,x), base = off.state(t,rho,x);
    const double rt = GAS_CONSTANT_J_PER_MOL_K*t;
    double pressure = -f(center);
    for (int i = 0; i < 4; ++i) pressure += center[i+1]*mu(i+2);
    CHECK(close((state.pressure-base.pressure)/rt,pressure,1e-10));
    using O = PropertyObservable;
    const auto delta = [&](O o) { return state.caloric(o).value()-base.caloric(o).value(); };
    CHECK(close(delta(O::ResidualEnthalpy)/rt,-t*mu(0)+v*pressure,1e-11));
    CHECK(close(delta(O::ResidualIsochoricHeatCapacity)/GAS_CONSTANT_J_PER_MOL_K,-2*t*mu(0)-t*t*h(0,0),1e-11));
    // First thermal action of Cv consumes the third energy derivative.
    const Vector heat{t,0,0,0,0,0,0,0};
    const auto cv = [&](const HelmholtzModel& m) {
        const DensityActionDirection direction{t,0,Vector(4),{}};
        return m.density_actions(t,rho,x,{O::ResidualIsochoricHeatCapacity},{direction}).results.front().action.value();
    };
    const auto third = [&](const HelmholtzModel& m) { return m.residual_energy_action(t,v,x,{heat,heat,heat}).action.value(); };
    CHECK(close((cv(model)-cv(off))/GAS_CONSTANT_J_PER_MOL_K,-2*t*mu(0)-4*t*t*h(0,0)-third(model)+third(off),1e-10));
}
}  // namespace

void ion_mixing() {
    integral_checks();
    thermodynamics();
    solvent_subset();
    kernel_limits();
    join_availability();
    local_response();
    sparse_triples();
    contact_actions();
}
}  // namespace properties_checks
