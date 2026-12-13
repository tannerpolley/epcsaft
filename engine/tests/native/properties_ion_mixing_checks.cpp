// #467 E3: Pitzer (1975), Eqs. 18–25, with the integral as numerical reference.
#include "properties_checks_shared.hpp"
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
}  // namespace

void ion_mixing() {
    integral_checks();
    thermodynamics();
    solvent_subset();
}
}  // namespace properties_checks
