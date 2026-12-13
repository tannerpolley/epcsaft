// teqp 0.23.2 PC-SAFT Gross/Sadowski 2001, m=1, sigma=3.7039 A, epsilon/k=150.03 K.
// Relative seeds on beta=1/T and molar density. Retain binary64 and x87 evaluations.
// Standalone peer witness. Build with C++20, Eigen, teqp's include, externals/autodiff,
// externals/nlohmann_json and externals/json-schema-validator/src, and link src/data/PCSAFT.cpp.
// Input: tools/native-run equilibrium_checks characteristic | sed -n 's/^peer //p'
// Rows are Zeno, Boyle, Amagat and Charles in native enum order, SI molar coordinates.
#include "teqp/models/pcsaft.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
static_assert(std::numeric_limits<long double>::digits == 64, "reference refinement uses a 64-bit significand");
// teqp uses double exponents with the power of an Eigen array of dual numbers.
using WideDual = autodiff::HigherOrderDual<2, long double>;
template <class Op> struct Eigen::ScalarBinaryOpTraits<WideDual, double, Op> {
    using ReturnType = WideDual;
};
template <class Op> struct Eigen::ScalarBinaryOpTraits<double, WideDual, Op> {
    using ReturnType = WideDual;
};

template <class Real> std::array<Real, 4> levels(double T, double rho, double scale) {
    using D = autodiff::HigherOrderDual<2, Real>;
    static const teqp::PCSAFT::PCSAFTMixture model(std::vector<std::string>{"Methane"});
    Eigen::ArrayXd x(1);
    x << 1.;
    D inv = 1, density = rho;
    density.val.grad = rho;
    density.grad.val = rho;
    const auto first = model.alphar(D(D(T) / inv), density, x);
    density.grad.val = 0;
    inv.grad.val = 1;
    const auto mixed = model.alphar(D(D(T) / inv), density, x);
    Real z = first.val.grad, b = z + first.grad.grad, a = -mixed.grad.grad, r = Real(rho) / scale;
    return {z / r, b / r, a / r, (a - b) / r};
}
int main() {
    double T, rho, scale, F, eF, gt, gr, ts, tol;
    int kind;
    bool passed = true;
    std::array<bool, 4> seen{};
    std::cout << std::setprecision(20)
              << "kind,T_K,rho_mol_m3,F,eF,teqp53,teqp64,peer_error,input_rounding,disagreement,allowance,pass\n";
    while (std::cin >> kind >> T >> rho >> scale >> F >> eF >> gt >> gr >> ts >> tol) {
        seen.at(kind) = true;
        const auto raw = levels<double>(T, rho, scale)[kind];
        const auto refined = levels<long double>(T, rho, scale)[kind];
        const auto peer = std::abs(refined - raw);
        const auto rounding =
            std::numeric_limits<double>::epsilon() * (std::abs(gt * T / ts) + std::abs(gr * rho / scale));
        const auto err = std::abs(raw - F), budget = double(eF + peer + rounding);
        const bool ok = std::isfinite(budget) && err <= budget && std::abs(raw) <= tol + budget;
        passed = passed && ok;
        std::cout << kind << ',' << T << ',' << rho << ',' << F << ',' << eF << ',' << raw << ',' << refined << ','
                  << peer << ',' << rounding << ',' << err << ',' << budget << ',' << ok << '\n';
    }
    return !(passed && std::cin.eof() && seen[0] && seen[1] && seen[2] && seen[3]);
}
