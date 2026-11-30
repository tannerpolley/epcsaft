#include "properties/helmholtz_tape.hpp"
#include "properties/phase_hessian_jet.hpp"
#include "contributions/association.hpp"

namespace epcsaft::detail {

template<class Jet, bool Second>
HelmholtzDerivatives phase_jet(double temperature, double volume, const std::vector<double>& amounts,
    const Parameters& parameters, const detail::SegmentGeometry<double>& geometry, const std::vector<double>& composition,
    const std::vector<std::size_t>& coordinates, const std::vector<double>& sites,
    const AssociationJacobian& factorization, double site_residual, bool retain_site_sensitivity) {
    Jet::dynamic_width = coordinates.size();
    const auto width = coordinates.size(), size = amounts.size() + 2;
    const Jet t(temperature);
    Jet v(volume), total(0.0);
    v.gradient[0] = 1.0;
    std::vector<Jet> x(amounts.begin(), amounts.end());
    for (std::size_t k = 1; k < width; ++k) x[coordinates[k] - 2].gradient[k] = 1.0;
    for (const auto& amount : x) total += amount;
    const Jet density = total / v;
    for (auto& fraction : x) fraction /= total;
    const std::vector<Jet> sigma(geometry.sigma.begin(), geometry.sigma.end());
    const std::vector<Jet> diameter(geometry.diameter.begin(), geometry.diameter.end());
    std::vector<Jet> site_series(sites.begin(), sites.end());
    const auto delta = association_delta(t, density, x, parameters, sigma, diameter);
    HelmholtzDerivatives out;
    out.site_fractions = sites;
    if (!sites.empty()) {
        const auto count = sites.size();
        Eigen::MatrixXd rhs(count, width);
        const auto residuals = association_residuals(density, x, parameters, site_series, delta);
        for (std::size_t k = 0; k < width; ++k)
            for (std::size_t s = 0; s < count; ++s) rhs(s, k) = -residuals[s].gradient[k];
        auto sensitivity = factorization.solve(rhs);
        for (std::size_t k = 0; k < width; ++k)
            for (std::size_t s = 0; s < count; ++s) site_series[s].gradient[k] = sensitivity(s, k);
        Eigen::VectorXd diagonal(count);
        for (std::size_t s = 0; s < count; ++s)
            diagonal(s) = total.value * composition[parameters.site_component[s]] * parameters.site_multiplicity[s] / sites[s];
        out.gradient_floor = (diagonal.asDiagonal() * sensitivity).cwiseAbs().colwise().sum().maxCoeff() * site_residual;
        if (retain_site_sensitivity) out.site_sensitivity = std::move(sensitivity);
        if constexpr (Second) {
            // Solve for the second derivatives with the same central F_X.
            const auto differentiated = association_residuals(density, x, parameters, site_series, delta);
            const auto count_second = width * (width + 1) / 2;
            rhs.resize(count, count_second);
            for (std::size_t k = 0; k < count_second; ++k)
                for (std::size_t s = 0; s < count; ++s) rhs(s, k) = -differentiated[s].hessian[k];
            const auto second = factorization.solve(rhs);
            for (std::size_t k = 0; k < count_second; ++k)
                for (std::size_t s = 0; s < count; ++s) site_series[s].hessian[k] = second(s, k);
        }
    }
    const auto products = association_products(density, x, parameters, site_series, delta);
    const auto [electrolyte, born] = supported_electrostatics(t, density, x, composition, parameters, &sigma);
    const auto energy = extensive_residual_helmholtz(total,
        residual_helmholtz(t, density, x, parameters, sigma, diameter, site_series, products),
        electrolyte.screening, born, parameters);
    out.value = energy.value;
    out.gradient.assign(size, 0.0);
    for (std::size_t i = 0; i < width; ++i) out.gradient[coordinates[i]] = energy.gradient[i];
    if constexpr (Second) {
        out.hessian.assign(size * size, 0.0);
        for (std::size_t i = 0; i < width; ++i) for (std::size_t j = 0; j <= i; ++j)
            out.hessian[coordinates[i] * size + coordinates[j]] = out.hessian[coordinates[j] * size + coordinates[i]]
                = energy.hessian[Jet::index(i, j)];
        out.volume_second_derivative = out.hessian[size + 1];
    }
    return out;
}

template<bool Second, class... Args>
HelmholtzDerivatives phase_jet_dispatch_width(bool dynamic, std::size_t width, const Args&... args) {
    if (dynamic) return phase_jet<PhaseJet<0, Second>, Second>(args...);
    switch (width) {
        case 2: return phase_jet<PhaseJet<2, Second>, Second>(args...);
        case 3: return phase_jet<PhaseJet<3, Second>, Second>(args...);
        case 4: return phase_jet<PhaseJet<4, Second>, Second>(args...);
        case 6: return phase_jet<PhaseJet<6, Second>, Second>(args...);
        case 10: return phase_jet<PhaseJet<10, Second>, Second>(args...);
        default: throw std::logic_error("phase jet probe width");
    }
}

HelmholtzDerivatives phase_jet_dispatch(bool second, bool dynamic, double temperature, double volume,
    const std::vector<double>& amounts, const Parameters& parameters, const SegmentGeometry<double>& geometry,
    const std::vector<double>& composition, const std::vector<std::size_t>& coordinates,
    const std::vector<double>& sites, const AssociationJacobian& factorization,
    double site_residual, bool retain_site_sensitivity) {
    if (second) return phase_jet_dispatch_width<true>(dynamic, coordinates.size(),
        temperature, volume, amounts, parameters, geometry, composition, coordinates,
        sites, factorization, site_residual, retain_site_sensitivity);
    return phase_jet_dispatch_width<false>(dynamic, coordinates.size(),
        temperature, volume, amounts, parameters, geometry, composition, coordinates,
        sites, factorization, site_residual, retain_site_sensitivity);
}

} // namespace epcsaft::detail
