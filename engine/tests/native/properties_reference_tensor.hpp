#pragma once

#include "contributions/msa_tape.hpp"
#include "properties/helmholtz_kernels.hpp"

#include <Eigen/LU>
#include <cppad/cppad.hpp>

#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace properties_support {

struct ReferenceTensor final {
    std::vector<double> gradient;
    std::vector<double> hessian;
    double scaled_condition = std::numeric_limits<double>::quiet_NaN();
    double first_sensitivity_residual = std::numeric_limits<double>::quiet_NaN();
    double second_sensitivity_residual = std::numeric_limits<double>::quiet_NaN();
    double sensitivity_error_proxy = std::numeric_limits<double>::quiet_NaN();
    std::size_t first_sensitivity_coordinate = 0;
    std::size_t second_sensitivity_row = 0;
    std::size_t second_sensitivity_column = 0;
};

inline ReferenceTensor reference_tensor(
    const epcsaft::Parameters& parameters,
    double temperature,
    double volume,
    const std::vector<double>& amounts,
    const std::vector<double>& site_fractions,
    std::vector<epcsaft::ActiveParameter> active = {},
    bool association_only = false
) {
    using AD = CppAD::AD<double>;
    const std::size_t components = parameters.component_count();
    const std::size_t sites_count = site_fractions.size();
    const std::size_t width = 2 + components + active.size();
    const std::size_t full_width = width + sites_count;
    std::vector<double> point;
    point.reserve(full_width);
    point.push_back(temperature);
    point.push_back(volume);
    point.insert(point.end(), amounts.begin(), amounts.end());
    for (const auto& item : active)
        point.push_back(epcsaft::detail::family_values(parameters, item.family).first[item.indices.front()]);
    point.insert(point.end(), site_fractions.begin(), site_fractions.end());
    std::vector<AD> independent(point.begin(), point.end());
    CppAD::Independent(independent);
    std::vector<AD> amount_values(
        independent.begin() + 2,
        independent.begin() + 2 + static_cast<std::ptrdiff_t>(components)
    );
    AD total = AD(0.0);
    for (const AD& amount : amount_values) total += amount;
    const AD density = total / independent[1];
    std::vector<AD> composition;
    for (const AD& amount : amount_values) composition.push_back(amount / total);
    const std::vector<AD> sites(independent.begin() + width, independent.end());
    std::vector<epcsaft::detail::ActiveParameter> active_set;
    active_set = active;
    const auto tape_parameters = epcsaft::detail::make_tape_parameters(
        parameters, active_set,
        std::vector<AD>(independent.begin() + 2 + components,
                        independent.begin() + width)
    );
    const auto sigma = epcsaft::segment_sigma(independent[0], tape_parameters);
    const auto diameter = epcsaft::segment_diameter(
        independent[0], tape_parameters, sigma
    );
    std::vector<double> reference_composition;
    double total_double = 0.0;
    for (double amount : amounts) total_double += amount;
    for (double amount : amounts) reference_composition.push_back(amount / total_double);
    const auto electrolyte = epcsaft::electrolyte_contribution(
        independent[0], density,
        composition, reference_composition, parameters
    );
    const auto born = epcsaft::born_contribution(
        independent[0], composition, parameters,
        electrolyte.bulk_relative_permittivity
    );
    const auto delta = epcsaft::association_delta(
        independent[0], density, composition, tape_parameters, sigma, diameter);
    const auto terms = epcsaft::residual_helmholtz(
        independent[0], density, composition, tape_parameters, sigma, diameter,
        sites, epcsaft::association_products(density, composition, tape_parameters, sites, delta));
    const auto residuals = epcsaft::association_residuals(
        density, composition, tape_parameters, sites, delta
    );
    AD value = total * (association_only ? terms.association : (
        terms.hard_chain + terms.dispersion + electrolyte.screening
        + born + terms.association
    ));
    std::vector<AD> dependents = {value};
    for (const AD& residual : residuals) dependents.push_back(residual);
    CppAD::ADFun<double> function(independent, dependents);
    const auto jacobian = function.Jacobian(point);
    Eigen::MatrixXd site_jacobian(
        static_cast<Eigen::Index>(sites_count),
        static_cast<Eigen::Index>(full_width)
    );
    for (std::size_t site = 0; site < sites_count; ++site) {
        for (std::size_t coordinate = 0; coordinate < full_width; ++coordinate) {
            site_jacobian(static_cast<Eigen::Index>(site),
                          static_cast<Eigen::Index>(coordinate)) =
            jacobian[(site + 1) * full_width + coordinate];
        }
    }
    const Eigen::MatrixXd site_factorization = site_jacobian.rightCols(
        static_cast<Eigen::Index>(sites_count)
    );
    const Eigen::FullPivLU<Eigen::MatrixXd> factorization(site_factorization);
    const Eigen::MatrixXd x_y = -factorization.solve(
        site_jacobian.leftCols(static_cast<Eigen::Index>(width))
    );
    const Eigen::Map<const Eigen::VectorXd> value_x(
        jacobian.data() + width, static_cast<Eigen::Index>(sites_count));
    const Eigen::Map<const Eigen::VectorXd> value_y(
        jacobian.data(), static_cast<Eigen::Index>(width));
    ReferenceTensor result;
    const auto infinity_norm = [](const Eigen::MatrixXd& matrix) {
        if (matrix.size() == 0) return 0.0;
        if (!matrix.allFinite()) return std::numeric_limits<double>::quiet_NaN();
        const double result = matrix.cwiseAbs().rowwise().sum().maxCoeff();
        return std::isfinite(result) ? result : std::numeric_limits<double>::quiet_NaN();
    };
    const auto vector_infinity_norm = [](const Eigen::VectorXd& vector) {
        if (vector.size() == 0) return 0.0;
        if (!vector.allFinite()) return std::numeric_limits<double>::quiet_NaN();
        const double result = vector.cwiseAbs().maxCoeff();
        return std::isfinite(result) ? result : std::numeric_limits<double>::quiet_NaN();
    };
    const auto residual_ratio = [&](const Eigen::VectorXd& actual_residual,
                                    const Eigen::VectorXd& unknown,
                                    const Eigen::VectorXd& rhs,
                                    double matrix_norm) {
        const double numerator = vector_infinity_norm(actual_residual);
        const double unknown_norm = vector_infinity_norm(unknown);
        const double rhs_norm = vector_infinity_norm(rhs);
        const double denominator = matrix_norm * unknown_norm + rhs_norm;
        if (!std::isfinite(numerator) || !std::isfinite(unknown_norm)
            || !std::isfinite(rhs_norm) || !std::isfinite(matrix_norm)
            || !std::isfinite(denominator))
            return std::numeric_limits<double>::quiet_NaN();
        if (denominator == 0.0) return numerator == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
        return numerator / denominator;
    };
    const double total_amount = total_double;
    const auto scale = [&](std::size_t coordinate) {
        if (coordinate == 0) return temperature;
        if (coordinate == 1) return volume;
        if (coordinate < 2 + components) return total_amount;
        switch (active[coordinate - 2 - components].family) {
        case epcsaft::ParameterFamily::SegmentCount: return 1.0;
        case epcsaft::ParameterFamily::SigmaConstant: return 3.0;
        case epcsaft::ParameterFamily::DispersionEnergyOverK: return 1000.0;
        case epcsaft::ParameterFamily::Kij:
        case epcsaft::ParameterFamily::Lij: return 1.0;
        case epcsaft::ParameterFamily::AssociationEnergyOverK: return 1000.0;
        case epcsaft::ParameterFamily::AssociationVolume: return 0.1;
        }
        return 1.0;
    };
    const Eigen::MatrixXd site_diagonal = Eigen::Map<const Eigen::VectorXd>(
        site_fractions.data(), static_cast<Eigen::Index>(sites_count)).asDiagonal();
    const Eigen::MatrixXd scaled_jacobian = site_factorization * site_diagonal;
    const Eigen::FullPivLU<Eigen::MatrixXd> scaled_factorization(scaled_jacobian);
    if (sites_count != 0 && scaled_factorization.rank() == static_cast<Eigen::Index>(sites_count)) {
        const Eigen::MatrixXd inverse = scaled_factorization.solve(
            Eigen::MatrixXd::Identity(static_cast<Eigen::Index>(sites_count), static_cast<Eigen::Index>(sites_count))
        );
        const double matrix_norm = infinity_norm(scaled_jacobian);
        const double inverse_norm = infinity_norm(inverse);
        result.scaled_condition = std::isfinite(matrix_norm) && std::isfinite(inverse_norm)
            ? matrix_norm * inverse_norm : std::numeric_limits<double>::quiet_NaN();
    }
    const double matrix_norm = infinity_norm(scaled_jacobian);
    result.first_sensitivity_residual = 0.0;
    result.second_sensitivity_residual = 0.0;
    for (std::size_t coordinate = 0; coordinate < width; ++coordinate) {
        Eigen::VectorXd unknown = x_y.col(static_cast<Eigen::Index>(coordinate)) * scale(coordinate);
        for (std::size_t site = 0; site < sites_count; ++site)
            unknown(static_cast<Eigen::Index>(site)) /= site_fractions[site];
        const Eigen::VectorXd rhs = site_jacobian.col(static_cast<Eigen::Index>(coordinate)) * scale(coordinate);
        const double residual = residual_ratio(
            (site_factorization * x_y.col(static_cast<Eigen::Index>(coordinate))
                + site_jacobian.col(static_cast<Eigen::Index>(coordinate))) * scale(coordinate),
            unknown, rhs, matrix_norm);
        if (!std::isfinite(residual)) {
            result.first_sensitivity_residual = std::numeric_limits<double>::quiet_NaN();
            result.first_sensitivity_coordinate = coordinate;
        }
        else if (std::isfinite(result.first_sensitivity_residual) && residual > result.first_sensitivity_residual) {
            result.first_sensitivity_residual = residual;
            result.first_sensitivity_coordinate = coordinate;
        }
    }
    result.gradient.resize(width);
    for (std::size_t coordinate = 0; coordinate < width; ++coordinate) {
        result.gradient[coordinate] = value_y(static_cast<Eigen::Index>(coordinate))
            + value_x.dot(x_y.col(static_cast<Eigen::Index>(coordinate)));
    }
    result.hessian.assign(width * width, 0.0);
    std::vector<std::vector<double>> hessians;
    for (std::size_t dependent = 0; dependent <= sites_count; ++dependent) {
        hessians.push_back(function.Hessian(point, dependent));
    }
    std::vector<Eigen::VectorXd> directions(width, Eigen::VectorXd::Zero(
        static_cast<Eigen::Index>(full_width)));
    for (std::size_t coordinate = 0; coordinate < width; ++coordinate) {
        for (std::size_t site = 0; site < sites_count; ++site)
            directions[coordinate](static_cast<Eigen::Index>(width + site)) =
                x_y(static_cast<Eigen::Index>(site), static_cast<Eigen::Index>(coordinate));
        directions[coordinate](static_cast<Eigen::Index>(coordinate)) = 1.0;
    }
    for (std::size_t row = 0; row < width; ++row) {
        const auto& direction_row = directions[row];
        for (std::size_t column = 0; column < width; ++column) {
            const auto& direction_column = directions[column];
            Eigen::VectorXd second_site(static_cast<Eigen::Index>(sites_count));
            for (std::size_t site = 0; site < sites_count; ++site) {
                double contraction = 0.0;
                for (std::size_t left = 0; left < full_width; ++left) {
                    for (std::size_t right = 0; right < full_width; ++right) {
                        contraction += direction_row(static_cast<Eigen::Index>(left))
                            * hessians[site + 1][left * full_width + right]
                            * direction_column(static_cast<Eigen::Index>(right));
                    }
                }
                second_site(static_cast<Eigen::Index>(site)) = contraction;
            }
            const Eigen::VectorXd x_second = -factorization.solve(second_site);
            Eigen::VectorXd transformed_second = x_second * scale(row) * scale(column);
            for (std::size_t site = 0; site < sites_count; ++site)
                transformed_second(static_cast<Eigen::Index>(site)) /= site_fractions[site];
            const Eigen::VectorXd second_rhs = second_site * scale(row) * scale(column);
            const double sensitivity_residual = residual_ratio(
                (site_factorization * x_second + second_site) * scale(row) * scale(column),
                transformed_second, second_rhs, matrix_norm);
            if (!std::isfinite(sensitivity_residual)) {
                result.second_sensitivity_residual = std::numeric_limits<double>::quiet_NaN();
                result.second_sensitivity_row = row;
                result.second_sensitivity_column = column;
            }
            else if (std::isfinite(result.second_sensitivity_residual) && sensitivity_residual > result.second_sensitivity_residual) {
                result.second_sensitivity_residual = sensitivity_residual;
                result.second_sensitivity_row = row;
                result.second_sensitivity_column = column;
            }
            double value_second = 0.0;
            for (std::size_t left = 0; left < full_width; ++left) {
                for (std::size_t right = 0; right < full_width; ++right) {
                    value_second += direction_row(static_cast<Eigen::Index>(left))
                        * hessians[0][left * full_width + right]
                        * direction_column(static_cast<Eigen::Index>(right));
                }
            }
            result.hessian[row * width + column] = value_second + value_x.dot(x_second);
        }
    }
    if (sites_count == 0) {
        result.scaled_condition = 1.0;
        result.first_sensitivity_residual = 0.0;
        result.second_sensitivity_residual = 0.0;
        result.sensitivity_error_proxy = 0.0;
    } else if (std::isfinite(result.scaled_condition)
        && std::isfinite(result.first_sensitivity_residual)
        && std::isfinite(result.second_sensitivity_residual)) {
        result.sensitivity_error_proxy = result.scaled_condition
            * (std::max(result.first_sensitivity_residual, result.second_sensitivity_residual)
               + static_cast<double>(sites_count) * std::numeric_limits<double>::epsilon());
    }
    return result;
}

}  // namespace properties_support
