#include "control_helmholtz.hpp"

#include <iomanip>
#include <iostream>
#include <memory>
#include <vector>

using namespace epcsaft;

int main() {
  double rho = 0.0;
  int component_count = 0;
  int row_count = 0;
  while (std::cin >> component_count >> row_count >> rho) {
    Parameters parameters;
    SegmentGroups groups;
    std::vector<Taylor<1>> x(static_cast<std::size_t>(component_count));
    for (auto &xi : x) {
      std::cin >> xi.c[0];
    }
    parameters.segment_count.resize(static_cast<std::size_t>(component_count));
    parameters.sigma_constant.resize(static_cast<std::size_t>(component_count));
    parameters.dispersion_energy_over_k.resize(
        static_cast<std::size_t>(component_count));
    parameters.dipole_count.resize(static_cast<std::size_t>(component_count));
    parameters.dipole_moment_debye.resize(
        static_cast<std::size_t>(component_count));
    parameters.charge_number.resize(static_cast<std::size_t>(component_count));
    for (int i = 0; i < row_count; ++i) {
      SegmentGroups::Row row;
      std::cin >> row.component >> row.m >> row.sigma >> row.epsilon >>
          row.dipole;
      groups.rows.push_back(row);
      const auto c = row.component;
      parameters.segment_count[c] += row.m;
      parameters.sigma_constant[c] += row.m * row.sigma * row.sigma * row.sigma;
      parameters.dispersion_energy_over_k[c] += row.m * row.epsilon;
      if (row.dipole != 0.0) {
        parameters.dipole_count[c] = 1;
        parameters.dipole_moment_debye[c] = row.dipole;
      }
    }
    for (int i = 0; i < component_count; ++i) {
      const auto idx = static_cast<std::size_t>(i);
      parameters.sigma_constant[idx] = std::cbrt(
          parameters.sigma_constant[idx] / parameters.segment_count[idx]);
      parameters.dispersion_energy_over_k[idx] /= parameters.segment_count[idx];
    }
    for (int i = 0; i < row_count; ++i) {
      for (int j = i + 1; j < row_count; ++j) {
        const auto a = static_cast<std::size_t>(i);
        const auto b = static_cast<std::size_t>(j);
        if (groups.rows[a].component != groups.rows[b].component) {
          std::cin >> groups.pairs[{a, b}].k;
        }
      }
    }
    parameters.groups = std::make_shared<const SegmentGroups>(groups);
    Taylor<1> temperature(300.0);
    Taylor<1> density(rho);
    density.c[1] = rho;
    const auto sigma = segment_sigma(temperature, parameters);
    const auto diameter = segment_diameter(temperature, parameters, sigma);
    const auto terms = residual_helmholtz(temperature, density, x, parameters,
                                          sigma, diameter, {}, {});
    std::cout << std::setprecision(17) << terms.dispersion.c[1] << " "
              << terms.dipolar.c[1];
    for (int i = 0; i < component_count; ++i) {
      for (int j = 0; j < component_count; ++j) {
        const auto idx = static_cast<std::size_t>(j);
        x[idx].c[1] = (i == j ? 1.0 : 0.0) - x[idx].c[0];
      }
      const auto perturbed = residual_helmholtz(
          temperature, density, x, parameters, sigma, diameter, {}, {});
      std::cout << " "
                << (perturbed.dispersion.c[0] + perturbed.dispersion.c[1] +
                    perturbed.dipolar.c[0] + perturbed.dipolar.c[1]);
    }
    std::cout << "\n";
  }
  return 0;
}
