#pragma once
#include "contributions/association.hpp"
#include "properties_support.hpp"
#include "rust_oracle_core.hpp"
#include <map>

namespace oracle_association {
using namespace rust_oracle_util;
using namespace epcsaft;
using oracle_core::decimal;
using oracle_core::require;
using View = std::string_view;

inline Parameters binary(View name) {
  auto p = properties_support::parameters(2);
  p.segment_count = {1., 2.457};
  p.sigma_constant = {3.7039, 3.6184};
  p.dispersion_energy_over_k = {150.03, 267.11};
  p.site_component = {0, 0};
  p.site_multiplicity = {1, 1};
  p.association_active = {0, 1, 1, 0};
  p.association_energy_over_k = {0., 2425.7, 2425.7, 0.};
  p.association_volume = {0., .0451, .0451, 0.};
  if (name == "reactive.v1")
    p.site_correction = {1, 1};
  return p;
}
struct Request {
  View id, op, name, base, mode;
  unsigned order;
  std::string tuple;
  std::vector<double> center, seeds;
  std::vector<View> outputs;
  Request(View key, View operation, View fields)
      : id(key), op(operation), name(take_field(fields)) {
    const bool aqueous = op == "association_refinement",
               vacuum = name == "vacuum.v1";
    require(aqueous ? name == "aqueous.v1"
                    : vacuum || name == "reactive.v1" || name == "binary.v1");
    center = aqueous ? std::vector<double>{298.15, 54000, .95, .025, .025}
                     : std::vector<double>{300., vacuum ? 0. : 15000., .4, .6};
    const auto fingerprint = take_field(fields);
    require(take_field(fields) == (vacuum ? "vacuum" : "trhox") &&
            take_field(fields) == "state");
    base = take_field(fields);
    mode = take_field(fields);
    require(base == "wide" || (base == "f64" && !aqueous));
    order = decimal(take_field(fields), 6);
    require(order ? (mode == "series" || mode == "mixed") && !aqueous &&
                        op != "association_plan"
                  : mode == "value");
    const auto n = decimal(take_field(fields), 5);
    require(n == center.size());
    for (unsigned i = 0; i < n; ++i)
      require(take_field(fields) ==
              std::array<View, 5>{"T", "rho", "x0", "x1", "x2"}[i]);
    require(decimal(take_field(fields), 6) == order);
    if (!order)
      tuple = "-";
    for (unsigned i = 0; i < order; ++i) {
      if (i)
        tuple += ".";
      tuple += std::to_string(i);
      require(take_field(fields) == std::to_string(i));
    }
    const auto ns = decimal(take_field(fields), 256);
    require(
        ns ==
        (order == 6 ? 0 : n * (mode == "series" ? order : (1u << order) - 1)));
    for (unsigned i = 0; i < ns; ++i)
      seeds.push_back(decode_f64(take_field(fields)));
    // Version fixes the ordered packet. Bind the central state, topology,
    // default solver tolerance and every supplied coefficient to the request as
    // well.
    std::string token(name);
    const auto p =
        aqueous ? properties_support::aqueous_electrolyte() : binary(name);
    auto append = [&](const auto &list) {
      for (auto value : list)
        token += "." + encode_f64(value);
    };
    append(center);
    append(p.segment_count);
    append(p.sigma_constant);
    append(p.dispersion_energy_over_k);
    append(p.site_component);
    append(p.site_multiplicity);
    append(p.association_active);
    append(p.association_energy_over_k);
    append(p.association_volume);
    append(p.site_correction);
    append(p.charge_number);
    append(p.l_ij);
    append(p.sigma_term_component);
    append(p.sigma_term_amplitude);
    append(p.sigma_term_exponent);
    if (aqueous) {
      append(p.packing_diameter_angstrom);
      append(std::array<double, 5>{330, 43000, .75, .125, .125});
    }
    append(std::array<double, 1>{policy::ASSOCIATION_RESIDUAL.value});
    append(seeds);
    require(token == fingerprint);
    auto size = decimal(take_field(fields), 64);
    require(size > 0);
    for (unsigned i = 0; i < size; ++i)
      outputs.push_back(i + 1 == size ? take_last_field(fields)
                                      : take_field(fields));
  }
};
using Rows = std::map<std::string, double>;
inline Rows refinement() {
  const HelmholtzModel model(properties_support::aqueous_electrolyte());
  const auto a = [&] {
    return properties::wider_pressure(model, 298.15, 54000, {.95, .025, .025});
  };
  auto first = a(),
       other = properties::wider_pressure(model, 330, 43000, {.75, .125, .125}),
       last = a();
  Rows rows;
  auto report = [&](const properties::PressurePoint &state,
                    std::string prefix) {
    const auto &r = state.association_refinement.value();
    rows[prefix + "stop"] = int(r.stop);
    rows[prefix + "criterion"] = r.criterion->value;
    rows[prefix + "residual"] = r.residual;
    rows[prefix + "floor"] = r.floor.value();
  };
  report(first, "a.");
  report(other, "b.");
  rows["repeat"] = first.pressure == last.pressure &&
                   first.slope == last.slope &&
                   first.curvature == last.curvature &&
                   first.association_refinement->residual ==
                       last.association_refinement->residual;
  return rows;
}
inline unsigned degree(unsigned mask) {
  unsigned n = 0;
  for (; mask; mask &= mask - 1)
    ++n;
  return n;
}

template <class B> void calculate(const Request &r, std::size_t &count) {
  using S = Taylor<5, B>;
  const auto p = binary(r.name);
  const auto plan = classify_association(p, [](std::size_t) { return false; });
  const bool vacuum = r.name == "vacuum.v1", mixed = r.mode == "mixed";
  Rows discrete = {{"strategy", plan.strategy},
                   {"has_edges", plan.has_edges},
                   {"one_partner_per_site", plan.one_partner_per_site}};
  for (unsigned i = 0; i < 4; ++i)
    discrete["sites." + std::to_string(i)] = plan.sites[i];
  std::vector<double> solved;
  Eigen::FullPivLU<Eigen::MatrixXd> lu;
  if (!vacuum) {
    const double t = r.center[0], rho = r.center[1];
    const std::vector<double> x{r.center[2], r.center[3]};
    const auto sigma = segment_sigma(t, p), d = segment_diameter(t, p, sigma),
               strength = association_delta(t, rho, x, p, sigma, d);
    core::Convergence record;
    std::optional<core::Convergence> first;
    std::optional<AssociationAction> action;
    solved = solve_site_fractions(t, rho, x, p, sigma, d, &record, nullptr,
                                  &strength, true, {}, &first, nullptr, nullptr,
                                  &action, &plan);
    discrete["stop"] = int(record.stop);
    discrete["accepted"] = action ? action->strategy : AssociationPlan::General;
    discrete["maximum_residual"] = record.residual;
    discrete["first_failure"] = first.has_value();
    discrete["conditioning"] = bool(record.rank);
    lu.compute(mass_action_jacobian(
        x, p, solved, rho * NUMBER_DENSITY_PER_ANGSTROM3, strength,
        bonded_densities(x, p, solved, strength)));
  }
  const unsigned paths = mixed ? 1u << r.order : 1;
  std::map<std::string, B> values;
  for (unsigned signs = 0; signs < paths; ++signs) {
    std::vector<S> v;
    for (unsigned i = 0; i < 4; ++i) {
      S value(B(r.center[i]));
      if (mixed) {
        for (unsigned mask = 1; mask < paths; ++mask) {
          const B seed(r.seeds[4 * (mask - 1) + i]);
          value.c[degree(mask)] += degree(mask & signs) % 2 ? -seed : seed;
        }
      } else
        for (unsigned j = 1; j <= r.order; ++j)
          value.c[j] = B(r.seeds[4 * (j - 1) + i]);
      v.push_back(value);
    }
    const auto t = v[0], rho = v[1];
    const std::vector<S> x{v[2], v[3]};
    const auto sigma = segment_sigma(t, p), d = segment_diameter(t, p, sigma);
    const auto strength = association_delta(t, rho, x, p, sigma, d);
    std::vector<S> sites;
    if (vacuum)
      sites = association_density_coefficients(rho, x, p, strength);
    else {
      for (auto y : solved)
        sites.emplace_back(y);
      for (unsigned k = 1; k <= r.order; ++k) {
        const auto rows = association_residuals(rho, x, p, sites, strength);
        Eigen::VectorXd rhs(rows.size());
        for (unsigned a = 0; a < rows.size(); ++a)
          rhs[a] = -double(rows[a].c[k]);
        const Eigen::VectorXd response = lu.solve(rhs);
        for (unsigned a = 0; a < rows.size(); ++a)
          sites[a].c[k] = B(response[a]);
      }
    }
    const auto products = association_products(rho, x, p, sites, strength);
    const auto gradient = association_site_gradient(
        S(1), rho, x, p, sites, strength, std::array<S, 2>{});
    const auto energy =
        residual_helmholtz(t, rho, x, p, sigma, d, sites, products);
    auto add = [&](const std::string &name, const S &value) {
      values[name] += degree(signs) % 2 ? -value.c[r.order] : value.c[r.order];
    };
    add("association", energy.association);
    if (!mixed && r.order && r.op == "association_energy") {
      auto known = sites;
      // Reconstruct the forcing without this coefficient, in native Taylor
      // units. This diagnostic is not itself a differentiated observable.
      for (auto &site : known)
        site.c[r.order] = 0;
      const auto forcing = association_residuals(rho, x, p, known, strength);
      double scale = 1., defect = 0.;
      for (unsigned a = 0; a < forcing.size(); ++a) {
        scale = std::max(scale, std::abs(double(forcing[a].c[r.order])));
        defect =
            std::max(defect, std::abs(double(products.second[a].c[r.order])));
      }
      values["action_residual"] = B(defect / scale);
    }
    for (unsigned i = 0; i < 2; ++i) {
      auto s = std::to_string(i);
      add("X." + s, sites[i]);
      add("q." + s, products.first[i]);
      add("F." + s, products.second[i]);
      add("gradient." + s, gradient[i]);
      for (unsigned j = 0; j < 2; ++j)
        add("delta." + s + "." + std::to_string(j), strength[2 * i + j]);
    }
  }
  for (auto output : r.outputs) {
    auto key = std::string(output);
    B value;
    if (discrete.count(key)) {
      require(!r.order);
      value = B(discrete.at(key));
    } else {
      value = values.at(key) / B(paths);
      if (!mixed && key != "action_residual")
        for (unsigned k = 2; k <= r.order; ++k)
          value *= B(k);
    }
    emit_row_value(r.id, output, r.order, r.tuple,
                   key.find("delta.") == 0      ? "A3"
                   : key.find("gradient.") == 0 ? "mol"
                                                : "1",
                   double(value), count);
  }
}
} // namespace oracle_association
inline bool dispatch_association(std::string_view id, std::string_view op,
                                 std::string_view fields, std::size_t &count) {
  using namespace oracle_association;
  if (op != "association_plan" && op != "association_strength" &&
      op != "association_sites" && op != "association_energy" &&
      op != "association_refinement")
    return false;
  Request r(id, op, fields);
  if (r.order == 6) {
    for (auto output : r.outputs)
      emit_row_unavailable(id, output, 6, r.tuple, "1", "order_limit", count);
  } else if (op == "association_refinement") {
    auto values = refinement();
    for (auto output : r.outputs)
      emit_row_value(id, output, 0, "-", "1", values.at(std::string(output)),
                     count);
  } else if (r.base == "f64")
    calculate<double>(r, count);
  else
    calculate<epcsaft::WiderScalar>(r, count);
  return true;
}
