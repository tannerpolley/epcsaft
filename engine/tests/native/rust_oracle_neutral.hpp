#pragma once
#include "contributions/helmholtz.hpp"
#include "contributions/ideal.hpp"
#include <map>

namespace oracle_neutral {
using namespace rust_oracle_util;
using namespace epcsaft;
using oracle_core::decimal;
using oracle_core::require;
using View = std::string_view;

struct Fixture {
  View name, basis, branch;
  std::vector<View> coordinates;
  std::vector<double> center;
};
inline Fixture fixture(View op, View name) {
  if (op == "neutral_mechanical" && name == "amounts.v1")
    return {
        name, "tvn", "state", {"V", "n0", "n1", "rho0"}, {0.001, 0.4, 0.6, 1.}};
  if (op == "neutral_thermal" && name.size() == 8 &&
      name.substr(0, 7) == "heat.v1" && name.back() >= '0' &&
      name.back() <= '6')
    return {name, "direct", "interval", {"T"}, {330.}};
  if (op == "neutral_mixing" && (name == "salt.v1" || name == "dry.v1"))
    return {name,
            "tvn",
            "state",
            {"n0", "n1", "n2", "n3", "theta", "psi"},
            {name == "dry.v1" ? 0. : 50., .2, .4, 1., -.2, .02}};
  require(op == "neutral_geometry" || op == "neutral_chain" ||
          op == "neutral_dispersion" || op == "neutral_polar");
  if (name == "gradient.v1" &&
      (op == "neutral_chain" || op == "neutral_dispersion"))
    return {name,
            "trhox",
            "state",
            {"T", "rho", "x0", "x1"},
            {300., 12000., .4, .6}};
  require(name == "binary.v1" || name == "vacuum.v1" || name == "packed.v1" ||
          name == "face.v1");
  return {name,
          name == "vacuum.v1" ? "vacuum" : "trhox",
          "state",
          {"T", "rho", "x0", "x1", "m0", "sigma0", "e0", "k", "l", "mu", "q",
           "dq", "amplitude", "law", "weight", "slope"},
          {330.,
           name == "vacuum.v1"   ? 0.
           : name == "packed.v1" ? 1.e6
                                 : 8000.,
           name == "face.v1" ? 1. : .2, name == "face.v1" ? 0. : .8, 1.25, 3.2,
           220., .03, .01, 1.5, 3.1, .08, .04, .12, .3, 4.}};
}
struct Request {
  View id, op, base, mode;
  Fixture f;
  unsigned order;
  std::string tuple;
  std::vector<double> seeds;
  std::vector<View> outputs;
  Request(View id_, View op_, View fields)
      : id(id_), op(op_), f(fixture(op, take_field(fields))) {
    std::string fingerprint(f.name);
    for (auto v : f.center)
      fingerprint += "." + encode_f64(v);
    require(take_field(fields) == fingerprint &&
            take_field(fields) == f.basis && take_field(fields) == f.branch);
    base = take_field(fields);
    mode = take_field(fields);
    require(base == "f64" || base == "wide");
    order = decimal(take_field(fields), 6);
    require(order ? (mode == "mixed" || mode == "series") : mode == "value");
    const auto n = decimal(take_field(fields), 64);
    require(n == f.coordinates.size());
    for (auto coord : f.coordinates)
      require(take_field(fields) == coord);
    require(decimal(take_field(fields), 6) == order);
    if (!order)
      tuple = "-";
    for (unsigned j = 0; j < order; ++j) {
      if (j)
        tuple += ".";
      tuple += std::to_string(j);
      require(take_field(fields) == std::to_string(j));
    }
    const auto count = decimal(take_field(fields), 4096);
    require(
        count ==
        (order == 6 ? 0 : n * (mode == "mixed" ? (1u << order) - 1 : order)));
    for (unsigned j = 0; j < count; ++j)
      seeds.push_back(decode_f64(take_field(fields)));
    const auto size = decimal(take_field(fields), 128);
    require(size > 0);
    for (unsigned j = 0; j < size; ++j)
      outputs.push_back(j + 1 == size ? take_last_field(fields)
                                      : take_field(fields));
  }
};

inline IdealCorrelation heat(char form) {
  switch (form) {
  case '0':
    return {IdealPolynomial{{30., .04, -.0001, .000001}, 300., 123., 5.}, 1.e5};
  case '1':
    return {IdealShomate{{28., 3., -1., .7, .1, 2., 4., 1.}, 1000.}, 1.e5};
  case '2':
    return {IdealNASA7{{3., .002, -1.e-6, 3.e-9, 2.e-12, 11., 4.}}, 1.e5};
  case '3':
    return {IdealNASA9{{30., 8., 3., .002, -1.e-6, 3.e-9, 2.e-12, 11., 4.}},
            1.e5};
  case '4':
    return {IdealOscillatorSum{{8.3, 3., 2., 500., 1., 1200.}, 300., 123., 5.},
            1.e5};
  case '5':
    return {IdealScaledPolynomial{
                {28., 75., 450., .2, -.3, .1, .4}, 300., 123., 5.},
            1.e5};
  default:
    return {IdealDIPPR107{{25., 8., 320., 3., 160.}, 300., 123., 5.}, 1.e5};
  }
}

template <class S> using Results = std::map<std::string, std::pair<S, View>>;
template <class S>
Results<S> calculate(const Request &r, const std::vector<S> &v) {
  Results<S> rows;
  auto add = [&](const std::string &key, S value, View unit = "1") {
    rows.emplace(key, std::pair{value, unit});
  };
  if (r.op == "neutral_mechanical") {
    add("mechanical",
        ideal_mechanical_helmholtz(std::vector<S>{v[1], v[2]}, v[0], v[3]),
        "mol");
    add("chart", S(1));
    return rows;
  }
  if (r.op == "neutral_thermal") {
    std::vector<IdealInterval> intervals{
        {200., 600., true, true, heat(r.f.name.back())}};
    validate_ideal_intervals(intervals);
    auto interval =
        ideal_interval(intervals, static_cast<double>(scalar_lead(v[0])));
    require(interval != nullptr);
    const auto h =
        evaluate_ideal_correlation(interval->correlation, v[0], 2.e5);
    add("interval", S(interval - intervals.data()));
    add("cp", h.cp, "J_per_mol_K");
    add("h", h.h, "J_per_mol");
    add("s", h.s, "J_per_mol_K");
    return rows;
  }
  ParameterRecord<S> p;
  if (r.op == "neutral_mixing") {
    p.molar_mass_kg_per_mol = {.018, .00694, .024305, .035453};
    p.charge_number = {0, 1, 2, -1};
    p.cation_mixing.emplace_back(0, 1, 2, 3);
    p.cation_pair_mixing = {v[4]};
    p.cation_triple_mixing = {v[5]};
    auto total = v[0] + v[1] + v[2] + v[3];
    std::vector<S> x{v[0] / total, v[1] / total, v[2] / total, v[3] / total};
    const auto energy = cation_mixing_helmholtz(x, p);
    add("cation_mixing", energy);
    add("extensive", total * energy, "mol");
    add("dry", S(p.cation_mixing[0].dry(x)));
    return rows;
  }
  const auto t = v[0], rho = v[1];
  std::vector<S> x{v[2], v[3]};
  if (r.f.name == "gradient.v1") {
    p.segment_count = {S(1.), S(2.457)};
    p.sigma_constant = {S(3.7039), S(3.6184)};
    p.dispersion_energy_over_k = {S(150.03), S(267.11)};
    p.charge_number = {0, 0};
    p.k_ij.assign(4, S(0));
    p.l_ij.assign(4, S(0));
    p.k_ij_reference_temperature_k.assign(4, 0.);
  } else {
    p.segment_count = {v[4], S(1.75)};
    p.sigma_constant = {v[5], S(3.9)};
    p.dispersion_energy_over_k = {v[6], S(270)};
    p.charge_number = {0, 0};
    p.k_ij = {S(0), v[7], v[7], S(0)};
    p.l_ij = {S(0), v[8], v[8], S(0)};
    p.k_ij_reference_temperature_k = {0., 300., 300., 0.};
    p.k_ij_reciprocal_temperature_slope = {S(0), v[15], v[15], S(0)};
    p.sigma_term_component = {0};
    p.sigma_term_amplitude = {v[12]};
    p.sigma_term_exponent = {-.001};
    p.temperature_law_reference_k = {300.};
    p.temperature_law_term_law = {0};
    p.temperature_law_term_power = {0};
    p.temperature_law_coefficient = {v[13]};
    p.temperature_law_slot = {
        {static_cast<int>(TemperatureLaw::KijComplement), 1, 0}};
    p.pathway_weight = {v[14], S(.1), S(.2)};
    p.pathway_loading = {1, 0};
    p.dipole_count = {1, 0};
    p.quadrupole_count = {0, 1};
    p.dipole_moment_debye = {v[9], S(0)};
    p.quadrupole_moment_debye_angstrom = {S(0), v[10]};
    p.k_ij_mu_q_declared = {0, 1, 1, 0};
    p.k_ij_mu_q = {S(0), v[11], v[11], S(0)};
  }
  const auto sigma = segment_sigma(t, p), d = segment_diameter(t, p, sigma);
  const auto m = composition_moments(x, p, d),
             z = packing_moments(rho, x, p, d, &m);
  if (r.op == "neutral_geometry") {
    const auto laws = temperature_law_values(t, p);
    const auto weights = pathway_weights(t, x, p);
    const View units[] = {"1", "A", "A2", "A3"},
               inverse[] = {"per_A3", "per_A2", "per_A", "1"};
    for (unsigned i = 0; i < 4; ++i) {
      add("M." + std::to_string(i), m[i], units[i]);
      add("zeta." + std::to_string(i), z[i], inverse[i]);
    }
    add("law.0", laws[0]);
    for (unsigned i = 0; i < 2; ++i) {
      auto index = std::to_string(i);
      add("sigma." + index, sigma[i], "A");
      add("d." + index, d[i], "A");
      add("weight." + index, weights[i]);
      for (unsigned j = 0; j < 2; ++j) {
        auto pair = index + "." + std::to_string(j);
        add("k." + pair, dispersion_correction(t, p, laws, weights, i, j));
        add("l." + pair,
            pair_correction(t, p, laws, TemperatureLaw::Lij, i, j));
        add("excluded." + pair, S(dispersion_excluded(p, i, j)));
      }
    }
  } else if (r.op == "neutral_polar") {
    auto polar = multipole_helmholtz(t, rho * NUMBER_DENSITY_PER_ANGSTROM3,
                                     z[3], x, p, sigma, true);
    auto append = [&](const std::string &key, const auto &term) {
      add(key + ".a2", term.a2);
      add(key + ".a3", term.a3);
      add(key + ".value", term.value);
    };
    append("dd", polar.dd);
    append("qq", polar.qq);
    append("dq", polar.dq);
    add("total", polar.total());
  } else {
    auto h = residual_helmholtz(t, rho, x, p, sigma, d, {}, {});
    if (r.op == "neutral_chain") {
      add("hard_chain", h.hard_chain);
      for (unsigned i = 0; i < 2; ++i)
        for (unsigned j = 0; j < 2; ++j) {
          auto reduced = i == j ? d[i] / 2. : d[i] * d[j] / (d[i] + d[j]);
          add("contact_departure." + std::to_string(i) + "." +
                  std::to_string(j),
              hard_sphere_contact_departure(reduced, z[2], z[3]));
        }
    } else {
      auto ab = dispersion_coefficients(m[0]);
      auto pair = composition_moments(t, x, p, sigma, true);
      for (unsigned i = 0; i < 7; ++i) {
        add("a." + std::to_string(i), ab.first[i]);
        add("b." + std::to_string(i), ab.second[i]);
      }
      add("first", pair[0], "A3");
      add("second", pair[1], "A3");
      add("dispersion", h.dispersion);
    }
  }
  return rows;
}

inline unsigned degree(unsigned mask) {
  unsigned d = 0;
  for (; mask; mask &= mask - 1)
    ++d;
  return d;
}
// Signed polarization extracts exactly the square-free coefficient of the
// full label set. Nonlinear seeds enter at their own mask degree.
template <class B> void evaluate(const Request &r, std::size_t &count) {
  using S = Taylor<5, B>;
  const bool mixed = r.mode == "mixed";
  const auto paths = mixed ? 1u << r.order : 1u;
  const auto n = r.f.center.size();
  std::vector<B> values(r.outputs.size(), B(0));
  std::vector<View> units(values.size());
  for (unsigned signs = 0; signs < paths; ++signs) {
    std::vector<S> v;
    for (std::size_t i = 0; i < n; ++i) {
      S a(B(r.f.center[i]));
      if (mixed) {
        for (unsigned mask = 1; mask < paths; ++mask) {
          B seed(r.seeds[(mask - 1) * n + i]);
          a.c[degree(mask)] += degree(mask & signs) % 2 ? -seed : seed;
        }
      } else
        for (unsigned k = 1; k <= r.order; ++k)
          a.c[k] = B(r.seeds[(k - 1) * n + i]);
      v.push_back(a);
    }
    auto result = calculate(r, v);
    for (std::size_t i = 0; i < values.size(); ++i) {
      const auto &row = result.at(std::string(r.outputs[i]));
      units[i] = row.second;
      auto coefficient = row.first.c[r.order];
      values[i] += degree(signs) % 2 ? -coefficient : coefficient;
    }
  }
  for (std::size_t i = 0; i < values.size(); ++i) {
    B v = values[i] / B(paths);
    if (!mixed)
      for (unsigned j = 2; j <= r.order; ++j)
        v *= B(j);
    emit_row_value(r.id, r.outputs[i], r.order, r.tuple, units[i],
                   static_cast<double>(v), count);
  }
}
} // namespace oracle_neutral
inline bool dispatch_neutral(std::string_view id, std::string_view op,
                             std::string_view fields, std::size_t &count) {
  using namespace oracle_neutral;
  if (op.substr(0, 8) != "neutral_")
    return false;
  Request r(id, op, fields);
  auto refuse = [&](View cause) {
    for (auto name : r.outputs)
      emit_row_unavailable(id, name, r.order, r.tuple, "1", cause, count);
  };
  if (r.order == 6)
    refuse("order_limit");
  else
    try {
      if (r.base == "f64")
        evaluate<double>(r, count);
      else
        evaluate<epcsaft::WiderScalar>(r, count);
    } catch (const epcsaft::core::FluidDomainError &) {
      if (r.f.name == "dry.v1")
        refuse("solvent_mass");
      else if (r.f.name == "packed.v1")
        refuse("packing");
      else
        throw;
    }
  return true;
}
