#pragma once
#include "properties/thermochemistry.hpp"
#include "rust_oracle_association.hpp"
#include "rust_oracle_electrolyte.hpp"
#include "rust_oracle_neutral.hpp"
#include <numeric>

namespace oracle_energy {
using namespace epcsaft;
using namespace rust_oracle_util;
using oracle_association::degree;
using oracle_core::decimal;
using oracle_core::require;
using View = std::string_view;
using Vector = std::vector<double>;

struct Fixture {
  Parameters p;
  Vector center;
  std::vector<ActiveParameter> active;
  std::vector<View> coordinates;
  View branch = "state";
};

inline Fixture fixture(View name) {
  Fixture f;
  auto &p = f.p;
  if (name == "field.v1" || name == "weak.v1" || name == "strong.v1") {
    f.center = {.001, name == "field.v1" ? .0008 : .001, 7., 4.,
                name == "weak.v1"     ? 0.
                : name == "strong.v1" ? 1e12
                                      : 200.};
    f.coordinates = {"p", "m", "lambda", "d", "k"};
    return f;
  }
  f.coordinates = {"T", "V", "n0", "n1"};
  f.center = {330., 1. / 8000., .4, .6};
  p = properties_support::neutral_binary();
  if (name == "neutral.v1") {
    f.coordinates.push_back("k01");
    f.active = {{ParameterFamily::Kij, {1, 2}}};
    p.k_ij[1] = p.k_ij[2] = .03;
    f.center.push_back(.03);
  } else if (name == "ideal.v1" || name == "lower.v1" || name == "upper.v1") {
    p.ideal_gas = true;
    p.segment_count.clear();
    p.sigma_constant.clear();
    p.dispersion_energy_over_k.clear();
    f.branch = "interval";
    if (name != "ideal.v1")
      f.center[0] = name == "lower.v1" ? 200. : 600.;
  } else if (name == "grouped.v1") {
    SegmentGroups g;
    g.rows = {{0, 1., 3.7039, 150.03}, {1, 1.6069, 3.5206, 191.42}};
    g.bonds = {{1, 1, .6069}};
    g.pairs[{0, 1}] = {0, 0};
    p.groups = std::make_shared<const SegmentGroups>(g);
  } else if (name == "polar.v1" || name == "dd.v1" || name == "qq.v1") {
    if (name != "qq.v1") {
      p.dipole_count = {1, 0};
      p.dipole_moment_debye = {1.5, 0};
    }
    if (name != "dd.v1") {
      p.quadrupole_count = {0, 1};
      p.quadrupole_moment_debye_angstrom = {0, 3.1};
    }
    if (name == "polar.v1")
      p.polar_family = PolarFamily::DipoleQuadrupole;
  } else if (name == "reverse_sites.v1" || name == "strong_sites.v1" ||
             name == "absent.v1" || name == "corrected.v1" ||
             name == "weighted.v1" || name == "inactive.v1") {
    p = oracle_association::binary(name == "corrected.v1" ? "reactive.v1"
                                                          : "binary.v1");
    p.molar_mass_kg_per_mol = {.018, .04};
    if (name == "strong_sites.v1" || name == "reverse_sites.v1")
      p.association_energy_over_k = {0, 4500, 4500, 0};
    if (name == "reverse_sites.v1") {
      std::swap(f.center[2], f.center[3]);
      for (auto *a : {&p.segment_count, &p.sigma_constant,
                      &p.dispersion_energy_over_k, &p.molar_mass_kg_per_mol})
        std::reverse(a->begin(), a->end());
      p.site_component = {1, 1};
      // Both sites have unit multiplicity and the reciprocal edge is symmetric.
    }
    if (name == "absent.v1") {
      f.center[2] = 0;
      f.center[3] = 1;
    }
    if (name == "inactive.v1")
      p.association_active.assign(4, 0);
    if (name == "weighted.v1") {
      p.site_pathway = {1, 1};
      p.pathway_weight = {.3, .1, .2};
      p.pathway_loading = {1, 0};
    }
  } else if (name == "liquid.v1" || name == "cross.v1" || name == "join.v1" ||
             name == "below.v1" || name == "above.v1" ||
             name.substr(0, 5) == "join_") {
    p = oracle_electrolyte::join_parameters();
    if (name == "cross.v1" || name.substr(0, 5) == "join_") {
      p.cation_mixing[0].kernel = IonMixingKernel::X;
      p.cation_mixing[0].form = ElectrostaticMixing::Local;
    }
    f.coordinates.insert(f.coordinates.end(), {"n2", "n3"});
    double factor = name == "below.v1" ? .99 : name == "above.v1" ? 1.01 : 1.;
    f.center = {298.15,
                1. / ((name == "liquid.v1" || name == "cross.v1")
                          ? 104.
                          : 103. * factor),
                .875,
                .025,
                .025,
                .075};
    if (name.substr(0, 5) == "join_") {
      const auto branch = name.substr(5, 4);
      require(branch == "self" || branch == "pair" || branch == "mass");
      const auto side = name.substr(10);
      require(side == "at.v1" || side == "lo.v1" || side == "hi.v1");
      const double scale = side == "lo.v1" ? .99 : side == "hi.v1" ? 1.01 : 1.;
      p.molar_mass_kg_per_mol[0] = .01801528;
      p.cation_mixing[0].reference_density_kg_per_m3 =
          branch == "mass" ? 128. * (.01801528 * .875) : 500.;
      if (branch == "pair")
        p.relative_permittivity[0] /= 2;
      // Reciprocal-round-tripped centers from
      // properties_ion_mixing_checks::join_availability.
      const double rho = branch == "mass"   ? 128.
                         : branch == "self" ? 27.924360806498537
                                            : 223.3948864519883;
      f.center[1] = 1. / (rho * scale);
    }
  } else {
    require(name == "salt.v1" || name == "chain.v1" || name == "paired.v1" ||
            name == "msa.v1" || name == "regular.v1" || name == "face.v1" ||
            name == "dry.v1" || name == "local_salt.v1" ||
            name == "reverse_local.v1");
    f.coordinates.push_back("n2");
    f.center = {310., 1. / 24000., .95, .025, .025};
    p = properties_support::parameters(3);
    p.segment_count = {1.2, 1., 1.};
    p.sigma_constant = {2.8, 2.85, 2.75};
    p.dispersion_energy_over_k = {340., 230., 170.};
    p.molar_mass_kg_per_mol = {.018, .023, .035};
    p.charge_number = {0, 1, -1};
    p.packing_diameter_angstrom = {0, 2.5, 2.4};
    p.debye_huckel_diameter_angstrom = {0, 3., 3.};
    p.born_diameter_angstrom = {0, 3.45, 4.1};
    p.ionic_region_relative_permittivity = 8.;
    p.relative_permittivity = {78., 0, 0};
    p.ionic_dispersion = IonicDispersion::ExcludeSameSign;
    p.permittivity_form = PermittivityForm::IonSuppression;
    p.electrolyte_form = ElectrolyteForm::DebyeHuckelBorn;
    if (name == "local_salt.v1" || name == "reverse_local.v1") {
      f.center = {310., 1. / 24000., 1., .1, .1};
      p.permittivity_form = PermittivityForm::LocalFieldDensityIonSuppression;
      p.born_work_form = BornWorkForm::DirectGasSafe;
      p.ionic_region_relative_permittivity = 0.;
      p.solvation_factor.assign(3, 0.);
      p.relative_permittivity.assign(3, 0.);
      p.local_field_order = {0, 1, 2};
      p.local_field_orientation_law = {OrientationLaw::IapwsR897,
                                       OrientationLaw::None,
                                       OrientationLaw::None};
      p.local_field_dipole = {6.138e-30, 0., 0.};
      p.local_field_polarizability = {1.636e-40, 0., 0.};
      p.local_field_reducing_volume.assign(3, 0.);
      p.local_field_b.assign(3, 0.);
      p.local_field_d.assign(3, 0.);
      p.local_field_e.assign(3, 0.);
      p.local_field_reference_temperature.assign(3, 0.);
      p.local_field_cross_even.assign(9, 0.);
      p.local_field_cross_odd.assign(9, 0.);
      p.born_shell_loading_volume.assign(9, 0.);
      p.born_shell_thickness.assign(9, 0.);
      p.local_field_suppression_volume = {0., .0001, .0001, .0001, 0.,
                                          0., .0001, 0.,    0.};
      if (name == "reverse_local.v1") {
        std::reverse(f.center.begin() + 2, f.center.end());
        for (auto *a :
             {&p.segment_count, &p.sigma_constant, &p.dispersion_energy_over_k,
              &p.molar_mass_kg_per_mol, &p.packing_diameter_angstrom,
              &p.debye_huckel_diameter_angstrom, &p.born_diameter_angstrom,
              &p.local_field_dipole, &p.local_field_polarizability,
              &p.local_field_suppression_volume})
          std::reverse(a->begin(), a->end());
        std::reverse(p.charge_number.begin(), p.charge_number.end());
        std::reverse(p.local_field_order.begin(), p.local_field_order.end());
        std::reverse(p.local_field_orientation_law.begin(),
                     p.local_field_orientation_law.end());
      }
    }
    if (name == "face.v1" || name == "regular.v1") {
      f.center = {310., 1. / 24000., 1., 0., 0.};
      if (name == "regular.v1")
        f.branch = "regular";
    }
    if (name == "dry.v1") {
      f.center = {310., 1. / 8000., 0., .5, .5};
      p.permittivity_form = PermittivityForm::ComponentMixing;
      p.relative_permittivity = {78., 10., 12.};
    }
    if (name == "chain.v1") {
      p.segment_count[0] = 2.;
      ChargeGraph::Chain chain{0,
                               1,
                               {{0, 1, {}}, {0, -1, {}}},
                               {{2., SegmentGroups::Bond{0, 0, 1}}}};
      p.charge_graph = std::make_shared<const ChargeGraph>(
          ChargeGraph{ChargeGraph::Energy::ChargedHardChain, {chain}});
    }
    if (name == "msa.v1" || name == "paired.v1") {
      p.electrolyte_form = ElectrolyteForm::Msa;
      p.msa_diameter_angstrom = {0, 4.75, 4.75};
      if (name == "paired.v1") {
        p.electrolyte_form = ElectrolyteForm::SymmetricBiMsa;
        p.site_component = {1, 2};
        p.site_multiplicity = {1, 1};
        p.association_active = {0, ASSOCIATION_ION_PAIR_EDGE,
                                ASSOCIATION_ION_PAIR_EDGE, 0};
        p.association_energy_over_k.assign(4, 0);
        p.association_volume.assign(4, 0);
        p.contact_distance_angstrom = {0, 3.5, 3.5, 0};
        f.active = {{ParameterFamily::ContactDistance, {1, 2}},
                    {ParameterFamily::MsaDiameter, {1, 2}}};
        f.coordinates.insert(f.coordinates.end(), {"a", "d"});
        f.center.insert(f.center.end(), {3.5, 4.75});
      }
    }
  }
  return f;
}

struct Request {
  View id, op, name, base, mode;
  Fixture f;
  unsigned order;
  std::string tuple;
  Vector seeds;
  std::vector<View> outputs;
  Request(View key, View operation, View fields)
      : id(key), op(operation), name(take_field(fields)), f(fixture(name)) {
    auto fingerprint = take_field(fields);
    require((op == "paired_field") == (f.coordinates.front() == "p"));
    require(take_field(fields) == (op == "paired_field" ? "direct" : "tvn") &&
            take_field(fields) == f.branch);
    base = take_field(fields);
    mode = take_field(fields);
    order = decimal(take_field(fields), 6);
    require(base == "f64" || base == "wide");
    require(order ? mode == "series" || mode == "mixed" : mode == "value");
    auto width = f.center.size();
    require(decimal(take_field(fields), 32) == width);
    for (auto c : f.coordinates)
      require(take_field(fields) == c);
    require(decimal(take_field(fields), 6) == order);
    if (!order)
      tuple = "-";
    for (unsigned j = 0; j < order; ++j) {
      require(take_field(fields) == std::to_string(j));
      if (j)
        tuple += ".";
      tuple += std::to_string(j);
    }
    auto n = decimal(take_field(fields), 1024);
    require(n == (order == 6
                      ? 0
                      : width * (mode == "mixed" ? (1u << order) - 1 : order)));
    for (unsigned j = 0; j < n; ++j)
      seeds.push_back(decode_f64(take_field(fields)));
    std::string token(name);
    auto append = [&](const auto &list) {
      for (auto value : list)
        token += "." + encode_f64(value);
    };
    const auto &p = f.p;
    append(f.center);
    append(p.segment_count);
    append(p.sigma_constant);
    append(p.dispersion_energy_over_k);
    append(p.charge_number);
    append(p.site_component);
    append(p.association_active);
    append(p.association_energy_over_k);
    append(p.association_volume);
    append(p.contact_distance_angstrom);
    append(p.msa_diameter_angstrom);
    append(p.cation_pair_mixing);
    append(p.cation_triple_mixing);
    append(p.relative_permittivity);
    append(p.pathway_weight);
    append(p.dipole_moment_debye);
    append(p.quadrupole_moment_debye_angstrom);
    append(p.form_identity());
    append(p.site_multiplicity);
    append(p.site_pathway);
    append(p.site_correction);
    append(p.k_ij);
    if (p.electrolyte_form.declared()) {
      append(p.packing_diameter_angstrom);
      append(p.debye_huckel_diameter_angstrom);
      append(p.molar_mass_kg_per_mol);
      append(p.ion_suppression_coefficient);
      if (born_charging(p.electrolyte_form))
        append(p.born_diameter_angstrom);
    }
    if (local_field_permittivity(p.permittivity_form)) {
      append(p.local_field_order);
      append(p.local_field_dipole);
      append(p.local_field_polarizability);
      append(p.local_field_suppression_volume);
    }
    append(seeds);
    require(token == fingerprint);
    auto size = decimal(take_field(fields), 64);
    require(size);
    for (unsigned j = 0; j < size; ++j)
      outputs.push_back(j + 1 == size ? take_last_field(fields)
                                      : take_field(fields));
  }
};

inline View unit(View key) {
  if (key == "bonds" || key == "free_mean" || key == "change")
    return "per_A3";
  if (key == "residual" || key == "total" || key == "ideal" ||
      key == "ideal_mechanical" || key == "ideal_thermal")
    return "mol";
  return "1";
}

struct Center {
  Vector x, sites;
  Eigen::FullPivLU<Eigen::MatrixXd> factor;
  unsigned maximum = 5;
  std::optional<double> linked;
  View refusal;
  explicit Center(const Request &r) {
    if (r.order == 6) {
      refusal = "EnergyOrderUnavailable";
      return;
    }
    if (r.op == "paired_field")
      return;
    const auto &p = r.f.p;
    const auto &v = r.f.center;
    const Vector amounts(v.begin() + 2, v.end() - r.f.active.size());
    auto total = composition_total(amounts, p);
    x = amounts;
    for (auto &a : x)
      a /= total;
    HelmholtzModel model(p, r.f.active);
    if (!p.cation_mixing.empty()) {
      Vector direction(v.size());
      direction[1] = v[1];
      auto test = model.residual_energy_action(
          v[0], v[1], amounts, std::vector<Vector>(5, direction));
      if (test.status == PropertyActionStatus::EnergyOrderUnavailable)
        maximum = 4;
      else
        require(test.status == PropertyActionStatus::Available);
    }
    if (r.op == "energy_action" && r.order > 0)
      require(r.mode == "mixed");
    if (r.op == "energy_action" && r.order < 3) {
      auto result =
          model.evaluate(v[0], v[1], amounts, DerivativeOrder::Hessian);
      double value = r.order ? 0. : result.value;
      for (unsigned i = 0; i < v.size() && r.order; ++i) {
        if (r.order == 1)
          value += r.seeds[i] * result.gradient[i];
        else
          for (unsigned j = 0; j < v.size(); ++j)
            value += r.seeds[i] * result.hessian[i * v.size() + j] *
                     r.seeds[v.size() + j];
      }
      linked = value;
    }
    if (r.op == "energy_action" && r.order >= 3) {
      std::vector<Vector> directions;
      for (unsigned j = 0; j < r.order; ++j) {
        auto begin = r.seeds.begin() + ((1u << j) - 1) * v.size();
        directions.emplace_back(begin, begin + v.size());
      }
      auto action =
          model.residual_energy_action(v[0], v[1], amounts, directions);
      if (action.status == PropertyActionStatus::EnergyOrderUnavailable)
        refusal = "EnergyOrderUnavailable";
      else if (action.status == PropertyActionStatus::IonicInsertion)
        refusal = "IonicInsertion";
      else {
        require(action.status == PropertyActionStatus::Available);
        linked = action.action.value();
      }
      if (!refusal.empty())
        return;
    }
    if (p.site_count()) {
      auto t = v[0], rho = total / v[1];
      auto sigma = segment_sigma(t, p), d = segment_diameter(t, p, sigma);
      auto delta = association_delta(t, rho, x, p, sigma, d);
      sites = model.evaluate(t, v[1], amounts, DerivativeOrder::Value)
                  .site_fractions;
      factor.compute(
          mass_action_jacobian(x, p, sites, rho * NUMBER_DENSITY_PER_ANGSTROM3,
                               delta, bonded_densities(x, p, sites, delta)));
    }
  }
};

template <class S>
auto calculate(const Request &r, const Center &center,
               const std::vector<S> &v) {
  std::map<std::string, S> rows;
  if (r.op == "paired_field") {
    BiMsaInputs<S> inputs{v[0], v[1], v[2], v[3], v[4]};
    const S u = bimsa_root(inputs);
    const auto field = bimsa_field(u, inputs);
    rows = {{"u", u},
            {"unpaired", bimsa_unpaired((v[0] + v[1]) / S(2), v[2], v[3])},
            {"bonds", field.bonds},
            {"free_mean", field.free_mean},
            {"field_residual", field.residual},
            {"field_slope", field.slope},
            {"change", bimsa_screening_change(u, inputs)}};
    return rows;
  }
  const auto &f = r.f;
  const auto t = v[0];
  std::vector<S> x(v.begin() + 2, v.end() - f.active.size());
  auto total = composition_total(x, f.p), rho = total / v[1];
  const auto mechanical = ideal_mechanical_helmholtz(x, v[1], S(1));
  for (auto &a : x)
    a /= total;
  S ideal = mechanical;
  if (f.p.ideal_gas) {
    const std::vector<IdealInterval> intervals{
        {200., 600., true, true, oracle_neutral::heat('0')}};
    auto record = ideal_interval(intervals, f.center[0]);
    require(record != nullptr);
    auto mixture =
        evaluate_ideal_mixture(IdealIntervals(x.size(), record), 1.e5, t, rho,
                               x, std::vector<bool>(x.size(), true));
    ideal = total * (mixture.internal_energy / t - mixture.entropy) /
            S(GAS_CONSTANT_J_PER_MOL_K);
    rows["ideal_thermal"] = ideal - mechanical;
  }
  rows["ideal"] = ideal;
  rows["ideal_mechanical"] = mechanical;
  S residual(0);
  if (!f.p.ideal_gas) {
    const auto p = detail::make_tape_parameters<S>(
        f.p, f.active, std::vector<S>(v.end() - f.active.size(), v.end()));
    const auto sigma = segment_sigma(t, p), d = segment_diameter(t, p, sigma);
    auto [electro, born] = detail::supported_electrostatics(
        t, rho, x, center.x, p, &sigma, f.branch == "regular");
    if (f.branch == "regular")
      born = born_contribution(t, rho, x, p, electro.bulk_relative_permittivity,
                               electro.susceptibility);
    const auto strength = association_delta(t, rho, x, p, sigma, d, &electro);
    std::vector<S> sites;
    for (auto y : center.sites)
      sites.emplace_back(y);
    // Lift the native mass-action rows, with the wider defect corrections
    // of properties/density.cpp for replay. Keep the central factor fixed.
    using B = std::decay_t<decltype(t.c[0])>;
    constexpr bool wide = std::is_same_v<B, WiderScalar>;
    const auto limit =
        static_cast<unsigned>(policy::ASSOCIATION_MAX_ITERATIONS.value);
    for (unsigned k = wide ? 0 : 1; k <= r.order && !sites.empty(); ++k) {
      B previous = std::numeric_limits<B>::infinity();
      bool moved = true;
      for (unsigned step = 0;; ++step) {
        auto equations = association_residuals(rho, x, p, sites, strength);
        Eigen::VectorXd rhs(sites.size());
        B norm = 0, scale = 1;
        for (unsigned j = 0; j < sites.size(); ++j) {
          rhs[j] = -double(equations[j].c[k]);
          norm = std::max(norm, wide_math::abs(equations[j].c[k]));
          scale =
              std::max(scale, wide_math::abs(sites[j].c[k] / sites[j].c[0]));
        }
        if constexpr (wide) {
          const B eps = std::numeric_limits<B>::epsilon();
          if (norm / scale <= eps)
            break;
          if (!moved || step == limit) {
            require(norm / scale <= eps * sites.size() && norm > previous / 2);
            break;
          }
          previous = norm;
        }
        const Eigen::VectorXd response = center.factor.solve(rhs);
        moved = false;
        for (unsigned j = 0; j < sites.size(); ++j) {
          auto &value = sites[j].c[k];
          auto next = value + B(response[j]);
          moved = moved || next != value;
          value = next;
        }
        if constexpr (!wide)
          break;
      }
    }
    for (unsigned j = 0; j < sites.size(); ++j)
      rows["site_fraction." + std::to_string(j)] =
          sites[r.name == "reverse_sites.v1" ? 1 - j : j];
    auto products = association_products(rho, x, p, sites, strength);
    S length =
        p.local_mixing()
            ? bjerrum_length_angstrom(t, electro.bulk_relative_permittivity) *
                  S(ANGSTROM_M)
            : S(0);
    auto terms = residual_helmholtz<S, ParameterRecord<S>, S>(
        t, rho, x, p, sigma, d, sites, products, nullptr, true, nullptr, length,
        &electro.bjerrum_length, &electro.inverse_length);
    residual =
        extensive_residual_helmholtz(total, terms, electro.screening, born, p);
    rows["hard_chain"] = terms.hard_chain;
    rows["dispersion"] = terms.dispersion;
    rows["association"] = terms.association;
    rows["dipolar"] = terms.dipolar;
    rows["screening"] = electro.screening;
    rows["charging"] = born;
    if (local_field_permittivity(f.p.permittivity_form))
      rows["dielectric"] = electro.bulk_relative_permittivity;
    rows["cation_mixing"] = terms.cation_mixing;
    if (!p.dipole_count.empty() || !p.quadrupole_count.empty()) {
      auto z = packing_moments(rho, x, p, d);
      auto polar = multipole_helmholtz(t, rho * NUMBER_DENSITY_PER_ANGSTROM3,
                                       z[3], x, p, sigma, true);
      rows["dd"] = polar.dd.value;
      rows["qq"] = polar.qq.value;
      rows["dq"] = polar.dq.value;
    }
  }
  rows["residual"] = residual;
  rows["total"] = ideal + residual;
  rows["maximum_energy_order"] = S(center.maximum);
  return rows;
}

template <class B>
void evaluate(const Request &r, const Center &center, std::size_t &count) {
  using S = Taylor<5, B>;
  auto width = r.f.center.size();
  bool mixed = r.mode == "mixed";
  unsigned paths = mixed ? 1u << r.order : 1;
  std::vector<B> values(r.outputs.size(), B(0));
  for (unsigned signs = 0; signs < paths; ++signs) {
    std::vector<S> v;
    for (unsigned i = 0; i < width; ++i) {
      S a(B(r.f.center[i]));
      for (unsigned j = 1; j <= (mixed ? paths - 1 : r.order); ++j) {
        B seed(r.seeds[(j - 1) * width + i]);
        a.c[mixed ? degree(j) : j] +=
            mixed && degree(j & signs) % 2 ? -seed : seed;
      }
      v.push_back(a);
    }
    auto rows = calculate(r, center, v);
    for (unsigned i = 0; i < values.size(); ++i) {
      B a = rows.at(std::string(r.outputs[i])).c[r.order];
      values[i] += degree(signs) % 2 ? -a : a;
    }
  }
  for (unsigned i = 0; i < values.size(); ++i) {
    auto key = r.outputs[i];
    B a = values[i] / B(paths);
    if (!mixed)
      for (unsigned j = 2; j <= r.order; ++j)
        a *= B(j);
    double result =
        key == "residual" && center.linked ? *center.linked : double(a);
    emit_row_value(r.id, key, r.order, r.tuple, unit(key), result, count);
  }
}
} // namespace oracle_energy

inline bool dispatch_energy(std::string_view id, std::string_view op,
                            std::string_view fields, std::size_t &count) {
  using namespace oracle_energy;
  if (op != "paired_field" && op != "energy_terms" && op != "energy_action")
    return false;
  try {
    Request r(id, op, fields);
    Center center(r);
    if (!center.refusal.empty()) {
      for (auto key : r.outputs)
        emit_row_unavailable(id, key, r.order, r.tuple, unit(key),
                             center.refusal, count);
    } else if (r.base == "wide")
      evaluate<WiderScalar>(r, center, count);
    else
      evaluate<double>(r, center, count);
  } catch (const std::exception &e) {
    throw std::runtime_error(std::string(id) + ": " + e.what());
  }
  return true;
}
