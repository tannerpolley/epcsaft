#pragma once

#include "properties/helmholtz_kernels.hpp"
#include "properties_support.hpp"

// The charge kernel calls sin by ADL. Supply the Taylor scalar operation
// through s' = x' cos(x), c' = -x' sin(x) for both native bases.
namespace epcsaft {
template <std::size_t N, class B> Taylor<N, B> sin(const Taylor<N, B> &x) {
  using std::cos;
  using std::sin;
  Taylor<N, B> s(sin(x.c[0])), c(cos(x.c[0]));
  for (std::size_t k = 1; k <= N; ++k) {
    for (std::size_t j = 1; j <= k; ++j) {
      s.c[k] += B(j) * x.c[j] * c.c[k - j];
      c.c[k] -= B(j) * x.c[j] * s.c[k - j];
    }
    s.c[k] /= B(k);
    c.c[k] /= B(k);
  }
  return s;
}
} // namespace epcsaft

namespace oracle_electrolyte {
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
  if (op == "charge_response") {
    require(name == "chain.v1" || name == "chain_msa.v1" ||
            name == "insertion.v1");
    return {name,
            "direct",
            "state",
            {"k", "t", "d0", "d1", "x", "length", "inverse"},
            {.17, .7, 3., 4., name == "insertion.v1" ? 0. : .2, 7., .19}};
  }
  if (op == "pair_strength") {
    require(name == "dilute.v1" || name == "primitive.v1" ||
            name == "paired.v1" || name == "outside.v1");
    return {name,
            "direct",
            "state",
            {"b", "a", "length", "inverse", "coupling", "g", "d0", "d1"},
            {name == "outside.v1" ? std::nextafter(30., 31.) : 7., 4.25, 7.14,
             .16, .003, 1.25, 4.75, 5.}};
  }
  if (op == "primitive_field") {
    require(name == "ions.v1");
    return {name,
            "direct",
            "state",
            {"length", "n0", "d0", "n1", "d1"},
            {7.14, .0002, 4.2, .0004, 3.1}};
  }
  if (op == "mixing_energy") {
    if (name == "join.v1" || name == "smooth.v1")
      return {name,
              "tvn",
              "state",
              {"T", "V", "n0", "n1", "n2", "n3"},
              {298.15, 1. / (name == "join.v1" ? 103. : 104.), .875, .025, .025,
               .075}};
    require(name == "liquid.v1" || name == "contact.v1");
    return {name,
            "direct",
            "state",
            {"T", "rho", "x0", "x1", "x2", "x3", "theta", "psi", "y", "u",
             "slope", "I", "d1", "d2", "ratio", "zeta2", "eta"},
            {298.15, 18000., .875, .025, .025, .075, -.2, .02,
             name == "liquid.v1" ? .3 : 3., .63, .39, .5, 2.5, 3., .34, .06,
             .18}};
  }
  const bool regular = name == "regular.v1" || name == "regular_msa.v1";
  if (op == "dielectric_response")
    require((name.size() == 6 && name.substr(0, 5) == "eps.v" &&
             name.back() >= '1' && name.back() <= '9') ||
            name == "eps.v10" || name == "eps.v11" || name == "eps.v12" ||
            name == "eps.v13" || name == "interval.v1" || name == "common.v1");
  else if (op == "charging_energy")
    require(name == "legacy.v1" || name == "direct.v1" || name == "shell.v1");
  else {
    require(op == "screening_energy");
    require(regular || name == "dilute.v1" || name == "primitive.v1" ||
            name == "local.v1");
  }
  return {name,
          "trhox",
          regular                 ? "regular"
          : name == "interval.v1" ? "interval"
                                  : "state",
          {"T", "rho", "x0", "x1", "x2", "x3", "d", "alpha", "coefficient"},
          {name == "interval.v1" ? 900. : 320.,
           name == "interval.v1" ? 50000. : 9000., regular ? .6 : .4,
           regular ? .4 : .3, regular ? 0. : .2, regular ? 0. : .1, 3.2, 5.,
           .02}};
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

template <class S>
ParameterRecord<S> solution(View name, const std::vector<S> &v) {
  ParameterRecord<S> p;
  p.charge_number = {0, 0, 1, -2};
  p.molar_mass_kg_per_mol = {.018, .046, .023, .071};
  p.relative_permittivity = {70., 55., 12., 18.};
  p.permittivity_term_component = {0, 1};
  p.permittivity_term_coefficient = {v[8], S(-.01)};
  p.permittivity_term_power = {1, 2};
  p.permittivity_reference_temperature_k.assign(4, 300.);
  p.permittivity_solvent = {1, 1, 0, 0};
  p.permittivity_solvent_normalized = true;
  p.solvent_molar_volume_m3_per_mol = {.000018, .000058, 0, 0};
  p.ion_solvent_suppression_coefficient.assign(16, 1.5);
  p.ion_suppression_coefficient = {S(0), S(0), v[7], S(8)};
  p.dielectric_volume_m3_per_mol = {S(.00015), S(.00025), S(0), S(0)};
  p.dielectric_temperature_k = {S(450), S(600), S(0), S(0)};
  p.dipole_scaling_debye2 = {1., 2., 0., 0.};
  p.polarizability_scaling_angstrom3 = {1.1, 1.5, 0., 0.};
  p.correlation_integral_parameter = {.2, .5, 0., 0.};
  p.permittivity_form = PermittivityForm::IonSuppression;
  if (name.substr(0, 5) == "eps.v")
    p.permittivity_form =
        static_cast<PermittivityForm>(decimal(name.substr(5), 13));
  if (name == "interval.v1")
    p.permittivity_form = PermittivityForm::DensityTemperatureIonSuppression;
  if (name == "direct.v1" || name == "common.v1")
    p.permittivity_form = PermittivityForm::LocalFieldDensity;
  if (name == "shell.v1" || name == "local.v1")
    p.permittivity_form = PermittivityForm::LocalFieldDensityIonSuppression;
  p.local_field_order = {0, 1, 2, 3};
  if (name == "shell.v1" || name == "common.v1" || name == "eps.v13")
    p.local_field_reduction = LocalFieldReduction::CommonReducedDensity;
  p.local_field_orientation_law = {OrientationLaw::IapwsR897,
                                   OrientationLaw::LogReducedDensity,
                                   OrientationLaw::None, OrientationLaw::None};
  p.local_field_dipole = {6.138e-30, 4e-30, 0, 0};
  p.local_field_polarizability = {1.636e-40, 2e-40, 0, 0};
  p.local_field_reducing_volume = {.000018, .000058, 0, 0};
  p.local_field_b = {0, .4, 0, 0};
  p.local_field_d = {0, -.12, 0, 0};
  p.local_field_e = {0, .2, 0, 0};
  p.local_field_reference_temperature.assign(4, 300.);
  p.local_field_cross_even.assign(16, 0.);
  p.local_field_cross_odd.assign(16, 0.);
  p.local_field_cross_even[1] = .04;
  p.local_field_cross_odd[1] = -.03;
  p.local_field_suppression_volume.assign(16, .0001);
  p.electrolyte_form = (name == "primitive.v1" || name == "regular_msa.v1")
                           ? ElectrolyteForm::MsaBorn
                           : ElectrolyteForm::DebyeHuckelBorn;
  p.debye_huckel_diameter_angstrom = {S(0), S(0), v[6], S(3.9)};
  p.msa_diameter_angstrom = {S(0), S(0), v[6], S(4.2)};
  p.contact_distance_angstrom = {S(0), S(4.25), S(4.25), S(0)};
  p.born_diameter_angstrom = {S(0), S(0), v[6], S(5.1)};
  p.solvation_factor = {1.2, .8, 1.1, 1.3};
  p.ionic_region_relative_permittivity = S(15);
  p.born_c_shell = 1.;
  p.born_c_dielectric = S(1);
  if (name == "direct.v1")
    p.born_work_form = BornWorkForm::DirectGasSafe;
  if (name == "shell.v1")
    p.born_work_form = BornWorkForm::C1Shell;
  p.born_shell_loading_volume.assign(16, .0002);
  p.born_shell_thickness.assign(16, .5);
  p.born_shell_thickness[9] = 1.5;
  p.born_shell_dielectric_fraction = .35;
  return p;
}

inline Parameters chain_parameters() {
  Parameters p;
  p.charge_number = {0, 1};
  ChargeGraph::Chain chain{
      1, 3, {{0, 2, .2}, {1, -1, .3}}, {{1.7, SegmentGroups::Bond{0, 1, 1}}}};
  p.charge_graph = std::make_shared<const ChargeGraph>(
      ChargeGraph{ChargeGraph::Energy::ChargedHardChain, {chain}});
  return p;
}

inline Parameters join_parameters() {
  auto p = properties_support::li_mg_cl_water();
  p.molar_mass_kg_per_mol[0] = .0180153;
  auto &record = p.cation_mixing.front();
  record.kernel = IonMixingKernel::L;
  record.form = ElectrostaticMixing::None;
  record.participants[3] = -1;
  record.counter_ions = {3};
  record.reference_density_kg_per_m3 = 1.6236289125000003;
  return p;
}

template <class S> auto calculate(const Request &r, const std::vector<S> &v) {
  std::map<std::string, std::pair<S, View>> rows;
  auto add = [&](const std::string &key, S value, View unit = "1") {
    rows.emplace(key, std::pair{value, unit});
  };
  const auto name = r.f.name;
  if (r.op == "charge_response") {
    const auto p = chain_parameters();
    auto link = charge_link_response(v[1]);
    add("link_h", link.first);
    add("link_v", link.second);
    add("omega", chain_form_factor(p.charge_graph->chains.front(), v[0]));
    auto contacts = charged_contacts(p, std::vector<S>{S(1) - v[4], v[4]},
                                     std::vector<S>{v[2], v[3]});
    add("distance.0", contacts[0].distance, "A");
    add("weight.0", contacts[0].weight);
    add("bond_energy",
        charged_bond_energy(contacts, v[5], v[6], name == "chain_msa.v1"));
    add("charge_status", S(detail::charged_bond_derivative_admissible(
                             p, {1 - r.f.center[4], r.f.center[4]}, r.order,
                             [](auto) { return true; })));
  } else if (r.op == "primitive_field") {
    const std::vector<S> q{v[0], v[1], v[2], S(2), v[3], v[4], S(-1)};
    const auto gamma = msa_gamma(q);
    S coupling;
    add("density", msa_helmholtz_density(gamma, q, &coupling), "per_A3");
    add("gamma", gamma, "per_A");
    add("coupling", coupling, "per_A2");
    const auto m = msa_moments<MsaEvaluation::Slope>(gamma, q);
    const auto scale = scalar_sqrt(S(PI) * q[0]), root = scalar_sqrt(m.q);
    add("field_residual", gamma - scale * root, "per_A");
    if (!r.order)
      add("field_slope", S(1) - scale * m.q_gamma / (S(2) * root));
  } else if (r.op == "pair_strength") {
    add("volume", ebeling_volume(v[0], v[1]), "A3");
    ParameterRecord<S> p;
    p.charge_number = {2, -2};
    p.site_component = {0, 1};
    p.electrolyte_form = name == "paired.v1" ? ElectrolyteForm::SymmetricBiMsa
                         : name == "primitive.v1"
                             ? ElectrolyteForm::Msa
                             : ElectrolyteForm::DebyeHuckel;
    p.contact_distance_angstrom = {S(0), v[1], v[1], S(0)};
    p.msa_diameter_angstrom = {v[6], name == "paired.v1" ? v[6] : v[7]};
    const ElectrolyteResult<S> field{S(0), S(0), v[2], v[3], v[4], S(0)};
    add("strength.1", ion_pair_strength(field, v[5], std::vector<S>{}, p, 1),
        "A3");
  } else if (r.f.basis == "tvn") {
    const auto p = join_parameters();
    std::vector<S> x(v.begin() + 2, v.end());
    const S total = composition_total(x, p);
    for (auto &fraction : x)
      fraction /= total;
    add("cation_mixing", cation_mixing_helmholtz(x, p, v[0], total / v[1]));
  } else if (r.op == "mixing_energy") {
    ParameterRecord<S> p;
    p.molar_mass_kg_per_mol = {.01801528, .00694, .024305, .035453};
    p.charge_number = {0, 1, 2, -1};
    p.cation_mixing.emplace_back(0, 1, 2, -1);
    auto &record = p.cation_mixing.front();
    record.kernel =
        name == "liquid.v1" ? IonMixingKernel::L : IonMixingKernel::X;
    record.form = ElectrostaticMixing::Local;
    record.counter_ions = {3};
    record.reference_density_kg_per_m3 = 500.;
    record.reference_packing_fraction = .24;
    if (name == "contact.v1")
      record.contact = IonMixingContact::Additive;
    p.cation_pair_mixing = {v[6]};
    p.cation_triple_mixing = {v[7]};
    const std::vector<S> x(v.begin() + 2, v.begin() + 6),
        d{S(3), v[12], v[13], S(3)};
    auto length = bjerrum_length_angstrom(v[0], S(78.09)) * ANGSTROM_M;
    add("cation_mixing", cation_mixing_helmholtz(x, p, v[0], v[1], length, d,
                                                 v[14], v[15], v[16]));
    add("integral", scaled_mixing_integral(v[8], name == "contact.v1"));
    add("liquid_pair", liquid_mixing_kernel(v[9], 1));
    add("liquid_triple", liquid_mixing_kernel(v[9], 2));
    add("unequal_increment", electrostatic_mixing(1, 2, v[10], v[11]));
  } else {
    const auto p = solution(name, v);
    const std::vector<S> x(v.begin() + 2, v.begin() + 6);
    if (r.op == "screening_energy") {
      const std::vector<double> reference(r.f.center.begin() + 2,
                                          r.f.center.begin() + 6);
      const auto e =
          electrolyte_contribution(v[0], v[1], x, reference, p,
                                   static_cast<const std::vector<S> *>(nullptr),
                                   r.f.branch == "regular");
      add("epsilon", e.bulk_relative_permittivity);
      add("susceptibility", e.susceptibility);
      add("screening", e.screening);
      add("length", e.bjerrum_length, "A");
      add("inverse", e.inverse_length, "per_A");
      add("coupling", e.msa_coupling, "per_A2");
    } else {
      const auto response =
          local_field_permittivity(p.permittivity_form)
              ? local_field_response(v[0], v[1], x, p)
              : LocalFieldResponse<S>{
                    r.f.branch == "interval"
                        ? bulk_relative_permittivity<
                              PermittivityUse::DensityBoundary>(v[0], v[1], x,
                                                                p)
                        : bulk_relative_permittivity(v[0], v[1], x, p),
                    S(0)};
      if (r.op == "charging_energy")
        add("charging",
            born_contribution(v[0], v[1], x, p, response.epsilon, response.q));
      else {
        add("epsilon", response.epsilon);
        add("susceptibility", response.q);
        const auto values = component_relative_permittivities(v[0], p);
        for (std::size_t i = 0; i < values.size(); ++i)
          add("component_epsilon." + std::to_string(i), values[i]);
      }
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

// Probe support through the linked model, including its N/V round trip.
inline unsigned energy_order(const Request &r) {
  auto p = join_parameters();
  const auto &v = r.f.center;
  const std::vector<double> x(v.begin() + 2, v.end()),
      direction{0, v[1], 0, 0, 0, 0};
  const auto result = HelmholtzModel(p).residual_energy_action(
      v[0], v[1], x, std::vector<std::vector<double>>(5, direction));
  if (result.status == PropertyActionStatus::EnergyOrderUnavailable &&
      !result.action)
    return 4;
  require(result.status == PropertyActionStatus::Available &&
          result.action.has_value());
  return 5;
}
} // namespace oracle_electrolyte

inline bool dispatch_electrolyte(std::string_view id, std::string_view op,
                                 std::string_view fields, std::size_t &count) {
  using namespace oracle_electrolyte;
  if (op != "charge_response" && op != "dielectric_response" &&
      op != "charging_energy" && op != "screening_energy" &&
      op != "pair_strength" && op != "primitive_field" && op != "mixing_energy")
    return false;
  Request r(id, op, fields);
  auto refuse = [&](View cause, View unit = "1") {
    for (auto output : r.outputs)
      emit_row_unavailable(id, output, r.order, r.tuple, unit, cause, count);
  };
  if (r.order == 6)
    refuse("order_limit");
  else if (r.f.basis == "tvn") {
    require(r.outputs.size() == 1);
    const auto cap = energy_order(r);
    if (!r.order) {
      require(r.outputs.front() == "maximum_energy_order");
      emit_row_value(id, r.outputs.front(), 0, r.tuple, "1", cap, count);
    } else if (r.order > cap) {
      require(r.outputs.front() == "cation_mixing");
      refuse("EnergyOrderUnavailable");
    } else if (r.base == "f64")
      evaluate<double>(r, count);
    else
      evaluate<WiderScalar>(r, count);
  } else if (r.f.name == "insertion.v1" &&
             !detail::charged_bond_derivative_admissible(
                 chain_parameters(), {1., 0.}, r.order,
                 [](auto) { return true; })) {
    refuse("IonicInsertion");
  } else
    try {
      if (r.base == "f64")
        evaluate<double>(r, count);
      else
        evaluate<WiderScalar>(r, count);
    } catch (const core::FluidDomainError &) {
      if (r.f.name != "outside.v1")
        throw;
      refuse("pair_domain", "A3");
    }
  return true;
}
