#pragma once
#include "bindings/equilibrium_record.hpp"
#include "rust_oracle_core.hpp"
#include <filesystem>
#include <list>
#include <numeric>
#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif
#define NO_STDIO1
#define No_AE_redefs
#include "../../build/subprojects/packagefiles/asl/funcadd.h"

namespace oracle_props {
#include "bindings/asl_common.hpp"
using namespace epcsaft;
using namespace rust_oracle_util;
using oracle_core::require;
using View = std::string_view;
using Vec = std::vector<double>;
using B = DensityBranch;
using O = PropertyObservable;
using S = PropertyActionStatus;
using std::to_string;

// FIPS 180-4. Bind the operation and fixture version as well as the typed
// payload.
inline std::string sha256(std::string bytes) {
  using U = std::uint32_t;
  constexpr U k[] = {
      0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1,
      0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
      0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786,
      0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
      0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
      0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
      0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
      0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
      0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a,
      0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
      0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
  };
  std::array<U, 8> state = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                            0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
  auto rotate = [](U x, unsigned n) { return (x >> n) | (x << (32 - n)); };
  const std::uint64_t bits = 8 * bytes.size();
  bytes.push_back(char(128));
  while (bytes.size() % 64 != 56)
    bytes.push_back(0);
  for (int j = 7; j >= 0; --j)
    bytes.push_back(char(bits >> (8 * j)));
  for (std::size_t off = 0; off < bytes.size(); off += 64) {
    U w[64] = {};
    for (unsigned i = 0; i < 64; ++i)
      w[i / 4] = w[i / 4] * 256 + static_cast<unsigned char>(bytes[off + i]);
    for (int i = 16; i < 64; ++i) {
      U x = w[i - 15], y = w[i - 2];
      w[i] = w[i - 16] + (rotate(x, 7) ^ rotate(x, 18) ^ (x >> 3)) + w[i - 7] +
             (rotate(y, 17) ^ rotate(y, 19) ^ (y >> 10));
    }
    auto [a, b, c, d, e, f, g, h] = state;
    for (int i = 0; i < 64; ++i) {
      U t = h + (rotate(e, 6) ^ rotate(e, 11) ^ rotate(e, 25)) +
            ((e & f) ^ (~e & g)) + k[i] + w[i];
      U s = (rotate(a, 2) ^ rotate(a, 13) ^ rotate(a, 22)) +
            ((a & b) ^ (a & c) ^ (b & c));
      h = g;
      g = f;
      f = e;
      e = d + t;
      d = c;
      c = b;
      b = a;
      a = t + s;
    }
    std::array<U, 8> v = {a, b, c, d, e, f, g, h};
    for (int i = 0; i < 8; ++i)
      state[i] += v[i];
  }
  std::ostringstream out;
  out << std::hex << std::setfill('0');
  for (U v : state)
    out << std::setw(8) << v;
  return out.str();
}

struct Point {
  View fixture;
  unsigned order;
  B branch;
  double t, r, p;
  Vec x;
  eq::AslModelRecord record;
  policy::SolverOptions options;
  explicit Point(View op, View data) {
    fixture = take_field(data);
    const auto digest = take_field(data);
    auto hex = take_last_field(data);
    require(hex.size() % 2 == 0 &&
            hex.size() <= 2 * (eq::asl_record_byte_limit + 1024) &&
            hex.find_first_not_of("0123456789abcdef") == View::npos);
    std::string bytes;
    bytes.reserve(hex.size() / 2);
    for (std::size_t i = 0; i < hex.size(); i += 2) {
      unsigned u = 0;
      std::from_chars(hex.data() + i, hex.data() + i + 2, u, 16);
      bytes.push_back(char(u));
    }
    if (sha256(std::string(op) + '\0' + std::string(fixture) + '\0' + bytes) !=
        digest)
      throw std::invalid_argument("property fixture digest mismatch");
    auto integer = [&](unsigned n) {
      require(hex.size() >= n);
      unsigned u = 0;
      std::from_chars(hex.data(), hex.data() + n, u, 16);
      hex.remove_prefix(n);
      return u;
    };
    auto number = [&] {
      double y = decode_f64(hex.substr(0, 16));
      hex.remove_prefix(16);
      return y;
    };
    order = integer(2);
    auto phase = integer(2);
    auto components = integer(2);
    require(order <= 6 && phase <= 1 && components > 0 && components <= 64);
    branch = phase ? B::Liquid : B::Vapor;
    t = number();
    r = number();
    p = number();
    x.resize(components);
    for (auto &y : x)
      y = number();
    const auto size = integer(8);
    require(hex.size() == 2 * std::size_t(size));
    RecordReader reader(View(bytes).substr(bytes.size() - size));
    bool identity = false;
    std::vector<eq::SolidSpec> solids;
    std::optional<NeutralReferenceDeclaration> reference;
    std::optional<std::string> solvent;
    eq::visit(reader, record, identity, options, solids, reference, solvent);
    reader.finish();
    require(!identity && !solvent && !reference && solids.empty() &&
            record.document.component_ids.size() == components);
  }
  HelmholtzModel model() const {
    auto a = build_parameters(record.document);
    if (fixture == "props.join.v1") {
      IonMixing mix(0, 1, 2, -1);
      mix.kernel = IonMixingKernel::L;
      mix.form = ElectrostaticMixing::None;
      mix.reference_density_kg_per_m3 =
          1024. * (.75 * a.molar_mass_kg_per_mol[0]);
      a.cation_mixing = {mix};
      a.cation_pair_mixing = {.4};
    } else if (fixture == "props.bond.v1") {
      ChargeGraph::Chain chain{
          0, 2, {{0, 1, {}}, {0, -1, {}}}, {{2, SegmentGroups::Bond{0, 0, 1}}}};
      a.charge_graph = std::make_shared<const ChargeGraph>(
          ChargeGraph{ChargeGraph::Energy::ChargedHardChain, {chain}});
    }
    return HelmholtzModel(std::move(a), record.active, record.calorics,
                          options);
  }
};
struct Rows : oracle_core::Output {
  void add(View k, unsigned order, View u, std::optional<double> v,
           View cause = "-") const {
    constexpr View labels[] = {"-",       "0",         "0.1",        "0.1.2",
                               "0.1.2.3", "0.1.2.3.4", "0.1.2.3.4.5"};
    require(order <= 6);
    if (v)
      emit_row_value(id, k, order, labels[order], u, *v, count);
    else
      emit_row_unavailable(id, k, order, labels[order], u, cause, count);
  }
  template <class T> void tag(View k, T v) const {
    value(k, static_cast<double>(v));
  }
  template <class V>
  void vector(const std::string &k, const V &v, View u = "1") const {
    tag(k + ".size", v.size());
    for (std::size_t i = 0; i < v.size(); ++i)
      value(k + "." + to_string(i), v[i], u);
  }
  void energy_columns(const Vec &g, const Vec &h) const {
    constexpr std::array<View, 8> axes = {"K", "m3", "mol", "mol",
                                          "1", "A",  "K",   "1"};
    auto unit = [&](std::size_t i) {
      auto axis = axes.at(i);
      return axis == "1" ? std::string{} : "_per_" + std::string(axis);
    };
    tag("gradient.size", g.size());
    for (std::size_t i = 0; i < g.size(); ++i)
      value("gradient." + to_string(i), g[i], "mol" + unit(i));
    tag("hessian.size", h.size());
    require(h.empty() || h.size() == g.size() * g.size());
    for (std::size_t i = 0; i < h.size(); ++i)
      value("hessian." + to_string(i), h[i],
            "mol" + unit(i / g.size()) + unit(i % g.size()));
  }
  void action(const std::string &k, const PropertyActionResult &y) const {
    const auto u = y.observable == O::Pressure                 ? "Pa"
                   : y.observable == O::ResidualEnthalpy       ? "J_per_mol"
                   : y.observable == O::LogFugacityCoefficient ? "1"
                                                               : "J_per_mol_K";
    tag(k + ".observable", y.observable);
    tag(k + ".component", y.component ? *y.component + 1 : 0);
    tag(k + ".status", y.status);
    tag(k + ".energy_order", y.energy_order);
    const auto why =
        y.status == S::IonicInsertion ? "IonicInsertion" : "unexpected_status";
    add(k + ".value", 0, u, y.value, why);
    add(k + ".action", y.energy_order, u, y.action, why);
  }
  template <class D> void dense(const D &z) const {
    tag("axes", z.axes.size());
    tag("formal_ionic", z.formal_ionic);
    for (std::size_t i = 0; i < z.jacobian.size(); ++i)
      for (std::size_t j = 0; j < z.jacobian[i].size(); ++j)
        action("J." + to_string(i) + "." + to_string(j), z.jacobian[i][j]);
    for (std::size_t i = 0; i < z.hessian.size(); ++i)
      for (std::size_t j = 0; j < z.hessian[i].size(); ++j)
        for (std::size_t k = 0; k < z.hessian[i][j].size(); ++k)
          action("H." + to_string(i) + "." + to_string(j) + "." + to_string(k),
                 z.hessian[i][j][k]);
  }
};

// The private osmotic chart is reached through its installed ASL entry point.
inline std::filesystem::path binary_directory;
inline std::map<std::string, rfunc> callbacks;
inline void register_asl() {
  if (!callbacks.empty())
    return;
  using Register = void (*)(AmplExports *);
#ifdef _WIN32
  auto lib = LoadLibraryW((binary_directory / "epcsaft_asl.dll").c_str());
  auto init =
      lib ? reinterpret_cast<Register>(GetProcAddress(lib, "funcadd_ASL"))
          : nullptr;
#else
#ifdef __APPLE__
  const auto path = binary_directory / "libepcsaft_asl.dylib";
#else
  const auto path = binary_directory / "libepcsaft_asl.so";
#endif
  auto lib = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
  auto init =
      lib ? reinterpret_cast<Register>(dlsym(lib, "funcadd_ASL")) : nullptr;
#endif
  if (!init)
    throw std::runtime_error(
        "build the Meson epcsaft_asl target beside rust_oracle");
  AmplExports exports{};
  exports.Addfunc = [](const char *name, rfunc function, int, int, void *,
                       AmplExports *) { callbacks.emplace(name, function); };
  init(&exports);
}
struct Callback {
  Vec gradient, hessian;
  double eval(const std::string &name, const std::string &wire, Vec real,
              unsigned selector, B phase, bool derivatives = false) {
    register_asl();
    auto key = to_string(selector);
    const char *strings[] = {wire.c_str(), key.c_str(),
                             phase == B::Liquid ? "0" : "1"};
    std::vector<int> slots(real.size());
    std::iota(slots.begin(), slots.end(), 0);
    slots.insert(slots.end(), {-1, -2});
    if (name != "epcsaft_ionic_reference")
      slots.push_back(-3);
    std::vector<char> fixed(real.size(), 1);
    fixed[0] = 0;
    arglist args{};
    args.n = slots.size();
    args.nr = real.size();
    args.at = slots.data();
    args.ra = real.data();
    args.sa = strings;
    args.dig = fixed.data();
    if (derivatives) {
      gradient.assign(real.size(), 9.);
      hessian.assign(real.size() * (real.size() + 1) / 2, 9.);
      args.derivs = gradient.data();
      args.hes = hessian.data();
    }
    auto result = callbacks.at(name)(&args);
    if (args.Errmsg)
      throw std::runtime_error(args.Errmsg);
    if (derivatives) {
      for (std::size_t i = 1; i < gradient.size(); ++i)
        require(gradient[i] == 9.);
      for (std::size_t i = 1; i < hessian.size(); ++i)
        require(hessian[i] == 9.);
    }
    return result;
  }
};

inline void references(Rows a, const Point &q, View op,
                       const HelmholtzModel &m) {
  const double t = q.t, p = q.p;
  const Vec pure{1, 0, 0, 0}, x{.99, 0, 0, .01}, weight{0, 1, 1, -1};
  const std::array<std::size_t, 2> ions{1, 2};
  const std::array<int, 2> nu{1, 1};
  auto ref = [&] {
    return infinite_dilution_reference(m, t, p, pure, ions, nu);
  };
  if (op == "ionic_reference_asl_record") {
    validate_ionic_reference(m.parameters(), pure, ions, nu);
    eq::AslRecordWriter writer;
    auto snapshot = q.record;
    auto options = m.solver_options();
    eq::AslIonicReference z{pure, ions, nu};
    eq::visit(writer, snapshot, options, z);
    auto wire = writer.finish();
    a.chunks("wire", wire);
    Callback c;
    a.vector(
        "ionic",
        Vec{c.eval("epcsaft_ionic_reference", wire, {t, p}, 0, B::Liquid),
            c.eval("epcsaft_ionic_reference", wire, {t, p}, 1, B::Liquid)});
  } else if (op == "refusal") {
    try {
      auto z = infinite_dilution_reference(m, t, p, q.x, ions, nu);
      a.value("reference", z.log_fugacity[0]);
    } catch (const IonicReferenceBackground &) {
      a.add("reference", 0, "1", {}, "IonicReferenceBackground");
    }
  } else if (op == "formula_composition")
    a.vector("x", formula_composition(pure, m.parameters(), ions, nu, .2));
  else if (op == "solvent_reference") {
    auto z = solvent_reference(m, t, p, pure);
    auto &s = z.pure_solvent_state.value();
    a.value("rho", s.molar_density, "mol_per_m3");
    a.value("lnphi", s.log_fugacity_coefficient.value()[0].value());
  } else if (op == "solvent_activity") {
    auto z = solvent_activity(m, t, p, x, solvent_reference(m, t, p, pure));
    a.value("activity", z.solvent_activity.value());
  } else if (op == "infinite_dilution_reference")
    a.vector("lnphi", ref().log_fugacity);
  else if (op == "electrolyte_activity") {
    auto z = electrolyte_activity(m, t, p, pure, ions, nu, .2, ref());
    a.vector("ion", z.single_ion);
    a.value("gamma_m", z.mean_ionic_molality_scale);
    a.value("gamma_x", z.mean_ionic_mole_fraction_scale);
    a.value("gamma_c", z.mean_ionic_molarity_scale);
    a.value("strength", z.ionic_strength_mol_per_kg, "mol_per_kg");
  } else if (op == "aqueous_ph") {
    auto y = formula_composition(pure, m.parameters(), ions, nu, .2);
    auto z = aqueous_ph(m, t, p, y, ref(), 1, 0, 1., "eos");
    a.value("pH", z.ph.value());
    a.value("aH", z.activity.value());
  } else if (op == "apparent_properties") {
    auto z = apparent_properties(m, t, p, pure, ions, nu, .001, .0005);
    a.value("V", z.volume.value.value(), "m3_per_mol");
    a.value("relative_H", z.relative_enthalpy.value.value(), "J_per_mol");
    a.tag("status", z.enthalpy.status);
    a.add("H", 0, "J_per_mol", z.enthalpy.value, "MissingThermochemistry");
  } else if (op == "henry_constants") {
    auto z = henry_constants(m, t, p, pure, {3}).at(0);
    a.tag("probe", z.component_index);
    a.value("H", z.henry_constant_px.value(), "Pa");
    a.value("raw", z.raw_log_reference.value());
  } else if (op == "sechenov") {
    auto z = sechenov(m, t, p, pure, {3}, ions, nu, .2).at(0);
    a.tag("status", z.status);
    a.value("k", z.candidate.value(), "kg_per_mol_salt");
  } else if (op == "osmotic_pressure") {
    auto z = osmotic_pressure(m, t, p, x, 0);
    a.tag("status", z.status);
    a.value("Pi", z.value().value(), "Pa");
    a.value("Pi_cv", z.osmotic_pressure_constant_volume.value(), "Pa");
    a.value("ln_a", z.ln_solvent_activity.value());
  } else if (op == "osmotic_actions") {
    auto wire = eq::asl_property_record(q.record.document, m, false, {}, {},
                                        std::string("c0"));
    Callback c;
    c.eval("epcsaft_pressure_property", wire, {t, p, .99, 0, 0, .01},
           eq::AslPropertyRows(4, 0).osmotic_pressure, B::Liquid, true);
    a.value("Pi_T", c.gradient[0], "Pa_per_K");
    a.value("Pi_TT", c.hessian[0], "Pa_per_K2");
  } else if (op == "reference_taylor") {
    auto z = m.reference_taylor(t, ref().solvent_state.value().molar_volume(),
                                pure, weight, {1, 0, {}, {}}, 3, true);
    constexpr View units[] = {"1", "per_K", "per_K2", "per_K3"};
    for (std::size_t i = 0; i < z.contraction.size(); ++i)
      a.value("C." + to_string(i), z.contraction[i], units[i]);
  } else if (op == "reaction_references") {
    NeutralReferenceDeclaration decl{0, {0, 1, 1, 1}, 1., {}};
    auto z = reaction_references(m, t, p, decl, {weight}, {ReactionReference{}},
                                 2, {}, 2)
                 .at(0);
    for (auto [i, j, u] : std::initializer_list<std::tuple<int, int, View>>{
             {0, 0, "1"}, {1, 0, "per_K"}, {2, 0, "per_K2"}, {0, 1, "per_Pa"}})
      a.value("C." + to_string(i) + "." + to_string(j), z.partial(i, j).value(),
              u);
  } else if (op == "pure_reference" || op == "mixing_properties") {
    using M = MixingQuantity;
    auto z = m.mixing_properties(
        t, p, {.8, 0, 0, .2}, B::Liquid, std::vector<B>(4, B::Liquid),
        {M::MixingGibbs, M::MixingEnthalpy, M::ExcessGibbs});
    if (op == "pure_reference") {
      a.tag("available", z.pure.at(0).status == MixingStatus::Available);
      a.value("rho", z.pure[0].state.value().molar_density, "mol_per_m3");
    } else {
      a.value("mix_G", z.results.at(0).value.value(), "J_per_mol");
      a.value("mix_H", z.results.at(1).value.value(), "J_per_mol");
      a.value("excess_G", z.results.at(2).value.value(), "J_per_mol");
    }
  } else
    throw std::invalid_argument("unsupported property operation");
}
// Replay the neutral binary Cv pressure curvature with native extended
// Taylor arithmetic. The directions are relative T and rho, so f_ij below
// includes T^i rho^j. Polarization separates partials without differencing.
inline double wide_cv_pp(const HelmholtzModel &m, const Point &q, double dp) {
  using W = WiderScalar;
  using S = Taylor<5, W>;
  require(q.fixture == "props.binary.v1" || q.fixture == "props.reverse.v1");
  const auto &p = m.parameters();
  require(!p.site_count() && m.active_parameters().empty());
  const W t(q.t),
      rho(m.state_at_pressure(q.t, q.p, q.x, q.branch).molar_density);
  const auto parameters = detail::make_tape_parameters<S>(p, {}, {});
  const std::vector<S> x(q.x.begin(), q.x.end());
  const auto path = [&](int dt, int dr) {
    S temperature(t), density(rho);
    temperature.c[1] = t * dt;
    density.c[1] = rho * dr;
    const auto sigma = segment_sigma(temperature, parameters);
    const auto d = segment_diameter(temperature, parameters, sigma);
    const auto terms = residual_helmholtz(temperature, density, x, parameters,
                                          sigma, d, {}, {});
    return (terms.hard_chain + terms.dispersion).c;
  };
  const auto a = path(1, 0), b = path(0, 1), u = path(1, 1), w = path(1, -1);
  const W f11 = (u[2] - w[2]) / 2, f21 = u[3] - w[3] - 2 * b[3],
          f12 = u[3] + w[3] - 2 * a[3],
          f22 = 2 * (u[4] + w[4] - 2 * (a[4] + b[4]));
  const W r(GAS_CONSTANT_J_PER_MOL_K),
      pr = r * t * rho * (1 + 2 * b[1] + 2 * b[2]),
      prr = r * t * rho * (2 * b[1] + 8 * b[2] + 6 * b[3]), dr = W(dp) / pr;
  return double(-r * dr * dr * (2 * f12 + f22 - (2 * f11 + f21) * prr / pr));
}

inline void evaluate(Rows a, const Point &q, View op) {
  if (op == "admit_document" && q.fixture == "props.bad_unit.v1") {
    try {
      q.model();
      a.tag("admission", 1);
    } catch (const std::invalid_argument &e) {
      const View message = e.what();
      if (message.find("unit nm") == View::npos ||
          message.find("expected angstrom") == View::npos)
        throw;
      a.add("admission", 0, "1", {}, "InvalidUnit");
    }
    return;
  }
  auto m = q.model();
  auto &f = m.parameters();
  const auto &x = q.x;
  const double t = q.t;
  const double r = q.r;
  const double p = q.p;
  auto b = q.branch;
  auto n = q.order;
  const double v = 1. / r;
  Vec d(x.size() + 2);
  d[0] = 1;
  DensityActionDirection dt{1, 0, Vec(x.size()), {}},
      dr{0, r, Vec(x.size()), {}};
  PressureActionDirection pt{1, 0, Vec(x.size()), {}},
      pp{0, 1e5, Vec(x.size()), {}};
  const std::vector<O> obs{O::ResidualEnthalpy, O::ResidualIsobaricHeatCapacity,
                           O::ResidualIsochoricHeatCapacity};
  constexpr View heat[] = {"J_per_mol", "J_per_mol", "J_per_mol_K",
                           "J_per_mol_K", "J_per_mol_K"};
  if (op == "admit_document") {
    a.tag("components", f.component_count());
    a.vector("segment_count", f.segment_count);
    a.vector("sigma", f.sigma_constant, "A");
    a.vector("epsilon", f.dispersion_energy_over_k, "K");
    a.vector("mass", f.molar_mass_kg_per_mol, "kg_per_mol");
  } else if (op == "model_parameters") {
    auto vals = m.active_parameter_values();
    constexpr View units[] = {"1", "A", "K", "1"};
    require(vals.size() == 4);
    for (std::size_t i = 0; i < vals.size(); ++i) {
      auto &z = m.active_parameters()[i];
      a.tag("family." + to_string(i), z.family);
      for (std::size_t j = 0; j < z.indices.size(); ++j)
        a.tag("index." + to_string(i) + "." + to_string(j), z.indices[j]);
      a.value("value." + to_string(i), vals[i], units[i]);
    }
  } else if (op == "density_bounds") {
    a.value("packing", m.packing_fraction_coefficient(t, x), "m3_per_mol");
    a.value("upper", m.molar_density_upper_bound(t, x), "mol_per_m3");
  } else if (op == "density_diagnostics") {
    auto z = m.density_diagnostics(t, p, x);
    a.tag("coverage", z.coverage);
    a.tag("crossings", z.declared_crossings);
    a.tag("spinodals", z.spinodals.size());
    a.tag("roots", z.pressure_roots.size());
    for (std::size_t i = 0; i < z.pressure_roots.size(); ++i) {
      auto &u = z.pressure_roots[i];
      a.value("rho." + to_string(i), u.molar_density, "mol_per_m3");
      a.tag("sign." + to_string(i), u.mechanical_sign);
    }
  } else if (op == "density_root" || op == "density_refine") {
    auto z = m.state_at_pressure(t, p, x, b);
    a.tag("branch", z.density_branch);
    a.tag("stop", z.density_convergence.value().stop);
    a.tag("roots", z.stable_root_count.value_or(0));
    a.value("rho", z.molar_density, "mol_per_m3");
    a.value("slope", z.pressure_density_derivative, "Pa_m3_per_mol");
    auto &c = z.density_pressure_closure.value();
    a.value("target", c.target_pressure_pa, "Pa");
    a.tag("met", c.requested_tolerance_met);
    a.tag("floor", c.witness.has_value());
    if (op == "density_root")
      a.value("closure", c.signed_residual_pa, "Pa");
    if (c.witness) {
      a.value("lower", c.witness->lower_density, "mol_per_m3");
      a.value("upper", c.witness->upper_density, "mol_per_m3");
    }
  } else if (op == "evaluate" || op == "phase_hessian" ||
             op == "isothermal_phase_hessian") {
    auto kind = op == "phase_hessian" ? DerivativeOrder::PhaseHessian
                : op == "isothermal_phase_hessian"
                    ? DerivativeOrder::IsothermalPhaseHessian
                    : DerivativeOrder::Hessian;
    auto z = m.evaluate(t, v, x, kind);
    a.value("energy", z.value, "mol");
    a.energy_columns(z.gradient, z.hessian);
    a.vector("sites", z.site_fractions);
  } else if (op == "state_pressure")
    a.value("pressure", m.state_pressure(t, r, x).value(), "Pa");
  else if (op == "state" || op == "state_at_pressure" || op == "singular" ||
           op == "calorics" || op == "response" || op == "unavailable") {
    auto s = op == "state_at_pressure"
                 ? m.state_at_pressure(t, p, x, b, {}, true)
                 : m.state(t, r, x, true,
                           op == "calorics" ? PartialHeatCapacities::Include
                                            : PartialHeatCapacities::Omit);
    if (op == "response") {
      a.add("kT", 0, "per_Pa", s.isothermal_compressibility, "unavailable");
      a.add("alpha", 0, "per_K", s.isobaric_expansivity, "unavailable");
      a.add("sound", 0, "m_per_s", s.speed_of_sound, "unavailable");
      a.add("JT", 0, "K_per_Pa", s.joule_thomson_coefficient, "unavailable");
    } else if (op == "calorics" || op == "unavailable") {
      a.tag("thermal", s.thermochemistry_status);
      for (std::size_t i = 0; i < s.calorics.size(); ++i)
        a.add("caloric." + to_string(i), 0, heat[i % 5], s.calorics[i],
              "OutsideInterval");
      if (op == "calorics")
        for (std::size_t i = 0; i < x.size(); ++i)
          a.add("partial_cp." + to_string(i), 0, "J_per_mol_K",
                s.partial_molar_isobaric_heat_capacity.value().at(i),
                "unavailable");
    } else {
      a.value("temperature", s.temperature, "K");
      a.tag("branch", s.returned_density_branch());
      a.tag("mismatch", s.density_branch_mismatch());
      a.value("rho", s.molar_density, "mol_per_m3");
      a.value("pressure", s.pressure, "Pa");
      a.value("slope", s.pressure_density_derivative, "Pa_m3_per_mol");
      a.value("Z", s.compressibility_factor);
      a.value("ar", s.residual_helmholtz);
      a.value("hc", s.hard_chain);
      a.value("disp", s.dispersion);
      a.value("assoc", s.association);
      a.value("dh", s.debye_huckel);
      a.value("msa", s.msa);
      a.value("born", s.born);
      a.value("polar", s.dipolar);
      a.value("epsilon", s.bulk_relative_permittivity);
      for (std::size_t i = 0; i < s.composition.size(); ++i) {
        a.value("x." + to_string(i), s.composition[i]);
        a.add("phi." + to_string(i), 0, "1",
              s.log_fugacity_coefficient ? s.log_fugacity_coefficient->at(i)
                                         : std::nullopt,
              "nonpositive_Z_ref");
      }
      if (op == "singular")
        a.add("kT", 0, "per_Pa", s.isothermal_compressibility,
              "nonpositive_P_rho");
    }
  } else if (op == "states") {
    auto run = [&](int workers) {
      return m.states({t, 320., -1., t}, {r}, {x}, false, b, true, workers);
    };
    auto z = run(1), other = run(3);
    require(z.status == other.status);
    for (std::size_t i = 0; i < z.rows.size(); ++i) {
      a.tag("status." + to_string(i), z.status[i]);
      const auto &s = z.rows[i];
      require(s.has_value() == other.rows[i].has_value() &&
              (!s || bitwise_equal(s->pressure, other.rows[i]->pressure)));
      a.add("P." + to_string(i), 0, "Pa",
            s ? std::optional{s->pressure} : std::nullopt, "ParameterError");
    }
  } else if (op == "log_fugacity_terms") {
    auto z = m.log_fugacity_terms(t, r, x);
    a.value("lnZ", z.log_compressibility_factor);
    for (std::size_t i = 0; i < x.size(); ++i) {
      a.value("hc." + to_string(i), z.hard_chain.at(i).value());
      a.value("disp." + to_string(i), z.dispersion.at(i).value());
    }
  } else if (op == "permittivity_series") {
    std::vector<Vec> series;
    for (double y : x)
      series.push_back({y, 0});
    a.vector("epsilon",
             m.bulk_relative_permittivity_series({t, 1}, {r, 2}, series));
  } else if (op == "ideal_coverage" || op == "ideal_properties") {
    auto z = evaluate_ideal_properties(m.thermochemistry().value(), t, r, x);
    a.tag("coverage", z.status);
    if (op == "ideal_properties") {
      auto &u = z.value.value();
      double vals[] = {u.enthalpy, u.internal_energy, u.entropy,
                       u.isobaric_heat_capacity, u.isochoric_heat_capacity};
      for (int i = 0; i < 5; ++i)
        a.value("ideal." + to_string(i), vals[i], heat[i]);
    }
  } else if (op == "reaction_log") {
    auto z =
        evaluate_reaction_properties({1, 2, 3, 4, 2, 1, 2, "density", 5, 6}, 2);
    a.value("logK.0", z.ln_k);
    a.value("logK.1", z.derivative, "per_K");
    a.value("logK.2", z.second_derivative, "per_K2");
    a.value("logK.3", z.third_derivative, "per_K3");
  } else if (op == "reaction_thermochemistry_density") {
    auto z = reaction_thermochemistry_density(m.thermochemistry().value(),
                                              {-1, 2}, t);
    a.tag("status", z.status);
    a.value("G", z.gibbs, "J_per_mol");
    a.value("H", z.enthalpy, "J_per_mol");
    a.value("Cp", z.heat_capacity, "J_per_mol_K");
    a.value("lnK", z.ln_k_density);
  } else if (op == "residual_energy_action" || op == "join") {
    // The incumbent exposes its first two temperature columns through evaluate.
    ResidualEnergyAction z;
    if (n == 1 || n == 2) {
      const auto jet = m.evaluate(t, v, x,
                                  n == 1 ? DerivativeOrder::Gradient
                                         : DerivativeOrder::Hessian);
      z.action = n == 1 ? jet.gradient.at(0) : jet.hessian.at(0);
      z.status = S::Available;
    } else {
      try {
        z = m.residual_energy_action(t, v, x, std::vector<Vec>(n, d));
      } catch (const std::invalid_argument &error) {
        if (n != 6 || View(error.what()) != "invalid energy action order")
          throw;
        z.status = S::EnergyOrderUnavailable;
      }
    }
    a.tag("status", z.status);
    a.add("energy.action", n, "mol", z.action,
          z.status == S::EnergyOrderUnavailable ? "EnergyOrderUnavailable"
                                                : "unexpected_status");
  } else if (op == "contracted_energy_hessian") {
    auto dv = d;
    dv[0] = 0;
    dv[1] = v;
    auto z = m.contracted_energy_hessian(t, v, x, d, {d, dv});
    a.tag("status", z.first);
    for (std::size_t i = 0; i < z.second.size(); ++i)
      a.add("triangle." + to_string(i), 3, "mol", z.second[i]);
  } else if (op == "repeated_direction_energy_gradient") {
    auto z = m.repeated_direction_energy_gradient(t, v, x, d, {0, 1, 2, 3});
    a.tag("status", z.status);
    a.energy_columns(z.gradient, {});
  } else if (op == "density_actions" || op == "pressure_actions" ||
             op == "pressure_first_actions") {
    std::vector<PropertyActionBatch> batches;
    if (op == "density_actions")
      batches.push_back(m.density_actions(
          t, r, x, obs, std::vector<DensityActionDirection>(n, dt)));
    else if (op == "pressure_actions")
      batches.push_back(m.pressure_actions(
          t, p, x, b, obs, std::vector<PressureActionDirection>(n, pt)));
    else
      batches = m.pressure_first_actions(t, p, x, b, obs, {pt, pp});
    for (std::size_t i = 0; i < batches.size(); ++i)
      for (std::size_t j = 0; j < batches[i].results.size(); ++j)
        a.action("row." + to_string(i) + "." + to_string(j),
                 batches[i].results[j]);
  } else if (op == "density_derivatives")
    a.dense(m.density_derivatives(t, r, x, obs, {dt, dr}, true));
  else if (op == "pressure_cv_wide")
    a.add("H.2.1.1.action", 4, "J_per_mol_K", wide_cv_pp(m, q, pp.pressure),
          "-");
  else if (op == "pressure_derivatives")
    a.dense(m.pressure_derivatives(t, p, x, b, obs, {pt, pp}, true));
  else if (op == "log_fugacity_amount_jacobian")
    a.dense(m.log_fugacity_amount_jacobian(t, p, x, b, 2));
  else if (op == "thermodynamic_factor") {
    auto z = m.thermodynamic_factor(t, p, x, b, 2, {1});
    a.tag("axis", z.axes.at(0));
    a.tag("dependent", z.dependent.at(0));
    a.value("gamma", z.gamma.at(0).at(0).value());
  } else if (op == "virial_coefficients") {
    auto z = m.virial_coefficients(t, x, true, false);
    a.value("B", z.second, "m3_per_mol");
    a.value("C", z.third, "m6_per_mol2");
    a.value("D", z.fourth.value(), "m9_per_mol3");
  } else if (op == "virial_coefficient_actions") {
    auto z = m.virial_coefficient_actions(t, x, 1, {.1, -.1});
    a.value("dB", z.second_action, "m3_per_mol");
    a.value("dC", z.third_action, "m6_per_mol2");
  } else if (op == "neutral_property") {
    auto z = m.neutral_property(t, r, NeutralProperty::Pressure,
                                DerivativeOrder::Hessian);
    a.value("P", z.value, "Pa");
    a.value("dT", z.gradient.at(0), "Pa_per_K");
    a.value("drho", z.gradient.at(1), "Pa_m3_per_mol");
    constexpr View units[] = {"Pa_per_K2", "Pa_m3_per_mol_K", "Pa_m3_per_mol_K",
                              "Pa_m6_per_mol2"};
    require(z.hessian.size() == std::size(units));
    for (std::size_t i = 0; i < z.hessian.size(); ++i)
      a.value("H." + to_string(i), z.hessian[i], units[i]);
  } else if (op == "charge_form_factor") {
    auto z = m.charge_form_factor(.3, r, x, 3);
    a.value("Q", z.Q, "per_A3");
    a.vector("omega", z.omega);
    constexpr View units[] = {"per_A2", "per_A", "1"};
    require(z.Q_derivatives.size() == std::size(units));
    for (std::size_t i = 0; i < z.Q_derivatives.size(); ++i)
      a.value("Q." + to_string(i), z.Q_derivatives[i], units[i]);
  } else if (op == "refusal" && q.fixture == "props.bond.v1") {
    auto z =
        m.density_actions(t, r, x, {O::Pressure}, {{0, 0, {-2, 1, 1}, {}}});
    a.action("insertion", z.results.at(0));
  } else if (op == "property_asl_record" || op == "asl_pressure_chart") {
    auto wire =
        eq::asl_property_record(q.record.document, m, false, {}, {}, {});
    if (op == "property_asl_record")
      a.chunks("wire", wire);
    else {
      Callback c;
      Vec y{t, p};
      y.insert(y.end(), x.begin(), x.end());
      a.value("rho", c.eval("epcsaft_pressure_property", wire, y, 0, b),
              "mol_per_m3");
      a.value("Cp", c.eval("epcsaft_pressure_caloric", wire, y, 1, b),
              "J_per_mol_K");
      c.eval("epcsaft_pressure_property", wire, y, 0, b, true);
      a.value("rho_T", c.gradient[0], "mol_per_m3_K");
      c.eval("epcsaft_pressure_caloric", wire, y, 1, b, true);
      a.value("Cp_T", c.gradient[0], "J_per_mol_K2");
    }
  } else
    references(a, q, op, m);
}
} // namespace oracle_props
inline bool dispatch_props(std::string_view id, std::string_view op,
                           std::string_view data, std::size_t &count) {
  if (data.substr(0, 6) != "props.")
    return false;
  try {
    oracle_props::evaluate({{id, count}}, oracle_props::Point(op, data), op);
  } catch (const std::exception &e) {
    throw std::runtime_error(std::string(id) + ": " + e.what());
  }
  return true;
}
