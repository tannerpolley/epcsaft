#pragma once
#include "equilibrium/boundary_event.hpp"
#include "equilibrium/characteristic.hpp"
#include "equilibrium/one_component_two_density.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "equilibrium/superancillary.hpp"
#include "equilibrium_support.hpp"
#include "rust_oracle_props.hpp"

namespace oracle_eq {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
using namespace rust_oracle_util;
using equilibrium_support::bubble_at;
using equilibrium_support::flash;
using oracle_props::Rows;
using oracle_props::Vec;
using oracle_props::View;
using std::to_string;
using K = SolvedStateObservableKind;

void check(bool ok) {
  if (!ok)
    throw std::invalid_argument("invalid equilibrium payload");
}

// As in props, fixture<TAB>sha256(op NUL fixture NUL bytes)<TAB>hex(bytes).
// Built-ins take one binary64 T in K, except brine (anion mol), donors
// (first feed fraction), and lcp (common forcing). record.v1 and tie.v1
// take a complete v9/v10 wire at its declared anchor. pure_record.v1 takes
// T followed by a property wire without active parameters.
std::string payload(View op, View fixture, View digest, View hex) {
  check(hex.size() % 2 == 0 && hex.size() <= 2 * asl_record_byte_limit &&
        hex.find_first_not_of("0123456789abcdef") == View::npos);
  std::string bytes;
  bytes.reserve(hex.size() / 2);
  for (size_t i = 0; i < hex.size(); i += 2) {
    unsigned u = 0;
    std::from_chars(hex.data() + i, hex.data() + i + 2, u, 16);
    bytes.push_back(char(u));
  }
  check(oracle_props::sha256(std::string(op) + '\0' + std::string(fixture) +
                             '\0' + bytes) == digest);
  return bytes;
}

void state(const Rows &a, const EquilibriumResult &r,
           const std::string &k = "") {
  a.tag(k + "success", r.success);
  a.tag(k + "candidate", r.candidate);
  a.chunks(k + "status", r.solver_status);
  if (!r.success)
    a.chunks(k + "cause", r.message);
  a.add(k + "requested_tolerance_met", 0, "1", r.requested_tolerance_met,
        "no_residual");
  a.add(k + "T", 0, "K", r.temperature, "no_state");
  a.add(k + "P", 0, "Pa", r.pressure, "no_state");
  a.vector(k + "amount", r.amounts, "mol");
  a.vector(k + "x", r.mole_fractions);
  a.vector(k + "rho", r.molar_densities, "mol_per_m3");
  a.vector(k + "residual", r.residuals);
  a.vector(k + "classified", r.classified_residuals);
  a.vector(k + "present", r.solid_present);
  a.vector(k + "weak", r.solid_weak);
  a.vector(k + "solid", r.solid_amounts, "mol");
  a.vector(k + "SI", r.solid_affinity_decades);
  for (size_t i = 0; i < r.tied_with.size(); ++i) {
    auto key = k + "ties." + to_string(i);
    a.tag(key + ".size", r.tied_with[i].size());
    for (size_t j = 0; j < r.tied_with[i].size(); ++j)
      a.chunks(key + "." + to_string(j), r.tied_with[i][j]);
  }
}

void layout(const Rows &a, const CompiledSystem &c, bool inventory) {
  a.tag("feasible", c.feasible);
  a.tag("rank", c.rank);
  a.tag("reaction_rank", reaction_rank(c.n_feed.size(), c.problem.reactions));
  if (inventory && !c.problem.reactions.empty()) {
    auto dependent = c.problem.reactions;
    auto copy = dependent.front();
    copy.name += ".duplicate";
    dependent.push_back(copy);
    a.tag("augmented_reaction_count", dependent.size());
    a.tag("augmented_reaction_rank", reaction_rank(c.n_feed.size(), dependent));
  }
  a.tag("charge_rows", c.charge_row_count);
  const auto &charges = c.model->parameters().charge_number;
  if (!charges.empty()) {
    Vec z(charges.begin(), charges.end());
    a.tag("neutral_feed", core::exact_zero_dot(z, c.n_feed));
    for (size_t i = 0; i < c.problem.reactions.size(); ++i)
      a.tag("neutral_reaction." + to_string(i),
            core::exact_zero_dot(z, c.problem.reactions[i].stoichiometry));
  }
  a.tag("variables", c.primal_size);
  a.tag("constraints", c.rows.size());
  a.vector("feed", c.n_feed, "mol");
  a.vector("balance", c.balance, "mol");
  for (size_t i = 0; i < c.B.size(); ++i)
    a.vector("B." + to_string(i), c.B[i]);
  for (size_t i = 0; i < c.shape.size(); ++i) {
    auto k = "phase." + to_string(i) + ".";
    a.vector(k + "support", c.problem.phases.at(i).support);
    a.vector(k + "x", c.shape[i].x);
    a.add(k + "amount", 0, "1", c.shape[i].amount, "pinned");
    a.tag(k + "volume", c.shape[i].volume);
  }
  for (size_t i = 0; i < c.rows.size(); ++i) {
    auto k = "row." + to_string(i) + ".";
    a.tag(k + "kind", c.rows[i].kind);
    a.tag(k + "phase", c.rows[i].phase);
    a.tag(k + "index", c.rows[i].index);
  }
  if (!inventory)
    return;
  std::vector<size_t> species(c.n_feed.size());
  std::iota(species.begin(), species.end(), 0);
  for (const auto &b : inventory_bounds(c, species, false, 0)) {
    auto k = "bound." + to_string(b.species) + ".";
    a.chunks(k + "status", b.status);
    a.add(k + "maximum", 0, "mol", b.maximum, "no_maximum");
    a.vector(k + "witness", b.witness);
  }
}

void trials(const Rows &a, const StabilityReport &r) {
  a.tag("completed", r.completed);
  a.tag("descent", r.descent());
  a.tag("trials", r.trials.size());
  for (size_t i = 0; i < r.trials.size(); ++i) {
    const auto &t = r.trials[i];
    auto k = "trial." + to_string(i) + ".";
    a.chunks(k + "evidence", t.evidence_name());
    a.vector(k + "x", t.composition);
    a.tag(k + "resolved", t.resolved_descent);
    for (const auto &item : t.quantities) {
      const auto &name = item.first;
      if (name == "tpd_over_rt" || name == "donor_capacity_mol" ||
          name.find("_withdrawal_mol") != std::string::npos ||
          name == "split_delta_g_over_rt")
        a.value(k + name, item.second,
                name.find("_mol") != std::string::npos ? "mol" : "1");
    }
  }
}

// A split from disjoint pure supports forces the collective donor_transfer
// path. The S6 candidate-solid solve uses frozen_assemblage for the entering
// face. Both kernels are private to the shared library.
void donors(const Rows &a, const HelmholtzModel &m, double f) {
  check(f > 0 && f < 1);
  auto p = flash(2);
  p.feed.values = {f, 1 - f};
  p.phases.clear();
  for (size_t i = 0; i < 2; ++i) {
    auto phase = equilibrium_support::phase(i ? "P1" : "P0", PhaseKind::Vapor);
    phase.support = {i};
    phase.composition_guess = {1};
    p.phases.push_back(phase);
  }
  auto c = compile_problem(m, p);
  StabilityOptions o;
  o.trials = std::vector<PhaseSpec>{
      equilibrium_support::phase("mixed", PhaseKind::Vapor)};
  trials(a, stability_test(c, solve_compiled(c), o));
}

void stability(const Rows &a, const HelmholtzModel &m, double t) {
  auto p = flash(2);
  p.temperature.value = t;
  p.pressure.value = 1e6;
  auto c = compile_problem(m, p);
  auto z = stability_measure(c, solve_compiled(c));
  a.tag("available", z.available);
  a.chunks("cause", z.cause);
  a.add("minimum", 0, "1", z.value, "no_minimum");
  a.add("uncertainty", 0, "1", z.uncertainty, "no_estimate");
  trials(a, z.report);
  p.phases.clear();
  p.topology_declared = false;
  p.discovery.emplace();
  auto d = discover_phases(m, p);
  state(a, d, "discovery.");
  if (d.discovery) {
    a.chunks("termination", d.discovery->termination);
    a.tag("rounds", d.discovery->rounds.size());
  }
}

void batch_rows(const Rows &a, const std::string &prefix,
                const SolvedStateActionBatch &b) {
  for (size_t i = 0; i < b.results.size(); ++i) {
    const auto &r = b.results[i];
    auto k = prefix + "." + to_string(i) + ".";
    auto why = solved_state_status_name(r.status);
    a.tag(k + "status", r.status);
    a.tag(k + "kind", r.observable.kind);
    View unit = r.observable.kind == K::PhaseMolarDensity ? "mol_per_m3"
                : r.observable.kind == K::PhaseAmount     ? "mol"
                : r.observable.kind == K::EquilibriumIsobaricHeatCapacity
                    ? "J_per_mol_K"
                    : "J_per_mol";
    a.add(k + "value", 0, unit, r.value, why);
    a.add(k + "action", r.order, unit, r.action, why);
  }
}

void actions(const Rows &a, double t) {
  HelmholtzModel m(properties_support::associating_binary(), {},
                   properties_support::p3_binary_record());
  auto p = flash(2);
  p.temperature.value = t;
  p.feed.values = {.25, .75};
  p.pressure.value =
      m.state(t, properties_support::associating_binary_density, p.feed.values)
          .pressure;
  auto c = compile_problem(m, p);
  auto r = solve_compiled(c);
  state(a, r);
  if (!r.success)
    return;
  SolvedStateActionDirection d;
  d.temperature_k = 1;
  d.feed_amounts_mol = {0, 0};
  std::vector<SolvedStateObservable> rows{
      {K::PhaseMolarDensity, 0},
      {K::PhaseProperty, 0, 0, PropertyObservable::TotalEnthalpy},
      {K::EquilibriumIsobaricHeatCapacity}};
  batch_rows(a, "first", solved_state_first_actions(c, r, rows, {d}).at(0));
  rows.pop_back(); // Apparent Cp admits first actions only.
  batch_rows(a, "second", solved_state_actions(c, r, {rows, {d, d}}));
  auto e = equilibrium_numerical_estimates(c, r);
  a.tag("rank", e.rank);
  a.tag("dimension", e.dimension);
  a.chunks("estimate_cause", e.cause);
  a.value("condition", e.condition);
  a.value("backward_error", e.backward_error);
  a.vector("floor", e.row_floor);
  for (size_t i = 0; i < e.densities.size(); ++i) {
    const auto &u = e.densities[i];
    a.add("rho_error." + to_string(i), 0, "mol_per_m3",
          u.available ? std::optional<double>(u.absolute) : std::nullopt,
          "unavailable");
  }
}

void boundary(const Rows &a, const HelmholtzModel &m, double t) {
  auto c = compile_problem(m, bubble_at(t));
  BoundaryEvent event{};
  event.kind = BoundaryKind::PhaseAppears;
  event.name = "V";
  event.boundary = solve_compiled(c);
  event.path.direction.pressure_pa = -1;
  event.path.direction.feed_amounts_mol = {0, 0};
  auto b = boundary_actions(c, event,
                            {{K::PhaseMolarDensity, 0}, {K::PhaseAmount, 1}})
               .event;
  a.tag("status", b.status);
  a.chunks("cause", b.cause);
  if (b.before.actions)
    batch_rows(a, "before", *b.before.actions);
  if (b.after.actions)
    batch_rows(a, "after", *b.after.actions);
}

void lcp(const Rows &a, double h) {
  auto side = solid_lcp({h, h}, {{1, 1}, {1, 1}});
  a.tag("complete", side.complete);
  a.tag("nonunique", side.nonunique);
  a.tag("branches", side.branches.size());
  a.tag("families", side.families.size());
  for (size_t i = 0; i < side.branches.size(); ++i) {
    const auto &b = side.branches[i];
    auto k = "branch." + to_string(i) + ".";
    a.vector(k + "entering", b.entering);
    a.vector(k + "amount", b.amount_slopes);
    a.vector(k + "dual", b.dual_slopes);
  }
  for (size_t i = 0; i < side.families.size(); ++i)
    a.vector("totals." + to_string(i), side.families[i].totals);
}

void continuation(const Rows &a, View f, double t) {
  check(t > 0);
  if (f == "saturation.v1") {
    HelmholtzModel m(properties_support::ethane());
    auto r = pure_saturation_pressure(m, t, 2);
    a.tag("status", r.status);
    if (!r.available()) {
      a.chunks("cause", r.message);
      return;
    }
    a.value("P", r.pressure_pa, "Pa");
    a.value("rho_L", r.liquid_density_mol_per_m3, "mol_per_m3");
    a.value("rho_V", r.vapor_density_mol_per_m3, "mol_per_m3");
    a.add("P_T", 1, "Pa_per_K", r.first_derivative, "no_slope");
    a.add("P_TT", 2, "Pa_per_K2", r.second_derivative, "no_curvature");
    auto inverse = pure_saturation_temperature(m, r.pressure_pa);
    a.tag("inverse_status", inverse.status);
    if (inverse.available())
      a.value("inverse_T", inverse.temperature_k, "K");
    return;
  }
  if (f == "superancillary.v1") {
    HelmholtzModel m(properties_support::ethane());
    auto s = build_superancillary(m, 180, 220);
    a.tag("stop", s.stop());
    if (s.domain()) {
      auto &d = *s.domain();
      a.value("T_min", d.T_min, "K");
      a.value("T_max", d.T_max, "K");
      a.value("P_min", d.P_min, "Pa");
      a.value("P_max", d.P_max, "Pa");
    }
    auto q = s.at_temperature(t);
    a.tag("cause", q.cause);
    if (q.value) {
      a.value("P", q.value->P_sat, "Pa");
      a.value("rho_L", q.value->rho_L, "mol_per_m3");
      a.value("rho_V", q.value->rho_V, "mol_per_m3");
    }
    return;
  }
  if (f == "zeno.v1") {
    auto p = properties_support::parameters(1);
    p.segment_count = {1};
    p.sigma_constant = {3.7039};
    p.dispersion_energy_over_k = {150.03};
    p.molar_mass_kg_per_mol = {.016043};
    auto z = trace_characteristic(HelmholtzModel(p), {CharacteristicCurve::Zeno,
                                                      {1},
                                                      {300, 10000},
                                                      {100, 0},
                                                      {1150, 1000},
                                                      {t, 0},
                                                      {550, 0},
                                                      {0, 1},
                                                      {.025, 1e-6, 100, 12}});
    a.tag("stop", z.stop);
    a.tag("cause", z.cause);
    a.tag("points", z.points.size());
    for (size_t i = 0; i < z.points.size(); ++i) {
      auto k = "point." + to_string(i) + ".";
      a.value(k + "T", z.points[i].temperature, "K");
      a.value(k + "rho", z.points[i].molar_density, "mol_per_m3");
      a.value(k + "P", z.points[i].level.pressure, "Pa");
    }
    return;
  }
  HelmholtzModel m(properties_support::neutral_binary());
  if (f == "loading.v1") {
    auto p = bubble_at(t);
    p.feed.values = {1, .37};
    auto fixed = solve_equilibrium(m, p);
    if (!fixed.success) {
      state(a, fixed);
      return;
    }
    p.loading = AffineLoading{{1, 0}, {0, 1}, .25, .5, .37, *fixed.pressure};
    auto z = search_loading(m, p, *p.loading, {.25, .3, .35, .4, .45, .5});
    a.tag("complete", z.complete);
    a.tag("brackets", z.brackets);
    a.add("accepted", 0, "1", z.accepted, "no_root");
    for (size_t i = 0; i < z.causes.size(); ++i)
      a.chunks("cause." + to_string(i), z.causes[i]);
    if (z.accepted) {
      const auto &r = z.candidates.at(*z.accepted).state;
      state(a, r);
      a.value("loading",
              r.coordinates.at(compile_problem(m, p).loading_column()), "mol");
    }
    return;
  }
  if (f == "critical.v1" || f == "spinodal.v1") {
    auto p = flash(2);
    p.pressure = FreeValue::variable(1e6);
    p.solver_options.values[policy::row] = 1e-11;
    if (f == "critical.v1") {
      p.temperature = FreeValue::variable(t);
      p.critical = CriticalDeclaration{6000, {}};
    } else {
      p.temperature = FreeValue::fixed(t);
      p.spinodal.emplace();
      p.spinodal->density_guess_mol_per_m3 = 4000;
      for (int i = 0; i <= 80; ++i)
        p.spinodal->density_nodes.push_back(100 * std::pow(200., i / 80.));
    }
    auto r = solve_equilibrium(m, p);
    state(a, r);
    if (r.critical) {
      a.vector("mode", r.critical->mode);
      a.vector("spectrum", r.critical->eigenvalues);
      a.value("cubic", r.critical->cubic);
    }
    if (r.spinodal) {
      a.vector("mode", r.spinodal->mode);
      a.vector("spectrum", r.spinodal->eigenvalues);
      a.tag("brackets", r.spinodal->search.brackets.size());
    }
    return;
  }
  check(f == "envelope.v1");
  // E4 bubble-to-dew trace, with a critical crossing and phase identity swap.
  auto p = bubble_at(t);
  p.temperature = FreeValue::variable(t);
  p.pressure = FreeValue::variable(1.6e6);
  p.envelope =
      EnvelopeCondition{EnvelopeCoordinate::LogTemperature, 0, std::log(t)};
  p.solver_options.values[policy::row] = 1e-10;
  ContinuationRequest request{p, p, std::nullopt, {.1, 1e-6, 3000, 8}, {}};
  request.options.envelope_max_log_step = .2;
  request.options.envelope_straddle = .01;
  auto z = continue_equilibrium(m, request);
  a.tag("success", z.success);
  a.tag("stop", z.stop);
  if (!z.success)
    a.chunks("cause", z.message);
  a.tag("points", z.states.size());
  for (size_t i = 0; i < z.states.size(); ++i) {
    const auto &r = z.states[i];
    auto k = "point." + to_string(i) + ".";
    a.add(k + "T", 0, "K", r.temperature, "no_state");
    a.add(k + "P", 0, "Pa", r.pressure, "no_state");
    a.vector(k + "rho", r.molar_densities, "mol_per_m3");
    a.vector(k + "x", r.mole_fractions);
    a.tag(k + "condition", z.conditions.at(i).kind);
    a.tag(k + "phase", r.declaration->phases.at(0).kind);
  }
  a.tag("critical_points", z.critical_points.size());
  for (size_t i = 0; i < z.critical_points.size(); ++i)
    state(a, z.critical_points[i], "critical." + to_string(i) + ".");
}

// Invoke the exact registered ASL function with every input live. Hessians
// retain ASL's packed column order. Saturation mode 0 is P(T).
void callback(const Rows &a, const std::string &wire, Vec q, bool saturation,
              bool solid) {
  check(q.size() >= 1 && q.size() <= 256 &&
        wire.find('\0') == std::string::npos);
  oracle_props::register_asl();
  const char *strings[] = {wire.c_str(), "0", "0"};
  std::vector<int> slots(q.size());
  std::iota(slots.begin(), slots.end(), 0);
  slots.insert(slots.end(), {-1, -2});
  if (!saturation && !solid)
    slots.push_back(-3);
  Vec g(q.size(), NAN), h(q.size() * (q.size() + 1) / 2, NAN);
  arglist args{};
  args.n = slots.size();
  args.nr = q.size();
  args.at = slots.data();
  args.ra = q.data();
  args.sa = strings;
  args.derivs = g.data();
  args.hes = h.data();
  const auto name = saturation ? "epcsaft_pure_saturation"
                    : solid    ? "epcsaft_equilibrium_solid_amount"
                               : "epcsaft_equilibrium_phase_component_amount";
  double y = oracle_props::callbacks.at(name)(&args);
  if (args.Errmsg)
    throw std::invalid_argument(args.Errmsg);
  a.value("value", y, saturation ? "Pa" : "mol");
  for (size_t i = 0; i < g.size(); ++i)
    a.add("gradient." + to_string(i), 1, saturation ? "Pa_per_K" : "mol", g[i]);
  for (size_t i = 0; i < h.size(); ++i)
    a.add("hessian." + to_string(i), 2, saturation ? "Pa_per_K2" : "mol", h[i]);
}

void declaration(const Rows &a, View op, const HelmholtzModel &m,
                 EquilibriumProblem p) {
  if (op == "eq.solve") {
    state(a, solve_equilibrium(m, p));
    return;
  }
  check(op == "eq.compile" || op == "eq.stoichiometry");
  std::optional<CompiledSystem> c;
  try {
    c = compile_problem(m, p);
  } catch (const std::invalid_argument &e) {
    a.tag("accepted", false);
    a.chunks("refusal", e.what());
    return;
  }
  a.tag("accepted", true);
  layout(a, *c, op == "eq.stoichiometry");
}

void evaluate(const Rows &a, View op, View input) {
  auto f = take_field(input);
  auto digest = take_field(input);
  auto hex = take_last_field(input);
  auto bytes = payload(op, f, digest, hex);
  if (f == "record.v1" || f == "tie.v1") {
    oracle_props::RecordReader reader(bytes);
    AslModelRecord model;
    EquilibriumProblem p;
    ContinuationOptions options;
    AslFeedMap map;
    visit(reader, model, p, options, map);
    reader.finish();
    auto m = model.make_model(p.solver_options);
    if (f == "tie.v1") {
      check((op == "eq.solve" || op == "eq.stoichiometry") &&
            p.solids.size() == 1);
      auto tie = p.solids.front();
      tie.name += ".tie";
      p.solids.push_back(tie);
      if (op == "eq.stoichiometry") {
        state(a, solve_equilibrium(*m, p), "assemblage.");
        return;
      }
    }
    if (op == "eq.asl_record") {
      Vec q = {p.temperature.value, p.pressure.value};
      q.insert(q.end(), map.anchor.begin(), map.anchor.end());
      auto theta = m->active_parameter_values();
      q.insert(q.end(), theta.begin(), theta.end());
      a.tag("version", map.candidate_solids ? 10 : 9);
      callback(a, bytes, q, false, !p.solids.empty());
    } else
      declaration(a, op, *m, p);
    return;
  }
  if (f == "pure_record.v1") {
    check(op == "eq.asl_record" && bytes.size() > 8);
    callback(a, bytes.substr(8), {decode_f64(hex.substr(0, 16))}, true, false);
    return;
  }
  check(bytes.size() == 8);
  double x = decode_f64(hex);
  if (op == "eq.continuation") {
    continuation(a, f, x);
    return;
  }
  HelmholtzModel m(properties_support::neutral_binary());
  if (op == "eq.actions") {
    if (f == "caloric.v1")
      actions(a, x);
    else if (f == "boundary.v1")
      boundary(a, m, x);
    else if (f == "lcp.v1")
      lcp(a, x);
    else
      check(false);
  } else if (op == "eq.stability" && f == "binary.v1")
    stability(a, m, x);
  else if (op == "eq.stoichiometry" && f == "donors.v1")
    donors(a, m, x);
  else if (f == "reactive.v1") {
    auto p = equilibrium_support::synthetic_reactive_problem();
    p.temperature.value = x;
    declaration(
        a, op,
        HelmholtzModel(equilibrium_support::synthetic_reactive_ternary()), p);
  } else if (f == "bubble.v1")
    declaration(a, op, m, bubble_at(x));
  else if (f == "brine.v1") {
    auto p = flash(3);
    p.feed.values = {.98, .01, x};
    declaration(a, op,
                HelmholtzModel(properties_support::aqueous_electrolyte()), p);
  } else
    check(false);
}
} // namespace oracle_eq

inline bool dispatch_eq(std::string_view id, std::string_view op,
                        std::string_view data, std::size_t &count) {
  if (op.substr(0, 3) != "eq.")
    return false;
  try {
    oracle_eq::evaluate({{id, count}}, op, data);
  } catch (const std::exception &e) {
    throw std::invalid_argument(std::string(id) + ": " + e.what());
  }
  return true;
}
