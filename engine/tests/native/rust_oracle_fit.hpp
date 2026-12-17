#pragma once
#include "core/declared.hpp"
#include "regression/bootstrap.hpp"
#include "regression/design.hpp"
#include "regression/global_search.hpp"
#include "regression/pareto.hpp"
#include "regression/profile.hpp"
#include "regression_checks_shared.hpp"
#include "rust_oracle_eq.hpp"
#include "water_isobutanol.hpp"

namespace oracle_fit {
using namespace epcsaft;
using namespace epcsaft::regression;
using namespace rust_oracle_util;
using oracle_props::Vec;
using oracle_props::View;
using std::string;
using std::to_string;
using O = ObservationKind;
using F = ParameterFamily;

void check(bool ok) {
  if (!ok)
    throw std::invalid_argument("invalid fit payload");
}

// Unlike a property vector, a fit record can contain partially evaluated rows.
// Keep the index even for a missing scalar, and distinguish NaN from infinity.
struct Rows : oracle_props::Rows {
  void number(View k, std::optional<double> x, View u = "1",
              View cause = "not_evaluated", unsigned order = 0) const {
    if (x && !std::isfinite(*x)) {
      cause = std::isnan(*x) ? "nan"
              : *x < 0       ? "negative_infinity"
                             : "positive_infinity";
      x.reset();
    }
    add(k, order, u, x, cause);
  }
  template <class V>
  void array(const string &k, const V &v, View unit = "1") const {
    tag(k + ".size", v.size());
    for (size_t i = 0; i < v.size(); ++i)
      number(k + "." + to_string(i), static_cast<double>(v[i]), unit);
  }
  void convergence(const string &k, const std::optional<core::Convergence> &c,
                   View unit = "1") const {
    tag(k + ".present", bool(c));
    if (!c)
      return;
    tag(k + ".stop", c->stop);
    tag(k + ".limit", c->limit);
    chunks(k + ".cause", c->cause);
    number(k + ".residual", c->residual, unit);
    if (c->criterion)
      number(k + ".tolerance", c->criterion->value, unit);
    tag(k + ".iterations", c->iterations);
    tag(k + ".evaluations", c->evaluations);
    if (c->rank) {
      tag(k + ".rank", c->rank->rank);
      tag(k + ".dimension", c->rank->dimension);
      number(k + ".threshold", c->rank->threshold);
    }
  }
  void failure(const string &k, const TrialFailure &f) const {
    tag(k + "trial", f.trial);
    tag(k + "observation", f.observation);
    array(k + "optimizer", f.optimizer);
    tag(k + "status", f.status);
    tag(k + "jacobian", f.jacobian);
    chunks(k + "message", f.message);
    number(k + "central", f.central_value);
    convergence(k + "first_failure", f.first_numerical_failure);
    convergence(k + "convergence", f.convergence);
  }
  void failures(const string &k, const std::vector<TrialFailure> &v) const {
    tag(k + "failures", v.size());
    for (size_t i = 0; i < v.size(); ++i)
      failure(k + "failure." + to_string(i) + ".", v[i]);
  }
};

void chart(const Rows &a, View f, bool held, double x) {
  // The three tied lengths and hydration reference of coupled_hold (#86).
  auto p = properties_support::aqueous_electrolyte();
  p.sigma_constant[1] = 3.2;
  p.packing_diameter_angstrom[1] = p.debye_huckel_diameter_angstrom[1] =
      .88 * 3.2;
  p.born_diameter_angstrom[1] = 3.5;
  CoordinateSet set{{{{{F::PackingDiameter, {1}, .88},
                       {F::SigmaConstant, {1}},
                       {F::DebyeHuckelDiameter, {1}, .88}},
                      3.,
                      .2,
                      2.4,
                      4.4,
                      {}}}};
  if (f == "dense.v1") {
    // The same three physical rows as the sparse tie, now QR-inverted.
    set.dense =
        DenseAffineBlock{set.coordinates[0].targets, {0, 0, 0}, {.88, 1, .88}};
    for (auto &target : set.dense->targets)
      target.coefficient = 1;
    set.coordinates[0].targets.clear();
  }
  std::vector<HydrationHold> holds;
  if (held) {
    Observation r;
    r.kind = O::SolvationGibbsEnergy;
    r.temperature = 298.15;
    r.pressure = 1e5;
    r.composition = {1, 0, 0};
    r.ion_indices = {1, 2};
    r.stoichiometry = {1, 1};
    r.species = {1};
    r.branch = DensityBranch::Liquid;
    r.observed = predict(HelmholtzModel(p), r).value.value();
    a.value("reference", r.observed, "J_per_mol");
    holds.push_back({r, 1, f == "bracket.v1" ? 2. : 8., 1e-6, 1e-10, 50});
  }
  validate(set, p);
  a.vector("start", set.start(p));
  if (!set.dense)
    a.vector("tie", set.tie());
  const auto bounds = set.optimizer_bounds();
  a.vector("lower", bounds.first);
  a.vector("upper", bounds.second);
  a.tag("within_bounds", set.within_bounds({x}));
  EvaluatedCoordinates result;
  try {
    result = evaluate_coordinates(p, set, {x}, holds);
  } catch (const core::DeclarationError &error) {
    if (!error.record)
      throw;
    a.convergence("refusal", error.record, "J_per_mol");
    a.add("diameter", 0, "A", {}, "hold_refused");
    return;
  }
  a.array("physical", result.physical, "A");
  a.array("map", result.map, "A");
  a.tag("holds", result.holds.size());
  if (held) {
    a.value("diameter", result.parameters.born_diameter_angstrom[1], "A");
    const auto &h = result.holds.at(0);
    a.number("energy_error", h.energy_error, "J_per_mol");
    a.number("correction", h.correction, "A");
    a.number("uncertainty", h.uncertainty, "A");
    a.number("derivative", h.derivative, "J_per_mol_A");
    a.array("parameter_derivative", h.parameter_derivative, "J_per_mol_A");
    a.tag("iterations", h.iterations);
    a.tag("rank", h.rank.rank);
  }
}

void prediction(const Rows &a, const string &k, const Prediction &p,
                View unit) {
  a.tag(k + "status", p.status);
  a.chunks(k + "message", p.message);
  a.chunks(k + "unit", p.unit);
  auto why = observation_status_name(p.status);
  a.number(k + "value", p.value, unit, why);
  a.number(k + "residual", p.residual, "1", why);
  if (p.branch)
    a.tag(k + "branch", *p.branch);
  if (p.stable_root_count)
    a.tag(k + "roots", *p.stable_root_count);
  if (p.requested_tolerance_met)
    a.tag(k + "met", *p.requested_tolerance_met);
  if (p.refused_operation)
    a.tag(k + "refused", *p.refused_operation);
  a.convergence(k + "first_failure", p.first_numerical_failure);
  a.convergence(k + "refusal", p.refusal_convergence);
  if (p.solved)
    oracle_eq::state(a, *p.solved, k + "initial.");
  if (p.final_solved)
    oracle_eq::state(a, *p.final_solved, k + "final.");
  if (p.addition_declaration) {
    a.chunks(k + "cap_branch", p.cap_branch);
    a.number(k + "saturation_loading", p.saturation_loading);
    a.number(k + "endpoint_loading", p.endpoint_loading);
    a.number(k + "added", p.added_amount, "mol");
    a.number(k + "enthalpy_difference", p.enthalpy_difference, "J");
  }
  if (p.saturation) {
    a.tag(k + "complete", p.saturation->complete);
    a.number(k + "accepted", p.saturation->accepted);
    a.tag(k + "attempts", p.saturation->attempts);
    a.tag(k + "iterations", p.saturation->iterations);
    a.tag(k + "evaluations", p.saturation->evaluations);
    a.tag(k + "hessian_calls", p.saturation->hessian_calls);
  }
  if (p.stability) {
    a.tag(k + "available", p.stability->available);
    a.number(k + "minimum", p.stability->raw_minimum);
    a.number(k + "uncertainty", p.stability->uncertainty);
    a.array(k + "minima", p.stability->minima);
    a.chunks(k + "event", p.stability->event);
    a.chunks(k + "cause", p.stability->cause);
  }
  if (p.countercurrent) {
    a.convergence(k + "closure", p.convergence, "mol");
    size_t i = 0;
    for (const auto &stage : p.countercurrent->solved) {
      const auto key = k + "stage." + to_string(i++) + ".";
      a.tag(key + "present", bool(stage));
      if (stage)
        oracle_eq::state(a, *stage, key);
    }
  }
}

void action(const Rows &a, const string &prefix, const PredictionGradient &g,
            const string &unit, const std::vector<string> &axes) {
  const auto k = prefix + "gradient.";
  a.tag(k + "status", g.status);
  a.chunks(k + "message", g.message);
  a.convergence(k + "first_failure", g.first_numerical_failure);
  a.convergence(k + "refusal", g.refusal_convergence);
  a.tag(k + "width", g.value.size());
  for (size_t i = 0; i < axes.size(); ++i) {
    auto u = axes[i] == "1" ? unit
             : unit == "1"  ? "per_" + axes[i]
             : unit == "Pa" ? "Pa_per_" + axes[i]
                            : unit + "_" + axes[i];
    const auto why = observation_status_name(g.status);
    if (i >= g.value.size() || !std::isfinite(g.value[i]))
      emit_row_unavailable(a.id, k + "action", 1, to_string(i), u,
                           i >= g.value.size() ? why : "nonfinite", a.count);
    else
      emit_row_value(a.id, k + "action", 1, to_string(i), u, g.value[i],
                     a.count);
  }
  check(g.value.size() <= axes.size());
}

// Cold scalar evaluation, projection from a shared center, and a grouped
// action are deliberately separate calls. The first active axis is epsilon/k.
void paired(const Rows &a, View op, View f, double t) {
  Parameters p;
  Observation r, s;
  string u, v;
  if (f == "density.v1") {
    // Direct density has no projection operation. Its pressure actions
    // independently apply the molar and mass observation declarations.
    check(op != "fit.project");
    p = properties_support::ethane();
    r = regression_checks::density(t,
                                   properties_support::ethane_two_root_pressure,
                                   {1}, DensityBranch::Liquid);
    s = r;
    s.mass_basis = true;
    u = "mol_per_m3";
    v = "kg_per_m3";
  } else if (f == "salt.v1") {
    p = properties_support::aqueous_electrolyte();
    r.kind = O::MeanIonicActivityCoefficient;
    r.temperature = t;
    r.pressure = 1e5;
    r.composition = {1, 0, 0};
    r.ion_indices = {1, 2};
    r.stoichiometry = {1, 1};
    r.molality = .1;
    r.branch = DensityBranch::Liquid;
    s = r;
    s.kind = O::OsmoticCoefficient;
    u = v = "1";
  } else if (f == "bubble.v1") {
    p = properties_support::neutral_binary();
    auto b = equilibrium_support::bubble_at(t);
    r = regression_checks::solved(O::EquilibriumPressure, b);
    s = regression_checks::solved(O::PhaseMoleFraction, b, 1, {0});
    u = "Pa";
    v = "1";
  } else if (f == "virial.v1") {
    p = properties_support::ethane();
    r.kind = O::SecondVirial;
    r.temperature = t;
    r.composition = {1};
    r.scale = 1e-4;
    s = r;
    s.kind = O::ThirdVirial;
    s.scale = 1e-8;
    u = "m3_per_mol";
    v = "m6_per_mol2";
  } else {
    check(f == "mixing.v1");
    p = properties_support::neutral_binary();
    r.kind = O::ExcessEnthalpy;
    r.temperature = t;
    r.pressure = 2e6;
    r.composition = {.5, .5};
    r.branch = DensityBranch::Liquid;
    r.pure_branches = {r.branch, r.branch};
    r.scale = 100;
    s = r;
    s.kind = O::ExcessVolume;
    s.scale = 1e-6;
    u = "J_per_mol";
    v = "m3_per_mol";
  }
  const bool inputs = op == "fit.inputs";
  check(!inputs || f == "density.v1");
  std::vector<ActiveParameter> active;
  if (!inputs)
    active.push_back({F::DispersionEnergyOverK, {0}});
  const HelmholtzModel m(p, active);
  ReferenceCache cache;
  const auto center = predict(m, r, {}, {}, &cache);
  if (op == "fit.project")
    check(same_state(r, s));
  a.tag("same_state", same_state(r, s));
  a.tag("first_kind", r.kind);
  a.tag("second_kind", s.kind);
  prediction(a, "cold.", center, u);
  const auto single = predict(m, s);
  prediction(a, "single.", single, v);
  if (op == "fit.predict") {
    const auto reused = predict(m, r, center.solved, center.compiled, &cache,
                                &center, &m, true);
    prediction(a, "reused.", reused, u);
  } else if (op == "fit.project") {
    auto projected = center;
    project_prediction(m, s, projected);
    prediction(a, "projected.", projected, v);
  } else {
    std::vector<ObservationInputDirection> directions;
    std::vector<string> axes = {"K"};
    if (inputs) {
      axes.push_back("Pa");
      directions.resize(2);
      for (auto &d : directions)
        d.state.feed_amounts_mol = {0};
      directions[0].state.temperature_k = 1;
      directions[1].state.pressure_pa = 1;
    } else {
      action(a, "cold.", differentiate(m, r, center), u, axes);
      action(a, "single.", differentiate(m, s, single), v, axes);
    }
    auto group =
        differentiate_group(m, {&r, &s}, center, {}, directions, {}, &cache);
    action(a, "group.0.", group.at(0), u, axes);
    action(a, "group.1.", group.at(1), v, axes);
  }
}

void addition_case(const Rows &a, View op, bool capped, double amount) {
#include "fixtures/mea_capped_addition.inc"
  if (capped)
    row.loading_cap = amount;
  else {
    row.kind = O::AdditionEnthalpy;
    row.feed_amount = amount;
    row.final_problem = row.problem;
    row.final_problem.feed.values[0] += amount;
  }
  const HelmholtzModel model(parameters, coordinates.active_parameters(),
                             thermal);
  const auto center = predict(model, row);
  prediction(a, "cold.", center, "J_per_mol");
  if (op == "fit.actions")
    action(a, "group.",
           differentiate_group(model, {&row}, center, coordinates).at(0),
           "J_per_mol", {"1", "A"});
}

void liquids(const Rows &a, View op, double t) {
  using namespace epcsaft::equilibrium;
  Observation row;
  EquilibriumProblem p;
  p.temperature = FreeValue::fixed(t);
  p.pressure = FreeValue::fixed(1e5);
  p.feed.values = {.6, .4};
  p.solver_options.values[policy::row] = 1e-10;
  auto liquid = equilibrium_support::phase("aqueous", PhaseKind::Liquid);
  liquid.support = {0, 1};
  liquid.support_declared = true;
  liquid.composition_guess = p.feed.values;
  p.phases = {liquid};
  const bool linked = op == "fit.countercurrent";
  if (linked) {
    p.phases[0].composition_guess = {.98, .02};
    liquid.name = "organic";
    liquid.composition_guess = {.4, .6};
    p.phases.push_back(liquid);
    row.kind = O::CountercurrentConcentration;
    row.species = {1};
    row.countercurrent = Countercurrent{{p, p},
                                        {p.feed.values, p.feed.values},
                                        {{.1, 0}, {0, .1}},
                                        {{.1, 0}, {0, .1}},
                                        .001,
                                        1e-11,
                                        80};
  } else {
    row.kind = O::Stability;
    row.scale = .1;
    row.problem = p;
  }
  const HelmholtzModel model(water_isobutanol(),
                             {{F::DispersionEnergyOverK, {0}}});
  const auto center = predict(model, row);
  string unit = linked ? "mol_per_m3" : "1";
  prediction(a, "cold.", center, unit);
  if (op != "fit.predict")
    action(a, "cold.", differentiate(model, row, center), unit, {"K"});
  if (linked)
    prediction(a, "reused.",
               predict(model, row, {}, {}, nullptr, &center, &model, true),
               unit);
}

void residuals(const Rows &a, View op, double y) {
  Observation row;
  row.kind = O::MeanIonicActivityCoefficient;
  row.observed = .75;
  row.scale = .05;
  for (bool log : {false, true}) {
    string k = log ? "log." : "difference.";
    row.form = log ? ResidualForm::LogRatio : ResidualForm::Difference;
    if (op == "fit.residual") {
      ObservationStatus status = ObservationStatus::Available;
      auto r = residual(row, y, status);
      a.tag(k + "status", status);
      const auto why = observation_status_name(status);
      a.number(k + "value", r, "1", why);
      a.number(k + "slope",
               r ? std::optional<double>{residual_slope(row, y)} : std::nullopt,
               "1", why, 1);
    } else {
      auto e = check_error(log ? CheckMetric::AbsoluteLog10Ratio
                               : CheckMetric::AbsoluteDifference,
                           row, y);
      auto u = log ? "decades" : "1";
      a.number(k + "error", e.first, u);
      a.number(k + "slope", e.second, u, "not_evaluated", 1);
    }
  }
}

void checks(const Rows &a, double t) {
  FitRequest q;
  q.parameters = properties_support::ethane();
  const auto &data = regression_checks::NIST;
  const auto it = std::find_if(std::begin(data), std::end(data),
                               [t](const auto &r) { return r.T == t; });
  check(it != std::end(data));
  auto r = regression_checks::density(t, it->p_source, {1},
                                      DensityBranch::Liquid, true);
  r.observed = it->rho_source;
  q.observations = {r};
  q.checks = {{"mass_density", {0}, CheckMetric::AbsoluteDifference, 5., 2.}};
  for (const auto &c : evaluate_checks(q, q.parameters)) {
    a.chunks("status", c.status);
    a.chunks("unit", c.unit);
    a.array("errors", c.errors, "kg_per_m3");
    a.array("slopes", c.slopes);
    a.array("failed", c.failed_rows);
    a.number("maximum", c.maximum, "kg_per_m3");
    a.number("mean", c.mean, "kg_per_m3");
    a.number("maximum_threshold", c.maximum_threshold, "kg_per_m3");
    a.number("mean_threshold", c.mean_threshold, "kg_per_m3");
    a.tag("argmax", c.argmax);
  }
}

constexpr int iterations = 100;
constexpr double seconds = 30;
constexpr std::uint64_t seed = 42;

FitRequest law(double x, bool measured = false) {
  auto q = regression_checks::intercept_request(
      {300, 320, 340}, {1.47, 1.51, 1.64}, {.02, .02, .02});
  for (auto &r : q.observations)
    r.problem.reactions.front().correlation->a = x;
  if (measured) {
    for (size_t i = 0; i < 3; ++i)
      q.uncertainty->groups.push_back(
          {{i},
           {{MeasuredInputKind::Temperature, 0, 2, 250, 450, "K"}},
           {},
           0});
  } else
    q.uncertainty.reset();
  q.controls.workers = 1;
  q.controls.maximum_iterations = iterations;
  q.controls.maximum_elapsed_time_seconds = seconds;
  return q;
}

void target(const Rows &a, const string &k, const FitRequest &q, const Vec &x) {
  // LogTargetEvaluator is the exported entry to the native FitPointEvaluator.
  const auto r = LogTargetEvaluator(q).evaluate(x);
  const auto why = design_status_name(r.outcome, r.failure);
  a.tag(k + "outcome", r.outcome);
  a.chunks(k + "kind", r.target_kind);
  if (r.failure)
    a.failure(k + "failure.", *r.failure);
  a.number(k + "data_term", r.data_term, "1", why);
  a.number(k + "prior_term", r.prior_term, "1", why);
  a.number(k + "log_target", r.log_target, "1", why);
  a.array(k + "roles", r.column_roles);
  a.array(k + "gradient", r.gradient);
  a.array(k + "base_gradient", r.base_gradient);
}

void point(const Rows &a, const string &k, const FitRequest &q, const Vec &x) {
  FitResult failures;
  std::vector<size_t> rows(q.observations.size());
  std::iota(rows.begin(), rows.end(), 0);
  ObservationEvaluator evaluator(q, failures, rows);
  ObservationEvaluation e;
  const bool ok = evaluator.evaluate(x, true, e);
  a.tag(k + "available", ok);
  a.tag(k + "jacobian_evaluations", failures.jacobian_evaluations);
  a.tag(k + "residual_evaluations", failures.residual_evaluations);
  a.array(k + "predictions", e.predictions);
  a.array(k + "statuses", e.statuses);
  a.array(k + "residuals", e.residuals);
  a.array(k + "physical_J", e.gradient);
  a.array(k + "prediction_J", e.optimizer_gradient);
  a.array(k + "residual_J", e.residual_optimizer_gradient);
  a.array(k + "input_J", e.input_gradient, "per_K");
  a.failures(k, failures.failures);
  a.convergence(k + "first_failure", e.first_numerical_failure);
}

void covariance(const Rows &a, const FitCovariance &c) {
  a.chunks("assumption", c.assumption);
  a.tag("data_rank", c.data_rank);
  a.array("singular_values", c.singular_values);
  a.array("right_vectors", c.right_vectors);
  a.array("left_vectors", c.left_vectors);
  a.array("information_singular_values", c.information_singular_values);
  a.number("information_margin", c.information_margin);
  a.array("objective_rows", c.objective_rows);
  a.array("data_rows", c.data_rows);
  a.array("column_scales", c.column_scales);
  a.array("prior_jacobian", c.prior_jacobian);
  a.array("cov.optimizer", c.optimizer);
  a.array("cov.base", c.base);
  a.array("cov.physical", c.physical);
  a.number("variance_factor", c.variance_factor);
}

void information(const Rows &a, const string &k,
                 const ProjectedInformation &i) {
  a.tag(k + "outcome", i.outcome);
  a.tag(k + "rank", i.rank);
  a.tag(k + "nuisance_rank", i.nuisance_rank);
  a.number(k + "rank_floor", i.rank_floor);
  a.array(k + "interest", i.interest);
  a.array(k + "nuisance", i.nuisance);
  a.array(k + "scales", i.scales);
  a.array(k + "singular_values", i.singular_values);
  a.array(k + "right_vectors", i.right_vectors);
  a.array(k + "information", i.information);
}

void endpoint(const Rows &a, const string &k, const FitRequest &q,
              const FitResult &r) {
  a.chunks(k + "status", r.status);
  a.chunks(k + "termination", r.termination);
  a.tag(k + "termination_kind", r.termination_kind);
  a.chunks(k + "acceptance", r.acceptance);
  a.chunks(k + "target_kind", r.target_kind);
  a.tag(k + "usable", r.usable);
  if (!r.usable)
    a.chunks(k + "message", r.message);
  a.tag(k + "iterations", r.iterations);
  a.tag(k + "residual_evaluations", r.residual_evaluations);
  a.tag(k + "jacobian_evaluations", r.jacobian_evaluations);
  a.tag(k + "trial_failures", r.trial_failures);
  a.failures(k, r.failures);
  a.convergence(k + "first_failure", r.first_numerical_failure);
  a.array(k + "optimizer", r.optimizer);
  a.array(k + "physical", r.physical);
  a.array(k + "statuses", r.statuses);
  a.array(k + "predictions", r.predictions);
  a.array(k + "residuals", r.residuals);
  a.array(k + "weighted", r.weighted_residuals);
  a.array(k + "robust_weights", r.robust_weights);
  a.array(k + "gradient", r.objective_gradient);
  a.array(k + "physical_J", r.physical_jacobian);
  a.array(k + "optimizer_J", r.optimizer_jacobian);
  a.array(k + "iteration_costs", r.iteration_costs);
  a.tag(k + "covariance", r.covariance.outcome);
  a.tag(k + "rank", r.covariance.rank);
  a.array(k + "active_bounds", r.covariance.active_bounds);
  a.number(k + "projected_gradient_norm", r.covariance.projected_gradient_norm);
  // Zero-initialized costs on an absent candidate have no numerical meaning.
  const auto cost = [&](View name, double value) {
    a.number(k + string(name),
             r.predictions.empty() ? std::nullopt
                                   : std::optional<double>{value},
             "1", "no_candidate");
  };
  cost("initial_cost", r.initial_cost);
  cost("final_cost", r.final_cost);
  cost("data_cost", r.data_cost);
  cost("prior_cost", r.prior_cost);
  if (!r.usable)
    return;
  auto x = r.optimizer;
  if (r.reconciliation) {
    const auto &c = *r.reconciliation;
    a.array(k + "measured", c.values, "K");
    a.array(k + "corrections", c.corrections);
    a.array(k + "penalties", c.penalties);
    a.array(k + "joint_J", c.jacobian);
    a.array(k + "row_groups", c.row_groups);
    a.array(k + "column_groups", c.column_groups);
    a.array(k + "column_inputs", c.column_inputs);
    a.number(k + "input_cost", c.input_cost);
    a.number(k + "output_cost", c.output_cost);
    x.insert(x.end(), c.corrections.begin(), c.corrections.end());
  }
  if (q.minimax)
    point(a, k + "reevaluated.", q, x);
  else
    target(a, k + "reevaluated.", q, x);
}

void minimax(const Rows &a, FitRequest q) {
  q.minimax = MinimaxRequest{{0, 1, 2}, {}, .01, 1e-8, 1e-6, .1};
  const auto r = fit(q);
  endpoint(a, "fit.", q, r);
  if (!r.minimax)
    return;
  const auto &m = *r.minimax;
  a.chunks("availability", m.availability);
  a.chunks("application_status", m.application_status);
  a.chunks("solver_status", m.solver_status);
  a.tag("feasible", m.feasible);
  a.tag("stationary", m.stationary);
  a.number("t", m.t, "decades");
  a.number("target_maximum", m.target_maximum, "decades");
  a.number("gap", m.gap, "decades");
  a.number("primal", m.primal);
  a.number("stationarity", m.stationarity);
  a.number("dual_sign", m.dual_sign);
  a.number("complementarity", m.complementarity);
  a.array("point", m.point);
  a.array("values", m.values);
  a.array("physical_values", m.physical_values, "decades");
  a.array("jacobian", m.jacobian);
  a.array("multipliers", m.multipliers);
  a.array("active_lower", m.active_lower);
  a.array("active_upper", m.active_upper);
}

void frontier(const Rows &a, const FitRequest &q) {
  const ObjectiveGroups groups{{0, 2}, {1}};
  const auto result = pareto(q, groups, EpsilonConstraint{0, {.25, .5, .75}},
                             1e-7, iterations, seconds);
  a.tag("stop", result.stop);
  a.array("ideal", result.ideal_estimate);
  a.array("nadir", result.nadir_estimate);
  a.array("scales", result.scales);
  a.array("no_tradeoff", result.no_tradeoff);
  a.tag("anchors", result.anchors.size());
  for (size_t i = 0; i < result.anchors.size(); ++i) {
    auto anchor = q;
    anchor.weights.assign(q.observations.size(), 0);
    for (auto row : groups[i])
      anchor.weights[row] = 1;
    endpoint(a, "anchor." + to_string(i) + ".", anchor, result.anchors[i]);
    a.array("payoff." + to_string(i), result.payoff.at(i));
  }
  a.tag("points", result.points.size());
  for (size_t i = 0; i < result.points.size(); ++i) {
    const auto &p = result.points[i];
    auto k = "point." + to_string(i) + ".";
    a.tag(k + "status", p.status);
    a.chunks(k + "message", p.message);
    a.chunks(k + "solver", p.solver_status);
    a.tag(k + "iterations", p.iterations);
    a.failures(k, p.failures);
    a.convergence(k + "first_failure", p.first_numerical_failure);
    a.array(k + "start", p.start);
    a.array(k + "optimizer", p.optimizer);
    a.array(k + "physical", p.physical);
    a.array(k + "f", p.f);
    a.array(k + "normalized", p.normalized);
    a.number(k + "primal", p.primal);
    a.number(k + "stationarity", p.stationarity);
    a.number(k + "dual_sign", p.dual_sign);
    a.number(k + "complementarity", p.complementarity);
    a.tag(k + "usable", p.usable);
    a.tag(k + "stationary", p.stationary);
    a.tag(k + "feasible", p.feasible);
    a.tag(k + "dominated", p.dominated);
    a.tag(k + "ideal_improved", p.ideal_improved);
    a.number(k + "duplicate", p.duplicate_of, "1", "unique");
    if (p.usable)
      point(a, k + "reevaluated.", q, p.optimizer);
  }
}

void search(const Rows &a, const FitRequest &q, bool screen) {
  // global_fit owns the exported route to global_screen. Even with no
  // additional polishes the declared-start guarantee runs one local fit.
  GlobalFitControls controls{screen ? GlobalSampler::LatinHypercube
                                    : GlobalSampler::Sobol,
                             7,
                             seed,
                             {},
                             screen ? 0u : 2u,
                             0.,
                             screen ? 8u : 12u,
                             iterations,
                             seconds};
  if (!screen)
    controls.de.emplace(4, 1, .8, .9);
  const auto r = global_fit(q, controls);
  a.tag("seed", seed);
  a.tag("sampler", controls.sampler);
  a.tag("evaluation_budget", controls.screen_evaluation_budget);
  a.tag("budget_stop", r.budget_stop);
  a.tag("screen_evaluations", r.screen_evaluations);
  a.tag("polish_evaluations", r.polish_evaluations);
  a.tag("guarantee", r.declared_start_guarantee_established);
  a.tag("de_status", r.de_status);
  a.tag("requested_population", r.de_requested_population);
  a.tag("successful", r.successful_screen_samples);
  a.array("generations", r.generations);
  a.array("selected", r.selected);
  a.number("best", r.best);
  a.tag("samples", r.samples.size());
  for (size_t i = 0; i < r.samples.size(); ++i) {
    const auto &s = r.samples[i];
    auto k = "sample." + to_string(i) + ".";
    a.array(k + "point", s.point);
    a.tag(k + "stage", s.stage);
    a.tag(k + "status", s.evaluation.status);
    a.chunks(k + "cause", s.evaluation.cause);
    a.number(k + "cost", s.evaluation.cost, "1",
             observation_status_name(s.evaluation.status));
  }
  a.tag("polishes", r.polished.size());
  for (size_t i = 0; i < r.polished.size(); ++i) {
    auto k = "polish." + to_string(i) + ".";
    const auto &p = r.polished[i];
    a.number(k + "sample", p.sample);
    a.tag(k + "declared", p.declared_start);
    endpoint(a, k, q, p.fit);
  }
  a.tag("minima", r.minima.size());
  for (size_t i = 0; i < r.minima.size(); ++i) {
    auto k = "minimum." + to_string(i) + ".";
    const auto &m = r.minima[i];
    a.array(k + "members", m.members);
    a.tag(k + "best", m.best);
    a.number(k + "cost", m.cost);
  }
}

void profile(const Rows &a, const FitRequest &q, const FitResult &base) {
  const auto r = profile_likelihood(q, base, 0, {-.75, 0, .25, .75}, {.05},
                                    ProfileNoiseScale::Known, seconds);
  a.tag("kind", r.kind);
  a.tag("chi_square_calibrated", r.chi_square_calibrated);
  a.tag("time_limit", r.time_limit_reached);
  a.number("base_q", r.base_q);
  a.number("largest_delta", r.largest_delta);
  a.number("lower_minimum", r.lower_minimum_point);
  a.tag("points", r.points.size());
  for (size_t i = 0; i < r.points.size(); ++i) {
    auto k = "point." + to_string(i) + ".";
    const auto &p = r.points[i];
    a.number(k + "q", p.q_k);
    a.number(k + "cost", p.cost);
    a.number(k + "delta", p.delta);
    a.number(k + "delta_scaled", p.delta_scaled);
    a.array(k + "optimizer", p.optimizer);
    a.array(k + "physical", p.physical);
    a.chunks(k + "status", p.status);
    a.chunks(k + "termination", p.termination);
    a.tag(k + "usable", p.usable);
    a.tag(k + "iterations", p.iterations);
    a.tag(k + "trial_failures", p.trial_failures);
    if (p.usable)
      target(a, k + "reevaluated.", q, p.optimizer);
    else
      a.chunks(k + "message", p.message);
  }
  const auto limit = [&](const string &k, const ProfileLimit &l) {
    a.tag(k + "kind", l.kind);
    if (l.bracket)
      a.array(k + "bracket", *l.bracket);
    a.number(k + "interpolated", l.interpolated);
  };
  const auto &interval = r.intervals.at(0);
  a.number("threshold", interval.threshold);
  limit("lower.", interval.lower);
  limit("upper.", interval.upper);
}

void bootstrap(const Rows &a, const FitRequest &q, const FitResult &base) {
  const auto draws = bootstrap_multiplicities(3, 6, seed);
  const auto r = bootstrap_fit(q, base, draws, {.5},
                               std::vector<Vec>{base.optimizer, {-.5}},
                               {q.observations[0]});
  a.tag("seed", seed);
  a.tag("missing", r.missing);
  a.chunks("start_rule", r.start_rule);
  a.array("labels", r.group_labels);
  a.array("selected_counts", r.selected_counts);
  a.array("lower_mass", r.lower_mass);
  a.array("upper_mass", r.upper_mass);
  a.array("physical_covariance", r.physical_covariance);
  a.array("prediction_covariance", r.prediction_covariance);
  a.tag("complete_predictions", r.complete_predictions);
  a.tag("draws", r.records.size());
  for (const auto &d : r.records) {
    auto k = "draw." + to_string(d.index) + ".";
    a.tag(k + "outcome", d.outcome);
    a.chunks(k + "message", d.message);
    a.array(k + "multiplicities", d.multiplicities);
    a.number(k + "selected", d.selected_start);
    a.tag(k + "starts", d.starts.size());
    for (size_t i = 0; i < d.starts.size(); ++i) {
      auto key = k + "start." + to_string(i) + ".";
      const auto &s = d.starts[i];
      a.chunks(key + "status", s.status);
      a.chunks(key + "termination", s.termination);
      a.tag(key + "usable", s.usable);
      a.number(key + "cost", s.cost);
      a.number(key + "projected_gradient_norm", s.projected_gradient_norm);
      a.tag(key + "rank", s.rank);
      a.tag(key + "negative_curvature", s.negative_curvature);
      a.tag(key + "covariance", s.covariance_outcome);
      a.tag(key + "iterations", s.iterations);
      a.tag(key + "residual_evaluations", s.residual_evaluations);
      a.tag(key + "jacobian_evaluations", s.jacobian_evaluations);
      a.array(key + "optimizer", s.optimizer);
      a.array(key + "physical", s.physical);
      a.array(key + "active_lower", s.active_lower);
      a.array(key + "active_upper", s.active_upper);
      if (s.first_failure)
        a.failure(key + "failure.", *s.first_failure);
    }
    if (d.selected_start) {
      auto refit = q;
      for (auto n : d.multiplicities)
        refit.weights.push_back(double(n));
      target(a, k + "reevaluated.", refit,
             d.starts.at(*d.selected_start).optimizer);
    }
    if (!d.predictions.empty()) {
      const auto &p = d.predictions.front();
      a.tag(k + "prediction_status", p.observation_status);
      a.number(k + "prediction", p.value, "1",
               observation_status_name(p.observation_status));
      a.chunks(k + "prediction_message", p.message);
    }
  }
  const auto stats = [&](const string &k, const RefitStatistics &s) {
    a.tag(k + "missing", s.missing);
    a.number(k + "mean", s.mean);
    a.number(k + "sd", s.standard_deviation);
    a.number(k + "bias", s.bias);
    const auto &range = s.ranges.at(0);
    a.number(k + "level", range.level);
    a.number(k + "missing_cutoff", range.missing_cutoff);
    if (range.refit)
      a.array(k + "refit", Vec{range.refit->first, range.refit->second});
    if (range.outer)
      a.array(k + "outer", Vec{range.outer->first, range.outer->second});
  };
  stats("physical.", r.physical.at(0));
  stats("prediction.", r.predictions.at(0));
}

void design(const Rows &a, const FitRequest &q, double x) {
  std::vector<DesignCandidate> candidates{{q.observations[0], 1, {}},
                                          {q.observations[1], 2, {}}};
  const auto r = score_design(q, {x}, candidates, candidates, 2);
  a.tag("outcome", r.outcome);
  if (r.failure)
    a.failure("failure.", *r.failure);
  a.tag("rank", r.rank);
  a.number("log_determinant", r.log_determinant);
  a.number("lambda_min", r.lambda_min);
  a.number("g", r.g);
  const auto scores = [&](const string &k, const std::vector<DesignScore> &v) {
    a.tag(k + "size", v.size());
    for (size_t i = 0; i < v.size(); ++i) {
      const auto &s = v[i];
      const auto key = k + to_string(i) + ".";
      a.tag(key + "outcome", s.outcome);
      if (s.failure)
        a.failure(key + "failure.", *s.failure);
      a.array(key + "row", s.row);
      a.number(key + "delta_d", s.delta_d);
      a.number(key + "lambda_min", s.lambda_min);
      a.number(key + "g", s.g);
    }
  };
  scores("candidate.", r.candidates);
  scores("prediction.", r.predictions);
  a.tag("steps", r.greedy.size());
  for (size_t i = 0; i < r.greedy.size(); ++i) {
    const auto &s = r.greedy[i];
    auto k = "greedy." + to_string(i) + ".";
    a.tag(k + "candidate", s.candidate);
    a.number(k + "log_determinant", s.log_determinant);
    a.number(k + "lambda_min", s.lambda_min);
    a.number(k + "g", s.g);
  }
}

void regression_case(const Rows &a, View op, View f, double x) {
  const bool refused = f == "overflow.v1";
  const bool expired = f == "expired.v1";
  check(f == "law.v1" ||
        ((refused || expired || f == "limit.v1") && op == "fit.solve"));
  const bool measured =
      op == "fit.measurement" || op == "fit.information" || op == "fit.target";
  const bool trial =
      op == "fit.point" || op == "fit.design" || op == "fit.target";
  auto q = law(trial ? 0. : x, measured);
  if (f == "limit.v1")
    q.controls.maximum_iterations = 1;
  if (expired)
    q.evaluation_deadline = std::chrono::steady_clock::time_point::min();
  if (op == "fit.solve")
    a.tag("expired", expired);
  if (!trial) {
    a.tag("iteration_budget", q.controls.maximum_iterations);
    a.value("time_budget", seconds, "s");
    a.tag("workers", q.controls.workers);
  }
  if (op == "fit.point") {
    point(a, "point.", q, {x});
    target(a, "objective.", q, {x});
  } else if (op == "fit.target") {
    q.priors = {{{0}, {0.}, {.25}}};
    target(a, "target.", q, {x, .25, 0, -.5});
  } else if (op == "fit.design")
    design(a, q, x);
  else if (op == "fit.sequence") {
    const auto results = fit_sequence(q, {{x}, {-.5}}, iterations, seconds);
    a.tag("fits", results.size());
    for (size_t i = 0; i < results.size(); ++i)
      endpoint(a, "fit." + to_string(i) + ".", q, results[i]);
  } else if (op == "fit.screen" || op == "fit.global")
    search(a, q, op == "fit.screen");
  else if (op == "fit.minimax")
    minimax(a, q);
  else if (op == "fit.pareto")
    frontier(a, q);
  else if (op == "fit.loss") {
    for (auto loss : {LossKind::Huber, LossKind::SoftLOne, LossKind::Cauchy,
                      LossKind::Arctan}) {
      q.controls.loss = {loss, .05};
      auto k = "loss." + to_string(int(loss)) + ".";
      target(a, k + "initial.", q, {x});
      endpoint(a, k, q, fit(q));
    }
  } else {
    check(op == "fit.solve" || op == "fit.measurement" || op == "fit.prior" ||
          op == "fit.covariance" || op == "fit.information" ||
          op == "fit.profile" || op == "fit.bootstrap");
    if (refused) {
      q.observations[1].observed = std::numeric_limits<double>::max();
      q.observations[1].scale = .5;
    }
    if (op == "fit.bootstrap")
      q.groups = {0, 1, 2};
    if (op == "fit.prior" || op == "fit.information")
      q.priors = {{{0}, {0.}, {.25}}};
    if (op == "fit.measurement")
      point(a, "point.", q, {x, .25, 0, -.5});
    auto r = fit(q);
    endpoint(a, "fit.", q, r);
    if (op == "fit.covariance" || op == "fit.prior")
      covariance(a, r.covariance);
    if (!r.usable)
      return;
    if (op == "fit.information") {
      auto i = conditional_information(r, {0}, {}, {1});
      information(a, "data.", i.data);
      information(a, "tangent.", i.tangent);
      if (i.augmented)
        information(a, "augmented.", *i.augmented);
      if (i.augmented_tangent)
        information(a, "augmented_tangent.", *i.augmented_tangent);
    } else if (op == "fit.profile")
      profile(a, q, r);
    else if (op == "fit.bootstrap")
      bootstrap(a, q, r);
  }
}

// As for eq: fixture TAB sha256(op NUL fixture NUL bytes) TAB hex(bytes).
// One big-endian binary64 per case: tied/dense/bracket.v1 optimizer u,
// activity.v1 y, addition.v1 mol, capped.v1 mol/mol,
// law/overflow/expired/limit.v1 A (trial or declared start), otherwise
// temperature in K.
void evaluate(const Rows &a, View op, View data) {
  auto f = take_field(data);
  auto digest = take_field(data);
  auto hex = take_last_field(data);
  const double x = decode_f64(hex);
  oracle_eq::payload(op, f, digest, hex);
  if (op == "fit.chart" || op == "fit.hold") {
    check(f == "tied.v1" ||
          (op == "fit.hold" ? f == "bracket.v1" : f == "dense.v1"));
    chart(a, f, op == "fit.hold", x);
  } else if (op == "fit.residual" || op == "fit.check_error") {
    check(f == "activity.v1");
    residuals(a, op, x);
  } else if (op == "fit.checks") {
    check(f == "density.v1");
    checks(a, x);
  } else if (op == "fit.countercurrent") {
    check(f == "lle.v1");
    liquids(a, op, x);
  } else if (op == "fit.predict" || op == "fit.actions" || op == "fit.inputs" ||
             op == "fit.project") {
    if ((op == "fit.predict" || op == "fit.actions") &&
        (f == "addition.v1" || f == "capped.v1"))
      addition_case(a, op, f == "capped.v1", x);
    else if ((op == "fit.predict" || op == "fit.actions") &&
             f == "stability.v1")
      liquids(a, op, x);
    else
      paired(a, op, f, x);
  } else
    regression_case(a, op, f, x);
}
} // namespace oracle_fit

inline bool dispatch_fit(std::string_view id, std::string_view op,
                         std::string_view data, std::size_t &count) {
  if (op.substr(0, 4) != "fit.")
    return false;
  try {
    oracle_fit::evaluate({{{id, count}}}, op, data);
  } catch (const std::exception &e) {
    throw std::invalid_argument(std::string(id) + ": " + e.what());
  }
  return true;
}
