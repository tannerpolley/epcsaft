#include "properties/helmholtz_model.hpp"
#include "pcsaft_superancillary_table.hpp"

#include "core/convergence.hpp"
#include "core/numerical_policy.hpp"
#include "core/physical_constants.hpp"
#include "core/trace.hpp"
#include "core/x87_precision.hpp"
#include "properties/helmholtz_tape.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstddef>
#include <iterator>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <stdexcept>
#include <sstream>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

namespace epcsaft {
void density_conditioning(core::Convergence& record, double density, double derivative, bool final, const char* point_kind) {
    core::NumericalRank rank{"scalar_density", 1, std::isfinite(derivative) && derivative != 0.0 ? 1u : 0u, 0};
    core::ConditioningObservation observation{"density_closure", "", "scalar", "inverse_derivative", "", point_kind};
    observation.available = rank.rank == 1;
    observation.condition = observation.available ? 1.0 : INFINITY;
    observation.cause = observation.available ? "" : std::isfinite(derivative) ? "rank_deficient" : "nonfinite_inverse";
    if (observation.available && record.floor)
        observation.error = (record.residual + *record.floor) / std::abs(derivative) / density + std::numeric_limits<double>::epsilon();
    observation.criterion = policy::DENSITY_ANCHOR_REGULARITY.name;
    observation.criterion_value = final ? policy::DENSITY_ANCHOR_REGULARITY.value : NAN;
    observation.iteration = record.iterations;
    observe_conditioning(rank, std::move(observation));
    if (rank.first_conditioning_warning) rank.first_conditioning_warning->coordinates = {density};
    record.rank = std::make_shared<core::NumericalRank>(std::move(rank));
}


namespace {

// 2 - phi: the golden-section interior fraction, a mathematical constant.
constexpr double GOLDEN_SECTION = 0.3819660112501051;

struct PressurePoint final {
    double residual;
    double pressure;
    double slope;
    double gradient_floor;
    double curvature = 0.0;
};

struct Sample final {
    double density;
    PressurePoint point;
    std::vector<double> sites;  // volume coefficients for a neighbour's site-solve start
    bool normal_conversion;
};

Sample curvature_sample(double density, double temperature, double pressure, const Taylor<3>& energy,
                        double floor, std::vector<double> sites = {}, bool check_normal = false) {
    const double rt = GAS_CONSTANT_J_PER_MOL_K * temperature, scale = density * rt, squared = density * density;
    const double calculated = rt * (density - energy.c[1]), avv = 2.0 * energy.c[2], avvv = 6.0 * energy.c[3];
    const double fourth = squared * squared, cubed = squared * density, u = avv / squared, one_plus_u = 1.0 + u;
    const double v = avvv / fourth, twice_avv = 2.0 * avv, w = twice_avv / cubed, v_plus_w = v + w;
    const double slope = rt * one_plus_u, curvature = -rt * v_plus_w;
    const std::array conversion{temperature, density, rt, energy.c[2], energy.c[3], avv, avvv, squared, fourth, cubed,
                                u, one_plus_u, v, twice_avv, w, v_plus_w, slope, curvature};
    return {density, {calculated / scale - pressure / scale, calculated, slope, floor, curvature}, std::move(sites),
            check_normal && std::all_of(conversion.begin(), conversion.end(), [](double value) { return std::isnormal(value); })};
}

// Request-local enumeration state for a sampled contradiction or a marginal fold.
struct ScanPoint final { double density; PressurePoint point; bool linked; };

// ALG-DENSITY: the nearest unstable sample on each side suffices for any candidate. An unstable anchor lies inside
// the loop, so it blocks only the side opposite a named branch.
struct AnchorWitness final {
    double density;
    DensityBranch branch;
    double below = 0.0, above = std::numeric_limits<double>::infinity();
    void retain(double rho, double slope) {
        if (!std::isfinite(slope) || !(slope < 0.0)) return;
        if (rho < density || (rho == density && branch != DensityBranch::Vapor)) below = std::max(below, rho);
        if (rho > density || (rho == density && branch != DensityBranch::Liquid)) above = std::min(above, rho);
    }
    std::optional<double> between(double candidate) const {
        if (candidate <= below) return below;
        if (candidate >= above) return above;
        return std::nullopt;
    }
};

struct AnchorDisconnected final : core::ConvergenceFailure {
    using core::ConvergenceFailure::ConvergenceFailure;
};

struct DensityPartition final {
    static constexpr auto cap = policy::DENSITY_BRACKET_INTERVALS.value * policy::DENSITY_MAX_ITERATIONS.value;
    double lower, upper;
    std::string cause;
    std::map<double, PressurePoint> samples;
    std::size_t evaluations = 0, intervals = 0, stable = 0;
    bool active = false, marginal_fold = false;
    void consume_evaluation(std::size_t& total) {
        if (evaluations == cap) throw std::runtime_error("enumeration evaluation cap exhausted");
        ++evaluations;
        ++total;
    }
    DensityStructureError refused(const std::string& cause_now, const std::optional<core::Convergence>& first, bool unresolved_extremum = false) const {
        return DensityStructureError("could not resolve the density structure; " + cause + "; enumeration interval=[" + core::optional_number(lower) + "," + core::optional_number(upper)
            + "] mol/m3; cells=" + std::to_string(intervals) + "; stable=" + std::to_string(stable)
            + "; evaluations=" + std::to_string(evaluations) + "; unresolved: " + cause_now, first, unresolved_extremum);
    }

};

// P(rho) at fixed T and amounts: the shared residual Helmholtz templates as a Taylor series in volume
// at the tape's PressureSlope chart (unit total amount), P = RT (rho - A_V), dP/drho = RT (1 + A_VV/rho^2)
// and d2P/drho2 = -RT (A_VVV/rho^4 + 2 A_VV/rho^3). Only density-dependent arithmetic carries the series;
// temperature and composition terms stay double. The solved site fractions enter with their implicit volume
// coefficients from the factorized mass action, so the series is the stationary association potential's.
// It reads no tape and takes no lock.
template <typename Base = double, bool Composition = false>
class PressureSeries final {
public:
    PressureSeries(const HelmholtzModel& model, Base temperature, const std::vector<Base>& amounts)
        : model_(model), parameters_([&]() -> decltype(auto) {
            if constexpr (std::is_same_v<Base, double>) return model.parameters();
            else return detail::make_tape_parameters<Base>(model.parameters(), {}, {});
        }()), temperature_(temperature), amounts_((std::is_same_v<Base, double> && !Composition) ? std::vector<Base>{} : amounts) {
        for (Base amount : amounts) total_ += amount;
        for (Base amount : amounts) composition_.push_back(amount / total_);
        auto geometry = detail::admitted_segment_geometry(temperature, parameters_);
        sigma_ = std::move(geometry.sigma);
        diameter_ = std::move(geometry.diameter);
        if constexpr (!std::is_same_v<Base, double>) {
            const auto laws = temperature_law_values(temperature_, parameters_);
            const auto checked = narrow_values(laws.begin(), laws.end());
            for (const auto& [target, slot, law] : parameters_.temperature_law_slot)
                (void)temperature_law_value(static_cast<double>(temperature_), model.parameters(), checked,
                    static_cast<TemperatureLaw>(target), static_cast<std::size_t>(slot),
                    target <= int(TemperatureLaw::Lij) ? parameters_.component_count() : parameters_.site_component.size());
        }
        if constexpr (std::is_same_v<Base, double> && !Composition) if (!parameters_.ideal_gas) {
            const auto packing = composition_moments(composition_, parameters_, diameter_);
            moments_ = {packing, dispersion_coefficients(packing[0]), composition_moments(temperature_, composition_, parameters_, sigma_)};
        }
        if (!core::AssociationObservations::current()) observations_.emplace();
    }
    mutable std::optional<DensityPartition> partition;
    mutable std::optional<AnchorWitness> anchor_witness;
    void retain_anchor_sample(double density, const PressurePoint& point) const {
        if (anchor_witness) anchor_witness->retain(density, point.slope);
    }
    mutable std::string permittivity_refusal;
    mutable std::optional<core::Convergence> first_numerical_failure;
    mutable std::vector<core::NumericalRank> rank_records;
    mutable std::optional<core::Convergence> refinement;  // wider site refinement: converged or stagnated at the floor
    std::optional<core::AssociationObservations> observations_;
    const policy::SolverOptions& solver_options() const { return model_.solver_options(); }
    const HelmholtzModel& model() const { return model_; }
    bool uses_site_start() const { return !model_.association_plan().one_partner_per_site; }
    bool thermal_chart_resolved(Base density) const {
        const auto zeta = packing_moments(density, composition_, parameters_, diameter_, held_packing());
        const Base cube = zeta[2] * zeta[2] * zeta[2], volume = 1.0 / density;
        // The finite-density hard-sphere expression loses relative coefficients in subnormal cubes.
        return cube >= std::numeric_limits<Base>::min() && wide_math::isfinite(volume * volume);
    }


    // Coefficients of A_res/(RT) in t at V = 1/density + t, and the association gradient floor. `start` begins the
    // site solve from a neighbouring solution; `sites` receives the site fractions' coefficients in t (N per site).
    template <std::size_t N, bool Thermal = false>
    Taylor<N, Base> residual(Base density, Base& floor, const std::vector<double>* start = nullptr,
                       std::vector<Base>* sites_out = nullptr, const std::vector<Base>& direction = {}, Base temperature_direction = 0.0,
                       const AssociationJacobian* prepared = nullptr,
                       const AssociationAction* accepted = nullptr) const try {
        using Series = Taylor<N, Base>;
        core::CalculationWork::energy_evaluation();
        core::Scope entry("pressure_series_residual"), scope("evaluate");
        entry.probe("requested_order", static_cast<double>(N - 1));
        const Base volume = 1.0 / density, rho0 = total_ / volume;
        Series v(volume);
        v.c[1] = direction.empty() ? Base(1) : direction[0];
        const auto path = [&] {
            if constexpr (std::is_same_v<Base, double> && !Composition) return std::pair<Base, const std::vector<Base>&>(total_, composition_);
            else {
                Series total(0); std::vector<Series> composition;
                for (std::size_t i = 0; i < amounts_.size(); ++i) {
                    composition.emplace_back(amounts_[i]);
                    if (!direction.empty()) composition.back().c[1] = direction[i + 1];
                    total += composition.back();
                }
                for (auto& x : composition) x = x / total;
                return std::make_pair(total, composition);
            }
        }();
        const auto& [total, composition] = path;
        const Series rho = total / v;
        if (const auto* packing = held_packing()) (void)packing_fraction_from_geometry(rho0, (*packing)[3]);  // before any density term
        else (void)packing_fraction_from_geometry(rho0, composition_, parameters_, diameter_);
        floor = 0.0;
        const std::vector<Series> empty_sites;
        const auto* series = &empty_sites;
        std::pair<std::vector<Series>, std::vector<Series>> products;
        if (!parameters_.site_component.empty()) {
            // Per-thread scratch: the closure evaluates in a tight loop, so its small buffers are reused.
            static thread_local std::vector<Series> delta, site_series, residuals;
            static thread_local std::vector<double> strength;
            static thread_local Eigen::VectorXd rows, coefficient, cross, unit;
            strength.clear(); residuals.clear();
            if constexpr (std::is_same_v<Base, double> && !Composition)
                delta = association_delta(temperature_, rho, composition_, parameters_, sigma_, diameter_, held_packing());
            else delta = association_delta(Series(temperature_), rho, composition, parameters_,
                std::vector<Series>(sigma_.begin(), sigma_.end()), std::vector<Series>(diameter_.begin(), diameter_.end()));
            for (const auto& d : delta) {
                if constexpr (!std::is_same_v<Base, double>)
                    if (!(d.c[0] >= 0) || !wide_math::isfinite(d.c[0])) throw core::FluidDomainError("invalid extended association strength");
                strength.push_back(static_cast<double>(d.c[0]));
            }
            core::Convergence record;
            std::optional<AssociationAction> action;
            const auto sites = [&]() -> std::vector<double> { try {
                if (prepared) return *start;
                if (strength.empty()) return std::vector<double>{};
                if constexpr (!std::is_same_v<Base, double>) if (!central_sites_.empty()) return narrow_values(central_sites_.begin(), central_sites_.end());
                if (!association_) association_ = std::make_unique<AssociationWorkspace>();
                const auto* seed = uses_site_start() && start != nullptr && start->size() == parameters_.site_component.size() ? start : nullptr;
                if constexpr (std::is_same_v<Base, double>)
                    return solve_site_fractions(temperature_, rho0, composition_, parameters_, sigma_, diameter_, &record, seed, &strength, true, solver_options(), &first_numerical_failure,
                        held_packing(), association_.get(), &action, &model_.association_plan());
                else return solve_site_fractions(static_cast<double>(temperature_), static_cast<double>(rho0),
                    narrow_values(composition_.begin(), composition_.end()), model_.parameters(), narrow_values(sigma_.begin(), sigma_.end()),
                    narrow_values(diameter_.begin(), diameter_.end()), &record, seed, &strength, true, solver_options(), &first_numerical_failure, nullptr, association_.get(), nullptr, &model_.association_plan());
            } catch (const std::exception& error) { core::retain_failure(first_numerical_failure, error, "density association"); throw; }
            }();
            site_series.clear();
            for (double site : sites) site_series.emplace_back(Base(site));
            for (std::size_t a = 0; a < central_sites_.size(); ++a) site_series[a].c[0] = central_sites_[a];
            const bool blocks = !parameters_.site_pathway.empty() || !parameters_.site_correction.empty();
            if (!sites.empty()) {
                auto& factorization = [&]() -> AssociationJacobian& {
                    if constexpr (std::is_same_v<Base, double>) {
                        static thread_local AssociationJacobian scratch;
                        return scratch;
                    } else return central_factorization_;
                }();
                if (!prepared) {
                if constexpr (std::is_same_v<Base, double>)
                    properties::site_factorization(factorization, sites, composition_, parameters_, rho0 * NUMBER_DENSITY_PER_ANGSTROM3, strength, nullptr, association_.get());
                else if (central_sites_.empty()) properties::site_factorization(factorization, sites, narrow_values(composition_.begin(), composition_.end()), model_.parameters(),
                    static_cast<double>(rho0 * NUMBER_DENSITY_PER_ANGSTROM3), strength, nullptr, association_.get());
                }
                const auto& lu = prepared ? *prepared : factorization;
                const auto count = static_cast<Eigen::Index>(sites.size());
                rows.resize(count); cross.resize(count);
                if constexpr (!std::is_same_v<Base, double>) {
                    const auto budget = static_cast<std::size_t>(policy::ASSOCIATION_MAX_ITERATIONS.value);
                    if (central_sites_.empty()) {
                        central_sites_.assign(sites.begin(), sites.end());
                        used_ = record.iterations > budget ? record.iterations - budget : record.iterations;
                    }
                    const auto stop = [&](core::Stop how, const char* cause, Base residual) {
                        refinement.emplace();
                        refinement->residual = static_cast<double>(residual), refinement->stop = how, refinement->cause = cause;
                    };
                    for (std::size_t k = 0; k <= N; ++k) {
                        // Order 0 continues the budget of the site's final attempt.
                        std::size_t used = k == 0 ? used_ : 0;
                        Base normalization = 1.0;
                        for (std::size_t j = 0; direction.empty() && j < k; ++j) normalization *= volume;
                        Base previous = std::numeric_limits<Base>::infinity();
                        for (bool moved = true;;) {
                            residuals = association_residuals(rho, composition, parameters_, site_series, delta);
                            Base norm = 0.0, scale = 1.0;
                            for (Eigen::Index i = 0; i < count; ++i) {
                                const auto site = static_cast<std::size_t>(i);
                                norm = std::max(norm, wide_math::abs(residuals[site].c[k] * normalization));
                                scale = std::max(scale, wide_math::abs(site_series[site].c[k] * normalization / site_series[site].c[0]));
                                rows(i) = static_cast<double>(-residuals[site].c[k]);
                            }
                            entry.probe("association_refinement_residual", {static_cast<double>(k), static_cast<double>(norm), static_cast<double>(scale)}, used);
                            if (norm <= std::numeric_limits<Base>::epsilon() * scale) break;
                            if (!moved || used++ >= budget) {
                                // Where refinement would refuse, a residual within the evaluation's rounding bound that
                                // failed to halve on the last update has stagnated at that floor: accept and name it.
                                if (!(norm > Base(count) * std::numeric_limits<Base>::epsilon() * scale || norm <= previous / 2)) {
                                    stop(core::Stop::converged_to_floor, "stagnated at rounding floor", norm);
                                    break;
                                }
                                throw std::runtime_error(moved ? "extended association residual/implicit-coefficient floor unresolved"
                                                               : "extended association residual cannot be refined");
                            }
                            previous = norm;
                            coefficient = lu.solve(rows);
                            moved = false;
                            for (Eigen::Index i = 0; i < count; ++i) {
                                auto& x = site_series[static_cast<std::size_t>(i)].c[k];
                                const Base next = x + Base(coefficient(i));
                                if (!wide_math::isfinite(next) || (k == 0 && !(next > 0.0 && next <= 1.0)))
                                    throw std::runtime_error("extended association site domain");
                                moved = moved || next != x; x = next;
                            }
                        }
                    }
                    if (!refinement) stop(core::Stop::converged, "converged", 0);
                } else {
                // Order k of F(V(t), X(t)) = 0 is F_X X_k + (the residual with X_k = 0): one solve per order. Declared
                // pathway blocks are not stationary in X, so their order-N energy coefficient needs X_N too.
                for (std::size_t k = 1; k < N + (blocks ? 1 : 0); ++k) {
                    residuals = association_residuals(rho, composition, parameters_, site_series, delta);
                    for (Eigen::Index s = 0; s < count; ++s) rows(s) = -residuals[static_cast<std::size_t>(s)].c[k];
                    const auto* association = accepted ? accepted : (action ? &*action : nullptr);
                    coefficient.resize(count);
                    if (k != 1 || !association || !association->tangent([&](std::size_t s) { return rows(s); },
                        [&](std::size_t s, double dx) { coefficient(s) = dx; })) coefficient = lu.solve(rows);
                    for (Eigen::Index s = 0; s < count; ++s) site_series[static_cast<std::size_t>(s)].c[k] = coefficient(s);
                    if (k > 1 || prepared || blocks) continue;
                    for (Eigen::Index s = 0; s < count; ++s) {
                        const auto site = static_cast<std::size_t>(s);
                        cross(s) = -total_ * composition_[static_cast<std::size_t>(parameters_.site_component[site])]
                            * parameters_.site_multiplicity[site] / sites[site] * residuals[site].c[1];
                    }
                    unit = lu.solve(Eigen::VectorXd::Ones(count));
                    floor = wide_math::abs(cross.dot(unit)) * std::max(record.residual, record.floor.value_or(0.0));
                }
                }
                if (!std::is_same_v<Base, double> || (blocks && !prepared)) {
                    // Coupled achieved site defects J0 e_k = -r_k - sum_{l=1}^k J_l e_{k-l}.
                    residuals = association_residuals(rho, composition, parameters_, site_series, delta);
                    const auto bonded = bonded_densities(composition, parameters_, site_series, delta);
                    std::vector<Series> error(sites.size()), jac(sites.size() * sites.size());
                    for (std::size_t a = 0; a < sites.size(); ++a) for (std::size_t b = 0; b < sites.size(); ++b) {
                        jac[a * sites.size() + b] = site_series[a] * rho * Base(NUMBER_DENSITY_PER_ANGSTROM3)
                            * composition[parameters_.site_component[b]] * Base(parameters_.site_multiplicity[b]) * delta[a * sites.size() + b];
                        if (a == b) jac[a * sites.size() + b] += Series(1) + rho * Base(NUMBER_DENSITY_PER_ANGSTROM3) * bonded[a];
                    }
                    for (std::size_t k = 0; k <= N; ++k) {
                        for (std::size_t a = 0; a < sites.size(); ++a) {
                            Base r = residuals[a].c[k];
                            for (std::size_t l = 1; l <= k; ++l) for (std::size_t b = 0; b < sites.size(); ++b)
                                r += jac[a * sites.size() + b].c[l] * error[b].c[k - l];
                            rows(static_cast<Eigen::Index>(a)) = static_cast<double>(-r);
                        }
                        coefficient = lu.solve(rows);
                        for (Eigen::Index i = 0; i < count; ++i) error[static_cast<std::size_t>(i)].c[k] = Base(coefficient(i));
                        Base defect = 0;
                        for (std::size_t a = 0; a < sites.size(); ++a) {
                            Base r = residuals[a].c[k];
                            for (std::size_t l = 0; l <= k; ++l) for (std::size_t b = 0; b < sites.size(); ++b)
                                r += jac[a * sites.size() + b].c[l] * error[b].c[k - l];
                            defect = std::max(defect, wide_math::abs(r));
                        }
                        entry.probe("association_linear_defect", {double(k), double(defect)});
                    }
                    // Signed energy site gradient g = -beta b + N h of declared blocks; b alone otherwise (its sign is immaterial).
                    using Fraction = std::decay_t<decltype(composition.front())>;
                    const auto gradient = blocks ? association_site_gradient(Series(total), rho, composition, parameters_, site_series, delta,
                        parameters_.pathway_weight.empty() ? std::array<Fraction, 2>{} : pathway_weights(Fraction(temperature_), composition, parameters_))
                        : std::vector<Series>{};
                    for (std::size_t a = 0; a < sites.size(); ++a) {
                        if constexpr (!std::is_same_v<Base, double>) central_sites_[a] = site_series[a].c[0];
                        const auto b = blocks ? gradient[a] : total * composition[parameters_.site_component[a]] * Base(parameters_.site_multiplicity[a]) * residuals[a] / site_series[a];
                        floor += wide_math::abs(b.c[1] * error[a].c[0]) + wide_math::abs(b.c[0] * error[a].c[1]);
                    }
                }
            }
            products = association_products(rho, composition, parameters_, site_series, delta);
            series = &site_series;
        }
        const auto& site_series = *series;
        const auto result = [&] {
            if constexpr (Thermal) {
                // The pure nonassociating thermal request differentiates geometry and pair laws too.
                Series temperature(temperature_); temperature.c[1] = temperature_direction;
                const std::vector<Series> x(composition_.begin(), composition_.end());
                const auto sigma = segment_sigma(temperature, parameters_);
                const auto diameter = segment_diameter(temperature, parameters_, sigma);
                const auto electro = detail::supported_electrostatics(temperature, rho, x, composition_, parameters_, &sigma);
                return extensive_residual_helmholtz(total, residual_helmholtz(temperature, rho, x, parameters_, sigma,
                    diameter, site_series, products), electro.first.screening, electro.second, parameters_);
            } else {
                const auto electrostatics = [&] {
                    if constexpr (std::is_same_v<Base, double> && !Composition) return detail::supported_electrostatics(temperature_, rho, composition_, composition_, parameters_, &sigma_);
                    else return detail::supported_electrostatics(Series(temperature_), rho, composition, narrow_values(composition_.begin(), composition_.end()), parameters_);
                }();
                const auto terms = [&] {
                    if constexpr (std::is_same_v<Base, double> && !Composition) return residual_helmholtz(temperature_, rho,
                        composition_, parameters_, sigma_, diameter_, site_series, products, &moments_);
                    else return residual_helmholtz(Series(temperature_), rho, composition, parameters_,
                        std::vector<Series>(sigma_.begin(), sigma_.end()), std::vector<Series>(diameter_.begin(), diameter_.end()),
                        site_series, products);
                }();
                return extensive_residual_helmholtz(total, terms, electrostatics.first.screening, electrostatics.second,
                    parameters_);
            }
        }();
        if (sites_out != nullptr) {
            sites_out->clear();
            for (const auto& x : site_series) sites_out->insert(sites_out->end(), x.c.begin(), x.c.begin() + N);
        }
        return result;
    } catch (const BulkPermittivityDomainError& error) {
        if (permittivity_refusal.empty()) permittivity_refusal = error.what();
        core::retain_failure(first_numerical_failure, error, "density series");
        throw;
    }

    const std::vector<Base>& diameter() const { return diameter_; }
    const std::vector<Base>& sigma() const { return sigma_; }

private:
    // The packing moments prepared once per isotherm, when this series holds them.
    const std::array<Base, 4>* held_packing() const {
        if constexpr (std::is_same_v<Base, double> && !Composition) if (!parameters_.ideal_gas) return &moments_.packing;
        return nullptr;
    }
    const HelmholtzModel& model_;
    std::conditional_t<std::is_same_v<Base, double>, const Parameters&, ParameterRecord<Base>> parameters_;
    IsothermMoments<Base> moments_;
    Base temperature_, total_ = 0.0;
    mutable std::vector<Base> central_sites_;
    mutable std::conditional_t<std::is_same_v<Base, double>, std::monostate, AssociationJacobian> central_factorization_;
    mutable std::unique_ptr<AssociationWorkspace> association_;
    mutable std::size_t used_ = 0;
    std::vector<Base> composition_, sigma_, diameter_, amounts_;
};

// EqID: one_component_two_density
// Euler homogeneity supplies every amount derivative from the six independent T/V entries.
template <typename Base>
void project_pure(HelmholtzDerivativeValues<Base>& d, Base volume, Base amount,
                  std::size_t width, const std::array<Base, 6>& c) {
    d.value = c[0];
    d.gradient.assign(width, 0.0); d.hessian.assign(width * width, 0.0);
    d.gradient[0] = c[1]; d.gradient[1] = c[2];
    d.gradient[2] = (d.value - volume * c[2]) / amount;
    d.hessian[0] = c[3]; d.hessian[1] = d.hessian[width] = c[4];
    d.volume_second_derivative = d.hessian[width + 1] = c[5];
    d.hessian[2] = d.hessian[2 * width] = (c[1] - volume * c[4]) / amount;
    d.hessian[width + 2] = d.hessian[2 * width + 1] = -volume * c[5] / amount;
    d.hessian[2 * width + 2] = volume * volume * c[5] / (amount * amount);
}

PressurePoint at_density(const PressureSeries<>& series, double temperature, double pressure,
                         const std::vector<double>& composition, double density,
                         std::size_t& evaluations, DerivativeOrder order) {
    auto* partition = series.partition ? &*series.partition : nullptr;
    if (partition) if (const auto at = partition->samples.find(density); at != partition->samples.end()) return at->second;
    if (partition && partition->active) {
        partition->consume_evaluation(evaluations);
        double floor = 0.0;
        const auto energy = series.residual<3>(density, floor);
        const auto point = curvature_sample(density, temperature, pressure, energy, floor).point;
        series.retain_anchor_sample(density, point);
        if (!all_finite(energy.c) || !std::isfinite(point.residual) || !std::isfinite(point.slope)
            || !std::isfinite(point.curvature) || !std::isfinite(floor))
            throw std::runtime_error("nonfinite enumeration sample");
        partition->samples.emplace(density, point);
        return point;
    }
    ++evaluations;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * temperature;
    const double scale = density * GAS_CONSTANT_J_PER_MOL_K * temperature;  // z - P/(rho R T), as recorded
    if (order == DerivativeOrder::PressureSlope) {
        double floor = 0.0;
        const auto energy = series.residual<2>(density, floor);
        if (!all_finite(energy.c))
            throw std::runtime_error("nonfinite density derivatives");
        const double calculated = rt * (density - energy.c[1]);
        const PressurePoint point{calculated / scale - pressure / scale, calculated,
                rt * (1.0 + 2.0 * energy.c[2] / (density * density)), floor};
        series.retain_anchor_sample(density, point);
        return point;
    }
    const auto derivatives = series.model().evaluate(temperature, 1.0 / density, composition, order);
    if (!all_finite(derivatives.gradient) || !all_finite(derivatives.hessian))
        throw std::runtime_error("nonfinite density derivatives");
    const double calculated = rt * (density - derivatives.gradient[1]);
    return {calculated / scale - pressure / scale, calculated, 0.0, derivatives.gradient_floor};
}

double residual_derivative(
    const PressurePoint& point, double density, double pressure, double temperature
) {
    return (point.slope * density - (point.pressure - pressure))
        / (density * density * GAS_CONSTANT_J_PER_MOL_K * temperature);
}

int crossing_sign(const PressurePoint& point, double tolerance) {
    if (std::abs(point.residual) <= tolerance) return 0;
    return point.residual > 0.0 ? 1 : -1;
}

// A local arithmetic allowance for deciding when to inspect a fold.
double pressure_roundoff(const PressurePoint& point, double pressure) {
    return policy::DENSITY_STRUCTURE_ROUNDOFF.value * (std::abs(point.pressure) + pressure);
}

bool bracket_closed(const PressurePoint& point, double derivative, double width, double tolerance) {
    return point.residual == 0.0 || (crossing_sign(point, tolerance) == 0 && std::isfinite(derivative)
        && derivative != 0.0 && width * std::abs(derivative) <= tolerance);
}

// Safeguarded Newton from the bracket endpoint with smaller absolute pressure error.
// Both endpoint evaluations enclose one crossing in [lower, upper]. The caller
// isolates a mechanically stable interval, or supplies an exact scan-node root.
DensityRoot refine(
    const PressureSeries<>& model, double temperature, double pressure,
    const std::vector<double>& composition, double lower, PressurePoint low,
    double upper, PressurePoint high, core::Scope& parent_scope, std::size_t& evaluations
) {
    const auto maximum = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);
    const double tolerance = model.solver_options().value(policy::density);
    double density = lower;
    PressurePoint point = low;
    core::ResidualHistory history;
    history.push(std::min(std::abs(low.residual), std::abs(high.residual)));
    std::size_t iterations = 0;
    bool closed = false;
    for (;; ++iterations) {
        // A rising sign bracket with no representable interior density is resolved.
        if (low.residual < 0.0 && high.residual > 0.0 && low.slope > 0.0 && high.slope > 0.0
            && std::nextafter(lower, upper) == upper) {
            const bool from_lower = -low.residual < high.residual;
            density = from_lower ? lower : upper;
            point = from_lower ? low : high;
            closed = true;
            break;
        }
        const double width = upper - lower;
        const double low_derivative = residual_derivative(low, lower, pressure, temperature);
        const double high_derivative = residual_derivative(high, upper, pressure, temperature);
        const bool low_closed = bracket_closed(low, low_derivative, width, tolerance);
        const bool high_closed = bracket_closed(high, high_derivative, width, tolerance);
        const int low_sign = crossing_sign(low, tolerance), high_sign = crossing_sign(high, tolerance);
        const bool from_lower = low_closed != high_closed ? low_closed
            : (low_sign == 0) != (high_sign == 0) ? low_sign == 0
            : std::abs(low.pressure - pressure) < std::abs(high.pressure - pressure);
        density = from_lower ? lower : upper;
        point = from_lower ? low : high;
        closed = low_closed || high_closed;
        if (closed || iterations == maximum) break;
        const double derivative = from_lower ? low_derivative : high_derivative;
        const bool zero = (from_lower ? low_sign : high_sign) == 0;
        const double far = from_lower ? upper : lower;
        double candidate = density - point.residual / derivative;
        if (zero) candidate = density + std::copysign(0.25 * tolerance / std::abs(derivative), far - density);
        if (!(candidate > lower && candidate < upper)) candidate = lower + policy::DENSITY_BISECTION_FRACTION.value * (upper - lower);
        if (!(candidate > lower && candidate < upper)) break;
        parent_scope.probe(
            "density_newton_step", {density, point.residual, derivative, candidate},
            static_cast<std::uint32_t>(iterations)
        );
        const auto next = at_density(model, temperature, pressure, composition, candidate,
                                     evaluations, DerivativeOrder::PressureSlope);
        history.push(std::abs(next.residual));
        const int sign = crossing_sign(next, tolerance);
        // Keep the tolerance-zero endpoint and narrow toward it. Inside that
        // band the residual sign does not locate the crossing.
        const bool replace_upper = zero ? from_lower
            : sign == 0 ? !from_lower : sign != low_sign;
        if (replace_upper) { upper = candidate; high = next; }
        else { lower = candidate; low = next; }
    }
    const double derivative = residual_derivative(point, density, pressure, temperature);
    parent_scope.probe("density_root_bracket", {lower, upper, derivative, point.residual});
    core::Convergence record{
        std::abs(point.residual), {model.solver_options().owners[policy::density], model.solver_options().criterion(policy::density)},
        point.gradient_floor / density,
        std::isfinite(derivative) && derivative != 0.0
            ? std::optional<double>(1.0 / std::abs(derivative)) : std::nullopt,
        history.contraction(), iterations + 1, evaluations, core::Stop::stalled
    };
    density_conditioning(record, density, derivative, true, "endpoint");
    record.stop = core::classify(record.residual, *record.criterion, record.floor,
                                 record.contraction, !closed, record.amplification, closed);
    if (!closed && record.stop == core::Stop::converged)
        throw std::runtime_error("density root bracket unresolved within the search budget");
    if (record.stop == core::Stop::nonfinite
        || (!closed && record.stop != core::Stop::converged)) {
        throw core::ConvergenceFailure(record);
    }
    const DensityRoot root{density, point.pressure - pressure, point.slope,
                           std::nullopt, DensityBranch::Unspecified, record};
    parent_scope.probe("density_root", {density, point.residual, point.slope, point.slope > 0.0 ? 1.0 : 0.0},
                       static_cast<std::uint32_t>(iterations));
    return root;
}

struct MarginalFold final { double lower, upper; };

// Once the single mechanical loop is exposed, each cell contains at most one fold.
// Isolate its positive-slope interval before refining one strict pressure crossing.
// Exact scan-node roots belong to scan_roots, not to either adjacent cell.
// Pressure rising through the target between nonpositive end slopes hides a positive slope
// (mean value theorem): bisect toward the crossing until a stable sample splits the cell into
// two fold cells, or fail. An exact stable root at that sample is this cell's one root.
void scan_cell(
    const PressureSeries<>& model, double temperature, double pressure,
    const std::vector<double>& composition, double lower, PressurePoint low,
    double upper, PressurePoint high, core::Scope& scope, std::size_t& evaluations,
    std::vector<DensityRoot>& roots
) {
    if (low.slope <= 0.0 && high.slope <= 0.0) {
        if (!(low.residual < 0.0 && high.residual > 0.0)) return;
        for (std::size_t i = 0;; ++i) {
            const double density = lower + policy::DENSITY_BISECTION_FRACTION.value * (upper - lower);
            if (i == static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value) || !(density > lower && density < upper))
                throw std::runtime_error("density hidden crossing unresolved within the search budget");
            const auto point = at_density(model, temperature, pressure, composition, density,
                                          evaluations, DerivativeOrder::PressureSlope);
            scope.probe("density_hidden_crossing", {density, point.residual, point.slope});
            if (point.slope > 0.0 && point.residual == 0.0)
                roots.push_back(refine(model, temperature, pressure, composition, density, point,
                                       density, point, scope, evaluations));
            if (point.slope > 0.0 && point.residual != 0.0) {
                scan_cell(model, temperature, pressure, composition, lower, low, density, point, scope, evaluations, roots);
                scan_cell(model, temperature, pressure, composition, density, point, upper, high, scope, evaluations, roots);
            }
            if (point.slope > 0.0) return;
            if (point.residual > 0.0) { upper = density; high = point; }
            else { lower = density; low = point; }
        }
    }
    if ((low.slope > 0.0) != (high.slope > 0.0)) {
        const bool stable_left = low.slope > 0.0;
        double a = lower, b = upper;
        PressurePoint pa = low, pb = high;
        // The stable side's pressure runs monotonically from its cell end toward the fold, so a
        // cell end already past the target leaves that side rootless without locating the fold.
        const double margin = model.solver_options().value(policy::density) * GAS_CONSTANT_J_PER_MOL_K * temperature * upper;
        bool bracketed = (stable_left ? low.pressure > pressure + margin : high.pressure < pressure - margin);
        for (std::size_t i = 0; i < static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value)
                 && !bracketed && pa.slope != 0.0 && pb.slope != 0.0; ++i) {
            const double density = a + policy::DENSITY_BISECTION_FRACTION.value * (b - a);
            if (!(density > a && density < b)) break;
            const auto point = at_density(model, temperature, pressure, composition, density,
                                          evaluations, DerivativeOrder::PressureSlope);
            scope.probe("density_spinodal", {density, point.residual, point.slope});
            if ((pa.slope > 0.0) == (point.slope > 0.0)) { a = density; pa = point; }
            else { b = density; pb = point; }
            // P rises across the stable side: a stable point past the target already
            // brackets the unique root; only a rootless side needs the spinodal itself.
            const double closure = model.solver_options().value(policy::density) * density * GAS_CONSTANT_J_PER_MOL_K * temperature;
            bracketed = point.slope > 0.0 && std::abs(point.pressure - pressure) > closure + pressure_roundoff(point, pressure)
                && (stable_left ? low.residual < 0.0 : high.residual > 0.0) && (point.residual > 0.0) == stable_left;
        }
        if (!bracketed && pa.slope != 0.0 && pb.slope != 0.0 && std::nextafter(a, b) < b)
            throw std::runtime_error("density spinodal unresolved within the search budget");
        const bool use_a = pa.slope == 0.0 || (pb.slope != 0.0 && stable_left);
        const double density = use_a ? a : b;
        const auto point = use_a ? pa : pb;
        if (!bracketed && std::abs(point.pressure - pressure) <=
            model.solver_options().value(policy::density) * density * GAS_CONSTANT_J_PER_MOL_K * temperature
                + pressure_roundoff(point, pressure))
            throw MarginalFold{lower, upper};
        if (stable_left) { upper = density; high = point; }
        else { lower = density; low = point; }
    }
    if (low.residual < 0.0 && high.residual > 0.0) {
        scope.probe("density_bracket", {lower, upper, low.residual, high.residual});
        roots.push_back(refine(model, temperature, pressure, composition, lower, low,
            upper, high, scope, evaluations));
    }
}


void search_slope(
    const PressureSeries<>& model, double temperature, double pressure,
    const std::vector<double>& composition, std::vector<ScanPoint>& points,
    core::Scope& scope, std::size_t& evaluations,
    const std::function<PressurePoint(double)>& evaluate = {},
    const std::function<void(double, double, const std::string&)>& unresolved = {}
) {
    std::size_t lowest = 0;
    for (std::size_t i = 1; i + 1 < points.size(); ++i) {
        if (points[i].linked && points[i + 1].linked
            && points[i].point.slope <= std::min(points[i - 1].point.slope, points[i + 1].point.slope)
            && (lowest == 0 || points[i].point.slope < points[lowest].point.slope)) lowest = i;
    }
    if (lowest != 0 && points[lowest].point.slope > 0.0) {
        double a = std::log(points[lowest - 1].density), b = std::log(points[lowest + 1].density);
        double x = std::log(points[lowest].density), slope_x = points[lowest].point.slope;
        double slope_a = points[lowest - 1].point.slope, slope_b = points[lowest + 1].point.slope;
        // A positive lower bound for the interpolating quadratic stops this model-based search.
        // It is not a bound on unsampled EOS curvature, even near criticality in log density.
        try {
            for (std::size_t searched = 0;; ++searched) {
                if (!(b - a > std::numeric_limits<double>::epsilon() * (1.0 + std::abs(x))))
                    throw std::runtime_error("density slope search bracket collapsed before resolution");
                const double curvature = 2.0 * (slope_a / ((a - x) * (a - b)) + slope_x / ((x - a) * (x - b))
                                                + slope_b / ((b - a) * (b - x)));
                if (slope_x - 0.5 * std::max(curvature, 0.0) * (b - a) * (b - a) > 0.0) break;
                if (searched == static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value))
                    throw std::runtime_error("density slope minimum unresolved within the search budget");
                const double u = x - a > b - x ? x - GOLDEN_SECTION * (x - a) : x + GOLDEN_SECTION * (b - x);
                const ScanPoint trial{std::exp(u), evaluate ? evaluate(std::exp(u)) : at_density(model, temperature, pressure, composition,
                    std::exp(u), evaluations, DerivativeOrder::PressureSlope), true};
                scope.probe("density_slope_search", {trial.density, trial.point.residual, trial.point.slope});
                if (trial.point.slope < 0.0) {
                    points.insert(std::upper_bound(points.begin(), points.end(), trial,
                        [](const ScanPoint& l, const ScanPoint& r) { return l.density < r.density; }), trial);
                    break;
                }
                if (trial.point.slope < slope_x) {
                    (u < x ? slope_b : slope_a) = slope_x;
                    (u < x ? b : a) = x;
                    x = u;
                    slope_x = trial.point.slope;
                } else {
                    (u < x ? slope_a : slope_b) = trial.point.slope;
                    (u < x ? a : b) = u;
                }
            }
        } catch (const std::exception& error) {
            if (unresolved) unresolved(std::exp(a), std::exp(b), error.what());
            throw;
        }
    }
}

std::vector<DensityRoot> partition_roots(
    const PressureSeries<>& model, double temperature, double pressure, const std::vector<double>& composition,
    const std::vector<ScanPoint>& points, core::Scope& scope, std::size_t& evaluations
) {
    std::vector<DensityRoot> roots;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto& node = points[i];
        if (i != 0 && node.linked)
            scan_cell(model, temperature, pressure, composition, points[i - 1].density,
                      points[i - 1].point, node.density, node.point, scope, evaluations, roots);
        if (node.point.residual == 0.0 && node.point.slope > 0.0)
            roots.push_back(refine(model, temperature, pressure, composition, node.density,
                node.point, node.density, node.point, scope, evaluations));

    }
    const auto negative = [](const auto& node) { return std::isfinite(node.point.slope) && node.point.slope < 0.0; };
    const auto first = std::find_if(points.begin(), points.end(), negative);
    if (first != points.end()) {
        const auto last = std::find_if(points.rbegin(), points.rend(), negative);
        for (auto& root : roots) root.density_loop = {first->density, first->density, last->density};
    }
    return roots;
}

// One crossing per interval of resolved slope sign. Only partition boundaries
// own folds. An in-tolerance pressure sample contributes a zero to a crossing.
struct PartitionEvent final {
    ScanPoint left, right;
    int direction;
    bool marginal = false;
};

template <class Evaluate>
std::array<ScanPoint, 2> isolate_transition(ScanPoint left, ScanPoint right,
    double PressurePoint::*value, const Evaluate& evaluate) {
    const auto same_sign = [value](const ScanPoint& a, const ScanPoint& b) {
        return (a.point.*value > 0.0) == (b.point.*value > 0.0);
    };
    for (std::size_t i = 0; std::nextafter(left.density, right.density) < right.density; ++i) {
        if (i == static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value))
            throw std::runtime_error("density derivative transition unresolved within the search budget");
        const auto mid = evaluate(left.density + policy::DENSITY_BISECTION_FRACTION.value * (right.density - left.density));
        if (mid.point.*value == 0.0) return {mid, mid};
        (same_sign(left, mid) ? left : right) = mid;
    }
    return {left, right};
}

// Retain the exact-slope enclosure. Wider pressure resolves which side of the
// closure criterion the stationary point occupies when the double samples disagree.
bool classify_fold(const PressureSeries<>& model, double temperature, double pressure,
    const std::vector<double>& composition, ScanPoint& left, ScanPoint& right,
    core::Scope& scope, std::size_t& evaluations) {
    const auto& fold = std::abs(left.point.slope) <= std::abs(right.point.slope) ? left : right;
    const double tolerance = model.solver_options().value(policy::density);
    if (!model.model().parameters().site_component.empty()) {
        // Keep extra association solves near the target. Their derivative or
        // domain failures at distant folds can mask a separately bracketed root.
        const double spread = std::abs(left.point.pressure - right.point.pressure);
        const double screen = tolerance * fold.density * GAS_CONSTANT_J_PER_MOL_K * temperature
            + pressure_roundoff(fold.point, pressure) + spread;
        if (std::abs(fold.point.pressure - pressure) > screen) return false;
    }
    [[maybe_unused]] const core::ScopedX87Precision precision;
    using Wide = WiderScalar;
    const PressureSeries<Wide> wider(model.model(), Wide(temperature), {composition.begin(), composition.end()});
    const Wide rho = fold.density, rt = Wide(GAS_CONSTANT_J_PER_MOL_K) * Wide(temperature);
    Wide floor = 0;
    model.partition->consume_evaluation(evaluations);
    const auto energy = wider.residual<2>(rho, floor);
    const Wide calculated = rt * (rho - energy.c[1]), gap = calculated - Wide(pressure);
    const double residual = static_cast<double>(gap / (rho * rt));
    if (!std::isfinite(residual)) throw std::runtime_error("nonfinite fold pressure");
    if (std::abs(residual) <= tolerance) {
        scope.probe("density_marginal_fold", {left.density, right.density, static_cast<double>(gap), fold.point.curvature});
        return true;
    }
    // Keep the original reduced pressure samples when they give the same sign.
    for (auto* end : {&left, &right}) {
        if (crossing_sign(end->point, tolerance) == (residual > 0.0 ? 1 : -1)) continue;
        scope.probe("density_fold_sign_changed", {end->density, end->point.residual, residual});
        end->point.residual = residual;
        end->point.pressure = static_cast<double>(calculated);
    }
    return false;
}

std::vector<DensityRoot> enumerate_roots(
    const PressureSeries<>& model, double temperature, double pressure,
    const std::vector<double>& composition, double lower, double upper,
    std::size_t intervals, core::Scope& scope, std::size_t& evaluations
) {
    auto& part = *model.partition;
    const double local_lower = std::max(lower, part.lower), local_upper = std::min(upper, part.upper);
    const auto negative = [](const auto& sample) { return sample.second.slope < 0.0; };
    const auto structured = std::find_if(part.samples.begin(), part.samples.end(), negative);
    part.active = true;
    const auto evaluate = [&](double rho) {
        const auto point = at_density(model, temperature, pressure, composition, rho,
                                      evaluations, DerivativeOrder::PressureSlope);
        return ScanPoint{rho, point, true};
    };
    const auto tolerance = model.solver_options().value(policy::density);
    auto nodes = properties::log_nodes(std::log(lower), std::log(upper), intervals);
    const auto log_nodes = nodes;
    nodes.front() = lower;
    nodes.back() = upper;
    for (std::size_t i = 1; i < intervals; ++i)
        nodes.push_back(lower + (upper - lower) * (static_cast<double>(i) / intervals));
    if (local_lower < local_upper) {
        auto local = properties::log_nodes(std::log(local_lower), std::log(local_upper), intervals);
        local.front() = local_lower;
        local.back() = local_upper;
        nodes.insert(nodes.end(), local.begin(), local.end());
    }
    for (const auto& [rho, point] : part.samples)
        if (rho > lower && rho < upper) nodes.push_back(rho);
    std::sort(nodes.begin(), nodes.end());
    nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());

    std::vector<PartitionEvent> previous;
    for (bool first = true;; first = false) {
        part.intervals = nodes.size() - 1;
        std::vector<ScanPoint> points;
        points.reserve(nodes.size());
        for (const double rho : nodes) points.push_back(evaluate(rho));
        // A like-sign slope cell may hide a loop. Search from the dense end
        // and split both sides of each extremum bracketed by exact curvature.
        for (std::size_t i = points.size() - 1; i > 0; --i) {
            const auto left = points[i - 1], right = points[i];
            if (left.point.slope * right.point.slope <= 0.0
                || left.point.slope * left.point.curvature >= 0.0
                || right.point.slope * right.point.curvature <= 0.0) continue;
            const auto [a, b] = isolate_transition(left, right, &PressurePoint::curvature, evaluate);
            const auto extreme = left.point.slope * (a.point.slope - b.point.slope) <= 0.0 ? a : b;
            if (extreme.density > left.density && extreme.density < right.density)
                points.insert(points.begin() + static_cast<std::ptrdiff_t>(i), extreme);
        }

        std::vector<PartitionEvent> events;
        auto begin = points.front();
        bool begin_marginal = false;
        const auto crossing = [&](const ScanPoint& end, int direction, bool end_marginal = false) {
            if (begin_marginal || end_marginal) return;
            const int left = direction * crossing_sign(begin.point, tolerance);
            const int right = direction * crossing_sign(end.point, tolerance);
            if ((left < 0 && right > 0) || begin.point.residual == 0.0 || end.point.residual == 0.0)
                events.push_back({begin, end, direction});
        };
        for (std::size_t i = 1; i < points.size(); ++i) {
            const auto& a = points[i - 1];
            const auto& b = points[i];
            if ((a.point.slope > 0.0) == (b.point.slope > 0.0)) continue;
            auto [left, right] = isolate_transition(a, b, &PressurePoint::slope, evaluate);
            const bool marginal = classify_fold(model, temperature, pressure, composition, left, right, scope, evaluations);
            const int direction = a.point.slope > 0.0 ? 1 : -1;
            crossing(left, direction, marginal);
            events.push_back({left, right, -2 * direction, marginal});
            begin = right;
            begin_marginal = marginal;
        }
        crossing(points.back(), points.back().point.slope > 0.0 ? 1 : -1);
        part.stable = std::count_if(events.begin(), events.end(), [](const auto& event) { return event.direction == 1; });
        scope.probe("density_enumeration", {lower, upper, static_cast<double>(points.size() - 1),
            static_cast<double>(part.stable), static_cast<double>(part.evaluations)});
        if (!first && std::equal(events.begin(), events.end(), previous.begin(), previous.end(),
            [](const PartitionEvent& a, const PartitionEvent& b) {
                return a.direction == b.direction && a.marginal == b.marginal && a.left.density <= b.right.density
                    && b.left.density <= a.right.density;
            })) {
            std::vector<DensityRoot> roots;
            for (const auto& [a, b, direction, marginal] : events) {
                if (marginal || std::abs(direction) != 1) continue;
                scope.probe(direction > 0 ? "density_bracket" : "density_descending_bracket",
                    {a.density, b.density, a.point.residual, b.point.residual});
                if (direction < 0) continue;
                auto root = refine(model, temperature, pressure, composition, a.density, a.point,
                                   b.density, b.point, scope, evaluations);
                if (!(root.pressure_density_derivative > 0.0))
                    throw std::runtime_error("enumeration crossing has nonpositive pressure slope");
                roots.push_back(std::move(root));
            }
            // The inherited side label uses the retained structured/local witness,
            // falling back to the original log scan for roots in its complements.
            std::optional<double> witness, scan_witness;
            if (structured != part.samples.end()) witness = structured->first;
            if (local_lower < local_upper) {
                const auto end = part.samples.upper_bound(local_upper);
                const auto local = std::find_if(part.samples.lower_bound(local_lower), end, negative);
                if (local != end && (!witness || local->first < *witness)) witness = local->first;
            }
            if (!witness) {
                for (const double rho : log_nodes) {
                    if (evaluate(std::clamp(rho, lower, upper)).point.slope >= 0.0) continue;
                    scan_witness = rho;
                    break;
                }
            }
            const auto last = std::find_if(part.samples.rbegin(), part.samples.rend(), [&](const auto& sample) {
                return sample.first >= lower && sample.first <= upper && negative(sample);
            });
            const auto first_negative = std::find_if(part.samples.lower_bound(lower), part.samples.upper_bound(upper), negative);
            for (auto& root : roots) {
                root.density_loop.negative_slope_density = witness;
                if (!witness && (root.molar_density < local_lower || root.molar_density > local_upper))
                    root.density_loop.negative_slope_density = scan_witness;
                if (last != part.samples.rend()) {
                    root.density_loop.first_negative_slope_density = first_negative->first;
                    root.density_loop.last_negative_slope_density = last->first;
                }
            }
            part.active = false;
            part.marginal_fold = roots.empty() && std::any_of(events.begin(), events.end(),
                [](const PartitionEvent& event) { return event.marginal; });
            return roots;
        }
        previous = std::move(events);
        nodes.clear();
        for (std::size_t i = 0; i < points.size(); ++i) {
            if (i) {
                const double a = points[i - 1].density, b = points[i].density;
                const double mid = a + policy::DENSITY_BISECTION_FRACTION.value * (b - a);
                if (mid > points[i - 1].density && mid < points[i].density) nodes.push_back(mid);
            }
            nodes.push_back(points[i].density);
        }
        if (nodes.size() == points.size())
            throw std::runtime_error("enumeration mesh reached floating-point adjacency before agreement");
    }
}

// Deterministic log-density grid, then the cells. A loop with positive slopes at both ends
// of its cell is invisible to the cells; with one mechanical loop P_rho has one interior
// minimum, so a positive grid minimum of the slope is bracketed and searched by golden
// section in log density until a negative slope exposes the loop or the quadratic slope model
// estimates its minimum positive; this finite search is not a completeness certificate.
std::vector<DensityRoot> scan_roots(
    const PressureSeries<>& model, double temperature, double pressure,
    const std::vector<double>& composition, double lower, double upper,
    std::size_t intervals, core::Scope& scope, std::size_t& evaluations
) try {
    if (model.partition)
        return enumerate_roots(model, temperature, pressure, composition, lower, upper, intervals, scope, evaluations);
    const double log_lower = std::log(lower), log_upper = std::log(upper);
    std::vector<ScanPoint> points;
    std::string interruptions;
    bool linked = false;
    if (scope.diagnostics_on()) scope.probe("density_scan_input",
        {temperature, pressure, std::exp(log_lower), std::exp(log_upper), static_cast<double>(intervals)});
    auto nodes = properties::log_nodes(log_lower, log_upper, intervals);
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        const double density = nodes[index];
        try {
            points.push_back({density, at_density(model, temperature, pressure, composition,
                density, evaluations, DerivativeOrder::PressureSlope), linked});
        } catch (const std::exception& error) {
            const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error);
            // Who threw, not how it stopped. Enumerating stops silently narrowed this when
            // `classify` gained `stalled`: the scan propagated instead of skipping the point.
            const bool association = failure != nullptr
                && failure->record.criterion && std::string_view(failure->record.criterion->name) == policy::ASSOCIATION_RESIDUAL.name;
            if (scope.diagnostics_on()) scope.probe(association ? "density_scan_skip" : "density_scan_failure",
                {density, static_cast<double>(index), 0.0}, static_cast<std::uint32_t>(index), error.what());
            if (!association && interruptions.empty()) throw;
            interruptions += "node " + std::to_string(index) + " rho "
                + core::optional_number(density) + ": " + error.what() + "\n";
            if (!association)
                throw DensityStructureError("density scan interrupted by association: " + interruptions, model.first_numerical_failure);
            linked = false;
            continue;
        }
        scope.probe("density_scan_point", {density, points.back().point.residual,
            points.back().point.slope, linked ? 1.0 : 0.0}, static_cast<std::uint32_t>(index));
        linked = true;
    }
    if (!interruptions.empty())
        throw DensityStructureError("density scan interrupted by association: " + interruptions, model.first_numerical_failure);
    search_slope(model, temperature, pressure, composition, points, scope, evaluations);
    try {
        return partition_roots(model, temperature, pressure, composition, points, scope, evaluations);
    } catch (const MarginalFold& fold) {
        model.partition = DensityPartition{fold.lower, fold.upper, "located spinodal within residual tolerance", {}};
        return enumerate_roots(model, temperature, pressure, composition, lower, upper, intervals, scope, evaluations);
    }
} catch (const std::exception& error) {
    if (model.partition && dynamic_cast<const DensityStructureError*>(&error) == nullptr) {
        scope.probe("density_enumeration_failure", {}, 0, error.what());
        throw model.partition->refused(error.what(), model.first_numerical_failure);
    }
    throw;
}

// ------------------------------------------------------------- single-loop structure

// P, P_rho and P_rhorho at one density from the third-order series.
// Unresolved structure or an exhausted step budget: the caller scans instead.
struct StructureBroken final {};

// ALG-DENSITY's single mechanical loop, sampled: P_rho has one interior minimum rho_m, so P is concave below rho_m
// (P_rhorho < 0, P_rho falling) and convex above it (P_rhorho > 0, P_rho rising). Each sample is checked against
// that order; a resolved contradiction retains its local partition; both exits throw StructureBroken. Tangents bound P from above on the concave side, from
// below on the convex side.
class Isotherm final {
public:
    Isotherm(const PressureSeries<>& series, double temperature, double pressure, double lower, double upper,
             std::size_t& evaluations, core::Scope& scope, DensityScanCache* scan = nullptr)
        : series_(series), temperature_(temperature), pressure_(pressure), lower_(lower), upper_(upper),
          evaluations_(evaluations), scope_(scope), scan_(scan) {}
    // A broken structure is traced with its cause before the caller scans.
    [[noreturn]] void broken(const char* cause, double density) const {
        scope_.probe("structured_broken", {density}, 0, cause);
        throw StructureBroken{};
    }

    [[noreturn]] void scan_fold(double density) const {
        series_.partition = DensityPartition{lower_, upper_, "pressure extremum within the tolerance", {}};
        for (const auto& sample : samples_) series_.partition->samples.emplace(sample.density, sample.point);
        broken("pressure extremum within the tolerance", density);
    }

    const policy::SolverOptions& solver_options() const { return series_.solver_options(); }
    const Sample& at(double density) {
        if (!(density > lower_ && density < upper_)) broken("outside the domain", density);
        if (samples_.size() == static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value)) broken("sample budget", density);
        if (std::any_of(samples_.begin(), samples_.end(), [&](const Sample& s) { return s.density == density; })) broken("repeated sample", density);
        ++evaluations_;
        double floor = 0.0;
        Taylor<3> energy;
        std::vector<double> sites, start;
        const Sample* nearest = nullptr;
        for (const auto& s : samples_)
            if (!s.sites.empty() && (!nearest || std::abs(std::log(s.density / density)) < std::abs(std::log(nearest->density / density))))
                nearest = &s;
        if (nearest) {  // the nearest sample's site fractions continued along volume, kept inside (0, 1]
            const double dv = 1.0 / density - 1.0 / nearest->density;
            for (std::size_t i = 0; i + 2 < nearest->sites.size(); i += 3) {
                const double x = nearest->sites[i] + dv * (nearest->sites[i + 1] + dv * nearest->sites[i + 2]);
                start.push_back(x > 0.0 && x <= 1.0 ? x : nearest->sites[i]);
            }
        }
        try {
            if (scan_) cached_series(density, energy, floor, start, sites);
            else energy = series_.residual<3>(density, floor, start.empty() ? nullptr : &start, &sites);
        }
        catch (const std::exception& error) { broken(error.what(), density); }
        Sample sample = curvature_sample(density, temperature_, pressure_, energy, floor, std::move(sites), true);
        series_.retain_anchor_sample(density, sample.point);
        if (!std::isfinite(sample.point.residual) || !std::isfinite(sample.point.slope)
            || !std::isfinite(sample.point.curvature) || sample.point.curvature == 0.0 || sample.point.slope == 0.0) broken("degenerate sample", density);
        const auto at = std::upper_bound(samples_.begin(), samples_.end(), density,
                                         [](double d, const Sample& s) { return d < s.density; });
        // Concave samples lie below convex ones; P_rho falls across concave samples and rises across convex ones
        // The spacing filter controls slope inspection; order_failure owns rounding resolution.
        const bool concave = sample.point.curvature < 0.0;
        const auto apart = [&](const Sample& s) { return std::abs(s.density - density) > policy::DENSITY_SLOPE_SEPARATION.value * density; };
        for (auto it = at; it != samples_.end(); ++it)
            if ((concave && it->point.curvature < 0.0 && apart(*it) && !(it->point.slope < sample.point.slope))
                || (!concave && (it->point.curvature < 0.0 || (apart(*it) && !(it->point.slope > sample.point.slope))))) order_failure(sample, *it, density, apart(*it));
        for (auto it = samples_.begin(); it != at; ++it)
            if ((!concave && it->point.curvature > 0.0 && apart(*it) && !(it->point.slope < sample.point.slope))
                || (concave && (it->point.curvature > 0.0 || (apart(*it) && !(it->point.slope > sample.point.slope))))) order_failure(*it, sample, density, apart(*it));
        return *samples_.insert(at, std::move(sample));
    }
    const std::vector<Sample>& samples() const { return samples_; }
    Isotherm empty() const { return {series_, temperature_, pressure_, lower_, upper_, evaluations_, scope_}; }
    double pressure() const { return pressure_; }
    double lower() const { return lower_; }
    double upper() const { return upper_; }
    double temperature() const { return temperature_; }
    // The concave side ends below the lowest convex sample and the convex side starts above the highest concave one.
    double concave_end() const {
        for (const auto& s : samples_) if (s.point.curvature > 0.0) return s.density;
        return upper_;
    }
    double convex_start() const {
        for (auto it = samples_.rbegin(); it != samples_.rend(); ++it) if (it->point.curvature < 0.0) return it->density;
        return lower_;
    }
    // The sample with the most negative P_rho: inside the loop, nearest its slope minimum.
    std::optional<double> witness() const {
        const Sample* best = nullptr;
        for (const auto& s : samples_) if (s.point.slope < 0.0 && (!best || s.point.slope < best->point.slope)) best = &s;
        return best ? std::optional<double>(best->density) : std::nullopt;
    }
    // Extremum over [from, to] of the lower (concave side) or upper (convex side) envelope of the side's tangents:
    // a bound on P there, at a density where the bound is attained.
    std::pair<double, double> envelope(bool concave_side, double from, double to) const {
        std::vector<const Sample*> lines;
        for (const auto& s : samples_) if ((s.point.curvature < 0.0) == concave_side) lines.push_back(&s);
        if (lines.empty()) return {concave_side ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity(), 0.5 * (from + to)};
        const auto value = [&](double rho) {
            double bound = concave_side ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
            for (const auto* s : lines) {
                const double tangent = s->point.pressure + s->point.slope * (rho - s->density);
                bound = concave_side ? std::min(bound, tangent) : std::max(bound, tangent);
            }
            return bound;
        };
        std::vector<double> candidates{from, to};
        for (std::size_t i = 0; i < lines.size(); ++i)
            for (std::size_t j = i + 1; j < lines.size(); ++j) {
                const double ds = lines[i]->point.slope - lines[j]->point.slope;
                if (ds == 0.0) continue;
                const double rho = (lines[j]->point.pressure - lines[i]->point.pressure
                    + lines[i]->point.slope * lines[i]->density - lines[j]->point.slope * lines[j]->density) / ds;
                if (rho > from && rho < to) candidates.push_back(rho);
            }
        std::pair<double, double> best{value(candidates.front()), candidates.front()};
        for (const double rho : candidates) {
            const double v = value(rho);
            if (concave_side ? v > best.first : v < best.first) best = {v, rho};
        }
        return best;
    }

private:
    // Keep map access off the ordinary scan path. A site seed can change the returned series.
    [[gnu::noinline]] void cached_series(double density, Taylor<3>& energy, double& floor,
        const std::vector<double>& start, std::vector<double>& sites) const {
        const bool reusable = series_.observations_ && (start.empty() || !series_.uses_site_start());
        // A positive finite density has one representation.
        const auto hit = reusable ? scan_->nodes.find(density) : scan_->nodes.end();
        if (hit != scan_->nodes.end()) {
            std::tie(energy, floor, sites) = hit->second;
            return;
        }
        energy = series_.residual<3>(density, floor, start.empty() ? nullptr : &start, &sites);
        if (reusable && !series_.first_numerical_failure && all_finite(energy.c) && std::isfinite(floor)) {
            std::vector<core::NumericalRank> ranks;
            series_.observations_->merge(ranks);
            if (ranks.empty()) scan_->nodes.try_emplace(density, energy, floor, sites);
        }
    }

    [[noreturn]] void order_failure(const Sample& a, const Sample& b, double density, bool apart) const {
        const double rt = GAS_CONSTANT_J_PER_MOL_K * temperature_, g = policy::DENSITY_STRUCTURE_ROUNDOFF.value;
        const auto radii = [&](const Sample& s) {
            const double q = std::abs(s.point.slope), c = std::abs(s.point.curvature);
            const double twice_rt = 2.0 * rt, slope_norm = twice_rt + q, sum = rt + q, four_sum = 4.0 * sum;
            const double divided = four_sum / s.density, curvature_norm = c + divided;
            const double eq = g * slope_norm, ec = g * curvature_norm;
            const std::array operands{rt, q, c, twice_rt, slope_norm, sum, four_sum, divided, curvature_norm, eq, ec};
            const bool normal = s.normal_conversion && std::all_of(operands.begin(), operands.end(), [](double value) { return std::isnormal(value); });
            return std::tuple{eq, ec, normal};
        };
        const auto [eq_a, ec_a, normal_a] = radii(a);
        const auto [eq_b, ec_b, normal_b] = radii(b);
        const bool convex_a = a.point.curvature > ec_a, convex_b = b.point.curvature > ec_b;
        const bool concave_a = a.point.curvature < -ec_a, concave_b = b.point.curvature < -ec_b;
        const double reversal = concave_a && concave_b ? b.point.slope - a.point.slope : a.point.slope - b.point.slope;
        const double radius_sum = eq_a + eq_b;
        const bool curvature_order = convex_a && concave_b;
        const bool slope_order = apart && ((concave_a && concave_b) || (convex_a && convex_b))
            && std::isnormal(reversal) && std::isnormal(radius_sum) && reversal > radius_sum;
        if (!(normal_a && normal_b && (curvature_order || slope_order))) broken("curvature or slope order", density);
        scope_.probe("structured_broken", {density}, 0, "curvature or slope order");
        std::ostringstream message;
        message << std::setprecision(17) << "density structure contradiction: " << (curvature_order ? "curvature order" : "slope order")
                << "; T=" << temperature_ << " K; P=" << pressure_ << " Pa; rho_a=" << a.density << "; rho_b=" << b.density
                << " mol/m3; q_a=" << a.point.slope << "; q_b=" << b.point.slope << " Pa m3/mol; c_a=" << a.point.curvature
                << "; c_b=" << b.point.curvature << " Pa m6/mol2; E_q_a=" << eq_a << "; E_q_b=" << eq_b
                << " Pa m3/mol; E_c_a=" << ec_a << "; E_c_b=" << ec_b << " Pa m6/mol2";
        series_.partition = DensityPartition{a.density, b.density, message.str(), {}};
        for (const auto& sample : samples_) series_.partition->samples.emplace(sample.density, sample.point);
        for (const auto& sample : {a, b}) series_.partition->samples.emplace(sample.density, sample.point);
        throw StructureBroken{};
    }

    const PressureSeries<>& series_;
    double temperature_, pressure_, lower_, upper_;
    std::size_t& evaluations_;
    core::Scope& scope_;
    std::vector<Sample> samples_;
    DensityScanCache* scan_;
};

struct SideRoot final {
    bool exists = false;
    std::optional<Sample> lower, upper;  // a bracket of the side's stable root, when found
};

// The next density toward P_t from a sample. On the convex (liquid) side, the root of the local quadratic
// P + P_rho d + P_rhorho d^2 / 2 in the stable form: in Newton's direction and at most twice its length. From
// below, where the stiff liquid isotherm's curvature dominates, Halley's step falls far shorter. Elsewhere
// Halley's step when its curvature term keeps Newton's direction and at most doubles the step, which is when
// (P - P_t) P_rhorho <= P_rho^2, else Newton's: concavity keeps a vapor Newton iterate below its root.
double step_toward(const Isotherm& iso, const Sample& from) {
    const double excess = from.point.pressure - iso.pressure(), slope = from.point.slope;
    const double discriminant = slope * slope - 2.0 * excess * from.point.curvature;
    if (from.point.curvature > 0.0 && slope > 0.0 && discriminant >= 0.0)
        return from.density - 2.0 * excess / (slope + std::sqrt(discriminant));
    return from.density + (excess * from.point.curvature <= slope * slope
        ? -2.0 * excess * slope / (2.0 * slope * slope - excess * from.point.curvature) : -excess / slope);
}

// From one side of a root: the step toward P_t, or once the residual passes a quarter radius past the root (as
// refine), so the next sample brackets it. `past` points from the sample toward the root.
double approach(const Isotherm& iso, const Sample& from, double past) {
    const double derivative = residual_derivative(from.point, from.density, iso.pressure(), iso.temperature());
    if (std::abs(from.point.residual) <= iso.solver_options().value(policy::density) && std::isfinite(derivative) && derivative != 0.0)
        return from.density - from.point.residual / derivative
            + std::copysign(0.25 * iso.solver_options().value(policy::density) / std::abs(derivative), past);
    return step_toward(iso, from);
}

// A new density in (lo, hi): x itself when it lies inside and off every sample, else the interval's midpoint.
double inside(const Isotherm& iso, double x, double lo, double hi) {
    const auto taken = [&](double rho) {
        return std::any_of(iso.samples().begin(), iso.samples().end(), [&](const Sample& s) { return s.density == rho; });
    };
    return x > lo && x < hi && !taken(x) ? x : 0.5 * (lo + hi);
}

// Refine's stop rule on a bracket [lower, upper] of one up-crossing: the sample nearer P_t meets the residual
// tolerance and the bracket is within the tolerance radius. Otherwise the next density: the step toward P_t from that
// sample, or once its residual passes a quarter radius past the root toward the other end; bisection when the
// step leaves the bracket.
std::optional<double> converge(const Isotherm& iso, const Sample& lower, const Sample& upper) {
    const bool from_lower = std::abs(lower.point.pressure - iso.pressure()) < std::abs(upper.point.pressure - iso.pressure());
    const Sample& near = from_lower ? lower : upper;
    const double derivative = residual_derivative(near.point, near.density, iso.pressure(), iso.temperature());
    const double tolerance = iso.solver_options().value(policy::density);
    const bool met = std::abs(near.point.residual) <= tolerance;
    const auto& far = from_lower ? upper : lower;
    if (bracket_closed(near.point, derivative, upper.density - lower.density, tolerance)
        || bracket_closed(far.point, residual_derivative(far.point, far.density, iso.pressure(), iso.temperature()),
                          upper.density - lower.density, tolerance)) return std::nullopt;
    double x = !(near.point.slope > 0.0) ? 0.5 * (lower.density + upper.density)
        : met && std::isfinite(derivative) && derivative != 0.0
        ? near.density - near.point.residual / derivative
            + std::copysign(0.25 * tolerance / std::abs(derivative), from_lower ? 1.0 : -1.0)
        : step_toward(iso, near);
    if (!(x > lower.density && x < upper.density)) x = 0.5 * (lower.density + upper.density);
    return x;
}

// A side whose pressure extremum lies within the residual tolerance of P_t needs branch-local enumeration.
// A deciding sample is checked by its quadratic estimate of that extremum,
// P - P_t - P_rho^2 / (2 P_rhorho) (a loop sample by P - P_t): within the tolerance, the request goes to the scan,
// which applies the rule at its located spinodal. The tolerance in pressure at a density.
double tolerance_pressure(const Isotherm& iso, double density) {
    return iso.solver_options().value(policy::density) * density * GAS_CONSTANT_J_PER_MOL_K * iso.temperature();
}

const Sample& decided(const Isotherm& iso, const Sample& s) {
    const double reach = s.point.pressure - iso.pressure()
        - (s.point.slope > 0.0 ? s.point.slope * s.point.slope / (2.0 * s.point.curvature) : 0.0);
    if (std::abs(reach) <= tolerance_pressure(iso, s.density) + pressure_roundoff(s.point, iso.pressure()))
        iso.scan_fold(s.density);
    return s;
}

// The concave side holds at most one stable root, the up-crossing below its pressure maximum, which is the
// smallest stable root. A sample at or above P_t on this side (concave, or inside the loop) brackets it with a
// rising concave sample below P_t; the side is rootless when the tangent envelope stays below P_t up to its end.
// To establish only whether the root exists, samples go to the envelope's peak; to locate it, steps toward P_t
// climb from below and converge in the bracket.
SideRoot vapor_side(Isotherm& iso, double start, bool locate) {
    for (;;) {
        const auto& samples = iso.samples();
        const Sample* above = nullptr;
        for (const auto& s : samples)
            if (s.point.residual >= 0.0 && (s.point.curvature < 0.0 || s.point.slope < 0.0)) { above = &s; break; }
        const Sample* below = nullptr;
        for (const auto& s : samples)
            if (s.point.residual < 0.0 && s.point.curvature < 0.0 && s.point.slope > 0.0 && (!above || s.density < above->density)) below = &s;
        if (above && above->point.residual == 0.0 && above->point.slope > 0.0) return {true, decided(iso, *above), *above};
        if (above && !locate) return {true, std::nullopt, decided(iso, *above)};
        double x = start;
        if (above && below) {
            const auto next = converge(iso, *below, *above);
            if (!next) return {true, *below, decided(iso, *above)};
            x = *next;
        } else if (above) {
            x = above->point.slope > 0.0 && above->point.curvature < 0.0 ? approach(iso, *above, -1.0) : 0.5 * above->density;
        } else if (below || std::any_of(samples.begin(), samples.end(), [&](const Sample& s) { return s.density <= start; })) {
            const double end = iso.concave_end();
            const auto [bound, peak] = iso.envelope(true, iso.lower(), end);
            if (bound < iso.pressure() - tolerance_pressure(iso, peak)) return {};
            if (!below) x = 0.25 * samples.front().density;
            else x = inside(iso, locate ? std::min(approach(iso, *below, 1.0), peak)
                                        : below->density - below->point.slope / below->point.curvature, below->density, end);
        }
        iso.at(x);
    }
}

// The convex side mirrored: its stable root is the up-crossing above its pressure minimum, the largest stable root.
// Without full location, retain a stable convex bracket as existence evidence, never a published root density.
SideRoot liquid_side(Isotherm& iso, double start, bool locate) {
    for (;;) {
        const auto& samples = iso.samples();
        const Sample* below = nullptr;
        for (auto it = samples.rbegin(); it != samples.rend(); ++it)
            if (it->point.residual <= 0.0 && (it->point.curvature > 0.0 || it->point.slope < 0.0)) { below = &*it; break; }
        const Sample* above = nullptr;
        for (auto it = samples.rbegin(); it != samples.rend(); ++it)
            if (it->point.residual > 0.0 && it->point.curvature > 0.0 && it->point.slope > 0.0 && (!below || it->density > below->density)) above = &*it;
        if (below && below->point.residual == 0.0 && below->point.slope > 0.0) return {true, decided(iso, *below), *below};
        double x = start;
        if (below && above) {
            if (!locate && below->point.slope > 0.0 && below->point.curvature > 0.0)
                return {true, decided(iso, *below), *above};
            const auto next = converge(iso, *below, *above);
            if (!next) return {true, decided(iso, *below), *above};
            x = *next;
        } else if (below) {
            x = below->point.slope > 0.0 && below->point.curvature > 0.0 ? approach(iso, *below, 1.0) : 0.5 * (below->density + iso.upper());
        } else if (above || std::any_of(samples.begin(), samples.end(), [&](const Sample& s) { return s.density >= start; })) {
            const double begin = iso.convex_start();
            const auto [bound, trough] = iso.envelope(false, begin, iso.upper());
            if (bound > iso.pressure() + tolerance_pressure(iso, trough)) return {};
            if (!above) x = 0.5 * (samples.back().density + iso.upper());
            // P_rho grows steeply above the liquid spinodal, so its Newton step creeps: no further than the log midpoint.
            else x = inside(iso, std::max(approach(iso, *above, -1.0), trough), begin, above->density);
        }
        iso.at(x);
    }
}

// A negative slope witnesses the loop. Tangents to P_rho propose a sample, but their positive
// intersection cannot exclude a hidden negative dip under the single-minimum assumption.
void loop_search(Isotherm& iso) {
    while (!iso.witness()) {
        const auto& samples = iso.samples();
        const Sample *a = nullptr, *b = nullptr;
        for (const auto& s : samples) {
            if (s.point.curvature < 0.0) a = &s;
            else if (!b) b = &s;
        }
        if (!a || !b) iso.broken("loop search without both sides", 0.0);
        const double z = (b->point.slope - a->point.slope + a->point.curvature * a->density - b->point.curvature * b->density)
            / (a->point.curvature - b->point.curvature);
        const double bound = a->point.slope + a->point.curvature * (z - a->density);
        if (bound > 0.0) iso.broken("loop absence unresolved", z);
        iso.at(z > a->density && z < b->density ? z : 0.5 * (a->density + b->density));
    }
}

// The scan's witness for a sole root: the first node of scan_roots' log grid with a negative slope. Under the single
// loop those nodes lie between the spinodals, so the first one follows from a binary search over the nodes between
// the highest rising sample below the loop and the lowest loop sample (or the first node above it). Throws
// StructureBroken when no node falls inside the loop: the scan's slope search owns that case.
double grid_witness(Isotherm& iso) {
    const double log_lower = std::log(iso.lower()), log_upper = std::log(iso.upper());
    const auto intervals = static_cast<std::size_t>(policy::DENSITY_BRACKET_INTERVALS.value);
    const auto node = [&](std::size_t index) {
        return std::exp(log_lower + static_cast<double>(index) / intervals * (log_upper - log_lower)); };
    const auto slope_at = [&](double rho) {
        for (const auto& s : iso.samples()) if (s.density == rho) return s.point.slope;
        return iso.at(rho).point.slope;
    };
    const auto loop = std::find_if(iso.samples().begin(), iso.samples().end(), [](const Sample& s) { return s.point.slope < 0.0; });
    if (loop == iso.samples().end()) iso.broken("no sample inside the loop", 0.0);
    const double inside = loop->density;
    double rising = iso.lower();
    for (const auto& s : iso.samples()) if (s.density < inside && s.point.slope > 0.0) rising = s.density;
    std::size_t first = 0, last = 0;  // the nodes in (rising, inside]
    while (first <= intervals && !(node(first) > rising)) ++first;
    last = first;
    while (last <= intervals && node(last) <= inside) ++last;
    // Binary search for the first negative slope among nodes [first, last); `last` (above the lowest loop sample)
    // is the candidate when every one of them is positive.
    std::size_t lo = first, hi = last;
    while (lo < hi) {
        const std::size_t mid = lo + (hi - lo) / 2;
        if (slope_at(node(mid)) < 0.0) hi = mid;
        else lo = mid + 1;
    }
    if (lo > intervals || !(slope_at(node(lo)) < 0.0)) iso.broken("loop between scan nodes", inside);
    return node(lo);
}

// Scale the original close-packing starts to the admitted isotherm.
double structured_start(const Isotherm& iso, double eta) {
    return eta / policy::CLOSE_PACKING_FRACTION.value * iso.upper() / policy::DENSITY_UPPER_FRACTION.value;
}

// Both sides' stable roots or their absence under the single-loop structure, with the loop witness; nullopt
// when a sample breaks the structure. Brackets are kept for the roots a request needs.
struct Structure final {
    SideRoot vapor, liquid;
    std::optional<double> witness;
};

template <bool TrialStart>
std::optional<Structure> structured_roots(Isotherm& iso, DensityBranch branch, bool sibling, double start) {
    try {
        const double ideal = iso.pressure() / (GAS_CONSTANT_J_PER_MOL_K * iso.temperature());
        // Starts by packing fraction: dilute below 0.037, the loop's typical slope minimum near 0.133 and a liquid at 0.38.
        const double vapor_start = std::min(ideal, structured_start(iso, 0.037)), liquid_start = structured_start(iso, 0.38);
        const double loop_start = structured_start(iso, 0.133);
        const bool use_start = TrialStart && !sibling && start > iso.lower() && start < iso.upper();
        Structure result;
        // Unless a sample already lies inside the loop: a loop sample witnesses the loop and, below P_t, the liquid root.
        const auto loop_sample = [&] {
            if (!iso.witness()) iso.at(loop_start);
        };
        // Every request checks the liquid structure first, including vapor requests.
        const bool locate_liquid = branch != DensityBranch::Vapor || sibling;
        result.liquid = liquid_side(iso, use_start && branch == DensityBranch::Liquid ? start : liquid_start, locate_liquid);
        loop_sample();
        const bool locate_vapor = branch != DensityBranch::Liquid || sibling;
        const double vapor = use_start && branch == DensityBranch::Vapor && result.liquid.exists ? start : vapor_start;
        result.vapor = vapor_side(iso, locate_vapor ? vapor
            : std::min(2.0 * ideal, structured_start(iso, 0.037)), locate_vapor);
        if (!result.vapor.exists && result.liquid.exists && !locate_liquid)
            result.liquid = liquid_side(iso, liquid_start, true);
        if (result.vapor.exists && !result.liquid.exists) {
            Isotherm fresh = iso.empty();
            result.vapor = vapor_side(fresh, vapor_start, true);
        }
        if (!result.vapor.exists && !result.liquid.exists) iso.broken("neither side has a root", 0.0);
        if (result.vapor.exists && result.liquid.exists && !(result.vapor.upper->density < result.liquid.lower->density))
            iso.broken("side roots out of order", result.vapor.upper->density);
        if (!(result.vapor.exists && result.liquid.exists)) loop_search(iso);
        result.witness = iso.witness();
        if (result.witness && !(result.vapor.exists && result.liquid.exists)) result.witness = grid_witness(iso);
        return result;
    } catch (const StructureBroken&) {
        return std::nullopt;
    }
}

DensityRoot anchor(
    const PressureSeries<>& model, double temperature, double pressure,
    const std::vector<double>& composition, DensityBranch branch, double lower, double upper,
    double density, std::size_t& evaluations
) try {
    core::Scope anchor_scope("density_anchor");
    const double window = policy::DENSITY_ANCHOR_LOG_WINDOW.value, log_anchor = std::log(density);
    const double local_lower = std::exp(std::max(std::log(lower), log_anchor - window));
    const double local_upper = std::exp(std::min(std::log(upper), log_anchor + window));
    const auto maximum = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);
    Isotherm iso(model, temperature, pressure, lower, upper, evaluations, anchor_scope);
    bool certificate_available = true;
    const auto& witness = model.anchor_witness.emplace(AnchorWitness{density, branch});
    core::ResidualHistory history;
    core::Convergence anchor_record;
    std::size_t iteration = 0;
    for (; iteration < maximum; ++iteration) {
        std::optional<Sample> current;
        if (certificate_available) {
            try { current = iso.at(density); }
            catch (const StructureBroken&) { certificate_available = false; }
        }
        const auto point = current ? current->point
            : at_density(model, temperature, pressure, composition, density,
                         evaluations, DerivativeOrder::PressureSlope);
        history.push(std::abs(point.residual));
        const double derivative = residual_derivative(point, density, pressure, temperature);
        const double candidate = std::isfinite(derivative) && derivative != 0.0
            ? density - point.residual / derivative
            : density;
        anchor_scope.probe("density_newton_step", {density, point.residual, derivative, candidate},
                           static_cast<std::uint32_t>(iteration));
        anchor_record = {
            std::abs(point.residual), {model.solver_options().owners[policy::density], model.solver_options().criterion(policy::density)},
            point.gradient_floor / density,
            std::isfinite(derivative) && derivative != 0.0
                ? std::optional<double>(1.0 / std::abs(derivative)) : std::nullopt,
            history.contraction(), iteration + 1, evaluations, core::Stop::stalled
        };
        if (anchor_record.residual <= anchor_record.criterion->value || derivative == 0 || !std::isfinite(derivative))
            density_conditioning(anchor_record, density, derivative, anchor_record.residual <= anchor_record.criterion->value);
        if (anchor_record.rank) core::retain_rank(model.rank_records, *anchor_record.rank);
        const auto& samples = iso.samples();
        auto bracket = samples.end();
        // A repeated Newton candidate can cycle through several representable densities.
        if (!model.partition && current && anchor_record.residual > anchor_record.criterion->value
            && (iteration + 1 == maximum || std::any_of(samples.begin(), samples.end(),
                [&](const Sample& s) { return s.density == candidate; }))) {
            bracket = std::adjacent_find(samples.begin(), samples.end(), [](const Sample& a, const Sample& b) {
                return a.point.residual < 0.0 && b.point.residual > 0.0 && a.point.slope > 0.0 && b.point.slope > 0.0;
            });
        }
        const bool bracketed = bracket != samples.end();
        if (model.partition || bracketed || (anchor_record.residual <= anchor_record.criterion->value && point.slope > 0.0)) {
            // A positive edge slope certifies the local window only under the single slope minimum.
            // Every unproved case uses the inherited local scan, without restarting Newton.
            const auto certificate = [&]() -> std::optional<DensityRoot> {
                if (model.partition || !current || !std::isfinite(derivative) || derivative == 0.0) return std::nullopt;
                try {
                    Sample low = bracketed ? *bracket : *current;
                    Sample high = bracketed ? *std::next(bracket) : *current;
                    const bool convex = low.point.curvature > 0.0;
                    const Sample edge = iso.at(convex ? local_lower : local_upper);
                    if ((high.point.curvature > 0.0) != convex || (edge.point.curvature > 0.0) != convex
                        || !(edge.point.slope > 0.0)) return std::nullopt;
                    if (!bracketed && point.residual != 0.0) {
                        const double past = point.residual < 0.0 ? 1.0 : -1.0;
                        const double endpoint = candidate + past * 0.25 * anchor_record.criterion->value / std::abs(derivative);
                        if (!(endpoint >= local_lower && endpoint <= local_upper)) return std::nullopt;
                        const Sample q = iso.at(endpoint);
                        if (!(q.point.residual * point.residual < 0.0)) return std::nullopt;
                        (past > 0.0 ? high : low) = q;
                    }
                    return refine(model, temperature, pressure, composition, low.density, low.point, high.density,
                                  high.point, anchor_scope, evaluations);
                } catch (const StructureBroken&) {
                    return std::nullopt;
                }
            };
            std::optional<DensityRoot> selected = certificate();
            if (!selected) {
                auto roots = scan_roots(model, temperature, pressure, composition,
                    local_lower, local_upper,
                    static_cast<std::size_t>(policy::DENSITY_ANCHOR_SCAN_INTERVALS.value),
                    anchor_scope, evaluations);
                roots.erase(std::remove_if(roots.begin(), roots.end(),
                    [](const auto& root) { return !(root.pressure_density_derivative > 0.0); }), roots.end());
                anchor_record.evaluations = evaluations;
                if (roots.size() == 1) selected = roots.front();
            }
            if (!selected) {
                anchor_record.stop = core::Stop::infeasible;
                break;
            }
            auto result = *selected;
            result.branch = branch;
            auto& record = result.convergence;
            record.iterations += iteration + 1;
            record.evaluations = evaluations;
            if (const auto crossing = witness.between(result.molar_density)) {
                anchor_scope.probe("density_anchor_crossed_fold", {witness.density, *crossing, result.molar_density});
                record.stop = core::Stop::infeasible;
                record.cause = "density anchor " + core::optional_number(witness.density)
                    + "; unstable witness " + core::optional_number(*crossing)
                    + "; candidate " + core::optional_number(result.molar_density) + " mol/m3";
                model.partition.reset();
                anchor_scope.finish(record);
                throw AnchorDisconnected(record, model.first_numerical_failure);
            }
            anchor_scope.finish(record);
            return result;
        }
        if (!std::isfinite(derivative) || derivative == 0.0) {
            // classify reports nonfinite for any nonfinite residual, floor, contraction or
            // amplification; a finite record with a dead derivative is singular.
            anchor_record.stop = core::classify(anchor_record.residual, *anchor_record.criterion,
                anchor_record.floor, anchor_record.contraction, false, anchor_record.amplification)
                == core::Stop::nonfinite ? core::Stop::nonfinite : core::Stop::singular;
            break;
        }
        if (!(candidate > local_lower && candidate < local_upper)
            || !std::isfinite(candidate)) {
            anchor_record.stop = core::Stop::left_domain;
            break;
        }
        density = candidate;
    }
    if (iteration == maximum) {
        anchor_record.stop = core::classify(anchor_record.residual, *anchor_record.criterion,
            anchor_record.floor, anchor_record.contraction, true, anchor_record.amplification);
    }
    anchor_record.cause = "density anchor branch " + std::to_string(static_cast<int>(branch))
        + "; anchor " + core::optional_number(std::exp(log_anchor)) + "; window [" + core::optional_number(local_lower)
        + "," + core::optional_number(local_upper) + "] mol/m3";
    anchor_scope.finish(anchor_record);
    throw core::ConvergenceFailure(anchor_record, model.first_numerical_failure);
} catch (const std::exception& error) {
    if (model.partition && dynamic_cast<const DensityStructureError*>(&error) == nullptr) throw model.partition->refused(error.what(), model.first_numerical_failure);
    throw;
}

}  // namespace

std::array<double, 2> properties::density_search_domain(double temperature, double pressure, double cap) {
    // EqID: ideal_gas_density; EqID: density_upper_bound
    return {pressure / (GAS_CONSTANT_J_PER_MOL_K * temperature) * policy::DENSITY_LOWER_FRACTION.value,
            cap * policy::DENSITY_UPPER_FRACTION.value};
}

std::vector<double> properties::log_nodes(double log_lower, double log_upper, std::size_t intervals) {
    std::vector<double> nodes;
    for (std::size_t i = 0; i <= intervals; ++i)
        nodes.push_back(std::exp(log_lower + static_cast<double>(i) / intervals * (log_upper - log_lower)));
    return nodes;
}

DensityDiagnostics HelmholtzModel::density_diagnostics(double temperature, double pressure,
    const std::vector<double>& composition, const DensityDiagnosticRequest& request) const {
    core::Scope scope("density_diagnostics");
    validate_composition(composition);
    const auto positive = [](double value) { return std::isfinite(value) && value > 0.0; };
    if (!positive(temperature) || !positive(pressure) || !positive(request.density_tolerance) || !positive(request.log_tolerance)
        || (request.max_seconds && !positive(*request.max_seconds)) || request.max_evaluations == 0)
        throw std::invalid_argument("invalid density diagnostic inputs or budget");
    DensityDiagnostics result;
    result.solver_options = solver_options();
    result.evaluation_order = request.evaluation_order;
    const PressureSeries<> series(*this, temperature, composition);
    const double coefficient = parameters_.ideal_gas ? 0.0
        : packing_fraction_from_geometry(1.0, composition, parameters_, series.diameter());
    result.geometric_cap = detail::density_upper_bound(coefficient, composition, series.sigma(), parameters_);
    // The default geometric grid is set by the density diagnostic policies.
    auto nodes = request.nodes;
    if (nodes.empty()) for (std::size_t k = 0; k < static_cast<std::size_t>(policy::DENSITY_DIAGNOSTIC_NODES.value); ++k)
        nodes.push_back(std::exp(std::log(policy::DENSITY_DIAGNOSTIC_LOWER.value) + static_cast<double>(k) / (policy::DENSITY_DIAGNOSTIC_NODES.value - 1) * std::log(policy::DENSITY_UPPER_FRACTION.value * result.geometric_cap / policy::DENSITY_DIAGNOSTIC_LOWER.value)));
    if (nodes.size() < 2) throw std::invalid_argument("density diagnostics require at least two declared nodes");
    for (std::size_t i = 0; i < nodes.size(); ++i)
        if (!std::isfinite(nodes[i]) || nodes[i] <= 0.0 || nodes[i] >= result.geometric_cap
            || (i && nodes[i] <= nodes[i - 1])) throw std::invalid_argument("invalid declared density grid");
    if (request.finite_anchor && (!positive(*request.finite_anchor) || *request.finite_anchor >= result.geometric_cap
        || !std::isfinite(request.finite_upper) || request.finite_upper <= *request.finite_anchor))
        throw std::invalid_argument("invalid finite-domain interval");
    if (request.evaluation_order != DerivativeOrder::Gradient && request.evaluation_order != DerivativeOrder::PressureSlope
        && request.evaluation_order != DerivativeOrder::Hessian)
        throw std::invalid_argument("finite-domain evaluation requires Gradient, PressureSlope or Hessian");
    const auto started = std::chrono::steady_clock::now();
    // An exhausted budget ends the scan before the next evaluation; it is never one point's cause.
    auto budget = [&] {
        if (result.evaluations >= request.max_evaluations || (request.max_seconds
            && std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count() >= *request.max_seconds))
            throw std::runtime_error("density diagnostic budget exhausted");
    };
    // The point at rho; a geometric exit, fluid-domain refusal or nonfinite value is its cause.
    auto point_at = [&](double rho, DerivativeOrder order = DerivativeOrder::PressureSlope) {
        if (rho >= result.geometric_cap) throw std::runtime_error("geometric domain exit");
        auto point = at_density(series, temperature, pressure, composition, rho, result.evaluations, order);
        if (!std::isfinite(point.pressure) || !std::isfinite(point.slope) || !std::isfinite(point.gradient_floor))
            throw std::runtime_error("nonfinite density evaluation");
        return point;
    };
    auto evaluate = [&](double rho, DerivativeOrder order = DerivativeOrder::PressureSlope) {
        budget();
        return point_at(rho, order);
    };
    auto row = [&](double rho, const PressurePoint& point, double lo, double hi, bool spinodal) {
        DensityDiagnosticPoint value;
        value.molar_density = rho;
        value.packing_fraction = rho * coefficient;
        value.pressure = point.pressure;
        value.pressure_density_derivative = point.slope;
        value.mechanical_sign = spinodal ? 0 : (point.slope > 0.0) - (point.slope < 0.0);
        value.lower = lo;
        value.upper = hi;
        value.residual = spinodal ? point.slope / (GAS_CONSTANT_J_PER_MOL_K * temperature) : point.pressure - pressure;
        return value;
    };
    auto refine_crossing = [&](double lo, PressurePoint low, double hi, PressurePoint high, bool spinodal) {
        auto value = [&](const PressurePoint& p) { return spinodal ? p.slope : p.pressure - pressure; };
        std::string stop = "bracket_tolerance";
        try {
            while (request.refine && (hi - lo > request.density_tolerance || std::log(hi / lo) > request.log_tolerance)) {
                if (value(low) == 0.0 || value(high) == 0.0) break;
                double rho = lo + 0.5 * (hi - lo);
                if (!(rho > lo && rho < hi))
                    throw std::runtime_error("density diagnostic bracket unresolved at adjacent densities");
                const auto point = evaluate(rho);
                if ((value(point) > 0.0) == (value(low) > 0.0)) { lo = rho; low = point; }
                else { hi = rho; high = point; }
            }
        } catch (const std::exception& error) {
            auto record = row(lo, low, lo, hi, spinodal);
            record.stop = "unresolved_bracket";
            record.cause = error.what();
            result.unresolved.push_back(record);
            throw;
        }
        const bool use_low = std::abs(value(low)) <= std::abs(value(high));
        if (value(use_low ? low : high) == 0.0) stop = "exact_numerical_zero";
        auto record = row(use_low ? lo : hi, use_low ? low : high, lo, hi, spinodal);
        record.stop = stop;
        return record;
    };
    std::vector<ScanPoint> points;
    bool linked = false;
    try {
        for (double rho : nodes) {
            budget();
            try {
                const auto point = point_at(rho);
                auto sample = row(rho, point, rho, rho, false);
                sample.linked = linked;
                result.samples.push_back(sample);
                if (point.pressure == pressure) {
                    sample.stop = "exact_numerical_zero";
                    result.pressure_roots.push_back(sample);
                }
                if (point.slope == 0.0) {
                    auto fold = row(rho, point, rho, rho, true);
                    fold.stop = "exact_numerical_zero";
                    result.spinodals.push_back(fold);
                }
                if (linked && (points.back().point.pressure - pressure) * (point.pressure - pressure) < 0.0)
                    result.declared_brackets.push_back({points.back().density, rho,
                        points.back().point.pressure - pressure, point.pressure - pressure});
                result.declared_crossings = result.declared_brackets.size();
                points.push_back({rho, point, linked});
                linked = true;
            } catch (const std::exception& error) {
                DensityDiagnosticPoint sample;
                sample.molar_density = sample.lower = sample.upper = rho;
                sample.cause = error.what();
                result.samples.push_back(sample);
                linked = false;
            }
        }
        auto crossings = [&](const std::vector<ScanPoint>& cells) {
            for (std::size_t i = 0; i < cells.size(); ++i) {
                const auto& node = cells[i];
                if (node.point.pressure == pressure && std::none_of(result.pressure_roots.begin(),
                    result.pressure_roots.end(), [&](const auto& root) { return root.molar_density == node.density; })) {
                    auto record = row(node.density, node.point, node.density, node.density, false);
                    record.stop = "exact_numerical_zero";
                    result.pressure_roots.push_back(record);
                }
                if (i && node.linked && (cells[i - 1].point.pressure - pressure) * (node.point.pressure - pressure) < 0.0) {
                    const auto& low = cells[i - 1];
                    // A retained sign bracket or exact numerical zero owns its crossing;
                    // enclosure in this connected partition avoids re-refinement, not distance merging.
                    const bool owned = std::any_of(result.pressure_roots.begin(), result.pressure_roots.end(), [&](const auto& root) {
                        return (root.lower >= low.density && root.upper <= node.density)
                            || (root.stop == "exact_numerical_zero" && root.molar_density > low.density && root.molar_density < node.density);
                    });
                    if (!owned) result.pressure_roots.push_back(refine_crossing(low.density, low.point, node.density, node.point, false));
                }
            }
        };
        crossings(points);
        if (request.adaptive) {
            search_slope(series, temperature, pressure, composition, points, scope, result.evaluations,
                         [&](double rho) {
                auto point = evaluate(rho);
                auto sample = row(rho, point, rho, rho, false);
                sample.declared = false;
                sample.linked = true;
                result.samples.push_back(sample);
                return point;
            }, [&](double lo, double hi, const std::string& cause) {
                DensityDiagnosticPoint bracket;
                bracket.lower = lo; bracket.upper = hi;
                bracket.stop = "unresolved_slope_search"; bracket.cause = cause;
                result.unresolved.push_back(bracket);
            });
        }
        std::vector<ScanPoint> partitions;
        for (std::size_t i = 0; i < points.size(); ++i) {
            const auto& node = points[i];
            if (i && node.linked && points[i - 1].point.slope * node.point.slope < 0.0) {
                const auto& low = points[i - 1];
                const auto fold = refine_crossing(low.density, low.point, node.density, node.point, true);
                result.spinodals.push_back(fold);
                if (request.adaptive) partitions.push_back({fold.molar_density, evaluate(fold.molar_density), true});
            }
            partitions.push_back(node);
        }
        if (request.adaptive) crossings(partitions);
        result.stop = result.pressure_roots.empty() ? "no_sampled_crossing" : "resolved_crossings";
        for (const auto& fold : result.spinodals)
            if (std::abs(fold.pressure - pressure) <= solver_options().value(policy::density)
                * fold.molar_density * GAS_CONSTANT_J_PER_MOL_K * temperature)
                result.stop = "unresolved_tangent_pressure_root";
        if (request.finite_anchor) {
            double lo = *request.finite_anchor, hi = lo;
            evaluate(lo, request.evaluation_order);
            result.finite_domain = DensityDiagnosticPoint{};
            result.finite_domain->lower = result.finite_domain->upper = lo;
            const double cap = std::min(request.finite_upper, result.geometric_cap);
            bool unavailable = false;
            while (hi < cap) {
                hi = std::min(2.0 * lo, cap);
                result.finite_domain->upper = hi;
                budget();
                try { point_at(hi, request.evaluation_order); lo = hi; }
                catch (const std::exception& error) {
                    result.finite_domain->cause = error.what(); unavailable = true; break;
                }
                result.finite_domain->lower = lo;
            }
            while (unavailable && std::nextafter(lo, hi) < hi) {
                const double rho = lo + 0.5 * (hi - lo);
                budget();
                try { point_at(rho, request.evaluation_order); lo = rho; }
                catch (const std::exception& error) {
                    hi = rho; result.finite_domain->cause = error.what();
                }
                result.finite_domain->lower = lo; result.finite_domain->upper = hi;
            }
            result.finite_domain->molar_density = lo;
            result.finite_domain->stop = unavailable ? "finite_to_unavailable" : "declared_interval_finite";
        }
    } catch (const std::exception& error) {
        result.stop = error.what();
        if (result.finite_domain) result.finite_domain->stop = "unresolved_bracket";
    }
    for (auto* roots : {&result.pressure_roots, &result.spinodals})
        std::sort(roots->begin(), roots->end(), [](const auto& a, const auto& b) { return a.molar_density < b.molar_density; });
    core::retain_first(result.first_numerical_failure, series.first_numerical_failure);
    return result;
}

template <typename Base>
PureIsothermalValues<Base> HelmholtzModel::pure_isothermal(Base temperature, Base volume, Base amount) const {
    validate_point(static_cast<double>(temperature), static_cast<double>(volume), {static_cast<double>(amount)});
    if (parameters_.component_count() != 1 || parameters_.ideal_gas || parameters_.charge_number[0] != 0.0)
        throw std::invalid_argument("pure isothermal projection requires one neutral nonideal component");
    PureIsothermalValues<Base> result;
    auto& d = result.derivative;
    std::vector<Base> sites;
    const PressureSeries<Base> series(*this, temperature, {amount});
    const auto energy = series.template residual<2>(1.0 / volume, d.gradient_floor, nullptr, &sites);
    core::retain_first(d.first_numerical_failure, series.first_numerical_failure);
    d.rank_records = series.rank_records;
    d.association_refinement = series.refinement;
    if (series.observations_) series.observations_->merge(d.rank_records);
    if (!all_finite(energy.c))
        throw std::runtime_error("nonfinite pure isothermal derivatives");
    project_pure(d, volume, amount, 3 + active_.size(),
        std::array<Base, 6>{energy.c[0], 0.0, energy.c[1], 0.0, 0.0, 2.0 * energy.c[2]});
    for (std::size_t i = 0; i < sites.size(); i += 2) d.site_fractions.push_back(static_cast<double>(sites[i]));
    const Base rt = GAS_CONSTANT_J_PER_MOL_K * temperature;
    result.pressure = rt * (amount / volume - d.gradient[1]);
    result.chemical_potential_over_rt = wide_math::log(amount / volume) + d.gradient[2];
    result.pressure_density_derivative = rt * (1.0 + volume * volume * d.volume_second_derivative / amount);
    return result;
}

HelmholtzDerivatives HelmholtzModel::pure_state_derivatives(double temperature, double volume) const {
    core::Scope scope("evaluate");
    const PressureSeries<> series(*this, temperature, {1.0});
    if (!series.thermal_chart_resolved(1.0 / volume))
        return evaluate(temperature, volume, {1.0},
            scope.diagnostics_on() ? DerivativeOrder::Hessian : DerivativeOrder::StateHessian);
    double floor = 0.0;
    // Scaled linear directions recover E_TV by exact second-order polarization.
    const auto t = series.residual<2, true>(1.0 / volume, floor, nullptr, nullptr, {0.0}, temperature);
    const auto v = series.residual<2, true>(1.0 / volume, floor, nullptr, nullptr, {volume});
    const auto tv = series.residual<2, true>(1.0 / volume, floor, nullptr, nullptr, {volume}, temperature);
    const std::array<double, 6> c{t.c[0], t.c[1] / temperature, v.c[1] / volume,
        2.0 * t.c[2] / (temperature * temperature),
        (tv.c[2] - t.c[2] - v.c[2]) / (temperature * volume), 2.0 * v.c[2] / (volume * volume)};
    if (!all_finite(c))
        throw std::runtime_error("nonfinite pure thermal derivatives");
    HelmholtzDerivatives d;
    project_pure(d, volume, 1.0, 3, c);
    scope.probe("gradient", d.gradient);
    if (scope.diagnostics_on()) scope.probe("hessian", d.hessian);
    return d;
}

template <typename Base>
HelmholtzDerivativeValues<Base> HelmholtzModel::isothermal(Base temperature, Base volume,
    const std::vector<Base>& amounts, const std::vector<double>* sites,
    const AssociationJacobian* prepared, Eigen::MatrixXd* site_sensitivity,
    const AssociationAction* association) const {
    [[maybe_unused]] const std::conditional_t<std::is_same_v<Base, WiderScalar>,
        core::ScopedX87Precision, std::monostate> precision;
    std::vector<double> declared;
    for (const auto& amount : amounts) declared.push_back(static_cast<double>(amount));
    validate_point(double(temperature), double(volume), declared);
    HelmholtzDerivativeValues<Base> out;
    const PressureSeries<Base, true> series(*this, temperature, amounts);
    const auto count = amounts.size() + 1, width = count + 1 + active_.size();
    out.gradient.assign(width, 0); out.hessian.assign(width * width, 0); out.gradient_error.assign(width, 0);
    std::vector<Base> diagonal(count), scales(count, 1), direction(count, 0); scales[0] = volume;
    constexpr std::size_t order = 2;
    std::vector<Base> coefficients;
    const auto along = [&](std::size_t i, std::size_t j, Base& floor, std::vector<Base>* sites_out = nullptr) {
        std::fill(direction.begin(), direction.end(), 0); direction[i] = scales[i];
        if (j < count) direction[j] = scales[j];
        return series.template residual<order>(1 / volume, floor, sites, sites_out, direction, Base(0), prepared, association);
    };
    for (std::size_t i = 0; i < count; ++i) {
        const bool retain = site_sensitivity && i < static_cast<std::size_t>(site_sensitivity->cols());
        Base floor = 0; const auto energy = along(i, count, floor, retain ? &coefficients : nullptr);
        if (retain) for (Eigen::Index s = 0; s < site_sensitivity->rows(); ++s)
            (*site_sensitivity)(s, i) = static_cast<double>(coefficients[order * s + 1] / scales[i]);
        out.value = energy.c[0]; out.gradient[i + 1] = energy.c[1] / scales[i];
        out.gradient_error[i + 1] = floor / scales[i];
        out.gradient_floor = std::max(out.gradient_floor, out.gradient_error[i + 1]);
        diagonal[i] = energy.c[2]; out.hessian[(i + 1) * width + i + 1] = 2 * diagonal[i] / (scales[i] * scales[i]);
    }
    for (std::size_t i = 0; i < count; ++i) for (std::size_t j = 0; j < i; ++j) {
        Base floor = 0; const auto energy = along(i, j, floor);
        out.hessian[(i + 1) * width + j + 1] = out.hessian[(j + 1) * width + i + 1]
            = (energy.c[2] - diagonal[i] - diagonal[j]) / (scales[i] * scales[j]);
    }
    out.volume_second_derivative = out.hessian[width + 1];
    core::retain_first(out.first_numerical_failure, series.first_numerical_failure);
    out.rank_records = series.rank_records;
    out.association_refinement = series.refinement;
    if (series.observations_) series.observations_->merge(out.rank_records);
    return out;
}

template HelmholtzDerivativeValues<double> HelmholtzModel::isothermal(double, double,
    const std::vector<double>&, const std::vector<double>*, const AssociationJacobian*, Eigen::MatrixXd*, const AssociationAction*) const;
template HelmholtzDerivativeValues<WiderScalar> HelmholtzModel::isothermal(WiderScalar, WiderScalar,
    const std::vector<WiderScalar>&, const std::vector<double>*, const AssociationJacobian*, Eigen::MatrixXd*, const AssociationAction*) const;

template EPC_API PureIsothermalValues<double> HelmholtzModel::pure_isothermal(double, double, double) const;
template PureIsothermalValues<WiderScalar> HelmholtzModel::pure_isothermal(WiderScalar, WiderScalar, WiderScalar) const;

Taylor<3> properties::density_volume_taylor(const HelmholtzModel& model, double temperature, double density,
    const std::vector<double>& composition, double& gradient_floor) {
    return PressureSeries<>(model, temperature, composition).residual<3>(density, gradient_floor);
}

bool properties::regular_density(double density, double slope, const std::optional<core::Convergence>& record) {
    if (!(density > 0.0) || !std::isfinite(density) || !(slope > 0.0) || !std::isfinite(slope)
        || !record || !record->criterion || !record->floor || !record->amplification) return false;
    const auto& c = *record;
    return std::isfinite(c.residual) && c.stop == core::Stop::converged
        && *c.floor >= 0.0 && std::isfinite(*c.floor)
        && *c.amplification > 0.0 && std::isfinite(*c.amplification)
        && (std::max(c.criterion->value, c.residual) + *c.floor) * *c.amplification / density
            <= policy::DENSITY_ANCHOR_REGULARITY.value;
}

std::optional<double> properties::DensityLoopWitnesses::outer(DensityBranch branch) const {
    const auto witness = branch == DensityBranch::Vapor ? first_negative_slope_density : last_negative_slope_density;
    return witness ? witness : negative_slope_density;
}

properties::DensitySide properties::DensityLoopWitnesses::density_side(DensityBranch branch, double density) const {
    if (branch == DensityBranch::Vapor) return DensitySide::Vapor;
    if (branch == DensityBranch::Liquid) return DensitySide::Liquid;
    if (const auto first = outer(DensityBranch::Vapor); first && density < *first) return DensitySide::Vapor;
    if (const auto last = outer(DensityBranch::Liquid); last && density > *last) return DensitySide::Liquid;
    return negative_slope_density || first_negative_slope_density || last_negative_slope_density
        ? DensitySide::BetweenLoops : DensitySide::NoLoopEvidence;
}

DensityBranch properties::reported_density_branch(DensitySide side) {
    return side == DensitySide::Vapor ? DensityBranch::Vapor
        : side == DensitySide::Liquid ? DensityBranch::Liquid : DensityBranch::Unspecified;
}

std::optional<std::string> properties::DensityLoopWitnesses::density_reference_refusal(
    DensityBranch branch, double density, DensityBranch requested) const {
    const auto side = density_side(branch, density);
    if (side == DensitySide::NoLoopEvidence || reported_density_branch(side) == requested) return std::nullopt;
    const bool gas = requested == DensityBranch::Vapor;
    const auto witness = outer(requested);
    return std::string(gas ? "vapor" : "liquid") + " branch not admitted by the finite search: the sole stable root "
        + core::optional_number(density) + (gas ? " mol/m3 lies above" : " mol/m3 lies below")
        + " the negative-slope sample " + core::optional_number(witness) + " mol/m3";
}

State properties::close_density(const HelmholtzModel& model, double temperature, double pressure,
                                const std::vector<double>& composition, DensityBranch branch, std::optional<double> prior_density, bool fixed_parameters) {
    if (prior_density) {
        core::Scope scope("density_anchor");
        try {
            auto state = model.state_at_pressure(temperature, pressure, composition, branch, prior_density, false, fixed_parameters);
            if (regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence)) return state;
            if (state.density_convergence) scope.finish(*state.density_convergence);
            scope.probe("anchor_failure", {*prior_density}, 0, "target density regularity unavailable or exceeds DENSITY_ANCHOR_REGULARITY");
        } catch (const DensityStructureError&) { throw;
        } catch (const std::runtime_error& error) {
            if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) scope.finish(failure->record);
            scope.probe("anchor_failure", {*prior_density}, 0, error.what());
        }
    }
    return model.state_at_pressure(temperature, pressure, composition, branch, {}, false, fixed_parameters);
}

template <bool TrialStart>
DensityRoot solve_density(
    const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& mole_fractions, DensityBranch branch,
    std::optional<double> start, DensityRoot* sibling_root, DensityScanCache* scan
) {
    core::CalculationWork::Density work;
    core::Scope scope("solve_density");
    if (!TrialStart && start.has_value() && sibling_root != nullptr)
        throw std::invalid_argument("density sibling requires an unanchored root search");
    if (!std::isfinite(temperature) || temperature <= 0.0) throw std::invalid_argument("invalid temperature " + core::optional_number(temperature) + " K; need T > 0 K");
    if (!std::isfinite(pressure) || pressure <= 0.0) throw std::invalid_argument("invalid pressure " + core::optional_number(pressure) + " Pa; need finite P > 0 Pa");
    model.validate_composition(mole_fractions);
    // EqID: ideal_gas_density
    const double ideal_density = pressure
        / (GAS_CONSTANT_J_PER_MOL_K * temperature);
    if (model.parameters().ideal_gas) {
        if (!(ideal_density > 0.0) || !std::isfinite(ideal_density) || !std::isfinite(GAS_CONSTANT_J_PER_MOL_K * temperature))
            throw std::domain_error("nonfinite ideal-gas density closure");
        if (branch == DensityBranch::Liquid) throw std::invalid_argument("ideal-gas has only a vapor density root");
        if (!TrialStart && start && (!std::isfinite(*start) || *start <= 0.0))
            throw std::invalid_argument("invalid density anchor");
        DensityRoot root;
        root.molar_density = ideal_density;
        root.pressure_density_derivative = GAS_CONSTANT_J_PER_MOL_K * temperature;
        root.stable_root_count = 1;
        root.branch = DensityBranch::Vapor;
        core::stopping_criterion(root.convergence, model.solver_options(), policy::density);
        root.convergence.residual = 0.0;
        root.convergence.floor = 0.0;
        density_conditioning(root.convergence, ideal_density, 1.0 / ideal_density, true, "endpoint");
        root.rank_records = {*root.convergence.rank};
        root.convergence.stop = core::classify(root.convergence.residual, *root.convergence.criterion, std::nullopt, std::nullopt, false);
        scope.finish(root.convergence);
        if (sibling_root) *sibling_root = root;
        return root;
    }
    const PressureSeries<> series(model, temperature, mole_fractions);
    try {
    // The packing coefficient from the series' admitted diameter.
    const double coefficient = packing_fraction_from_geometry(1.0, mole_fractions, model.parameters(), series.diameter());
    const double cap = detail::density_upper_bound(coefficient, mole_fractions, series.sigma(), model.parameters());
    const auto [lower, upper] = properties::density_search_domain(temperature, pressure, cap);
    if (!(lower > 0.0) || !(lower < upper)) throw std::runtime_error("density domain is empty");
    std::size_t evaluations = 0;
    DensityRoot result;
    if (!TrialStart && start.has_value()) {
        if (branch == DensityBranch::Unspecified) throw std::invalid_argument("density anchor requires explicit branch");
        if (!std::isfinite(*start) || *start <= 0.0) {
            throw std::invalid_argument("invalid density anchor");
        }
        if (!(*start > lower && *start < upper)) {
            core::Convergence record{0.0, {model.solver_options().owners[policy::density], model.solver_options().criterion(policy::density)}, std::nullopt,
                std::nullopt, std::nullopt, 0, evaluations, core::Stop::left_domain};
            record.cause = "density anchor outside " + std::to_string(static_cast<int>(branch))
                + " domain; anchor=" + core::optional_number(*start) + "; lower=" + core::optional_number(lower)
                + "; upper=" + core::optional_number(upper);
            throw core::ConvergenceFailure(record);
        }
        result = anchor(series, temperature, pressure, mole_fractions, branch, lower, upper,
                        *start, evaluations);
    } else {
        Isotherm iso(series, temperature, pressure, lower, upper, evaluations, scope, scan);
        const auto structure = structured_roots<TrialStart>(iso, branch, sibling_root, start.value_or(0.0));
        std::vector<DensityRoot> stable;
        std::size_t count = 0;
        if (structure) {
            const auto refined = [&](const SideRoot& side) {
                return refine(series, temperature, pressure, mole_fractions, side.lower->density, side.lower->point,
                              side.upper->density, side.upper->point, scope, evaluations);
            };
            const bool both = structure->vapor.exists && structure->liquid.exists;
            count = static_cast<std::size_t>(structure->vapor.exists) + static_cast<std::size_t>(structure->liquid.exists);
            if (structure->vapor.exists && (branch == DensityBranch::Vapor || sibling_root != nullptr || !both))
                stable.push_back(refined(structure->vapor));
            if (structure->liquid.exists && (branch == DensityBranch::Liquid || sibling_root != nullptr || !both))
                stable.push_back(refined(structure->liquid));
            for (auto& root : stable) root.density_loop.negative_slope_density = structure->witness;
        } else {
            const auto roots = scan_roots(series, temperature, pressure, mole_fractions,
                lower, upper,
                static_cast<std::size_t>(policy::DENSITY_BRACKET_INTERVALS.value), scope, evaluations);
            std::copy_if(roots.begin(), roots.end(), std::back_inserter(stable), [](const auto& root) {
                return std::isfinite(root.pressure_density_derivative) && root.pressure_density_derivative > 0.0;
            });
            count = stable.size();
            // A sole root takes its own side's value from no samples, as the structured search returns it.
            if (stable.size() == 1 && !series.partition) {
                for (const bool vapor : {true, false}) {
                    try {
                        Isotherm fresh = iso.empty();
                        const auto side = vapor ? vapor_side(fresh, std::min(pressure / (GAS_CONSTANT_J_PER_MOL_K * temperature),
                                                                             structured_start(fresh, 0.037)), true)
                                                : liquid_side(fresh, structured_start(fresh, 0.38), true);
                        if (!side.exists) continue;
                        auto root = refine(series, temperature, pressure, mole_fractions, side.lower->density, side.lower->point,
                                           side.upper->density, side.upper->point, scope, evaluations);
                        // The same root when the two lie within their tolerance radii, (tolerance + floor) / |dr/drho|.
                        const auto radius = [](const DensityRoot& r) {
                            return (r.convergence.criterion->value + r.convergence.floor.value_or(0.0)) * r.convergence.amplification.value_or(0.0); };
                        if (std::abs(root.molar_density - stable.front().molar_density) <= radius(root) + radius(stable.front())) {
                            root.density_loop = stable.front().density_loop;
                            stable.front() = root;
                        }
                        break;
                    } catch (const StructureBroken&) {
                        if (series.partition) {
                            stable = scan_roots(series, temperature, pressure, mole_fractions, lower, upper,
                                static_cast<std::size_t>(policy::DENSITY_BRACKET_INTERVALS.value), scope, evaluations);
                            count = stable.size(); break;
                        }
                    }
                }
            }
        }
        scope.probe("stable_root_count", static_cast<double>(count));
        if (series.partition && (stable.empty() || (count > 1 && branch == DensityBranch::Unspecified)))
            throw series.partition->refused("branch ambiguous or not established by finite search; stable=" + std::to_string(count),
                series.first_numerical_failure, series.partition->marginal_fold);
        if (count > 1 && branch == DensityBranch::Unspecified)
            throw std::runtime_error("density root is ambiguous (stable count "
                                     + std::to_string(count) + ")");
        if (stable.empty()) throw std::runtime_error("no stable density root (count 0) at T = " + core::optional_number(temperature)
            + " K, P = " + core::optional_number(pressure) + " Pa; check the units (K, Pa)");
        std::sort(stable.begin(), stable.end(), [](const auto& left, const auto& right) {
            return left.molar_density < right.molar_density;
        });
        result = branch == DensityBranch::Vapor ? stable.front() : stable.back();
        result.stable_root_count = count;
        result.branch = count == 1 ? DensityBranch::Unspecified : branch;
        if (sibling_root != nullptr) {
            *sibling_root = branch == DensityBranch::Vapor ? stable.back() : stable.front();
            sibling_root->stable_root_count = count;
            sibling_root->branch = count == 1 ? DensityBranch::Unspecified
                : branch == DensityBranch::Vapor ? DensityBranch::Liquid : DensityBranch::Vapor;
        }
    }
    if (series.partition) {
        result.convergence.evaluations = evaluations;
        if (sibling_root) sibling_root->convergence.evaluations = evaluations;
    }
    auto publish_conditioning = [&](DensityRoot& root) {
        root.rank_records = series.rank_records;
        if (series.observations_) series.observations_->merge(root.rank_records);
        if (root.convergence.rank) {
            core::retain_rank(root.rank_records, *root.convergence.rank);
            for (const auto& rank : root.rank_records) if (rank.basis == root.convergence.rank->basis) root.convergence.rank = std::make_shared<core::NumericalRank>(rank);
        }
    };
    publish_conditioning(result);
    if (sibling_root) publish_conditioning(*sibling_root);
    scope.probe("density_root", result.molar_density);
    core::retain_first(result.first_numerical_failure, series.first_numerical_failure);
    if (sibling_root) core::retain_first(sibling_root->first_numerical_failure, series.first_numerical_failure);
    scope.finish(result.convergence);
    return result;
    } catch (const std::exception& error) {
        if (!TrialStart && start && scope.diagnostics_on()) scope.probe("anchor_failure", {*start}, 0, error.what());
        const bool raw = dynamic_cast<const BulkPermittivityDomainError*>(&error) != nullptr;
        if (!raw && (series.permittivity_refusal.empty() || dynamic_cast<const AnchorDisconnected*>(&error))) throw;
        if (raw) core::retain_failure(series.first_numerical_failure, error, "density closure");
        const std::string message = error.what();
        throw DensityStructureError(!raw && message.find(series.permittivity_refusal) == std::string::npos
            ? series.permittivity_refusal + "; " + message : message, series.first_numerical_failure);
    }
}

template decltype(solve_density<false>) solve_density<false>;
template decltype(solve_density<true>) solve_density<true>;

namespace {
// Bell and Deiters (2023), doi:10.1021/acs.iecr.2c02916; start domain verified through this reduced temperature.
constexpr double SUPERANCILLARY_MAX_THETA = 0.999;
double superancillary_series(std::size_t collection, double x) {
    auto first = superancillary::offsets[collection], last = superancillary::offsets[collection + 1];
    while (first + 1 < last) {
        const auto middle = (first + last) / 2;
        if (x < superancillary::segments[middle][0]) last = middle;
        else first = middle;
    }
    const auto& s = superancillary::segments[first];
    const double u = (2.0 * x - s[0] - s[1]) / (s[1] - s[0]);
    double a = 0.0, b = 0.0;
    for (int j = 16; j > 0; --j) { const double previous = a; a = 2.0 * u * a - b + s[j + 2]; b = previous; }
    return u * a - b + s[2];
}
}
std::optional<std::array<double, 2>> superancillary_densities(const HelmholtzModel& model, double temperature) {
    const auto& p = model.parameters();
    const auto zero = [](const auto& v) { return std::all_of(v.begin(), v.end(), [](auto x) { return x == 0; }); };
    if (p.component_count() != 1 || !zero(p.charge_number) || !zero(p.molecular_ion) || !p.site_component.empty()
        || !zero(p.dipole_moment_debye) || !zero(p.quadrupole_moment_debye_angstrom) || !p.sigma_term_component.empty()) return std::nullopt;
    const double m = p.segment_count[0], reduced = temperature / p.dispersion_energy_over_k[0];
    if (!(m >= 1 && m <= 64)) return std::nullopt;
    const double w = 1.0 / m, critical = superancillary_series(0, w);
    const auto& lower = superancillary::lower_temperature[0];
    const double minimum = std::exp(lower[0]) * std::pow(m, lower[1]) * critical;
    const double theta = (reduced - minimum) / (critical - minimum);
    if (!(theta >= 0.0 && theta <= SUPERANCILLARY_MAX_THETA)) return std::nullopt;
    std::size_t interval = 0;
    while (w > superancillary::nodes[interval][0]) ++interval;
    std::array<double, 2> densities{};
    for (std::size_t phase = 0; phase < densities.size(); ++phase) {
        double numerator = 0.0, denominator = 0.0;
        for (std::size_t j = 0; j < 17; ++j) {
            const double value = superancillary_series(1 + interval * 34 + phase * 17 + j, theta);
            const double delta = w - superancillary::nodes[interval][j];
            if (delta == 0.0) { numerator = value; denominator = 1.0; break; }
            const double weight = (j % 2 == 0 ? 1.0 : -1.0) * (j == 0 || j == 16 ? 0.5 : 1.0) / delta;
            numerator += weight * value; denominator += weight;
        }
        densities[phase] = numerator / denominator / (NUMBER_DENSITY_PER_ANGSTROM3 * std::pow(p.sigma_constant[0], 3));
    }
    return densities;
}

}  // namespace epcsaft
