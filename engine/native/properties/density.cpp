#include "core/x87_precision.hpp"
#include "pcsaft_superancillary_table.hpp"
#include "properties/chebyshev.hpp"
#include "properties/helmholtz_model.hpp"
#include "contributions/association.hpp"
#include "properties/helmholtz_kernels.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <sstream>

namespace epcsaft {
double properties::safeguarded_step(double lower, double upper, double proposal) {
    return proposal > lower && proposal < upper ? proposal : lower + (upper - lower) / 2;
}

namespace {

constexpr auto max_steps = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);

bool positive(double value) {
    return value > 0 && std::isfinite(value);
}
int sign(double value) {
    return (value > 0) - (value < 0);
}

template <class Values> std::vector<double> central(const Values &values) {
    std::vector<double> result;
    for (const auto &value : values) result.push_back(static_cast<double>(scalar_lead(value)));
    return result;
}

// Bound the remaining coupled site defect along the fixed-composition volume lane.
template<class S, class Base, class ParameterSet>
double volume_site_error(const std::vector<S>& sites, const std::vector<S>& delta,
    const std::pair<std::vector<S>, std::vector<S>>& products, const S& rho, const S& volume,
    const S& total, Base t, const std::vector<Base>& x, const ParameterSet& p,
    const AssociationJacobian& factor) {
    using Matrix = Eigen::Matrix<Base, Eigen::Dynamic, Eigen::Dynamic>;
    using Vector = Eigen::Matrix<Base, Eigen::Dynamic, 1>;
    const auto count = sites.size();
    const auto& [bonded, residual] = products;
    const Base epsilon = std::numeric_limits<Base>::epsilon();
    Base scale = 1;
    for (const auto& site : sites)
        scale = std::max(scale, wide_math::abs(site.c[1] / site.c[0]));
    const auto weight = [&](std::size_t a) { return x[p.site_component[a]] * p.site_multiplicity[a]; };
    Matrix j0(count, count), j1(count, count), k0(count, count), k1(count, count);
    Vector b0(count), b1(count);
    for (std::size_t a = 0; a < count; ++a) {
        b0(a) = wide_math::abs(residual[a].c[0]) + count * epsilon;
        b1(a) = wide_math::abs(residual[a].c[1]) + count * epsilon * scale;
        for (std::size_t b = 0; b < count; ++b) {
            const auto strength = rho * NUMBER_DENSITY_PER_ANGSTROM3 * weight(b) * delta[a * count + b];
            const auto column = sites[a] * strength;
            k0(a, b) = wide_math::abs(strength.c[0]);
            k1(a, b) = wide_math::abs(strength.c[1]);
            j0(a, b) = column.c[0];
            j1(a, b) = column.c[1];
        }
        j0(a, a) += 1 + bonded[a].c[0];
        j1(a, a) += bonded[a].c[1];
    }

    const Eigen::MatrixXd identity = Eigen::MatrixXd::Identity(count, count);
    const Matrix inverse = factor.solve(identity).template cast<Base>();
    const Matrix defect = Matrix::Identity(count, count) - inverse * j0;
    const Base contraction = defect.cwiseAbs().rowwise().sum().maxCoeff()
        + count * epsilon * (inverse.cwiseAbs() * j0.cwiseAbs()).rowwise().sum().maxCoeff();
    if (!(contraction < 1)) return INFINITY;
    const auto bound = [&](const Vector& rhs) {
        Vector radius = inverse.cwiseAbs() * rhs;
        radius.array() += contraction / (1 - contraction) * radius.maxCoeff();
        return radius;
    };
    const Vector d0 = bound(b0), d1 = bound(b1 + j1.cwiseAbs() * d0);
    const Vector q0 = k0 * d0, q1 = k0 * d1 + k1 * d0;
    if ((d0.cwiseProduct(q0).array() > b0.array()).any() ||
        ((d1.cwiseProduct(q0) + d0.cwiseProduct(q1)).array() > b1.array()).any())
        return INFINITY;
    const auto gradient = association_site_gradient(total, rho, x, p, sites, delta,
        p.pathway_weight.empty() ? std::array<Base, 2>{} : pathway_weights(t, x, p));
    Base error = 0;
    for (std::size_t a = 0; a < count; ++a) {
        const Base lower = sites[a].c[0] - d0(a);
        if (!(lower > 0) || (bonded[a].c[0] > 0 && sites[a].c[0] + d0(a) > 1))
            return INFINITY;
        const Base w = total.c[0] * weight(a);
        const Base g0 = wide_math::abs(gradient[a].c[0]) + w * b0(a) / lower;
        const Base g1 = wide_math::abs(gradient[a].c[1]) + w / lower *
            (b1(a) + b0(a) * (wide_math::abs(sites[a].c[1]) + d1(a)) / lower);
        error += g1 * d0(a) + g0 * d1(a);
    }
    return static_cast<double>(error / wide_math::abs(volume.c[1]));
}

// One implicit mass-action recurrence for volume and composition charts.
template <class S, class Fixed, class ParameterSet>
S residual(const HelmholtzModel &model, Fixed t, S volume, S total, const std::vector<Fixed> &x, const ParameterSet &p,
           const std::vector<Fixed> &sigma, const std::vector<Fixed> &diameter, const IsothermMoments<Fixed> *moments,
           const std::vector<AssociationEdge<Fixed>> &edges, AssociationWorkspace &workspace, double &floor,
           std::optional<core::Convergence> *failure = nullptr, const std::vector<double> *seed = nullptr,
           const AssociationJacobian *prepared = nullptr, const AssociationAction *action = nullptr,
           std::vector<S> *fractions = nullptr, std::optional<core::Convergence> *refinement = nullptr,
           bool volume_error = false, std::optional<std::decay_t<decltype(S{}.c[0])>> fixed_density = {}) {
    core::CalculationWork::energy_evaluation();
    core::Scope scope("pressure_series_residual"), evaluate("evaluate");
    scope.probe("requested_order", double(S{}.c.size() - 2));
    S rho = total / volume;
    if (fixed_density) {
        // The unit-scaled volume lane is rho(q) = rho(0)/(1+q).
        rho.c[0] = *fixed_density;
        for (std::size_t k = 1; k < rho.c.size(); ++k) rho.c[k] = -rho.c[k - 1];
    }
    using Base = std::decay_t<decltype(S{}.c[0])>;
    const double density = static_cast<double>(scalar_lead(rho));
    const auto *packing = moments ? &moments->packing : nullptr;
    if (packing)
        (void)packing_fraction_from_geometry(density, static_cast<double>(scalar_lead((*packing)[3])));
    else
        (void)packing_fraction_from_geometry(density, central(x), model.parameters(), central(diameter));
    const auto &support = [&]() -> decltype(auto) {
        if constexpr (std::is_same_v<Fixed, double>)
            return (x);
        else
            return central(x);
    }();
    const auto [electro, born] = detail::supported_electrostatics(t, rho, x, support, p, &sigma);
    floor = 0.0;
    std::vector<S> sites;
    std::pair<std::vector<S>, std::vector<S>> products;
    if (!p.site_component.empty()) {
        const auto zeta = packing_moments(rho, x, p, diameter, packing);
        const auto count = p.site_component.size();
        std::vector<S> delta(count * count, S(0));
        const auto *screening = p.contact_distance_angstrom.empty() ? nullptr : &electro;
        for (const auto &edge : edges) delta[edge.slot] = edge.strength(zeta, screening, p, sigma);
        const auto strength = central(delta);
        const auto &fixed_x = support;
        core::Convergence record;
        std::optional<AssociationAction> accepted;
        const auto solved = prepared
                                ? *seed
                                : solve_site_fractions(static_cast<double>(scalar_lead(t)), density, fixed_x,
                                                       model.parameters(), central(sigma), central(diameter), &record,
                                                       seed, &strength, true, model.solver_options(), failure, nullptr,
                                                       &workspace, &accepted, &model.association_plan());
        for (const auto site : solved) sites.emplace_back(site);
        AssociationJacobian factorization;
        if (!prepared) {
            prepared = &factorization;
            properties::site_factorization(factorization, solved, fixed_x, model.parameters(),
                                           density * NUMBER_DENSITY_PER_ANGSTROM3, strength, nullptr, &workspace);
        }
        if (accepted) action = &*accepted;
        const bool blocks = !p.site_pathway.empty() || !p.site_correction.empty();
        const auto solve = [&](const std::vector<S> &equations, std::size_t k) {
            Eigen::VectorXd rhs(count), answer(count);
            for (std::size_t i = 0; i < count; ++i) rhs(i) = -static_cast<double>(equations[i].c[k]);
            if (!std::is_same_v<Base, double> || k != 1 || !action ||
                !action->tangent([&](std::size_t i) { return rhs(i); },
                                 [&](std::size_t i, double v) { answer(i) = v; }))
                answer = prepared->solve(rhs);
            return answer;
        };
        const auto equations = [&] {
            return association_residuals(rho, x, p, sites, delta);
        };
        const auto order = S{}.c.size() - 1;
        if constexpr (std::is_same_v<Base, WiderScalar>) {
            auto &reported = *refinement;
            static const auto criterion = std::make_shared<const policy::Tolerance>(policy::Tolerance{
                policy::ASSOCIATION_RESIDUAL.name, static_cast<double>(std::numeric_limits<Base>::epsilon()),
                policy::ASSOCIATION_RESIDUAL.category, policy::ASSOCIATION_RESIDUAL.source});
            const auto budget = static_cast<std::size_t>(policy::ASSOCIATION_MAX_ITERATIONS.value);
            // At stationary sites the omitted O(q²) site displacement changes
            // the energy only at O(q⁴). The pressure lane and the charged-chain
            // Hessian therefore need only X₀ and X₁. The latter avoids solving
            // an unused X₂ with cancelling O(1) mass-action products.
            const auto last = !blocks && (volume_error || p.charged_chain()) ? 1 : order;
            for (std::size_t k = 0; k <= last; ++k) {
                Base previous = std::numeric_limits<Base>::infinity();
                bool moved = true;
                for (std::size_t step = k == 0 ? (record.iterations > budget ? record.iterations - budget
                                                                          : record.iterations) : 0;; ++step) {
                    const auto defect = equations();
                    Base norm = 0, scale = 1;
                    for (std::size_t i = 0; i < count; ++i) {
                        norm = std::max(norm, wide_math::abs(defect[i].c[k]));
                        scale = std::max(scale, wide_math::abs(sites[i].c[k] / sites[i].c[0]));
                    }
                    core::Convergence progress;
                    progress.iterations = step;
                    progress.residual = static_cast<double>(norm / scale);
                    progress.criterion = criterion;
                    progress.floor = criterion->value * count;
                    progress.stop = core::classify(progress.residual, *progress.criterion, {}, {}, step == budget);
                    if (progress.stop == core::Stop::converged) {
                        if (!reported || (reported->stop == core::Stop::converged && progress.residual > reported->residual)) {
                            progress.cause = "converged";
                            reported = progress;
                        }
                        break;
                    }
                    if (step == budget || !moved ||
                        (volume_error && progress.residual <= *progress.floor && norm > previous / 2)) {
                        if (progress.residual > *progress.floor || norm <= previous / 2) {
                            progress.cause = "extended association coefficient " + std::to_string(k) +
                                " did not meet its residual floor";
                            scope.finish(progress);
                            throw core::ConvergenceFailure(progress);
                        }
                        progress.stop = core::classify(progress.residual, *progress.criterion, progress.floor, {}, false);
                        progress.cause = "stagnated at rounding floor";
                        if (!reported || reported->stop == core::Stop::converged || progress.residual > reported->residual)
                            reported = progress;
                        break;
                    }
                    previous = norm;
                    scope.probe("wider_site_iteration", double(k), step);
                    const auto response = solve(defect, k);
                    moved = false;
                    for (std::size_t i = 0; i < count; ++i) {
                        auto &coefficient = sites[i].c[k];
                        const Base next = coefficient + Base(response(i));
                        if (!wide_math::isfinite(next) || (k == 0 && !(next > 0 && next <= 1)))
                            throw std::runtime_error("extended association site domain");
                        moved = moved || next != coefficient;
                        coefficient = next;
                    }
                }
            }
        } else for (std::size_t k = 1; k < order + blocks; ++k) {
            const auto defect = equations();
            const auto response = solve(defect, k);
            for (std::size_t i = 0; i < count; ++i) sites[i].c[k] = response(i);
            if (k == 1 && !blocks && record.criterion) {
                const auto inverse = prepared->solve(Eigen::VectorXd::Ones(count));
                double sensitivity = 0;
                for (std::size_t i = 0; i < count; ++i)
                    sensitivity += fixed_x[p.site_component[i]] * p.site_multiplicity[i] *
                                   static_cast<double>(defect[i].c[1]) * inverse(i) / solved[i];
                floor = std::abs(sensitivity * static_cast<double>(scalar_lead(total))) *
                        std::max(record.residual, record.floor.value_or(0));
            }
        }
        if (blocks && record.residual > 0 && !volume_error) {
            // First-order pressure effect of the measured site defect.
            const auto defect = equations();
            const auto correction = solve(defect, 0);
            const auto gradient =
                association_site_gradient(total, rho, x, p, sites, delta,
                                          p.pathway_weight.empty() ? std::array<Fixed, 2>{} : pathway_weights(t, x, p));
            for (std::size_t i = 0; i < count; ++i)
                floor += std::abs(static_cast<double>(gradient[i].c[1]) * correction(i));
        }
        products = association_products(rho, x, p, sites, delta);
        if constexpr (std::is_same_v<Base, WiderScalar> && std::is_same_v<Fixed, Base>)
            if (volume_error)
                floor = volume_site_error(sites, delta, products, rho, volume, total, t, x, p, *prepared);
    }
    S local_bjerrum_m(0);
    if (p.local_mixing()) {
        const auto &eps = electro.bulk_relative_permittivity;
        local_bjerrum_m = bjerrum_length_angstrom(t, scalar_select_less(S(0), eps, eps, S(1))) * S(ANGSTROM_M);
    }
    const auto terms = residual_helmholtz<S, ParameterSet, Fixed>(
        t, rho, x, p, sigma, diameter, sites, products, moments, false, nullptr, local_bjerrum_m,
        &electro.bjerrum_length, &electro.inverse_length);
    const auto energy = extensive_residual_helmholtz(total, terms, electro.screening, born, p);
    if (fractions) *fractions = std::move(sites);
    return energy;
}

template <std::size_t Order, class Base, class ParameterSet>
Taylor<Order, Base> volume_energy(const HelmholtzModel& model, Base t, Base v, Base amount,
    Base scale, const std::vector<Base>& x, const ParameterSet& p, const detail::SegmentGeometry<Base>& geometry,
    const IsothermMoments<Base>& moments, const std::vector<AssociationEdge<Base>>& edges,
    AssociationWorkspace& workspace, double& floor, std::optional<core::Convergence>& failure,
    const std::vector<double>* seed, std::vector<Taylor<Order, Base>>* sites,
    std::optional<core::Convergence>* refinement = nullptr, std::optional<Base> density = {}) {
    Taylor<Order, Base> volume(v);
    volume.c[1] = scale;
    return residual(model, t, volume, Taylor<Order, Base>(amount), x, p, geometry.sigma, geometry.diameter,
        &moments, edges, workspace, floor, &failure, seed, nullptr, nullptr, sites, refinement, refinement != nullptr, density);
}

struct PressureSeries {
    const HelmholtzModel &model;
    double temperature, total;
    const std::vector<double>& composition;
    std::vector<double> x;
    detail::SegmentGeometry<double> geometry;
    IsothermMoments<double> moments;
    std::vector<AssociationEdge<double>> edges;
    AssociationWorkspace workspace;
    std::optional<core::Convergence> failure;

    mutable std::optional<core::Convergence> domain_gap;

    PressureSeries(const HelmholtzModel &m, double t, const std::vector<double> &fractions)
        : model(m), temperature(t), total(composition_total(fractions, m.parameters())), composition(fractions), x(fractions),
          geometry(detail::admitted_segment_geometry(t, m.parameters())) {
        const auto &p = m.parameters();
        if (p.ideal_gas) return;
        for (auto &fraction : x) fraction /= total;
        const auto packing = composition_moments(x, p, geometry.diameter);
        moments = {packing, dispersion_coefficients(packing[0]), composition_moments(t, x, p, geometry.sigma),
                   charged_contacts(p, x, geometry.diameter)};
        association_edges(t, p, geometry.sigma, geometry.diameter, [&](auto edge) { edges.push_back(edge); });
    }

    template <std::size_t Order>
    Taylor<Order> energy(double volume, double amount, double &floor, std::vector<Taylor<Order>> *sites = nullptr,
                         const std::vector<double> *seed = nullptr) {
        if (model.parameters().ideal_gas) {
            floor = 0;
            return Taylor<Order>(0.0);
        }
        return volume_energy(model, temperature, volume, amount, 1.0, x, model.parameters(),
            geometry, moments, edges, workspace, floor, failure, seed, sites);
    }

    double packing_coefficient() const {
        return packing_fraction_from_geometry(1.0, moments.packing[3]);
    }

    double cap() const {
        return model.parameters().ideal_gas
                   ? std::numeric_limits<double>::max()
                   : detail::density_upper_bound(temperature, packing_coefficient(), x, geometry.sigma, model.parameters(), &domain_gap);
    }
};

template<class Real>
Real pressure_rounding(Real rt, Real rho, Real phi_v) {
    const Real gamma = [] {
        if constexpr (std::is_same_v<Real, double>) return policy::DENSITY_STRUCTURE_ROUNDOFF.value;
        else {
            const Real u = std::numeric_limits<Real>::epsilon();
            return 16 * u / (1 - 16 * u);
        }
    }();
    return gamma * rt * (wide_math::abs(rho) + wide_math::abs(phi_v));
}

struct WideVolume {
    Taylor<3, WiderScalar> energy;
    double gradient_error = 0;
    std::optional<core::Convergence> refinement, first_failure;
};

WideVolume wider_volume(const HelmholtzModel& model, WiderScalar t, WiderScalar v, WiderScalar amount,
    const std::vector<WiderScalar>& x, const std::vector<double>* sites, std::optional<WiderScalar> density = {}) {
    const auto p = detail::make_tape_parameters<WiderScalar>(model.parameters(), {}, {});
    const auto geometry = detail::admitted_segment_geometry(t, p);
    const auto packing = composition_moments(x, p, geometry.diameter);
    const IsothermMoments<WiderScalar> moments{packing, dispersion_coefficients(packing[0]),
        composition_moments(t, x, p, geometry.sigma), charged_contacts(p, x, geometry.diameter)};
    std::vector<AssociationEdge<WiderScalar>> edges;
    association_edges(t, p, geometry.sigma, geometry.diameter, [&](auto edge) { edges.push_back(edge); });
    AssociationWorkspace workspace;
    WideVolume out;
    out.energy = volume_energy(model, t, v, amount, v, x, p, geometry, moments, edges,
        workspace, out.gradient_error, out.first_failure, sites,
        static_cast<std::vector<Taylor<3, WiderScalar>>*>(nullptr), &out.refinement, density);
    return out;
}

struct WidePressure {
    WiderScalar density, pressure, slope, curvature;
    double uncertainty, site_uncertainty;
    std::optional<core::Convergence> refinement, first_failure;

    properties::PressurePoint exported() const {
        const double p = static_cast<double>(pressure);
        return {double(density), p, double(slope), double(curvature),
            uncertainty + (std::nextafter(std::abs(p), INFINITY) - std::abs(p)) / 2,
            site_uncertainty, refinement, first_failure};
    }
};

WidePressure wide_pressure(const HelmholtzModel& model, WiderScalar t, WiderScalar rho,
    const std::vector<WiderScalar>& x, const std::vector<double>* sites = nullptr) {
    core::Scope scope("wider_pressure");
    const WiderScalar rt = GAS_CONSTANT_J_PER_MOL_K * t;
    if (model.parameters().ideal_gas) return {rho, rt * rho, rt, 0, 0, 0, {}, {}};
    const WiderScalar v = 1 / rho;
    const auto d = wider_volume(model, t, v, 1, x, sites, rho);
    const WiderScalar av = d.energy.c[1] / v;
    const WiderScalar avv = 2 * d.energy.c[2] / v;
    const WiderScalar p = rt * (rho - av), slope = rt * (1 + v * avv);
    const WiderScalar curve = -rt * v * (6 * d.energy.c[3] + 4 * d.energy.c[2]);
    if (!wide_math::isfinite(p) || !wide_math::isfinite(slope) || !wide_math::isfinite(curve))
        throw std::runtime_error("nonfinite wider pressure evaluation");
    const double site = double(rt) * d.gradient_error;
    scope.probe("wider_pressure_point", {double(rho), double(p), double(slope), site});
    if (d.refinement) scope.finish(*d.refinement);
    return {rho, p, slope, curve, double(pressure_rounding(rt, rho, av)) + site, site,
        d.refinement, d.first_failure};
}

std::vector<WiderScalar> normalized_wider(const std::vector<double>& x) {
    std::vector<WiderScalar> fractions(x.begin(), x.end());
    const auto total = std::accumulate(fractions.begin(), fractions.end(), WiderScalar(0));
    for (auto& fraction : fractions) fraction /= total;
    return fractions;
}

struct Sample {
    double rho, pressure, slope, curvature, floor;
    std::optional<double> fold_gap{};
};
struct Crossing {
    Sample sample, low, high;
    std::size_t steps;
};
constexpr std::array dense_sentinels{0.480, 0.505, 0.530, 0.555, 0.580, 0.605,
    0.630, 0.655, 0.680, 0.705, 0.730};

std::vector<double> dense_nodes(double coefficient, double lower, double upper) {
    std::vector<double> nodes;
    for (const auto eta : dense_sentinels)
        if (const double rho = eta / coefficient; lower < rho && rho < upper) nodes.push_back(rho);
    return nodes;
}

std::vector<double> diagnostic_nodes(double upper) {
    return properties::log_nodes(std::log(policy::DENSITY_DIAGNOSTIC_LOWER.value), std::log(upper),
        static_cast<std::size_t>(policy::DENSITY_DIAGNOSTIC_NODES.value) - 1);
}

struct DenseFolds {
    Crossing downward, upward;
    double outer_pressure;
};

constexpr auto secondary_cause = "increasing branch beyond a separate high-packing-fraction spinodal pair";
struct BudgetExhausted : std::runtime_error {
    BudgetExhausted() : std::runtime_error("density diagnostic budget exhausted") {}
};

bool association_failure(const std::exception &error) {
    const auto *failure = dynamic_cast<const core::ConvergenceFailure *>(&error);
    return failure && failure->record.criterion
           && failure->record.criterion->name == std::string_view(policy::ASSOCIATION_RESIDUAL.name);
}

struct Isotherm {
    PressureSeries &series;
    double target, rt, cap;
    DensityDiagnosticRequest request;
    DensityDiagnostics result;
    core::Scope &scope;
    std::map<double, std::tuple<Taylor<3>, double, std::vector<double>>> samples;
    DensityScanCache *scan_cache;
    properties::DensityLoopWitnesses loop;
    bool subdivide = false;
    bool has_marginal_fold = false;
    bool replay_pressure = false;
    std::optional<DenseFolds> secondary;
    std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();

    Isotherm(PressureSeries &preparation, double p, core::Scope &trace, DensityScanCache *cache = nullptr)
        : series(preparation), target(p), rt(GAS_CONSTANT_J_PER_MOL_K * series.temperature), cap(series.cap()),
          scope(trace), scan_cache(cache) {}

    std::array<double, 2> domain = properties::density_search_domain(series.temperature, target, cap);

    double difference(const Sample &point) const { return point.fold_gap.value_or(point.pressure - target); }
    double reduced(const Sample &point) const { return difference(point) / (point.rho * rt); }
    double residual_slope(const Sample &point) const {
        return (point.slope - difference(point) / point.rho) / (point.rho * rt);
    }
    double tolerance() const { return series.model.solver_options().value(policy::density); }
    void charge() {
        if (result.evaluations >= request.max_evaluations ||
            (request.max_seconds &&
             std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count() >= *request.max_seconds))
            throw BudgetExhausted();
        ++result.evaluations;
    }

    Sample at(double rho, const std::vector<double> *seed = nullptr, std::vector<double> *sites = nullptr) {
        Taylor<3> energy;
        double floor;
        if (const auto found = samples.find(rho); !seed && found != samples.end()) {
            std::tie(energy, floor, std::ignore) = found->second;
            if (sites) *sites = std::get<2>(found->second);
        } else {
            charge();
            // Only this search's samples determine its mesh and evaluation budget.
            auto *memo = !seed && !series.failure ? scan_cache : nullptr;
            const DensityScanCache::Sample *cached = nullptr;
            if (memo) {
                const auto found = memo->nodes.find(rho);
                if (found != memo->nodes.end() && (!sites || found->second.sites))
                    cached = &found->second;
            }
            if (cached) {
                energy = cached->energy;
                floor = cached->floor;
                if (sites) *sites = *cached->sites;
            } else {
                std::vector<Taylor<3>> coefficients;
                energy = series.energy<3>(1 / rho, series.total, floor, sites ? &coefficients : nullptr, seed);
                if (!all_finite(energy.c)) throw std::runtime_error("nonfinite density evaluation");
                if (sites) {
                    sites->clear();
                    for (const auto &site : coefficients)
                        sites->insert(sites->end(), site.c.begin(), site.c.begin() + 3);
                }
                if (memo && !series.failure)
                    memo->nodes.insert_or_assign(rho, DensityScanCache::Sample{
                        energy, floor, sites ? std::optional{*sites} : std::nullopt});
            }
            if (!seed && !series.failure)
                samples.try_emplace(rho, energy, floor, sites ? *sites : std::vector<double>{});
        }
        const double squared = rho * rho, avv = 2 * energy.c[2], slope_term = avv / squared;
        const Sample point{rho, rt * (rho - energy.c[1]), rt * (1 + slope_term),
                           -rt * (6 * energy.c[3] / (squared * squared) + 2 * avv / (squared * rho)), floor};
        if (!std::isfinite(point.pressure) || !std::isfinite(point.slope))
            throw std::runtime_error("nonfinite density evaluation");
        return point;
    }

    // At fixed T,x (A2-A3)/r is quartic for DD and QQ, cubic for DQ.
    // Split its derivative at the roots of its second derivative. Each monotone
    // interval then contains at most one turning point of the denominator.
    void require_polar_interval(double lo, double hi) const {
        const auto &p = series.model.parameters();
        if (lo == hi || (p.dipole_count.empty() && p.quadrupole_count.empty())) return;
        Taylor<4> rho((lo + hi) / 2);
        rho.c[1] = (hi - lo) / 2;
        const auto r = rho * NUMBER_DENSITY_PER_ANGSTROM3;
        const auto terms = multipole_helmholtz(series.temperature, r, packing_fraction_from_geometry(rho, series.moments.packing[3]),
                                               series.x, p, p.groups ? p.sigma_constant : series.geometry.sigma);
        const auto check = [&](const char *family, const PolarTerm<Taylor<4>> &term) {
            if (term.a2.c[0] == 0 && term.a3.c[0] == 0) return; // absent support
            const auto h = ((term.a2 - term.a3) / r).c;
            if (std::abs(h[0]) > std::abs(h[1]) + std::abs(h[2]) + std::abs(h[3]) + std::abs(h[4])) return;
            const auto value = [&](double u) { return (((h[4]*u + h[3])*u + h[2])*u + h[1])*u + h[0]; };
            const auto test = [&](double u) {
                if (u < -1 || u > 1 || sign(value(u)) == sign(h[0])) return;
                std::ostringstream out;
                out.precision(17);
                out << family << " Pade pole bracket [" << lo << ", " << hi << "] support=";
                for (double x : series.x) out << (x > 0);
                out << " T=" << series.temperature << " rho_m=" << rho.c[0] << " A_2=" << term.a2.c[0]
                    << " A_3=" << term.a3.c[0] << " denominator=" << term.a2.c[0] - term.a3.c[0];
                throw core::FluidDomainError(out.str());
            };
            test(-1);
            test(1);
            const auto slope = [&](double u) { return ((4*h[4]*u + 3*h[3])*u + 2*h[2])*u + h[1]; };
            std::array<double, 4> cuts{-1, 1, 1, 1};
            const double a = 6*h[4], b = 3*h[3], c = h[2];
            const double discriminant = b*b - 4*a*c;
            if (discriminant >= 0) {
                const double q = -0.5 * (b + std::copysign(std::sqrt(discriminant), b));
                if (a != 0) cuts[1] = std::clamp(q / a, -1., 1.);
                if (q != 0) cuts[2] = std::clamp(c / q, -1., 1.);
                if (cuts[2] < cuts[1]) std::swap(cuts[1], cuts[2]);
            }
            for (std::size_t i = 1; i < cuts.size(); ++i) {
                double left = cuts[i-1], right = cuts[i];
                if (left == right) continue;
                test(right);
                const int side = sign(slope(left));
                if (side * sign(slope(right)) >= 0) continue;
                for (;;) {
                    const double mid = left + (right - left) / 2;
                    test(mid);
                    if (mid == left || mid == right || slope(mid) == 0) break;
                    if (sign(slope(mid)) == side) left = mid;
                    else right = mid;
                }
            }
        };
        check("DQ", terms.dq);
        check("QQ", terms.qq);
        check("DD", terms.dd);
    }

    Crossing crossing(Sample low, Sample high, bool fold, bool refine, bool strict_width) {
        require_polar_interval(low.rho, high.rho);
        const auto value = [&](const Sample &point) {
            return fold ? point.slope : difference(point);
        };
        const bool checked_enclosure = !strict_width && !fold && subdivide &&
            !series.model.parameters().site_component.empty();
        // After a structural contradiction, an in-tolerance sample does not
        // by itself certify a crossing when association pressure is ill-conditioned.
        const auto side = [&](const Sample &point) {
            return checked_enclosure && std::abs(reduced(point)) <= tolerance() ? 0 : sign(value(point));
        };
        for (std::size_t k = 0;; ++k) {
            const auto best = std::abs(value(low)) <= std::abs(value(high)) ? low : high;
            if (!refine || value(best) == 0 ||
                (strict_width && high.rho - low.rho <= request.density_tolerance &&
                 std::log(high.rho / low.rho) <= request.log_tolerance))
                return {best, low, high, k};
            const double middle = low.rho + (high.rho - low.rho) / 2;
            if (!strict_width && fold && std::abs(best.slope) <= policy::DENSITY_STRUCTURE_ROUNDOFF.value * rt)
                return {best, low, high, k};
            if (!strict_width && !fold && std::abs(reduced(best)) <= tolerance() &&
                std::abs(difference(best) / best.slope) <=
                    std::min(tolerance(), std::sqrt(std::numeric_limits<double>::epsilon())) * best.rho &&
                (!checked_enclosure || (high.rho - low.rho) * std::abs(residual_slope(best)) <= tolerance()))
                return {best, low, high, k};
            if (k == max_steps || middle == low.rho || middle == high.rho) {
                if (checked_enclosure && !(side(low) < 0 && side(high) > 0 &&
                    low.slope > 0 && high.slope > 0 && std::nextafter(low.rho, high.rho) == high.rho))
                    throw std::runtime_error("density root bracket unresolved within the search budget");
                if (!strict_width) return {best, low, high, k};
                throw std::runtime_error("density diagnostic bracket unresolved within search budget");
            }
            const double slope = fold ? best.curvature : best.slope;
            const bool from_lower = best.rho == low.rho;
            const double next = checked_enclosure && side(best) == 0
                ? best.rho + std::copysign(0.25 * tolerance() / std::abs(residual_slope(best)), from_lower ? 1.0 : -1.0)
                : best.rho - value(best) / slope;
            const auto trial = at(properties::safeguarded_step(low.rho, high.rho, next));
            const bool replace_upper = checked_enclosure && side(best) == 0 ? from_lower
                : checked_enclosure && side(trial) == 0 ? !from_lower : side(trial) != side(low);
            (replace_upper ? high : low) = trial;
        }
    }

    DensityDiagnosticPoint row(const Sample &point, double lo, double hi, bool fold = false) const {
        const double eta = series.model.parameters().ideal_gas
                               ? 0
                               : point.rho * series.moments.packing[3] * (PI / 6.0) * NUMBER_DENSITY_PER_ANGSTROM3;
        return {point.rho,
                lo,
                hi,
                eta,
                point.pressure,
                point.slope,
                fold ? point.slope / rt : difference(point),
                fold ? 0 : sign(point.slope),
                false,
                true,
                {},
                {},
                0, 0, point.curvature, {}, {}};
    }

    void witness(const Sample &point, bool fold = false) {
        if (point.slope >= 0) return;
        // Keep the sampled interior witness for starts that use its pressure.
        // A localized fold endpoint is only evidence about the outer sides.
        if (!fold && !loop.negative_slope_density) loop.negative_slope_density = point.rho;
        if (!loop.first_negative_slope_density || point.rho < *loop.first_negative_slope_density)
            loop.first_negative_slope_density = point.rho;
        if (!loop.last_negative_slope_density || point.rho > *loop.last_negative_slope_density)
            loop.last_negative_slope_density = point.rho;
    }

    bool marginal_fold(Sample &point) {
        const double limit = tolerance() * point.rho * rt;
        const double gap = std::abs(difference(point));
        const double roundoff = policy::DENSITY_STRUCTURE_ROUNDOFF.value *
            (std::abs(point.pressure) + target);
        if (gap > limit + roundoff && !(subdivide && series.model.parameters().site_component.empty())) return false;
        charge();
        [[maybe_unused]] const core::ScopedX87Precision precision;
        using Wide = WiderScalar;
        const Wide rho = point.rho, gas = GAS_CONSTANT_J_PER_MOL_K, temperature = series.temperature;
        const std::vector<Wide> x(series.x.begin(), series.x.end());
        const auto energy = series.model.isothermal(temperature, 1 / rho, x);
        const auto wide_gap = gas * temperature * (rho - energy.gradient[1]) - Wide(target);
        point.fold_gap = static_cast<double>(wide_gap);
        const bool marginal = std::abs(*point.fold_gap) <= limit;
        if (marginal)
            scope.probe("density_marginal_fold", {point.rho, point.pressure - target, *point.fold_gap, limit});
        return marginal;
    }

    Crossing publish(Sample a, Sample b, bool fold, bool diagnostics, std::vector<Crossing> &roots) {
        try {
            const auto found = crossing(a, b, fold, diagnostics ? request.refine : fold, diagnostics);
            if (!fold) roots.push_back(found);
            if (diagnostics) {
                auto entry = row(found.sample, found.low.rho, found.high.rho, fold);
                if (fold) {
                    entry.slope_sign_below = sign(a.slope);
                    entry.slope_sign_above = sign(b.slope);
                }
                entry.stop = (fold ? found.sample.slope : difference(found.sample)) == 0 ? "exact_numerical_zero"
                                                                                         : "bracket_tolerance";
                (fold ? result.spinodals : result.pressure_roots).push_back(std::move(entry));
            }
            return found;
        } catch (const std::exception &error) {
            auto entry = row(a, a.rho, b.rho, fold);
            entry.stop = "unresolved_bracket";
            entry.cause = error.what();
            result.unresolved.push_back(std::move(entry));
            throw;
        }
    }

    bool contradicts_order(Sample a, Sample b) const {
        const auto curvature_radius = [&](const Sample &point) {
            return policy::DENSITY_STRUCTURE_ROUNDOFF.value *
                   (std::abs(point.curvature) + 4 * (rt + std::abs(point.slope)) / point.rho);
        };
        const auto ca = curvature_radius(a), cb = curvature_radius(b);
        const bool convex_a = a.curvature > ca, convex_b = b.curvature > cb;
        const bool concave_a = a.curvature < -ca, concave_b = b.curvature < -cb;
        const bool apart = b.rho - a.rho > policy::DENSITY_SLOPE_SEPARATION.value * b.rho;
        const double reversal = concave_a ? b.slope - a.slope : a.slope - b.slope;
        const double radius = policy::DENSITY_STRUCTURE_ROUNDOFF.value *
                              (4 * rt + std::abs(a.slope) + std::abs(b.slope));
        return (convex_a && concave_b) ||
               (apart && ((convex_a && convex_b) || (concave_a && concave_b)) && reversal > radius);
    }

    using Folds = std::vector<std::pair<double, bool>>;

    template<class Record>
    std::optional<Sample> slope_reversal(Sample lo, Sample hi, const Record &record, bool sentinel) {
        const double slope = lo.slope;
        for (std::size_t k = 0; k < max_steps; ++k) {
            const double mid = lo.rho + (hi.rho - lo.rho) / 2;
            if (mid == lo.rho || mid == hi.rho) break;
            const auto tested = at(mid);
            record(tested);
            if (tested.slope * slope <= 0) return tested;
            if (sentinel && std::abs(tested.slope) <= policy::DENSITY_STRUCTURE_ROUNDOFF.value *
                (2 * rt + std::abs(tested.slope))) return tested;
            if ((!subdivide || sentinel) && std::abs(tested.slope) >
                std::max(std::abs(lo.curvature), std::abs(hi.curvature)) * (hi.rho - lo.rho))
                break;
            (tested.curvature * lo.curvature > 0 ? lo : hi) = tested;
        }
        return {};
    }

    void cell(Sample a, Sample b, bool diagnostics, std::vector<Crossing> &roots, bool adaptive, Folds &folds) {
        const auto cross = [&](Sample lo, Sample hi) {
            if (sign(difference(lo)) * sign(difference(hi)) < 0) publish(lo, hi, false, diagnostics, roots);
        };
        if (!diagnostics) subdivide |= contradicts_order(a, b);
        if (diagnostics ? a.slope * b.slope < 0 : (a.slope > 0) != (b.slope > 0)) {
            const bool rises = a.slope > 0;
            auto fold = publish(a, b, true, diagnostics, roots);
            witness(rises ? fold.high : fold.low, true);
            const bool marginal = !diagnostics && marginal_fold(fold.sample);
            has_marginal_fold |= marginal;
            if (!diagnostics) folds.emplace_back(fold.sample.rho, marginal);
            if (diagnostics && (!request.refine || !request.adaptive))
                cross(a, b);
            else if (!marginal) {
                if (rises || diagnostics) cross(a, fold.sample);
                if (!rises || diagnostics) cross(fold.sample, b);
            }
            return;
        }
        if (adaptive && a.curvature * a.slope < 0 && b.curvature * b.slope > 0) {
            const auto tested = slope_reversal(a, b, [&](const Sample &point) {
                if (diagnostics) {
                    auto entry = row(point, point.rho, point.rho);
                    entry.declared = false;
                    entry.linked = true;
                    result.samples.push_back(std::move(entry));
                }
            }, false);
            if (tested) {
                const auto before = folds.size();
                cell(a, *tested, diagnostics, roots, false, folds);
                cell(*tested, b, diagnostics, roots, false, folds);
                if (a.slope > 0 && !loop.negative_slope_density && folds.size() == before + 2) {
                    // Seed from inside both boundaries when the first negative sample is near a fold.
                    const double lo = folds[before].first, hi = folds.back().first;
                    witness(at(lo + (hi - lo) / 2));
                }
                witness(*tested);
                return;
            }
        }
        if (diagnostics || (a.slope >= 0 && b.slope >= 0)) cross(a, b);
    }

    std::vector<Crossing> scan(const std::vector<double> &nodes, bool diagnostics) {
        scope.probe("density_scan_input",
                    {series.temperature, target, nodes.front(), nodes.back(), double(nodes.size() - 1)});
        std::vector<Crossing> roots;
        Folds folds;
        has_marginal_fold = false;
        std::optional<Sample> previous;
        std::string interruptions;
        for (std::size_t index = 0; index < nodes.size(); ++index) {
            const auto rho = nodes[index];
            std::optional<Sample> point;
            try {
                point = at(rho);
            } catch (const BudgetExhausted &) {
                throw;
            } catch (const std::exception &error) {
                retain_density_failure(series.failure, error, "density scan");
                const bool association = association_failure(error);
                scope.probe(association && !diagnostics ? "density_scan_skip" : "density_scan_failure",
                            {rho, static_cast<double>(index), 0}, static_cast<std::uint32_t>(index), error.what());
                if (diagnostics) {
                    DensityDiagnosticPoint entry;
                    entry.molar_density = entry.lower = entry.upper = rho;
                    entry.cause = error.what();
                    result.samples.push_back(std::move(entry));
                } else if (!association && interruptions.empty()) {
                    scope.probe("structured_broken", {rho}, 0, error.what());
                    if (dynamic_cast<const BulkPermittivityDomainError *>(&error))
                        throw DensityStructureError(error.what(), series.failure);
                    throw;
                } else {
                    interruptions += "node " + std::to_string(index) + " rho " + core::optional_number(rho)
                                   + ": " + error.what() + "\n";
                    if (!association)
                        throw DensityStructureError("density scan interrupted by association: " + interruptions, series.failure);
                }
                previous.reset();
                continue;
            }
            if (previous) require_polar_interval(previous->rho, rho);
            scope.probe("density_scan_point", {rho, reduced(*point), point->slope, double(bool(previous))});
            if (!interruptions.empty()) {
                previous = point;
                continue;
            }
            if (diagnostics) {
                auto entry = row(*point, rho, rho);
                entry.linked = bool(previous);
                result.samples.push_back(std::move(entry));
                if (previous && sign(difference(*previous)) * sign(difference(*point)) < 0)
                    result.declared_brackets.push_back({previous->rho, rho, difference(*previous), difference(*point)});
            }
            if (point->slope == 0 && diagnostics) publish(*point, *point, true, diagnostics, roots);
            if (difference(*point) == 0 && (diagnostics || point->slope > 0))
                publish(*point, *point, false, diagnostics, roots);
            if (previous) cell(*previous, *point, diagnostics, roots, !diagnostics && request.adaptive, folds);
            witness(*point);
            previous = point;
        }
        if (!interruptions.empty())
            throw DensityStructureError("density scan interrupted by association: " + interruptions, series.failure);
        if (!diagnostics) roots.erase(std::remove_if(roots.begin(), roots.end(), [&](const Crossing &root) {
            const double interior = root.low.rho + (root.high.rho - root.low.rho) / 2;
            const auto next = std::lower_bound(folds.begin(), folds.end(), interior,
                [](const auto &fold, double rho) { return fold.first < rho; });
            return (next != folds.end() && next->second) || (next != folds.begin() && std::prev(next)->second);
        }), roots.end());
        if (diagnostics && request.adaptive) {
            const auto &rows = result.samples;
            std::array<std::size_t, 2> minima{};
            for (std::size_t i = 1; i + 1 < rows.size(); ++i) {
                const auto slope = rows[i].pressure_density_derivative;
                auto &minimum = minima[rows[i].packing_fraction >= dense_sentinels.front()];
                if (rows[i].linked && rows[i + 1].linked && slope > 0 &&
                    slope <= std::min(rows[i - 1].pressure_density_derivative, rows[i + 1].pressure_density_derivative) &&
                    (!minimum || slope < rows[minimum].pressure_density_derivative)) minimum = i;
            }
            for (const auto minimum : minima) if (minimum) {
                const auto lo = rows[minimum - 1].molar_density, hi = rows[minimum + 1].molar_density;
                try {
                    cell(at(lo), at(hi), true, roots, true, folds);
                } catch (const BudgetExhausted &error) {
                    if (result.unresolved.empty()) {
                        DensityDiagnosticPoint entry;
                        entry.lower = lo;
                        entry.upper = hi;
                        entry.stop = "unresolved_slope_search";
                        entry.cause = error.what();
                        result.unresolved.push_back(std::move(entry));
                    }
                    throw;
                }
            }
        }
        std::sort(roots.begin(), roots.end(), [](const auto &a, const auto &b) { return a.sample.rho < b.sample.rho; });
        return roots;
    }

    bool in_dense_band(double rho) const {
        return rho * series.packing_coefficient() >= dense_sentinels.front();
    }

    void retain_secondary_witness() {
        const auto &minimum = secondary->upward.sample;
        const double gap = minimum.pressure - target;
        const double limit = tolerance() * minimum.rho * rt + rt * minimum.floor +
            properties::pressure_roundoff(rt, minimum.rho, minimum.rho - minimum.pressure / rt);
        const auto &charge = series.model.parameters().charge_number;
        // Below the remote pressure minimum, neutral primary crossings keep
        // their ordinary side witness. Charged condensed admission uses both loops.
        if (gap > limit) {
            bool charged = false;
            for (std::size_t c = 0; c < charge.size(); ++c)
                charged |= charge[c] != 0 && series.x[c] > 0;
            if (!charged) return;
        }
        witness(secondary->upward.low, true);
    }

    Sample dense_sample(double rho) {
        try {
            return at(rho);
        } catch (const core::ConvergenceFailure &error) {
            if (error.record.stop != core::Stop::converged_to_floor || !association_failure(error)) throw;
            retain_density_failure(series.failure, error, "dense spinodal sentinel");
            // Keep the cell connected by evaluating the same node in wider arithmetic.
            charge();
            const auto point = properties::wider_pressure(series.model, series.temperature, rho, series.composition);
            if (!point.association_refinement || !(point.association_refinement->residual <= error.record.criterion->value) ||
                !std::isfinite(point.uncertainty) || !std::isfinite(point.pressure) || !std::isfinite(point.slope))
                throw;
            return {rho, point.pressure, point.slope, point.curvature, point.site_uncertainty / rt};
        }
    }

    void inspect_dense(double lower, double upper, const std::vector<Sample> &normal, bool anchored) {
        const std::size_t before = scope.on() ? result.evaluations : 0;
        const auto coefficient = series.packing_coefficient();
        auto nodes = dense_nodes(coefficient, lower, upper);
        if (upper * coefficient < dense_sentinels.front()) return;
        nodes.push_back(upper);
        for (auto i = samples.lower_bound(std::max(lower, dense_sentinels.front() / coefficient));
            i != samples.end() && i->first < upper; ++i) nodes.push_back(i->first);
        for (const auto &point : normal)
            if (in_dense_band(point.rho) && point.rho < upper) nodes.push_back(point.rho);
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
        std::vector<Sample> dense;
        try {
            for (const auto rho : nodes) {
                const auto known = std::find_if(normal.begin(), normal.end(), [&](const Sample &p) { return p.rho == rho; });
                dense.push_back(known == normal.end() ? dense_sample(rho) : *known);
                if (!std::isfinite(dense.back().curvature))
                    throw DensityStructureError("nonfinite dense pressure curvature", series.failure);
            }
            scope.probe("density_spinodal_sentinel", {dense.front().rho, dense.back().rho, double(result.evaluations - before)});
            auto down = std::adjacent_find(dense.begin(), dense.end(), [](Sample a, Sample b) {
                return a.slope > 0 && b.slope < 0;
            });
            if (down == dense.end()) {
                auto minimum = dense.end();
                for (auto a = dense.begin(); std::next(a) != dense.end(); ++a) {
                    const auto b = std::next(a);
                    if (a->slope > 0 && b->slope > 0 && a->curvature < 0 && b->curvature > 0 &&
                        (minimum == dense.end() || std::min(a->slope, b->slope) <
                            std::min(minimum->slope, std::next(minimum)->slope))) minimum = a;
                }
                if (minimum != dense.end()) {
                    if (const auto tested = slope_reversal(*minimum, *std::next(minimum), [](Sample) {}, true)) {
                        if (std::abs(tested->slope) <= policy::DENSITY_STRUCTURE_ROUNDOFF.value *
                            (2 * rt + std::abs(tested->slope)))
                            throw DensityStructureError("unresolved tangent high-density spinodal", series.failure, true);
                        down = std::prev(dense.insert(std::next(minimum), *tested));
                    }
                }
            }
            if (down == dense.end()) return;
            const auto up = std::adjacent_find(std::next(down), dense.end(), [](Sample a, Sample b) {
                return a.slope < 0 && b.slope > 0;
            });
            if (up == dense.end()) {
                // An unflanked negative interval cannot establish an outer increasing branch.
                witness(dense.back());
                return;
            }
            auto first = loop.outer(DensityBranch::Vapor);
            if (!first || *first >= down->rho) {
                for (const auto &point : normal)
                    if (point.rho < down->rho && point.slope < 0) witness(point);
                first = loop.outer(DensityBranch::Vapor);
            }
            if (!first || *first >= down->rho) {
                const double seed = 0.133 / coefficient;
                if (lower < seed && seed < down->rho) witness(at(seed));
                first = loop.outer(DensityBranch::Vapor);
            }
            if (!first || *first >= down->rho) return;
            auto falling = crossing(*down, *std::next(down), true, true, true);
            auto rising = crossing(*up, *std::next(up), true, true, true);
            if (!(falling.high.rho < rising.low.rho && falling.sample.pressure > rising.sample.pressure))
                throw DensityStructureError("unresolved high-density spinodal pair", series.failure, true);
            secondary = DenseFolds{falling, rising, dense.back().pressure};
            loop.first_negative_slope_density = first;
            retain_secondary_witness();
            scope.probe("density_secondary_folds", {falling.sample.rho, falling.sample.pressure,
                rising.sample.rho, rising.sample.pressure, double(result.evaluations - before)});
        } catch (const std::exception &error) {
            retain_density_failure(series.failure, error, "dense spinodal sentinel");
            scope.probe("density_spinodal_unresolved", {double(result.evaluations - before)}, 0, error.what());
            if (anchored || !normal.empty())
                throw DensityStructureError("high-density spinodal screening unresolved: " + std::string(error.what()),
                    series.failure);
        }
    }

    bool screened(double rho) const {
        return secondary && rho > secondary->upward.sample.rho;
    }

    std::string secondary_evidence() const {
        return "; downward fold=" + core::optional_number(secondary->downward.sample.rho) +
               " mol/m3; upward fold=" + core::optional_number(secondary->upward.sample.rho) + " mol/m3";
    }

    properties::PressurePoint polish(const Sample& start, double lower, double upper,
        std::size_t& steps, std::optional<DensityPressureWitness>& witness, std::string& cause) {
        using Real = WiderScalar;
        [[maybe_unused]] const core::ScopedX87Precision precision;
        const auto x = normalized_wider(series.composition);
        const auto f = [&](const WidePressure& p) { return p.pressure - Real(target); };
        const auto evaluate = [&](Real rho) {
            charge();
            auto p = wide_pressure(series.model, Real(series.temperature), rho, x);
            core::retain_first(series.failure, p.first_failure);
            return p;
        };
        const auto adjacent = [](double a, double b) { return a < b && std::nextafter(a, b) == b; };
        const auto connected = [](const WidePressure& a, const WidePressure& b) {
            const Real width = wide_math::abs(b.density - a.density);
            return std::min(a.slope, b.slope) >
                width * std::max(wide_math::abs(a.curvature), wide_math::abs(b.curvature));
        };
        auto point = evaluate(Real(start.rho));
        auto best = point.exported();
        std::map<double, WidePressure> exports{{start.rho, point}};
        const auto published = [&](double rho) -> const WidePressure& {
            if (auto at = exports.find(rho); at != exports.end()) return at->second;
            const auto& sampled = exports.emplace(rho, evaluate(Real(rho))).first->second;
            const auto endpoint = sampled.exported();
            if (sampled.slope > 0 && std::abs(endpoint.pressure - target) < std::abs(best.pressure - target))
                best = endpoint;
            return sampled;
        };
        std::optional<WidePressure> left, right;
        for (; steps < max_steps; ++steps) {
            if (!(point.slope > 0)) break;
            const auto residual = f(point);
            if (residual <= 0) left = point;
            if (residual >= 0) right = point;
            Real next = point.density - residual / point.slope;
            if (left && right && !(next > left->density && next < right->density))
                next = (left->density + right->density) / 2;
            const double rho = double(point.density);
            const double proposed = double(next);
            if (proposed == rho || (left && right && adjacent(double(left->density), double(right->density)))) {
                const auto& center = published(rho);
                if (f(center) == 0) return center.exported();
                const double neighbor = std::nextafter(rho, f(center) < 0 ? INFINITY : -INFINITY);
                if (!(neighbor >= lower && neighbor <= upper)) break;
                const auto& other = published(neighbor);
                const auto& a = center.density < other.density ? center : other;
                const auto& b = center.density < other.density ? other : center;
                if (f(a) <= 0 && f(b) >= 0 && connected(a, b)) {
                    const auto lo = a.exported(), hi = b.exported();
                    const auto lower_closure = properties::pressure_closure(lo, rt, target, tolerance());
                    const auto upper_closure = properties::pressure_closure(hi, rt, target, tolerance());
                    const bool left_best = std::abs(lower_closure.signed_residual_pa)
                        <= std::abs(upper_closure.signed_residual_pa);
                    if (lower_closure.requested_tolerance_met || upper_closure.requested_tolerance_met)
                        return lower_closure.requested_tolerance_met &&
                            (!upper_closure.requested_tolerance_met || left_best) ? lo : hi;
                    witness = properties::pressure_witness(lo, hi, rt, target, tolerance());
                    if (!witness)
                        cause = "wider pressure uncertainty or local pressure step leaves the density floor unresolved";
                    scope.probe("wider_density_bracket", {lo.density, hi.density, lo.pressure - target,
                        hi.pressure - target, lo.uncertainty, hi.uncertainty}, steps);
                    return left_best ? lo : hi;
                }
                next = other.density;
            }
            if (!(next >= Real(lower) && next <= Real(upper)) || next == point.density) break;
            const auto trial = Real(double(next)) == next ? published(double(next)) : evaluate(next);
            if (!connected(point, trial)) break;
            point = trial;
        }
        cause = steps == max_steps ? "wider density refinement reached its iteration limit"
                                  : "wider density refinement did not resolve a connected pressure bracket";
        return best;
    }

    DensityRoot root(const Crossing &bracket, DensityBranch branch,
                     std::optional<std::pair<double, double>> anchor_window = {}) {
        const auto refined =
            bracket.low.rho == bracket.high.rho ? bracket : crossing(bracket.low, bracket.high, false, true, false);
        const auto &point = refined.sample;
        scope.probe("density_selected_bracket", {bracket.low.rho, bracket.high.rho, refined.low.rho, refined.high.rho});
        if (!(point.slope > 0)) throw DensityStructureError("pressure crossing has nonpositive slope", series.failure);
        const bool ideal = series.model.parameters().ideal_gas;
        const double uncertainty = ideal ? 0.0
            : properties::pressure_roundoff(rt, point.rho, point.rho - point.pressure / rt) + rt * point.floor;
        properties::PressurePoint endpoint{point.rho, point.pressure, point.slope, point.curvature, uncertainty,
            rt * point.floor, {}, {}};
        std::optional<DensityPressureWitness> witness;
        std::string cause;
        std::size_t steps = 0;
        bool replayed = false;
        if (!ideal && (replay_pressure || properties::pressure_publication_replay(endpoint, rt, tolerance()) ||
            std::abs(difference(point)) + uncertainty >= properties::pressure_limit(point.rho, rt, target, tolerance()))) {
            // The sampled binary64 signs can straddle a shifted crossing. Re-establish
            // the local cell in wider arithmetic without crossing an observed unstable sample.
            const auto [domain_lower, domain_upper] = domain;
            double lo = domain_lower, hi = domain_upper;
            if (const auto first = loop.outer(DensityBranch::Vapor); first && *first > point.rho) hi = *first;
            if (const auto last = loop.outer(DensityBranch::Liquid); last && *last < point.rho) lo = *last;
            auto [lower, upper] = anchor_window.value_or(std::pair{lo, hi});
            if (secondary && point.rho < secondary->downward.sample.rho)
                upper = std::min(upper, secondary->downward.low.rho);
            try {
                endpoint = polish(point, lower, upper, steps, witness, cause);
                replayed = true;
            } catch (const std::exception& error) {
                retain_density_failure(series.failure, error, "wider density pressure");
                cause = error.what();
            }
        }
        core::retain_first(series.failure, endpoint.first_numerical_failure);
        auto closure = properties::pressure_closure(endpoint, rt, target, tolerance());
        closure.witness = witness;
        DensityRoot value{endpoint.density, closure.signed_residual_pa, endpoint.slope, {}, branch, {},
            loop, series.failure, {}, closure, replayed};
        auto &record = value.convergence;
        core::stopping_criterion(record, series.model.solver_options(), policy::density);
        record.residual = std::abs(closure.signed_residual_pa) / (endpoint.density * rt);
        record.floor = endpoint.site_uncertainty / (endpoint.density * rt);
        record.amplification = endpoint.density * rt / endpoint.slope;
        record.evaluations = result.evaluations;
        record.iterations = bracket.steps + refined.steps + steps;
        density_conditioning(record, endpoint.density, endpoint.slope / (endpoint.density * rt), true);
        value.rank_records.push_back(*record.rank);
        record.stop = properties::classify_pressure(endpoint, closure, *record.criterion, rt, steps == max_steps);
        if (record.stop == core::Stop::converged_to_floor) {
            record.cause = "pressure closure limited by adjacent representable densities";
        } else if (record.stop != core::Stop::converged) {
            record.cause = cause.empty() ? "pressure closure criterion unresolved" : std::move(cause);
            core::retain_first(value.first_numerical_failure, std::optional{record});
        }
        return value;
    }

    DensityRoot anchored(double start, DensityBranch branch, double lower, double upper) {
        const double domain_lower = lower, domain_upper = upper;
        const double window = policy::DENSITY_ANCHOR_LOG_WINDOW.value, center = std::log(start);
        lower = std::exp(std::max(std::log(lower), center - window));
        upper = std::exp(std::min(std::log(upper), center + window));
        if (!series.model.parameters().contact_distance_angstrom.empty()) {
            lower = std::max(lower, domain_lower);
            upper = std::min(upper, domain_upper);
        }
        const auto window_bounds = std::pair{lower, upper};
        const auto anchor = at(start);
        bool inspected = false;
        const auto check = [&](double candidate) {
            if (screened(start) || screened(candidate))
                throw DensityStructureError("density anchor on screened secondary liquid branch; anchor=" +
                    core::optional_number(start) + " mol/m3; candidate=" + core::optional_number(candidate) +
                    " mol/m3" + secondary_evidence(), series.failure);
        };
        const auto finish = [&](const Crossing &bracket) {
            if (in_dense_band(start) || in_dense_band(bracket.high.rho) || (subdivide && in_dense_band(upper))) {
                inspect_dense(domain_lower, domain_upper, {anchor, bracket.low, bracket.high}, true);
                inspected = true;
            }
            check(bracket.sample.rho);
            const auto side = secondary && loop.density_side(DensityBranch::Unspecified, bracket.sample.rho) ==
                properties::DensitySide::BetweenLoops ? DensityBranch::Unspecified : branch;
            auto selected = root(bracket, side, window_bounds);
            check(selected.molar_density);
            return selected;
        };
        auto point = anchor;
        for (std::size_t k = 0; point.slope > 0 && k < max_steps; ++k) {
            const double step = difference(point) / point.slope;
            const double next = point.rho - step;
            if (std::abs(reduced(point)) <= tolerance() &&
                std::abs(step) <=
                    std::min(tolerance(), std::sqrt(std::numeric_limits<double>::epsilon())) * point.rho &&
                next >= lower && next <= upper) {
                const auto edge = at(point.curvature > 0 ? lower : upper);
                if (edge.slope <= 0 || sign(edge.curvature) != sign(point.curvature)) break;
                if (difference(point) == 0) return finish({point, point, point, k});
                const double derivative = residual_slope(point);
                const double beyond = next - std::copysign(0.25 * tolerance() / std::abs(derivative), step);
                if (!(beyond >= lower && beyond <= upper)) break;
                const auto far = at(beyond);
                if (far.slope <= 0 || sign(difference(point)) * sign(difference(far)) >= 0) break;
                scope.probe("density_root_bracket", {std::min(point.rho, far.rho), std::max(point.rho, far.rho)});
                // Keep a closing anchor at the same state. Polish a moved
                // density before it is used in a pressure-basis difference.
                if (k && next != point.rho && next != far.rho) {
                    const auto corrected = at(next);
                    if (corrected.slope > 0 && std::abs(difference(corrected)) < std::abs(difference(point)))
                        return finish({corrected, corrected, corrected, k + 1});
                }
                return finish({point, point, point, k});
            }
            if (next <= lower || next >= upper || !std::isfinite(next) || next == point.rho) break;
            require_polar_interval(point.rho, next);
            const auto moved = at(next);
            if (moved.slope <= 0 || at(point.rho + (next - point.rho) / 2).slope <= 0) break;
            point = moved;
        }
        auto nodes = properties::log_nodes(std::log(lower), std::log(upper),
            static_cast<std::size_t>(policy::DENSITY_ANCHOR_SCAN_INTERVALS.value));
        if (!series.model.parameters().contact_distance_angstrom.empty()) {
            nodes.front() = lower;
            nodes.back() = upper;
        }
        const auto at_start = std::lower_bound(nodes.begin(), nodes.end(), start);
        if (at_start == nodes.end() || *at_start != start) nodes.insert(at_start, start);
        const auto roots = scan(nodes, false);
        std::optional<double> disconnected;
        if (roots.size() == 1) {
            auto selected = finish(roots.front());
            const auto [lo, hi] = std::minmax(start, selected.molar_density);
            if (anchor.slope < 0 && (branch == DensityBranch::Vapor ? selected.molar_density >= start
                                                                   : selected.molar_density <= start)) disconnected = start;
            for (auto sample = samples.upper_bound(lo); !disconnected && sample != samples.end() && sample->first < hi; ++sample)
                if (at(sample->first).slope < 0) disconnected = sample->first;
            if (!disconnected) {
                scope.probe("density_root_bracket", {roots.front().low.rho, roots.front().high.rho});
                return selected;
            }
        }
        if (!inspected && in_dense_band(start)) {
            inspect_dense(domain_lower, domain_upper, {anchor, point}, true);
            if (screened(start)) check(point.rho);
        }
        auto record = core::refusal("density anchor cannot reach a unique root inside its local window");
        if (disconnected)
            record.cause = "density anchor " + core::optional_number(start) + "; unstable witness " +
                core::optional_number(*disconnected) + " mol/m3";
        core::stopping_criterion(record, series.model.solver_options(), policy::density);
        record.residual = std::abs(reduced(anchor));
        record.evaluations = result.evaluations;
        record.stop = roots.empty() ? core::Stop::left_domain : core::Stop::infeasible;
        throw core::ConvergenceFailure(record, series.failure);
    }

    void finite_domain(double lo, double hi) {
        DensityDiagnosticPoint domain;
        const auto admitted = [&](double rho) {
            try {
                if (rho >= cap) throw std::runtime_error("geometric domain exit");
                if (request.evaluation_order == DerivativeOrder::PressureSlope)
                    (void)at(rho);
                else {
                    charge();
                    const auto d =
                        series.model.evaluate(series.temperature, 1 / rho, series.x, request.evaluation_order);
                    if (!all_finite(d.gradient) || !all_finite(d.hessian))
                        throw std::runtime_error("nonfinite density evaluation");
                }
                return true;
            } catch (const BudgetExhausted &) {
                throw;
            } catch (const std::exception &e) {
                domain.cause = e.what();
                return false;
            }
        };
        if (!admitted(lo)) throw std::runtime_error(domain.cause);
        const double upper = std::min(hi, cap);
        while (lo < upper) {
            hi = std::min(2 * lo, upper);
            if (!admitted(hi)) break;
            lo = hi;
        }
        properties::finite_boundary(lo, hi, admitted);
        domain.molar_density = domain.lower = lo;
        domain.upper = hi;
        domain.stop = domain.cause.empty() ? "declared_interval_finite" : "finite_to_unavailable";
        result.finite_domain = std::move(domain);
    }
};

// The sampled single-minimum model supplies branch brackets or hands off to the scan.
struct StructuredSearch {
    struct Unresolved {};
    struct Side {
        std::optional<Sample> inner, outer;
    };

    Isotherm &iso;
    double lower, upper;
    std::vector<Sample> points;
    std::map<double, std::vector<double>> site_series;

    [[noreturn]] void fallback(const char *cause, double rho = 0) {
        iso.scope.probe("structured_broken", {rho}, 0, cause);
        throw Unresolved{};
    }

    Sample sample(double rho) {
        if (!(lower < rho && rho < upper)) fallback("outside the domain", rho);
        if (points.size() >= max_steps) fallback("sample budget", rho);
        const auto position = std::lower_bound(points.begin(), points.end(), rho,
                                               [](Sample p, double r) { return p.rho < r; });
        if (position != points.end() && position->rho == rho) fallback("repeated sample", rho);
        const bool coupled = !iso.series.model.association_plan().one_partner_per_site
                             && !iso.series.model.parameters().site_component.empty();
        std::vector<double> seed;
        if (coupled && !site_series.empty()) {
            auto near = site_series.lower_bound(rho);
            if (near == site_series.end() || (near != site_series.begin()
                && std::abs(std::log(std::prev(near)->first / rho)) <= std::abs(std::log(near->first / rho))))
                --near;
            const double dv = 1 / rho - 1 / near->first;
            const auto &x = near->second;
            for (std::size_t i = 0; i < x.size(); i += 3) {
                const double next = x[i] + dv * (x[i + 1] + dv * x[i + 2]);
                seed.push_back(next > 0 && next <= 1 ? next : x[i]);
            }
        }
        std::vector<double> sites;
        Sample point;
        try {
            point = iso.at(rho, seed.empty() ? nullptr : &seed, coupled ? &sites : nullptr);
        } catch (const BudgetExhausted &) {
            throw;
        } catch (const std::exception &error) {
            if (association_failure(error)) retain_density_failure(iso.series.failure, error, "density association");
            fallback(error.what(), rho);
        }
        if (!std::isfinite(point.curvature) || point.curvature == 0 || point.slope == 0)
            fallback("degenerate sample", rho);
        for (const auto &p : points) {
            const auto [a, b] = p.rho < rho ? std::pair{p, point} : std::pair{point, p};
            const bool apart = b.rho - a.rho > policy::DENSITY_SLOPE_SEPARATION.value * rho;
            const bool concave = a.curvature < 0;
            if (concave != (b.curvature < 0) ? !concave : apart && (concave ? a.slope <= b.slope : a.slope >= b.slope)) {
                iso.subdivide |= iso.contradicts_order(a, b);
                points.insert(position, point);
                fallback("curvature or slope order", rho);
            }
        }
        points.insert(position, point);
        if (!sites.empty()) site_series.emplace(rho, std::move(sites));
        return point;
    }

    std::optional<Sample> loop() const {
        const auto point = std::min_element(points.begin(), points.end(),
                                            [](Sample a, Sample b) { return a.slope < b.slope; });
        return point != points.end() && point->slope < 0 ? std::optional{*point} : std::nullopt;
    }

    double toward(Sample p, double past) const {
        const double excess = iso.difference(p), slope = p.slope, curve = p.curvature;
        if (std::abs(iso.reduced(p)) <= iso.tolerance()) {
            const double d = iso.residual_slope(p);
            if (std::isfinite(d) && d != 0)
                return p.rho - iso.reduced(p) / d + std::copysign(0.25 * iso.tolerance() / std::abs(d), past);
        }
        const double disc = slope * slope - 2 * excess * curve;
        if (curve > 0 && slope > 0 && disc >= 0) return p.rho - 2 * excess / (slope + std::sqrt(disc));
        return p.rho + (excess * curve <= slope * slope ? -2 * excess * slope / (2 * slope * slope - excess * curve)
                                                        : -excess / slope);
    }

    bool closed(Sample point, double width) const {
        const double d = iso.residual_slope(point);
        return iso.difference(point) == 0 || (std::abs(iso.reduced(point)) <= iso.tolerance() &&
            std::isfinite(d) && d != 0 && width * std::abs(d) <= iso.tolerance());
    }

    // The pressure tangents bound each side of an isotherm with one slope minimum.
    std::pair<double, double> envelope(bool vapor, double from, double to) const {
        std::vector<Sample> lines;
        for (auto p : points) if ((p.curvature < 0) == vapor) lines.push_back(p);
        const auto bound = [&](double rho) {
            double value = vapor ? INFINITY : -INFINITY;
            for (auto p : lines) {
                const double tangent = p.pressure + p.slope * (rho - p.rho);
                value = vapor ? std::min(value, tangent) : std::max(value, tangent);
            }
            return value;
        };
        std::pair best{bound(from), from};
        const auto inspect = [&](double rho) {
            const double value = bound(rho);
            if (vapor ? value > best.first : value < best.first) best = {value, rho};
        };
        inspect(to);
        for (std::size_t i = 0; i < lines.size(); ++i)
            for (std::size_t j = i + 1; j < lines.size(); ++j) {
                const auto [a, b] = std::pair{lines[i], lines[j]};
                const double rho = (b.pressure - a.pressure + a.slope * a.rho - b.slope * b.rho) / (a.slope - b.slope);
                if (from < rho && rho < to) inspect(rho);
            }
        return best;
    }

    Side side(bool vapor, double start, bool locate) {
        const double direction = vapor ? 1 : -1;
        const auto on_side = [&](Sample p) { return direction * p.curvature < 0; };
        const auto decided = [&](Sample p) {
            const double extremum = iso.difference(p) - (p.slope > 0 ? p.slope * p.slope / (2 * p.curvature) : 0);
            if (std::abs(extremum) <= iso.tolerance() * p.rho * iso.rt +
                policy::DENSITY_STRUCTURE_ROUNDOFF.value * (std::abs(p.pressure) + iso.target))
                fallback("pressure extremum within the tolerance", p.rho);
            return p;
        };
        for (;;) {
            std::optional<Sample> inner, outer;
            for (std::size_t i = 0; i < points.size(); ++i) {
                const auto p = points[vapor ? i : points.size() - 1 - i];
                const double excess = direction * iso.difference(p);
                if (excess >= 0 && (on_side(p) || p.slope < 0)) { inner = p; break; }
                if (excess < 0 && on_side(p) && p.slope > 0) outer = p;
            }
            const auto midpoint = [&](double rho) { return 0.5 * (rho + (vapor ? 0.0 : upper)); };
            double next = start;
            if (inner) {
                const bool stable = inner->slope > 0 && on_side(*inner);
                if (inner->slope > 0 && iso.difference(*inner) == 0) return {decided(*inner), inner};
                if (!locate && (vapor || (outer && stable))) return {decided(*inner), vapor ? std::nullopt : outer};
                if (outer) {
                    const auto a = *inner, b = *outer;
                    const double width = std::abs(a.rho - b.rho);
                    if (closed(a, width) || closed(b, width)) return {decided(a), b};
                    const auto near = std::abs(iso.difference(a)) < std::abs(iso.difference(b)) ? a : b;
                    next = near.slope > 0 ? toward(near, near.rho == a.rho ? -direction : direction) : 0;
                    if (!(std::min(a.rho, b.rho) < next && next < std::max(a.rho, b.rho))) next = (a.rho + b.rho) / 2;
                } else {
                    next = stable ? toward(*inner, -direction) : midpoint(inner->rho);
                }
            } else if (outer || std::any_of(points.begin(), points.end(),
                           [&](Sample p) { return direction * p.rho <= direction * start; })) {
                const auto convex = std::partition_point(points.begin(), points.end(), [](Sample p) { return p.curvature < 0; });
                const double end = vapor ? (convex == points.end() ? upper : convex->rho)
                                         : (convex == points.begin() ? lower : std::prev(convex)->rho);
                const auto [bound, rho] = vapor ? envelope(true, lower, end) : envelope(false, end, upper);
                if (direction * (bound - iso.target) < -iso.tolerance() * rho * iso.rt) return {};
                if (!outer) next = vapor ? 0.25 * points.front().rho : midpoint(points.back().rho);
                else {
                    next = vapor && !locate ? outer->rho - outer->slope / outer->curvature : toward(*outer, direction);
                    if (!vapor) next = std::max(next, rho);
                    else if (locate) next = std::min(next, rho);
                    if (!(direction * outer->rho < direction * next && direction * next < direction * end)
                        || std::any_of(points.begin(), points.end(), [&](Sample p) { return p.rho == next; }))
                        next = (outer->rho + end) / 2;
                }
            }
            sample(next);
        }
    }

    std::vector<Crossing> roots(DensityBranch branch, bool sibling, double start) {
        const auto packing = [&](double eta) {
            return eta / policy::CLOSE_PACKING_FRACTION.value * upper / policy::DENSITY_UPPER_FRACTION.value;
        };
        const double ideal = iso.target / iso.rt, vapor_start = std::min(ideal, packing(0.037)), liquid_start = packing(0.38);
        const bool use_start = !sibling && lower < start && start < upper;
        const bool locate_liquid = branch != DensityBranch::Vapor || sibling;
        const bool locate_vapor = branch != DensityBranch::Liquid || sibling;
        auto liquid = side(false, use_start && branch == DensityBranch::Liquid ? start : liquid_start, locate_liquid);
        if (!loop()) sample(packing(0.133));
        const double vapor_seed = use_start && branch == DensityBranch::Vapor && liquid.inner ? start : vapor_start;
        auto vapor = side(true, locate_vapor ? vapor_seed : std::min(2 * ideal, packing(0.037)), locate_vapor);
        if (!vapor.inner && liquid.inner && !locate_liquid) liquid = side(false, liquid_start, true);
        if (vapor.inner && !liquid.inner)
            vapor = StructuredSearch{iso, lower, upper, {}, {}}.side(true, vapor_start, true);
        if (!vapor.inner && !liquid.inner) fallback("neither side has a root");
        if (vapor.inner && liquid.inner && vapor.inner->rho >= liquid.inner->rho)
            fallback("side roots out of order");
        if (vapor.inner && liquid.inner) {
            if (auto p = loop()) iso.loop.negative_slope_density = p->rho;
        } else {
            while (!loop()) {
                const auto b = std::partition_point(points.begin(), points.end(), [](Sample p) { return p.curvature < 0; });
                if (b == points.begin() || b == points.end()) fallback("loop search without both sides");
                const auto a = std::prev(b);
                const double rho = (b->slope - a->slope + a->curvature * a->rho - b->curvature * b->rho) / (a->curvature - b->curvature);
                if (a->slope + a->curvature * (rho - a->rho) > 0) fallback("loop absence unresolved", rho);
                sample(a->rho < rho && rho < b->rho ? rho : (a->rho + b->rho) / 2);
            }
            const auto grid = properties::log_nodes(std::log(lower), std::log(upper),
                static_cast<std::size_t>(policy::DENSITY_BRACKET_INTERVALS.value));
            const auto negative = std::find_if(points.begin(), points.end(), [](Sample p) { return p.slope < 0; });
            const auto first = std::upper_bound(grid.begin(), grid.end(), negative == points.begin() ? lower : std::prev(negative)->rho);
            const auto past = std::upper_bound(first, grid.end(), negative->rho);
            const auto slope = [&](double rho) {
                const auto p = std::lower_bound(points.begin(), points.end(), rho, [](Sample a, double r) { return a.rho < r; });
                return p != points.end() && p->rho == rho ? p->slope : sample(rho).slope;
            };
            const auto found = std::partition_point(first, past, [&](double rho) { return slope(rho) >= 0; });
            if (found == grid.end() || slope(*found) >= 0) fallback("loop between scan nodes");
            iso.loop.negative_slope_density = *found;
        }
        std::vector<Crossing> crossings;
        for (const auto &root : {vapor, liquid}) if (root.inner) {
            const Sample a = *root.inner, b = root.outer.value_or(a);
            const auto [low, high] = std::minmax(a, b, [](Sample p, Sample q) { return p.rho < q.rho; });
            crossings.push_back({std::abs(iso.difference(low)) < std::abs(iso.difference(high)) ? low : high, low, high, 0});
        }
        return crossings;
    }
};

std::vector<Crossing> search_interval(Isotherm& iso, DensityBranch branch, bool sibling, std::optional<double> start) {
    const double lower = iso.domain[0], upper = iso.domain[1];
    const auto& model = iso.series.model;
    const double t = iso.series.temperature, p = iso.target, ideal = p / iso.rt;
    auto& scope = iso.scope;
    if (lower == upper) return iso.scan({lower}, false);
    StructuredSearch structured{iso, lower, upper, {}, {}};
    auto roots = [&] {
        try {
            return structured.roots(branch, sibling, start.value_or(0));
        } catch (const StructuredSearch::Unresolved &) {
            return std::vector<Crossing>{};
        }
    }();
    const auto reaches_dense = [&] {
        return std::any_of(roots.begin(), roots.end(), [&](const Crossing &root) { return iso.in_dense_band(root.high.rho); });
    };
    const auto sampled_dense = std::any_of(structured.points.begin(), structured.points.end(),
        [&](const Sample &point) { return iso.in_dense_band(point.rho); });
    const auto &parameters = model.parameters();
    const auto ordinary_loop = structured.loop();
    const bool cold_pure = parameters.dispersion_energy_over_k.size() == 1 && t < parameters.dispersion_energy_over_k[0];
    const bool inspected = reaches_dense() || (sampled_dense && iso.subdivide) || (cold_pure && ordinary_loop);
    if (inspected) iso.inspect_dense(lower, upper, structured.points, false);

    const auto scan = [&](double scan_upper, bool subdivide) {
        const auto intervals = static_cast<std::size_t>(policy::DENSITY_BRACKET_INTERVALS.value);
        auto nodes = properties::log_nodes(std::log(lower), std::log(scan_upper), intervals);
        nodes.front() = lower;
        nodes.back() = scan_upper;
        const auto insert = [&](double rho) {
            if (rho <= lower || rho >= scan_upper) return;
            const auto at = std::lower_bound(nodes.begin(), nodes.end(), rho);
            if (at == nodes.end() || *at != rho) nodes.insert(at, rho);
        };
        insert(ideal);
        if (start) insert(*start);
        // The structured search's liquid and loop starts also sample the dense end
        // where the logarithmic mesh alone can hide a second mechanical loop.
        const double packing_scale = iso.cap / policy::CLOSE_PACKING_FRACTION.value;
        insert(0.133 * packing_scale);
        insert(0.38 * packing_scale);
        if (subdivide) {
            scope.probe("density_full_enumeration", {lower, scan_upper});
            for (std::size_t i = 1; i < intervals / 2; ++i) insert(lower + (scan_upper - lower) * i / (intervals / 2));
        }
        return iso.scan(nodes, false);
    };
    if (roots.empty() && !iso.secondary) {
        roots = scan(upper, false);
        if (!inspected && (reaches_dense() || (cold_pure && iso.loop.negative_slope_density) ||
                          (iso.subdivide && sampled_dense))) {
            iso.inspect_dense(lower, upper, structured.points, false);
        }
        if (iso.subdivide && !iso.secondary) {
            scope.probe("structured_broken", {}, 0, "curvature or slope order");
            iso.loop = {};
            roots = scan(upper, true);
        }
    }
    if (iso.secondary) {
        const auto &down = iso.secondary->downward;
        const bool excluded = std::any_of(roots.begin(), roots.end(),
            [&](const Crossing &root) { return iso.screened(root.sample.rho); });
        const bool needs_primary = roots.empty() || std::any_of(roots.begin(), roots.end(),
            [&](const Crossing &root) { return root.high.rho >= down.low.rho; });
        if (needs_primary) {
            auto last = down.low;
            // Use the existing wider extremum check before clearing the order alert.
            const bool marginal = iso.marginal_fold(last);
            iso.loop = {};
            iso.subdivide = false;
            scope.probe("density_primary_branch_scan", {lower, down.low.rho});
            roots = scan(last.rho, false);
            if (marginal) {
                roots.erase(std::remove_if(roots.begin(), roots.end(), [&](const Crossing &root) {
                    return root.high.rho == last.rho;
                }), roots.end());
                iso.has_marginal_fold = true;
            }
            iso.retain_secondary_witness();
        }
        if (roots.empty() && (excluded || (p > iso.secondary->upward.sample.pressure &&
                                           p <= iso.secondary->outer_pressure)))
            throw DensityStructureError("no admitted stable density root (count 0); " + std::string(secondary_cause) +
                iso.secondary_evidence(), iso.series.failure, iso.has_marginal_fold);
    }
    return roots;
}

} // namespace

void density_conditioning(core::Convergence &record, double, double derivative, bool, const char *) {
    const bool regular = positive(std::abs(derivative));
    record.rank = std::make_shared<core::NumericalRank>(core::NumericalRank{"scalar_density", 1, regular ? 1u : 0u, 0});
}

std::array<double, 2> properties::density_search_domain(double t, double p, double cap) {
    return {p / (GAS_CONSTANT_J_PER_MOL_K * t) * policy::DENSITY_LOWER_FRACTION.value,
            cap * policy::DENSITY_UPPER_FRACTION.value};
}

namespace {
// Critical points partition a scaled R8 polynomial into monotone pieces.
// Resolve signs in the wider scalar, keeping a possible touching root as a gap.
using Polynomial = std::vector<WiderScalar>;
std::vector<double> orientation_zeros(const Polynomial& p, std::optional<double>& uncertain) {
    std::vector<double> roots;
    if (p.size() < 2) return roots;
    if (p.size() == 2) {
        const auto root = -p[0] / p[1];
        if (root > 0 && root <= 1) roots.push_back(double(root));
        return roots;
    }
    Polynomial derivative(p.size() - 1);
    for (std::size_t k = 1; k < p.size(); ++k) derivative[k-1] = p[k] * k;
    std::optional<double> stationary_gap;
    auto cuts = orientation_zeros(derivative, stationary_gap);
    if (stationary_gap) cuts.push_back(*stationary_gap);
    cuts.push_back(1);
    std::sort(cuts.begin(), cuts.end());
    const auto value = [&](double x) {
        using wide_math::abs;
        WiderScalar y = 0, scale = 0;
        for (auto it = p.rbegin(); it != p.rend(); ++it) {
            y = y * x + *it;
            scale = scale * x + abs(*it);
        }
        return scale == 0 ? WiderScalar(0) : y / scale;
    };
    double left = 0;
    for (double right : cuts) {
        using wide_math::abs;
        using wide_math::isfinite;
        const auto a = value(left), b = value(right);
        if (!isfinite(b) || abs(b) <= 2 * p.size() * std::numeric_limits<WiderScalar>::epsilon()) {
            if (!uncertain) uncertain = right;
        } else if (a * b < 0) {
            double lo = left, hi = right;
            properties::finite_boundary(lo, hi, [&](double x) { return value(x) * a > 0; });
            roots.push_back(hi);
        }
        left = right;
    }
    return roots;
}
} // namespace

double detail::local_field_density_cap(double t, double cap, const std::vector<double>& x,
                                      const Parameters& p, std::optional<core::Convergence>* gap) {
    require_positive_permittivity_operand(t, "invalid local-field temperature");
    double optical = 0, volume = 0;
    for (auto i : p.local_field_order) {
        optical += x[i] * (AVOGADRO_PER_MOL * p.local_field_polarizability[i] / (3 * VACUUM_PERMITTIVITY_F_PER_M));
        if (!p.charge_number[i]) volume += x[i] * p.local_field_reducing_volume[i];
    }
    if (optical > 0) cap = std::min(cap, 1 / optical);
    const double geometric = cap;
    for (auto i : p.local_field_order) {
        if (p.local_field_orientation_law[i] != OrientationLaw::IapwsR897) continue;
        const auto coefficients = iapws_orientation_coefficients(WiderScalar(t));
        const double slope = (p.local_field_reduction == LocalFieldReduction::CommonReducedDensity
            ? volume / p.local_field_reducing_volume[i] : x[i]) / IAPWS_CRITICAL_MOLAR_DENSITY;
        if (!slope) continue;
        Polynomial poly;
        WiderScalar scale = 1;
        for (auto c : coefficients) {
            poly.push_back(c * scale);
            scale *= WiderScalar(geometric) * slope;
        }
        std::optional<double> uncertain;
        auto roots = orientation_zeros(poly, uncertain);
        if (uncertain || roots.size() > 1) {
            const double lo = uncertain ? *uncertain : roots[1];
            std::ostringstream message;
            message << "unresolved R8-97 orientation domain T=" << t << " component=" << i
                    << " density=[" << lo * geometric << ',' << geometric << "] x=";
            for (auto fraction : x) message << fraction << ',';
            auto failure = core::refusal(message.str());
            WiderScalar y = 0, magnitude = 0;
            for (auto it = poly.rbegin(); it != poly.rend(); ++it) {
                using wide_math::abs;
                y = y * lo + *it;
                magnitude = magnitude * lo + abs(*it);
            }
            failure.residual = double(y / magnitude);
            if (!gap) throw core::ConvergenceFailure(failure);
            *gap = failure;
            if (uncertain) cap = std::min(cap, lo * geometric);
        }
        if (!roots.empty()) {
            // The polynomial is isolated in wider precision. Verify the inward
            // neighbor in the same arithmetic as the production correlation.
            double outside = roots.front() * geometric;
            const auto production = iapws_orientation_coefficients(t);
            const auto positive_g = [&](double rho) {
                const double delta = (p.local_field_reduction == LocalFieldReduction::CommonReducedDensity
                    ? rho * volume / p.local_field_reducing_volume[i] : rho * x[i]) / IAPWS_CRITICAL_MOLAR_DENSITY;
                double g = production.back();
                for (int j = 9; j >= 0; --j) g = g * delta + production[j];
                return g > 0 && std::isfinite(g);
            };
            if (!positive_g(std::nextafter(outside, 0.))) {
                double inside = 0;
                properties::finite_boundary(inside, outside, positive_g);
            }
            cap = std::min(cap, outside);
        }
    }
    return cap;
}

double properties::maximum_ion_pair_coupling(double ell, const Parameters& p) {
    double largest = 0;
    for (std::size_t k = 0; k < p.contact_distance_angstrom.size(); ++k) {
        if (p.association_active[k] != ASSOCIATION_ION_PAIR_EDGE) continue;
        const auto i = p.site_component[k / p.site_count()], j = p.site_component[k % p.site_count()];
        largest = std::max(largest, ion_pair_coupling(double(p.charge_number[i]) * p.charge_number[j], ell, p.contact_distance_angstrom[k]));
    }
    return largest;
}

namespace {
// Outward-rounded intervals for density Taylor coefficients. Mixed signs in
// products are essential at a turning point of the orientational response.
struct DensityRange {
    double lo = 0, hi = 0;
    DensityRange() = default;
    DensityRange(double value) : lo(value), hi(value) {}
    DensityRange(double low, double high) : lo(low), hi(high) {}
    static DensityRange outward(double a, double b) {
        return {std::nextafter(a, -INFINITY), std::nextafter(b, INFINITY)};
    }
    bool excludes_zero() const { return lo > 0 || hi < 0; }
    friend DensityRange operator+(DensityRange a, DensityRange b) { return outward(a.lo+b.lo, a.hi+b.hi); }
    friend DensityRange operator-(DensityRange a) { return {-a.hi, -a.lo}; }
    friend DensityRange operator-(DensityRange a, DensityRange b) { return a + (-b); }
    friend DensityRange operator*(DensityRange a, DensityRange b) {
        const auto limits = std::minmax({a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi});
        return outward(limits.first, limits.second);
    }
    friend DensityRange operator/(DensityRange a, DensityRange b) {
        if (!b.excludes_zero()) return {-INFINITY, INFINITY};
        return a * outward(1/b.hi, 1/b.lo);
    }
    friend DensityRange sqrt(DensityRange a) {
        return outward(std::sqrt(std::max(0., a.lo)), std::sqrt(a.hi));
    }
    friend DensityRange exp(DensityRange a) {
        return outward(double(std::exp(static_cast<long double>(a.lo))), double(std::exp(static_cast<long double>(a.hi))));
    }
    DensityRange& operator+=(DensityRange b) { return *this = *this + b; }
    DensityRange& operator-=(DensityRange b) { return *this = *this - b; }
    DensityRange& operator*=(DensityRange b) { return *this = *this * b; }
    DensityRange& operator/=(DensityRange b) { return *this = *this / b; }
};

properties::IonPairDensityDomain local_field_pair_domain(double t, const std::vector<double>& x,
    const Parameters& p, double lower, double upper, double amount) {
    properties::IonPairDensityDomain result;
    const double k = properties::maximum_ion_pair_coupling(bjerrum_length_angstrom(t, 1.), p);
    const double limit = policy::EBELING_MAX_B.value;
    const auto mapped = [amount](double rho) { return amount / (1 / rho); };
    const auto epsilon = [&](double rho) { return local_field_response(t, rho, x, p).epsilon; };
    // K/epsilon rounds differently from the association kernel at the inclusive limit.
    const auto coupling = [&](double rho) {
        return properties::maximum_ion_pair_coupling(bjerrum_length_angstrom(t, epsilon(rho)), p);
    };
    const auto admitted = [&](double rho) {
        const double b = std::max(coupling(rho), coupling(mapped(rho)));
        result.minimum_b = std::min(result.minimum_b, b);
        return b <= limit;
    };
    const auto retain = [&](double lo, double hi) {
        if (lo > hi) return;
        if (!result.intervals.empty() && std::nextafter(result.intervals.back()[1], INFINITY) >= lo)
            result.intervals.back()[1] = std::max(hi, result.intervals.back()[1]);
        else result.intervals.push_back({lo, hi});
    };
    const bool constant = std::none_of(p.local_field_order.begin(), p.local_field_order.end(), [&](auto i) {
        return x[i] > 0 && (p.local_field_polarizability[i] > 0 || p.local_field_dipole[i] > 0);
    });
    if (k == 0 || constant) {
        if (admitted(lower)) retain(lower, upper);
        return result;
    }
    const auto slope = [&](double rho) {
        Taylor<1> r(rho);
        r.c[1] = 1;
        return local_field_response(t, r, x, p).epsilon.c[1];
    };
    std::size_t cells = 0;
    const auto scan = [&](const auto& self, double l, double h) -> void {
        Taylor<2, DensityRange> r(DensityRange(std::min(l, mapped(l)), std::max(h, mapped(h))));
        r.c[1] = 1;
        const auto enclosure = local_field_response<true>(t, r, x, p).epsilon;
        const auto first = enclosure.c[1], second = enclosure.c[2];
        const auto unresolved = [&](const std::string& reason) {
            if (result.unresolved) return;
            std::ostringstream message;
            message.precision(17);
            message << "local-field ion-pair " << reason << " T=" << t << " density=[" << l << ',' << h
                    << "] epsilon'=[" << first.lo << ',' << first.hi << "] x=";
            for (auto fraction : x) message << fraction << ',';
            result.unresolved = core::refusal(message.str());
            result.unresolved->residual = k / (limit * enclosure.c[0].hi) - 1;
        };
        if (++cells > policy::DENSITY_DIAGNOSTIC_MAX_EVALUATIONS.value) {
            unresolved("isolation budget");
            return;
        }
        if (!std::isfinite(enclosure.c[0].lo) && !std::isfinite(enclosure.c[0].hi)) {
            unresolved("nonfinite dielectric enclosure");
            return;
        }
        if (!first.excludes_zero() && !second.excludes_zero()) {
            const double mid = l + (h - l) / 2;
            if (!(mid > l && mid < h)) {
                unresolved("unresolved stationary point");
                return;
            }
            self(self, l, mid);
            self(self, mid, h);
            return;
        }
        try {
            std::vector<double> cuts{l, h};
            if (!first.excludes_zero()) {
                for (bool trip : {false, true}) {
                    const auto derivative = [&](double rho) { return slope(trip ? mapped(rho) : rho); };
                    const int left = sign(derivative(l));
                    if (left * sign(derivative(h)) < 0) {
                        double lo = l, hi = h;
                        properties::finite_boundary(lo, hi, [&](double rho) { return sign(derivative(rho)) == left; });
                        cuts.insert(cuts.end(), {lo, hi});
                    }
                }
            }
            std::sort(cuts.begin(), cuts.end());
            for (std::size_t i = 1; i < cuts.size(); ++i) {
                double lo = cuts[i-1], hi = cuts[i];
                // On opposite slopes the minimum worst coupling can be at the
                // switch between the two arguments, even with two rejected ends.
                const auto difference = [&](double rho) { return epsilon(rho) - epsilon(mapped(rho)); };
                const int left = sign(difference(lo));
                if (left * sign(difference(hi)) < 0) {
                    double a = lo, b = hi;
                    properties::finite_boundary(a, b, [&](double rho) { return sign(difference(rho)) == left; });
                    admitted(a);
                    admitted(b);
                }
                admitted(lo);
                admitted(hi);
                bool excluded = false;
                for (bool trip : {false, true}) {
                    const auto inside = [&](double rho) { return coupling(trip ? mapped(rho) : rho) <= limit; };
                    const bool a = inside(lo), b = inside(hi);
                    if (!a && !b) { excluded = true; break; }
                    if (a != b) {
                        double valid = a ? lo : hi, outside = a ? hi : lo;
                        properties::finite_boundary(valid, outside, inside);
                        (a ? hi : lo) = valid;
                    }
                }
                if (excluded) continue;
                // Intersecting the second rounded boundary can move the first
                // predicate across its limit. Verify both representable ends.
                while (lo < hi && !admitted(lo)) lo = std::nextafter(lo, hi);
                while (hi > lo && !admitted(hi)) hi = std::nextafter(hi, lo);
                if (admitted(lo) && admitted(hi)) retain(lo, hi);
            }
        } catch (const BulkPermittivityDomainError& error) {
            unresolved(error.what());
        }
    };
    scan(scan, lower, upper);
    return result;
}
} // namespace

properties::IonPairDensityDomain properties::ion_pair_density_domain(double t, const std::vector<double>& x,
    const Parameters& p, double lower, double upper, double amount) {
    if (local_field_permittivity(p.permittivity_form)) return local_field_pair_domain(t, x, p, lower, upper, amount);
    IonPairDensityDomain domain;
    const auto coupling = [&](double rho) {
        const double epsilon = bulk_relative_permittivity<PermittivityUse::DensityBoundary>(t, rho, x, p);
        return positive(epsilon) ? maximum_ion_pair_coupling(bjerrum_length_angstrom(t, epsilon), p)
                                 : std::numeric_limits<double>::infinity();
    };
    const bool dipolar = p.permittivity_form.is(PermittivityForm::DipolarPerturbation);
    if (!density_temperature_permittivity(p.permittivity_form) && !dipolar) {
        domain.minimum_b = coupling(lower);
        if (domain.minimum_b <= policy::EBELING_MAX_B.value) domain.intervals.push_back({lower, upper});
        return domain;
    }

    std::vector<double> cuts{lower, upper};
    if (dipolar) {
        const auto derivative = [&](double rho, int order) {
            Taylor<3> density(rho);
            density.c[1] = 1;
            return bulk_relative_permittivity(t, density, x, p).c[order];
        };
        // At zero density epsilon' = 3 y'. Positive y has at most one maximum.
        // For negative y, the fourth derivative has fixed sign. Partition each lower derivative
        // at the preceding zeros, keeping both representable sides of each extremum.
        const double slope = derivative(0, 1);
        for (int order = slope < 0 ? 3 : slope > 0 ? 1 : 0; order > 0; --order) {
            std::vector<double> partition{lower};
            for (std::size_t i = 1; i < cuts.size(); ++i) {
                double lo = cuts[i-1], hi = cuts[i];
                const int left = sign(derivative(lo, order));
                if (left * sign(derivative(hi, order)) < 0) {
                    finite_boundary(lo, hi, [&](double rho) { return sign(derivative(rho, order)) == left; });
                    if (lo > cuts[i-1]) partition.push_back(lo);
                    if (hi < cuts[i]) partition.push_back(hi);
                }
                partition.push_back(cuts[i]);
            }
            cuts = std::move(partition);
        }
    }
    const auto admitted = [&](double rho) {
        // Match Isotherm::at even when the admitted mole fractions sum to one only within roundoff.
        const double round_trip = amount / (1 / rho), value = coupling(rho);
        const double b = round_trip == rho ? value : std::max(value, coupling(round_trip));
        domain.minimum_b = std::min(domain.minimum_b, b);
        return b <= policy::EBELING_MAX_B.value;
    };
    bool left = admitted(lower);
    for (std::size_t i = 1; i < cuts.size(); ++i) {
        double lo = cuts[i-1], hi = cuts[i];
        const bool right = admitted(hi);
        if (left || right) {
            if (left != right) {
                double inside = left ? lo : hi, outside = left ? hi : lo;
                finite_boundary(inside, outside, admitted);
                (left ? hi : lo) = inside;
            }
            if (!domain.intervals.empty() && domain.intervals.back()[1] == lo)
                domain.intervals.back()[1] = hi;
            else domain.intervals.push_back({lo, hi});
        }
        left = right;
    }
    return domain;
}

std::vector<double> properties::log_nodes(double lower, double upper, std::size_t intervals) {
    std::vector<double> nodes;
    for (std::size_t i = 0; i <= intervals; ++i)
        nodes.push_back(std::exp(lower + static_cast<double>(i) / intervals * (upper - lower)));
    return nodes;
}

std::vector<double> HelmholtzModel::density_pathology_nodes(double t) const {
    if (parameters().component_count() != 1 || !positive(t))
        throw std::invalid_argument("density pathology grid requires a pure model and positive temperature");
    const std::vector<double> composition{1.0};
    const PressureSeries series(*this, t, composition);
    const double upper = series.cap() * policy::DENSITY_UPPER_FRACTION.value;
    auto nodes = diagnostic_nodes(upper);
    if (!parameters().ideal_gas) {
        const auto dense = dense_nodes(series.packing_coefficient(), nodes.front(), upper);
        nodes.insert(nodes.end(), dense.begin(), dense.end());
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
    }
    return nodes;
}

DensityDiagnostics HelmholtzModel::density_diagnostics(double t, double p, const std::vector<double> &x,
                                                       const DensityDiagnosticRequest &request) const {
    core::Scope scope("density_diagnostics");
    validate_composition(x);
    if (!positive(t) || !positive(p) || !positive(request.density_tolerance) || !positive(request.log_tolerance) ||
        (request.max_seconds && !positive(*request.max_seconds)) || !request.max_evaluations)
        throw std::invalid_argument("invalid density diagnostic inputs or budget");
    PressureSeries preparation(*this, t, x);
    Isotherm iso(preparation, p, scope);
    iso.request = request;
    auto &result = iso.result;
    result.geometric_cap = iso.cap;
    result.evaluation_order = request.evaluation_order;
    result.solver_options = solver_options();
    auto nodes = request.nodes;
    if (nodes.empty())
        nodes = diagnostic_nodes(iso.cap * policy::DENSITY_UPPER_FRACTION.value);
    if (nodes.size() < 2) throw std::invalid_argument("density diagnostics require at least two declared nodes");
    for (std::size_t i = 0; i < nodes.size(); ++i)
        if (!positive(nodes[i]) || nodes[i] >= iso.cap || (i && nodes[i] <= nodes[i - 1]))
            throw std::invalid_argument("invalid declared density grid");
    if (request.finite_anchor &&
        (!positive(*request.finite_anchor) || *request.finite_anchor >= iso.cap ||
         !std::isfinite(request.finite_upper) || request.finite_upper <= *request.finite_anchor))
        throw std::invalid_argument("invalid finite-domain interval");
    if (request.evaluation_order != DerivativeOrder::Gradient &&
        request.evaluation_order != DerivativeOrder::PressureSlope &&
        request.evaluation_order != DerivativeOrder::Hessian)
        throw std::invalid_argument("finite-domain evaluation requires Gradient, PressureSlope or Hessian");
    try {
        iso.scan(nodes, true);
        result.stop = result.pressure_roots.empty() ? "no_sampled_crossing" : "resolved_crossings";
        for (const auto &fold : result.spinodals)
            if (std::abs(fold.pressure - p) <= iso.tolerance() * fold.molar_density * iso.rt)
                result.stop = "unresolved_tangent_pressure_root";
        if (request.finite_anchor) iso.finite_domain(*request.finite_anchor, request.finite_upper);
        result.coverage = DensityDiagnosticCoverage::Complete;
    } catch (const std::exception &error) {
        result.stop = error.what();
        if (result.finite_domain) result.finite_domain->stop = "unresolved_bracket";
    }
    result.declared_crossings = result.declared_brackets.size();
    result.first_numerical_failure = iso.series.failure;

    auto &folds = result.spinodals;
    const auto order = [](const auto &a, const auto &b) { return a.molar_density < b.molar_density; };
    std::stable_sort(folds.begin(), folds.end(), order);
    const auto failed_between = [&](double lo, double hi) {
        for (const auto &point : result.samples)
            if (!point.cause.empty() && lo <= point.molar_density && point.molar_density <= hi) return true;
        for (const auto &point : result.unresolved)
            if (point.upper >= lo && point.lower <= hi) return true;
        return false;
    };
    const auto sign_at_zero = [&](DensityDiagnosticPoint &fold) {
        if (fold.pressure_density_derivative != 0 || fold.slope_sign_below || fold.slope_sign_above) return;
        const auto point = std::find_if(result.samples.begin(), result.samples.end(), [&](const auto &sample) {
            return sample.declared && sample.molar_density == fold.molar_density;
        });
        if (point != result.samples.begin() && point != result.samples.end() && std::next(point) != result.samples.end() &&
            point->linked && std::next(point)->linked) {
            fold.slope_sign_below = std::prev(point)->mechanical_sign;
            fold.slope_sign_above = std::next(point)->mechanical_sign;
        }
    };
    std::optional<std::size_t> previous_up, first_secondary_up;
    for (std::size_t i = 0; i < folds.size(); ++i) {
        sign_at_zero(folds[i]);
        if (folds[i].packing_fraction >= dense_sentinels.front()) result.high_density_spinodals.push_back(i);
        if (i == 0) continue;
        const auto &down = folds[i - 1], &up = folds[i];
        if (down.slope_sign_below != 1 || down.slope_sign_above != -1 ||
            up.slope_sign_below != -1 || up.slope_sign_above != 1 || down.upper >= up.lower ||
            failed_between(down.lower, up.upper)) continue;
        if (!previous_up && down.packing_fraction < dense_sentinels.front()) {
            result.loop_pairs.push_back({i - 1, i, DensityLoopKind::Primary});
        } else if (previous_up && down.packing_fraction >= dense_sentinels.front() &&
                   !failed_between(folds[*previous_up].upper, down.lower)) {
            result.loop_pairs.push_back({i - 1, i, DensityLoopKind::Secondary});
            if (!first_secondary_up) first_secondary_up = i;
        } else continue;
        previous_up = i;
    }
    const auto finite_dense_coverage = std::any_of(result.samples.begin(), result.samples.end(), [&](const auto &point) {
        return point.packing_fraction >= dense_sentinels.front() && point.cause.empty();
    });
    if (failed_between(nodes.front(), nodes.back())) result.coverage = DensityDiagnosticCoverage::Incomplete;
    if (first_secondary_up) {
        result.sentinel = DensitySpinodalSentinel::SecondaryPairResolved;
        result.screening_cause = secondary_cause;
    } else if (!result.high_density_spinodals.empty() || result.coverage == DensityDiagnosticCoverage::Incomplete) {
        result.sentinel = DensitySpinodalSentinel::Unresolved;
        result.coverage = DensityDiagnosticCoverage::Incomplete;
        result.screening_cause = "declared scan has unpaired folds or unavailable cells";
    } else {
        result.sentinel = finite_dense_coverage ? DensitySpinodalSentinel::NoSecondaryPairSampled :
            DensitySpinodalSentinel::OutsideDeclaredGrid;
    }
    for (auto &root : result.pressure_roots) {
        if (root.mechanical_sign < 0) root.screening = DensityBranchScreening::MechanicallyUnstable;
        else if (root.mechanical_sign == 0) {
            root.screening = DensityBranchScreening::Unresolved;
            root.screening_cause = "pressure crossing with zero measured slope";
        } else if (first_secondary_up && root.molar_density > folds[*first_secondary_up].molar_density) {
            root.screening = DensityBranchScreening::ScreenedSecondary;
            root.screening_cause = secondary_cause;
        } else if (result.sentinel == DensitySpinodalSentinel::Unresolved) {
            root.screening = DensityBranchScreening::Unresolved;
            root.screening_cause = result.screening_cause;
        } else root.screening = DensityBranchScreening::Eligible;
    }
    return std::move(result);
}

template <bool TrialStart>
DensityRoot solve_density(const HelmholtzModel &model, double t, double p, const std::vector<double> &x,
                          DensityBranch branch, std::optional<double> start, DensityRoot *sibling,
                          DensityScanCache *cache, bool replay_pressure) {
    core::CalculationWork::Density work;
    core::Scope scope("solve_density");
    if (!positive(t)) throw std::invalid_argument("invalid temperature " + core::optional_number(t) + " K; need T > 0 K");
    if (!positive(p)) throw std::invalid_argument("invalid pressure " + core::optional_number(p) + " Pa; need finite P > 0 Pa");
    if (!TrialStart && start && sibling)
        throw std::invalid_argument("density sibling requires an unanchored root search");
    if (!TrialStart && start && !positive(*start)) throw std::invalid_argument("invalid density anchor");
    model.validate_composition(x);
    PressureSeries series(model, t, x);
    Isotherm iso(series, p, scope, cache);
    iso.replay_pressure = replay_pressure;
    const double ideal = p / iso.rt;
    if (model.parameters().ideal_gas) {
        if (!positive(ideal) || !positive(iso.rt)) throw std::domain_error("nonfinite ideal-gas density closure");
        if (branch == DensityBranch::Liquid) throw std::invalid_argument("ideal-gas has only a vapor density root");
        const Sample point{ideal, iso.rt * ideal, iso.rt, 0, 0};
        auto root = iso.root({point, point, point, 0}, DensityBranch::Vapor);
        root.stable_root_count = 1;
        if (sibling) *sibling = root;
        scope.finish(root.convergence);
        return root;
    }
    if (!positive(iso.domain[0]) || !(iso.domain[0] < iso.domain[1])) throw std::runtime_error("density domain is empty");
    auto gap = series.domain_gap;
    const auto offered = iso.domain;
    std::vector<std::array<double, 2>> intervals;
    const auto& parameters = model.parameters();
    if (!parameters.contact_distance_angstrom.empty()) {
        auto domain = properties::ion_pair_density_domain(t, series.x, parameters, iso.domain[0], iso.domain[1], series.total);
        if (domain.unresolved) gap = domain.unresolved;
        if (domain.intervals.empty() && gap) throw core::ConvergenceFailure(*gap);
        if (domain.intervals.empty()) require_ebeling_domain(domain.minimum_b);
        intervals = std::move(domain.intervals);
        iso.domain = intervals.front();
        if (!TrialStart && start)
            for (auto interval : intervals)
                if (interval[0] <= *start && *start <= interval[1]) iso.domain = interval;
    }
    iso.request.max_seconds.reset();
    if (!TrialStart && start) {
        if (branch == DensityBranch::Unspecified) throw std::invalid_argument("density anchor requires explicit branch");
        const auto [lower, upper] = iso.domain;
        if (*start <= offered[0] || *start >= offered[1] || *start < lower || *start > upper) {
            core::Convergence record;
            record.cause = "density anchor outside the admitted density domain; anchor=" + core::optional_number(*start)
                + "; lower=" + core::optional_number(lower) + "; upper=" + core::optional_number(upper);
            core::stopping_criterion(record, model.solver_options(), policy::density);
            record.stop = core::Stop::left_domain;
            throw core::ConvergenceFailure(record);
        }
        try {
            auto anchored = iso.anchored(*start, branch, lower, upper);
            if (gap) {
                anchored.first_numerical_failure = gap;
                anchored.stable_root_count.reset();
            }
            scope.finish(anchored.convergence);
            return anchored;
        } catch (const std::exception &error) {
            scope.probe("anchor_failure", {*start}, 0, error.what());
            throw;
        }
    }
    auto roots = search_interval(iso, branch, sibling, start);
    auto* first = &iso;
    auto* last = &iso;
    std::vector<Isotherm> others;
    if (intervals.size() > 1) {
        others.reserve(intervals.size() - 1);
        for (std::size_t i = 1; i < intervals.size(); ++i) {
            auto& part = others.emplace_back(series, p, scope, cache);
            part.domain = intervals[i];
            part.replay_pressure = replay_pressure;
            part.request.max_seconds.reset();
            part.result.evaluations = iso.result.evaluations;
            auto more = search_interval(part, branch, sibling, start);
            iso.result.evaluations = part.result.evaluations;
            iso.has_marginal_fold |= part.has_marginal_fold;
            if (more.empty()) continue;
            if (roots.empty()) first = &part;
            last = &part;
            roots.insert(roots.end(), more.begin(), more.end());
        }
    }
    scope.probe("stable_root_count", double(roots.size()));
    if (!iso.loop.outer(DensityBranch::Vapor)) scope.probe("structured_broken", {}, 0, "loop absence unresolved");
    if (gap && (roots.empty() || branch == DensityBranch::Unspecified)) throw core::ConvergenceFailure(*gap);
    if (roots.empty())
        throw DensityStructureError("no stable density root (count 0); check the units (K, Pa)", iso.series.failure,
                                    iso.has_marginal_fold);
    if (roots.size() > 1 && branch == DensityBranch::Unspecified)
        throw DensityStructureError("density root is ambiguous (stable count " + std::to_string(roots.size()) + ")",
                                    iso.series.failure);
    const auto choose = [&](DensityBranch side) {
        const auto &cross = side == DensityBranch::Vapor ? roots.front() : roots.back();
        auto& selected = side == DensityBranch::Vapor ? *first : *last;
        const auto [lower, upper] = selected.domain;
        try {
            selected.result.evaluations = iso.result.evaluations;
            auto root = selected.root(cross, roots.size() > 1 ? side : DensityBranch::Unspecified);
            iso.result.evaluations = selected.result.evaluations;
            if (gap) {
                root.first_numerical_failure = gap;
                root.stable_root_count.reset();
            } else root.stable_root_count = roots.size();
            return root;
        } catch (const std::runtime_error &error) {
            if (!selected.subdivide) throw;
            retain_density_failure(iso.series.failure, error, "density enumeration");
            throw DensityStructureError("could not resolve the density structure; curvature order; T=" +
                core::optional_number(t) + " K; P=" + core::optional_number(p) + " Pa; enumeration interval=[" +
                core::optional_number(lower) + "," + core::optional_number(upper) + "] mol/m3; unresolved: " + error.what(),
                iso.series.failure);
        }
    };
    auto root = choose(branch);
    if (sibling)
        *sibling = roots.size() == 1
                       ? root
                       : choose(branch == DensityBranch::Vapor ? DensityBranch::Liquid : DensityBranch::Vapor);
    root.convergence.evaluations = iso.result.evaluations;
    scope.probe("density_root", root.molar_density);
    scope.finish(root.convergence);
    return root;
}

double properties::pressure_limit(double density, double rt, double target, double reduced_tolerance) {
    return std::min(reduced_tolerance * density * rt, policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value * target);
}

double properties::pressure_roundoff(double rt, double density, double phi_v) {
    return pressure_rounding(rt, density, phi_v);
}

bool properties::pressure_cancellation(double pressure, double uncertainty) {
    return uncertainty >= policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value * std::abs(pressure);
}

bool properties::pressure_publication_replay(const PressurePoint& point, double rt, double reduced_tolerance) {
    // Leave room for the pressure displacement when a root rounds to the nearest public density.
    const double half_step = (std::nextafter(point.density, INFINITY) - point.density) * std::abs(point.slope) / 2;
    // Density search and State publication assemble binary64 pressure independently.
    return 2 * point.uncertainty + half_step >= pressure_limit(point.density, rt, std::abs(point.pressure), reduced_tolerance);
}

properties::PressurePoint properties::wider_pressure(const HelmholtzModel& model, double t, double rho,
    const std::vector<double>& x, const std::vector<double>* sites) {
    [[maybe_unused]] const core::ScopedX87Precision precision;
    return wide_pressure(model, WiderScalar(t), WiderScalar(rho), normalized_wider(x), sites).exported();
}

DensityPressureClosure properties::pressure_closure(const PressurePoint& point, double rt, double target,
    double reduced_tolerance) {
    const double residual = point.pressure - target, relative = std::abs(residual) / target;
    return {target, point.pressure, residual, relative, policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value,
        std::abs(residual) + point.uncertainty <= pressure_limit(point.density, rt, target, reduced_tolerance), {}};
}

core::Stop properties::classify_pressure(const PressurePoint& point, const DensityPressureClosure& closure,
    const policy::Tolerance& reduced, double rt, bool budget_hit) {
    policy::Tolerance limit = reduced;
    limit.value = pressure_limit(point.density, rt, closure.target_pressure_pa, reduced.value);
    std::optional<double> floor;
    if (closure.witness) {
        const auto& bracket = *closure.witness;
        floor = (bracket.upper_residual_pa - bracket.lower_residual_pa) / 2 + point.uncertainty;
    }
    return core::classify(std::abs(closure.signed_residual_pa) + point.uncertainty, limit, floor, {}, budget_hit);
}

std::optional<DensityPressureWitness> properties::pressure_witness(const PressurePoint& lo, const PressurePoint& hi,
    double rt, double target, double reduced_tolerance,
    std::optional<std::pair<double, double>> log_packing) {
    const double lower_coordinate = log_packing ? log_packing->first : lo.density;
    const double upper_coordinate = log_packing ? log_packing->second : hi.density;
    const double width = hi.density - lo.density;
    const double curve = std::max(std::abs(lo.curvature), std::abs(hi.curvature));
    if (!(width > 0 && lower_coordinate < upper_coordinate &&
        std::nextafter(lower_coordinate, upper_coordinate) == upper_coordinate &&
        std::min(lo.slope, hi.slope) > width * curve))
        return {};
    // The observed coefficient discrepancy must leave both endpoint decisions resolved.
    const double step_defect = std::abs((hi.pressure - lo.pressure) - width * (lo.slope + hi.slope) / 2)
        + width * width * curve;
    const double flo = lo.pressure - target, fhi = hi.pressure - target;
    if (!(flo + lo.uncertainty + step_defect < -pressure_limit(lo.density, rt, target, reduced_tolerance)
        && fhi - hi.uncertainty - step_defect > pressure_limit(hi.density, rt, target, reduced_tolerance)))
        return {};
    DensityPressureWitness witness{std::numeric_limits<WiderScalar>::digits, lo.density, hi.density,
        flo, fhi, std::max(lo.uncertainty, hi.uncertainty), {}, {}};
    if (log_packing) {
        witness.lower_log_packing = lower_coordinate;
        witness.upper_log_packing = upper_coordinate;
    }
    return witness;
}

template decltype(solve_density<false>) solve_density<false>;
template decltype(solve_density<true>) solve_density<true>;
template <typename Base>
HelmholtzDerivativeValues<Base>
HelmholtzModel::isothermal(Base t, Base v, const std::vector<Base> &n, const std::vector<double> *sites,
                           const AssociationJacobian *prepared, Eigen::MatrixXd *sensitivity,
                           const AssociationAction *association, const std::vector<std::size_t> *support) const {
    [[maybe_unused]] const std::conditional_t<std::is_same_v<Base, WiderScalar>,
                                               core::ScopedX87Precision, std::monostate> precision;
    const auto amounts = central(n);
    validate_point(double(t), double(v), amounts);
    detail::require_charge_derivatives(parameters_, amounts, 2, support);
    using S = Taylor<2, Base>;
    const auto p = detail::make_tape_parameters<Base>(parameters_, {}, {});
    const auto geometry = detail::admitted_segment_geometry(t, p);
    const std::vector<S> sigma(geometry.sigma.begin(), geometry.sigma.end());
    const std::vector<S> diameter(geometry.diameter.begin(), geometry.diameter.end());
    std::vector<AssociationEdge<S>> edges;
    association_edges(S(t), p, sigma, diameter, [&](auto edge) { edges.push_back(edge); });
    const std::size_t coordinates = n.size() + 1, width = coordinates + 1 + active_.size();
    HelmholtzDerivativeValues<Base> out;
    out.gradient.resize(width);
    out.hessian.resize(width * width);
    out.gradient_error.resize(width);
    std::vector<Base> diagonal(coordinates), scale(coordinates, 1);
    scale[0] = v;
    AssociationWorkspace workspace;
    const auto along = [&](std::size_t i, std::size_t j, std::vector<S> *fractions) {
        S volume(v), total;
        if (i == 0 || j == 0) volume.c[1] = v;
        std::vector<S> x(n.begin(), n.end());
        for (std::size_t k = 0; k < x.size(); ++k) {
            if (i == k + 1 || j == k + 1) x[k].c[1] = 1;
            total += x[k];
        }
        for (auto &fraction : x) fraction /= total;
        double floor = 0;
        return residual(*this, S(t), volume, total, x, p, sigma, diameter,
                        static_cast<const IsothermMoments<S> *>(nullptr), edges, workspace, floor,
                        &out.first_numerical_failure, sites, prepared, association, fractions, &out.association_refinement);
    };
    for (std::size_t i = 0; i < coordinates; ++i) {
        std::vector<S> fractions;
        const bool save = sensitivity && i < static_cast<std::size_t>(sensitivity->cols());
        const auto energy = along(i, i, save ? &fractions : nullptr);
        if (save)
            for (Eigen::Index k = 0; k < sensitivity->rows(); ++k)
                (*sensitivity)(k, i) = static_cast<double>(fractions[k].c[1] / scale[i]);
        out.value = energy.c[0];
        out.gradient[i + 1] = energy.c[1] / scale[i];
        diagonal[i] = energy.c[2];
        out.hessian[(i + 1) * width + i + 1] = 2 * diagonal[i] / (scale[i] * scale[i]);
    }
    for (std::size_t i = 0; i < coordinates; ++i)
        for (std::size_t j = 0; j < i; ++j) {
            const auto c = along(i, j, nullptr).c[2];
            out.hessian[(i + 1) * width + j + 1] = out.hessian[(j + 1) * width + i + 1] =
                (c - diagonal[i] - diagonal[j]) / (scale[i] * scale[j]);
        }
    out.volume_second_derivative = out.hessian[width + 1];
    return out;
}

template HelmholtzDerivativeValues<double> HelmholtzModel::isothermal(double, double, const std::vector<double> &,
                                                                      const std::vector<double> *,
                                                                      const AssociationJacobian *, Eigen::MatrixXd *,
                                                                      const AssociationAction *, const std::vector<std::size_t> *) const;
template HelmholtzDerivativeValues<WiderScalar>
HelmholtzModel::isothermal(WiderScalar, WiderScalar, const std::vector<WiderScalar> &, const std::vector<double> *,
                           const AssociationJacobian *, Eigen::MatrixXd *, const AssociationAction *, const std::vector<std::size_t> *) const;

template <typename Base> PureIsothermalValues<Base> HelmholtzModel::pure_isothermal(Base t, Base v, Base n) const {
    validate_point(double(t), double(v), {double(n)});
    if (parameters_.component_count() != 1 || parameters_.ideal_gas || parameters_.charge_number[0] != 0)
        throw std::invalid_argument("pure isothermal projection requires one neutral nonideal component");
    PureIsothermalValues<Base> result;
    auto &d = result.derivative;
    if constexpr (std::is_same_v<Base, double>) {
        const std::vector<double> x{1.0};
        PressureSeries series(*this, t, x);
        std::vector<Taylor<2>> sites;
        const auto e = series.energy<2>(v, n, d.gradient_floor, &sites);
        if (!all_finite(e.c)) throw std::runtime_error("nonfinite pure isothermal derivatives");
        const auto width = 3 + active_.size();
        d.value = e.c[0];
        d.gradient.resize(width);
        d.hessian.resize(width * width);
        d.gradient[1] = e.c[1];
        d.gradient[2] = (e.c[0] - v * e.c[1]) / n;
        d.volume_second_derivative = d.hessian[width + 1] = 2 * e.c[2];
        d.hessian[width + 2] = d.hessian[2 * width + 1] = -v * d.volume_second_derivative / n;
        d.hessian[2 * width + 2] = -v * d.hessian[width + 2] / n;
        for (const auto &site : sites) d.site_fractions.push_back(site.c[0]);
    } else {
        [[maybe_unused]] const core::ScopedX87Precision precision;
        const auto lane = wider_volume(*this, t, v, n, {Base(1)}, nullptr);
        const auto& e = lane.energy.c;
        const auto width = 3 + active_.size();
        d.value = e[0];
        d.gradient.resize(width);
        d.hessian.resize(width * width);
        d.gradient[1] = e[1] / v;
        d.gradient[2] = (e[0] - e[1]) / n;
        d.volume_second_derivative = d.hessian[width + 1] = 2 * e[2] / (v * v);
        d.hessian[width + 2] = d.hessian[2 * width + 1] = -v * d.volume_second_derivative / n;
        d.hessian[2 * width + 2] = -v * d.hessian[width + 2] / n;
        d.gradient_floor = lane.gradient_error;
        d.association_refinement = lane.refinement;
        d.first_numerical_failure = lane.first_failure;
    }
    const Base rho = n / v, rt = GAS_CONSTANT_J_PER_MOL_K * t;
    result.pressure = rt * (rho - d.gradient[1]);
    result.pressure_density_derivative = rt * (1 + v * v * d.volume_second_derivative / n);
    result.chemical_potential_over_rt = wide_math::log(rho) + d.gradient[2];
    return result;
}

template EPC_API PureIsothermalValues<double> HelmholtzModel::pure_isothermal(double, double, double) const;
template PureIsothermalValues<WiderScalar> HelmholtzModel::pure_isothermal(WiderScalar, WiderScalar, WiderScalar) const;

Taylor<3> properties::density_volume_taylor(const HelmholtzModel &model, double t, double rho,
                                            const std::vector<double> &x, double &floor) {
    PressureSeries series(model, t, x);
    return series.energy<3>(1 / rho, series.total, floor);
}

bool properties::regular_density(double density, double slope, const std::optional<core::Convergence> &record) {
    if (!positive(density) || !positive(slope) || !record || !record->criterion || !record->amplification) return false;
    const auto &c = *record;
    return c.stop == core::Stop::converged && positive(*c.amplification) &&
           (std::max(c.criterion->value, c.residual) + c.floor.value_or(0)) * *c.amplification / density <=
               policy::DENSITY_ANCHOR_REGULARITY.value;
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
               ? DensitySide::BetweenLoops
               : DensitySide::NoLoopEvidence;
}

DensityBranch properties::reported_density_branch(DensitySide side) {
    return side == DensitySide::Vapor    ? DensityBranch::Vapor
           : side == DensitySide::Liquid ? DensityBranch::Liquid
                                         : DensityBranch::Unspecified;
}

std::optional<std::string> properties::DensityLoopWitnesses::density_reference_refusal(DensityBranch branch,
                                                                                       double density,
                                                                                       DensityBranch requested) const {
    const auto side = density_side(branch, density);
    if (side == DensitySide::NoLoopEvidence || reported_density_branch(side) == requested) return std::nullopt;
    const bool gas = requested == DensityBranch::Vapor;
    const auto witness = outer(requested);
    return std::string(gas ? "vapor" : "liquid") + " branch not admitted by the finite search: the sole stable root " +
           core::optional_number(density) + (gas ? " mol/m3 lies above" : " mol/m3 lies below") +
           " the negative-slope sample " + core::optional_number(witness) + " mol/m3";
}

std::optional<std::string> properties::DensityLoopWitnesses::snapshot_refusal(
    DensityBranch branch, double density, DensityBranch requested, const Parameters &parameters,
    const std::vector<double> &x) const {
    const auto side = density_side(branch, density);
    if (side != DensitySide::Liquid && condensed_only_permittivity(parameters.permittivity_form) &&
        detail::charged_support(x, parameters))
        return "charged snapshot outside the condensed domain of the selected permittivity";
    if (requested == DensityBranch::Unspecified) {
        if (side == DensitySide::BetweenLoops) return "snapshot density lies between loops";
        return std::nullopt;
    }
    return density_reference_refusal(branch, density, requested);
}

State properties::close_density(const HelmholtzModel &model, double t, double p, const std::vector<double> &x,
                                DensityBranch branch, std::optional<double> anchor, bool fixed, bool derived) {
    if (anchor) try {
            auto state = model.state_at_pressure(t, p, x, branch, anchor, derived, fixed);
            if (regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence))
                return state;
        } catch (const DensityStructureError &) {
            throw;
        } catch (const std::runtime_error &) {
        }
    return model.state_at_pressure(t, p, x, branch, {}, derived, fixed);
}

namespace {
// Bell and Deiters (2023), doi:10.1021/acs.iecr.2c02916; start domain verified through this reduced temperature.
constexpr double SUPERANCILLARY_MAX_THETA = 0.999;
double superancillary_series(std::size_t collection, double x) {
    auto first = superancillary::offsets[collection], last = superancillary::offsets[collection + 1];
    while (first + 1 < last) {
        const auto middle = (first + last) / 2;
        if (x < superancillary::segments[middle][0])
            last = middle;
        else
            first = middle;
    }
    const auto &s = superancillary::segments[first];
    const double u = (2.0 * x - s[0] - s[1]) / (s[1] - s[0]);
    return properties::chebyshev::evaluate(&s[2], u);
}
} // namespace
std::optional<std::array<double, 2>> superancillary_densities(const HelmholtzModel &model, double temperature) {
    const auto &p = model.parameters();
    const auto zero = [](const auto &v) {
        return std::all_of(v.begin(), v.end(), [](auto x) { return x == 0; });
    };
    if (p.charge_graph || p.groups || p.component_count() != 1 || !zero(p.charge_number) || !zero(p.molecular_ion) || !p.site_component.empty() ||
        !zero(p.dipole_moment_debye) || !zero(p.quadrupole_moment_debye_angstrom) || !p.sigma_term_component.empty())
        return std::nullopt;
    const double m = p.segment_count[0], reduced = temperature / p.dispersion_energy_over_k[0];
    if (!(m >= 1 && m <= 64)) return std::nullopt;
    const double w = 1.0 / m, critical = superancillary_series(0, w);
    const auto &lower = superancillary::lower_temperature[0];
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
            if (delta == 0.0) {
                numerator = value;
                denominator = 1.0;
                break;
            }
            const double weight = (j % 2 == 0 ? 1.0 : -1.0) * (j == 0 || j == 16 ? 0.5 : 1.0) / delta;
            numerator += weight * value;
            denominator += weight;
        }
        densities[phase] = numerator / denominator / (NUMBER_DENSITY_PER_ANGSTROM3 * std::pow(p.sigma_constant[0], 3));
    }
    return densities;
}

} // namespace epcsaft
