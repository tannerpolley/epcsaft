#pragma once

#include "core/convergence.hpp"
#include "core/export.hpp"
#include "core/numerical_policy.hpp"
#include "core/parameters.hpp"
#include "core/physical_constants.hpp"
#include "core/scalar.hpp"
#include "core/trace.hpp"
#include "core/linear_error.hpp"
#include "contributions/association_plan.hpp"
#include "contributions/helmholtz.hpp"
#include "contributions/electrolyte.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace epcsaft {

template <typename Fixed>
struct AssociationStrengthWorkspace {
    std::vector<Fixed> laws, law_energy, law_volume;
};

// An isotherm owns these fixed factors. The contact term is evaluated at every density.
template <typename Fixed>
struct AssociationEdge {
    std::size_t slot;
    Fixed reduced_diameter, energy_factor, size, volume;
    std::optional<Fixed> second_reduced_diameter{};

    template <typename Scalar, class ParameterSet>
    Scalar strength(const std::array<Scalar, 4>& zeta, const ElectrolyteResult<Scalar>* electro,
                    const ParameterSet& p, const std::vector<Fixed>& sigma) const {
        // EqID: association_contact
        const Scalar contact = Scalar(1.0) + hard_sphere_contact_departure(reduced_diameter, zeta[2], zeta[3]);
        if (electro && p.association_active[slot] == ASSOCIATION_ION_PAIR_EDGE)
            return ion_pair_strength(*electro, contact, sigma, p, slot);
        // EqID: geometric_mean_association_strength
        if (second_reduced_diameter) {
            const Scalar second = Scalar(1.0) + hard_sphere_contact_departure(*second_reduced_diameter, zeta[2], zeta[3]);
            return scalar_sqrt(contact * second) * energy_factor;
        }
        // EqID: association_strength
        return contact * energy_factor * size * size * size * volume;
    }
};

template <typename Fixed, typename ParameterSet, typename Emit>
void association_edges(const Fixed& temperature, const ParameterSet& parameters, const std::vector<Fixed>& sigma,
    const std::vector<Fixed>& diameter, Emit emit, AssociationStrengthWorkspace<Fixed>* scratch = nullptr) {
    const std::size_t sites = parameters.site_component.size();
    if (!sites) return;
    with_segments(parameters, [&](auto rows) {
        // Declared laws, then thermal combining rules over their explicit self edges, give energy and
        // volume at this temperature; without them the stored values are read unchanged.
        AssociationStrengthWorkspace<Fixed> local;
        auto& workspace = scratch ? *scratch : local;
        auto& laws = workspace.laws;
        auto& law_energy = workspace.law_energy;
        auto& law_volume = workspace.law_volume;
        laws = temperature_law_values(temperature, parameters, std::move(laws));
        const bool thermal = !parameters.temperature_law_slot.empty() || !parameters.association_thermal_rule.empty();
        if (thermal) {
            law_energy.assign(parameters.association_energy_over_k.begin(), parameters.association_energy_over_k.end());
            law_volume.assign(parameters.association_volume.begin(), parameters.association_volume.end());
            for (std::size_t a = 0; a < sites; ++a)
                for (std::size_t b = a; b < sites; ++b) {
                    const std::size_t slot = a * sites + b, mirror = b * sites + a;
                    if (auto value = temperature_law_value(temperature, parameters, laws, TemperatureLaw::AssociationEnergyOverK, slot, sites))
                        law_energy[slot] = law_energy[mirror] = *value;
                    if (auto value = temperature_law_value(temperature, parameters, laws, TemperatureLaw::AssociationVolume, slot, sites))
                        law_volume[slot] = law_volume[mirror] = *value;
                }
            using Rule = AssociationRuleKind;
            const bool diameter_scale = parameters.association_volume_scale == AssociationVolumeScale::DiameterCubed;
            const auto require_domain = [&](const Fixed& value, const char* quantity, std::size_t slot, bool strict = false) {
                using Lead = decltype(scalar_lead(value));
                if constexpr (std::is_same_v<Lead, double> || std::is_same_v<Lead, WiderScalar>) {
                    const auto v = scalar_lead(value);
                    if (!wide_math::isfinite(v) || (strict ? !(v > 0.0) : !(v >= 0.0)))
                        throw core::FluidDomainError(law_domain_failure(quantity, slot, sites, double(scalar_lead(temperature))));
                }
            };
            const auto component = [&](int self) { return rows.site(self / sites); };
            for (const auto& [kind, edge, reverse, self_1, self_2, volume_correction, energy_correction, volume_source]
                : parameters.association_thermal_rule) {
                const auto slot = static_cast<std::size_t>(edge), mirror = static_cast<std::size_t>(reverse);
                if (kind == Rule::GeometricMeanStrength) {
                    const auto self_factor = [&](int self) {
                        require_domain(law_energy[self], "geometric-mean-strength self association_energy_over_k", self, true);
                        require_domain(law_volume[self], "geometric-mean-strength self association_volume", self, true);
                        const auto i = component(self);
                        const Fixed& size = diameter_scale ? diameter[i] : sigma[i];
                        return law_volume[self] * size * size * size * scalar_expm1(law_energy[self] / temperature);
                    };
                    // EqID: geometric_mean_association_strength
                    const Fixed factor = scalar_sqrt(self_factor(self_1)) * scalar_sqrt(self_factor(self_2));
                    const Fixed first = diameter[component(self_1)] * Fixed(0.5);
                    const Fixed second = diameter[component(self_2)] * Fixed(0.5);
                    emit(AssociationEdge<Fixed>{slot, first, factor, Fixed(1.0), Fixed(1.0), second});
                    emit(AssociationEdge<Fixed>{mirror, first, factor, Fixed(1.0), Fixed(1.0), second});
                    continue;
                }
                const bool induced = kind == Rule::Induced;
                // EqID: induced_association_rule
                Fixed energy = Fixed(0.5) * (induced ? law_energy[self_1] : law_energy[self_1] + law_energy[self_2]);
                const int volume_self = induced ? volume_source : self_2;
                Fixed volume = induced && self_1 == volume_self ? law_volume[self_1]
                                                                : scalar_sqrt(law_volume[self_1] * law_volume[volume_self]);
                // For sigma-cubed, emission applies the size factor through the geometric-mean sigma.
                if (induced && diameter_scale) {
                    const auto i = rows.site(slot / sites), j = rows.site(slot % sites);
                    const Fixed ratio = scalar_sqrt(sigma[i] * sigma[j]) / (Fixed(0.5) * (sigma[i] + sigma[j]));
                    volume *= ratio * ratio * ratio;
                }
                // EqID: association_energy_correction
                if (energy_correction >= 0) energy *= Fixed(1.0) - laws[energy_correction];
                // EqID: association_volume_correction
                if (volume_correction >= 0) volume *= Fixed(1.0) - laws[volume_correction];
                require_domain(energy, "association_energy_over_k", slot);
                require_domain(volume, "association_volume", slot);
                law_energy[slot] = law_energy[mirror] = energy;
                law_volume[slot] = law_volume[mirror] = volume;
            }
        }
        for (std::size_t a = 0; a < sites; ++a) {
            const auto i = rows.site(a);
            for (std::size_t b = 0; b < sites; ++b) {
                const std::size_t pair = a * sites + b;
                if (!parameters.association_active[pair] || parameters.association_active[pair] == ASSOCIATION_GEOMETRIC_MEAN_EDGE)
                    continue;
                const auto j = rows.site(b);
                if (parameters.association_active[pair] == ASSOCIATION_ION_PAIR_EDGE) {
                    emit(AssociationEdge<Fixed>{pair, diameter[i] * diameter[j] / (diameter[i] + diameter[j]), {}, {}, {}});
                    continue;
                }
                // Wolbach--Sandler pairs (active == 2): the Gross2002 Eq. 3 size
                // factor times sigma_ij^3 is the geometric-mean diameter cubed.
                const Fixed size_ij = parameters.association_volume_scale == AssociationVolumeScale::DiameterCubed
                    ? Fixed(0.5) * (diameter[i] + diameter[j])
                    : (parameters.association_active[pair] == 2
                        ? scalar_sqrt(sigma[i] * sigma[j]) : Fixed(0.5) * (sigma[i] + sigma[j]))
                    * (Fixed(1.0) - [&] {
                        if constexpr (rows.grouped) return Fixed(parameters.groups->pair(i, j).l);
                        else return pair_correction(temperature, parameters, laws, TemperatureLaw::Lij, i, j);
                    }());
                // EqID: association_strength
                const Fixed energy = thermal ? law_energy[pair] : Fixed(parameters.association_energy_over_k[pair]);
                const Fixed volume = thermal ? law_volume[pair] : Fixed(parameters.association_volume[pair]);
                emit(AssociationEdge<Fixed>{pair, diameter[i] * diameter[j] / (diameter[i] + diameter[j]),
                    scalar_exp(energy / temperature) - Fixed(1.0), size_ij, volume});
            }
        }
    });
}

template <typename Scalar, typename ParameterSet, typename Fixed>
std::vector<Scalar> association_delta(
    const Fixed& temperature, const Scalar& molar_density, const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters, const std::vector<Fixed>& sigma, const std::vector<Fixed>& diameter,
    const ElectrolyteResult<Scalar>* electro = nullptr, const std::array<Fixed, 4>* prepared = nullptr,
    std::vector<Scalar> delta = {}, AssociationStrengthWorkspace<Fixed>* scratch = nullptr
) {
    ElectrolyteResult<Scalar> central;
    if (!parameters.contact_distance_angstrom.empty() && !electro) {
        if constexpr (std::is_same_v<Scalar, double> && std::is_same_v<Fixed, double>) {
            central = electrolyte_contribution(temperature, molar_density, mole_fractions, mole_fractions, parameters, &sigma);
            electro = &central;
        } else throw std::logic_error("ion-pair strength requires differentiated screening");
    }
    const auto zeta = packing_moments(molar_density, mole_fractions, parameters, diameter, prepared);
    const auto sites = parameters.site_component.size();
    delta.assign(sites * sites, Scalar(0.0));
    association_edges(temperature, parameters, sigma, diameter,
        [&](const auto& edge) { delta[edge.slot] = edge.strength(zeta, electro, parameters, sigma); }, scratch);
    return delta;
}

template <typename Scalar, typename ParameterSet, typename Fixed>
std::vector<Scalar> association_residuals(
    const Scalar& molar_density,
    const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters,
    const std::vector<Scalar>& site_fractions,
    const std::vector<Scalar>& delta
) {
    return association_products(molar_density, mole_fractions, parameters, site_fractions, delta).second;
}

// EqExclude: numerical iteration mechanics
// At vacuum X=1 and the mass-action Jacobian is exactly the identity.
template <typename Scalar, typename Fixed, typename ParameterSet>
std::vector<Scalar> association_density_coefficients(const Scalar& density,
    const std::vector<Fixed>& composition, const ParameterSet& parameters,
    const std::vector<Scalar>& delta) {
    std::vector<Scalar> sites(parameters.site_count(), Scalar(1.0));
    for (std::size_t k = 1; k < density.c.size(); ++k) {
        const auto rows = association_residuals(density, composition, parameters, sites, delta);
        for (std::size_t a = 0; a < sites.size(); ++a) sites[a].c[k] = -rows[a].c[k];
    }
    return sites;
}

// EqExclude: numerical iteration mechanics
// dF_a/dX_b = X_a rho_N x_c(b) n_b Delta_ab + kron_ab (1 + rho_N B_a) for
// F_a = X_a (1 + rho_N B_a) - 1.
inline Eigen::MatrixXd mass_action_jacobian(
    const std::vector<double>& mole_fractions, const Parameters& parameters,
    const std::vector<double>& site_fractions, double number_density,
    const std::vector<double>& delta, const std::vector<double>& bonded, Eigen::MatrixXd jacobian = {}
) {
    const auto sites = static_cast<Eigen::Index>(site_fractions.size());
    jacobian.resize(sites, sites);
    for (Eigen::Index a = 0; a < sites; ++a) {
        for (Eigen::Index b = 0; b < sites; ++b)
            jacobian(a, b) = site_fractions[a] * number_density
                * mole_fractions[static_cast<std::size_t>(parameters.site_component[b])]
                * parameters.site_multiplicity[b] * delta[a * sites + b];
        jacobian(a, a) += 1.0 + number_density * bonded[a];
    }
    return jacobian;
}

// With supported sites ordered first, the mass-action Jacobian is [A 0; B D], with D diagonal.
struct AssociationJacobian {
    Eigen::FullPivLU<Eigen::MatrixXd> full;
    std::optional<Eigen::FullPivLU<Eigen::MatrixXd>> supported;
    std::vector<Eigen::Index> present, absent;
    Eigen::MatrixXd coupling;
    Eigen::VectorXd inverse_diagonal;

    Eigen::Index rows() const { return full.rows(); }
    template<class Derived>
    typename Derived::PlainObject solve(const Eigen::MatrixBase<Derived>& rhs) const {
        if (absent.empty()) return full.solve(rhs);
        return solve_partitioned(rhs);
    }
    EPC_API Eigen::MatrixXd solve_partitioned(const Eigen::Ref<const Eigen::MatrixXd>& rhs) const;
    Eigen::VectorXd solve_transpose(const Eigen::Ref<const Eigen::VectorXd>& rhs) const;
};

// A smallest pivot at or below ASSOCIATION_JACOBIAN_CONDITION times the largest refuses the factorization.
template <class Factorization>
std::optional<double> admitted_pivot_ratio(const Factorization& factorization) {
    const auto pivots = factorization.matrixLU().diagonal().cwiseAbs();
    const double largest = pivots.maxCoeff(), smallest = pivots.minCoeff();
    if (!std::isfinite(largest) || !(largest > 0.0)
        || smallest <= policy::ASSOCIATION_JACOBIAN_CONDITION.value * largest) return std::nullopt;
    return largest / smallest;
}

// EqExclude: numerical iteration mechanics
// A refused Newton factorization signals a fallback to substitution.
inline bool solve_linear(
    const Eigen::FullPivLU<Eigen::MatrixXd>& factorization,
    const std::vector<double>& right_hand_side, Eigen::VectorXd& solution,
    double* pivot_ratio = nullptr, std::optional<core::Convergence>* first = nullptr,
    std::optional<core::NumericalRank>* record = nullptr, const std::vector<double>& point = {}, std::size_t iteration = 0
) {
    const auto ratio = admitted_pivot_ratio(factorization);
    if (!ratio || factorization.rank() != factorization.cols()) {
        if (record && !*record) {
            auto rank = core::numerical_rank(factorization, "mass_action_site_fractions");
            core::ConditioningObservation warning{"association", "", "pivot", "rank/pivot", "association_pivot_refusal"};
            warning.iteration = iteration; warning.point_kind = "refused_linearization";
            core::observe_conditioning(rank, std::move(warning), point); *record = std::move(rank);
        }
        if (first) core::retain_first(*first, [&] {
            core::Convergence r;
            const auto pivots = factorization.matrixLU().diagonal().cwiseAbs();
            r.residual = Eigen::Map<const Eigen::VectorXd>(right_hand_side.data(), right_hand_side.size()).cwiseAbs().maxCoeff();
            r.amplification = pivots.maxCoeff() / pivots.minCoeff();
            r.rank = std::make_shared<core::NumericalRank>(core::numerical_rank(factorization, "mass_action_site_fractions"));
            r.cause = "association Jacobian is ill-conditioned; largest " + core::optional_number(pivots.maxCoeff())
                + "; smallest " + core::optional_number(pivots.minCoeff()) + "; relative pivot cutoff "
                + core::optional_number(policy::ASSOCIATION_JACOBIAN_CONDITION.value);
            return r;
        });
        return false;
    }
    if (pivot_ratio != nullptr) *pivot_ratio = *ratio;
    solution = factorization.solve(Eigen::Map<const Eigen::VectorXd>(right_hand_side.data(), right_hand_side.size()));
    return true;
}

// Partition the admitted pair or square and retain its original-order scatter map.
template<class ActiveEdge>
AssociationPlan classify_association(const Parameters& p, ActiveEdge active_edge) {
    AssociationPlan plan;
    const auto n = p.site_count();
    if (!n) return plan;
    const auto& mask = p.association_active;
    std::size_t edges = 0, first = 0;
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t degree = 0;
        for (std::size_t j = 0; j < n; ++j) if (mask[i * n + j]) {
            if (edges++ == 0) first = i * n + j;
            ++degree;
        }
        plan.one_partner_per_site &= degree == 1;
    }
    plan.has_edges = edges != 0;
    const auto i = first / n, j = first % n;
    if (edges == 2 && i != j && mask[j * n + i]) {
        plan.strategy = AssociationPlan::ReciprocalPair;
        plan.sites = {i, j};
    }
    if (n != 4 || edges != 8 || p.component_count() != 2
        || !p.site_pathway.empty() || !p.site_correction.empty()) return plan;
    std::array<std::size_t, 4> map{};
    std::array<std::size_t, 2> count{};
    for (std::size_t k = 0; k < n; ++k) {
        const auto component = p.site_component[k];
        if (count[component] == 2) return plan;
        map[2 * component + count[component]++] = k;
    }
    const auto [a, ap, b, bp] = map;
    const auto slot = [n](std::size_t x, std::size_t y) { return std::min(x, y) * n + std::max(x, y); };
    const auto ab = slot(a, ap), cd = slot(b, bp);
    if (!mask[ab] || !mask[cd] || p.site_multiplicity[a] != p.site_multiplicity[ap]
        || p.site_multiplicity[b] != p.site_multiplicity[bp]) return plan;
    // Label the second component so both cross edges connect opposite polarities.
    if (!mask[a * n + bp]) std::swap(map[2], map[3]);
    const auto left = slot(a, map[3]), right = slot(ap, map[2]);
    if (!mask[left] || mask[left] != mask[right] || active_edge(left) || active_edge(right)
        || p.association_energy_over_k[left] != p.association_energy_over_k[right]
        || (mask[left] == ASSOCIATION_ION_PAIR_EDGE && p.contact_distance_angstrom[left] != p.contact_distance_angstrom[right])
        || p.association_volume[left] != p.association_volume[right]) return plan;
    // Cross edges share component geometry and Lij. Association law IDs and rule
    // dependencies are the remaining inputs to the two strength functions.
    const auto signature = [&](std::size_t edge) {
        std::array<int, 8> key{-1, -1, -1, -1, -1, -1, -1, -1};
        for (const auto& [target, index, law] : p.temperature_law_slot)
            if ((target == int(TemperatureLaw::AssociationEnergyOverK) || target == int(TemperatureLaw::AssociationVolume))
                && std::size_t(index) == slot(edge / n, edge % n)) {
                auto& id = key[target - int(TemperatureLaw::AssociationEnergyOverK)];
                if (id == -1) id = law;
            }
        for (const auto& rule : p.association_thermal_rule)
            if (std::size_t(rule.edge) == edge || std::size_t(rule.mirror) == edge)
                key = {-1, -1, int(rule.kind), std::min(rule.first_self, rule.second_self),
                    std::max(rule.first_self, rule.second_self), rule.volume_correction, rule.energy_correction, rule.volume_source};
        return key;
    };
    if (signature(a * n + map[3]) != signature(ap * n + map[2])
        || signature(map[3] * n + a) != signature(map[2] * n + ap)) return plan;
    plan.strategy = AssociationPlan::BalancedBinary;
    plan.sites = map;
    return plan;
}

struct AssociationAction {
    AssociationPlan::Strategy strategy = AssociationPlan::General;
    std::array<std::size_t, 4> sites{};
    std::array<double, 4> coefficients{};
    std::size_t iterations = 0;

    template<class Read, class Write>
    bool tangent(Read negative_partial, Write set) const {
        if (strategy != AssociationPlan::BalancedBinary) return false;
        const auto [i, ip, j, jp] = sites;
        const auto [inverse, ub, vc, slope] = coefficients;
        if (negative_partial(i) != negative_partial(ip) || negative_partial(j) != negative_partial(jp)) return false;
        const double fixed_v = negative_partial(i) * inverse;
        const double dv = (negative_partial(j) - vc * fixed_v) / slope;
        const double du = fixed_v - (ub * inverse) * dv;
        if (!std::isfinite(du) || !std::isfinite(dv)) return false;
        set(i, du); set(ip, du); set(j, dv); set(jp, dv);
        return true;
    }
};

template<class Coupling>
AssociationAction association_candidate(const AssociationPlan& plan, Coupling coupling,
    std::vector<double>& next, std::size_t sites, std::size_t budget) {
    auto [i, ip, j, jp] = plan.sites;
    if (plan.strategy == AssociationPlan::ReciprocalPair) {
        double q = coupling(i, ip), r = coupling(ip, i);
        if (q < r) { std::swap(i, ip); std::swap(q, r); }
        // Chapman et al. (1990), Eqs. 15 and 22; Avlund (2011), §2.2.
        const double c = 1.0 + (q - r), disc = std::hypot(c, 2.0 * std::sqrt(r));
        next.assign(sites, 1.0);
        next[i] = 1.0 / (0.5 * c + 0.5 * disc);
        next[ip] = 1.0 / (1.0 + r * next[i]);
        return {plan.strategy, {i, ip}, {r, disc}};
    }
    if (plan.strategy == AssociationPlan::BalancedBinary) {
        const double a = coupling(i, ip), b = coupling(i, jp), c = coupling(j, ip), d = coupling(j, jp);
        const auto valid = [](double k) { return k >= 0.0 && std::isfinite(k); };
        if (!(valid(a) && valid(b) && valid(c) && valid(d))) return {};
        // Kraska Model IV, Eqs. 15–16. Retain the positive denominator through the degree drop.
        const auto root = [](double s, double twice_sqrt) { return 1.0 / (0.5 * s + 0.5 * std::hypot(s, twice_sqrt)); };
        const double twice_sqrt_a = 2.0 * std::sqrt(a);
        double lo = 0.0, hi = 1.0, v = root(1.0, 2.0 * std::sqrt(d));
        for (std::size_t k = 0; k < budget; ++k) {
            const double s = 1.0 + b * v, u = root(s, twice_sqrt_a), twice_au = 2.0 * (a * u);
            const double inverse = 1.0 / (s + twice_au);
            const double h = v * (1.0 + c * u + d * v) - 1.0;
            const double slope = 1.0 + 2.0 * (d * v) + (c * u) * ((1.0 + twice_au) * inverse);
            const double trial = v - h / slope;
            if (std::abs(h) <= sites * std::numeric_limits<double>::epsilon() || trial == v) {
                next.resize(sites);
                next[i] = next[ip] = u;
                next[j] = next[jp] = v;
                return {plan.strategy, plan.sites, {inverse, u * b, v * c, slope}, k};
            }
            if (h < 0.0) lo = v; else hi = v;
            v = lo < trial && trial < hi ? trial : lo + 0.5 * (hi - lo);
        }
    }
    return {};
}

struct AssociationWorkspace {
    AssociationStrengthWorkspace<double> strength;
    std::vector<double> delta, next, negative_residual;
    std::pair<std::vector<double>, std::vector<double>> products;
    Eigen::MatrixXd jacobian;
    Eigen::FullPivLU<Eigen::MatrixXd> newton;
    Eigen::PartialPivLU<Eigen::MatrixXd> partial;
    Eigen::VectorXd step;
};

// EqExclude: numerical iteration mechanics
inline std::vector<double> solve_site_fractions(
    double temperature,
    double molar_density,
    const std::vector<double>& mole_fractions,
    const Parameters& parameters,
    const std::vector<double>& sigma,
    const std::vector<double>& diameter,
    core::Convergence* record = nullptr,
    const std::vector<double>* start = nullptr,
    const std::vector<double>* strength = nullptr,
    bool pair_start = false,
    const policy::SolverOptions& options = {}, std::optional<core::Convergence>* first_numerical_failure = nullptr,
    const std::array<double, 4>* prepared = nullptr, AssociationWorkspace* workspace = nullptr,
    std::optional<AssociationAction>* accepted = nullptr, const AssociationPlan* plan = nullptr
) {
    if (accepted) accepted->reset();
    if (prepared) (void)packing_fraction_from_geometry(molar_density, (*prepared)[3]);
    else (void)packing_fraction_from_geometry(molar_density, mole_fractions, parameters, diameter);
    const auto count = parameters.site_count();
    core::Convergence convergence;
    core::stopping_criterion(convergence, options, policy::association);
    if (count == 0) {
        convergence.stop = core::classify(0.0, *convergence.criterion, {}, {}, false);
        if (record) *record = convergence;
        return {};
    }
    core::Scope scope("association_newton");
    AssociationWorkspace local;
    auto& scratch = workspace ? *workspace : local;
    auto& [bonded, trial_bonded] = scratch.products;
    auto& next = scratch.next;
    convergence.floor = std::numeric_limits<double>::epsilon() * count;
    if (!strength) scratch.delta = association_delta(temperature, molar_density, mole_fractions,
        parameters, sigma, diameter, static_cast<const ElectrolyteResult<double>*>(nullptr), prepared,
        std::move(scratch.delta), &scratch.strength);
    const auto& delta = strength ? *strength : scratch.delta;
    const double density = molar_density * NUMBER_DENSITY_PER_ANGSTROM3;
    const auto budget = static_cast<std::size_t>(policy::ASSOCIATION_MAX_ITERATIONS.value);
    const auto coupling = [&](std::size_t a, std::size_t b) {
        return density * mole_fractions[parameters.site_component[b]]
            * parameters.site_multiplicity[b] * delta[a * count + b];
    };
    const auto physical = [](const auto& point) {
        return std::all_of(point.begin(), point.end(), [](double x) {
            return x > policy::SITE_FRACTION_FLOOR.value && x <= policy::SITE_FRACTION_CEILING.value;
        });
    };
    const auto norm = [&](const auto& point, const auto& bonds) {
        ++convergence.evaluations;
        double residual = 0.0;
        for (std::size_t a = 0; a < count; ++a) {
            const double row = mass_action_residual(point[a], density * bonds[a]);
            if (!std::isfinite(row)) return std::numeric_limits<double>::infinity();
            residual = std::max(residual, std::abs(row));
        }
        return residual;
    };
    const auto trial = [&] {
        trial_bonded = bonded_densities(mole_fractions, parameters, next, delta, std::move(trial_bonded));
        return norm(next, trial_bonded);
    };
    const auto finish = [&](std::size_t iterations, core::Stop stop) {
        convergence.iterations = iterations;
        convergence.stop = stop;
        if (record) *record = convergence;
        scope.finish(convergence);
        if (stop == core::Stop::converged) scope.probe("site_fractions", next);
    };
    if (plan && plan->strategy != AssociationPlan::General) {
        const auto action = association_candidate(*plan, coupling, next, count, budget);
        if (action.strategy != AssociationPlan::General && physical(next)
            && (convergence.residual = trial()) <= convergence.criterion->value) {
            if (accepted) *accepted = action;
            finish(action.iterations, core::classify(convergence.residual, *convergence.criterion, {}, {}, false));
            return next;
        }
    }
    std::vector<double> fractions = start ? *start : std::vector<double>(count, 1.0);
    bonded = bonded_densities(mole_fractions, parameters, fractions, delta, std::move(bonded));
    std::optional<core::Convergence> first;
    bool full_pivot = false;
    core::ResidualHistory history;
    for (std::size_t iteration = 0;;) {
        const auto ordinal = iteration + (full_pivot ? budget : 0);
        next.resize(count);
        convergence.amplification.reset();
        const bool analytic_start = iteration == 0 && ((pair_start && !start)
            || density * *std::max_element(bonded.begin(), bonded.end()) > 1.0 / policy::ASSOCIATION_JACOBIAN_CONDITION.value);
        double residual = INFINITY;
        if (analytic_start) {
            for (std::size_t a = 0; a < count; ++a) {
                const double q = density * bonded[a];
                std::optional<double> partner;
                for (std::size_t b = 0; b < count; ++b) if (coupling(a, b) > 0.0) {
                    const double candidate = density * bonded[b];
                    if (partner && *partner != candidate) { partner = q; break; }
                    partner = candidate;
                }
                const double r = partner.value_or(q), c = 1.0 + (q - r);
                const double d = std::hypot(c, 2.0 * std::sqrt(r));
                next[a] = c >= 0.0 ? 2.0 / (c + d) : (d - c) / (2.0 * r);
            }
            if (physical(next)) residual = trial();
        }
        if (!std::isfinite(residual)) {
            auto& rhs = scratch.negative_residual;
            rhs.resize(count);
            for (std::size_t a = 0; a < count; ++a)
                rhs[a] = -mass_action_residual(fractions[a], density * bonded[a]);
            auto& matrix = scratch.jacobian;
            matrix = mass_action_jacobian(mole_fractions, parameters, fractions, density, delta, bonded, std::move(matrix));
            double pivot = 0.0;
            bool solved = false;
            // The scaled matrix has row dominance >= 1. Use the cheaper pivoting when the growth bound is safe.
            if (!full_pivot && matrix.allFinite() && matrix.minCoeff() >= 0.0
                && std::ldexp(policy::ASSOCIATION_JACOBIAN_CONDITION.value * count * matrix.maxCoeff(), count)
                    < *std::min_element(fractions.begin(), fractions.end())) {
                scratch.partial.compute(matrix);
                if (const auto ratio = admitted_pivot_ratio(scratch.partial)) {
                    scratch.step = scratch.partial.solve(Eigen::Map<const Eigen::VectorXd>(rhs.data(), count));
                    solved = scratch.step.allFinite();
                    for (std::size_t a = 0; solved && a < count; ++a)
                        solved = fractions[a] != 1.0 || fractions[a] + scratch.step[a] <= 1.0;
                    pivot = *ratio;
                }
            }
            if (!solved && matrix.allFinite()) {
                scratch.newton.compute(matrix);
                std::optional<core::NumericalRank> rank;
                solved = solve_linear(scratch.newton, rhs, scratch.step, &pivot, &first,
                    convergence.rank ? nullptr : &rank, fractions, ordinal);
                if (rank) {
                    auto& controls = rank->first_conditioning_warning->controls;
                    controls = {temperature, molar_density};
                    controls.insert(controls.end(), mole_fractions.begin(), mole_fractions.end());
                    core::AssociationObservations::publish(*rank);
                    convergence.rank = std::make_shared<core::NumericalRank>(std::move(*rank));
                }
            }
            if (solved) {
                double alpha = 1.0;
                for (std::size_t a = 0; a < count; ++a) {
                    const double step = scratch.step[a];
                    if (step < 0.0) alpha = std::min(alpha, policy::ASSOCIATION_BOUNDARY_FRACTION.value * fractions[a] / -step);
                    if (step > 0.0 && fractions[a] + step > 1.0) alpha = std::min(alpha, (1.0 - fractions[a]) / step);
                }
                const double current = iteration == 0 ? norm(fractions, bonded) : convergence.residual;
                for (; alpha > std::numeric_limits<double>::epsilon(); alpha *= 0.5) {
                    for (std::size_t a = 0; a < count; ++a) next[a] = fractions[a] + alpha * scratch.step[a];
                    if (physical(next) && (residual = trial()) < current) {
                        convergence.amplification = pivot;
                        break;
                    }
                    residual = INFINITY;
                }
            }
        }
        if (!std::isfinite(residual)) {
            for (std::size_t a = 0; a < count; ++a)
                next[a] = 0.5 * (fractions[a] + 1.0 / (1.0 + density * bonded[a]));
            residual = physical(next) ? trial() : INFINITY;
        }
        convergence.residual = residual;
        if (std::isfinite(residual)) history.push(residual);
        convergence.contraction = history.contraction();
        const auto stop = core::classify(residual, *convergence.criterion, {}, {}, false);
        if (stop == core::Stop::nonfinite || stop == core::Stop::converged) {
            finish(ordinal + 1, stop);
            if (first_numerical_failure) core::retain_first(*first_numerical_failure, first);
            if (stop == core::Stop::converged) { fractions.swap(next); return fractions; }
            throw core::ConvergenceFailure(convergence, first);
        }
        fractions.swap(next);
        bonded.swap(trial_bonded);
        if (++iteration < budget) continue;
        const auto exhaustion = core::classify(residual, *convergence.criterion, convergence.floor,
                                               convergence.contraction, true, convergence.amplification);
        if (full_pivot || exhaustion != core::Stop::converged_to_floor) {
            convergence.limit = core::WorkLimit::iterations;
            finish(ordinal + 1, exhaustion);
            if (first_numerical_failure) core::retain_first(*first_numerical_failure, first);
            throw core::ConvergenceFailure(convergence, first);
        }
        auto floor = convergence;
        floor.iterations = ordinal + 1;
        floor.stop = exhaustion;
        core::retain_first(first, floor);
        fractions = start ? *start : std::vector<double>(count, 1.0);
        bonded = bonded_densities(mole_fractions, parameters, fractions, delta, std::move(bonded));
        history.clear();
        convergence.rank.reset();
        full_pivot = true;
        iteration = 0;
    }
}

}  // namespace epcsaft
