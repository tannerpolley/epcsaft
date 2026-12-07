#include "properties/helmholtz_model.hpp"

#include "core/trace.hpp"
#include "core/linear_error.hpp"
#include "contributions/association.hpp"
#include "contributions/born.hpp"
#include "contributions/electrolyte.hpp"
#include "contributions/helmholtz.hpp"
#include "properties/helmholtz_tape.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <bitset>
#include <cstring>
#include <cmath>
#include <condition_variable>
#include <limits>
#include <iomanip>
#include <sstream>
#include <string_view>
#include <numeric>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>

namespace {
std::mutex cppad_slots_mutex;
// Runtime exit notifications may outlive an AMPL image: retain their mutexes and condition.
auto& cppad_slots = *new std::array<std::mutex, CPPAD_MAX_NUM_THREADS>;
auto& cppad_slot_exit = *new std::condition_variable;
bool cppad_parallel_enabled = false;
bool cppad_in_parallel() { return cppad_parallel_enabled; }

std::size_t cppad_thread_num() {
    thread_local const std::size_t slot = [] {
        std::lock_guard<std::mutex> lock(cppad_slots_mutex);
        for (std::size_t index = 0; index < cppad_slots.size(); ++index) {
            std::unique_lock<std::mutex> reservation(cppad_slots[index], std::try_to_lock);
            if (reservation.owns_lock()) {
                // Unlock after every TLS destructor, including earlier objects that use CppAD.
                std::notify_all_at_thread_exit(cppad_slot_exit, std::move(reservation));
                return index;
            }
        }
        throw std::runtime_error("CppAD thread slots exhausted (maximum 48 live threads)");
    }();
    return slot;
}

// Configure the library's CppAD statics before any worker can record a tape.
const bool cppad_initialized = [] {
    static std::once_flag once;
    std::call_once(once, [] {
        cppad_thread_num();
        (void)epcsaft::msa_screening_atomic();
        CppAD::thread_alloc::parallel_setup(
            CPPAD_MAX_NUM_THREADS, cppad_in_parallel, cppad_thread_num);
        CppAD::parallel_ad<double>();
        cppad_parallel_enabled = true;
    });
    return true;
}();
}  // namespace

namespace epcsaft {

struct ReferenceTaylorPreparation final {
    std::vector<std::vector<double>> path;
    std::shared_ptr<AssociationJacobian> factorization;
    PropertyActionDiagnostics diagnostics;
    ReferenceTaylorError error;
    double norm = 1.0;
};

struct detail::HelmholtzEvaluation final {
    AssociationWorkspace association;
    SegmentGeometry<double> geometry;
    AssociationJacobian derivative;
    Eigen::MatrixXd sensitivity, partials;
    Eigen::VectorXd site_vector;
    std::vector<double> composition, point, weights, direction, site_weights;
    PredicateSignature signature;
    std::vector<std::size_t> coordinates;
};

struct detail::StateContributions final {
    HelmholtzTape::Contributions values{};
    std::vector<double> permittivity_gradient;
};

HelmholtzModel::~HelmholtzModel() = default;
namespace {

bool positive_vector(const std::vector<double>& values) {
    return std::all_of(values.begin(), values.end(), [](double value) {
        return std::isfinite(value) && value > 0.0;
    });
}

template <typename Value>
bool symmetric(const std::vector<Value>& values, std::size_t size) {
    for (std::size_t row = 0; row < size; ++row) {
        for (std::size_t column = row + 1; column < size; ++column) {
            if (values[row * size + column] != values[column * size + row]) return false;
        }
    }
    return true;
}

}  // namespace

Eigen::MatrixXd AssociationJacobian::solve_partitioned(const Eigen::Ref<const Eigen::MatrixXd>& rhs) const {
    Eigen::MatrixXd result(rhs.rows(), rhs.cols());
    if (!present.empty()) result(present, Eigen::all) = supported->solve(Eigen::MatrixXd(rhs(present, Eigen::all)));
    Eigen::MatrixXd insertion = rhs(absent, Eigen::all);
    if (!present.empty()) insertion.noalias() -= coupling * result(present, Eigen::all);
    result(absent, Eigen::all) = inverse_diagonal.asDiagonal() * insertion;
    return result;
}

Eigen::VectorXd AssociationJacobian::solve_transpose(const Eigen::Ref<const Eigen::VectorXd>& rhs) const {
    if (absent.empty()) return full.transpose().solve(rhs);
    Eigen::VectorXd result(rhs.size());
    const Eigen::VectorXd insertion = inverse_diagonal.array() * rhs(absent).array();
    result(absent) = insertion;
    if (!present.empty()) {
        Eigen::VectorXd forcing = rhs(present);
        if (!insertion.isZero(0.0)) forcing.noalias() -= coupling.transpose() * insertion;
        result(present) = supported->transpose().solve(forcing);
    }
    return result;
}

void properties::site_factorization(
    AssociationJacobian& factorization,
    const std::vector<double>& sites,
    const std::vector<double>& composition,
    const Parameters& parameters,
    double number_density,
    const std::vector<double>& delta,
    PropertyActionStatus* status, AssociationWorkspace* scratch
) {
    if (sites.empty()) return;
    Eigen::MatrixXd local;
    std::vector<double> local_bonded;
    auto& matrix = scratch ? scratch->jacobian : local;
    auto& bonded = scratch ? scratch->products.first : local_bonded;
    bonded = bonded_densities(composition, parameters, sites, delta, std::move(bonded));
    matrix = mass_action_jacobian(composition, parameters, sites, number_density, delta, bonded, std::move(matrix));
    auto& [lu, supported, present, absent, coupling, diagonal] = factorization;
    lu.compute(matrix);
    lu.setThreshold(policy::ASSOCIATION_JACOBIAN_RANK.value * sites.size());
    const bool singular = lu.rank() < matrix.rows();
    if (singular || !admitted_pivot_ratio(lu)) {
        const auto failure = singular ? PropertyActionStatus::AssociationSingular : PropertyActionStatus::AssociationIllConditioned;
        if (status) { *status = failure; return; }
        std::string message = singular ? "association Jacobian is singular" : "association Jacobian is ill-conditioned";
        if (singular) for (const auto& id : parameters.site_ids) message += " " + id;
        throw AssociationJacobianFailure(failure, message);
    }
    present.clear();
    absent.clear();
    for (Eigen::Index a = 0; a < matrix.rows(); ++a)
        (composition[parameters.site_component[a]] == 0.0 ? absent : present).push_back(a);
    if (absent.empty()) return;
    if (!present.empty()) supported.emplace(matrix(present, present)).setThreshold(0.0);
    coupling = matrix(absent, present);
    diagonal = matrix.diagonal()(absent).cwiseInverse();
}

namespace {

template<class Result> Result association_result(Result result, const core::AssociationObservations& observations) {
    observations.merge(result.diagnostics.site_conditioning);
    return result;
}

// association_delta at a central state, or none for a model without sites.
std::vector<double> central_strength(const Parameters& parameters, double temperature, double density,
    const std::vector<double>& composition, const detail::SegmentGeometry<double>& geometry,
    std::vector<double> delta = {}, AssociationStrengthWorkspace<double>* scratch = nullptr) {
    return parameters.site_component.empty() ? std::vector<double>{}
        : association_delta(temperature, density, composition, parameters, geometry.sigma, geometry.diameter,
            static_cast<const std::array<double, 4>*>(nullptr), std::move(delta), scratch);
}
std::vector<double> central_strength(const Parameters& parameters, double temperature, double density,
    const std::vector<double>& composition) {
    return parameters.site_component.empty() ? std::vector<double>{} : central_strength(parameters, temperature, density,
        composition, detail::admitted_segment_geometry(temperature, parameters));
}

// One central association factorization with its rank and pivot diagnostics; a failure
// is reported through `status` and the factorization is still returned.
std::unique_ptr<AssociationJacobian> association_factorization(
    const Parameters& parameters, double density, const std::vector<double>& sites, const std::vector<double>& strength,
    const std::vector<double>& composition, PropertyActionStatus& status, PropertyActionDiagnostics& diagnostics, const policy::SolverOptions& options
) {
    if (sites.empty()) return nullptr;
    auto result = std::make_unique<AssociationJacobian>();
    properties::site_factorization(*result,
        sites, composition, parameters, density * NUMBER_DENSITY_PER_ANGSTROM3, strength, &status);
    diagnostics.site_factorizations = 1;
    diagnostics.site_rank = static_cast<std::size_t>(result->full.rank());
    if (!options.nested_solve) core::retain_rank(diagnostics.site_conditioning,
        core::conditioning(result->full, "implicit_site_fractions", 0, "endpoint"));
    const auto pivots = result->full.matrixLU().diagonal().cwiseAbs();
    if (pivots.size() != 0 && pivots.minCoeff() > 0.0) diagnostics.site_pivot_ratio = pivots.maxCoeff() / pivots.minCoeff();
    return result;
}

void require(bool condition, const char* field) {
    if (!condition) {
        throw std::invalid_argument(std::string("invalid ") + field);
    }
}

void require_molar_density(double molar_density) {
    if (!std::isfinite(molar_density) || molar_density <= 0.0)
        throw std::invalid_argument("invalid molar_density " + core::optional_number(molar_density)
            + " mol/m^3; need finite rho > 0 mol/m^3");
}

// Each law slot in double: tape replay skips the domain refusal (thermal-rule volumes: the double site solve).
void require_law_domain(double T, const Parameters& parameters, std::vector<double>* scratch = nullptr) {
    std::vector<double> local;
    auto& laws = scratch ? *scratch : local;
    laws = temperature_law_values(T, parameters, std::move(laws));
    const std::size_t sites = parameters.site_component.size(), components = parameters.segment_count.size();
    for (const auto& [kind, slot, law] : parameters.temperature_law_slot)  // kinds 3, 4 own site-pair slots
        temperature_law_value(T, parameters, laws, TemperatureLaw(kind), slot, kind > 2 ? sites : components);
}

PropertyActionDiagnostics replayed_diagnostics(PropertyActionDiagnostics diagnostics, std::size_t recordings = 0) {
    if (diagnostics.site_conditioning)
        diagnostics.site_conditioning = std::make_shared<core::NumericalRank>(*diagnostics.site_conditioning);
    diagnostics.site_factorizations = diagnostics.site_solves = diagnostics.pressure_factorizations = diagnostics.pressure_solves = 0;
    diagnostics.directional_paths = diagnostics.forward_sweeps = diagnostics.thermal_evaluations = 0;
    diagnostics.recordings = recordings;
    return diagnostics;
}

// Prepare the admitted T,V,n point and its site state for every tape projection.
struct PreparedPoint {
    std::vector<double> sites;
    std::optional<AssociationAction> association;
    core::Convergence convergence;
    std::optional<core::Convergence> first_failure;
};

PreparedPoint prepare(const HelmholtzModel& model, double temperature, double density,
    const std::vector<double>& x, detail::HelmholtzEvaluation& work, bool residual = true) {
    const auto& p = model.parameters();
    auto& geometry = work.geometry;
    geometry = detail::admitted_segment_geometry(temperature, p, std::move(geometry));
    (void)packing_fraction_from_geometry(density, x, p, geometry.diameter);
    PreparedPoint point;
    if (!residual) return point;
    auto& association = work.association;
    require_law_domain(temperature, p, &association.strength.laws);
    association.delta = central_strength(p, temperature, density, x, geometry,
        std::move(association.delta), &association.strength);
    if (p.site_count()) point.sites = solve_site_fractions(temperature, density, x, p, geometry.sigma, geometry.diameter,
        &point.convergence, nullptr, &association.delta, false, model.solver_options(), &point.first_failure,
        nullptr, &association, &point.association, &model.association_plan());
    return point;
}

struct Jet final {
    std::array<double, 16> coefficients{};
    std::size_t count = 0;

    Jet() = default;
    explicit Jet(std::size_t size) : count(size) {}
    std::size_t size() const { return count; }
    bool empty() const { return count == 0; }
    double& operator[](std::size_t i) { return coefficients[i]; }
    double operator[](std::size_t i) const { return coefficients[i]; }
    double& front() { return coefficients[0]; }
    double front() const { return coefficients[0]; }
    double back() const { return coefficients[count - 1]; }
};

Jet jet_add(const Jet& left, const Jet& right, double sign = 1.0) {
    Jet result(left.size());
    for (std::size_t i = 0; i < result.size(); ++i) result[i] = left[i] + sign * right[i];
    return result;
}
Jet jet_scale(const Jet& value, double scale) {
    Jet result = value;
    for (std::size_t i = 0; i < result.size(); ++i) result[i] *= scale;
    return result;
}
Jet operator*(const Jet& left, const Jet& right) {
    Jet result(left.size());
    for (std::size_t mask = 0; mask < result.size(); ++mask) {
        for (std::size_t subset = mask;; subset = (subset - 1) & mask) {
            result[mask] += left[subset] * right[mask ^ subset];
            if (subset == 0) break;
        }
    }
    return result;
}
Jet operator+(const Jet& left, const Jet& right) { return jet_add(left, right); }
Jet operator-(const Jet& left, const Jet& right) { return jet_add(left, right, -1.0); }
Jet operator*(double scale, const Jet& value) { return jet_scale(value, scale); }
Jet operator-(Jet value, double constant) {
    value.front() -= constant;
    return value;
}

Jet jet_inverse(const Jet& value) {
    if (value.empty() || !std::isfinite(value.front()) || value.front() == 0.0)
        throw std::domain_error("nonfinite jet inverse");
    Jet result(value.size());
    result.front() = 1.0 / value.front();
    for (std::size_t mask = 1; mask < value.size(); ++mask) {
        double known = 0.0;
        for (std::size_t subset = mask; subset != 0; subset = (subset - 1) & mask)
            known += value[subset] * result[mask ^ subset];
        result[mask] = -known * result.front();
    }
    return result;
}
Jet operator/(const Jet& left, const Jet& right) { return left * jet_inverse(right); }

// EqIDs: pressure, compressibility_factor, residual_enthalpy, residual_internal_energy,
// residual_entropy, residual_heat_capacity_cv, residual_heat_capacity_cp
double log_pressure_compressibility(double pressure, double temperature, double density) {
    return std::log(pressure / (GAS_CONSTANT_J_PER_MOL_K * temperature * density));
}

template<class S>
S pressure_value(const S& t, const S& rho, const S& phi_v) {
    return (GAS_CONSTANT_J_PER_MOL_K * t) * (rho - phi_v);
}
template<class S>
S pressure_temperature(const S& t, const S& rho, const S& phi_v, const S& phi_tv) {
    return GAS_CONSTANT_J_PER_MOL_K * ((rho - phi_v) - t * phi_tv);
}
template<class S>
S pressure_volume(const S& t, const S& rho, const S& phi_vv) {
    return (-GAS_CONSTANT_J_PER_MOL_K * t) * (rho * rho + phi_vv);
}
template<class S>
S residual_internal_energy(const S& t, const S& phi_t) {
    return -GAS_CONSTANT_J_PER_MOL_K * ((t * t) * phi_t);
}
template<class S>
S residual_enthalpy(const S& u, const S& t, const S& v, const S& phi_v) {
    return u - GAS_CONSTANT_J_PER_MOL_K * ((t * v) * phi_v);
}
template<class S>
S residual_entropy(const S& t, const S& phi, const S& phi_t) {
    return -GAS_CONSTANT_J_PER_MOL_K * (phi + t * phi_t);
}
template<class S>
S residual_cv(const S& t, const S& phi_t, const S& phi_tt) {
    return -GAS_CONSTANT_J_PER_MOL_K * (2.0 * (t * phi_t) + (t * t) * phi_tt);
}
template<class S>
S residual_cp(const S& t, const S& cv, const S& p_t, const S& v_p) {
    return cv - t * ((p_t * p_t) * v_p) - GAS_CONSTANT_J_PER_MOL_K;
}

// log(v0 (1 + u)), v0 > 0, with nilpotent u: the series ends at the jet's direction count.
Jet jet_log(const Jet& value) {
    Jet u = jet_scale(value, 1.0 / value.front()), power, result(value.size());
    u.front() = 0.0;
    power = u;
    for (std::size_t k = 1; (std::size_t(1) << (k - 1)) < value.size(); ++k) {
        result = jet_add(result, power, (k % 2 ? 1.0 : -1.0) / static_cast<double>(k));
        power = power * u;
    }
    result.front() = std::log(value.front());
    return result;
}

struct ActionDirection final {
    double temperature = 0.0, molar_density = 0.0;
    std::vector<double> composition, parameter;
};

struct TaylorPath {
    std::vector<std::vector<double>> outputs;
    double residual = 0.0;
};

struct TaylorPathKey {
    std::size_t order = 0;
    double density_motion = 0.0;
    std::vector<double> tangent;

    bool operator<(const TaylorPathKey& other) const {
        if (order != other.order) return order < other.order;
        const int density = std::memcmp(&density_motion, &other.density_motion, sizeof(double));
        return density ? density < 0 : ReferenceTaylorKeyLess{}(tangent, other.tangent);
    }
};
using TaylorPaths = std::map<TaylorPathKey, TaylorPath>;

struct ActionContext final {
    detail::HelmholtzTape& tape;
    const std::vector<double>& point;
    double molar_density;
    const std::vector<ActionDirection>& directions;
    const AssociationJacobian* factorization;
    std::vector<std::size_t> unit_ids = {};  // e_i amount directions at fixed T and V, for mu_i
    struct CachedPath final {
        std::size_t order = 0;
        TaylorPath local;
        const TaylorPath* path = nullptr;
    };
    std::map<std::tuple<std::size_t, std::size_t, std::size_t>, CachedPath> paths;
    std::size_t forward_sweeps = 0, solves = 0;
    std::size_t maximum_order = 0;
    bool planning = false;
    double coefficient_residual = 0.0;
    const AssociationAction* association = nullptr;
    TaylorPaths* shared_paths = nullptr;

    std::vector<std::vector<double>> coefficients = {};
    TaylorPathKey shared_key{};

    void run() {
        for (auto& [key, entry] : paths) {
            if (entry.path) continue;
            const auto [mask, temperature, volume] = key;
            coefficients.resize(entry.order + 1);
            coefficients[0] = point;
            double density_motion = 0.0;
            for (std::size_t k = 1; k <= entry.order; ++k) coefficients[k].assign(point.size(), 0.0);
            if (entry.order) {
                auto& tangent = coefficients[1];
                for (std::size_t i = 0; i < directions.size(); ++i) {
                    if (!(mask & (std::size_t(1) << i))) continue;
                    const auto& direction = directions[i];
                    tangent[0] += direction.temperature;
                    density_motion += direction.molar_density;
                    std::size_t coordinate = 2;
                    for (double value : direction.composition) tangent[coordinate++] += value;
                    for (double value : direction.parameter) tangent[coordinate++] += value;
                }
                tangent[0] += static_cast<double>(temperature) * point[0];
                tangent[1] = -density_motion / (molar_density * molar_density) + static_cast<double>(volume) / molar_density;
            }
            for (std::size_t k = 2; k <= entry.order; ++k)
                coefficients[k][1] = (k & 1 ? -1.0 : 1.0)
                    * std::pow(density_motion, static_cast<int>(k)) / std::pow(molar_density, static_cast<int>(k + 1));
            auto& path = [&]() -> TaylorPath& {
                if (!shared_paths) return entry.local;
                // The common center is fixed. The tangent and density motion determine every higher coefficient.
                shared_key.order = entry.order;
                shared_key.density_motion = entry.order > 1 ? density_motion : 0.0;
                if (entry.order) shared_key.tangent = coefficients[1];
                else shared_key.tangent.clear();
                return shared_paths->try_emplace(shared_key).first->second;
            }();
            if (path.outputs.empty())
                tape.implicit_taylor(coefficients, entry.order, factorization, &solves, &forward_sweeps,
                    &path.residual, &path.outputs, nullptr, nullptr, association);
            coefficient_residual = std::max(coefficient_residual, path.residual);
            entry.path = &path;
        }
        planning = false;
    }

    double coefficient(std::size_t mask, std::size_t temperature, std::size_t volume,
        std::size_t order, std::size_t output) {
        auto& entry = paths[{mask, temperature, volume}];
        if (!planning) return entry.path->outputs.at(order)[output];
        if (mask == 0 && temperature + volume != 0) order = std::max(order, maximum_order);
        if (entry.path && entry.order < order) throw std::logic_error("action path order was not planned");
        entry.order = std::max(entry.order, order);
        return 0.0;
    }

    Jet extract(
        const std::vector<std::size_t>& ids, std::size_t extra_temperature,
        std::size_t extra_volume, std::size_t output
    ) {
        const std::size_t combinations = std::size_t(1) << ids.size();
        const double temperature_scale = extra_temperature == 0 ? 1.0
            : extra_temperature == 1 ? point[0] : point[0] * point[0];
        Jet result(combinations);
        for (std::size_t target = 0; target < combinations; ++target) {
            std::array<std::size_t, 4> selected_ids;
            std::size_t selected_count = 0;
            for (std::size_t i = 0; i < ids.size(); ++i)
                if (target & (std::size_t(1) << i)) selected_ids[selected_count++] = ids[i];
            const std::size_t labels = selected_count + extra_temperature + extra_volume;
            double value = 0.0;
            const std::size_t subsets = std::size_t(1) << labels;
            for (std::size_t selected = 1; selected < subsets; ++selected) {
                std::size_t mask = 0, temperature = 0, volume = 0;
                for (std::size_t i = 0; i < selected_count; ++i)
                    if (selected & (std::size_t(1) << i))
                        mask |= std::size_t(1) << selected_ids[i];
                for (std::size_t i = selected_count; i < labels; ++i) {
                    if (!(selected & (std::size_t(1) << i))) continue;
                    if (i < selected_count + extra_temperature) ++temperature;
                    else ++volume;
                }
                const double sign = std::bitset<std::numeric_limits<std::size_t>::digits>(selected).count() % 2
                    == labels % 2 ? 1.0 : -1.0;
                value += sign * coefficient(mask, temperature, volume, labels, output);
            }
            if (labels == 0) value = coefficient(0, 0, 0, 0, output);
            result[target] = (extra_volume
                ? value * std::pow(molar_density, static_cast<int>(extra_volume)) : value)
                / temperature_scale;
        }
        return result;
    }
};

Jet temperature_jet(const ActionContext& context, const std::vector<std::size_t>& ids) {
    Jet result(std::size_t(1) << ids.size());
    result.front() = context.point[0];
    for (std::size_t i = 0; i < ids.size(); ++i)
        result[std::size_t(1) << i] = context.directions[ids[i]].temperature;
    return result;
}

Jet volume_jet(const ActionContext& context, const std::vector<std::size_t>& ids) {
    Jet result(std::size_t(1) << ids.size());
    result.front() = context.point[1];
    for (std::size_t mask = 1; mask < result.size(); ++mask) {
        const std::size_t order =
            std::bitset<std::numeric_limits<std::size_t>::digits>(mask).count();
        double density_product = 1.0;
        for (std::size_t i = 0; i < ids.size(); ++i)
            if (mask & (std::size_t(1) << i))
                density_product *= context.directions[ids[i]].molar_density;
        result[mask] = (order & 1 ? -1.0 : 1.0)
            * std::tgamma(static_cast<double>(order + 1)) * density_product
            / std::pow(context.molar_density, static_cast<int>(order + 1));
    }
    return result;
}

struct PropertyJets final {
    std::array<Jet, 5> ideal, residual;
    std::vector<Jet> chemical_potential;  // residual mu_i / RT; ln Z is added at fixed P
    Jet pressure, volume_temperature, volume_pressure;
    double pressure_slope = 0.0;
};

PropertyJets property_jets(
    ActionContext& context, const std::vector<std::size_t>& ids,
    const std::array<bool, 5>& need_ideal,
    const std::array<bool, 5>& need_residual, bool need_pressure, bool need_fugacity = false
) {
    PropertyJets result;
    result.chemical_potential.resize(context.unit_ids.size());
    for (std::size_t i = 0; i < 5; ++i) {
        if (need_ideal[i] && context.tape.ideal_available)
            result.ideal[i] = context.extract(ids, 0, 0, context.tape.ideal_offset + i);
    }
    const bool h = need_residual[0], u = need_residual[1], s = need_residual[2];
    const bool cp = need_residual[3], cv = need_residual[4];
    if (!std::any_of(need_residual.begin(), need_residual.end(), [](bool value) { return value; })
        && !need_pressure && !need_fugacity) return result;
    const auto temperature = temperature_jet(context, ids);
    const auto volume = volume_jet(context, ids);
    const auto derivative = [&](std::size_t t, std::size_t v) { return context.extract(ids, t, v, 0); };
    const auto phi = s ? derivative(0, 0) : Jet();
    const auto phi_t = h || u || s || cp || cv ? derivative(1, 0) : Jet();
    const auto phi_v = h || cp || need_pressure ? derivative(0, 1) : Jet();
    const auto phi_tt = cp || cv ? derivative(2, 0) : Jet();
    const auto phi_tv = cp ? derivative(1, 1) : Jet();
    const auto phi_vv = cp ? derivative(0, 2) : Jet();
    // EqID: log_fugacity_coefficient -- d(A_res/RT)/dn_i at fixed T, V and other amounts.
    auto unit = ids;
    unit.push_back(0);
    for (std::size_t k = 0; need_fugacity && k < context.unit_ids.size(); ++k) {
        unit.back() = context.unit_ids[k];
        const Jet mu = context.extract(unit, 0, 0, 0);
        if (context.planning) continue;
        auto& potential = result.chemical_potential[k];
        potential = Jet(temperature.size());
        std::copy_n(mu.coefficients.begin() + potential.size(), potential.size(), potential.coefficients.begin());
    }
    if (context.planning) return result;

    const auto internal = h || u ? residual_internal_energy(temperature, phi_t) : Jet();
    if (u) result.residual[1] = internal;
    if (h) result.residual[0] = residual_enthalpy(internal, temperature, volume, phi_v);
    if (s) result.residual[2] = residual_entropy(temperature, phi, phi_t);
    if (cv || cp) result.residual[4] = residual_cv(temperature, phi_t, phi_tt);
    const auto density = cp || need_pressure ? jet_inverse(volume) : Jet();
    if (need_pressure) result.pressure = pressure_value(temperature, density, phi_v);
    if (cp) {
        const auto p_v = pressure_volume(temperature, density, phi_vv);
        result.pressure_slope = -p_v.front() * context.point[1] * context.point[1];
        if (std::isfinite(p_v.front()) && p_v.front() != 0.0) {
            const auto p_t = pressure_temperature(temperature, density, phi_v, phi_tv);
            result.volume_pressure = jet_inverse(p_v);
            result.volume_temperature = -1.0 * (p_t * result.volume_pressure);
            result.residual[3] = residual_cp(temperature, result.residual[4], p_t, result.volume_pressure);
        }
    }
    return result;
}

bool is_caloric(PropertyObservable observable) { return static_cast<std::size_t>(observable) < CALORIC_PROPERTY_COUNT; }
bool is_ideal(PropertyObservable observable) { return is_caloric(observable) && property_family(observable) == 0; }
bool is_fugacity(PropertyObservable observable) { return observable == PropertyObservable::LogFugacityCoefficient; }
bool is_volume_partial(PropertyObservable observable) { return !is_caloric(observable) && !is_fugacity(observable); }
bool is_total(PropertyObservable observable) { return is_caloric(observable) && property_family(observable) == 2; }
std::size_t property_index(PropertyObservable observable) {
    return is_volume_partial(observable) ? 3 : is_fugacity(observable) ? 0 : property_kind(observable);
}
bool is_heat_capacity(PropertyObservable observable) {
    const auto index = property_index(observable);
    return !is_fugacity(observable) && (index == 3 || index == 4);
}
void append_active_parameter_values(const HelmholtzModel& model, std::vector<double>& values) {
    for (const auto& item : model.active_parameters())
        values.push_back(detail::family_values(model.parameters(), item.family).first[item.indices.front()]);
}

// The tape's independent point (T, V, n, theta).
std::vector<double> action_point(
    const HelmholtzModel& model, double temperature, double volume,
    const std::vector<double>& amounts, bool fixed_parameters = false, std::vector<double> point = {}
) {
    point.assign({temperature, volume});
    point.insert(point.end(), amounts.begin(), amounts.end());
    if (!fixed_parameters) append_active_parameter_values(model, point);
    return point;
}

void validate_parameter_coordinate(
    const HelmholtzModel& model, ParameterFamily family,
    const std::vector<std::size_t>& indices, bool active
) {
    const auto& parameters = model.parameters();
    if (active) detail::validate_active_screening_coordinate(parameters, family);
    const auto& values = detail::family_values(parameters, family);
    require(!indices.empty(), "parameter indices");
    for (const auto index : indices) require(index < values.second, "parameter index");
    using detail::SlotLayout;
    const auto& metadata = detail::family_storage<Parameters>(family);
    const bool association = metadata.layout == SlotLayout::SitePair;
    if (!association && metadata.layout != SlotLayout::ComponentPair) {
        require(indices.size() == 1, "scalar parameter coordinate");
        if (metadata.layout == SlotLayout::Charged)
            require(parameters.charge_number[indices.front()] != 0, "electrolyte coordinate needs charged slot");
        if (metadata.layout == SlotLayout::NeutralDielectric)
            require(parameters.charge_number[indices.front()] == 0 && density_temperature_permittivity(parameters.permittivity_form),
                "dielectric coordinate needs a neutral density-temperature slot");
        return;
    }
    const auto size = association ? parameters.site_count() : parameters.component_count();
    const auto first = indices.front(), row = first / size, column = first % size;
    if (row == column) {
        require(indices.size() == 1 && (association || !active), "diagonal parameter coordinate");
    } else {
        require(indices.size() == 2 && first < indices[1]
            && indices[1] == column * size + row, "reciprocal parameter coordinate");
    }
    // A law owns its slot and a thermal combining rule its edge, so their stored constants are unconsumed.
    const bool slope = family == ParameterFamily::KijReciprocalTemperatureSlope;
    for (const auto index : indices) {
        require(!active || !association || parameters.association_active[index] != 0, "inactive association coordinate");
        require(!active || !slope || parameters.k_ij_reference_temperature_k[index] > 0.0, "k_ij slope without reference temperature");
        for (const auto& [target, slot, law] : parameters.temperature_law_slot)
            require(!active || target != static_cast<int>(metadata.law) || static_cast<std::size_t>(slot) != index, "unconsumed law-owned coordinate");
        for (const auto& rule : parameters.association_thermal_rule)
            require(!active || !association || static_cast<std::size_t>(rule[0]) != index, "unconsumed law-owned coordinate");
    }
}

void validate_action_request(
    const HelmholtzModel& model,
    const std::vector<PropertyObservable>& observables,
    const std::vector<DensityActionDirection>& directions
) {
    require(directions.size() <= 3, "action order");
    std::vector<bool> seen(static_cast<std::size_t>(PropertyObservable::LogFugacityCoefficient) + 1, false);
    for (const auto observable : observables) {
        const auto index = static_cast<std::size_t>(observable);
        require(index < seen.size() && !seen[index], "observables");
        seen[index] = true;
    }
    const auto components = model.parameters().component_count();
    for (const auto& direction : directions) {
        require(direction.composition.size() == components,
            "direction composition");
        require(std::isfinite(direction.temperature)
            && std::isfinite(direction.molar_density), "direction");
        require(all_finite(direction.composition), "direction composition");
        // A direction's size carries its coordinate's units, so each sum's defect is relative to its own terms.
        double balance = 0.0, charge = 0.0, size = 0.0, charge_size = 0.0;
        for (std::size_t i = 0; i < components; ++i) {
            const double term = direction.composition[i] * model.parameters().charge_number[i];
            balance += direction.composition[i];
            charge += term;
            size += std::abs(direction.composition[i]);
            charge_size += std::abs(term);
        }
        require(std::abs(balance) <= policy::COMPOSITION_SUM_TOLERANCE.value * std::max(1.0, size),
            "direction composition balance");
        require(std::abs(charge) <= policy::COMPOSITION_SUM_TOLERANCE.value * std::max(1.0, charge_size),
            "direction charge balance");
        for (const auto& parameter : direction.parameter) {
            require(std::isfinite(parameter.value), "direction parameter");
            validate_parameter_coordinate(model, parameter.family, parameter.indices, false);
        }
    }
}

std::vector<double> project_parameters(const HelmholtzModel& model, const std::vector<ParameterActionDirection>& requested) {
    std::vector<double> result(model.active_parameters().size(), 0.0);
    for (const auto& item : requested) {
        for (std::size_t coordinate = 0; coordinate < model.active_parameters().size(); ++coordinate) {
            const auto& active = model.active_parameters()[coordinate];
            if (active.family == item.family && active.indices == item.indices) {
                result[coordinate] += item.value;
                break;
            }
        }
    }
    return result;
}

struct ActionPlan final {
    std::array<bool, 5> ideal{}, residual{};
    bool pressure = false, fugacity = false;
};

// {ideal and total entropy, every other result}: a neutral insertion follows its infinite-dilution limit (#73)
// except through x ln x and in a model with a multipole term, whose A2-only branch with every moment absent
// omits A3 beyond second composition order (full EOS 4.1); an ionic insertion is singular throughout.
std::array<PropertyActionStatus, 2> support_status(
    const HelmholtzModel& model, const std::vector<double>& composition,
    const std::vector<ActionDirection>& directions
) {
    bool support = false, ionic = false;
    for (const auto& direction : directions) {
        for (std::size_t i = 0; i < composition.size(); ++i) {
            if (composition[i] != 0.0 || direction.composition[i] == 0.0) continue;
            (model.parameters().charge_number[i] == 0 ? support : ionic) = true;
        }
    }
    const auto status = [&](bool singular) { return ionic ? PropertyActionStatus::IonicInsertion
        : singular ? PropertyActionStatus::SupportChange : PropertyActionStatus::Available; };
    const auto& parameters = model.parameters();
    const bool multipole = !parameters.dipole_count.empty() || !parameters.quadrupole_count.empty();
    return {status(support), status(support && multipole)};
}

bool ionic_insertion_value(const Parameters& p, const std::vector<double>& x, std::size_t component, bool charged) {
    if (!charged && p.charge_number[component] != 0) return true;
    for (const auto& [s, i, j, k] : p.cation_mixing)
        if (x[s] == 0.0 && ((component == i && x[i] == 0.0 && x[j] > 0.0)
            || (component == j && x[j] == 0.0 && x[i] > 0.0))) return true;
    return false;
}

PropertyJets action_jets(ActionContext& context, const std::vector<std::size_t>& ids,
    const ActionPlan& plan, PropertyActionStatus association_status, bool pressure = false) {
    auto residual = plan.residual;
    const bool association_available = association_status == PropertyActionStatus::Available;
    if (!context.tape.residual_available) residual.fill(false);
    else if (!association_available) residual[3] = residual[4] = false;
    return property_jets(context, ids, plan.ideal, residual, pressure,
        plan.fugacity && context.tape.residual_available && association_available);
}

PropertyActionBatch publish_actions(
    const ActionContext& context, const std::vector<std::size_t>& ids,
    const std::vector<PropertyObservable>& observables, const ActionPlan& plan, const PropertyJets& jets,
    std::array<PropertyActionStatus, 2> support, PropertyActionStatus ideal_status,
    PropertyActionStatus association_status, bool thermal_boundary,
    bool temperature_action, bool pressure_chart, double pressure_slope
) {
    const bool association_available = association_status == PropertyActionStatus::Available;
    const bool zero_action = std::any_of(ids.begin(), ids.end(), [&](std::size_t id) {
        const auto& direction = context.directions[id];
        return direction.temperature == 0.0 && direction.molar_density == 0.0
            && std::all_of(direction.composition.begin(), direction.composition.end(),
            [](double value) { return value == 0.0; })
            && std::all_of(direction.parameter.begin(), direction.parameter.end(),
            [](double value) { return value == 0.0; });
    });
    PropertyActionBatch result;
    result.results.reserve(observables.size());
    for (const auto observable : observables)
    for (std::size_t component = 0; component < (is_fugacity(observable) ? context.unit_ids.size() : 1); ++component) {
        const auto index = property_index(observable);
        const bool ideal = is_ideal(observable), total = is_total(observable), fugacity = is_fugacity(observable);
        PropertyActionResult item{observable, std::nullopt, std::nullopt, std::nullopt, PropertyActionStatus::Available,
            ids.size() + (is_heat_capacity(observable) ? 2 : 1)};
        if (fugacity) item.component = component;
        const Jet& residual_jet = fugacity ? jets.chemical_potential[component] : jets.residual[index];
        result.maximum_energy_order = std::max(result.maximum_energy_order, item.energy_order);
        if ((ideal || total) && ideal_status != PropertyActionStatus::Available)
            item.status = ideal_status;
        else if ((ideal || total) && thermal_boundary && temperature_action)
            item.status = PropertyActionStatus::ThermalBoundary;
        else if (const auto s = support[(ideal || total) && index == 2 ? 0 : 1]; s != PropertyActionStatus::Available)
            item.status = s;
        else if ((!ideal || (pressure_chart && index == 2)) && !association_available)
            item.status = association_status;
        else if (!ideal && !context.tape.residual_available)
            item.status = PropertyActionStatus::CentralPropertyUnavailable;
        const double slope = pressure_chart ? pressure_slope
            : plan.pressure ? jets.pressure_slope : pressure_slope;
        if (item.status == PropertyActionStatus::Available
            && (pressure_chart || (!ideal && index == 3))
            && (!std::isfinite(slope) || slope <= 0.0))
            item.status = PropertyActionStatus::PressureSingular;

        const auto& volume = observable == PropertyObservable::MolarVolumeTemperatureDerivative
            ? jets.volume_temperature : jets.volume_pressure;
        const auto select = [&](bool action) -> std::optional<double> {
            const auto get = [&](const Jet& jet) { return action ? jet.back() : jet.front(); };
            if (is_volume_partial(observable)) return volume.empty() ? std::nullopt : std::optional<double>(get(volume));
            if ((ideal || total) && jets.ideal[index].empty()) return std::nullopt;
            if (!ideal && residual_jet.empty()) return std::nullopt;
            return (ideal || total ? get(jets.ideal[index]) : 0.0) + (ideal ? 0.0 : get(residual_jet));
        };
        if (item.status != PropertyActionStatus::PressureSingular || index != 3) item.value = select(false);
        if (item.status == PropertyActionStatus::Available)
            item.action = zero_action && (!is_volume_partial(observable) || !volume.empty())
                ? std::optional<double>(0.0) : select(true);
        if (item.value.has_value() && !std::isfinite(*item.value)) {
            item.value.reset();
            item.action.reset();
            item.status = PropertyActionStatus::Nonfinite;
        }
        if (item.action.has_value() && !std::isfinite(*item.action)) {
            item.action.reset();
            item.status = PropertyActionStatus::Nonfinite;
        }
        result.results.push_back(std::move(item));
    }
    return result;
}
void validate_cation_mixing(const Parameters& p) {
    const auto size = p.cation_mixing.size();
    require(p.cation_pair_mixing.size() == size && p.cation_triple_mixing.size() == size, "cation mixing record");
    std::set<std::pair<int,int>> pairs;
    for (const auto& [s, i, j, k] : p.cation_mixing) {
        require(pairs.emplace(i,j).second, "duplicate cation mixing pair");
        for (const int index : {s, i, j, k}) require(index >= 0 && static_cast<std::size_t>(index) < p.component_count(), "cation mixing index");
        require(i < j && p.charge_number[s] == 0 && p.charge_number[i] > 0 && p.charge_number[j] > 0
            && p.charge_number[k] < 0 && p.electrolyte_form.declared(), "cation mixing participants");
        require(std::isfinite(p.molar_mass_kg_per_mol[s]) && p.molar_mass_kg_per_mol[s] > 0.0
            && all_finite(p.cation_pair_mixing) && all_finite(p.cation_triple_mixing), "cation mixing values");
    }
}
}  // namespace

HelmholtzModel::HelmholtzModel(
    Parameters parameters,
    std::vector<detail::ActiveParameter> active,
    std::optional<ThermochemistryRecord> thermochemistry, policy::SolverOptions solver_options
)
    : solver_options_(solver_options.resolved({})), parameters_(std::move(parameters)), active_(std::move(active)),
      thermochemistry_(std::move(thermochemistry)) {
    const std::size_t components = parameters_.component_count();
    const std::size_t sites = parameters_.site_count();
    const std::size_t pairs = components * components;
    const std::size_t site_pairs = sites * sites;
    if (parameters_.ideal_gas) {
        require(components > 0 && positive_vector(parameters_.molar_mass_kg_per_mol), "ideal-gas molar masses");
        require(parameters_.charge_number.size() == components && std::all_of(parameters_.charge_number.begin(),
            parameters_.charge_number.end(), [](int z) { return z == 0; }), "ideal-gas neutral species");
        require(active_.empty() && parameters_.segment_count.empty() && parameters_.sigma_constant.empty()
            && parameters_.dispersion_energy_over_k.empty() && sites == 0 && !parameters_.electrolyte_form.declared()
            && !parameters_.permittivity_form.declared(), "ideal-gas unconsumed residual inputs");
        if (thermochemistry_) validate_thermochemistry(*thermochemistry_, components);
        return;
    }
    const auto& p = parameters_;
    require(components > 0, "segment_count");
    const auto sigma_terms = p.sigma_term_component.size(), permittivity_terms = p.permittivity_term_component.size();
    struct Field {
        const std::vector<double>& values;
        std::size_t count;
        const char* name;
        bool finite = true;
    };
    for (const Field& field : std::initializer_list<Field>{
        {p.sigma_constant, components, "sigma_constant", false},
        {p.dispersion_energy_over_k, components, "dispersion_energy_over_k", false},
        {p.molar_mass_kg_per_mol, components, "molar_mass"},
        {p.relative_permittivity, components, "relative_permittivity"},
        {p.packing_diameter_angstrom, components, "packing_diameter", false},
        {p.debye_huckel_diameter_angstrom, components, "debye_huckel_diameter", false},
        {p.born_diameter_angstrom, components, "born_diameter", false},
        {p.solvation_factor, components, "solvation_factor", false},
        {p.permittivity_reference_temperature_k, components, "permittivity_reference_temperature"},
        {p.ion_suppression_coefficient, components, "ion_suppression_coefficient"},
        {p.dielectric_volume_m3_per_mol, components, "dielectric_volume"},
        {p.dielectric_temperature_k, components, "dielectric_temperature"},
        {p.dipole_scaling_debye2, components, "dipole_scaling"},
        {p.polarizability_scaling_angstrom3, components, "polarizability_scaling"},
        {p.correlation_integral_parameter, components, "correlation_integral"},
        {p.k_ij, pairs, "k_ij"},
        {p.k_ij_reciprocal_temperature_slope, pairs, "k_ij_temperature_slope"},
        {p.k_ij_reference_temperature_k, pairs, "k_ij_reference_temperature"},
        {p.l_ij, pairs, "l_ij"},
        {p.association_energy_over_k, site_pairs, "association_energy_over_k"},
        {p.association_volume, site_pairs, "association_volume"},
        {p.sigma_term_amplitude, sigma_terms, "sigma_amplitude"},
        {p.sigma_term_exponent, sigma_terms, "sigma_exponent"},
        {p.permittivity_term_coefficient, permittivity_terms, "permittivity_coefficient"},
    }) {
        require(field.values.size() == field.count, field.name);
        if (field.finite) require(all_finite(field.values), field.name);
    }
    require(p.charge_number.size() == components, "charge_number");
    require(p.molecular_ion.empty() || p.molecular_ion.size() == components, "charged_molecule_ion");
    require(p.association_active.size() == site_pairs, "association_active");
    require(p.site_multiplicity.size() == sites, "site_multiplicity");
    require(p.permittivity_term_power.size() == permittivity_terms, "permittivity_power");
    validate_cation_mixing(p);
    require(positive_vector(p.segment_count), "segment_count");
    require(positive_vector(p.sigma_constant), "sigma_constant");
    require(std::all_of(
        p.dispersion_energy_over_k.begin(),
        p.dispersion_energy_over_k.end(),
        [](double value) { return std::isfinite(value) && value >= 0.0; }
    ), "dispersion_energy_over_k");
    for (std::size_t component = 0; component < components; ++component) {
        const double mass = p.molar_mass_kg_per_mol[component];
        require(std::isfinite(mass) && mass >= 0.0, "molar_mass");
        require(p.charge_number[component] != 0 || mass > 0.0, "molar_mass");
    }
    auto l_ij = p.l_ij;  // l_ij < 1 keeps the cross diameter positive; a law owns its pair's value
    for (const auto& [target, slot, law] : p.temperature_law_slot)
        if (target == static_cast<int>(TemperatureLaw::Lij)) l_ij.at(slot) = l_ij.at(slot % components * components + slot / components) = 0.0;
    for (std::size_t pair = 0; pair < pairs; ++pair)
        require(l_ij[pair] < 1.0, ("l_ij for pair " + std::to_string(pair / components) + "/" + std::to_string(pair % components)).c_str());
    require(symmetric(p.k_ij, components), "k_ij symmetry");
    require(symmetric(p.l_ij, components), "l_ij symmetry");
    require(symmetric(p.association_active, sites), "association_active symmetry");
    require(symmetric(p.association_energy_over_k, sites),
            "association_energy_over_k symmetry");
    require(symmetric(p.association_volume, sites),
            "association_volume symmetry");
    // build_parameters admits law structure; coefficients are the active values a fit may change.
    const std::size_t terms = p.temperature_law_term_law.size();
    require(p.temperature_law_coefficient.size() == terms && p.temperature_law_term_power.size() == terms
        && all_finite(p.temperature_law_coefficient), "temperature_law_coefficient");
    const auto indices_valid = [components](const auto& indices, const char* field) {
        for (int component : indices) require(component >= 0 && static_cast<std::size_t>(component) < components, field);
    };
    indices_valid(p.site_component, "site_component");
    for (const int active : p.association_active) require(active >= 0 && active <= 2, "association_active");
    for (std::size_t pair = 0; pair < site_pairs; ++pair) {
        if (!p.association_active[pair]) continue;
        require(p.association_energy_over_k[pair] >= 0.0, "association_energy_over_k");
        require(p.association_volume[pair] >= 0.0, "association_volume");
    }
    indices_valid(p.sigma_term_component, "sigma_term_component");
    indices_valid(p.permittivity_term_component, "permittivity_term_component");
    for (std::size_t component = 0; component < components; ++component) {
        if (p.charge_number[component] == 0) {
            continue;
        }
        require(molecular_ion(parameters_, component) || p.packing_diameter_angstrom[component] > 0.0,
                "packing_diameter");
        require(msa_screening(p.electrolyte_form) || p.debye_huckel_diameter_angstrom[component] > 0.0,
                "debye_huckel_diameter");
        if (born_charging(p.electrolyte_form)) {
            require(p.born_diameter_angstrom[component] > 0.0,
                    "born_diameter");
        }
    }
    if (born_charging(p.electrolyte_form)) {
        require(p.ionic_region_relative_permittivity > 0.0,
                "ionic_region_relative_permittivity");
    }
    require(std::isfinite(p.ionic_region_relative_permittivity),
            "ionic_region_relative_permittivity");
    require(std::isfinite(p.born_c_shell), "born_c_shell");
    require(std::isfinite(p.born_c_dielectric), "born_c_dielectric");
    if (solvent_weighted_permittivity(p.permittivity_form)) {
        require(p.permittivity_solvent.size() == components, "permittivity solvent size");
        require(std::count(p.permittivity_solvent.begin(), p.permittivity_solvent.end(), 1) > 0, "permittivity solvent set");
        for (std::size_t i = 0; i < components; ++i) {
            const int member = p.permittivity_solvent[i];
            require(member == 0 || member == 1, "permittivity solvent membership");
            require(!member || (p.charge_number[i] == 0 && (p.relative_permittivity[i] > 0.0
                || std::find(p.permittivity_term_component.begin(), p.permittivity_term_component.end(), i) != p.permittivity_term_component.end())), "permittivity neutral solvent");
        }
    }
    if (p.permittivity_form.is(PermittivityForm::SolventVolumeWeighting)) {
        const auto& volumes = p.solvent_molar_volume_m3_per_mol;
        require(volumes.size() == components && all_finite(volumes) && p.permittivity_solvent_normalized, "permittivity solvent volumes");
        for (std::size_t i = 0; i < components; ++i)
            require(p.permittivity_solvent[i] ? volumes[i] > 0.0 : volumes[i] == 0.0, "permittivity solvent volume");
    }
    // ComponentMixing stays defined on ions alone (Bulow 2019 Eq. 7). IonSuppression and DensityTemperature
    // average neutral-solvent records; Rueben 2024 fit DipolarPerturbation ion records to water-salt mixtures.
    if (p.permittivity_form.declared()
        && !ion_only_permittivity(p.permittivity_form)) {
        require(std::any_of(
            p.charge_number.begin(), p.charge_number.end(),
            [&](int charge) { return charge == 0; }
        ), "dielectric solvent");
    }
    const bool has_ion = std::any_of(
        p.charge_number.begin(), p.charge_number.end(),
        [](int charge) { return charge != 0; }
    );
    require(has_ion == p.ionic_dispersion.declared(), "ionic_dispersion");
    require(has_ion == p.electrolyte_form.declared(), "electrolyte_form");
    require(p.electrolyte_form.declared() == p.permittivity_form.declared(), "permittivity_form");
    if (thermochemistry_.has_value()) {
        validate_thermochemistry(*thermochemistry_, components);
    }

    std::set<std::pair<ParameterFamily, std::size_t>> seen;
    for (const auto& item : active_) {
        validate_parameter_coordinate(*this, item.family, item.indices, true);
        for (const auto index : item.indices) {
            require(seen.emplace(item.family, index).second,
                    "active_parameter duplicate");
        }
    }
    association_plan_ = classify_association(parameters_, [&](std::size_t edge) {
        return seen.count({ParameterFamily::AssociationEnergyOverK, edge})
            || seen.count({ParameterFamily::AssociationVolume, edge});
    });
}

// Residual Helmholtz energy as a Taylor series in molar density at fixed T and x; Fixed = Taylor<1> adds
// the exact derivative of every coefficient along one direction in T and x.
template <typename Fixed>
static Taylor<2, Fixed> virial_energy(const Parameters& parameters, const Fixed& temperature, const std::vector<Fixed>& composition) {
    using Series = Taylor<2, Fixed>;
    const auto [sigma, diameter] = detail::admitted_segment_geometry(temperature, parameters);
    Series density;
    density.c[1] = Fixed(1.0);
    const auto delta = parameters.ideal_gas ? std::vector<Series>{} : association_delta(
        temperature, density, composition, parameters, sigma, diameter);
    for (const auto& strength : delta)
        require(std::isfinite(scalar_lead(strength)) && scalar_lead(strength) >= 0.0, "association strength");
    const auto sites = association_density_coefficients(density, composition, parameters, delta);
    const auto terms = residual_helmholtz(temperature, density, composition, parameters, sigma, diameter,
        sites, association_products(density, composition, parameters, sites, delta));
    return terms.hard_chain + terms.dispersion + terms.association + terms.dipolar;
}

// EqID: neutral_virial_coefficients
VirialCoefficientActions HelmholtzModel::virial_coefficient_actions(double temperature, const std::vector<double>& composition,
    double temperature_direction, const std::vector<double>& composition_direction) const {
    core::Scope scope("virial_coefficient_actions");
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    validate_composition(composition);
    if (std::any_of(parameters_.charge_number.begin(), parameters_.charge_number.end(), [](int z) { return z != 0; }))
        throw std::invalid_argument("virial coefficients require a neutral model: charged declaration is nonanalytic at zero density");
    const auto energy = virial_energy(parameters_, temperature, composition);
    if (!std::isfinite(energy.c[1])) throw std::runtime_error("nonfinite second virial coefficient");
    if (!std::isfinite(2.0 * energy.c[2])) throw std::runtime_error("nonfinite third virial coefficient");
    VirialCoefficientActions result{energy.c[1], 2.0 * energy.c[2]};
    if (temperature_direction == 0.0 && composition_direction.empty()) return result;
    require(composition_direction.empty() || composition_direction.size() == composition.size(), "composition direction size");
    require(std::isfinite(temperature_direction), "temperature direction");
    double balance = 0.0;
    for (const double value : composition_direction) { require(std::isfinite(value), "composition direction"); balance += value; }
    require(std::abs(balance) <= std::numeric_limits<double>::epsilon() * static_cast<double>(composition.size()), "composition direction sum");
    using Fixed = Taylor<1>;
    std::vector<Fixed> x(composition.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        x[i].c[0] = composition[i];
        if (!composition_direction.empty()) x[i].c[1] = composition_direction[i];
    }
    Fixed t(temperature);
    t.c[1] = temperature_direction;
    const auto dual = virial_energy(parameters_, t, x);
    result.second_action = dual.c[1].c[1];
    result.third_action = 2.0 * dual.c[2].c[1];
    if (!std::isfinite(result.second_action)) throw std::runtime_error("nonfinite second virial coefficient action");
    if (!std::isfinite(result.third_action)) throw std::runtime_error("nonfinite third virial coefficient action");
    return result;
}

VirialCoefficients HelmholtzModel::virial_coefficients(double temperature, const std::vector<double>& composition) const {
    core::Scope scope("virial_coefficients");
    const auto result = virial_coefficient_actions(temperature, composition, 0.0, {});
    return {result.second, result.third};
}

void HelmholtzModel::validate_composition(
    const std::vector<double>& composition
) const {
    if (composition.size() != parameters_.component_count())
        throw std::invalid_argument("invalid composition size " + std::to_string(composition.size())
                                    + "; expected " + std::to_string(parameters_.component_count()));
    for (std::size_t i = 0; i < composition.size(); ++i) {
        if (!std::isfinite(composition[i]) || composition[i] < 0.0)
            throw std::invalid_argument("invalid composition[" + std::to_string(i) + "] fraction " + core::optional_number(composition[i])
                + "; need finite mole fraction >= 0");
    }
    double total = 0.0;
    for (double value : composition) total += value;
    if (!(std::abs(total - 1.0) <= policy::COMPOSITION_SUM_TOLERANCE.value))
        throw std::invalid_argument("invalid composition sum " + core::optional_number(total) + "; expected 1 within "
                                    + core::optional_number(policy::COMPOSITION_SUM_TOLERANCE.value));
}

void HelmholtzModel::validate_electroneutrality(const std::vector<double>& mole_fractions) const {
    validate_composition(mole_fractions);
    double charge = 0.0;
    for (std::size_t i = 0; i < mole_fractions.size(); ++i) charge += parameters_.charge_number[i] * mole_fractions[i];
    if (!(std::abs(charge) <= policy::COMPOSITION_SUM_TOLERANCE.value))
        throw std::invalid_argument("non-electroneutral composition: charge sum " + core::optional_number(charge)
                                    + "; expected 0 within " + core::optional_number(policy::COMPOSITION_SUM_TOLERANCE.value));
}

void HelmholtzModel::validate_point(
    double temperature,
    double volume,
    const std::vector<double>& amounts
) const {
    if (!(std::isfinite(temperature) && temperature > 0.0)) throw core::FluidDomainError("invalid temperature");
    if (!(std::isfinite(volume) && volume > 0.0)) throw core::FluidDomainError("invalid volume");
    require(amounts.size() == parameters_.component_count(), "amounts size");
    require(all_finite(amounts), "amounts");
    require(std::all_of(amounts.begin(), amounts.end(), [](double value) {
        return value >= 0.0;
    }), "amounts");
    double total = 0.0;
    for (double amount : amounts) total += amount;
    require(std::isfinite(total) && total > 0.0, "total amount");
    if (solvent_weighted_permittivity(parameters_.permittivity_form)
        && parameters_.permittivity_solvent_normalized && detail::charged_support(amounts, parameters_)) {
        double solvent = 0.0;
        for (std::size_t i = 0; i < amounts.size(); ++i)
            if (parameters_.permittivity_solvent[i]) solvent += amounts[i];
        if (!(solvent > 0.0)) throw core::FluidDomainError("invalid permittivity has no solvent denominator");
    }
}

detail::PredicateSignature HelmholtzModel::predicate_signature(
    double temperature, const std::vector<double>& composition, bool ideal, detail::PredicateSignature result
) const {
    result.clear();
    for (const auto fraction : composition) result.push_back(fraction > 0.0);
    if (ideal && thermochemistry_.has_value()) {
        for (const auto& intervals : thermochemistry_->component_intervals) {
            for (const auto& interval : intervals)
                result.push_back(ideal_interval_contains(interval, temperature));
        }
    }
    return result;
}

HelmholtzDerivatives HelmholtzModel::evaluate(
    double temperature,
    double volume,
    const std::vector<double>& amounts,
    DerivativeOrder order, bool isothermal_hessian, bool retain_site_sensitivity, bool rank_only
) const {
    require(order != DerivativeOrder::PressureSlope, "tape pressure slope is unavailable");
    std::lock_guard<std::mutex> lock(mutex_);
    return evaluate_locked(temperature, volume, amounts, order, isothermal_hessian, retain_site_sensitivity, rank_only);
}

static std::string state_coordinates(double temperature, double density) {
    std::ostringstream out;
    out << std::setprecision(17) << "; T=" << temperature << "; molar_density=" << density;
    return out.str();
}

static bool phase_hessian_forward(detail::HelmholtzTape& tape, std::vector<double>& hessian,
    std::size_t size, const std::vector<std::size_t>& coordinates, const std::vector<double>& point,
    const std::vector<double>& weights, const Eigen::MatrixXd& site_sensitivity,
    std::vector<double>& work, SweepCounters& counters) {
    const auto width = coordinates.size(), directions = width * (width + 1) / 2;
    const auto sites = static_cast<std::size_t>(site_sensitivity.rows()), regular = point.size() - sites;
    hessian.assign(size * size, 0.0);
    work.assign(point.size() * directions, 0.0);
    // Affine directions in the occupied chart, extended by the implicit site tangent.
    const auto seed = [&](std::size_t direction, std::size_t column) {
        const auto coordinate = coordinates[column];
        const double scale = coordinate == 1 ? point[1] : 1.0;
        work[coordinate * directions + direction] = scale;
        for (std::size_t s = 0; s < sites; ++s)
            work[(regular + s) * directions + direction] += site_sensitivity(s, column) * scale;
    };
    for (std::size_t i = 0; i < width; ++i) seed(i, i);
    std::size_t direction = width;
    for (std::size_t i = 0; i < width; ++i) for (std::size_t j = 0; j < i; ++j) {
        seed(direction, i);
        seed(direction, j);
        ++direction;
    }
    tape.function.Forward(1, directions, work);
    ++counters.forward;
    std::fill(work.begin(), work.end(), 0.0);
    const auto second = tape.function.Forward(2, directions, work);
    ++counters.forward;
    // The site adjoint accounts for the second derivative of the eliminated site fractions.
    const auto coefficient = [&](std::size_t k) {
        double value = second[k];
        for (std::size_t s = 0; s < sites; ++s)
            value += weights[1 + s] * second[(1 + s) * directions + k];
        return value;
    };
    std::vector<double> diagonal(width);
    for (std::size_t i = 0; i < width; ++i) {
        const auto coordinate = coordinates[i];
        const double scale = coordinate == 1 ? point[1] : 1.0;
        diagonal[i] = coefficient(i);
        hessian[coordinate * size + coordinate] = 2.0 * diagonal[i] / (scale * scale);
    }
    direction = width;
    for (std::size_t i = 0; i < width; ++i) for (std::size_t j = 0; j < i; ++j) {
        const auto row = coordinates[i], column = coordinates[j];
        const double scale = column == 1 ? point[1] : 1.0;
        const double combined = coefficient(direction++);
        const double mixed = (combined - diagonal[i] - diagonal[j]) / scale;
        // Compare the polarization roundoff scale against the #360 entry allowance.
        const double roundoff = std::numeric_limits<double>::epsilon() *
            (std::abs(combined) + std::abs(diagonal[i]) + std::abs(diagonal[j])) / scale;
        if (!std::isfinite(mixed) || !(roundoff <= std::max(1e-12, 1e-10 * std::abs(mixed)))) return false;
        hessian[row * size + column] = hessian[column * size + row] = mixed;
    }
    return true;
}

HelmholtzDerivatives HelmholtzModel::evaluate_locked(
    double temperature, double volume, const std::vector<double>& amounts, DerivativeOrder order,
    bool isothermal_hessian, bool retain_site_sensitivity, bool rank_only
) const {
    core::Scope scope("evaluate");
    core::CalculationWork::energy_evaluation();
    validate_point(temperature, volume, amounts);
    const auto components = amounts.size(), width = 2 + components + active_.size();
    const double total = std::accumulate(amounts.begin(), amounts.end(), 0.0), rho = total / volume;
    const bool phase_gradient = order == DerivativeOrder::PhaseGradient || order == DerivativeOrder::IsothermalPhaseGradient;
    const bool isothermal_phase = order == DerivativeOrder::IsothermalPhaseGradient || order == DerivativeOrder::IsothermalPhaseHessian;
    const bool phase = phase_gradient || isothermal_phase || order == DerivativeOrder::PhaseHessian;
    const bool state = order == DerivativeOrder::StateHessian || order == DerivativeOrder::FixedParameterStateHessian;
    const bool gradient_only = order == DerivativeOrder::Gradient || order == DerivativeOrder::FixedParameterGradient;
    const bool fixed = phase || order == DerivativeOrder::FixedParameterHessian || order == DerivativeOrder::FixedParameterGradient
        || order == DerivativeOrder::FixedParameterStateHessian;
    const bool stationary = parameters_.site_pathway.empty() && parameters_.site_correction.empty();
    const bool narrow_phase = isothermal_hessian && stationary && active_.empty() && !parameters_.ideal_gas
        && isothermal_phase && parameters_.dipole_moment_debye.empty() && parameters_.quadrupole_moment_debye_angstrom.empty();

    if (!evaluation_) evaluation_ = std::make_unique<detail::HelmholtzEvaluation>();
    auto& work = *evaluation_;
    auto& x = work.composition;
    x.resize(components);
    std::transform(amounts.begin(), amounts.end(), x.begin(), [total](double value) { return value / total; });
    auto& point = work.point;
    point = action_point(*this, temperature, volume, amounts, fixed, std::move(point));
    const auto regular = point.size();
    auto& signature = work.signature;
    signature = predicate_signature(temperature, x, false, std::move(signature));

    HelmholtzDerivatives result;
    auto prepared = prepare(*this, temperature, rho, x, work);
    const auto& association = prepared.association;
    auto& sites = result.site_fractions;
    sites = std::move(prepared.sites);
    result.first_numerical_failure = std::move(prepared.first_failure);
    if (prepared.convergence.rank) result.rank_records.push_back(*prepared.convergence.rank);
    ensure_tape(point, sites, signature, {}, 0.0, true);
    point.insert(point.end(), sites.begin(), sites.end());
    tape_->site_values = sites;
    const auto& value = tape_->forward_zero(point, &counters_.forward);
    result.value = value.front();
    if (!std::isfinite(result.value)) throw std::runtime_error("nonfinite residual Helmholtz value" + state_coordinates(temperature, rho));
    if (order == DerivativeOrder::Value) return result;

    const auto count = sites.size();
    auto& jacobian = work.derivative;
    properties::site_factorization(jacobian, sites, x, parameters_, rho * NUMBER_DENSITY_PER_ANGSTROM3,
        work.association.delta, nullptr, &work.association);
    auto& columns = work.coordinates;
    columns.clear();
    for (std::size_t i = 0; i < regular; ++i)
        if (!phase || i == 1 || (i == 0 ? !isothermal_phase : amounts[i - 2] > 0.0)) columns.push_back(i);

    const bool direct_isotherm = narrow_phase && components == 2 && (count == 2 || count == 4)
        && std::all_of(parameters_.charge_number.begin(), parameters_.charge_number.end(), [](int charge) { return charge == 0; })
        && amounts[0] > 0.0 && amounts[1] > 0.0;
    if (rank_only && direct_isotherm && columns.size() <= count) columns.resize(1);
    auto& weights = work.weights;
    weights.assign(tape_->function.Range(), 0.0);
    weights.front() = 1.0;
    auto& tangent = work.sensitivity;
    tangent.resize(count, columns.size());
    result.gradient.assign(width, 0.0);
    const auto occupied = columns.size() - (isothermal_phase ? 1 : 0);
    const bool batched = narrow_phase && parameters_.electrolyte_form.is(ElectrolyteForm::DebyeHuckelBorn)
        && parameters_.permittivity_form.is(PermittivityForm::IonSuppression) && occupied >= 3 && occupied <= 9;

    auto& seed = work.direction;
    if (count || gradient_only || phase_gradient || batched) {
        const auto partial = tape_->function.Reverse(1, weights);
        ++counters_.reverse;
        if (count) {
            const auto lanes = columns.size();
            auto& rhs = work.partials;
            rhs.resize(count, lanes);
            tape_->forward_sites_zero(point, &counters_.forward);
            if (lanes <= count) {
                seed.assign(point.size() * lanes, 0.0);
                for (std::size_t j = 0; j < lanes; ++j) seed[columns[j] * lanes + j] = 1.0;
                const auto first = lanes == 1 ? tape_->site_equations.Forward(1, seed) : tape_->site_equations.Forward(1, lanes, seed);
                ++counters_.forward;
                for (std::size_t a = 0; a < count; ++a)
                    for (std::size_t j = 0; j < lanes; ++j) rhs(a, j) = -first[a * lanes + j];
            } else {
                auto& row = work.site_weights;
                row.assign(count, 0.0);
                for (std::size_t a = 0; a < count; ++a) {
                    row[a] = 1.0;
                    const auto first = tape_->site_equations.Reverse(1, row);
                    ++counters_.reverse;
                    row[a] = 0.0;
                    for (std::size_t j = 0; j < lanes; ++j) rhs(a, j) = -first[columns[j]];
                }
            }
            tangent = jacobian.solve(rhs);
        }
        if (count) {
            const Eigen::Map<const Eigen::VectorXd> dsite(partial.data() + regular, count);
            const auto adjoint = jacobian.solve_transpose(dsite);
            for (std::size_t a = 0; a < count; ++a) weights[1 + a] = -adjoint[a];
            for (std::size_t j = 0; j < columns.size(); ++j)
                result.gradient[columns[j]] = partial[columns[j]] + dsite.dot(tangent.col(j));
            if (stationary) {
                // Project the observed mass-action defect through the stationary energy's site sensitivity.
                const double defect = std::max(prepared.convergence.residual, prepared.convergence.floor.value_or(0.0));
                for (std::size_t j = 0; j < columns.size(); ++j) {
                    double scale = 0.0;
                    for (std::size_t a = 0; a < count; ++a)
                        scale += std::abs(tangent(a, j)) * amounts[parameters_.site_component[a]] * parameters_.site_multiplicity[a] / sites[a];
                    result.gradient_floor = std::max(result.gradient_floor, scale * defect);
                }
            }
        } else for (auto i : columns) result.gradient[i] = partial[i];
    }
    if (retain_site_sensitivity) result.site_sensitivity = tangent;
    if (gradient_only) return result;

    const auto complete = [state, direct_isotherm, batched, stationary,
        scale = std::max(prepared.convergence.residual, prepared.convergence.floor.value_or(0.0))](
        const HelmholtzModel& model, HelmholtzDerivatives& out, const auto& point, const auto& columns,
        const auto& weights, const auto& tangent, const AssociationJacobian* jacobian, const AssociationAction* association
    ) {
        auto& tape = *model.tape_;
        const auto count = tape.site_count;
        const auto regular = tape.regular_count, width = out.gradient.size();
        auto& scratch = model.evaluation_->direction;
        ++model.counters_.hessian_calls;
        if (direct_isotherm && out.hessian.empty())
            out.hessian = model.isothermal(point[0], point[1], {point.begin() + 2, point.begin() + regular},
                &out.site_fractions, jacobian, nullptr, association).hessian;
        if (out.hessian.empty() && !(batched && phase_hessian_forward(tape, out.hessian, width, columns,
            point, weights, tangent, scratch, model.counters_))) {
            out.hessian.assign(width * width, 0.0);
            scratch.assign(point.size(), 0.0);
            Eigen::VectorXd correction;
            if (!stationary && count)
                correction = jacobian->solve(Eigen::Map<const Eigen::VectorXd>(tape.zero_value.data() + 1, count));
            for (std::size_t j = 0; j < columns.size(); ++j) {
                const auto col = columns[j];
                const bool skip_column = state && col >= 2 && col < 2 + model.parameters_.component_count();
                if (skip_column && (stationary || !count)) continue;
                scratch[col] = 1.0;
                for (std::size_t a = 0; a < count; ++a) scratch[regular + a] = tangent(a, j);
                const auto first = tape.function.Forward(1, scratch);
                ++model.counters_.forward;
                const auto second = tape.function.Reverse(2, weights);
                ++model.counters_.reverse;
                if (!stationary && count) {
                    const Eigen::Map<const Eigen::VectorXd, 0, Eigen::InnerStride<2>> mixed(
                        second.data() + 2 * regular + 1, count);
                    double error = mixed.cwiseProduct(correction).lpNorm<1>() + jacobian->solve_transpose(mixed).lpNorm<1>() * scale;
                    for (std::size_t a = 0; a < count; ++a) error += std::abs(weights[1 + a] * first[1 + a]);
                    out.gradient_floor = std::max(out.gradient_floor, error);
                }
                if (!skip_column) for (std::size_t i = 0; i < columns.size(); ++i) {
                    const auto row = columns[i];
                    if (!count && j == 0 && !batched) out.gradient[row] = second[2 * row];
                    double value = second[2 * row + 1];
                    for (std::size_t a = 0; a < count; ++a) value += tangent(a, i) * second[2 * (regular + a) + 1];
                    out.hessian[row * width + col] = value;
                }
                scratch[col] = 0.0;
            }
        }
        out.volume_second_derivative = out.hessian[width + 1];
    };
    if (phase_gradient && stationary) {
        auto hessian = [owner = identity(), complete, point, signature, columns, weights, tangent, sites, gradient = result.gradient,
                factor = direct_isotherm ? std::optional{jacobian} : std::nullopt, association](
            const HelmholtzModel& model, HelmholtzDerivatives& out
        ) {
            if (model.identity() != owner || !core::bitwise_equal(sites, out.site_fractions)
                || !core::bitwise_equal(gradient, out.gradient) || !out.hessian.empty())
                throw std::invalid_argument("phase Hessian completion model or point mismatch");
            std::lock_guard lock(model.mutex_);
            model.ensure_tape({point.begin(), point.end() - sites.size()}, sites, signature, {}, 0.0, true);
            model.tape_->site_values = sites;
            model.tape_->forward_zero(point, &model.counters_.forward);
            complete(model, out, point, columns, weights, tangent, factor ? &*factor : nullptr, association ? &*association : nullptr);
        };
        result.complete_hessian = std::move(hessian);
    } else complete(*this, result, point, columns, weights, tangent, &jacobian, association ? &*association : nullptr);
    return result;
}

// Adjoint of one lifted Taylor coefficient. The site coefficients are triangular
// in degree, with the same center Jacobian on each diagonal.
static std::vector<double> coefficient_adjoint(detail::HelmholtzTape& tape, std::size_t order,
    const AssociationJacobian* factor, PropertyActionDiagnostics& work, std::size_t& reverse_count,
    const std::vector<std::vector<double>>* outputs = nullptr, double* error = nullptr) {
    const auto orders = order + 1, width = tape.regular_count, sites = tape.site_count;
    std::vector<double> weights(orders * tape.function.Range());
    weights[order] = 1.0;
    auto gradient = tape.function.Reverse(orders, weights);
    ++reverse_count;
    if (!factor) return gradient;
    // Only the site equations contribute to the remaining adjoint sweeps.
    // Commit the last lifted coefficient to that tape before taking its transpose.
    if (order) {
        tape.site_equations.Forward(order, tape.taylor_input);
        ++work.forward_sweeps;
    } else tape.forward_sites_zero(tape.taylor_input, &work.forward_sweeps);
    weights.resize(orders * sites);
    for (std::size_t j = orders; j-- > 0;) {
        Eigen::VectorXd rhs(sites);
        for (std::size_t a = 0; a < sites; ++a) rhs[a] = gradient[(width + a) * orders + j];
        const Eigen::VectorXd row = factor->solve_transpose(rhs);
        ++work.site_solves;
        std::fill(weights.begin(), weights.end(), 0.0);
        for (std::size_t a = 0; a < sites; ++a) {
            weights[a * orders + j] = -row[a];
            if (error) {
                const double defect = std::abs((*outputs)[j][1 + a]);
                const double allowance = j == 0 ? std::max(
                    std::numeric_limits<double>::epsilon() * sites,
                    Eigen::Map<const Eigen::VectorXd>((*outputs)[0].data() + 1, sites).lpNorm<Eigen::Infinity>()) : 0.0;
                *error += std::abs(row[a]) * (defect + allowance);
            }
        }
        const auto correction = tape.site_equations.Reverse(orders, weights);
        ++reverse_count;
        std::transform(gradient.begin(), gradient.end(), correction.begin(), gradient.begin(), std::plus<>());
        const double scale = std::max(1.0, rhs.lpNorm<Eigen::Infinity>());
        for (std::size_t a = 0; a < sites; ++a) {
            const double defect = gradient[(width + a) * orders + j];
            work.association_residual = std::max(work.association_residual,
                std::isfinite(defect) ? std::abs(defect) / scale : INFINITY);
        }
    }
    return gradient;
}

std::vector<double> HelmholtzModel::residual_coefficient_errors(
    const std::vector<std::vector<double>>& path, const std::vector<double>& sites
) const {
    require(!path.empty() && path.size() <= 4, "coefficient error order");
    const auto width = path.front().size(), physical = 2 + parameters_.component_count();
    require(width == physical || width == physical + active_.size(), "coefficient error width");
    for (const auto& row : path) require(row.size() == width && all_finite(row), "coefficient error path");
    if (sites.empty()) return std::vector<double>(path.size());
    std::lock_guard lock(mutex_);
    const auto& q = path.front();
    std::vector<double> x(q.begin() + 2, q.begin() + physical);
    const double amount = std::accumulate(x.begin(), x.end(), 0.0), rho = amount / q[1];
    for (auto& fraction : x) fraction /= amount;
    const auto p = detail::make_tape_parameters<double>(parameters_, active_, {q.begin() + physical, q.end()});
    const auto delta = central_strength(p, q[0], rho, x);
    const auto factor = [&] {
        AssociationJacobian lu;
        properties::site_factorization(lu, sites, x, p, rho * NUMBER_DENSITY_PER_ANGSTROM3, delta);
        return lu;
    }();
    ensure_tape(q, sites, predicate_signature(q[0], x), {}, 0.0, true);
    tape_->site_values = sites;
    std::vector<double> error(path.size());
    PropertyActionDiagnostics work;
    const bool stationary = p.site_pathway.empty() && p.site_correction.empty();
    for (std::size_t k = 0; k < path.size(); ++k) {
        std::vector<std::vector<double>> outputs;
        std::vector<double> site_series;
        tape_->implicit_taylor(path, k, &factor, &work.site_solves, &counters_.forward, nullptr, &outputs,
            k == 1 && stationary ? &site_series : nullptr);
        error[k] = std::abs(outputs[k][0]) * std::numeric_limits<double>::epsilon();
        coefficient_adjoint(*tape_, k, &factor, work, counters_.reverse, &outputs, &error[k]);
        if (!site_series.empty()) {
            // The same achieved-residual allowance used by the stationary gradient projection.
            double residual = std::numeric_limits<double>::epsilon() * sites.size(), sensitivity = 0.0;
            for (std::size_t a = 0; a < sites.size(); ++a) {
                residual = std::max(residual, std::abs(outputs[0][1 + a]));
                sensitivity += std::abs(q[2 + p.site_component[a]] * p.site_multiplicity[a]
                    * site_series[sites.size() + a] / sites[a]);
            }
            error[k] += residual * sensitivity;
        }
    }
    counters_.forward += work.forward_sweeps;
    return error;
}

struct HelmholtzModel::EnergyActionCenter {
    bool prepared = false;
    std::unique_ptr<AssociationJacobian> factorization;
};

// Lower triangle of D³A[c, d_i, d_j]. The phase and site equations are identical throughout
// the contraction. The model lock holds their tape at this center for the entire triangle.
std::pair<PropertyActionStatus, std::vector<double>> HelmholtzModel::contracted_energy_hessian(double T, double v, const std::vector<double>& amounts,
    const std::vector<double>& contraction, const std::vector<std::vector<double>>& directions) const {
    std::lock_guard<std::mutex> lock(mutex_);
    EnergyActionCenter center;
    std::vector<double> triangle;
    std::vector<bool> moves;
    for (const auto& d : directions) moves.push_back(std::any_of(d.begin(), d.end(), [](double x) { return x != 0; }));
    for (std::size_t i = 0; i < moves.size(); ++i) for (std::size_t j = 0; j <= i; ++j) {
        double value = 0.0;
        if (moves[i] && moves[j]) {
            auto energy = energy_action_locked(T, v, amounts, {contraction, directions[i], directions[j]}, nullptr, nullptr, core::CalculationWork::active_limit() ? nullptr : &center);
            if (!energy.action) return {energy.status, {}};
            value = *energy.action;
        }
        triangle.push_back(value);
    }
    return {PropertyActionStatus::Available, std::move(triangle)};
}

ResidualEnergyAction HelmholtzModel::residual_energy_action(double temperature, double volume,
    const std::vector<double>& amounts, const std::vector<std::vector<double>>& directions) const {
    std::lock_guard<std::mutex> lock(mutex_);
    return energy_action_locked(temperature, volume, amounts, directions);
}

ResidualEnergyGradient HelmholtzModel::repeated_direction_energy_gradient(double temperature, double volume,
    const std::vector<double>& amounts, const std::vector<double>& direction, const std::vector<std::size_t>& coordinates) const {
    std::lock_guard<std::mutex> lock(mutex_);
    ResidualEnergyGradient result;
    auto action = energy_action_locked(temperature, volume, amounts, {direction, direction}, &coordinates, &result.gradient);
    result.status = action.status;
    result.diagnostics = std::move(action.diagnostics);
    if (result.status != PropertyActionStatus::Available) result.gradient.clear();
    return result;
}

// The contraction of three to five directions, or with `coordinates` the vector D3F[v, v, e_k] of the two equal
// directions {v, v} into `gradient`.
ResidualEnergyAction HelmholtzModel::energy_action_locked(double temperature, double volume, const std::vector<double>& amounts,
    const std::vector<std::vector<double>>& directions, const std::vector<std::size_t>* coordinates, std::vector<double>* gradient, EnergyActionCenter* shared) const {
    validate_point(temperature, volume, amounts);
    const std::size_t components = parameters_.component_count(), order = directions.size();
    const std::size_t width = 2 + components + active_.size();
    require(coordinates ? order == 2 : order >= 3 && order <= 5, "energy action order");
    for (const auto& direction : directions)
        require(direction.size() == width && all_finite(direction), "direction");
    double total = 0.0; for (double amount : amounts) total += amount;
    core::AssociationObservations observations(true);
    ResidualEnergyAction result;
    std::vector<ActionDirection> inserted;
    for (const auto& direction : directions)
        inserted.push_back({0.0, 0.0, {direction.begin() + 2, direction.begin() + 2 + static_cast<std::ptrdiff_t>(components)}, {}});
    if (coordinates) inserted.push_back({0.0, 0.0, std::vector<double>(components, 0.0), {}});
    for (const std::size_t k : coordinates ? *coordinates : std::vector<std::size_t>{}) {
        require(k < width, "coordinate");
        if (k >= 2 && k < 2 + components) inserted.back().composition[k - 2] = 1.0;
    }
    if ((result.status = support_status(*this, amounts, inserted)[0]) != PropertyActionStatus::Available) return association_result(std::move(result), observations);
    const auto point = action_point(*this, temperature, volume, amounts);
    std::vector<double> norms(order);
    std::vector<std::vector<double>> normalized(directions);
    for (std::size_t direction = 0; direction < order; ++direction) {
        for (std::size_t i = 0; i < width; ++i) {
            const double scale = i == 0 ? temperature : i == 1 ? volume
                : i < 2 + components ? total : std::max(1.0, std::abs(point[i]));
            norms[direction] = std::max(norms[direction], std::abs(directions[direction][i]) / scale);
        }
        for (double& value : normalized[direction]) value /= std::max(norms[direction], std::numeric_limits<double>::min());
    }
    EnergyActionCenter local;
    auto& center = shared ? *shared : local;
    result.status = PropertyActionStatus::Available;
    if (!center.prepared) {
        const auto refreshed = evaluate_locked(temperature, volume, amounts, DerivativeOrder::Value);
        core::retain_first(result.diagnostics.first_numerical_failure, refreshed.first_numerical_failure);
        observations.drain(result.diagnostics.site_conditioning);
        center.factorization = association_factorization(parameters_, total / volume, refreshed.site_fractions,
            evaluation_->association.delta, evaluation_->composition, result.status, result.diagnostics, solver_options_);
        if (result.status != PropertyActionStatus::Available) return association_result(std::move(result), observations);
        center.prepared = true;
    }
    const auto& factorization = center.factorization;
    if (std::any_of(norms.begin(), norms.end(), [](double norm) { return norm == 0.0; })) { result.action = 0.0;
        if (gradient) gradient->assign(coordinates->size(), 0.0); return association_result(std::move(result), observations); }
    std::optional<std::pair<std::size_t, std::size_t>> repeated;
    if (order == 3) {
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = i + 1; j < 3; ++j)
                if (normalized[i] == normalized[j] && normalized[3 - i - j] != normalized[i])
                    repeated = {{3 - i - j, i}};
    }
    auto& diagnostics = result.diagnostics;
    const auto evaluate_path = [&](const auto& path, std::size_t degree, std::size_t first = 0, std::size_t count = 1) {
        diagnostics.directional_paths += count;
        return tape_->implicit_taylor(path, degree, factorization.get(), &diagnostics.site_solves,
            &diagnostics.forward_sweeps, &diagnostics.association_residual, nullptr, nullptr, nullptr, nullptr, first, count);
    };
    double coefficient = 0.0, unscaled_coefficient = 0.0, s = 1.0;
    if (coordinates) {
        // EqID: repeated_direction_energy_gradient
        // D3F[v,v,.] = 2 dL/dp on the order-two path along v, L = a2 - l2.g2 - l1.g1 - l0.g0, each multiplier making L
        // stationary in the site coefficient of its order in turn (G0' l_k = dL/dX_k so far); one reverse sweep each.
        const std::vector<std::vector<double>> path{point, normalized[0], std::vector<double>(width)};
        evaluate_path(path, 2);
        const auto adjoint = coefficient_adjoint(*tape_, 2, factorization.get(), diagnostics, counters_.reverse);
        for (const std::size_t k : *coordinates) gradient->push_back(2.0 * adjoint[3 * k] * norms[0] * norms[1]);
    } else if (repeated.has_value()) {
        // EqID: repeated_direction_energy_third
        // [t^5](F(p+v*t+u*t^3)-F(p+v*t-u*t^3)) = D3F[u,v,v].
        // The sparse paths avoid subtracting the singular pure-u third derivative
        // from an otherwise regular mixed response at dilute ionic states. Their difference still
        // carries D5F[v^5]/120 in each coefficient; scale v by a power of two s with s|v_i| <= n_i for
        // every present ion, keeping the path inside the radius of DH (sum n_i z_i^2)^(3/2).
        for (std::size_t i = 0; i < components; ++i) {
            const double v = std::abs(normalized[repeated->second][2 + i]);
            if (parameters_.charge_number[i] != 0 && amounts[i] > 0.0 && s * v > amounts[i])
                s = std::ldexp(1.0, std::ilogb(amounts[i] / v));
        }
        for (const double sign : {1.0, -1.0}) {
            std::vector<std::vector<double>> series(6, std::vector<double>(width, 0.0));
            series[0] = point;
            for (std::size_t i = 0; i < width; ++i) series[1][i] = s * normalized[repeated->second][i];
            for (std::size_t i = 0; i < width; ++i)
                series[3][i] = sign * normalized[repeated->first][i];
            const double path_coefficient = evaluate_path(series, 5, sign < 0 ? 3 : 0).front();
            coefficient += sign * path_coefficient / (s * s);
            unscaled_coefficient += sign * path_coefficient;
        }
    } else if (shared && order == 3) {
        // D³A on three directions uses the same four signed Taylor paths, advanced together.
        constexpr std::size_t paths = 4;
        std::vector<std::vector<double>> series(order + 1, std::vector<double>(paths * width));
        series[0] = point;
        for (std::size_t i = 0; i < width; ++i) for (std::size_t path = 0; path < paths; ++path)
            series[1][i * paths + path] = normalized[0][i] + (path & 1 ? -normalized[1][i] : normalized[1][i])
                + (path & 2 ? -normalized[2][i] : normalized[2][i]);
        const auto values = evaluate_path(series, order, 0, paths);
        coefficient = values[0] - values[1] - values[2] + values[3];
    } else for (std::size_t mask = 0; mask < (std::size_t(1) << (order - 1)); ++mask) {
        // Half of the 2^q linear sign paths, weighted by their sign products.
        std::vector<std::vector<double>> series(order + 1, std::vector<double>(width, 0.0));
        series.front() = point;
        double weight = 1.0;
        for (std::size_t direction = 0; direction < order; ++direction) {
            const double sign = direction != 0 && (mask & (std::size_t(1) << (direction - 1))) ? -1.0 : 1.0;
            weight *= sign;
            for (std::size_t i = 0; i < width; ++i) series[1][i] += sign * normalized[direction][i];
        }
        coefficient += weight * evaluate_path(series, order).front();
    }
    counters_.directional_paths += result.diagnostics.directional_paths; counters_.forward += result.diagnostics.forward_sweeps;
    counters_.maximum_energy_order = std::max(counters_.maximum_energy_order, coordinates ? 3 : order);
    double action = repeated.has_value() ? coefficient
        : coefficient / static_cast<double>(std::size_t(1) << (order - 1));
    for (const double norm : norms) action *= norm;
    if (repeated && !std::isfinite(action)) {
        // Restore each repeated direction's norm without forming the squared scale.
        action = unscaled_coefficient;
        for (std::size_t i = 0; i < order; ++i) action *= i == repeated->first ? norms[i] : norms[i] / s;
    }
    if (result.diagnostics.association_residual > policy::ASSOCIATION_ACTION_RESIDUAL.value) result.status = PropertyActionStatus::AssociationResidual;
    else if (gradient ? !all_finite(*gradient) : !std::isfinite(action)) result.status = PropertyActionStatus::Nonfinite;
    else result.action = action;
    return association_result(std::move(result), observations);
}

// EqID: reference_single_insertion_taylor. An insertion at degree j selects degree k - j
// of the chemical potential from the adjoint of energy coefficient k.
ReferenceTaylor HelmholtzModel::reference_taylor(double temperature, double volume,
    const std::vector<double>& composition, const std::vector<double>& stoichiometry,
    const PressureActionDirection& direction, std::size_t order, bool infinite_dilution,
    ReferenceTaylorError* error, ReferenceTaylorBatch* batch) const {
    require(!batch || batch->model == identity(), "reference batch model");
    validate_point(temperature, volume, composition);
    validate_composition(composition);
    const auto nc = composition.size();
    require(order <= 4 && stoichiometry.size() == nc && all_finite(stoichiometry)
        && std::isfinite(direction.temperature) && std::isfinite(direction.pressure) && direction.composition.empty(),
        "reference path");
    if (error && order > 1) throw std::invalid_argument("reference error order");
    ReferenceTaylor result;
    auto& diagnostics = result.diagnostics;
    result.status = PropertyActionStatus::Available;
    if (infinite_dilution) require(!detail::charged_support(composition, parameters_), "ion-free reference solvent required");
    else result.status = support_status(*this, composition, {{0.0, 0.0, stoichiometry, {}}})[0];
    if (result.status != PropertyActionStatus::Available) return result;
    std::lock_guard lock(mutex_);
    const auto key = action_point(*this, temperature, volume, composition, true);
    auto found = std::find_if(centrals_.begin(), centrals_.end(), [&](const auto& item) {
        return core::bitwise_equal(item.first, key);
    });
    if (found == centrals_.end()) {
        auto center = evaluate_locked(temperature, volume, composition, DerivativeOrder::FixedParameterStateHessian);
        if (centrals_.size() == 16) centrals_.pop_front();
        centrals_.emplace_back(key, std::move(center));
        found = std::prev(centrals_.end());
    }
    const auto& center = found->second;
    const double rho = 1.0 / volume, r = GAS_CONSTANT_J_PER_MOL_K;
    const double pressure = pressure_value(temperature, rho, center.gradient[1]);
    const double pv = pressure_volume(temperature, rho, center.volume_second_derivative);
    diagnostics.pressure_density_derivative = -pv * volume * volume;
    if (!std::isfinite(pv) || pv >= 0.0) {
        result.status = PropertyActionStatus::PressureSingular;
        return result;
    }
    const auto point = action_point(*this, temperature, volume, composition, direction.parameter.empty());
    const auto width = point.size();
    std::vector<double> motion(width);
    motion[0] = direction.temperature;
    for (const auto& parameter : direction.parameter) {
        const auto slot = std::find_if(active_.begin(), active_.end(), [&](const auto& item) {
            return item.family == parameter.family && item.indices == parameter.indices;
        });
        require(slot != active_.end() && std::isfinite(parameter.value), "reference active parameter");
        motion[2 + nc + (slot - active_.begin())] += parameter.value;
    }
    auto path_key = point;
    path_key.insert(path_key.end(), motion.begin(), motion.end());
    path_key.insert(path_key.end(), {direction.pressure, double(order), double(infinite_dilution)});
    auto lookup = batch ? batch->paths.find(path_key) : decltype(batch->paths)::iterator{};
    const bool reuse = batch && lookup != batch->paths.end();
    auto prepared = reuse ? lookup->second : std::make_shared<ReferenceTaylorPreparation>();
    if (reuse) diagnostics = replayed_diagnostics(prepared->diagnostics);
    else {
        double norm = std::abs(direction.pressure) / (-pv * volume);
        for (std::size_t i = 0; i < width; ++i) {
            const double scale = i == 0 ? temperature : i == 1 ? volume
                : i < 2 + nc ? 1.0 : std::max(1.0, std::abs(point[i]));
            norm = std::max(norm, std::abs(motion[i]) / scale);
        }
        prepared->norm = norm > 0.0 ? norm : 1.0;
        for (auto& value : motion) value /= prepared->norm;
        prepared->path.assign(order + 1, std::vector<double>(width));
        prepared->path[0] = point;
        if (order) prepared->path[1] = motion;
        if (!center.site_fractions.empty()) {
            const auto previous = batch ? batch->paths.lower_bound(point) : decltype(batch->paths)::iterator{};
            if (batch && previous != batch->paths.end() && previous->first.size() >= width
                && core::bitwise_equal(point.data(), width, previous->first.data(), width)) {
                prepared->factorization = previous->second->factorization;
                diagnostics.site_rank = previous->second->diagnostics.site_rank;
                diagnostics.site_pivot_ratio = previous->second->diagnostics.site_pivot_ratio;
            } else prepared->factorization = association_factorization(parameters_, rho, center.site_fractions,
                central_strength(parameters_, temperature, rho, composition), composition, result.status, diagnostics, solver_options_);
            if (result.status != PropertyActionStatus::Available) return result;
        }
    }
    core::retain_first(diagnostics.first_numerical_failure, center.first_numerical_failure);
    const auto signature = predicate_signature(temperature, composition);
    auto& tape = infinite_dilution ? reference_tapes_[width != 2 + nc] : tape_;
    if (infinite_dilution) {
        if (!reuse) {
            if (solvent_weighted_permittivity(parameters_.permittivity_form) && parameters_.permittivity_solvent_normalized)
                (void)bulk_relative_permittivity(temperature, rho, composition, parameters_);
            const auto electro = electrolyte_contribution(temperature, rho, composition, composition, parameters_);
            (void)born_contribution(temperature, composition, parameters_, electro.bulk_relative_permittivity);
        }
        if (!tape || tape->regular_count != width || tape->predicates != signature) {
            tape = detail::HelmholtzTape::record(*this, point, center.site_fractions, signature, {}, 0.0, true, true);
            ++counters_.recordings;
            ++diagnostics.recordings;
        }
    } else diagnostics.recordings = ensure_tape(point, center.site_fractions, signature, {}, 0.0, true);
    tape->site_values = center.site_fractions;
    auto& path = prepared->path;
    const auto adjoint = [&](std::size_t k) {
        const auto* factor = prepared->factorization.get();
        tape->implicit_taylor(path, k, factor, &diagnostics.site_solves, &diagnostics.forward_sweeps, &diagnostics.association_residual);
        ++diagnostics.directional_paths;
        return coefficient_adjoint(*tape, k, factor, diagnostics, counters_.reverse);
    };
    const auto pressure_series = [&](std::size_t order, const std::vector<double>& gradient) {
        const auto phi_v = [&](std::size_t k) { return gradient[(order + 1) + (order - k)]; };
        std::vector<double> inverse(order + 1), pressure_values(order + 1);
        inverse[0] = rho;
        for (std::size_t k = 0; k <= order; ++k) {
            for (std::size_t j = 1; j <= k; ++j) inverse[k] -= path[j][1] * inverse[k - j] / volume;
            pressure_values[k] = r * temperature * (inverse[k] - phi_v(k));
            if (k) pressure_values[k] += r * path[1][0] * (inverse[k - 1] - phi_v(k - 1));
        }
        return pressure_values;
    };
    const double pressure_motion = direction.pressure / prepared->norm;
    if (!reuse) {
        prepared->error.pressure[0] = pressure;
        prepared->error.pressure_floor[0] = std::numeric_limits<double>::epsilon() * (std::abs(pressure) + r * temperature * rho);
    }
    if (!reuse && order) {
        diagnostics.pressure_factorizations = 1;
        for (std::size_t k = 1; k <= order; ++k) {
            double known = 0.0;
            if (k == 1 && direction.parameter.empty())
                known = pressure_temperature(temperature, rho, center.gradient[1], center.hessian[1]) * path[1][0];
            else if (k != 1 || std::any_of(path[1].begin(), path[1].end(), [](double v) { return v != 0.0; }))
                known = pressure_series(k, adjoint(k))[k];
            path[k][1] = ((k == 1 ? pressure_motion : 0.0) - known) / pv;
            ++diagnostics.pressure_solves;
        }
    }
    const auto gradient = adjoint(order);
    if (!reuse && order) {
        const auto closed = pressure_series(order, gradient);
        for (std::size_t k = 1; k <= order; ++k) {
            const double residual = std::abs(closed[k] - (k == 1 ? pressure_motion : 0.0));
            diagnostics.pressure_residual = std::max(diagnostics.pressure_residual,
                residual / std::max(std::abs(pressure), std::abs(pv * path[k][1])));
        }
        prepared->error.temperature_coefficient = order ? path[1][0] : 0.0;
        for (std::size_t k = 0; k < std::min(closed.size(), prepared->error.pressure.size()); ++k) {
            prepared->error.pressure[k] = closed[k];
            prepared->error.pressure_floor[k] = std::numeric_limits<double>::epsilon()
                * (std::abs(closed[k]) + r * temperature * rho);
        }
    }
    if (!reuse) prepared->diagnostics = diagnostics;
    const double amount = std::accumulate(stoichiometry.begin(), stoichiometry.end(), 0.0);
    result.contraction.resize(order + 1);
    for (std::size_t k = 0; k <= order; ++k)
        for (std::size_t i = 0; i < nc; ++i)
            if (stoichiometry[i] != 0.0)
                result.contraction[k] += stoichiometry[i] * gradient[(2 + i) * (order + 1) + order - k];
    result.volume.resize(order + 1);
    if (error) *error = prepared->error;
    Taylor<4> v;
    for (std::size_t k = 0; k <= order; ++k) v.c[k] = path[k][1];
    const auto log_v = scalar_log(v);
    for (std::size_t k = 0; k <= order; ++k) {
        const double gauge = amount * log_v.c[k], scale = std::pow(prepared->norm, static_cast<int>(k));
        if (error) error->fixed[k] = std::numeric_limits<double>::epsilon()
            * (std::abs(result.contraction[k]) + std::abs(gauge)) * scale;
        result.contraction[k] = (result.contraction[k] - gauge) * scale;
        result.volume[k] = path[k][1] * scale;
    }
    if (diagnostics.association_residual > policy::ASSOCIATION_ACTION_RESIDUAL.value)
        result.status = PropertyActionStatus::AssociationResidual;
    else if (!all_finite(result.contraction) || !all_finite(result.volume)) result.status = PropertyActionStatus::Nonfinite;
    if (!reuse && batch && result.status == PropertyActionStatus::Available && !diagnostics.first_numerical_failure)
        batch->paths.emplace(std::move(path_key), prepared);
    counters_.directional_paths += diagnostics.directional_paths;
    counters_.forward += diagnostics.forward_sweeps;
    counters_.maximum_energy_order = std::max(counters_.maximum_energy_order, order + 1);
    return result;
}

// ponytail: retain two signatures for alternating phases; widen only for measured multi-signature churn.
bool HelmholtzModel::ensure_tape(const std::vector<double>& point, const std::vector<double>& sites,
    const detail::PredicateSignature& signature, const IdealIntervals& correlations,
    double ideal_pressure, bool residual) const {
    const auto matches = [&](const auto& tape) {
        return tape != nullptr && tape->regular_count == point.size() && tape->predicates == signature && tape->residual_available == residual
            && tape->ideal_available == !correlations.empty();
    };
    if (matches(tape_)) return false;
    if (matches(previous_tape_)) {
        tape_.swap(previous_tape_);
        return false;
    }
    previous_tape_ = detail::HelmholtzTape::record(*this, point, sites, signature, correlations, ideal_pressure, residual);
    tape_.swap(previous_tape_);
    ++counters_.recordings;
    return true;
}

struct HelmholtzModel::PressureActionCenter {
    double density = 0.0;
    PropertyActionStatus status = PropertyActionStatus::Available;
    std::optional<core::Convergence> refusal;
    std::optional<AssociationAction> association;
    std::unique_ptr<AssociationJacobian> factorization;
    PropertyActionDiagnostics diagnostics;
    TaylorPaths paths;
};

PropertyActionBatch HelmholtzModel::directional_actions(
    double temperature, double molar_density, const std::vector<double>& mole_fractions,
    const std::vector<PropertyObservable>& observables,
    const std::vector<DensityActionDirection>& directions,
    const DensityRoot* root, const std::vector<double>& pressure_directions, double pressure, PressureActionCenter* shared
) const {
    ActionPlan plan;
    for (const auto observable : observables) {
        const auto index = property_index(observable);
        plan.fugacity = plan.fugacity || is_fugacity(observable);
        if (is_fugacity(observable)) continue;
        if (is_ideal(observable) || is_total(observable)) plan.ideal[index] = true;
        if (!is_ideal(observable)) plan.residual[index] = true;
        if (!is_ideal(observable) && index == 3) plan.pressure = true;
    }
    require(root != nullptr || !plan.fugacity, "log fugacity coefficient needs the pressure chart");
    std::vector<ActionDirection> all;
    all.reserve(directions.size());
    for (const auto& direction : directions)
        all.push_back({direction.temperature, direction.molar_density,
            direction.composition, project_parameters(*this, direction.parameter)});
    const bool pressure_chain = root != nullptr && (observables.empty() || plan.ideal[2] || plan.fugacity
        || std::any_of(plan.residual.begin(), plan.residual.end(), [](bool value) { return value; }));
    const auto point = action_point(*this, temperature, 1.0 / molar_density, mole_fractions);
    // Linear polarization mixes each direction with the relative-T, relative-V and 1 mol labels.
    // Actions are multilinear, so scale every direction to those label sizes, on the pressure chart before and
    // after its density lift (dV/V ~ 1e-9 per Pa in a liquid), and rescale the results.
    std::vector<double> scales(directions.size(), 1.0);
    const auto normalize = [&](ActionDirection& d) {
        double s = std::max(std::abs(d.temperature) / temperature, std::abs(d.molar_density) / molar_density);
        for (const double v : d.composition) s = std::max(s, std::abs(v));
        for (std::size_t a = 0; a < d.parameter.size(); ++a)
            s = std::max(s, std::abs(d.parameter[a]) / std::max(std::abs(point[2 + mole_fractions.size() + a]), 1.0));
        if (!(s > 0.0) || !std::isfinite(s)) return 1.0;
        s = std::exp2(std::round(std::log2(s)));  // a power of two rescales exactly
        d.temperature /= s;
        d.molar_density /= s;
        for (double& v : d.composition) v /= s;
        for (double& v : d.parameter) v /= s;
        return s;
    };
    const bool need_ideal = std::any_of(plan.ideal.begin(), plan.ideal.end(), [](bool value) { return value; });
    bool need_residual = pressure_chain || plan.fugacity || std::any_of(plan.residual.begin(), plan.residual.end(), [](bool value) { return value; });
    IdealIntervals intervals;
    auto ideal_status = PropertyActionStatus::MissingThermochemistry;
    bool endpoint = false;
    if (need_ideal && thermochemistry_) {
        intervals = select_ideal_intervals(*thermochemistry_, temperature);
        const auto present = [&](std::size_t i) { return mole_fractions[i] > 0.0; };
        const auto required = [&](std::size_t i) {
            return present(i) || std::any_of(directions.begin(), directions.end(),
                [i](const auto& d) { return d.composition[i] != 0.0; });
        };
        const auto coverage = ideal_coverage(*thermochemistry_, intervals, required);
        if (coverage == ThermochemistryStatus::Available) {
            ideal_status = PropertyActionStatus::Available;
            for (std::size_t i = 0; i < intervals.size(); ++i)
                if (required(i) && (temperature == intervals[i]->lower || temperature == intervals[i]->upper))
                    endpoint = true;
        } else {
            if (coverage == ThermochemistryStatus::OutsideInterval) ideal_status = PropertyActionStatus::OutsideInterval;
            if (ideal_coverage(*thermochemistry_, intervals, present) != ThermochemistryStatus::Available)
                intervals.clear();
        }
    }
    const bool ideal_available = !intervals.empty();
    core::AssociationObservations observations(true);
    PressureActionCenter local;
    auto& center = shared ? *shared : local;
    auto& [density, association_status, association_refusal, association, factorization, central, paths] = center;
    // The anchored solve can return a bitwise different density from the cold selection.
    const bool fresh = !core::bitwise_equal(density, molar_density);
    if (fresh) {
        center = {};
        density = molar_density;
        std::optional<core::Convergence> first;
        std::vector<double> sites;
        if (!evaluation_) evaluation_ = std::make_unique<detail::HelmholtzEvaluation>();
        auto& scratch = *evaluation_;
        try {
            auto prepared = prepare(*this, temperature, molar_density, mole_fractions, scratch, need_residual);
            sites = std::move(prepared.sites);
            first = std::move(prepared.first_failure);
            association = std::move(prepared.association);
        } catch (const core::ConvergenceFailure& error) {
            retain_density_failure(first, error, "density action association");
            association_refusal = error.record;
            need_residual = false;
            association_status = PropertyActionStatus::CentralPropertyUnavailable;
        }
        const auto signature = predicate_signature(temperature, mole_fractions, ideal_available);
        core::retain_first(central.first_numerical_failure, first);
        central.recordings = ensure_tape(point, sites, signature,
            intervals,
            ideal_available ? thermochemistry_->standard_pressure : 0.0, need_residual) ? 1 : 0;
        tape_->site_values = sites;
        observations.drain(central.site_conditioning);
        factorization = need_residual ? association_factorization(parameters_, molar_density,
            tape_->site_values, scratch.association.delta, mole_fractions, association_status, central, solver_options_) : nullptr;
    }
    PropertyActionBatch result;
    auto diagnostics = fresh ? central : replayed_diagnostics(central);
    ActionContext context{*tape_, point, molar_density, all,
        association_status == PropertyActionStatus::Available ? factorization.get() : nullptr};
    context.association = association ? &*association : nullptr;
    if (shared) context.shared_paths = &paths;
    context.maximum_order = directions.size()
        + (plan.residual[3] || plan.residual[4] ? 2 : 1);
    const auto result_support = support_status(*this, mole_fractions, all);
    // Direction subsets are bitmasks: base, lifted, radial and unit directions must fit one word.
    require(2 * directions.size() + 1 + (plan.fugacity ? mole_fractions.size() : 0) < 64, "direction count");
    for (std::size_t i = 0; plan.fugacity && i < mole_fractions.size(); ++i) {
        context.unit_ids.push_back(all.size());
        all.push_back({0.0, 0.0, std::vector<double>(mole_fractions.size()), std::vector<double>(active_.size())});
        all.back().composition[i] = 1.0;
    }
    const bool temperature_action = std::any_of(all.begin(), all.end(),
        [](const auto& direction) { return direction.temperature != 0.0; });
    for (std::size_t i = 0; i < directions.size(); ++i) scales[i] = normalize(all[i]);
    if (!pressure_chain || association_status != PropertyActionStatus::Available) {
        std::vector<std::size_t> ids(directions.size());
        for (std::size_t i = 0; i < ids.size(); ++i) ids[i] = i;
        context.planning = true;
        (void)action_jets(context, ids, plan, association_status);
        context.run();
        result = publish_actions(context, ids, observables, plan, action_jets(context, ids, plan, association_status),
            result_support, ideal_status, association_status, endpoint, temperature_action,
            root != nullptr, root != nullptr ? root->pressure_density_derivative : 0.0);
        if (pressure_chain) {
            result.density_status = association_status;
            result.density_convergence = association_refusal;
        }
    } else {
        const double inverse_pressure_slope = 1.0 / root->pressure_density_derivative;
        std::size_t pressure_solves = 0;
        const auto density_solve = [&](double rhs) {
            ++pressure_solves;
            return rhs * inverse_pressure_slope;
        };
        const std::array<bool, 5> none{};
        const auto pressure_of = [&](const std::vector<std::size_t>& ids) {
            return property_jets(context, ids, none, none, true).pressure.back();
        };
        std::vector<std::size_t> base_ids(directions.size());
        for (std::size_t i = 0; i < base_ids.size(); ++i) base_ids[i] = i;
        context.planning = true;
        for (const auto id : base_ids) (void)pressure_of({id});
        context.run();
        std::vector<std::size_t> lifted_ids;
        std::vector<ActionDirection> lifted;
        lifted.reserve(directions.size());
        Jet rho(std::size_t(1) << directions.size());
        rho.front() = molar_density;
        for (std::size_t i = 0; i < directions.size(); ++i) {
            const double density = density_solve(pressure_directions[i] / scales[i] - pressure_of({base_ids[i]}));
            lifted.push_back({all[i].temperature, density, all[i].composition, all[i].parameter});
            scales[i] *= normalize(lifted.back());
            rho[std::size_t(1) << i] = lifted.back().molar_density;
            lifted_ids.push_back(all.size());
            all.push_back(lifted.back());
        }
        const std::size_t radial_id = all.size();
        all.push_back({0.0, molar_density,
            std::vector<double>(mole_fractions.size()), std::vector<double>(active_.size())});
        const auto status = support_status(*this, mole_fractions, lifted);
        const bool temperature_action = std::any_of(lifted.begin(), lifted.end(),
            [](const auto& direction) { return direction.temperature != 0.0; });
        const bool mixed_required = directions.size() >= 2 && !observables.empty();
        const bool third_order = directions.size() == 3;
        const auto request = [&](const auto& ids, bool pressure = false) {
            return action_jets(context, ids, plan, association_status, pressure);
        };
        context.planning = true;
        (void)request(lifted_ids, true);
        if (mixed_required) {
            (void)request(std::vector<std::size_t>{radial_id});
            if (third_order)
                for (const auto id : lifted_ids) (void)request(std::vector<std::size_t>{id, radial_id}, true);
        }
        context.run();
        const auto property = [&](const auto& ids, const PropertyJets& jets,
            std::array<PropertyActionStatus, 2> support, bool thermal_motion) {
            return publish_actions(context, ids, observables, plan, jets, support,
                ideal_status, association_status, endpoint, thermal_motion, true, root->pressure_density_derivative);
        };
        const auto jets = request(lifted_ids, true);
        result = property(lifted_ids, jets, status, temperature_action);
        for (const auto& d : lifted) result.density_action.push_back(d.molar_density);
        result.molar_density = molar_density;
        result.density_status = status[1];
        if (!all_finite(result.density_action)) result.density_status = PropertyActionStatus::Nonfinite;
        if (mixed_required) {
            // Close each mixed density coefficient by the same central pressure slope.
            for (std::size_t mask = 1; mask < rho.size(); ++mask)
                if (std::bitset<3>(mask).count() == 2) rho[mask] = density_solve(-jets.pressure[mask]);
            const std::vector<std::size_t> radial{radial_id};
            const auto radial_properties = property(radial, request(radial), {}, false);
            std::array<PropertyActionBatch, 3> mixed;
            if (third_order) {
                double right = -jets.pressure.back();
                for (std::size_t i = 0; i < lifted_ids.size(); ++i) {
                    const std::vector<std::size_t> ids{lifted_ids[i], radial_id};
                    const auto part = request(ids, true);
                    right -= part.pressure.back() * rho[7 ^ (std::size_t(1) << i)] / molar_density;
                    mixed[i] = property(ids, part, status, temperature_action);
                }
                rho[7] = density_solve(right);
            }
            result.density_mixed_action = rho.back();
            for (std::size_t row = 0; row < result.results.size(); ++row) {
                auto& item = result.results[row];
                if (item.status != PropertyActionStatus::Available) continue;
                const auto add = [&](const PropertyActionBatch& batch, double coefficient) {
                    if (!item.action) return;
                    const auto& derivative = batch.results[row];
                    if (derivative.status == PropertyActionStatus::Available && derivative.action)
                        *item.action += *derivative.action * coefficient / molar_density;
                    else {
                        item.action.reset();
                        item.status = derivative.status;
                    }
                };
                add(radial_properties, rho.back());
                if (third_order)
                    for (std::size_t i = 0; i < mixed.size(); ++i)
                        add(mixed[i], rho[7 ^ (std::size_t(1) << i)]);
                if (item.action && !std::isfinite(*item.action)) {
                    item.action.reset();
                    item.status = PropertyActionStatus::Nonfinite;
                }
            }
        }
        diagnostics.pressure_factorizations = 1;
        diagnostics.pressure_solves = pressure_solves;
        if (plan.fugacity) {
            // The imposed pressure avoids cancellation in 1 - V phi_V in a dense liquid.
            Jet p(rho.size()), t(rho.size());
            p.front() = pressure;
            t.front() = temperature;
            for (std::size_t i = 0; i < directions.size(); ++i) {
                p[std::size_t(1) << i] = pressure_directions[i] / scales[i];
                t[std::size_t(1) << i] = lifted[i].temperature;
            }
            const Jet log_z = jet_log(p / (t * rho));
            for (auto& item : result.results)
                if (is_fugacity(item.observable) && item.action) *item.action -= log_z.back();
        }
    }
    const bool charged = detail::charged_support(mole_fractions, parameters_);
    for (auto& item : result.results)  // fixed-pressure value, as state_at_pressure, which has no absent-ion value
        if (is_fugacity(item.observable) && ionic_insertion_value(parameters_, mole_fractions, *item.component, charged))
            item = {item.observable, item.component, std::nullopt, std::nullopt, PropertyActionStatus::IonicInsertion, item.energy_order};
        else if (is_fugacity(item.observable) && item.value)
            *item.value -= log_pressure_compressibility(pressure, temperature, molar_density);
    const double product = std::accumulate(scales.begin(), scales.end(), 1.0, std::multiplies<>());
    // An empty direction list asks for values only: its order-zero jet is the value, not an action.
    for (auto& item : result.results) if (item.action) item.action = directions.empty() ? std::nullopt : std::optional<double>(*item.action * product);
    for (std::size_t i = 0; i < result.density_action.size(); ++i) result.density_action[i] *= scales[i];
    if (result.density_mixed_action) result.density_mixed_action = *result.density_mixed_action * product;
    result.diagnostics = diagnostics;
    result.diagnostics.thermal_evaluations = std::count_if(intervals.begin(), intervals.end(), [](const auto* v) { return v != nullptr; });
    result.diagnostics.directional_paths = context.paths.size();
    result.diagnostics.forward_sweeps = context.forward_sweeps;
    result.diagnostics.site_solves = context.solves;
    result.diagnostics.association_residual = context.coefficient_residual;
    if (association_status == PropertyActionStatus::Available
        && context.coefficient_residual > policy::ASSOCIATION_ACTION_RESIDUAL.value) {
        if (pressure_chain) result.density_status = PropertyActionStatus::AssociationResidual;
        for (auto& item : result.results) {
            if ((!is_ideal(item.observable) || (pressure_chain && property_index(item.observable) == 2))
                && item.status == PropertyActionStatus::Available) {
                item.action.reset();
                item.status = PropertyActionStatus::AssociationResidual;
            }
        }
    }
    if (result.density_mixed_action && !std::isfinite(*result.density_mixed_action))
        result.density_status = PropertyActionStatus::Nonfinite;
    if (result.density_status != PropertyActionStatus::Available) {
        result.density_action.clear();
        result.density_mixed_action.reset();
    }
    if (root != nullptr) {
        result.diagnostics.pressure_density_derivative = root->pressure_density_derivative;
        core::retain_first(result.diagnostics.first_numerical_failure, root->first_numerical_failure, true);
        result.diagnostics.stability_determinant = root->pressure_density_derivative
            / (GAS_CONSTANT_J_PER_MOL_K * temperature);
        result.diagnostics.pressure_residual = root->pressure_residual;
        result.diagnostics.branch = root->branch;
        result.diagnostics.returned_branch = properties::reported_density_branch(root->density_side());
        result.diagnostics.stable_root_count = root->stable_root_count;
    }
    counters_.directional_paths += context.paths.size();
    counters_.forward += context.forward_sweeps;
    counters_.maximum_energy_order = std::max(counters_.maximum_energy_order,
        result.maximum_energy_order);
    result.solver_options = solver_options_;
    return association_result(std::move(result), observations);
}

PropertyActionBatch HelmholtzModel::density_actions(
    double temperature, double molar_density, const std::vector<double>& mole_fractions,
    const std::vector<PropertyObservable>& observables,
    const std::vector<DensityActionDirection>& directions
) const {
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    require_molar_density(molar_density);
    validate_composition(mole_fractions);
    require(!observables.empty(), "observables");
    validate_action_request(*this, observables, directions);
    std::lock_guard<std::mutex> lock(mutex_);
    return directional_actions(temperature, molar_density, mole_fractions, observables, directions);
}

// ALG-ACTIONS verification: neighbors stay on the central root through its anchor; a moved root is "branch_changed".
std::vector<core::DifferenceCheck> HelmholtzModel::pressure_action_difference(double temperature, double pressure,
    const std::vector<double>& x, DensityBranch branch, const std::vector<PropertyObservable>& observables,
    const PressureActionDirection& d, double step, double tau, double kappa) const {
    core::Scope scope("pressure_action_difference");
    core::admit_difference_parameters(step, tau, kappa);
    // Refuse unsupported directions before the exact evaluation, whose validator rejects them; shape and
    // finiteness errors still reach that validator.
    double sum = 0.0, size = 0.0;
    for (const double value : d.composition) { sum += value; size += std::abs(value); }
    std::vector<core::DifferenceCheck> out;
    if (std::any_of(d.parameter.begin(), d.parameter.end(), [](const auto& p) { return std::isfinite(p.value) && p.value != 0.0; })
        || (d.composition.size() == x.size() && std::abs(sum) > static_cast<double>(x.size()) * std::numeric_limits<double>::epsilon() * size)) {
        for (const auto o : observables) out.push_back({"observable " + std::to_string(static_cast<int>(o)), "unsupported_direction"});
        return out;
    }
    const auto exact = pressure_actions(temperature, pressure, x, branch, observables, {d});
    for (const auto& r : exact.results)
        out.push_back({"observable " + std::to_string(static_cast<int>(r.observable))
            + (r.component ? "[" + std::to_string(*r.component) + "]" : ""), "nonfinite"});
    if (!exact.molar_density) {
        for (auto& c : out) { c.status = "neighbor_unavailable"; c.cause = exact.density_message; }
        return out;
    }
    std::array<std::vector<double>, 2> values;
    for (std::size_t side = 0; side < 2; ++side) {
        const double h = side == 0 ? step : -step;
        auto w = x;
        for (std::size_t i = 0; i < d.composition.size(); ++i) w[i] += h * d.composition[i];
        const auto neighbor = pressure_actions(temperature + h * d.temperature, pressure + h * d.pressure, w, branch, observables, {d},
            exact.molar_density);
        if (!neighbor.molar_density || neighbor.results.size() != out.size()
            || std::abs(std::log(*neighbor.molar_density / *exact.molar_density)) > policy::DENSITY_ANCHOR_LOG_WINDOW.value) {
            for (auto& c : out) {
                c.status = neighbor.molar_density ? "branch_changed" : "neighbor_unavailable";
                c.cause = neighbor.density_message;
            }
            return out;
        }
        for (const auto& r : neighbor.results) values[side].push_back(r.value.value_or(NAN));
    }
    const double eps = std::numeric_limits<double>::epsilon();
    for (std::size_t k = 0; k < out.size(); ++k)
        out[k] = core::difference_check(out[k].label, exact.results[k].action.value_or(NAN), values[0][k], values[1][k],
            eps * std::abs(values[0][k]), eps * std::abs(values[1][k]), step, tau, kappa);
    return out;
}

PropertyActionBatch HelmholtzModel::pressure_actions(
    double temperature, double pressure, const std::vector<double>& mole_fractions,
    DensityBranch branch, const std::vector<PropertyObservable>& observables,
    const std::vector<PressureActionDirection>& directions,
    std::optional<double> anchor_density
) const {
    std::lock_guard<std::mutex> lock(mutex_);
    return pressure_action(temperature, pressure, mole_fractions, branch, observables, directions, anchor_density, nullptr, nullptr);
}

std::vector<PropertyActionBatch> HelmholtzModel::pressure_first_actions(
    double temperature, double pressure, const std::vector<double>& mole_fractions,
    DensityBranch branch, const std::vector<PropertyObservable>& observables,
    const std::vector<PressureActionDirection>& directions, std::optional<double> anchor_density
) const {
    require(!directions.empty(), "directions");
    validate_action_request(*this, observables, {});
    for (std::size_t i = 0; i < directions.size(); ++i) {
        const auto& direction = directions[i];
        try {
            require(std::isfinite(direction.pressure), "pressure direction");
            validate_action_request(*this, {}, {{direction.temperature, 0.0, direction.composition, direction.parameter}});
        } catch (const std::invalid_argument& error) {
            throw std::invalid_argument("direction[" + std::to_string(i) + "]: " + error.what());
        }
    }
    std::lock_guard<std::mutex> lock(mutex_);
    PressureActionCenter center;
    // A single column needs no coefficient cache across actions.
    auto* shared = directions.size() > 1 ? &center : nullptr;
    std::optional<DensityRoot> root;
    std::vector<PropertyActionBatch> batches;
    batches.reserve(directions.size());
    for (const auto& direction : directions) {
        auto batch = pressure_action(temperature, pressure, mole_fractions, branch, observables,
            {direction}, anchor_density, &root, shared);
        if (!root) return std::vector<PropertyActionBatch>(directions.size(), batch);
        batches.push_back(std::move(batch));
    }
    return batches;
}

void HelmholtzModel::pressure_actions(double T, double P, const std::vector<double>& x, DensityBranch branch,
    const std::vector<PropertyObservable>& observables, std::optional<double> anchor, PressureRootSlot* slot,
    const std::function<void(const PressureAction&)>& apply) const {
    std::lock_guard<std::mutex> lock(mutex_);
    PressureActionCenter center;
    std::optional<DensityRoot> anchored_root;
    auto* root = &anchored_root;
    if (slot) {
        if (slot->model != identity() || slot->branch != branch || !core::bitwise_equal(slot->temperature, T)
            || !core::bitwise_equal(slot->pressure, P) || !core::bitwise_equal(slot->composition, x)
            || slot->anchor.has_value() != anchor.has_value() || (anchor && !core::bitwise_equal(*anchor, *slot->anchor))) {
            slot->root.reset();
            slot->model = identity(); slot->temperature = T; slot->pressure = P; slot->composition = x;
            slot->branch = branch; slot->anchor = anchor;
        }
        root = &slot->root;
    }
    apply([&](const auto& directions) {
        // Retain the first action's branch selection and the subsequent anchored closure separately.
        auto batch = pressure_action(T, P, x, branch, observables, directions, anchor, root, &center);
        if (!anchor && batch.molar_density) {
            anchor = batch.molar_density;
            anchored_root.reset();
            root = &anchored_root;
        }
        return batch;
    });
}

PropertyActionBatch HelmholtzModel::pressure_action(
    double temperature, double pressure, const std::vector<double>& mole_fractions,
    DensityBranch branch, const std::vector<PropertyObservable>& observables,
    const std::vector<PressureActionDirection>& directions,
    std::optional<double> anchor_density, std::optional<DensityRoot>* retained_root, PressureActionCenter* center
) const {
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    require(std::isfinite(pressure) && pressure > 0.0, "pressure");
    validate_composition(mole_fractions);
    std::vector<DensityActionDirection> validation;
    validation.reserve(directions.size());
    std::vector<double> pressure_directions;
    for (const auto& direction : directions) {
        require(std::isfinite(direction.pressure), "pressure direction");
        pressure_directions.push_back(direction.pressure);
        validation.push_back({direction.temperature, 0.0, direction.composition, direction.parameter});
    }
    validate_action_request(*this, observables, validation);
    const auto unavailable = [&](const std::runtime_error& error) {
        PropertyActionBatch batch;
        batch.maximum_energy_order = directions.size() + 2;
        for (const auto observable : observables)
            for (std::size_t i = 0; i < (is_fugacity(observable) ? mole_fractions.size() : 1); ++i)
                batch.results.push_back({observable,
                    is_fugacity(observable) ? std::optional<std::size_t>(i) : std::nullopt,
                    std::nullopt, std::nullopt, PropertyActionStatus::DensityUnavailable,
                    directions.size() + (is_heat_capacity(observable) ? 2 : 1)});
        batch.density_status = PropertyActionStatus::DensityUnavailable;
        batch.solver_options = solver_options_;
        batch.density_message = error.what();
        retain_density_failure(batch.diagnostics.first_numerical_failure, error, "density closure");
        return batch;
    };
    DensityRoot root;
    try {
        root = retained_root && *retained_root ? **retained_root
            : solve_density(*this, temperature, pressure, mole_fractions, branch, anchor_density);
        if (retained_root && !*retained_root) *retained_root = root;
    } catch (const DensityStructureError& error) {
        auto batch = unavailable(error);
        batch.density_convergence = error.first_numerical_failure;
        batch.density_structure_refused = true;
        return batch;
    } catch (const core::ConvergenceFailure& error) {
        auto batch = unavailable(error);
        batch.density_convergence = error.record;
        return batch;
    } catch (const std::runtime_error& error) {
        return unavailable(error);
    }
    return directional_actions(temperature, root.molar_density, mole_fractions,
        observables, validation, &root, pressure_directions, pressure, center);
}

NeutralPropertyDerivatives HelmholtzModel::neutral_property(
    double temperature, double molar_density, NeutralProperty property, DerivativeOrder order
) const {
    core::Scope scope("neutral_property");
    std::lock_guard lock(mutex_);
    const bool pressure = property == NeutralProperty::Pressure;
    require(pressure || property == NeutralProperty::ResidualHelmholtz, "neutral property");
    require(order == DerivativeOrder::Value || order == DerivativeOrder::Gradient || order == DerivativeOrder::Hessian,
        "neutral property derivative order");
    require(parameters_.component_count() == 1, "neutral property components");
    require(!parameters_.site_count(), "neutral property association sites");
    require(active_.empty(), "neutral property active parameters");
    require(parameters_.charge_number.front() == 0, "neutral property charge");
    require(!parameters_.electrolyte_form.declared(), "neutral property electrolyte");
    require(!parameters_.permittivity_form.declared(), "neutral property permittivity");
    require_molar_density(molar_density);
    const double volume = 1.0 / molar_density;
    const auto energy_order = pressure ? (order == DerivativeOrder::Value ? DerivativeOrder::Gradient : DerivativeOrder::StateHessian) : order;
    const auto energy = evaluate_locked(temperature, volume, {1.0}, energy_order);
    NeutralPropertyDerivatives result;
    result.value = pressure ? pressure_value(temperature, molar_density, energy.gradient[1]) : energy.value;
    if (order == DerivativeOrder::Value) return result;
    const double v_rho = -volume * volume, v_rhorho = 2.0 * volume * volume * volume;
    const double phi_v = energy.gradient[1];
    const auto& h = energy.hessian;
    if (pressure) result.gradient = {pressure_temperature(temperature, molar_density, phi_v, h[1]),
        pressure_density_slope(temperature, molar_density, h[4])};
    else result.gradient = {energy.gradient[0], phi_v * v_rho};
    if (order == DerivativeOrder::Gradient) return result;
    if (!pressure) {
        result.hessian = {h[0], h[1] * v_rho, h[1] * v_rho, h[4] * v_rho * v_rho + phi_v * v_rhorho};
        return result;
    }

    std::vector<std::vector<double>> path{{temperature, volume, 1.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    PropertyActionDiagnostics work;
    const auto third = [&] {
        tape_->implicit_taylor(path, 2, nullptr, nullptr, &counters_.forward);
        return coefficient_adjoint(*tape_, 2, nullptr, work, counters_.reverse);
    };
    const auto t = third();
    path[1] = {0.0, 1.0, 0.0};
    const auto v = third();
    const double r = GAS_CONSTANT_J_PER_MOL_K;
    const double p_tt = -2 * r * (h[1] + temperature * t[3]);
    const double p_trho = r * (1 - h[4] * v_rho) - 2 * r * temperature * v[0] * v_rho;
    const double p_rhorho = -r * temperature * (2 * v[3] * v_rho * v_rho + h[4] * v_rhorho);
    result.hessian = {p_tt, p_trho, p_trho, p_rhorho};
    return result;
}

void HelmholtzModel::reset_state_tapes() const {
    std::lock_guard<std::mutex> lock(mutex_);
    tape_.reset(); previous_tape_.reset();
}

StateBatch HelmholtzModel::states(const std::vector<double>& temperature, const std::vector<double>& input,
    const std::vector<std::vector<double>>& composition, bool at_pressure, DensityBranch branch, bool derived) const {
    core::Scope scope("states");
    const auto count = temperature.size();
    require(input.size() == 1 || input.size() == count, "state input array length");
    require(composition.size() == 1 || composition.size() == count, "composition array length");
    for (const auto& row : composition) require(row.size() == parameters_.component_count(), "composition row width");
    const bool fixed_isotherm = at_pressure && count > 1
        && has_association()
        && std::all_of(temperature.begin() + 1, temperature.end(), [&](const double& t) {
            return std::memcmp(&t, temperature.data(), sizeof(double)) == 0;
        }) && std::all_of(composition.begin() + 1, composition.end(), [&](const auto& x) {
            return x.empty() || std::memcmp(x.data(), composition.front().data(), x.size() * sizeof(double)) == 0;
        });
    std::optional<DensityScanCache> scan = fixed_isotherm ? std::optional{DensityScanCache{}} : std::nullopt;
    auto* scan_cache = scan ? &*scan : nullptr;
    StateBatch result;
    result.rows.resize(count); result.status.resize(count, StateStatus::Available); result.cause.resize(count);
    result.failure_record.resize(count); result.failure_first.resize(count);
    for (std::size_t k = 0; k < count; ++k) {
        const auto fail = [&](StateStatus status, const std::exception& error,
            std::optional<core::Convergence> record = {}, std::optional<core::Convergence> first = {}) {
            result.status[k] = status; result.cause[k] = error.what();
            result.failure_record[k] = std::move(record); result.failure_first[k] = std::move(first);
        };
        try {
            const auto& x = composition[composition.size() == 1 ? 0 : k];
            validate_electroneutrality(x);
            const double value = input[input.size() == 1 ? 0 : k];
            result.rows[k] = at_pressure ? state_at_pressure_cached(temperature[k], value, x, branch, {}, derived,
                false, scan_cache)
                : state(temperature[k], value, x, derived, true);
        } catch (const core::DeclarationError& e) { fail(StateStatus::DeclarationError, e, e.record);
        } catch (const core::ConvergenceFailure& e) { fail(StateStatus::ConvergenceError, e, e.record, e.first_numerical_failure);
        } catch (const DensityStructureError& e) { fail(StateStatus::DensityStructureError, e, e.first_numerical_failure, e.first_numerical_failure);
        } catch (const std::invalid_argument& e) { fail(StateStatus::ParameterError, e);
        } catch (const std::domain_error& e) { fail(StateStatus::DomainError, e);
        } catch (const std::runtime_error& e) { fail(StateStatus::EosError, e); }
    }
    return result;
}

std::vector<double> HelmholtzModel::bulk_relative_permittivity_series(const std::vector<double>& temperature,
    const std::vector<double>& density, const std::vector<std::vector<double>>& composition,
    const std::vector<double>& parameter_direction) const {
    const auto evaluate = [&](const auto& coefficient, const auto& parameters) {
        std::vector<decltype(coefficient(temperature))> x;
        for (const auto& series : composition) x.push_back(coefficient(series));
        return bulk_relative_permittivity(coefficient(temperature), coefficient(density), x, parameters);
    };
    if (temperature.size() == 1) return {evaluate([](const auto& series) { return series[0]; }, parameters_)};
    std::vector<Taylor<1>> theta;
    for (double value : active_parameter_values()) theta.emplace_back(value);
    for (std::size_t i = 0; i < parameter_direction.size(); ++i) theta[i].c[1] = parameter_direction[i];
    const auto value = evaluate([](const auto& series) {
        Taylor<1> coefficient(series[0]);
        coefficient.c[1] = series[1];
        return coefficient;
    }, detail::make_tape_parameters(parameters_, active_, theta));
    return {value.c[0], value.c[1]};
}

State HelmholtzModel::state(
    double temperature,
    double molar_density,
    const std::vector<double>& mole_fractions,
    bool derived_properties
) const {
    return state(temperature, molar_density, mole_fractions, derived_properties, false, false);
}

double HelmholtzModel::pressure_density_slope(double temperature, double molar_density, double phi_vv) {
    return GAS_CONSTANT_J_PER_MOL_K * temperature
        * (1.0 + (phi_vv / molar_density) / molar_density);
}

bool HelmholtzModel::pure_volume_series(bool fixed_parameters) const {
    return parameters_.component_count() == 1 && !parameters_.ideal_gas
        && parameters_.charge_number[0] == 0.0 && parameters_.site_component.empty() && (fixed_parameters || active_.empty());
}

HelmholtzDerivatives HelmholtzModel::state_derivatives(double temperature, double volume,
    const std::vector<double>& mole_fractions, bool fixed_parameters,
    detail::StateContributions* contributions) const {
    using Tape = detail::HelmholtzTape;
    if (pure_volume_series(fixed_parameters) && mole_fractions[0] == 1.0) {
        // Use the density solver's volume chart at folds and in the dilute limit.
        validate_point(temperature, volume, mole_fractions);
        require_law_domain(temperature, parameters_);
        auto result = pure_state_derivatives(temperature, volume);
        if (contributions) {
            core::CalculationWork::energy_evaluation();
            const auto geometry = detail::admitted_segment_geometry(temperature, parameters_);
            const auto terms = residual_helmholtz(temperature, 1.0 / volume, mole_fractions,
                parameters_, geometry.sigma, geometry.diameter, {}, {});
            contributions->values = {terms.hard_chain, terms.dispersion, terms.association,
                0.0, 0.0, terms.dipolar, terms.cation_mixing, 0.0};
        }
        return result;
    }
    std::lock_guard lock(mutex_);
    const auto order = fixed_parameters ? DerivativeOrder::FixedParameterStateHessian : DerivativeOrder::StateHessian;
    auto result = evaluate_locked(temperature, volume, mole_fractions, order);
    if (!contributions) return result;
    contributions->values = tape_->contribution_values();
    if (!parameters_.permittivity_form.declared()) return result;
    // Preserve the scalar electrostatic admission checks at the accepted site/tape point.
    const auto& composition = evaluation_->composition;
    const bool charged = detail::charged_support(composition, parameters_);
    double solvent_mass = 0.0;
    for (std::size_t i = 0; i < composition.size(); ++i)
        if (dielectric_solvent_component(i, parameters_))
            solvent_mass += composition[i] * parameters_.molar_mass_kg_per_mol[i];
    if (charged && !ion_only_permittivity(parameters_.permittivity_form)
        && !(solvent_mass > 0.0 && std::isfinite(solvent_mass)))
        throw core::FluidDomainError("electrolyte state has no solvent mass");
    const double eps = contributions->values[Tape::Permittivity];
    if ((charged || solvent_mass != 0.0) && !(eps > 0.0 && std::isfinite(eps)))
        throw core::FluidDomainError("bulk relative permittivity is nonpositive");
    if (charged && born_charging(parameters_.electrolyte_form))
        (void)born_contribution(temperature, composition, parameters_, eps);
    if (!fixed_parameters && !active_.empty() && eps != 0.0) {
        contributions->permittivity_gradient = tape_->contribution_gradient(Tape::Permittivity, evaluation_->weights);
        ++counters_.reverse;
    }
    return result;
}

std::optional<double> HelmholtzModel::state_pressure(double temperature, double rho, const std::vector<double>& x) const try {
    const double volume = 1.0 / rho;
    return pressure_value(temperature, 1.0 / volume, state_derivatives(temperature, volume, x, false).gradient[1]);
} catch (const std::runtime_error&) {
    return std::nullopt;
} catch (const std::invalid_argument&) {
    return std::nullopt;
}

State HelmholtzModel::state(
    double temperature,
    double molar_density,
    const std::vector<double>& mole_fractions,
    bool derived_properties, bool composition_admitted, bool fixed_parameters
) const try {
    core::AssociationObservations observations(true);
    State result;
    std::tie(result.model, result.temperature, result.composition) = std::tie(identity(), temperature, mole_fractions);
    core::Scope scope("state");
    if (!composition_admitted) validate_composition(mole_fractions);
    require_molar_density(molar_density);
    const double volume = 1.0 / molar_density;
    detail::StateContributions contributions;
    const auto derivatives = state_derivatives(temperature, volume, mole_fractions, fixed_parameters, &contributions);
    const auto& sites = derivatives.site_fractions;
    // EqID: residual_chemical_potential
    const double phi_v = derivatives.gradient[1];
    const double phi_t = derivatives.gradient[0];
    const double phi_vv = derivatives.hessian[1 * derivatives.gradient.size() + 1];
    const double phi_tv = derivatives.hessian[1];
    // EqID: compressibility_factor
    const double z = 1.0 - volume * phi_v;
    const double pressure = pressure_value(temperature, 1.0 / volume, phi_v);
    const double dpressure_dt = pressure_temperature(temperature, 1.0 / volume, phi_v, phi_tv);
    const double dpressure_dv = pressure_volume(temperature, molar_density, phi_vv);
    const double dpressure_drho = pressure_density_slope(temperature, molar_density, phi_vv);
    core::retain_first(result.first_numerical_failure, derivatives.first_numerical_failure);
    result.rank_records = derivatives.rank_records;
    result.solver_options = solver_options_;
    auto& screening = msa_screening(parameters_.electrolyte_form) ? result.msa : result.debye_huckel;
    const auto [chain, dispersion, association, electrostatic, born, polar, mixing, permittivity] = contributions.values;
    result.hard_chain = chain;
    result.dispersion = dispersion;
    result.association = association;
    screening = electrostatic;
    result.born = born;
    result.dipolar = polar;
    result.cation_mixing = mixing;
    result.bulk_relative_permittivity = permittivity;
    result.residual_helmholtz = derivatives.value;
    result.compressibility_factor = z;
    result.pressure = pressure;
    result.residual_chemical_potential_over_rt.resize(mole_fractions.size());
    result.component_property_status.assign(mole_fractions.size(), PropertyActionStatus::Available);
    const bool charged = detail::charged_support(mole_fractions, parameters_);
    for (std::size_t component = 0; component < mole_fractions.size(); ++component) {
        if (ionic_insertion_value(parameters_, mole_fractions, component, charged)) {
            result.component_property_status[component] = PropertyActionStatus::IonicInsertion;
            continue;
        }
        result.residual_chemical_potential_over_rt[component] =
            derivatives.gradient[2 + component];
    }
    if (z > 0.0 && std::isfinite(z)) {
        result.log_fugacity_coefficient.emplace(mole_fractions.size());
        for (std::size_t component = 0; component < mole_fractions.size(); ++component) {
            if (!result.residual_chemical_potential_over_rt[component]) continue;
            (*result.log_fugacity_coefficient)[component] =
                *result.residual_chemical_potential_over_rt[component] - std::log(z);
        }
    }
    const auto finite = [&](std::string_view field, double value, PropertyActionStatus cause = PropertyActionStatus::Nonfinite) {
        if (std::isfinite(value) && cause == PropertyActionStatus::Nonfinite) return std::optional(value);
        result.unavailable_properties.emplace_back(field, cause);
        return std::optional<double>{};
    };
    if (!result.log_fugacity_coefficient) result.unavailable_properties.emplace_back("log_fugacity_coefficient", PropertyActionStatus::CentralPropertyUnavailable);
    const auto key = [](const char* field, std::size_t index) { return std::string(field) + "[" + std::to_string(index) + "]"; };
    const std::size_t columns = fixed_parameters ? 0 : active_.size(), width = derivatives.gradient.size();
    result.density_parameter_derivative.resize(columns);
    result.log_fugacity_parameter_derivative.resize(mole_fractions.size() * columns);
    if (parameters_.permittivity_form.declared()) result.permittivity_parameter_derivative.resize(columns);
    const auto closure = !result.log_fugacity_coefficient ? PropertyActionStatus::CentralPropertyUnavailable
        : !(dpressure_drho > 0.0 && std::isfinite(dpressure_drho)) ? PropertyActionStatus::PressureSingular : PropertyActionStatus::Available;
    for (std::size_t a = 0; a < columns; ++a) {
        const std::size_t index = 2 + mole_fractions.size() + a;
        // EqID: log_fugacity_coefficient_parameter_derivative
        const double va = closure == PropertyActionStatus::Available
            ? -derivatives.hessian[width + index] / (molar_density * molar_density + phi_vv) : NAN;
        auto& density = result.density_parameter_derivative[a];
        density = finite(key("density_parameter_derivative", a), -molar_density * molar_density * va,
            closure == PropertyActionStatus::Available ? PropertyActionStatus::Nonfinite : closure);
        for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
            const auto cause = result.component_property_status[i] != PropertyActionStatus::Available
                ? result.component_property_status[i] : closure != PropertyActionStatus::Available ? closure : PropertyActionStatus::Nonfinite;
            result.log_fugacity_parameter_derivative[i * columns + a] = finite(key("log_fugacity_parameter_derivative", i * columns + a),
                density && result.residual_chemical_potential_over_rt[i] ? derivatives.hessian[(2 + i) * width + index]
                    + (derivatives.hessian[(2 + i) * width + 1] - 1.0 / volume) * va : NAN, cause);
        }
    }
    if (columns && parameters_.permittivity_form.declared()) {
        const auto& gradient = contributions.permittivity_gradient;
        for (std::size_t a = 0; a < columns; ++a) {
            double derivative = NAN;
            if (const auto& density = result.density_parameter_derivative[a]) {
                if (gradient.empty()) {
                    // With no solvent or ion support the electrolyte output is zero, but a
                    // standalone dielectric correlation can still have parameter derivatives.
                    std::vector<double> direction(columns);
                    direction[a] = 1.0;
                    std::vector<std::vector<double>> composition;
                    for (double x : mole_fractions) composition.push_back({x, 0.0});
                    derivative = bulk_relative_permittivity_series({temperature, 0.0}, {molar_density, *density},
                        composition, direction)[1];
                } else derivative = gradient[2 + mole_fractions.size() + a] - gradient[1] * volume * volume * *density;
            }
            result.permittivity_parameter_derivative[a] = finite(key("permittivity_parameter_derivative", a), derivative,
                closure == PropertyActionStatus::Available ? PropertyActionStatus::Nonfinite : closure);
        }
    }
    result.residual_entropy = residual_entropy(temperature, derivatives.value, phi_t);
    result.residual_internal_energy = residual_internal_energy(temperature, phi_t);
    result.residual_enthalpy = residual_enthalpy(result.residual_internal_energy, temperature, volume, phi_v);
    result.residual_isochoric_heat_capacity = residual_cv(temperature, phi_t, derivatives.hessian[0]);
    if (std::isfinite(dpressure_drho) && dpressure_drho > 0.0)
        result.residual_isobaric_heat_capacity = finite("residual_isobaric_heat_capacity",
            residual_cp(temperature, result.residual_isochoric_heat_capacity, dpressure_dt, 1.0 / dpressure_dv));
    else result.unavailable_properties.emplace_back("residual_isobaric_heat_capacity", PropertyActionStatus::PressureSingular);
    if (thermochemistry_) {
        const auto ideal = evaluate_ideal_properties(*thermochemistry_, temperature, molar_density, mole_fractions);
        result.thermochemistry_status = ideal.status;
        if (ideal.value) {
            const auto& v = *ideal.value;
            result.ideal_enthalpy = finite("ideal_enthalpy", v.enthalpy);
            result.ideal_internal_energy = finite("ideal_internal_energy", v.internal_energy);
            result.ideal_entropy = finite("ideal_entropy", v.entropy);
            result.ideal_isochoric_heat_capacity = finite("ideal_isochoric_heat_capacity", v.isochoric_heat_capacity);
            result.ideal_isobaric_heat_capacity = finite("ideal_isobaric_heat_capacity", v.isobaric_heat_capacity);
            result.total_enthalpy = finite("total_enthalpy", v.enthalpy + result.residual_enthalpy);
            result.total_internal_energy = finite("total_internal_energy", v.internal_energy + result.residual_internal_energy);
            result.total_entropy = finite("total_entropy", v.entropy + result.residual_entropy);
            result.total_isochoric_heat_capacity = finite("total_isochoric_heat_capacity",
                v.isochoric_heat_capacity + result.residual_isochoric_heat_capacity);
            if (result.residual_isobaric_heat_capacity)
                result.total_isobaric_heat_capacity = finite("total_isobaric_heat_capacity",
                    v.isobaric_heat_capacity + *result.residual_isobaric_heat_capacity);
        }
    }
    result.molar_density = molar_density;
    result.pressure_density_derivative = dpressure_drho;
    result.site_fractions = sites;
    if (!parameters_.pathway_weight.empty()) result.pathway_weight = pathway_weights(temperature, mole_fractions, parameters_)[0];
    const auto mandatory = [&](std::string_view field, double value) {
        if (!std::isfinite(value)) throw std::runtime_error("nonfinite mandatory state property: " + std::string(field) + state_coordinates(temperature, molar_density));
    };
    for (const auto& [field, value] : std::initializer_list<std::pair<const char*, double>>{
        {"molar_density", result.molar_density},
        {"hard_chain", result.hard_chain},
        {"dispersion", result.dispersion},
        {"association", result.association},
        {"debye_huckel", result.debye_huckel},
        {"msa", result.msa},
        {"born", result.born},
        {"dipolar", result.dipolar},
        {"cation_mixing", result.cation_mixing},
        {"residual_helmholtz", result.residual_helmholtz},
        {"compressibility_factor", result.compressibility_factor},
        {"pressure", result.pressure},
        {"residual_entropy", result.residual_entropy},
        {"residual_internal_energy", result.residual_internal_energy},
        {"residual_enthalpy", result.residual_enthalpy},
        {"residual_isochoric_heat_capacity", result.residual_isochoric_heat_capacity},
        {"pressure_density_derivative", result.pressure_density_derivative}}) mandatory(field, value);
    if (parameters_.permittivity_form.declared()) mandatory("bulk_relative_permittivity", result.bulk_relative_permittivity);
    for (std::size_t i = 0; i < sites.size(); ++i) mandatory(key("site_fractions", i), sites[i]);
    for (std::size_t i = 0; i < mole_fractions.size(); ++i) if (result.component_property_status[i] == PropertyActionStatus::Available)
        mandatory(key("residual_chemical_potential_over_rt", i), *result.residual_chemical_potential_over_rt[i]);
    if (result.log_fugacity_coefficient) for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
        auto& value = (*result.log_fugacity_coefficient)[i];
        if (value) value = finite(key("log_fugacity_coefficient", i), *value);
    }
    if (!derived_properties) { observations.merge(result.rank_records); return result; }
    // Fixed-composition response and partial molar properties from the T/V Hessian columns above.
    const std::size_t components = mole_fractions.size();
    const bool slope = std::isfinite(dpressure_drho) && dpressure_drho > 0.0;
    if (!slope) for (const char* field : {"isothermal_compressibility", "isobaric_expansivity", "partial_molar_volume", "partial_molar_enthalpy", "partial_molar_entropy"})
        result.unavailable_properties.emplace_back(field, PropertyActionStatus::PressureSingular);
    const double volume_t = -dpressure_dt / dpressure_dv;  // (dv/dT)_P,x
    if (slope) {
        // EqID: isothermal_compressibility
        result.isothermal_compressibility = finite("isothermal_compressibility", 1.0 / (molar_density * dpressure_drho));
        // EqID: isobaric_expansivity
        result.isobaric_expansivity = finite("isobaric_expansivity", dpressure_dt / (molar_density * dpressure_drho));
    }
    const auto& cp = result.total_isobaric_heat_capacity;  // available only with a positive slope
    const auto& cv = result.total_isochoric_heat_capacity;
    if (cp && *cp > 0.0) {
        // EqID: joule_thomson_coefficient
        result.joule_thomson_coefficient = finite("joule_thomson_coefficient", (temperature * volume_t - volume) / *cp);
        if (cv && *cv > 0.0 && result.isothermal_compressibility) {
            // EqID: heat_capacity_ratio
            result.heat_capacity_ratio = finite("heat_capacity_ratio", *cp / *cv);
            // EqID: isentropic_compressibility
            result.isentropic_compressibility = finite("isentropic_compressibility", *result.isothermal_compressibility * *cv / *cp);
            double mass = 0.0;
            bool masses = true;
            for (std::size_t i = 0; i < components; ++i) if (mole_fractions[i] > 0.0) {
                masses = masses && parameters_.molar_mass_kg_per_mol[i] > 0.0;
                mass += mole_fractions[i] * parameters_.molar_mass_kg_per_mol[i];
            }
            // EqID: speed_of_sound
            if (masses && result.heat_capacity_ratio)
                result.speed_of_sound = finite("speed_of_sound", std::sqrt(*result.heat_capacity_ratio * dpressure_drho / mass));
        }
    }
    auto& volumes = result.partial_molar_volume.emplace(components);
    auto& enthalpies = result.partial_molar_enthalpy.emplace(components);
    auto& entropies = result.partial_molar_entropy.emplace(components);
    const bool ideal = result.thermochemistry_status == ThermochemistryStatus::Available && result.ideal_enthalpy;
    for (std::size_t i = 0; slope && i < components; ++i) {
        if (!result.residual_chemical_potential_over_rt[i]) continue;  // IonicInsertion
        const double phi_nt = derivatives.hessian[(2 + i) * width], phi_nv = derivatives.hessian[(2 + i) * width + 1];
        // EqID: partial_molar_volume
        volumes[i] = finite(key("partial_molar_volume", i), -GAS_CONSTANT_J_PER_MOL_K * temperature * (1.0 / volume - phi_nv) / dpressure_dv);
        if (!ideal) continue;
        const auto& intervals = thermochemistry_->component_intervals[i];
        const auto* interval = ideal_interval(intervals, temperature);
        if (!interval) {
            const auto cause = intervals.empty() ? PropertyActionStatus::MissingThermochemistry : PropertyActionStatus::OutsideInterval;
            for (const auto field : {"partial_molar_enthalpy", "partial_molar_entropy"})
                result.unavailable_properties.emplace_back(key(field, i), cause);
            continue;
        }
        const auto thermal = evaluate_ideal_correlation(interval->correlation,
            temperature, thermochemistry_->standard_pressure);
        // d_i = (d ln phi_i / dT)_P,x on the density chart
        const double d = phi_nt + phi_nv * volume_t + 1.0 / temperature - volume_t / volume;
        // EqID: partial_molar_enthalpy
        enthalpies[i] = finite(key("partial_molar_enthalpy", i), thermal.h - GAS_CONSTANT_J_PER_MOL_K * temperature * temperature * d);
        if (mole_fractions[i] == 0.0) continue;  // ln x_i diverges
        const double log_ideal = std::log(mole_fractions[i] * molar_density * GAS_CONSTANT_J_PER_MOL_K * temperature
            / thermochemistry_->standard_pressure) + *result.residual_chemical_potential_over_rt[i];
        // EqID: partial_molar_entropy
        entropies[i] = finite(key("partial_molar_entropy", i), thermal.s - GAS_CONSTANT_J_PER_MOL_K * (log_ideal + temperature * d));
    }
    observations.merge(result.rank_records);
    return result;
}

catch (...) { reset_state_tapes(); throw; }

// EqID: log_fugacity_coefficient_terms -- one CppAD tape of n a_k per term from the shared residual_helmholtz call.
LogFugacityTerms HelmholtzModel::log_fugacity_terms(
    double temperature, double molar_density, const std::vector<double>& mole_fractions
) const {
    core::Scope scope("log_fugacity_terms");
    using Tape = detail::HelmholtzTape;
    validate_electroneutrality(mole_fractions);
    require_molar_density(molar_density);
    const double volume = 1.0 / molar_density;
    const bool blocks = !parameters_.site_pathway.empty() || !parameters_.site_correction.empty();
    std::lock_guard lock(mutex_);
    const auto center = evaluate_locked(temperature, volume, mole_fractions,
        blocks ? DerivativeOrder::Gradient : DerivativeOrder::Value);
    const auto values = tape_->contribution_values();
    const double total = std::accumulate(mole_fractions.begin(), mole_fractions.end(), 0.0);
    std::array<std::vector<double>, Tape::Permittivity> gradients;
    for (std::size_t k = 0; k < gradients.size(); ++k) {
        auto& gradient = gradients[k];
        gradient = tape_->contribution_gradient(static_cast<Tape::Contribution>(k), evaluation_->weights);
        for (double& component : gradient) component *= total;
        for (std::size_t i = 0; i < mole_fractions.size(); ++i) gradient[2 + i] += values[k];
    }
    counters_.reverse += gradients.size();
    // Put the implicit site derivative of nonstationary pathway blocks in association.
    const auto complete = [&](std::size_t column) {
        if (blocks) return center.gradient[column];
        double fixed = 0.0;
        for (const auto& term : gradients) fixed += term[column];
        return fixed;
    };
    const double phi_v = complete(1);
    const double z = 1.0 - volume * phi_v;
    require(std::isfinite(z) && z > 0.0, "compressibility factor");
    LogFugacityTerms result;
    result.log_compressibility_factor = std::log(z);
    const bool charged = detail::charged_support(mole_fractions, parameters_);
    const bool msa = msa_screening(parameters_.electrolyte_form);
    auto& screening = msa ? result.msa : result.debye_huckel;
    auto& inactive = msa ? result.debye_huckel : result.msa;
    inactive.resize(mole_fractions.size());
    for (std::size_t i = 0; i < mole_fractions.size(); ++i)
        if (!ionic_insertion_value(parameters_, mole_fractions, i, charged)) inactive[i] = 0.0;
    std::vector<std::optional<double>>* const fields[] = {&result.hard_chain, &result.dispersion,
        &result.association, &screening, &result.born, &result.dipolar, &result.cation_mixing};
    for (auto* field : fields) field->resize(mole_fractions.size());
    for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
        if (ionic_insertion_value(parameters_, mole_fractions, i, charged)) continue;
        double fixed = 0.0;
        for (std::size_t k = 0; k < gradients.size(); ++k) {
            const double value = gradients[k][2 + i];
            (*fields[k])[i] = value;
            fixed += value;
        }
        if (blocks) *result.association[i] += center.gradient[2 + i] - fixed;
    }
    return result;
}

DensityBranch State::returned_density_branch() const {
    return properties::reported_density_branch(density_side());
}
bool State::density_branch_mismatch() const {
    const auto returned = returned_density_branch();
    return requested_density_branch != DensityBranch::Unspecified
        && returned != DensityBranch::Unspecified && requested_density_branch != returned;
}

State HelmholtzModel::state_at_pressure(double temperature, double pressure, const std::vector<double>& mole_fractions,
    DensityBranch branch, std::optional<double> anchor_density, bool derived_properties, bool fixed_parameters) const {
    return state_at_pressure_cached(temperature, pressure, mole_fractions, branch, anchor_density, derived_properties, fixed_parameters, nullptr);
}

State HelmholtzModel::state_at_pressure_cached(
    double temperature,
    double pressure,
    const std::vector<double>& mole_fractions,
    DensityBranch branch,
    std::optional<double> anchor_density,
    bool derived_properties, bool fixed_parameters, DensityScanCache* scan
) const {
    core::Scope scope("state_at_pressure");
    const auto root = solve_density(
        *this, temperature, pressure, mole_fractions, branch, anchor_density, nullptr, scan
    );
    State result = state(temperature, root.molar_density, mole_fractions, derived_properties, true, fixed_parameters);
    if (result.log_fugacity_coefficient) {
        // Fixed-pressure fugacity uses the prescribed P; EOS pressure retains the root residual.
        const double log_z = log_pressure_compressibility(pressure, temperature, root.molar_density);
        for (std::size_t i = 0; i < mole_fractions.size(); ++i) if (result.residual_chemical_potential_over_rt[i])
            (*result.log_fugacity_coefficient)[i] = *result.residual_chemical_potential_over_rt[i] - log_z;
    }
    result.requested_pressure = pressure;
    result.density_convergence = root.convergence;
    for (const auto& rank : root.rank_records) core::retain_rank(result.rank_records, rank);
    core::retain_first(result.first_numerical_failure, root.first_numerical_failure, true);
    result.density_branch = root.branch;
    result.requested_density_branch = branch;
    result.stable_root_count = root.stable_root_count;
    result.density_loop = root.density_loop;
    scope.finish(root.convergence);
    return result;
}


double HelmholtzModel::packing_fraction_coefficient(
    double temperature,
    const std::vector<double>& mole_fractions
) const {
    validate_composition(mole_fractions);
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    return admitted_packing_coefficient(temperature, mole_fractions);
}

double HelmholtzModel::admitted_packing_coefficient(double temperature, const std::vector<double>& mole_fractions) const {
    if (parameters_.ideal_gas) return 0.0;
    return packing_fraction_from_geometry(1.0, mole_fractions, parameters_,
        detail::admitted_segment_geometry(temperature, parameters_).diameter);
}

double HelmholtzModel::molar_density_upper_bound(
    double temperature,
    const std::vector<double>& mole_fractions
) const {
    core::Scope scope("molar_density_upper_bound");
    validate_composition(mole_fractions);
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    const auto geometry = detail::admitted_segment_geometry(temperature, parameters_);
    const double coefficient = parameters_.ideal_gas ? 0.0
        : packing_fraction_from_geometry(1.0, mole_fractions, parameters_, geometry.diameter);
    return detail::density_upper_bound(coefficient, mole_fractions, geometry.sigma, parameters_);
}

std::vector<double> HelmholtzModel::active_parameter_values() const {
    std::vector<double> result;
    append_active_parameter_values(*this, result);
    return result;
}

SweepCounters HelmholtzModel::counters() const {
    core::Scope scope("counters");
    std::lock_guard<std::mutex> lock(mutex_);
    return counters_;
}

void HelmholtzModel::reset_counters() const {
    core::Scope scope("reset_counters");
    std::lock_guard<std::mutex> lock(mutex_);
    counters_ = {};
}

}  // namespace epcsaft
