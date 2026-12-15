#include "properties/helmholtz_model.hpp"

#include "contributions/association.hpp"
#include "contributions/born.hpp"
#include "contributions/electrolyte.hpp"
#include "contributions/helmholtz.hpp"
#include "properties/helmholtz_tape.hpp"
#include "core/parallel.hpp"
#include "core/exact_zero_dot.hpp"
#include "core/x87_precision.hpp"

#include <algorithm>
#include <array>
#include <bitset>
#include <climits>
#include <cstring>
#include <condition_variable>
#include <exception>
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
#include <unordered_map>
#include <utility>

namespace {
std::mutex cppad_slots_mutex;
// Runtime exit notifications may outlive an AMPL image: retain their mutexes and condition.
auto& cppad_slots = *new std::array<std::mutex, CPPAD_MAX_NUM_THREADS>;
auto& cppad_slot_exit = *new std::condition_variable;
bool cppad_parallel_enabled = false;
bool cppad_in_parallel() { return cppad_parallel_enabled; }

std::size_t try_cppad_thread_num() {
    thread_local std::size_t slot = CPPAD_MAX_NUM_THREADS;
    if (slot == cppad_slots.size()) {
        std::lock_guard<std::mutex> lock(cppad_slots_mutex);
        for (std::size_t index = 0; index < cppad_slots.size(); ++index) {
            std::unique_lock<std::mutex> reservation(cppad_slots[index], std::try_to_lock);
            if (reservation.owns_lock()) {
                // Unlock after every TLS destructor, including earlier objects that use CppAD.
                std::notify_all_at_thread_exit(cppad_slot_exit, std::move(reservation));
                slot = index;
                break;
            }
        }
    }
    return slot;
}

std::size_t cppad_thread_num() {
    const auto slot = try_cppad_thread_num();
    if (slot == cppad_slots.size())
        throw std::runtime_error("CppAD thread slots exhausted (maximum " +
            std::to_string(cppad_slots.size()) + " live threads)");
    return slot;
}

// Configure the library's CppAD statics before any worker can record a tape.
const bool cppad_initialized = [] {
    static std::once_flag once;
    std::call_once(once, [] {
        cppad_thread_num();
        (void)epcsaft::msa_screening_atomic();
        (void)epcsaft::bimsa_screening_atomic();
        CppAD::thread_alloc::parallel_setup(
            CPPAD_MAX_NUM_THREADS, cppad_in_parallel, cppad_thread_num);
        CppAD::parallel_ad<double>();
        cppad_parallel_enabled = true;
    });
    return true;
}();
}  // namespace

namespace epcsaft {

bool detail::try_acquire_cppad_thread_slot() {
    return try_cppad_thread_num() != cppad_slots.size();
}

std::size_t detail::available_cppad_helper_slots(std::size_t limit) {
    const auto caller = try_cppad_thread_num();
    if (caller == cppad_slots.size()) return 0;
    const std::lock_guard lock(cppad_slots_mutex);
    std::size_t available = 0;
    for (std::size_t i = 0; i < cppad_slots.size() && available < limit; ++i) {
        if (i == caller) continue;
        const std::unique_lock probe(cppad_slots[i], std::try_to_lock);
        if (probe.owns_lock()) ++available;
    }
    return available;
}

struct ReferenceReplay final {
    std::vector<double> sites, defects, multipliers;
    Eigen::MatrixXd inverse;
    std::size_t operations = 0;
};

struct ReferenceTaylorPreparation final {
    std::unique_ptr<ReferenceReplay> replay;
    std::vector<std::size_t> unresolved_insertions;
    std::vector<std::vector<double>> path;
    std::vector<double> gradient, pressure, gradient_error;
    std::string error_cause;
    PropertyActionDiagnostics diagnostics;
    double norm = 1.0;
};

struct HelmholtzEvaluation final {
    AssociationWorkspace association;
    detail::SegmentGeometry<double> geometry;
    AssociationJacobian derivative;
    Eigen::MatrixXd sensitivity, partials;
    std::vector<double> composition, point, weights, direction, site_weights;
    std::vector<std::size_t> coordinates;
};

struct detail::StateContributions final {
    HelmholtzTape::Contributions values{};
    std::vector<double> permittivity_gradient;
};

struct detail::HelmholtzWorkspace final {
    std::weak_ptr<const char> lifetime;
    bool busy = false;
    std::size_t last_used = 0;
    HelmholtzEvaluation evaluation;
    std::unique_ptr<HelmholtzTape> tape, previous_tape;
    std::array<std::unique_ptr<HelmholtzTape>, 3> reference_tapes;
    SweepCounters counters;
};

namespace {
struct WorkspaceRegistry;
thread_local WorkspaceRegistry* active_workspaces = nullptr;
thread_local bool workspace_registry_started = false;

struct WorkspaceRegistry final {
    WorkspaceRegistry() { active_workspaces = this; }
    ~WorkspaceRegistry() { active_workspaces = nullptr; }

    std::unordered_map<const char*, detail::HelmholtzWorkspace> entries;
    std::size_t idle = 0, clock = 0;
};

WorkspaceRegistry& thread_workspaces(std::unique_ptr<WorkspaceRegistry>& temporary) {
    // The slot stays reserved through all TLS destructors, including earlier
    // objects that can call the model after the registry has been destroyed.
    cppad_thread_num();
    if (active_workspaces) return *active_workspaces;
    if (workspace_registry_started) {
        temporary = std::make_unique<WorkspaceRegistry>();
        return *temporary;
    }
    thread_local WorkspaceRegistry registry;
    workspace_registry_started = true;
    return registry;
}

constexpr std::size_t max_idle_workspaces = 8;
}  // namespace

class detail::HelmholtzWorkspaceLease final {
public:
    explicit HelmholtzWorkspaceLease(const HelmholtzModel& model)
        : model_(model), registry_(thread_workspaces(temporary_)),
          workspace_(acquire(model, registry_)), exceptions_(std::uncaught_exceptions()) {}
    HelmholtzWorkspaceLease(const HelmholtzWorkspaceLease&) = delete;
    HelmholtzWorkspaceLease& operator=(const HelmholtzWorkspaceLease&) = delete;

    ~HelmholtzWorkspaceLease() {
        if (std::uncaught_exceptions() > exceptions_) {
            workspace_.tape.reset();
            workspace_.previous_tape.reset();
            workspace_.reference_tapes = {};
        }
        const auto& local = workspace_.counters;
        if (local.forward || local.reverse || local.hessian_calls || local.recordings ||
            local.directional_paths || local.maximum_energy_order) {
            std::lock_guard lock(model_.counters_mutex_);
            auto& total = model_.counters_;
            total.forward += local.forward;
            total.reverse += local.reverse;
            total.hessian_calls += local.hessian_calls;
            total.recordings += local.recordings;
            total.directional_paths += local.directional_paths;
            total.maximum_energy_order = std::max(total.maximum_energy_order, local.maximum_energy_order);
        }
        workspace_.busy = false;
        workspace_.last_used = ++registry_.clock;
        if (++registry_.idle > max_idle_workspaces) {
            auto oldest = registry_.entries.end();
            for (auto it = registry_.entries.begin(); it != registry_.entries.end(); ++it) {
                const auto& entry = it->second;
                if (!entry.busy && (oldest == registry_.entries.end() || entry.last_used < oldest->second.last_used))
                    oldest = it;
            }
            registry_.entries.erase(oldest);
            --registry_.idle;
        }
    }

    HelmholtzWorkspace& get() const { return workspace_; }

private:
    static HelmholtzWorkspace& acquire(const HelmholtzModel& model, WorkspaceRegistry& registry) {
        auto& entries = registry.entries;
        for (auto it = entries.begin(); it != entries.end();) {
            if (!it->second.busy && it->second.lifetime.expired()) {
                it = entries.erase(it);
                --registry.idle;
            } else ++it;
        }
        const auto id = model.identity().get();
        auto [it, inserted] = entries.try_emplace(id);
        auto& entry = it->second;
        if (!inserted) {
            if (entry.lifetime.expired() || entry.lifetime.owner_before(model.lifetime_) ||
                model.lifetime_.owner_before(entry.lifetime))
                throw std::logic_error("Helmholtz workspace lifetime mismatch");
            if (entry.busy) throw std::logic_error("re-entrant HelmholtzModel evaluation");
            --registry.idle;
        } else entry.lifetime = model.lifetime_;
        entry.busy = true;
        entry.counters = {};
        return entry;
    }

    const HelmholtzModel& model_;
    std::unique_ptr<WorkspaceRegistry> temporary_;
    WorkspaceRegistry& registry_;
    HelmholtzWorkspace& workspace_;
    int exceptions_;
};

HelmholtzModel::~HelmholtzModel() { lifetime_.reset(); }

std::size_t HelmholtzModel::idle_workspace_count() {
    if (!active_workspaces) return 0;
    const auto& entries = active_workspaces->entries;
    return std::count_if(entries.begin(), entries.end(),
        [](const auto& item) { return !item.second.busy; });
}

namespace {

struct SweepDiagnostics final {
    SweepCounters& counters;
    const PropertyActionDiagnostics& work;
    ~SweepDiagnostics() {
        counters.directional_paths += work.directional_paths;
        counters.forward += work.forward_sweeps;
    }
};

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

// Keep the absent-site block triangular, also for the error request's unit columns.
template<class Matrix>
static Matrix site_adjoint(const AssociationJacobian& factor, const Eigen::Ref<const Matrix>& rhs) {
    const auto& [full, supported, present, absent, coupling, diagonal] = factor;
    if (absent.empty()) return full.transpose().solve(rhs);
    Matrix result(rhs.rows(), rhs.cols());
    const Matrix insertion = diagonal.asDiagonal() * rhs(absent, Eigen::all);
    result(absent, Eigen::all) = insertion;
    if (!present.empty()) {
        Matrix forcing = rhs(present, Eigen::all);
        if (!insertion.isZero(0.0)) forcing.noalias() -= coupling.transpose() * insertion;
        result(present, Eigen::all) = supported->transpose().solve(forcing);
    }
    return result;
}

Eigen::VectorXd AssociationJacobian::solve_transpose(const Eigen::Ref<const Eigen::VectorXd>& rhs) const {
    return site_adjoint<Eigen::VectorXd>(*this, rhs);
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
        if (singular)
            for (std::size_t i = 0; i < parameters.site_ids.size(); ++i)
                message += (i ? ", " : "; declared association sites: ") + parameters.site_ids[i];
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

std::vector<double> central_strength(const Parameters& parameters, double temperature, double density,
    const std::vector<double>& composition, const detail::SegmentGeometry<double>& geometry,
    std::vector<double> delta = {}, AssociationStrengthWorkspace<double>* scratch = nullptr) {
    return parameters.site_component.empty() ? std::vector<double>{}
        : association_delta(temperature, density, composition, parameters, geometry.sigma, geometry.diameter,
            static_cast<const ElectrolyteResult<double>*>(nullptr), static_cast<const std::array<double, 4>*>(nullptr),
            std::move(delta), scratch);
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
    for (const auto& record : parameters.cation_mixing)
        if (record.slope_law >= 0 && !(std::isfinite(laws[record.slope_law]) && laws[record.slope_law] > 0))
            throw core::FluidDomainError("invalid evaluated ion_mixing A_phi");
    const std::size_t sites = parameters.site_component.size(), components = parameters.segment_count.size();
    for (const auto& [kind, slot, law] : parameters.temperature_law_slot)  // kinds 3, 4 own site-pair slots
        temperature_law_value(T, parameters, laws, TemperatureLaw(kind), slot, kind > 2 ? sites : components);
}

// Every projection uses the same admitted site center and Jacobian.
struct PreparedPoint {
    std::vector<double> sites;
    std::optional<AssociationAction> association;
    core::Convergence convergence;
    PropertyActionDiagnostics diagnostics;
    PropertyActionStatus status = PropertyActionStatus::Available;


};

PreparedPoint prepare(const HelmholtzModel& model, double t, double rho, const std::vector<double>& x,
    HelmholtzEvaluation& work, bool residual = true) {
    const auto& p = model.parameters();
    auto& geometry = work.geometry;
    auto& association = work.association;
    geometry = detail::admitted_segment_geometry(t, p, std::move(geometry));
    (void)packing_fraction_from_geometry(rho, x, p, geometry.diameter);
    PreparedPoint point;
    if (residual) {
        require_law_domain(t, p, &association.strength.laws);
        association.delta = central_strength(p, t, rho, x, geometry, std::move(association.delta), &association.strength);
        if (p.site_count()) point.sites = solve_site_fractions(t, rho, x, p, geometry.sigma, geometry.diameter,
            &point.convergence, nullptr, &association.delta, false, model.solver_options(),
            &point.diagnostics.first_numerical_failure, nullptr, &association, &point.association, &model.association_plan());
    }
    return point;
}

double site_gradient_sensitivity(const Parameters& p, const std::vector<double>& amounts,
    const std::vector<double>& sites, const double* tangent) {
    double sensitivity = 0.0;
    for (std::size_t a = 0; a < sites.size(); ++a)
        sensitivity += std::abs(tangent[a]) * amounts[p.site_component[a]] * p.site_multiplicity[a] / sites[a];
    return sensitivity;
}

struct ActionDirection {
    double temperature = 0.0, molar_density = 0.0;
    std::vector<double> composition, parameter;
};

bool is_caloric(PropertyObservable o) { return static_cast<std::size_t>(o) < CALORIC_PROPERTY_COUNT; }
bool is_fugacity(PropertyObservable o) { return o == PropertyObservable::LogFugacityCoefficient; }
bool is_ideal(PropertyObservable o) { return is_caloric(o) && property_family(o) == 0; }
bool is_total(PropertyObservable o) { return o == PropertyObservable::TotalGibbs || (is_caloric(o) && property_family(o) == 2); }
void pressure_control(PropertyActionResult& row, double pressure, std::size_t order, double increment) {
    row.status = PropertyActionStatus::Available;
    row.value = pressure;
    if (order) row.action = order == 1 ? increment : 0.0;
    row.energy_order = 0;
}
bool thermal_response(PropertyObservable o) {
    return o == PropertyObservable::SpeedOfSound || o == PropertyObservable::JouleThomsonCoefficient;
}
std::size_t property_index(PropertyObservable o) {
    if (o == PropertyObservable::TotalGibbs) return 2;  // entropy dependency, including mixing at zero support
    if (is_caloric(o)) return property_kind(o);
    return is_fugacity(o) || o == PropertyObservable::Pressure || o == PropertyObservable::CompressibilityFactor ? 0 : 3;
}
bool is_heat_capacity(PropertyObservable o) { return property_index(o) >= 3; }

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

// ALG-ACTIONS supports up to the fifth energy derivative on the homogeneous tape.
constexpr std::size_t maximum_energy_order = 5;

// EqID: vapor_safe_ion_mixing
// EqID: local_electrostatic_mixing
// Test the same floating-point arguments as the tape. Only the exact joins are C4.
std::size_t mixing_energy_order(const Parameters& p, const std::vector<double>& point) {
    if (p.cation_mixing.empty()) return maximum_energy_order;
    std::vector<double> x(point.begin() + 2, point.begin() + 2 + p.component_count());
    const double total = composition_total(x, p), t = point[0], rho = total / point[1];
    for (double& fraction : x) fraction /= total;
    for (const auto& record : p.cation_mixing) {
        if (record.kernel == IonMixingKernel::Legacy) continue;
        const auto [s, i, j, k] = record.participants;
        const bool local = record.unsymmetrical(p.charge_number);
        if (record.kernel == IonMixingKernel::L || local) {
            double mass = p.molar_mass_kg_per_mol[s] * x[s];
            for (int solvent : record.additional_solvents) mass += p.molar_mass_kg_per_mol[solvent] * x[solvent];
            if (rho * mass / record.reference_density_kg_per_m3 == 1) return 4;
        }
        if (!local) continue;
        const double ionic = mixing_ionic_density(x, p.charge_number, rho);
        if (ionic <= 0) continue;
        const double length = bjerrum_length_angstrom(t, bulk_relative_permittivity(t, rho, x, p)) * ANGSTROM_M;
        const double kappa = std::sqrt((8.0 * PI * AVOGADRO_PER_MOL) * length * ionic);
        const double a = p.charge_number[i], b = p.charge_number[j];
        for (double product : {a*a, a*b, b*b}) {
            const double y = product * length * kappa;
            if (y == policy::ION_MIXING_JOIN_LOW.value || y == policy::ION_MIXING_JOIN_HIGH.value) return 4;
        }
    }
    return maximum_energy_order;
}
using Mask = std::size_t;
std::size_t degree(Mask mask) { return std::bitset<sizeof(Mask) * CHAR_BIT>(mask).count(); }

// Mixed derivatives indexed by the subset of distinct direction labels.
struct Jet {
    std::array<double, 16> c{};
    Mask size = 1;
    double front() const { return c[0]; }
    double back() const { return c[size - 1]; }

    friend Jet operator+(Jet a, const Jet& b) {
        for (Mask i = 0; i < a.size; ++i) a.c[i] += b.c[i];
        return a;
    }
    friend Jet operator-(Jet a, const Jet& b) {
        for (Mask i = 0; i < a.size; ++i) a.c[i] -= b.c[i];
        return a;
    }
    friend Jet operator*(Jet a, double b) {
        for (Mask i = 0; i < a.size; ++i) a.c[i] *= b;
        return a;
    }
    friend Jet operator*(double a, Jet b) { return b * a; }
    friend Jet operator*(const Jet& a, const Jet& b) {
        Jet out{{}, a.size};
        for (Mask i = 0; i < a.size; ++i) {
            out.c[i] = a.c[0] * b.c[i];
            for (Mask s = i; s; s = (s - 1) & i) out.c[i] += a.c[s] * b.c[i ^ s];
        }
        return out;
    }
    Jet constant(double value) const { return {{value}, size}; }
    Jet inverse() const {
        Jet out = constant(1.0 / front());
        for (Mask i = 1; i < size; ++i) {
            for (Mask s = i; s; s = (s - 1) & i) out.c[i] -= c[s] * out.c[i ^ s];
            out.c[i] /= front();
        }
        return out;
    }
    friend Jet operator/(const Jet& a, const Jet& b) { return a * b.inverse(); }
    friend Jet operator-(Jet a, double b) { a.c[0] -= b; return a; }
    Jet sqrt() const {
        Jet root = constant(std::sqrt(front()));
        for (Mask i = 1; i < size; ++i) {
            double known = 0.0;
            for (Mask s = (i - 1) & i; s; s = (s - 1) & i) known += root.c[s] * root.c[i ^ s];
            root.c[i] = (c[i] - known) / (2.0 * root.front());
        }
        return root;
    }
    Jet log() const {
        const auto delta = (*this - front()) * (1.0 / front());
        Jet result = constant(std::log(front())), power = delta;
        for (std::size_t k = 1; k <= degree(size - 1); ++k) {
            result = result + ((k % 2 ? 1.0 : -1.0) / k) * power;
            power = power * delta;
        }
        return result;
    }
};

using TaylorCoefficients = std::vector<std::vector<double>>;
using TaylorKey = std::tuple<Mask, std::size_t, std::size_t>;
struct TaylorPath {
    std::size_t order = 0;
    TaylorCoefficients values;
    double residual = 0.0;
    bool requested = false;
};
struct TaylorProjection {
    detail::HelmholtzTape& tape;
    const std::vector<double>& point;
    const std::vector<ActionDirection>& directions;
    double rho;
    const AssociationJacobian* factor;
    const AssociationAction* association;
    PropertyActionDiagnostics& work;
    std::map<TaylorKey, TaylorPath> paths;
    std::map<TaylorKey, TaylorPath>& central;
    std::size_t energy_limit;
    bool planning = false;
    std::vector<double>* volume_sites = nullptr;

    template<class Project>
    auto project(Project evaluate) {
        planning = true;
        evaluate();
        planning = false;
        TaylorCoefficients coefficients;
        for (auto* cache : {&paths, &central}) for (auto& [key, path] : *cache) {
            if (!std::exchange(path.requested, false)) continue;
            if (path.values.size() > path.order) {
                work.association_residual = std::max(work.association_residual, path.residual);
                continue;
            }
            auto [mask, t, v] = key;
            coefficients.assign(path.order + 1, std::vector<double>(point.size()));
            coefficients[0] = point;
            if (path.order) {
                auto& tangent = coefficients[1];
                double drho = 0.0;
                tangent[0] = t * point[0];
                for (Mask subset = mask; subset; subset &= subset - 1) {
                    const auto& d = directions[degree((subset & -subset) - 1)];
                    tangent[0] += d.temperature;
                    drho += d.molar_density;
                    auto coordinate = tangent.begin() + 2;
                    for (double value : d.composition) *coordinate++ += value;
                    for (double value : d.parameter) *coordinate++ += value;
                }
                tangent[1] = (v - drho / rho) / rho;
                for (std::size_t k = 2; k <= path.order; ++k)
                    coefficients[k][1] = -drho / rho * (k == 2 ? -drho / (rho * rho) : coefficients[k-1][1]);
            }
            ++work.directional_paths;
            tape.implicit_taylor(coefficients, path.order, factor, &work.site_solves, &work.forward_sweeps,
                &path.residual, &path.values, !mask && !t && v == 1 ? volume_sites : nullptr, nullptr, association);
            work.association_residual = std::max(work.association_residual, path.residual);
        }
        return evaluate();
    }

    double coefficient(TaylorKey key, std::size_t order, std::size_t output) {
        auto& path = (std::get<0>(key) ? paths : central)[key];
        if (!planning) return path.values[order][output];
        path.order = std::max(path.order, order);
        path.requested = true;
        return 0.0;
    }

    // Inclusion-exclusion extracts the coefficient linear in every requested label,
    // including repeated relative T and V probes.
    Jet partial(const std::vector<std::size_t>& ids, std::size_t t, std::size_t v, std::size_t output = 0) {
        Jet result{{}, Mask{1} << ids.size()};
        const double scale = std::pow(rho, v) / std::pow(point[0], t);
        for (Mask target = 0; target < result.size; ++target) {
            if (!target && !t && !v) {
                result.c[0] = coefficient({0, 0, 0}, 0, output);
                continue;
            }
            const auto order = degree(target) + t + v;
            // Continue planning every lower coefficient and every independent row.
            if (order > energy_limit) {
                result.c[target] = NAN;
                continue;
            }
            const Mask ts = (Mask{1} << t) - 1, vs = (Mask{1} << v) - 1;
            const Mask labels = target | (ts << ids.size()) | (vs << (ids.size() + t));
            for (Mask subset = labels; subset; subset = (subset - 1) & labels) {
                Mask motion = 0;
                for (std::size_t i = 0; i < ids.size(); ++i)
                    if (subset & (Mask{1} << i)) motion |= Mask{1} << ids[i];
                const auto nt = degree((subset >> ids.size()) & ts), nv = degree(subset >> (ids.size() + t));
                const auto value = coefficient({motion, nt, nv}, order, output);
                result.c[target] += (degree(subset) % 2 == order % 2 ? value : -value);
            }
            result.c[target] *= scale;
        }
        return result;
    }

    std::pair<Jet, Jet> coordinates(const std::vector<std::size_t>& ids) const {
        Jet t{{point[0]}, Mask{1} << ids.size()}, rho_jet = t.constant(rho);
        for (std::size_t i = 0; i < ids.size(); ++i) {
            t.c[Mask{1} << i] = directions[ids[i]].temperature;
            rho_jet.c[Mask{1} << i] = directions[ids[i]].molar_density;
        }
        return {t, rho_jet};
    }
};

template<class Scalar, class Partial>
std::array<Scalar, 5> residual_calorics(Scalar t, Scalar volume, Partial phi,
    const std::array<bool, 5>& need, const Scalar& pt, const Scalar& vp) {
    const bool thermal = need[0] || need[1] || need[2] || need[3] || need[4];
    const auto ft = thermal ? phi(1, 0) : Scalar{};
    const auto u = (need[0] || need[1]) ? residual_internal_energy(t, ft) : Scalar{};
    const auto cv = (need[3] || need[4]) ? residual_cv(t, ft, phi(2, 0)) : Scalar{};
    return {need[0] ? residual_enthalpy(u, t, volume, phi(0, 1)) : Scalar{}, u,
        need[2] ? residual_entropy(t, phi(0, 0), ft) : Scalar{},
        need[3] ? residual_cp(t, cv, pt, vp) : Scalar{}, cv};
}

double close_pressure_coefficient(double slope, double target, double known, PropertyActionDiagnostics& work) {
    work.pressure_factorizations = 1;
    ++work.pressure_solves;
    return (target - known) / slope;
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
    if (parameters.charge_graph && family == ParameterFamily::SegmentCount) {
        for (const auto& chain : parameters.charge_graph->chains)
            if (std::find(indices.begin(), indices.end(), chain.component) != indices.end()
                && std::any_of(chain.links.begin(), chain.links.end(), [](const auto& link) { return link.charged_bond.has_value(); }))
                throw std::invalid_argument("charge graph bond capacity is fixed (#475)");
    }
    if (parameters.groups && (family == ParameterFamily::SegmentCount || family == ParameterFamily::SigmaConstant
        || family == ParameterFamily::DispersionEnergyOverK || family == ParameterFamily::DipoleMoment
        || family == ParameterFamily::Kij || family == ParameterFamily::Lij || family == ParameterFamily::KijReciprocalTemperatureSlope
        || family == ParameterFamily::SigmaTermAmplitude))
        throw std::invalid_argument("group-derived parameters are fixed (#475)");
    if (active || family == ParameterFamily::KijQQ || family == ParameterFamily::KijMuQ || family == ParameterFamily::MsaDiameter)
        detail::validate_active_support(parameters, family, indices);
    const auto& values = detail::family_values(parameters, family);
    require(!indices.empty(), "parameter indices");
    for (const auto index : indices) require(index < values.second, "parameter index");
    if (family == ParameterFamily::MsaDiameter && parameters.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)) return;
    if (active && parameters.association_volume_scale == AssociationVolumeScale::DiameterCubed) {
        const auto require_fixed_lij = [&](std::size_t slot) {
            const auto components = parameters.component_count(), sites = parameters.site_count();
            const auto row = static_cast<int>(slot / components), column = static_cast<int>(slot % components);
            for (std::size_t a = 0; a < sites; ++a)
                for (std::size_t b = 0; b < sites; ++b)
                    require(!association_uses_size_mixing(parameters.association_active[a * sites + b]) ||
                        parameters.site_component[a] != row || parameters.site_component[b] != column,
                        "association_volume_scale diameter-cubed requires constant zero l_ij on active site pairs");
        };
        if (family == ParameterFamily::Lij) require_fixed_lij(indices.front());
        if (family == ParameterFamily::TemperatureLawCoefficient) {
            const auto coefficient_law = parameters.temperature_law_term_law[indices.front()];
            for (const auto& [target, slot, law] : parameters.temperature_law_slot)
                if (target == static_cast<int>(TemperatureLaw::Lij) && law == coefficient_law)
                    require_fixed_lij(slot);
        }
    }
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
    // A law owns its slot and a combining rule its edge, so their stored constants are unconsumed.
    const bool slope = family == ParameterFamily::KijReciprocalTemperatureSlope;
    for (const auto index : indices) {
        require(!active || !association || parameters.association_active[index] != 0, "inactive association coordinate");
        require(!active || !slope || parameters.k_ij_reference_temperature_k[index] > 0.0, "k_ij slope without reference temperature");
        for (const auto& [target, slot, law] : parameters.temperature_law_slot)
            require(!active || !metadata.law || target != static_cast<int>(*metadata.law)
                || static_cast<std::size_t>(slot) != index, "unconsumed law-owned coordinate");
        for (const auto& rule : parameters.association_thermal_rule)
            require(!active || !association || (static_cast<std::size_t>(rule.edge) != index
                && static_cast<std::size_t>(rule.mirror) != index), "unconsumed law-owned coordinate");
    }
}

void validate_action_request(
    const HelmholtzModel& model,
    const std::vector<PropertyObservable>& observables,
    const std::vector<DensityActionDirection>& directions
) {
    require(directions.size() <= 3, "action order");
    std::vector<bool> seen(static_cast<std::size_t>(PropertyObservable::TotalGibbs) + 1, false);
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

// One entering amount and any tangential labels differentiate the factored
// DQ limit. Repeated transverse labels would also need higher absent DD/QQ orders.
bool single_dq_insertion(const detail::HelmholtzTape& tape, const std::vector<std::size_t>& insertions) {
    if (insertions.size() != 1) return false;
    return std::any_of(tape.polar_guards.begin(), tape.polar_guards.end(),
        [i = insertions.front()](const auto& guard) { return guard.entrant == i; });
}

std::vector<double> insertion_mask(std::size_t size, const std::vector<std::size_t>& indices) {
    std::vector<double> mask(size);
    for (auto i : indices) mask[i] = 1;
    return mask;
}

struct CompositionMotion {
    std::vector<std::size_t> neutral_insertions;
    std::size_t ion_directions = 0, ionic_direction = 0;

    PropertyActionStatus support_status() const {
        if (ion_directions) return PropertyActionStatus::IonicInsertion;
        return neutral_insertions.empty() ? PropertyActionStatus::Available : PropertyActionStatus::SupportChange;
    }
};

CompositionMotion composition_motion(
    const HelmholtzModel& model, const std::vector<double>& composition,
    const std::vector<ActionDirection>& directions
) {
    CompositionMotion support;
    for (std::size_t k = 0; k < directions.size(); ++k) {
        bool ionic = false;
        for (std::size_t i = 0; i < composition.size(); ++i) {
            if (composition[i] != 0.0 || directions[k].composition[i] == 0.0) continue;
            if (model.parameters().charge_number[i] == 0) support.neutral_insertions.push_back(i);
            else ionic = true;
        }
        if (ionic) {
            ++support.ion_directions;
            support.ionic_direction = k;
        }
    }
    return support;
}

bool cation_mixing_insertion(const Parameters& p, const std::vector<double>& x, std::size_t component, bool ion_free = false) {
    for (const auto& record : p.cation_mixing) {
        const auto [s, i, j, k] = record.participants;
        if (record.kernel == IonMixingKernel::Legacy && record.dry(x) && x[component] == 0.0
            && ((component == static_cast<std::size_t>(i) && (ion_free || x[j] > 0.0))
                || (component == static_cast<std::size_t>(j) && (ion_free || x[i] > 0.0)))) return true;
    }
    return false;
}

bool ionic_insertion_value(const Parameters& p, const std::vector<double>& x, std::size_t component, bool charged) {
    return (!charged && p.charge_number[component] != 0) || cation_mixing_insertion(p, x, component);
}

void validate_cation_mixing(const Parameters& p) {
    const auto size = p.cation_mixing.size();
    std::size_t triples = 0;
    for (const auto& record : p.cation_mixing) triples += record.triple_count();
    require(p.cation_pair_mixing.size() == size && p.cation_triple_mixing.size() == triples, "cation mixing record");
    std::set<std::pair<int,int>> pairs;
    require(all_finite(p.cation_pair_mixing) && all_finite(p.cation_triple_mixing), "cation mixing values");
    const auto valid = [&](int index) { return index >= 0 && static_cast<std::size_t>(index) < p.component_count(); };
    for (const auto& record : p.cation_mixing) {
        const auto [s, i, j, k] = record.participants;
        require(pairs.emplace(i,j).second, "duplicate cation mixing pair");
        require(valid(s) && valid(i) && valid(j), "cation mixing index");
        const long long zi = p.charge_number[i];
        require(i < j && zi * p.charge_number[j] > 0 && p.electrolyte_form.declared(),
                "cation mixing participants");
        if (record.kernel == IonMixingKernel::Legacy) {
            require(valid(k) && zi * p.charge_number[k] < 0 && record.counter_ions.empty()
                && record.form != ElectrostaticMixing::Local && record.contact == IonMixingContact::Unity
                && record.reference_density_kg_per_m3 == 0 && record.reference_packing_fraction == 0, "cation mixing participants");
        } else {
            require(k == -1 && (record.kernel == IonMixingKernel::L || record.kernel == IonMixingKernel::X)
                && (record.form == ElectrostaticMixing::None || record.form == ElectrostaticMixing::Local), "ion_mixing kernel");
            require(std::isfinite(record.reference_density_kg_per_m3) && record.reference_density_kg_per_m3 > 0,
                "ion_mixing reference density");
            require(record.contact == IonMixingContact::Unity ? record.reference_packing_fraction == 0
                : record.contact == IonMixingContact::Additive && record.kernel == IonMixingKernel::X
                    && record.reference_packing_fraction > 0 && record.reference_packing_fraction < policy::CLOSE_PACKING_FRACTION.value,
                "ion_mixing contact or reference packing");
            std::set<int> counters;
            for (int counter : record.counter_ions)
                require(valid(counter) && zi * p.charge_number[counter] < 0 && counters.insert(counter).second,
                    "ion_mixing counter-ion");
        }
        if (record.form == ElectrostaticMixing::LegacyCations)
            require(zi > 0 && record.additional_solvents.empty(), "cation mixing participants");
        std::set<int> solvents{s};
        for (int index : record.additional_solvents)
            require(valid(index) && solvents.insert(index).second, "ion_mixing solvent subset");
        for (int index : solvents)
            require(p.charge_number[index] == 0 && std::isfinite(p.molar_mass_kg_per_mol[index])
                    && p.molar_mass_kg_per_mol[index] > 0.0, "ion_mixing requires neutral solvents with positive mass");
        if (record.form == ElectrostaticMixing::Unsymmetrical) {
            const int law = record.slope_law;
            require(solvents.count(record.reference_solvent) && law >= 0
                    && static_cast<std::size_t>(law) < p.temperature_law_reference_k.size(),
                    "ion_mixing requires A_phi and its reference solvent");
            bool intercept = false;
            for (std::size_t n = 0; n < p.temperature_law_term_law.size(); ++n) {
                if (p.temperature_law_term_law[n] != law) continue;
                const int power = p.temperature_law_term_power[n];
                require(power >= 0 && power <= 3 && std::isfinite(p.temperature_law_coefficient[n]),
                        "ion_mixing A_phi polynomial");
                if (!power) {
                    require(!intercept && p.temperature_law_coefficient[n] > 0, "ion_mixing A_phi intercept");
                    intercept = true;
                }
            }
            require(intercept, "ion_mixing A_phi missing intercept");
        } else require(record.reference_solvent == -1 && record.slope_law == -1, "unconsumed ion_mixing A_phi");
    }
}
}  // namespace

// EqID: mean_segment_count
// EqID: molecular_segment_projection
void detail::admit_groups(Parameters& p) {
    const auto& g = *p.groups;
    const auto n = p.charge_number.size(), r = g.rows.size(), ns = p.site_count();
    const auto zero = [](const auto& values) {
        return std::all_of(values.begin(), values.end(), [](auto v) { return v == 0; });
    };
    require(!p.ideal_gas && n && r, "grouped PC-SAFT requires segment rows");
    require(p.molecular_ion.empty() || p.molecular_ion.size() == n, "charged_molecule_ion");
    for (std::size_t i = 0; i < p.molecular_ion.size(); ++i)
        require(!p.molecular_ion[i] || (p.molecular_ion[i] == 1 && p.charge_number[i]), "charged group molecular ion marker");
    require(zero(p.charge_number) || p.electrolyte_form.declared(), "charged groups require molecular screening");
    require(!msa_screening(p.electrolyte_form) || p.msa_diameter_angstrom.size() == n,
            "grouped MSA requires explicit molecular msa_diameter");
    require(p.cation_mixing.empty() && p.cation_pair_mixing.empty() && p.cation_triple_mixing.empty(), "grouped cation mixing");
    require(p.quadrupole_moment_debye_angstrom.empty() && p.quadrupole_count.empty()
        && !p.polar_family.is(PolarFamily::QuadrupoleQuadrupole) && !p.polar_family.is(PolarFamily::DipoleQuadrupole),
        "grouped quadrupole");
    require(p.site_pathway.empty() && p.site_correction.empty() && p.pathway_weight.empty(), "grouped pathway association");
    require(p.sigma_term_component.empty() && p.sigma_term_amplitude.empty(), "group sigma(T)");
    require(zero(p.k_ij) && zero(p.l_ij) && zero(p.k_ij_reciprocal_temperature_slope)
        && zero(p.k_ij_reference_temperature_k), "molecular pair corrections with groups");
    for (const auto& law : p.temperature_law_slot)
        require(law[0] > int(TemperatureLaw::Lij), "molecular pair law with groups");
    require(g.phi.empty() || (g.phi.size() == n && positive_vector(g.phi) && all_finite(g.phi)), "group phi");
    require(g.site_rows.size() == ns && p.association_active.size() == ns * ns, "group site rows");
    std::vector<bool> functional(r);
    for (std::size_t a = 0; a < ns; ++a) {
        const auto i = g.site_rows[a];
        require(i < r && g.rows[i].component == std::size_t(p.site_component[a]), "group site owner");
        functional[i] = true;
    }
    std::vector<double> segments(n), size(n), energy(n), dipole(n), carriers(n);
    std::vector<std::size_t> first(n, r), number(n), functions(n);
    for (std::size_t i = 0; i < r; ++i) {
        const auto& row = g.rows[i];
        const auto c = row.component;
        require(c < n && row.occurrences && std::isfinite(row.m) && std::isfinite(row.sigma) && row.sigma > 0
            && std::isfinite(row.epsilon) && row.epsilon >= 0 && std::isfinite(row.dipole) && row.dipole >= 0,
            "group segment row");
        if (functional[i] || row.dipole) {
            require(row.occurrences == 1 && !functions[c]++, "at most one polar or associating group occurrence");
            dipole[c] = row.dipole;
            carriers[c] = row.dipole > 0;
        }
        if (!number[c]++) first[c] = i;
        segments[c] += row.m;
        size[c] += row.m * row.sigma * row.sigma * row.sigma;
        energy[c] += row.m * row.epsilon;
    }
    for (std::size_t c = 0; c < n; ++c) {
        require(segments[c] > 0 && size[c] > 0 && energy[c] > 0 && std::isfinite(segments[c]), "group molecular totals");
        size[c] = number[c] == 1 ? g.rows[first[c]].sigma : std::cbrt(size[c] / segments[c]);
        energy[c] = number[c] == 1 ? g.rows[first[c]].epsilon : energy[c] / segments[c];
        require(std::isfinite(size[c]) && std::isfinite(energy[c]) && size[c] > 0 && energy[c] > 0, "group molecular projection");
    }
    std::set<std::pair<std::size_t, std::size_t>> bonds;
    for (const auto& [a, b, value] : g.bonds)
        require(a <= b && b < r && g.rows[a].component == g.rows[b].component && bonds.emplace(a, b).second
            && std::isfinite(value) && value >= 0, "group bond topology or count");
    for (const auto& [indices, pair] : g.pairs) {
        const auto [a, b] = indices;
        require(a < b && b < r && g.rows[a].component != g.rows[b].component, "group pair must join unlike components");
        require(!dispersion_excluded(p, g.rows[a].component, g.rows[b].component), "excluded group pair");
        require(std::isfinite(pair.k) && std::isfinite(pair.l) && pair.l < 1.0, "group k_ij or l_ij");
    }
    for (std::size_t i = 0; i < r; ++i)
        for (std::size_t j = i + 1; j < r; ++j)
            require(g.rows[i].component == g.rows[j].component || dispersion_excluded(p, g.rows[i].component, g.rows[j].component)
                    || g.pairs.count({i, j}), "missing unlike group pair");
    if (p.association_volume_scale == AssociationVolumeScale::DiameterCubed)
        for (std::size_t a = 0; a < ns; ++a)
            for (std::size_t b = 0; b < ns; ++b)
                require(!association_uses_size_mixing(p.association_active[a * ns + b])
                    || g.pair(g.site_rows[a], g.site_rows[b]).l == 0.0, "diameter-cubed requires zero group l_ij");
    const auto project = [](auto& field, auto& derived) {
        require(field.empty() || field == derived, "conflicting group-derived molecular parameter");
        if (field.empty()) field = std::move(derived);
    };
    project(p.segment_count, segments);
    project(p.sigma_constant, size);
    project(p.dispersion_energy_over_k, energy);
    if (!zero(dipole) || p.polar_family.is(PolarFamily::DipoleDipole)) {
        require(!p.polar_family.is(PolarFamily::None), "group dipole requires dipole-dipole");
        project(p.dipole_moment_debye, dipole);
        project(p.dipole_count, carriers);
    } else require(p.dipole_moment_debye.empty() && p.dipole_count.empty(), "unconsumed molecular dipole with groups");
}

// EqID: localized_charge_balance
void detail::admit_charge_graph(const Parameters& p) {
    const auto& g = *p.charge_graph;
    require(!p.ideal_gas && !g.chains.empty(), "charge graph requires PC-SAFT and nonempty chains");
    require(g.energy == ChargeGraph::Energy::FormFactorOnly || p.charged_chain(), "unsupported charge graph energy");
    const auto n = p.charge_number.size();
    require(p.segment_count.size() == n, "charge graph component count");
    const auto exact = [](double value) {
        return std::abs(value) <= (1LL << std::numeric_limits<double>::digits) && std::trunc(value) == value;
    };
    using Pair = std::pair<std::size_t, std::size_t>;
    std::map<Pair, double> capacity;
    if (p.groups) {
        for (const auto& [a, b, count] : p.groups->bonds) capacity[{a, b}] = count;
    } else {
        for (std::size_t i = 0; i < n; ++i) capacity[{i, i}] = p.segment_count[i] - 1;
    }
    std::map<Pair, long double> allocated;
    std::set<std::size_t> seen;
    for (const auto& chain : g.chains) {
        const auto i = chain.component;
        require(i < n && seen.insert(i).second, "duplicate or invalid charge graph component");
        require(exact(chain.denominator) && chain.denominator > 0, "charge_denominator must be a positive exact integer");
        require(chain.centers.size() == chain.links.size() + 1, "charge graph requires N-1 consecutive links");
        long long sum = 0;
        for (const auto& center : chain.centers) {
            require(p.groups ? center.row < p.groups->rows.size() && p.groups->rows[center.row].component == i
                             : center.row == i, "charge center row owner");
            require(exact(center.numerator), "charge_numerator must be an exact integer");
            // Each addend and the previous prefix are bounded by 2^53, so addition fits int64.
            sum += static_cast<long long>(center.numerator);
            const auto limit = 1LL << std::numeric_limits<double>::digits;
            require(sum >= -limit && sum <= limit, "charge graph prefix overflow");
            if (center.gaussian_width)
                require(std::isfinite(*center.gaussian_width) && *center.gaussian_width > 0, "gaussian width");
        }
        const auto denominator = static_cast<long long>(chain.denominator);
        require(sum % denominator == 0 && sum / denominator == p.charge_number[i], "charge graph molecular charge mismatch");
        for (std::size_t j = 0; j < chain.links.size(); ++j) {
            const auto& link = chain.links[j];
            require(std::isfinite(link.length) && link.length > 0, "charge graph link length");
            if (!link.charged_bond) continue;
            const auto& [a, b, count] = *link.charged_bond;
            const Pair key = std::minmax(a, b);
            require(key == Pair(std::minmax(chain.centers[j].row, chain.centers[j + 1].row)) && capacity.count(key),
                    "charged bond packing rows");
            require(std::isfinite(count) && count > 0 && (allocated[key] += count) <= capacity.at(key),
                    "charged bond count exceeds packing capacity");
        }
    }
}

HelmholtzModel::HelmholtzModel(Parameters parameters, std::vector<ActiveParameter> active,
    std::optional<ThermochemistryRecord> thermochemistry, policy::SolverOptions options)
    : solver_options_(options.resolved({})), parameters_(std::move(parameters)), active_(std::move(active)),
      thermal_record_(std::make_shared<const std::optional<ThermochemistryRecord>>(std::move(thermochemistry))) {
    if (parameters_.groups) detail::admit_groups(parameters_);
    if (parameters_.charge_graph) detail::admit_charge_graph(parameters_);
    const auto& p = parameters_;
    const auto nc = p.component_count(), ns = p.site_count(), pairs = nc * nc, edges = ns * ns;
    require(nc > 0, p.ideal_gas ? "ideal-gas molar masses" : "segment_count");
    require(p.charge_number.size() == nc, p.ideal_gas ? "ideal-gas neutral species" : "charge_number");
    const bool ions = std::any_of(p.charge_number.begin(), p.charge_number.end(), [](int z) { return z != 0; });
    if (this->thermochemistry()) validate_thermochemistry(*this->thermochemistry(), nc);
    if (p.ideal_gas) {
        require(positive_vector(p.molar_mass_kg_per_mol), "ideal-gas molar masses");
        require(!ions, "ideal-gas neutral species");
        require((!p.polar_family.declared() || p.polar_family.is(PolarFamily::None))
            && p.dipole_chain_policy == DipoleChainPolicy::CapMixedAtTwo && p.dipole_count.empty() && p.quadrupole_count.empty()
            && p.dipole_moment_debye.empty() && p.quadrupole_moment_debye_angstrom.empty()
            && p.k_ij_qq.empty() && p.k_ij_mu_q.empty() && p.k_ij_qq_declared.empty() && p.k_ij_mu_q_declared.empty(),
            "ideal-gas unconsumed polar inputs");
        require(active_.empty() && p.segment_count.empty() && p.sigma_constant.empty() && p.dispersion_energy_over_k.empty()
            && p.msa_diameter_angstrom.empty() && p.contact_distance_angstrom.empty() && ns == 0 && !p.electrolyte_form.declared() && !p.permittivity_form.declared(),
            "ideal-gas unconsumed residual inputs");
        return;
    }
    using Values = std::vector<double>;
    struct Field { const Values& values; const char* name; bool finite = true; };
    const auto check = [](std::size_t size, std::initializer_list<Field> fields) {
        for (const auto& [values, name, finite] : fields)
            require(values.size() == size && (!finite || all_finite(values)), name);
    };
    check(nc, {{p.sigma_constant, "sigma_constant", false}, {p.dispersion_energy_over_k, "dispersion_energy_over_k", false},
        {p.molar_mass_kg_per_mol, "molar_mass"}, {p.relative_permittivity, "relative_permittivity"},
        {p.packing_diameter_angstrom, "packing_diameter", false}, {p.debye_huckel_diameter_angstrom, "debye_huckel_diameter", false},
        {p.born_diameter_angstrom, "born_diameter", false}, {p.solvation_factor, "solvation_factor", false},
        {p.permittivity_reference_temperature_k, "permittivity_reference_temperature"}, {p.ion_suppression_coefficient, "ion_suppression_coefficient"},
        {p.dielectric_volume_m3_per_mol, "dielectric_volume"}, {p.dielectric_temperature_k, "dielectric_temperature"},
        {p.dipole_scaling_debye2, "dipole_scaling"}, {p.polarizability_scaling_angstrom3, "polarizability_scaling"},
        {p.correlation_integral_parameter, "correlation_integral"}});
    check(pairs, {{p.k_ij, "k_ij"}, {p.k_ij_reciprocal_temperature_slope, "k_ij_temperature_slope"},
        {p.k_ij_reference_temperature_k, "k_ij_reference_temperature"}, {p.l_ij, "l_ij"}});
    check(edges, {{p.association_energy_over_k, "association_energy_over_k"}, {p.association_volume, "association_volume"}});
    const bool dd = !p.dipole_moment_debye.empty(), qq = !p.quadrupole_moment_debye_angstrom.empty();
    const bool combined = p.polar_family.is(PolarFamily::DipoleQuadrupole);
    require(combined == (dd && qq), "combined polar family requires both moment declarations");
    require(!combined || !ions, "dipole-quadrupole requires neutral components");
    if (p.polar_family.declared() && !combined)
        require(p.polar_family.is(dd ? PolarFamily::DipoleDipole : qq ? PolarFamily::QuadrupoleQuadrupole : PolarFamily::None),
            "polar family and moment declarations disagree");
    const auto polar = [&](const Values& moment, const Values& count) {
        if (moment.empty() && count.empty()) return;
        check(nc, {{moment, "polar moment"}, {count, "polar count"}});
        for (std::size_t i = 0; i < nc; ++i)
            require(moment[i] >= 0 && count[i] >= 0, "negative polar moment or count");
    };
    polar(p.dipole_moment_debye, p.dipole_count);
    polar(p.quadrupole_moment_debye_angstrom, p.quadrupole_count);
    const auto dipole = [&](auto i) { return dd && p.dipole_count[i] && p.dipole_moment_debye[i]; };
    const auto quadrupole = [&](auto i) { return qq && p.quadrupole_count[i] && p.quadrupole_moment_debye_angstrom[i]; };
    if (p.dipole_chain_policy != DipoleChainPolicy::CapMixedAtTwo) {
        require(dd && p.dipole_chain_policy == DipoleChainPolicy::RequireAtMostTwo, "dipole chain policy");
        for (std::size_t i = 0; i < nc; ++i)
            require(!dipole(i) || p.segment_count[i] <= DIPOLE_CHAIN_CAP, "dipole requires segment count at most two");
    }
    const auto polar_pairs = [&](const Values& values, const std::vector<int>& declared, bool cross) {
        if (values.empty() && declared.empty()) return;
        const char* name = cross ? "k_ij_mu_q" : "k_ij_qq";
        check(pairs, {{values, name}});
        require(declared.size() == pairs && symmetric(declared, nc) && symmetric(values, nc), name);
        for (std::size_t slot = 0; slot < pairs; ++slot) {
            if (!declared[slot]) {
                require(values[slot] == 0.0, name);
                continue;
            }
            const auto i = slot / nc, j = slot % nc;
            require(declared[slot] == 1 && i != j && (cross
                ? combined && ((dipole(i) && quadrupole(j)) || (dipole(j) && quadrupole(i)))
                : quadrupole(i) && quadrupole(j)), name);
        }
    };
    polar_pairs(p.k_ij_qq, p.k_ij_qq_declared, false);
    polar_pairs(p.k_ij_mu_q, p.k_ij_mu_q_declared, true);
    check(p.sigma_term_component.size(), {{p.sigma_term_amplitude, "sigma_amplitude"}, {p.sigma_term_exponent, "sigma_exponent"}});
    check(p.permittivity_term_component.size(), {{p.permittivity_term_coefficient, "permittivity_coefficient"}});
    check(p.temperature_law_term_law.size(), {{p.temperature_law_coefficient, "temperature_law_coefficient"}});
    require(p.molecular_ion.empty() || p.molecular_ion.size() == nc, "charged_molecule_ion");
    require(p.association_active.size() == edges, "association_active");
    require(symmetric(p.association_active, ns), "association_active symmetry");
    require(p.site_multiplicity.size() == ns, "site_multiplicity");
    for (int count : p.site_multiplicity) require(count > 0, "site_multiplicity must be positive");
    require(p.permittivity_term_power.size() == p.permittivity_term_component.size(), "permittivity_power");
    require(p.temperature_law_term_power.size() == p.temperature_law_coefficient.size(), "temperature_law_coefficient");
    validate_cation_mixing(p);
    require(positive_vector(p.segment_count), "segment_count");
    require(positive_vector(p.sigma_constant), "sigma_constant");
    for (double value : p.dispersion_energy_over_k)
        require(std::isfinite(value) && value >= 0.0, "dispersion_energy_over_k");
    const auto valid_component = [nc](const auto& indices, const char* name) {
        for (int i : indices) require(i >= 0 && static_cast<std::size_t>(i) < nc, name);
    };
    valid_component(p.site_component, "site_component");
    valid_component(p.sigma_term_component, "sigma_term_component");
    valid_component(p.permittivity_term_component, "permittivity_term_component");
    auto l_ij = p.l_ij;
    for (const auto& [target, slot, law] : p.temperature_law_slot)
        if (target == static_cast<int>(TemperatureLaw::Lij))
            l_ij.at(slot) = l_ij.at(slot % nc * nc + slot / nc) = 0.0;
    for (std::size_t i = 0; i < pairs; ++i) if (l_ij[i] >= 1.0)
        throw std::invalid_argument("invalid l_ij for pair " + std::to_string(i / nc) + "/" + std::to_string(i % nc));
    require(symmetric(p.k_ij, nc), "k_ij symmetry");
    require(symmetric(p.l_ij, nc), "l_ij symmetry");
    require(symmetric(p.association_energy_over_k, ns), "association_energy_over_k symmetry");
    require(symmetric(p.association_volume, ns), "association_volume symmetry");
    const auto& contacts = p.contact_distance_angstrom;
    if (!contacts.empty()) {
        check(edges, {{contacts, "contact_distance"}});
        require(symmetric(contacts, ns), "contact_distance symmetry");
        require(p.site_pathway.empty() || p.site_pathway.size() == ns, "site_pathway");
        for (const auto& [target, slot, law] : p.temperature_law_slot)
            if (target == int(TemperatureLaw::AssociationEnergyOverK) || target == int(TemperatureLaw::AssociationVolume))
                require(p.association_active.at(slot) != ASSOCIATION_ION_PAIR_EDGE, "unconsumed law on ion-pair edge");
        for (const auto& rule : p.association_thermal_rule)
            require(p.association_active.at(rule.edge) != ASSOCIATION_ION_PAIR_EDGE, "combining rule on ion-pair edge");
    }
    for (std::size_t i = 0; i < edges; ++i) {
        require(p.association_active[i] >= 0 && p.association_active[i] <= ASSOCIATION_ION_PAIR_EDGE, "association_active");
        if (p.association_active[i] == ASSOCIATION_ION_PAIR_EDGE) {
            const auto a = i / ns, b = i % ns;
            const long long z = p.charge_number[p.site_component[a]];
            require(z * p.charge_number[p.site_component[b]] < 0, "ion-pair requires opposite-sign ions");
            require(!contacts.empty() && contacts[i] > 0.0, "ion-pair requires positive contact_distance");
            require(p.site_pathway.empty() || p.site_pathway[a] == p.site_pathway[b], "ion-pair crosses pathway blocks");
            require(p.association_volume[i] == 0 && p.association_energy_over_k[i] == 0,
                "unconsumed energy or volume on ion-pair edge");
            continue;
        }
        require(contacts.empty() || contacts[i] == 0.0, "contact_distance requires an ion-pair edge");
        if (!p.association_active[i]) continue;
        require(p.association_energy_over_k[i] >= 0.0, "association_energy_over_k");
        require(p.association_volume[i] >= 0.0, "association_volume");
    }
    const bool born = born_charging(p.electrolyte_form), msa = msa_screening(p.electrolyte_form);
    detail::validate_bimsa(p);
    const auto& msa_diameter = p.msa_diameter_angstrom;
    if (!msa_diameter.empty()) {
        require(msa && ions, "unconsumed msa_diameter");
        check(nc, {{msa_diameter, "msa_diameter"}});
    }
    for (std::size_t i = 0; i < nc; ++i) {
        if (!msa_diameter.empty())
            require(p.charge_number[i] ? msa_diameter[i] > 0.0 : msa_diameter[i] == 0.0, "msa_diameter");
        const auto mass = p.molar_mass_kg_per_mol[i];
        require(mass >= 0.0 && (p.charge_number[i] || mass > 0.0), "molar_mass");
        if (!p.charge_number[i]) continue;
        require(molecular_ion(p, i) || p.packing_diameter_angstrom[i] > 0.0, "packing_diameter");
        require(msa || p.debye_huckel_diameter_angstrom[i] > 0.0, "debye_huckel_diameter");
        require(!born || p.born_diameter_angstrom[i] > 0.0, "born_diameter");
    }
    const bool local = local_field_permittivity(p.permittivity_form);
    require((p.born_work_form != BornWorkForm::Legacy) == (local && born), "born_work_form");
    if (local) {
        require(p.local_field_orientation_law.size() == nc && p.local_field_order.size() == nc, "local_field_orientation_law");
        auto order = p.local_field_order;
        std::sort(order.begin(), order.end());
        check(nc, {{p.local_field_dipole, "local_field_dipole"}, {p.local_field_polarizability, "local_field_polarizability"},
            {p.local_field_reducing_volume, "local_field_reducing_volume"}, {p.local_field_b, "local_field_b"},
            {p.local_field_d, "local_field_d"}, {p.local_field_e, "local_field_e"},
            {p.local_field_reference_temperature, "local_field_reference_temperature"}});
        check(pairs, {{p.local_field_cross_even, "local_field_cross_even"}, {p.local_field_cross_odd, "local_field_cross_odd"},
            {p.local_field_suppression_volume, "local_field_suppression_volume"},
            {p.born_shell_loading_volume, "born_shell_loading_volume"}, {p.born_shell_thickness, "born_shell_thickness"}});
        const bool shell = p.born_work_form == BornWorkForm::C1Shell;
        const bool common = p.local_field_reduction == LocalFieldReduction::CommonReducedDensity;
        require(common || p.local_field_reduction == LocalFieldReduction::PartialDensity, "local_field_reduction");
        require(!born || shell || p.born_work_form == BornWorkForm::DirectGasSafe, "born_work_form");
        require(shell ? p.born_shell_dielectric_fraction >= 0 && p.born_shell_dielectric_fraction <= 1 :
            p.born_shell_dielectric_fraction == 0, "born_shell_dielectric_fraction");
        require(p.permittivity_term_component.empty() && p.permittivity_solvent.empty(), "unconsumed legacy dielectric law");
        require(symmetric(p.local_field_cross_even, nc) && symmetric(p.local_field_suppression_volume, nc) &&
            symmetric(p.born_shell_loading_volume, nc) && symmetric(p.born_shell_thickness, nc), "local-field pair symmetry");
        require(p.born_c_shell == 0 && p.born_c_dielectric == 0 && p.ionic_region_relative_permittivity == 0 &&
            p.born_solvation_membership.empty(), "unconsumed legacy Born inputs");
        for (std::size_t i = 0; i < nc; ++i) {
            require(order[i] == i && p.local_field_polarizability[i] >= 0 && p.solvation_factor[i] == 0, "local-field component");
            const auto law = p.local_field_orientation_law[i];
            require(p.relative_permittivity[i] == 0 && p.ion_suppression_coefficient[i] == 0 &&
                p.dielectric_volume_m3_per_mol[i] == 0 && p.dielectric_temperature_k[i] == 0, "unconsumed legacy permittivity");
            require(law == OrientationLaw::None || law == OrientationLaw::IapwsR897 ||
                law == OrientationLaw::LogReducedDensity, "local_field_orientation_law");
            require(law == OrientationLaw::None ? p.local_field_dipole[i] == 0 :
                !p.charge_number[i] && p.local_field_dipole[i] > 0, "local_field_dipole");
            const bool generic = law == OrientationLaw::LogReducedDensity;
            require((generic || (!p.charge_number[i] && common)) ? p.local_field_reducing_volume[i] > 0 :
                p.local_field_reducing_volume[i] == 0, "local_field_reducing_volume");
            require(generic ? p.local_field_reference_temperature[i] > 0 :
                p.local_field_reference_temperature[i] == 0 && p.local_field_b[i] == 0 &&
                p.local_field_d[i] == 0 && p.local_field_e[i] == 0, "local_field_reference_temperature");
            for (std::size_t j = 0; j < nc; ++j) {
                const auto slot = i * nc + j;
                const bool salt = bool(p.charge_number[i]) != bool(p.charge_number[j]);
                if (!shell || !salt)
                    require(p.born_shell_loading_volume[slot] == 0 && p.born_shell_thickness[slot] == 0, "unconsumed Born shell");
                if (!local_field_ion_suppression(p.permittivity_form) || !salt ||
                    p.local_field_orientation_law[p.charge_number[i] ? j : i] == OrientationLaw::None)
                    require(p.local_field_suppression_volume[slot] == 0, "unconsumed local_field_suppression_volume");
                if (!common || i == j || p.charge_number[i] || p.charge_number[j])
                    require(p.local_field_cross_even[slot] == 0 && p.local_field_cross_odd[slot] == 0, "unconsumed local_field_cross");
                require(p.local_field_cross_odd[slot] == -p.local_field_cross_odd[j * nc + i], "local_field_cross_odd");
                require(p.local_field_suppression_volume[slot] >= 0 && p.born_shell_loading_volume[slot] >= 0 &&
                    p.born_shell_thickness[slot] >= 0, "negative local-field pair coefficient");
            }
        }
    }
    require(std::isfinite(p.ionic_region_relative_permittivity) &&
        (!born || p.born_work_form != BornWorkForm::Legacy || p.ionic_region_relative_permittivity > 0.0),
        "ionic_region_relative_permittivity");
    require(std::isfinite(p.born_c_shell), "born_c_shell");
    require(std::isfinite(p.born_c_dielectric), "born_c_dielectric");
    if (solvent_weighted_permittivity(p.permittivity_form)) {
        require(p.permittivity_solvent.size() == nc, "permittivity solvent size");
        require(std::count(p.permittivity_solvent.begin(), p.permittivity_solvent.end(), 1) > 0, "permittivity solvent set");
        const auto& volumes = p.solvent_molar_volume_m3_per_mol;
        const bool weighted = volume_weighted_permittivity(p.permittivity_form);
        if (weighted) require(volumes.size() == nc && all_finite(volumes) && p.permittivity_solvent_normalized, "permittivity solvent volumes");
        for (std::size_t i = 0; i < nc; ++i) {
            const auto member = p.permittivity_solvent[i];
            require(member == 0 || member == 1, "permittivity solvent membership");
            require(!member || (p.charge_number[i] == 0 && (p.relative_permittivity[i] > 0.0
                || std::find(p.permittivity_term_component.begin(), p.permittivity_term_component.end(), i) != p.permittivity_term_component.end())), "permittivity neutral solvent");
            if (weighted) require(member ? volumes[i] > 0.0 : volumes[i] == 0.0, "permittivity solvent volume");
        }
    }
    const auto& suppression = p.ion_solvent_suppression_coefficient;
    if (p.permittivity_form.is(PermittivityForm::SolventVolumeWeightingIonSuppression)) {
        check(pairs, {{suppression, "ion_solvent_suppression_coefficient"}});
        require(symmetric(suppression, nc), "ion_solvent_suppression_coefficient symmetry");
        for (std::size_t i = 0; i < nc; ++i)
            for (std::size_t j = 0; j < nc; ++j)
                require(suppression[i * nc + j] == 0.0
                    || (p.charge_number[i] && p.permittivity_solvent[j])
                    || (p.charge_number[j] && p.permittivity_solvent[i]), "unconsumed ion_solvent_suppression_coefficient");
    } else require(suppression.empty(), "unconsumed ion_solvent_suppression_coefficient");
    require(!p.permittivity_form.declared() || ion_only_permittivity(p.permittivity_form)
        || std::count(p.charge_number.begin(), p.charge_number.end(), 0), "dielectric solvent");
    require(ions == p.ionic_dispersion.declared(), "ionic_dispersion");
    require(ions == p.electrolyte_form.declared(), "electrolyte_form");
    require((ions || local) == p.permittivity_form.declared(), "permittivity_form");
    std::set<std::pair<ParameterFamily, std::size_t>> used;
    for (const auto& item : active_) {
        validate_parameter_coordinate(*this, item.family, item.indices, true);
        for (auto i : item.indices) require(used.emplace(item.family, i).second, "active_parameter duplicate");
    }
    association_plan_ = classify_association(p, [&](std::size_t edge) {
        return used.count({ParameterFamily::AssociationEnergyOverK, edge}) || used.count({ParameterFamily::AssociationVolume, edge})
            || used.count({ParameterFamily::ContactDistance, edge});
    });
}

template <std::size_t Order = 2, typename Fixed, typename ParameterSet>
static Taylor<Order, Fixed> virial_energy(const ParameterSet& parameters, const Fixed& temperature,
    const std::vector<Fixed>& composition, Taylor<Order, Fixed>* operands = nullptr) {
    using Series = Taylor<Order, Fixed>;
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
    if constexpr (!std::is_arithmetic_v<Fixed>) {
        if (operands) for (const auto* term : {&terms.hard_chain, &terms.dispersion, &terms.association, &terms.dipolar})
            for (std::size_t i = 1; i <= Order; ++i)
                for (std::size_t j = 0; j < temperature.c.size(); ++j)
                    operands->c[i].c[j] += std::abs(term->c[i].c[j]);
    }
    return terms.hard_chain + terms.dispersion + terms.association + terms.dipolar;
}

// EqID: neutral_virial_coefficients
VirialCoefficientActions HelmholtzModel::virial_coefficient_actions(double temperature, const std::vector<double>& composition,
    double temperature_direction, const std::vector<double>& composition_direction) const {
    core::Scope scope("virial_coefficient_actions");
    const auto values = virial_coefficients(temperature, composition);
    VirialCoefficientActions result{values.second, values.third};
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

// A first insertion activates only terms with one absent factor.
static std::string polar_corner(const Parameters& p, std::size_t i, const std::vector<double>& x,
    const std::vector<double>& insertion = {}) {
    const auto present = [&](auto j) { return x[j] || (!insertion.empty() && insertion[j]); };
    const auto d = [&](auto j) { return present(j) && !p.dipole_count.empty() && p.dipole_count[j] && p.dipole_moment_debye[j]; };
    const auto q = [&](auto j) { return present(j) && !p.quadrupole_count.empty() && p.quadrupole_count[j] && p.quadrupole_moment_debye_angstrom[j]; };
    const auto& m = p.segment_count;
    if (p.polar_family.is(PolarFamily::DipoleQuadrupole) && m[i] == DIPOLE_CHAIN_CAP)
        for (std::size_t j = 0; j < m.size(); ++j)
            if ((x[i] || x[j]) && ((d(i) && q(j)) || (q(i) && d(j)))) return "DQ chain cap at carrier " + std::to_string(i) + " m=2";
    if (!d(i)) return {};
    for (std::size_t j = 0; j < m.size(); ++j) if (d(j) && (x[i] || x[j])) {
        const auto pair = m[i] * m[j];
        if (pair == DIPOLE_PAIR_CAP) return "DD chain cap at pair (" + std::to_string(i) + "," + std::to_string(j) + ") m=2";
        for (std::size_t k = 0; k < m.size(); ++k)
            if (d(k) && (x[k] || (x[i] && x[j])) && pair * m[k] == DIPOLE_TRIPLET_CAP)
                return "DD chain cap at triplet (" + std::to_string(i) + "," + std::to_string(j) + "," + std::to_string(k) + ") m=2";
    }
    return {};
}

static void require_smooth_column(const Parameters& p, const ActiveParameter& parameter,
    const std::vector<double>& x, const std::vector<double>& insertion = {}) {
    if (parameter.family != ParameterFamily::SegmentCount || p.dipole_count.empty()) return;
    const auto cause = polar_corner(p, parameter.indices.front(), x, insertion);
    if (!cause.empty()) throw std::invalid_argument("nonsmooth active segment count: " + cause);
}

static bool insertion_corner(const Parameters& p, const ActiveParameter& parameter,
    const std::vector<double>& x, std::size_t i) {
    return !x[i] && parameter.family == ParameterFamily::SegmentCount && !p.dipole_count.empty()
        && !polar_corner(p, parameter.indices.front(), x, insertion_mask(x.size(), {i})).empty();
}

// EqID: neutral_virial_coefficients
static VirialParameterStatus virial_parameter_status(const Parameters& p, const ActiveParameter& parameter,
    double temperature, const std::vector<double>& x, const std::vector<double>& insertion = {}) {
    const auto present = [&](auto j) { return x[j] || (!insertion.empty() && insertion[j]); };
    using Status = VirialParameterStatus;
    const auto i = parameter.indices.front();
    if (parameter.family == ParameterFamily::PathwayWeight && i == 1 && x[p.pathway_loading[1]] == 0.0)
        return Status::UndefinedLoading;
    const auto dipole = [&](auto j) {
        return !p.dipole_moment_debye.empty() && p.dipole_moment_debye[j] && p.dipole_count[j] && present(j);
    };
    const auto quadrupole = [&](auto j) {
        return !p.quadrupole_moment_debye_angstrom.empty() && p.quadrupole_moment_debye_angstrom[j]
            && p.quadrupole_count[j] && present(j);
    };
    if (parameter.family == ParameterFamily::SegmentCount && !polar_corner(p, i, x, insertion).empty())
        return Status::DipolarChainCap;
    if (parameter.family == ParameterFamily::DispersionEnergyOverK && present(i) && p.dispersion_energy_over_k[i] == 0.0) {
        const auto laws = temperature_law_values(temperature, p);
        const auto weights = p.pathway_weight.empty() ? std::array<double, 2>{} : pathway_weights(temperature, x, p);
        for (std::size_t j = 0; j < x.size(); ++j)
            if (present(j) && p.dispersion_energy_over_k[j] > 0.0 && ((dipole(i) && dipole(j))
                || (quadrupole(i) && quadrupole(j)) || (dipole(i) && quadrupole(j)) || (quadrupole(i) && dipole(j))
                || (!dispersion_excluded(p, i, j) && dispersion_correction(temperature, p, laws, weights, i, j) != 1.0)))
                return Status::UnlikeEnergyRoot;
    }
    return Status::Available;
}

void HelmholtzModel::validate_virial_inputs(double temperature, const std::vector<double>& composition) const {
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    validate_composition(composition);
    if (std::any_of(parameters_.charge_number.begin(), parameters_.charge_number.end(), [](int z) { return z != 0; }))
        throw std::invalid_argument("virial coefficients require a neutral model: charged declaration is nonanalytic at zero density");
}

VirialCoefficients HelmholtzModel::virial_coefficients(double temperature, const std::vector<double>& composition,
    bool fourth, bool parameter_columns) const {
    core::Scope scope("virial_coefficients");
    validate_virial_inputs(temperature, composition);
    VirialCoefficients result;
    const auto read = [&](const auto& energy) {
        result.second = energy.c[1];
        result.third = 2.0 * energy.c[2];
        if (!std::isfinite(result.second)) throw std::runtime_error("nonfinite second virial coefficient");
        if (!std::isfinite(result.third)) throw std::runtime_error("nonfinite third virial coefficient");
    };
    if (fourth) {
        const auto energy = virial_energy<3>(parameters_, temperature, composition);
        read(energy);
        result.fourth = 3.0 * energy.c[3];
        if (!std::isfinite(*result.fourth)) throw std::runtime_error("nonfinite fourth virial coefficient");
    } else read(virial_energy(parameters_, temperature, composition));
    if (!parameter_columns || active_.empty()) return result;
    using Fixed = Taylor<1>;
    using Status = VirialParameterStatus;
    const std::vector<Fixed> x(composition.begin(), composition.end());
    const auto values = active_parameter_values();
    std::vector<Fixed> theta(values.begin(), values.end());
    for (std::size_t i = 0; i < active_.size(); ++i) {
        auto& column = result.parameter_columns.emplace_back();
        column.status = virial_parameter_status(parameters_, active_[i], temperature, composition);
        if (column.status != Status::Available) continue;
        theta[i].c[1] = 1.0;
        const auto dual = virial_energy(detail::make_tape_parameters(parameters_, active_, theta), Fixed(temperature), x);
        theta[i].c[1] = 0.0;
        const double second = dual.c[1].c[1], third = 2.0 * dual.c[2].c[1];
        if (!std::isfinite(second) || !std::isfinite(third)) column.status = Status::Nonfinite;
        else {
            column.second = second;
            column.third = third;
        }
    }
    return result;
}

// EqID: charge_form_factor_mixture
ChargeFormFactor HelmholtzModel::charge_form_factor(double k, double rho, const std::vector<double>& x, int order) const {
    core::Scope scope("charge_form_factor");
    validate_composition(x);
    require(std::isfinite(k) && std::isfinite(rho) && rho >= 0, "charge form factor wave number or density");
    require(order >= 0 && order <= 3, "charge form factor order must be 0 through 3");
    using detail::AD;
    std::vector<AD> wave{k}, omega(x.size());
    CppAD::Independent(wave);
    detail::RecordingOwner recording;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double z = parameters_.charge_number[i];
        omega[i] = z * z;
    }
    if (parameters_.charge_graph)
        for (const auto& chain : parameters_.charge_graph->chains)
            omega[chain.component] = chain_form_factor(chain, wave.front());
    AD sum(0);
    for (std::size_t i = 0; i < x.size(); ++i) sum += x[i] * omega[i];
    omega.push_back((rho * NUMBER_DENSITY_PER_ANGSTROM3) * sum);
    CppAD::ADFun<double> function;
    function.Dependent(wave, omega);
    recording.active = false;
    auto values = function.Forward(0, std::vector<double>{k});
    ChargeFormFactor out{{values.begin(), values.end() - 1}, values.back(), {}, {}};
    double factorial = 1;
    for (int j = 1; j <= order; ++j) {
        factorial *= j;
        auto derivative = function.Forward(j, std::vector<double>{j == 1 ? 1.0 : 0.0});
        for (auto& value : derivative) value *= factorial;
        out.Q_derivatives.push_back(derivative.back());
        derivative.pop_back();
        out.omega_derivatives.push_back(std::move(derivative));
    }
    return out;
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
        && parameters_.permittivity_solvent_normalized
        && detail::charged_support(amounts, parameters_)) {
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
    if (ideal && thermochemistry().has_value()) {
        for (const auto& intervals : thermochemistry()->component_intervals) {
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
    DerivativeOrder order, bool isothermal_hessian, bool retain_site_sensitivity, bool rank_only,
    const std::vector<std::size_t>* support
) const {
    require(order != DerivativeOrder::PressureSlope, "tape pressure slope is unavailable");
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    auto result = evaluate_point(workspace, temperature, volume, amounts, order, isothermal_hessian, retain_site_sensitivity, rank_only);
    using D = DerivativeOrder;
    if (order == D::Gradient || order == D::FixedParameterGradient || order == D::Hessian || order == D::FixedParameterHessian
        || order == D::StateHessian || order == D::FixedParameterStateHessian) {
        detail::require_charge_derivatives(parameters_, amounts,
            order == D::Gradient || order == D::FixedParameterGradient ? 1 : 2, support);
        // Both dense Hessian forms expose all mixed amount/parameter columns.
        if ((order == D::Hessian || order == D::StateHessian) && !parameters_.dipole_count.empty()
            && std::find(amounts.begin(), amounts.end(), 0.) != amounts.end()) {
            const std::vector<double> all_insertions(amounts.size(), 1.);
            for (const auto& parameter : active_) require_smooth_column(parameters_, parameter, amounts, all_insertions);
        }
        const auto& tape = *workspace.tape;
        if (!tape.unresolved_insertions.empty())
            throw core::FluidDomainError("unresolved DQ insertion for component " + std::to_string(tape.unresolved_insertions.front()));
        // The face expression supplies individual partials to state(), but no
        // gradient that can be contracted across different entering carriers.
        if (std::count_if(tape.polar_guards.begin(), tape.polar_guards.end(),
                [](const auto& g) { return g.entrant.has_value(); }) > 1)
            throw core::FluidDomainError("DQ support change: multiple entering carriers require individual insertions");
    }
    return result;
}

static std::string state_coordinates(double temperature, double density) {
    std::ostringstream out;
    out << std::setprecision(17) << "; T=" << temperature << "; molar_density=" << density;
    return out.str();
}

static bool phase_hessian_forward(detail::HelmholtzTape& tape, std::vector<double>& hessian,
    std::size_t width, const std::vector<std::size_t>& coordinates, const std::vector<double>& point,
    const std::vector<double>& weights, const Eigen::MatrixXd& tangent, std::vector<double>& seed, SweepCounters& work) {
    const auto n = coordinates.size(), lanes = n * (n + 1) / 2;
    seed.assign(point.size() * lanes, 0.0);
    const auto scale = [&](std::size_t i) { return coordinates[i] == 1 ? point[1] : 1.0; };
    const auto set = [&](std::size_t lane, std::size_t i) {
        seed[coordinates[i] * lanes + lane] = scale(i);
        for (std::size_t a = 0; a < tape.site_count; ++a)
            seed[(tape.regular_count + a) * lanes + lane] += tangent(a, i) * scale(i);
    };
    for (std::size_t i = 0; i < n; ++i) set(i, i);
    for (std::size_t i = 0, lane = n; i < n; ++i) for (std::size_t j = 0; j < i; ++j, ++lane) {
        set(lane, i);
        set(lane, j);
    }
    tape.function.Forward(1, lanes, seed);
    ++work.forward;
    std::fill(seed.begin(), seed.end(), 0.0);
    auto second = tape.function.Forward(2, lanes, seed);
    ++work.forward;
    for (std::size_t a = 1; a <= tape.site_count; ++a)
        for (std::size_t l = 0; l < lanes; ++l) second[l] += weights[a] * second[a * lanes + l];
    hessian.assign(width * width, 0.0);
    for (std::size_t i = 0, lane = n; i < n; ++i) {
        const auto row = coordinates[i];
        hessian[row * width + row] = 2 * second[i] / (scale(i) * scale(i));
        for (std::size_t j = 0; j < i; ++j, ++lane) {
            const auto col = coordinates[j];
            const double mixed = (second[lane] - second[i] - second[j]) / scale(j);
            // Use the reverse Hessian when polarization cannot resolve the entry (#360).
            const double roundoff = std::numeric_limits<double>::epsilon()
                * (std::abs(second[lane]) + std::abs(second[i]) + std::abs(second[j])) / scale(j);
            if (!(roundoff <= std::max(1e-12, 1e-10 * std::abs(mixed))) || !std::isfinite(mixed)) return false;
            hessian[row * width + col] = hessian[col * width + row] = mixed;
        }
    }
    return true;
}

HelmholtzDerivatives HelmholtzModel::evaluate_point(detail::HelmholtzWorkspace& workspace, double t, double v, const std::vector<double>& amounts,
    DerivativeOrder order, bool fast, bool retain_sites, bool rank_only) const {
    using D = DerivativeOrder;
    core::Scope scope("evaluate");
    core::CalculationWork::energy_evaluation();
    validate_point(t, v, amounts);
    const auto nc = amounts.size(), physical = nc + 2, width = physical + active_.size();
    const double total = composition_total(amounts, parameters_), rho = total / v;
    const bool defer = order == D::PhaseGradient || order == D::IsothermalPhaseGradient;
    const bool isothermal = order == D::IsothermalPhaseHessian || order == D::IsothermalPhaseGradient;
    const bool phase = defer || isothermal || order == D::PhaseHessian;
    const bool state = order == D::StateHessian || order == D::FixedParameterStateHessian;
    const bool gradient = order == D::Gradient || order == D::FixedParameterGradient;
    const bool fixed = phase || order == D::FixedParameterStateHessian || order == D::FixedParameterHessian || order == D::FixedParameterGradient;
    if (!fixed && order != D::Value)
        for (const auto& parameter : active_) require_smooth_column(parameters_, parameter, amounts);
    const bool stationary = parameters_.site_pathway.empty() && parameters_.site_correction.empty();
    auto& w = workspace.evaluation;
    auto& x = w.composition;
    auto& point = w.point;
    auto& weights = w.weights;
    auto& seed = w.direction;
    auto& site_weights = w.site_weights;
    x = amounts;
    for (auto& fraction : x) fraction /= total;
    const auto prepared = prepare(*this, t, rho, x, w);
    auto out = HelmholtzDerivatives{};
    auto& sites = out.site_fractions;
    sites = prepared.sites;
    const auto count = sites.size();
    const auto signature = predicate_signature(t, x);
    point = action_point(*this, t, v, amounts, fixed, std::move(point));
    const auto regular = point.size();
    ensure_tape(workspace, point, sites, signature, {}, 0.0, true);
    point.insert(point.end(), sites.begin(), sites.end());
    auto& tape = *workspace.tape;
    tape.site_values = sites;
    out.value = tape.forward_zero(point, &workspace.counters.forward)[0];
    out.first_numerical_failure = prepared.diagnostics.first_numerical_failure;
    if (prepared.convergence.rank) out.rank_records.push_back(*prepared.convergence.rank);
    if (!std::isfinite(out.value)) throw std::runtime_error("nonfinite residual Helmholtz value" + state_coordinates(t, rho));
    if (order == D::Value) return out;

    auto& jacobian = w.derivative;
    properties::site_factorization(jacobian, sites, x, parameters_, rho * NUMBER_DENSITY_PER_ANGSTROM3,
        w.association.delta, nullptr, &w.association);
    auto& columns = w.coordinates;
    columns.clear();
    for (std::size_t i = 0; i < regular; ++i)
        if (!phase || i == 1 || (i == 0 ? !isothermal : amounts[i - 2] > 0.0)) columns.push_back(i);
    const bool narrow = fast && isothermal && stationary && active_.empty() && !parameters_.ideal_gas
        && parameters_.dipole_moment_debye.empty() && parameters_.quadrupole_moment_debye_angstrom.empty();
    const bool direct = narrow && nc == 2 && (count == 2 || count == 4) && amounts[0] > 0.0 && amounts[1] > 0.0
        && std::all_of(parameters_.charge_number.begin(), parameters_.charge_number.end(), [](int z) { return z == 0; });
    if (rank_only && direct && columns.size() <= count) columns.resize(1);
    const auto lanes = columns.size();
    const bool batched = narrow && lanes >= 4 && lanes <= 10
        && parameters_.electrolyte_form.is(ElectrolyteForm::DebyeHuckelBorn)
        && parameters_.permittivity_form.is(PermittivityForm::IonSuppression);
    weights.assign(tape.function.Range(), 0.0);
    weights[0] = 1.0;
    out.gradient.resize(width);
    auto& tangent = w.sensitivity;
    tangent.resize(count, lanes);
    if (count || gradient || defer || batched) {
        const auto partial = tape.function.Reverse(1, weights);
        ++workspace.counters.reverse;
        if (count) {
            auto& rhs = w.partials;
            rhs.resize(count, lanes);
            tape.forward_sites_zero(point, &workspace.counters.forward);
            if (lanes <= count) {
                seed.assign(point.size() * lanes, 0.0);
                for (std::size_t j = 0; j < lanes; ++j) seed[columns[j] * lanes + j] = 1.0;
                const auto first = lanes == 1 ? tape.site_equations.Forward(1, seed) : tape.site_equations.Forward(1, lanes, seed);
                ++workspace.counters.forward;
                rhs = -Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(first.data(), count, lanes);
            } else {
                site_weights.assign(count, 0.0);
                for (std::size_t a = 0; a < count; ++a) {
                    site_weights[a] = 1.0;
                    const auto first = tape.site_equations.Reverse(1, site_weights);
                    site_weights[a] = 0.0;
                    ++workspace.counters.reverse;
                    for (std::size_t j = 0; j < lanes; ++j) rhs(a, j) = -first[columns[j]];
                }
            }
            tangent = jacobian.solve(rhs);
            const Eigen::Map<const Eigen::VectorXd> dsite(partial.data() + regular, count);
            Eigen::Map<Eigen::VectorXd>(weights.data() + 1, count) = -jacobian.solve_transpose(dsite);
            const double defect = std::max(prepared.convergence.residual, prepared.convergence.floor.value_or(0.0));
            for (std::size_t j = 0; j < lanes; ++j) {
                out.gradient[columns[j]] = partial[columns[j]] + dsite.dot(tangent.col(j));
                if (stationary) out.gradient_floor = std::max(out.gradient_floor,
                    site_gradient_sensitivity(parameters_, amounts, sites, tangent.col(j).data()) * defect);
            }
        } else for (auto i : columns) out.gradient[i] = partial[i];
    }
    if (retain_sites) out.site_sensitivity = tangent;
    if (gradient) return out;
    const auto complete = [state, direct, batched, physical, stationary,
        defect = std::max(prepared.convergence.residual, prepared.convergence.floor.value_or(0.0))](const HelmholtzModel& model, detail::HelmholtzWorkspace& workspace, HelmholtzDerivatives& result,
        const auto& q, const auto& cols, const auto& w, const auto& dx, const AssociationJacobian* factor,
        const AssociationAction* association) {
        auto& tape = *workspace.tape;
        auto& seed = workspace.evaluation.direction;
        auto& hessian = result.hessian;
        const auto n = result.gradient.size(), regular = tape.regular_count;
        ++workspace.counters.hessian_calls;
        if (direct) hessian = model.isothermal(q[0], q[1], {q.begin() + 2, q.begin() + regular},
            &result.site_fractions, factor, nullptr, association).hessian;
        else if (!batched || !phase_hessian_forward(tape, hessian, n, cols, q, w, dx, seed, workspace.counters)) {
            hessian.assign(n * n, 0.0);
            seed.assign(q.size(), 0.0);
            Eigen::VectorXd correction;
            if (!stationary && tape.site_count)
                correction = factor->solve(Eigen::Map<const Eigen::VectorXd>(tape.zero_value.data() + 1, tape.site_count));
            for (std::size_t j = 0; j < cols.size(); ++j) {
                const auto col = cols[j];
                const bool skip = state && col >= 2 && col < physical;
                if (skip && !correction.size()) continue;
                seed[col] = 1.0;
                for (std::size_t a = 0; a < tape.site_count; ++a) seed[regular + a] = dx(a, j);
                const auto first = tape.function.Forward(1, seed);
                ++workspace.counters.forward;
                const auto second = tape.function.Reverse(2, w);
                ++workspace.counters.reverse;
                if (correction.size()) {
                    const Eigen::Map<const Eigen::VectorXd, 0, Eigen::InnerStride<2>> mixed(
                        second.data() + 2 * regular + 1, tape.site_count);
                    double error = mixed.cwiseProduct(correction).lpNorm<1>() + defect * factor->solve_transpose(mixed).lpNorm<1>();
                    for (std::size_t a = 0; a < tape.site_count; ++a) error += std::abs(w[1 + a] * first[1 + a]);
                    result.gradient_floor = std::max(result.gradient_floor, error);
                }
                if (!skip) for (std::size_t i = 0; i < cols.size(); ++i) {
                    const auto row = cols[i];
                    if (!tape.site_count && j == 0 && !batched) result.gradient[row] = second[2 * row];
                    double value = second[2 * row + 1];
                    for (std::size_t a = 0; a < tape.site_count; ++a) value += dx(a, i) * second[2 * (regular + a) + 1];
                    hessian[row * n + col] = value;
                }
                seed[col] = 0.0;
            }
        }
        result.volume_second_derivative = hessian[n + 1];
    };
    if (defer && stationary) {
        out.complete_hessian = [owner = identity(), complete, point, signature, columns, weights, tangent,
            site_count = sites.size(), factor = direct ? std::optional{jacobian} : std::nullopt, association = prepared.association](
            const HelmholtzModel& model, HelmholtzDerivatives& result) {
            if (model.identity() != owner || !result.hessian.empty() || result.site_fractions.size() != site_count)
                throw std::invalid_argument("phase Hessian completion model or point mismatch");
            const detail::HelmholtzWorkspaceLease lease(model);
            auto& workspace = lease.get();
            model.ensure_tape(workspace, {point.begin(), point.end() - site_count}, result.site_fractions, signature, {}, 0.0, true);
            workspace.tape->site_values = result.site_fractions;
            workspace.tape->forward_zero(point, &workspace.counters.forward);
            complete(model, workspace, result, point, columns, weights, tangent, factor ? &*factor : nullptr, association ? &*association : nullptr);
        };
    } else complete(*this, workspace, out, point, columns, weights, tangent, &jacobian, prepared.association ? &*prepared.association : nullptr);
    return out;
}
// ponytail: retain two signatures for alternating phases; widen only for measured multi-signature churn.
bool HelmholtzModel::ensure_tape(detail::HelmholtzWorkspace& workspace, const std::vector<double>& point, const std::vector<double>& sites,
    const detail::PredicateSignature& signature, const IdealIntervals& correlations,
    double ideal_pressure, bool residual, bool ion_free_insertion) const {
    const auto matches = [&](const auto& tape) {
        return tape != nullptr && tape->regular_count == point.size() && tape->predicates == signature && tape->residual_available == residual
            && tape->ideal_available == !correlations.empty() && tape->ion_free_insertion == ion_free_insertion;
    };
    if (matches(workspace.tape)) return false;
    if (matches(workspace.previous_tape)) {
        workspace.tape.swap(workspace.previous_tape);
        return false;
    }
    workspace.previous_tape = detail::HelmholtzTape::record(*this, point, sites, signature, correlations, ideal_pressure,
        residual, false, ion_free_insertion, false, detail::HelmholtzTape::Domain::Projected);
    workspace.tape.swap(workspace.previous_tape);
    ++workspace.counters.recordings;
    return true;
}

// Adjoint of one lifted Taylor coefficient. The site coefficients are triangular
// in degree, with the same center Jacobian on each diagonal.
static std::vector<double> coefficient_adjoint(detail::HelmholtzTape& tape, std::size_t order,
    const AssociationJacobian* factor, PropertyActionDiagnostics& work, std::size_t& reverse_count,
    const std::vector<std::vector<double>>* outputs = nullptr, double* error = nullptr,
    ReferenceReplay* replay = nullptr) {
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
        Eigen::VectorXd row;
        if (replay && j == order) {
            // The same adjoint solve carries the inverse action for defect propagation.
            Eigen::MatrixXd block(sites, sites + 1);
            block.col(0) = rhs;
            block.rightCols(sites).setIdentity();
            const auto solved = site_adjoint<Eigen::MatrixXd>(*factor, block);
            row = solved.col(0);
            replay->inverse = solved.rightCols(sites).transpose();
        } else row = factor->solve_transpose(rhs);
        if (replay) replay->multipliers.insert(replay->multipliers.end(), row.data(), row.data() + sites);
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

// Use the caller's tape: an ion-free insertion retains the dilute Born term.
static double coefficient_error(detail::HelmholtzTape& tape, const std::vector<std::vector<double>>& path,
    std::size_t k, const AssociationJacobian& factor, const Parameters& p, PropertyActionDiagnostics& work,
    std::size_t& reverse) {
    const auto& sites = tape.site_values;
    const bool stationary = p.site_pathway.empty() && p.site_correction.empty();
    std::vector<std::vector<double>> outputs;
    std::vector<double> site_series;
    tape.implicit_taylor(path, k, &factor, &work.site_solves, &work.forward_sweeps, nullptr, &outputs,
        k == 1 && stationary ? &site_series : nullptr);
    double error = std::abs(outputs[k][0]) * std::numeric_limits<double>::epsilon();
    coefficient_adjoint(tape, k, &factor, work, reverse, &outputs, &error);
    if (!site_series.empty()) {
        // The same achieved-residual allowance used by the stationary gradient projection.
        double residual = std::numeric_limits<double>::epsilon() * sites.size(), sensitivity = 0.0;
        for (std::size_t a = 0; a < sites.size(); ++a) {
            residual = std::max(residual, std::abs(outputs[0][1 + a]));
            sensitivity += std::abs(path[0][2 + p.site_component[a]] * p.site_multiplicity[a]
                * site_series[sites.size() + a] / sites[a]);
        }
        error += residual * sensitivity;
    }
    return error;
}

std::string PropertyActionDiagnostics::site_adjoint_error(const char* source) const {
    if (association_residual <= policy::ASSOCIATION_ACTION_RESIDUAL.value) return {};
    return std::string(source) + " site adjoint residual " + core::optional_number(association_residual)
        + " exceeds " + core::optional_number(policy::ASSOCIATION_ACTION_RESIDUAL.value);
}

std::vector<double> HelmholtzModel::residual_coefficient_errors(
    const std::vector<std::vector<double>>& path, const std::vector<double>& sites, PropertyActionDiagnostics* adjoints
) const {
    require(!path.empty() && path.size() <= 4, "coefficient error order");
    const auto width = path.front().size(), physical = 2 + parameters_.component_count();
    require(width == physical || width == physical + active_.size(), "coefficient error width");
    for (const auto& row : path) require(row.size() == width && all_finite(row), "coefficient error path");
    if (sites.empty()) return std::vector<double>(path.size());
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    const auto& q = path.front();
    std::vector<double> x(q.begin() + 2, q.begin() + physical);
    const double amount = composition_total(x, parameters_), rho = amount / q[1];
    for (auto& fraction : x) fraction /= amount;
    const auto p = detail::make_tape_parameters<double>(parameters_, active_, {q.begin() + physical, q.end()});
    const auto delta = central_strength(p, q[0], rho, x);
    const auto factor = [&] {
        AssociationJacobian lu;
        properties::site_factorization(lu, sites, x, p, rho * NUMBER_DENSITY_PER_ANGSTROM3, delta);
        return lu;
    }();
    ensure_tape(workspace, q, sites, predicate_signature(q[0], x), {}, 0.0, true);
    workspace.tape->site_values = sites;
    std::vector<double> error(path.size());
    PropertyActionDiagnostics work;
    const SweepDiagnostics count_sweeps{workspace.counters, work};
    for (std::size_t k = 0; k < path.size(); ++k) {
        work.association_residual = 0;
        error[k] = coefficient_error(*workspace.tape, path, k, factor, p, work, workspace.counters.reverse);
    }
    if (adjoints) {
        adjoints->add_work(work);
        ++adjoints->site_factorizations;
        adjoints->association_residual = std::max(adjoints->association_residual, work.association_residual);
    }
    return error;
}

// T q(T) is quartic at most. Its Bernstein ordinates divided by the positive
// ordinates of T enclose q. Endpoints have already passed point admission.
bool properties::law_interval_admitted(const Parameters& p, double from, double to) {
    if (from == to || p.temperature_law_slot.empty()) return true;
    Taylor<2> a(from), b(to);
    a.c[1] = to - from;
    b.c[1] = from - to;
    const auto left = temperature_law_values(a, p), right = temperature_law_values(b, p);
    for (const auto& [kind, slot, law] : p.temperature_law_slot) {
        const auto& l = left[law].c;
        const auto& r = right[law].c;
        const auto admitted = [target = TemperatureLaw(kind)](double value) { return admitted_law_value(target, value); };
        if (!admitted(l[0] + from * l[1] / (3 * from + to))
            || !admitted(l[0] + ((2 * from + to) * l[1] + from * l[2]) / (3 * (from + to)))
            || !admitted(r[0] + to * r[1] / (3 * to + from))) return false;
    }
    return true;
}

// EqID: characteristic_levels
CharacteristicLevel HelmholtzModel::characteristic_level(CharacteristicCurve curve, double temperature, double rho,
    const std::vector<double>& x, double temperature_scale, double density_scale) const {
    core::Scope scope("characteristic_level");
    validate_virial_inputs(temperature, x);
    require(std::isfinite(rho) && rho >= 0, "characteristic density");
    require(std::isfinite(temperature_scale) && temperature_scale > 0 &&
            std::isfinite(density_scale) && density_scale > 0, "characteristic scales");
    using Curve = CharacteristicCurve;
    const bool thermal = curve == Curve::Amagat || curve == Curve::Charles;
    const double t = temperature / temperature_scale, r = rho / density_scale;
    // Accumulate errors through signed linear combinations before cancellation.
    const double gamma = policy::DENSITY_STRUCTURE_ROUNDOFF.value;
    struct Term {
        double value = 0, error = 0;
        Term operator*(double scale) const {
            return {value * scale, std::abs(scale) * error + std::numeric_limits<double>::epsilon() * std::abs(value * scale)};
        }
        Term operator+(Term b) const {
            return {value + b.value, error + b.error + std::numeric_limits<double>::epsilon() * std::abs(value + b.value)};
        }
        Term operator-(Term b) const { return *this + b * -1; }
    };
    // Scaled density derivatives of a, and their physical T derivatives multiplied by T.
    Term ar, arr, arrr, art, arrt, artt;
    if (rho == 0) {
        require_law_domain(temperature, parameters_);
        const auto vacuum = [&](auto T) {
            using Fixed = decltype(T);
            T.c[1] = temperature;
            Taylor<2, Fixed> operands;
            const auto energy = virial_energy(parameters_, T, std::vector<Fixed>(x.begin(), x.end()), &operands);
            const auto coefficient = [&](int i, int j) {
                return Term{energy.c[i].c[j], gamma * operands.c[i].c[j]};
            };
            ar = coefficient(1, 0) * density_scale;
            arr = coefficient(2, 0) * (2 * density_scale * density_scale);
            art = coefficient(1, 1) * density_scale;
            if constexpr (std::is_same_v<Fixed, Taylor<2>>) {
                artt = coefficient(1, 2) * (2 * density_scale);
                arrt = coefficient(2, 1) * (2 * density_scale * density_scale);
            }
        };
        if (thermal) vacuum(Taylor<2>(temperature));
        else vacuum(Taylor<1>(temperature));
    } else {
        // Relative T,V paths. Extract V^i T^j a_(V^i T^j) by polarization,
        // then apply d/dr = -(V/r)d/dV. No subtraction of ideal pressures.
        const std::size_t order = curve == Curve::Zeno ? 2 : 3;
        const detail::HelmholtzWorkspaceLease lease(*this);
        auto& workspace = lease.get();
        auto center = prepare(*this, temperature, rho, x, workspace.evaluation);
        AssociationJacobian factor;
        properties::site_factorization(factor, center.sites, x, parameters_, rho * NUMBER_DENSITY_PER_ANGSTROM3,
            workspace.evaluation.association.delta);
        const auto point = action_point(*this, temperature, 1 / rho, x, true);
        ensure_tape(workspace, point, center.sites, predicate_signature(temperature, x), {}, 0.0, true);
        auto& tape = *workspace.tape;
        tape.site_values = center.sites;
        auto& work = center.diagnostics;
        const SweepDiagnostics sweeps{workspace.counters, work};
        workspace.counters.maximum_energy_order = order;
        const auto lane = [&](double dt, double dv) {
            TaylorCoefficients path(order + 1, std::vector<double>(point.size()));
            path[0] = point;
            path[1][0] = dt * temperature;
            path[1][1] = dv / rho;
            std::array<Term, 4> coefficients{};
            std::vector<std::vector<double>> outputs;
            ++work.directional_paths;
            // Each site adjoint needs the forward prefix ending at its own degree.
            for (std::size_t k = center.sites.empty() ? order : 1; k <= order; ++k) {
                outputs.clear();
                std::vector<double> sites;
                tape.implicit_taylor(path, k, &factor, &work.site_solves, &work.forward_sweeps,
                    &work.association_residual, &outputs, k == 1 ? &sites : nullptr);
                if (!center.sites.empty()) {
                    coefficient_adjoint(tape, k, &factor, work, workspace.counters.reverse, &outputs, &coefficients[k].error);
                    if (k == 1) coefficients[k].error += site_gradient_sensitivity(parameters_, x, center.sites,
                        sites.data() + center.sites.size()) * std::max(center.convergence.residual,
                            std::numeric_limits<double>::epsilon() * center.sites.size());
                }
            }
            for (std::size_t k = 1; k <= order; ++k) {
                coefficients[k].value = outputs[k][0];
                for (std::size_t j = tape.contribution_offset; j < tape.contribution_offset + detail::HelmholtzTape::ContributionCount; ++j)
                    coefficients[k].error += gamma * std::abs(outputs[k][j]);
            }
            return coefficients;
        };
        const auto v = lane(0, 1), plus = lane(1, 1), minus = lane(-1, 1);
        const auto u = v[1], w = v[2] * 2, p = (plus[2] - minus[2]) * 0.5;
        ar = u * (-1 / r);
        arr = (w + u * 2) * (1 / (r * r));
        art = p * (-1 / r);
        if (order == 3) {
            const auto k = plus[3] - minus[3] - lane(1, 0)[3] * 2;
            arrt = (k + p * 2) * (1 / (r * r));
            if (thermal) artt = (plus[3] + minus[3] - v[3] * 2) * (-1 / r);
            if (curve != Curve::Amagat) arrr = (v[3] * 6 + w * 6 + u * 6) * (-1 / (r * r * r));
        }
    }
    const auto boyle = ar + arr * r, bt = art + arrt * r, br = arr * 2 + arrr * r;
    const auto row = [&](Term z, Term b, Term a) {
        switch (curve) {
        case Curve::Zeno: return z;
        case Curve::Boyle: return b;
        case Curve::Amagat: return a;
        case Curve::Charles: return a - b;
        }
        throw std::invalid_argument("invalid characteristic curve");
    };
    const auto f = row(ar, boyle, art), gt = row(art, bt, art + artt) * (1 / t), gr = row(arr, br, arrt);
    const auto m = Term{1} + (ar + boyle) * r;
    const double pressure = rho * GAS_CONSTANT_J_PER_MOL_K * temperature * (1 + r * ar.value);
    if (!all_finite(std::array{pressure, f.value, f.error, gt.value, gt.error, gr.value, gr.error, m.value, m.error}))
        throw std::runtime_error("nonfinite characteristic level or required derivative");
    return {pressure, f.value, f.error, {gt.value, gr.value}, {gt.error, gr.error}, m.value, m.error};
}

struct HelmholtzModel::EnergyActionCenter {
    bool prepared = false;
    std::unique_ptr<AssociationJacobian> factorization;
};

// Lower triangle of D³A[c, d_i, d_j]. The phase and site equations are identical throughout
// the contraction. The workspace keeps their tape at this center for the entire triangle.
std::pair<PropertyActionStatus, std::vector<double>> HelmholtzModel::contracted_energy_hessian(double T, double v, const std::vector<double>& amounts,
    const std::vector<double>& contraction, const std::vector<std::vector<double>>& directions) const {
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    EnergyActionCenter center;
    std::vector<double> triangle;
    std::vector<bool> moves;
    for (const auto& d : directions) moves.push_back(std::any_of(d.begin(), d.end(), [](double x) { return x != 0; }));
    for (std::size_t i = 0; i < moves.size(); ++i) for (std::size_t j = 0; j <= i; ++j) {
        double value = 0.0;
        if (moves[i] && moves[j]) {
            auto energy = energy_action(workspace, T, v, amounts, {contraction, directions[i], directions[j]}, nullptr, nullptr, core::CalculationWork::active_limit() ? nullptr : &center);
            if (!energy.action) return {energy.status, {}};
            value = *energy.action;
        }
        triangle.push_back(value);
    }
    return {PropertyActionStatus::Available, std::move(triangle)};
}

ResidualEnergyAction HelmholtzModel::residual_energy_action(double temperature, double volume,
    const std::vector<double>& amounts, const std::vector<std::vector<double>>& directions) const {
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    return energy_action(workspace, temperature, volume, amounts, directions);
}

PropertyActionStatus HelmholtzModel::residual_insertion_status(const std::vector<double>& amounts, std::size_t species) const {
    using Status = PropertyActionStatus;
    if (parameters_.charge_number[species] != 0) {
        // A complete Taylor expansion of the residual gradient requires a regular screening branch.
        if (!detail::charged_support(amounts, parameters_) || cation_mixing_insertion(parameters_, amounts, species, true))
            return Status::IonicInsertion;
    } else if (!parameters_.dipole_count.empty() || !parameters_.quadrupole_count.empty())
        return Status::SupportChange;
    return Status::Available;
}

ResidualEnergyGradient HelmholtzModel::repeated_direction_energy_gradient(double temperature, double volume,
    const std::vector<double>& amounts, const std::vector<double>& direction, const std::vector<std::size_t>& coordinates) const {
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    ResidualEnergyGradient result;
    auto action = energy_action(workspace, temperature, volume, amounts, {direction, direction}, &coordinates, &result.gradient);
    result.status = action.status;
    result.diagnostics = std::move(action.diagnostics);
    if (result.status != PropertyActionStatus::Available) result.gradient.clear();
    return result;
}

// The same energy Taylor coefficients serve contractions and the repeated-direction adjoint.
ResidualEnergyAction HelmholtzModel::energy_action(detail::HelmholtzWorkspace& workspace, double t, double v, const std::vector<double>& amounts,
    const std::vector<std::vector<double>>& directions, const std::vector<std::size_t>* coordinates,
    std::vector<double>* gradient, EnergyActionCenter* shared) const {
    using Status = PropertyActionStatus;
    validate_point(t, v, amounts);
    const auto order = directions.size(), nc = amounts.size(), width = 2 + nc + active_.size();
    require(coordinates ? order == 2 : order >= 3 && order <= maximum_energy_order, "energy action order");
    const auto point = action_point(*this, t, v, amounts);
    const double total = composition_total(amounts, parameters_);
    auto normalized = directions;
    std::vector<double> scales(order);
    for (std::size_t j = 0; j < order; ++j) {
        auto& motion = normalized[j];
        require(motion.size() == width && all_finite(motion), "direction");
        for (std::size_t i = 0; i < width; ++i) {
            const double size = i == 0 ? t : i == 1 ? v : i < 2 + nc ? total : std::max(1.0, std::abs(point[i]));
            scales[j] = std::max(scales[j], std::abs(motion[i]) / size);
        }
        for (double& value : motion) value /= std::max(scales[j], std::numeric_limits<double>::min());
    }
    if (coordinates) for (const auto i : *coordinates) require(i < width, "coordinate");
    std::vector<std::size_t> insertions;
    for (std::size_t i = 0; i < nc; ++i) if (!amounts[i]) {
        if (coordinates && std::find(coordinates->begin(), coordinates->end(), 2+i) != coordinates->end())
            insertions.push_back(i);
        for (const auto& d : directions) if (d[2+i]) insertions.push_back(i);
    }
    for (std::size_t a = 0; a < active_.size(); ++a) {
        if (active_[a].family != ParameterFamily::SegmentCount || parameters_.dipole_count.empty()) continue;
        const auto index = nc + 2 + a;
        if ((coordinates && std::find(coordinates->begin(), coordinates->end(), index) != coordinates->end())
            || std::any_of(directions.begin(), directions.end(), [index](const auto& d) { return d[index] != 0.0; }))
            require_smooth_column(parameters_, active_[a], amounts, insertion_mask(nc, insertions));
    }
    ResidualEnergyAction out;
    if (!detail::charged_bond_derivative_admissible(parameters_, amounts, order + bool(coordinates), [&](std::size_t i) {
            return std::find(insertions.begin(), insertions.end(), i) != insertions.end();
        })) {
        out.status = Status::IonicInsertion;
        return out;
    }
    out.status = Status::Available;
    EnergyActionCenter local;
    auto& center = shared ? *shared : local;
    auto& work = out.diagnostics;
    const SweepDiagnostics count_sweeps{workspace.counters, work};
    core::AssociationObservations observations(true);
    if (!center.prepared) {
        const auto value = evaluate_point(workspace, t, v, amounts, DerivativeOrder::Value);
        work.first_numerical_failure = value.first_numerical_failure;
        observations.drain(work.site_conditioning);
        center.factorization = association_factorization(parameters_, total / v, value.site_fractions,
            workspace.evaluation.association.delta, workspace.evaluation.composition, out.status, work, solver_options_);
        if (out.status != Status::Available) return association_result(std::move(out), observations);
        center.prepared = true;
    }
    for (auto i : insertions) {
        out.status = residual_insertion_status(amounts, i);
        if (out.status == Status::SupportChange && single_dq_insertion(*workspace.tape, insertions)
            && !workspace.tape->unresolved(i)) out.status = Status::Available;
        if (out.status != Status::Available) return out;
    }
    if (order == maximum_energy_order && order > mixing_energy_order(parameters_, point)) {
        out.status = Status::EnergyOrderUnavailable;
        return out;
    }
    if (std::find(scales.begin(), scales.end(), 0.0) != scales.end()) {
        if (gradient) gradient->assign(coordinates->size(), 0.0);
        out.action = 0.0;
        return association_result(std::move(out), observations);
    }
    const auto* factor = center.factorization.get();
    const auto evaluate = [&](const TaylorCoefficients& path, std::size_t k, std::size_t first = 0, std::size_t lanes = 1) {
        work.directional_paths += lanes;
        return workspace.tape->implicit_taylor(path, k, factor, &work.site_solves, &work.forward_sweeps,
            &work.association_residual, nullptr, nullptr, nullptr, nullptr, first, lanes);
    };
    double coefficient = 0.0;
    if (coordinates) {
        evaluate({point, normalized[0], std::vector<double>(width)}, 2);
        const auto row = coefficient_adjoint(*workspace.tape, 2, factor, work, workspace.counters.reverse);
        for (auto i : *coordinates) gradient->push_back(2.0 * row[3 * i] * scales[0] * scales[1]);
    } else {
        std::optional<std::size_t> single;
        if (order == 3) for (std::size_t i = 0; i < 3; ++i)
            if (normalized[(i + 1) % 3] == normalized[(i + 2) % 3] && normalized[i] != normalized[(i + 1) % 3]) single = i;
        if (single) {
            // The coefficient of s^5 isolates D³F[u,v,v] using u at degree three, avoiding
            // the singular pure-u derivative near zero ionic strength.
            const auto& repeated = normalized[(*single + 1) % 3];
            double scale = 1.0;
            for (std::size_t i = 0; i < nc; ++i)
                if (parameters_.charge_number[i] && amounts[i] > 0.0 && scale * std::abs(repeated[2 + i]) > amounts[i])
                    scale = std::ldexp(1.0, std::ilogb(amounts[i] / std::abs(repeated[2 + i])));
            TaylorCoefficients path(6, std::vector<double>(width));
            path[0] = point;
            path[3] = normalized[*single];
            for (std::size_t i = 0; i < width; ++i) path[1][i] = scale * repeated[i];
            const double plus = evaluate(path, 5)[0];
            for (auto& value : path[3]) value = -value;
            coefficient = plus - evaluate(path, 5, 3)[0];
            for (std::size_t j = 0; j < scales.size(); ++j) if (j != *single) scales[j] /= scale;
        } else {
            // Opposite signed paths have identical weighted coefficients, so only half are needed.
            const auto masks = Mask{1} << (order - 1);
            const auto lanes = shared && order == 3 ? masks : 1;
            TaylorCoefficients path(order + 1, std::vector<double>(width * lanes));
            path[0] = point;
            for (Mask base = 0; base < masks; base += lanes) {
                for (std::size_t i = 0; i < width; ++i) for (Mask lane = 0; lane < lanes; ++lane) {
                    double value = normalized[0][i];
                    for (std::size_t j = 1; j < order; ++j)
                        value += ((base + lane) & (Mask{1} << (j - 1)) ? -1.0 : 1.0) * normalized[j][i];
                    path[1][i * lanes + lane] = value;
                }
                const auto evaluated = evaluate(path, order, 0, lanes);
                for (Mask lane = 0; lane < lanes; ++lane)
                    coefficient += (degree(base + lane) % 2 ? -1.0 : 1.0) * evaluated[lane];
            }
            coefficient /= masks;
        }
        for (double scale : scales) coefficient *= scale;
    }
    workspace.counters.maximum_energy_order = std::max(workspace.counters.maximum_energy_order, coordinates ? 3 : order);
    if (work.association_residual > policy::ASSOCIATION_ACTION_RESIDUAL.value) out.status = Status::AssociationResidual;
    else if (gradient ? !all_finite(*gradient) : !std::isfinite(coefficient)) out.status = Status::Nonfinite;
    else out.action = coefficient;
    return association_result(std::move(out), observations);
}

std::shared_ptr<const HelmholtzDerivatives> HelmholtzModel::reference_center(
    const std::vector<double>& key, std::shared_ptr<const HelmholtzDerivatives> computed) const {
    std::lock_guard lock(cache_mutex_);
    for (const auto& [stored, center] : centrals_)
        if (core::bitwise_equal(stored, key)) return center;
    if (computed) {
        centrals_.emplace_back(key, computed);
        if (centrals_.size() > 16) centrals_.pop_front();
    }
    return computed;
}

ReferenceTaylorBatch::ReferenceTaylorBatch(const HelmholtzModel& owner, const std::vector<double>& background)
    : probe_background(background), model(owner.identity()) {
    owner.validate_electroneutrality(probe_background);
}

// ALG-REFERENCE. The adjoint already eliminated the insertion site response.
// Replay its Lagrangian on the captured path, holding X and its multipliers fixed.
static ReferenceTaylorError reference_error(const HelmholtzModel& model, const ReferenceTaylorPreparation& series,
    const std::vector<double>& reference, const std::vector<double>& insertion, bool dilute, bool checked_roots,
    const std::vector<double>& returned) {
    [[maybe_unused]] const core::ScopedX87Precision precision;
    using W = WiderScalar;
    using S = Taylor<3, W>;
    const auto& p = model.parameters();
    const auto& capture = *series.replay;
    const auto order = series.path.size() - 1, ns = p.site_count(), nc = reference.size();
    const W t = series.path[0][0], v = series.path[0][1], t1 = order ? series.path[1][0] : 0;
    const W r = GAS_CONSTANT_J_PER_MOL_K;
    // Two signs for pressure (3), value (1), thermal (3), plus final assembly.
    const std::size_t count = 32 + 2 * capture.operations * 4 * (4 * 4 + 2 * 2 + 4 * 4);
    const W u = count * (std::numeric_limits<W>::epsilon() / 2);
    const auto arithmetic = [&](double center, W wide, W scale) -> W {
        return wide_math::abs(W(center) - wide) + u / (1 - u) * scale + count * std::numeric_limits<W>::denorm_min();
    };
    const auto upward = [&](W radius) {
        const double result = std::nextafter(static_cast<double>(radius), INFINITY);
        if (!(u < 1 && radius >= 0 && std::isfinite(result))) throw std::runtime_error("nonfinite wider reference estimate");
        return result;
    };
    ReferenceTaylorError error;
    error.sites = capture.sites;
    error.site_defects = capture.defects;
    std::vector<std::array<W, 2>> bounds(ns);
    struct Extraction { W value = 0, scale = 0, site = 0; };
    const auto extract = [&](bool pressure, std::size_t degree) {
        std::array<Extraction, 2> result{};
        std::vector<std::array<W, 2>> partial(ns);
        for (const int sign : {1, -1}) {
            std::vector<S> q(series.path[0].size()), sites(ns), lambda(ns);
            for (std::size_t k = 0; k <= degree; ++k) {
                for (std::size_t i = 0; i < q.size(); ++i) q[i].c[k] = series.path[k][i];
                for (std::size_t a = 0; a < ns; ++a) {
                    sites[a].c[k] = capture.sites[k * ns + a];
                    lambda[a].c[k] = capture.multipliers[k * ns + a];
                }
            }
            const auto slot = degree + 1;
            if (pressure) q[1].c[slot] = sign * v;
            else for (std::size_t i = 0; i < nc; ++i) q[i + 2].c[slot] = sign * insertion[i];
            const auto mapped = detail::make_tape_parameters<S>(p, model.active_parameters(), {q.begin() + 2 + nc, q.end()});
            std::vector<S> x(q.begin() + 2, q.begin() + 2 + nc);
            const auto total = composition_total(x, p);
            for (auto& xi : x) xi /= total;
            const auto rho = total / q[1];
            auto [energy, terms, delta, products] = detail::HelmholtzTape::residual_outputs(
                p, q[0], rho, total, x, reference, mapped, sites, dilute, false, checked_roots);
            if (ns) {
                auto sensitivity = association_site_gradient(total, rho, x, mapped, sites, delta,
                    p.pathway_weight.empty() ? std::array<S, 2>{} : pathway_weights(q[0], x, mapped));
                std::vector<S> jacobian(ns * ns);
                for (std::size_t a = 0; a < ns; ++a) {
                    energy -= lambda[a] * products.second[a];
                    for (std::size_t b = 0; b < ns; ++b) {
                        auto& j = jacobian[a * ns + b];
                        j = sites[a] * rho * NUMBER_DENSITY_PER_ANGSTROM3 * x[p.site_component[b]]
                            * p.site_multiplicity[b] * delta[a * ns + b];
                        if (a == b) j += S(1) + products.first[a];
                        sensitivity[b] -= lambda[a] * j;
                    }
                }
                if (pressure && sign == 1) {
                    // |J0^-1| (|r_k| + eps * absolute convolution + |J1| e0).
                    const auto absolute = [](S s) { for (auto& c : s.c) c = wide_math::abs(c); return s; };
                    for (std::size_t a = 0; a < ns; ++a) {
                        S bonded;
                        for (std::size_t b = 0; b < ns; ++b)
                            bonded += absolute(x[p.site_component[b]]) * p.site_multiplicity[b]
                                * absolute(sites[b]) * absolute(delta[a * ns + b]);
                        const auto scale = S(1) + absolute(sites[a]) * (S(1) + absolute(rho) * NUMBER_DENSITY_PER_ANGSTROM3 * bonded);
                        for (std::size_t k = 0; k <= degree; ++k) {
                            W rhs = std::abs(capture.defects[k * ns + a])
                                + std::numeric_limits<double>::epsilon() * std::max(scale.c[k], W(k ? 0 : ns));
                            for (std::size_t b = 0; b < ns; ++b)
                                bounds[b][k] += std::abs(capture.inverse(b, a)) * rhs;
                        }
                    }
                    if (degree) for (std::size_t a = 0; a < ns; ++a) {
                        W rhs = 0;
                        for (std::size_t b = 0; b < ns; ++b)
                            rhs += wide_math::abs(jacobian[a * ns + b].c[1]) * bounds[b][0];
                        for (std::size_t b = 0; b < ns; ++b)
                            bounds[b][1] += std::abs(capture.inverse(b, a)) * rhs;
                    }
                }
                for (std::size_t a = 0; a < ns; ++a)
                    for (std::size_t k = 0; k <= degree; ++k)
                        partial[a][k] += sign * sensitivity[a].c[slot + k] / 2;
            }
            for (std::size_t k = 0; k <= degree; ++k) {
                result[k].value += sign * energy.c[slot + k] / 2;
                result[k].scale += wide_math::abs(energy.c[slot + k]) / 2;
            }
        }
        for (std::size_t k = 0; k <= degree; ++k)
            for (std::size_t j = 0; j <= k; ++j)
                for (std::size_t a = 0; a < ns; ++a)
                    result[k].site += wide_math::abs(partial[a][k - j]) * bounds[a][j];
        return result;
    };
    const auto pressure = extract(true, order);
    auto mu = extract(false, 0);
    if (order) mu[1] = extract(false, 1)[1];
    S volume(v);
    if (order) volume.c[1] = series.path[1][1];
    const auto inverse = W(1) / volume, logarithm = scalar_log(volume);
    const W net = std::accumulate(insertion.begin(), insertion.end(), W(0));
    for (std::size_t k = 0; k <= order; ++k) {
        const W norm = k ? W(series.norm) : W(1), gauge = net * logarithm.c[k];
        error.fixed_arithmetic[k] = arithmetic(returned[k], (mu[k].value - gauge) * norm,
            (mu[k].scale + wide_math::abs(gauge)) * norm);
        error.fixed[k] = upward(error.fixed_arithmetic[k] + mu[k].site * norm);
        W wide = 0, scale = 0, site = 0;
        for (std::size_t j = 0; j <= k; ++j) {
            const W rt = r * (j ? t1 : t);
            wide += rt * (inverse.c[k - j] - pressure[k - j].value / v);
            scale += wide_math::abs(rt) * (wide_math::abs(inverse.c[k - j]) + pressure[k - j].scale / v);
            site += wide_math::abs(rt / v) * pressure[k - j].site;
        }
        error.pressure[k] = series.pressure[k] * static_cast<double>(norm);
        error.pressure_arithmetic[k] = arithmetic(error.pressure[k], wide * norm, scale * norm);
        error.pressure_floor[k] = upward(error.pressure_arithmetic[k] + site * norm);
    }
    return error;
}

ReferenceTaylor HelmholtzModel::reference_taylor(double t, double v, const std::vector<double>& x,
    const std::vector<double>& nu, const PressureActionDirection& d, std::size_t order, bool dilute,
    ReferenceTaylorError* error, ReferenceTaylorBatch* batch) const {
    require(!batch || batch->model == identity(), "reference batch model");
    validate_point(t, v, x);
    const bool probe = batch && core::bitwise_equal(batch->probe_background, x);
    if (!probe) validate_composition(x);
    require(order <= 4 && nu.size() == x.size() && all_finite(nu) && std::isfinite(d.temperature)
        && std::isfinite(d.pressure) && d.composition.empty(), "reference path");
    if (error) {
        *error = {};
        if (order > 1) {
            error->cause = "reference error unavailable above first order";
            error = nullptr;
        } else if constexpr (std::numeric_limits<WiderScalar>::digits <= std::numeric_limits<double>::digits) {
            error->cause = "source-reference estimate unavailable: WiderScalar is not wider than double";
            error = nullptr;
        }
    }
    ReferenceTaylor out;
    if (!detail::charged_bond_derivative_admissible(parameters_, x, order + 1, [&](std::size_t i) { return nu[i] != 0; })) {
        out.status = PropertyActionStatus::IonicInsertion;
        return out;
    }
    const auto support = composition_motion(*this, x, {{0, 0, nu, {}}}).support_status();
    if (dilute) require(!detail::charged_support(x, parameters_), "ion-free reference solvent required");
    else if (probe) {
        // Only an absent neutral unit insertion can change support on this regular tape.
        require(support == PropertyActionStatus::SupportChange && std::count(nu.begin(), nu.end(), 1.0) == 1 &&
            std::count(nu.begin(), nu.end(), 0.0) == std::ptrdiff_t(nu.size() - 1), "neutral reference probe");
    } else if (support != PropertyActionStatus::Available) { out.status = support; return out; }

    auto point = action_point(*this, t, v, x, d.parameter.empty());
    std::vector<double> tangent(point.size());
    tangent[0] = d.temperature;
    for (const auto& p : d.parameter)
        require(std::isfinite(p.value) && std::any_of(active_.begin(), active_.end(), [&](const auto& active) {
            return active.family == p.family && active.indices == p.indices;
        }), "reference active parameter");
    bool checked_roots = false;
    if (!d.parameter.empty()) {
        const auto theta = project_parameters(*this, d.parameter);
        for (std::size_t a = 0; a < theta.size(); ++a) if (theta[a]) require_smooth_column(parameters_, active_[a], x, nu);
        std::copy(theta.begin(), theta.end(), tangent.begin() + 2 + x.size());
        // Henry columns share a tape, but the insertion can make a previously absent pair live.
        if (order == 1 && batch && !batch->probe_background.empty()) {
            for (std::size_t j = 0; j < active_.size(); ++j) {
                if (active_[j].family != ParameterFamily::DispersionEnergyOverK || point[2 + x.size() + j] != 0) continue;
                checked_roots = true;
                if (theta[j] && virial_parameter_status(parameters_, active_[j], t, x, nu) == VirialParameterStatus::UnlikeEnergyRoot) {
                    out.status = PropertyActionStatus::UnlikeEnergyRoot;
                    return out;
                }
            }
        }
    }
    auto key = point;
    key.insert(key.end(), tangent.begin(), tangent.end());
    key.insert(key.end(), {d.pressure, static_cast<double>(order), static_cast<double>(dilute)});
    // Error preparations carry adjoints only for the consumed insertion components.
    const bool columns = error && batch && batch->errors == ReferenceTaylorBatch::Errors::ReactionColumns;
    if (columns) for (double coefficient : nu) key.push_back(coefficient != 0);
    key.push_back(error != nullptr);
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    std::shared_ptr<const ReferenceTaylorPreparation> cached;
    if (batch) {
        std::lock_guard lock(batch->mutex);
        const auto found = batch->paths.find(key);
        if (found != batch->paths.end()) cached = found->second;
    }
    ReferenceTaylorPreparation evaluated;
    out.status = PropertyActionStatus::Available;
    if (!cached) {
        auto& series = evaluated;
        const auto physical = 2 + x.size();
        const std::vector<double> central(point.begin(), point.begin() + physical);
        auto center_owner = reference_center(central);
        if (!center_owner) {
            center_owner = reference_center(central, std::make_shared<const HelmholtzDerivatives>(
                evaluate_point(workspace, t, v, x, DerivativeOrder::FixedParameterStateHessian)));
        }
        const auto& center = *center_owner;
        const double rho = 1.0 / v, pv = pressure_volume(t, rho, center.volume_second_derivative);
        auto& work = series.diagnostics;
        const SweepDiagnostics count_sweeps{workspace.counters, work};
        work.pressure_density_derivative = -pv * v * v;
        if (!(pv < 0.0 && std::isfinite(pv))) {
            out.diagnostics = work;
            out.status = PropertyActionStatus::PressureSingular;
            return out;
        }
        const auto norm = std::max(std::abs(d.pressure) / (-pv * v), std::abs(d.temperature) / t);
        double scale = norm;
        for (std::size_t i = physical; i < tangent.size(); ++i)
            scale = std::max(scale, std::abs(tangent[i]) / std::max(1.0, std::abs(point[i])));
        series.norm = scale > 0.0 ? scale : 1.0;
        series.path.assign(order + 1, std::vector<double>(point.size()));
        series.path[0] = point;
        if (order) std::transform(tangent.begin(), tangent.end(), series.path[1].begin(),
            [&](double value) { return value / series.norm; });
        work.first_numerical_failure = center.first_numerical_failure;
        std::unique_ptr<AssociationJacobian> factorization;
        if (!center.site_fractions.empty()) {
            factorization = association_factorization(parameters_, rho, center.site_fractions,
                central_strength(parameters_, t, rho, x), x, out.status, work, solver_options_);
            if (out.status != PropertyActionStatus::Available) { out.diagnostics = work; return out; }
        }
        auto signature = predicate_signature(t, x);
        auto& tape = checked_roots ? workspace.reference_tapes[2]
            : dilute ? workspace.reference_tapes[point.size() != physical] : workspace.tape;
        if (!dilute && !checked_roots) work.recordings = ensure_tape(workspace, point, center.site_fractions, signature, {}, 0.0, true);
        else {
            if (dilute) {
                if (solvent_weighted_permittivity(parameters_.permittivity_form)
                    && parameters_.permittivity_solvent_normalized)
                    (void)bulk_relative_permittivity(t, rho, x, parameters_);
                const auto electro = electrolyte_contribution(t, rho, x, x, parameters_);
                (void)born_contribution(t, rho, x, parameters_, electro.bulk_relative_permittivity, electro.susceptibility);
            }
            if (!tape || tape->predicates != signature || tape->regular_count != point.size()) {
                tape = detail::HelmholtzTape::record(*this, point, center.site_fractions, std::move(signature), {}, 0.0, true, dilute, false, checked_roots, detail::HelmholtzTape::Domain::Projected);
                ++workspace.counters.recordings;
                ++work.recordings;
            }
        }
        if (order == 4 && order + 1 > mixing_energy_order(parameters_, point)) {
            out.status = PropertyActionStatus::EnergyOrderUnavailable;
            for (auto i : tape->unresolved_insertions) if (nu[i] != 0) out.status = PropertyActionStatus::SupportChange;
            out.diagnostics = work;
            return out;
        }
        tape->site_values = center.site_fractions;
        std::size_t prefix = 0;
        const auto evaluate = [&](std::size_t k, ReferenceReplay* replay = nullptr) {
            ++work.directional_paths;
            // The newly closed volume coefficient changes only its own degree and higher degrees.
            const auto output = tape->implicit_taylor(series.path, k, factorization.get(), &work.site_solves,
                &work.forward_sweeps, &work.association_residual, nullptr, nullptr, nullptr, nullptr, prefix);
            if (replay) {
                replay->operations = tape->function.size_op();
                replay->sites = tape->site_values;
                replay->defects.assign(tape->zero_value.begin() + 1, tape->zero_value.begin() + 1 + tape->site_count);
                if (k) {
                    replay->sites.insert(replay->sites.end(), tape->taylor_input.begin() + tape->regular_count,
                        tape->taylor_input.end());
                    replay->defects.insert(replay->defects.end(), output.begin() + 1, output.begin() + 1 + tape->site_count);
                }
            }
            prefix = k;
            return coefficient_adjoint(*tape, k, factorization.get(), work, workspace.counters.reverse,
                nullptr, nullptr, replay);
        };
        const auto pressure_path = [&](std::size_t k, const std::vector<double>& gradient) {
            Taylor<4> temperature(t), volume(v), phi;
            if (k) temperature.c[1] = series.path[1][0];
            for (std::size_t j = 0; j <= k; ++j) {
                volume.c[j] = series.path[j][1];
                phi.c[j] = gradient[2 * k + 1 - j];
            }
            return pressure_value(temperature, 1.0 / volume, phi);
        };
        const double dp = d.pressure / series.norm, p = pressure_value(t, rho, center.gradient[1]);
        for (std::size_t k = 1; k <= order; ++k) {
            const double known = k == 1 && d.parameter.empty()
                ? pressure_temperature(t, rho, center.gradient[1], center.hessian[1]) * series.path[1][0]
                : pressure_path(k, evaluate(k)).c[k];
            series.path[k][1] = close_pressure_coefficient(pv, k == 1 ? dp : 0.0, known, work);
        }
        if (error) evaluated.replay = std::make_unique<ReferenceReplay>();
        series.gradient = evaluate(order, series.replay.get());
        series.unresolved_insertions = tape->unresolved_insertions;
        const auto closed = pressure_path(order, series.gradient);
        series.pressure.assign(closed.c.begin(), closed.c.begin() + order + 1);
        for (std::size_t k = 1; k <= order; ++k)
            work.pressure_residual = std::max(work.pressure_residual, std::abs(closed.c[k] - (k == 1 ? dp : 0.0))
                / std::max(std::abs(p), std::abs(pv * series.path[k][1])));
        if (columns && factorization) {
            series.gradient_error.resize(series.gradient.size());
            std::vector<std::vector<double>> path{point, std::vector<double>(point.size()),
                std::vector<double>(point.size())};
            PropertyActionDiagnostics adjoints;
            try {
                const auto radius = [&](std::size_t k) {
                    ++adjoints.directional_paths;
                    return coefficient_error(*tape, path, k, *factorization, parameters_, adjoints, workspace.counters.reverse);
                };
                for (std::size_t i = 1; i < physical; ++i) {
                    if (i != 1 && !nu[i - 2]) continue;
                    const double h = i == 1 ? v : 1.0;
                    path[1].assign(point.size(), 0.0);
                    path[1][i] = h;
                    const auto index = i * (order + 1) + order;
                    series.gradient_error[index] = radius(1) / h;
                    if (order) {
                        // [t²]F(q' + h e_i) - [t²]F(q' - h e_i) = 2h (H q')_i.
                        path[1] = series.path[1];
                        path[1][i] += h;
                        const double plus = radius(2);
                        path[1][i] = series.path[1][i] - h;
                        series.gradient_error[index - 1] = (plus + radius(2)) / (2 * h);
                    }
                }
                series.error_cause = adjoints.site_adjoint_error("reference");
            } catch (const std::exception& failure) {
                series.error_cause = detail::reference_failure(failure);
            }
            work.add_work(adjoints);
        }
        workspace.counters.maximum_energy_order = std::max(workspace.counters.maximum_energy_order, order + 1);
    }
    const auto& series = cached ? *cached : evaluated;
    out.diagnostics = series.diagnostics;
    for (auto i : series.unresolved_insertions) if (nu[i] != 0) {
        out.status = PropertyActionStatus::SupportChange;
        return out;
    }
    if (cached) {
        out.diagnostics.site_factorizations = out.diagnostics.site_solves = out.diagnostics.pressure_factorizations
            = out.diagnostics.pressure_solves = out.diagnostics.recordings = out.diagnostics.directional_paths
            = out.diagnostics.forward_sweeps = 0;
    }
    Taylor<4> volume;
    for (std::size_t k = 0; k <= order; ++k) volume.c[k] = series.path[k][1];
    const auto log_volume = scalar_log(volume);
    const double net = std::accumulate(nu.begin(), nu.end(), 0.0);
    ReferenceTaylorError column_floor;
    for (std::size_t k = 0; k <= order; ++k) {
        const auto index = [&](std::size_t i) { return i * (order + 1) + order - k; };
        double mu = 0.0, magnitude = 0.0, inner = 0.0;
        std::size_t products = 0;
        for (std::size_t i = 0; i < nu.size(); ++i) if (nu[i] != 0.0) {
            const double product = nu[i] * series.gradient[index(i + 2)];
            mu += product;
            if (columns) {
                ++products;
                magnitude += std::abs(product) + std::abs(nu[i] * log_volume.c[k]);
                if (!series.gradient_error.empty()) inner += std::abs(nu[i]) * series.gradient_error[index(i + 2)];
            }
        }
        const double gauge = net * log_volume.c[k], scale = std::pow(series.norm, k);
        out.contraction.push_back((mu - gauge) * scale);
        out.volume.push_back(volume.c[k] * scale);
        if (columns) {
            // Dot product, net stoichiometry, log(v) or v'/v, gauge product, subtraction and rescaling.
            const double m = (2 * products + nu.size() + 4) * std::numeric_limits<double>::epsilon();
            column_floor.fixed[k] = (inner + m / (1 - m) * magnitude) * scale;
            const auto pressure_floor = [&](std::size_t j, double rt, double density) {
                const auto ix = 2 * order + 1 - j;
                const double site = series.gradient_error.empty() ? 0.0 : series.gradient_error[ix];
                return properties::pressure_roundoff(rt, density, series.gradient[ix]) + rt * site;
            };
            const double rho = 1 / v, rt = GAS_CONSTANT_J_PER_MOL_K * t;
            column_floor.pressure_floor[k] = !k ? pressure_floor(0, rt, rho)
                : (pressure_floor(1, rt, -volume.c[1] * rho * rho) +
                   pressure_floor(0, GAS_CONSTANT_J_PER_MOL_K * std::abs(series.path[1][0]), rho)) * scale;
        }
    }
    if (error) {
        error->cause = series.error_cause;
        if (error->cause.empty()) error->cause = out.diagnostics.site_adjoint_error("reference");
        if (error->cause.empty()) try {
            *error = reference_error(*this, series, x, nu, dilute, checked_roots, out.contraction);
            error->temperature_coefficient = order ? d.temperature : 0.0;
            // Reaction columns also cover cancellation between distinct insertion components.
            if (columns) for (std::size_t k = 0; k <= order; ++k) {
                if (!std::isfinite(column_floor.fixed[k]) || !std::isfinite(column_floor.pressure_floor[k]))
                    throw std::runtime_error("nonfinite reference column estimate");
                error->fixed[k] = std::max(error->fixed[k], column_floor.fixed[k]);
                error->pressure_floor[k] = std::max(error->pressure_floor[k], column_floor.pressure_floor[k]);
            }
        } catch (const std::exception& failure) {
            error->cause = detail::reference_failure(failure);
        }
    }
    if (out.diagnostics.association_residual > policy::ASSOCIATION_ACTION_RESIDUAL.value)
        out.status = PropertyActionStatus::AssociationResidual;
    else if (!all_finite(out.contraction) || !all_finite(out.volume)) out.status = PropertyActionStatus::Nonfinite;
    if (batch && !cached && out.status == PropertyActionStatus::Available && !out.diagnostics.first_numerical_failure) {
        auto preparation = std::make_shared<const ReferenceTaylorPreparation>(std::move(evaluated));
        std::lock_guard lock(batch->mutex);
        batch->paths.try_emplace(std::move(key), std::move(preparation));
    }
    return out;
}

static std::optional<properties::PressurePoint> direct_pressure_replay(const HelmholtzModel& model, double t,
    const std::vector<double>& x, const properties::PressurePoint& sample, std::optional<core::Convergence>& failure) {
    if (!properties::pressure_publication_replay(sample, GAS_CONSTANT_J_PER_MOL_K * t, model.solver_options().value(policy::density)))
        return {};
    try {
        auto endpoint = properties::wider_pressure(model, t, sample.density, x);
        core::retain_first(failure, endpoint.first_numerical_failure);
        return endpoint;
    } catch (const std::runtime_error& error) {
        core::retain_failure(failure, error, "wider direct-density pressure");
        return {};
    }
}

struct HelmholtzModel::PressureActionCenter {
    enum class Fugacity { Coefficient, Reduced };
    explicit PressureActionCenter(Fugacity basis = Fugacity::Coefficient) : fugacity(basis) {}
    Fugacity fugacity;
    std::optional<double> replayed_pressure;
    double density = 0.0;
    PreparedPoint point;
    std::optional<core::Convergence> refusal;
    std::unique_ptr<AssociationJacobian> factorization;
    std::map<TaylorKey, TaylorPath> paths;
};

PropertyActionBatch HelmholtzModel::directional_actions(detail::HelmholtzWorkspace& workspace, double t, double rho, const std::vector<double>& x,
    const std::vector<PropertyObservable>& observables, const std::vector<DensityActionDirection>& directions,
    const DensityRoot* root, const std::vector<double>& dp, double pressure, PressureActionCenter* shared,
    AbsentIdealMixing mixing) const {
    using Status = PropertyActionStatus;
    std::array<bool, 5> ideal{}, residual{};
    const auto count = directions.size();
    using O = PropertyObservable;
    std::vector<PropertyActionResult> rows;
    bool need_pressure = false, need_mass = false, need_slope = false;
    for (auto observable : observables) {
        const auto kind = property_index(observable);
        if (is_ideal(observable) || is_total(observable) || thermal_response(observable)) ideal[kind] = true;
        if (is_caloric(observable) && !is_ideal(observable)) residual[kind] = true;
        if (observable == O::TotalGibbs) ideal[0] = residual[0] = residual[2] = true;
        if (thermal_response(observable)) residual[3] = true;
        if (observable == O::SpeedOfSound) need_mass = ideal[4] = residual[4] = true;
        if ((!root && observable == O::Pressure) || observable == O::CompressibilityFactor) need_pressure = true;
        if (!is_ideal(observable) && kind == 3) need_slope = true;
        const auto components = is_fugacity(observable) ? x.size() : 1;
        for (std::size_t i = 0; i < components; ++i)
            rows.push_back({observable, is_fugacity(observable) ? std::optional{i} : std::nullopt, {}, {},
                Status::Available, count + (is_heat_capacity(observable) ? 2 : 1)});
    }
    const bool fugacity = std::any_of(rows.begin(), rows.end(), [](const auto& row) { return row.component.has_value(); });
    const bool need_ideal = std::any_of(ideal.begin(), ideal.end(), [](bool v) { return v; });
    const bool need_residual = need_pressure || need_slope || fugacity || std::any_of(residual.begin(), residual.end(), [](bool v) { return v; });
    const bool close_density = root && root->convergence.stop == core::Stop::converged &&
        (need_residual || ideal[2] || observables.empty() || count > 1);
    const bool ion_free = parameters_.electrolyte_form.declared() && !detail::charged_support(x, parameters_);
    bool undefined_insertion = ion_free;
    for (std::size_t i = 0; undefined_insertion && i < x.size(); ++i)
        if (x[i] > 0.0 && dielectric_solvent_component(i, parameters_)) undefined_insertion = false;

    bool mass_available = true, mass_direction = true;
    if (need_mass) for (std::size_t i = 0; i < x.size(); ++i) {
        if (parameters_.molar_mass_kg_per_mol[i] > 0.0) continue;
        if (x[i] > 0.0) mass_available = false;
        for (const auto& d : directions) if (d.composition[i] != 0.0) mass_direction = false;
    }
    IdealIntervals intervals;
    auto ideal_status = Status::MissingThermochemistry;
    bool endpoint = false;
    if (need_ideal && thermochemistry()) {
        intervals = select_ideal_intervals(*thermochemistry(), t);
        const auto present = [&](std::size_t i) { return x[i] > 0.0; };
        const auto required = [&](std::size_t i) { return present(i) || std::any_of(directions.begin(), directions.end(),
            [i](const auto& d) { return d.composition[i] != 0.0; }); };
        const auto coverage = ideal_coverage(*thermochemistry(), intervals, required);
        if (coverage == ThermochemistryStatus::Available) {
            ideal_status = Status::Available;
            for (std::size_t i = 0; i < intervals.size(); ++i)
                if (required(i) && (t == intervals[i]->lower || t == intervals[i]->upper)) endpoint = true;
        } else {
            if (coverage == ThermochemistryStatus::OutsideInterval) ideal_status = Status::OutsideInterval;
            if (ideal_coverage(*thermochemistry(), intervals, present) != ThermochemistryStatus::Available) intervals.clear();
        }
    }

    const auto point = action_point(*this, t, 1.0 / rho, x);
    core::AssociationObservations observations(true);
    PressureActionCenter local;
    auto& center = shared ? *shared : local;
    const bool fresh = !core::bitwise_equal(center.density, rho);
    const bool direct_pressure = fresh && !root && !parameters_.ideal_gas && (need_pressure || fugacity);
    const bool stationary = parameters_.site_pathway.empty() && parameters_.site_correction.empty();
    double gradient_floor = 0.0;
    if (fresh) {
        center = PressureActionCenter(center.fugacity);
        center.density = rho;
        try {
            center.point = prepare(*this, t, rho, x, workspace.evaluation, need_residual || close_density);
            observations.drain(center.point.diagnostics.site_conditioning);
            center.factorization = association_factorization(parameters_, rho, center.point.sites,
                workspace.evaluation.association.delta, x, center.point.status, center.point.diagnostics, solver_options_);
            // Nonstationary sites need the mixed site derivatives in the State error estimate.
            if (direct_pressure && !stationary && center.point.status == Status::Available)
                gradient_floor = evaluate_point(workspace, t, 1.0 / rho, x, DerivativeOrder::StateHessian).gradient_floor;
        } catch (const core::ConvergenceFailure& failure) {
            center.refusal = failure.record;
            retain_density_failure(center.point.diagnostics.first_numerical_failure, failure, "density action association");
            center.point.status = Status::CentralPropertyUnavailable;
        }
    }
    auto work = center.point.diagnostics;
    const SweepDiagnostics count_sweeps{workspace.counters, work};
    if (!fresh) work.site_factorizations = 0;
    const auto association_status = center.point.status;
    const bool available = association_status == Status::Available;
    const bool tape_residual = (need_residual || close_density) && !center.refusal;
    const bool ion_free_insertion = tape_residual && ion_free && !undefined_insertion;
    work.recordings = (tape_residual || !intervals.empty()) && ensure_tape(workspace, point, center.point.sites,
        predicate_signature(t, x, !intervals.empty()), intervals,
        thermochemistry() ? thermochemistry()->standard_pressure : 0.0, tape_residual, ion_free_insertion);
    if (work.recordings) center.paths.clear();
    if (tape_residual || !intervals.empty()) workspace.tape->site_values = center.point.sites;
    work.thermal_evaluations = std::count_if(intervals.begin(), intervals.end(), [](auto interval) { return interval != nullptr; });

    std::vector<ActionDirection> motion;
    std::vector<double> scale(count, 1.0);
    const auto normalize = [&](ActionDirection& d) {
        double norm = std::max(std::abs(d.temperature) / t, std::abs(d.molar_density) / rho);
        for (double value : d.composition) norm = std::max(norm, std::abs(value));
        for (std::size_t a = 0; a < d.parameter.size(); ++a)
            norm = std::max(norm, std::abs(d.parameter[a]) / std::max(1.0, std::abs(point[2 + x.size() + a])));
        if (!(norm > 0.0 && std::isfinite(norm))) return 1.0;
        norm = std::exp2(std::round(std::log2(norm)));
        d.temperature /= norm;
        d.molar_density /= norm;
        for (auto& value : d.composition) value /= norm;
        for (auto& value : d.parameter) value /= norm;
        return norm;
    };
    for (const auto& d : directions) {
        motion.push_back({d.temperature, d.molar_density, d.composition, project_parameters(*this, d.parameter)});
        scale[motion.size() - 1] = normalize(motion.back());
    }
    const auto support = composition_motion(*this, x, motion);
    const bool multipole = !parameters_.dipole_count.empty() || !parameters_.quadrupole_count.empty();
    const auto& insertions = support.neutral_insertions;
    const bool single = tape_residual && single_dq_insertion(*workspace.tape, insertions);
    auto smooth_support = multipole && !insertions.empty() && !single ? Status::SupportChange : Status::Available;
    std::vector<std::size_t> moving_chains;
    if (multipole) for (std::size_t a = 0; a < active_.size(); ++a) {
        if (active_[a].family != ParameterFamily::SegmentCount
            || std::none_of(motion.begin(), motion.end(), [a](const auto& d) { return d.parameter[a] != 0; })) continue;
        require_smooth_column(parameters_, active_[a], x, insertion_mask(x.size(), insertions));
        moving_chains.push_back(a);
    }
    const bool undefined_mixing = std::any_of(parameters_.cation_mixing.begin(), parameters_.cation_mixing.end(),
        [&](const auto& term) {
            const auto& term_indices = term.participants;
            return term.kernel == IonMixingKernel::Legacy && term.dry(x) && std::any_of(motion.begin(), motion.end(), [&](const auto& d) {
                return (x[term_indices[1]] == 0.0 && d.composition[term_indices[1]] != 0.0)
                    || (x[term_indices[2]] == 0.0 && d.composition[term_indices[2]] != 0.0);
            });
        });
    // At the ion-free face the screening energy starts at I^(3/2) and its ion amount partial at sqrt(I).
    // Two ionic labels hit the singular curvature of the pressure and residual energy.
    const bool transverse_mixing = ion_free && count >= 2 && support.ion_directions &&
        std::any_of(parameters_.cation_mixing.begin(), parameters_.cation_mixing.end(),
            [&](const auto& term) { return term.unsymmetrical(parameters_.charge_number); });
    const auto bond_admissible = [&](std::optional<std::size_t> component) {
        return detail::charged_bond_derivative_admissible(parameters_, x, count + component.has_value(), [&](std::size_t i) {
            return component == i || std::any_of(directions.begin(), directions.end(),
                [&](const auto& d) { return d.composition[i] != 0; });
        });
    };
    const bool singular_density = !bond_admissible({}) || transverse_mixing || (ion_free && support.ion_directions > 1)
        || (undefined_insertion && support.ion_directions) || undefined_mixing;
    const auto empty = [&] { return ActionDirection{0.0, 0.0, std::vector<double>(x.size()), std::vector<double>(active_.size())}; };
    std::vector<std::size_t> ids(count);
    std::iota(ids.begin(), ids.end(), 0);
    const auto radial = motion.size();
    motion.push_back(empty());
    motion.back().molar_density = rho;
    require(!fugacity || motion.size() + x.size() < sizeof(Mask) * CHAR_BIT, "direction count");
    const auto units = motion.size();
    for (std::size_t i = 0; fugacity && i < x.size(); ++i) {
        motion.push_back(empty());
        motion.back().composition[i] = 1;
    }

    PropertyActionBatch out;
    out.solver_options = solver_options_;
    double slope = root ? root->pressure_density_derivative : 0.0;
    std::vector<std::optional<Jet>> projected(rows.size());
    bool zero = false;
    bool singular_ion_fugacity = ion_free && support.ion_directions;
    if (close_density && !available) {
        out.density_status = association_status;
        out.density_convergence = center.refusal;
    }
    const auto energy_limit = tape_residual && count >= 3 ? mixing_energy_order(parameters_, point) : maximum_energy_order;
    if (tape_residual || !intervals.empty()) {
        const auto* factor = available ? center.factorization.get() : nullptr;
        TaylorProjection series{*workspace.tape, point, motion, rho, factor,
            center.point.association ? &*center.point.association : nullptr, work, {}, center.paths, energy_limit};
        std::vector<double> volume_sites;
        if (direct_pressure && factor && stationary) series.volume_sites = &volume_sites;
        const auto eos = [&](const auto& labels) {
            const auto [temperature, density] = series.coordinates(labels);
            return pressure_value(temperature, density, series.partial(labels, 0, 1));
        };
        Jet densities{{rho}, Mask{1} << count};
        if (close_density && available && slope > 0.0 && std::isfinite(slope)) {
            const auto base = series.project([&] {
                std::vector<double> known;
                for (auto i : ids) known.push_back(eos(std::vector<std::size_t>{i}).back());
                return known;
            });
            // Renormalize lifted directions before polarization, which also uses relative T and V labels.
            for (auto i : ids) {
                auto d = motion[i];
                d.molar_density = close_pressure_coefficient(slope, dp[i] / scale[i], base[i], work);
                scale[i] *= normalize(d);
                densities.c[Mask{1} << i] = d.molar_density;
                out.density_action.push_back(d.molar_density * scale[i]);
                ids[i] = motion.size();
                motion.push_back(std::move(d));
            }
            out.molar_density = rho;
            out.density_status = singular_density ? Status::IonicInsertion : smooth_support;
        } else if (close_density && available) out.density_status = Status::PressureSingular;
        zero = std::any_of(ids.begin(), ids.end(), [&](auto i) {
            const auto& d = motion[i];
            const auto nonzero = [](const auto& v) { return std::any_of(v.begin(), v.end(), [](double a) { return a != 0.0; }); };
            return d.temperature == 0.0 && d.molar_density == 0.0 && !nonzero(d.composition) && !nonzero(d.parameter);
        });
        const bool mixed = out.molar_density && count > 1;
        if (mixed && fugacity && ion_free_insertion && support.ion_directions == 1 && count == 2) {
            // Ion ln(phi) has a sqrt(I) term with amplitude proportional to sqrt(rho/(T*epsilon)^3).
            // A tangent that leaves this amplitude stationary removes the singularity from the mixed action.
            const auto tangent = ids[1 - support.ionic_direction];
            const auto dielectric = series.project([&] {
                return series.partial({tangent}, 0, 0, workspace.tape->contribution_offset + detail::HelmholtzTape::Permittivity);
            });
            const auto& d = motion[tangent];
            const double twice_log_amplitude = d.molar_density / rho
                - 3.0 * (d.temperature / t + dielectric.back() / dielectric.front());
            singular_ion_fugacity = twice_log_amplitude != 0.0;
        }
        const auto values = [&](const std::vector<std::size_t>& labels) {
            const auto [temperature, density] = series.coordinates(labels);
            const Jet volume = density.inverse();
            const auto phi = [&](std::size_t k, std::size_t j) { return series.partial(labels, k, j); };
            auto need = residual;
            if (!tape_residual) need.fill(false);
            else if (!available) need[3] = need[4] = false;
            auto vt = temperature.constant(0.0), vp = vt, pt = vt;
            bool stable = false;
            if (need_slope && available && tape_residual) {
                const auto pv = pressure_volume(temperature, density, phi(0, 2));
                if (!root) slope = -pv.front() / (rho * rho);
                stable = series.planning || (std::isfinite(pv.front()) && pv.front() < 0.0);
                if (stable) {
                    vp = pv.inverse();
                    pt = pressure_temperature(temperature, density, phi(0, 1), phi(1, 1));
                    vt = -1.0 * pt * vp;
                } else need[3] = false;
            }
            const auto thermal = residual_calorics(temperature, volume, phi, need, pt, vp);
            std::array<Jet, 5> ideal_values{};
            for (std::size_t k = 0; k < ideal.size(); ++k) if (ideal[k] && !intervals.empty())
                ideal_values[k] = series.partial(labels, 0, 0, workspace.tape->ideal_offset + k);
            auto z = temperature.constant(0.0);
            if (tape_residual && (need_pressure || (fugacity && !root))) {
                const auto fv = phi(0, 1);
                z = (volume * fv - 1.0) * -1.0;
                if (direct_pressure && available) {
                    // The central relative-volume path already carries Phi_VV / (2 rho²) for any action.
                    const double vv = series.coefficient({0, 0, 1}, 2, 0);
                    if (!series.planning) {
                        const double rt = GAS_CONSTANT_J_PER_MOL_K * t;
                        if (series.volume_sites) {
                            const auto& c = center.point.convergence;
                            const auto& sites = center.point.sites;
                            gradient_floor = rho * site_gradient_sensitivity(parameters_, x, sites, volume_sites.data() + sites.size())
                                * std::max(c.residual, c.floor.value_or(0.0));
                        }
                        const double site = rt * gradient_floor;
                        const properties::PressurePoint sample{rho, pressure_value(t, 1.0 / volume.front(), fv.front()),
                            rt * (1 + 2 * vv), 0, properties::pressure_roundoff(rt, rho, fv.front()) + site, site, {}, {}};
                        if (const auto endpoint = direct_pressure_replay(*this, t, x, sample, work.first_numerical_failure))
                            center.replayed_pressure = endpoint->pressure;
                        center.point.diagnostics.first_numerical_failure = work.first_numerical_failure;
                    }
                }
                if (center.replayed_pressure) z.c[0] = *center.replayed_pressure / (rho * (GAS_CONSTANT_J_PER_MOL_K * t));
                if (root && root->pressure_replayed)
                    z.c[0] = root->pressure_closure.achieved_pressure_pa / (rho * GAS_CONSTANT_J_PER_MOL_K * t);
            }
            std::vector<std::optional<Jet>> results;
            for (const auto& row : rows) {
                const auto o = row.observable;
                const auto k = property_index(o);
                std::optional<Jet> value;
                if (row.component) {
                    if (available && tape_residual) {
                        auto shifted = labels;
                        shifted.push_back(units + *row.component);
                        const auto mu = series.partial(shifted, 0, 0);
                        value = temperature.constant(0.0);
                        std::copy_n(mu.c.begin() + value->size, value->size, value->c.begin());
                        if (!root) {
                            if (z.front() > 0.0) *value = *value - z.log();
                            else value.reset();
                        }
                    }
                } else if (o == O::Pressure || o == O::CompressibilityFactor) {
                    if (tape_residual) {
                        value = o == O::Pressure ? GAS_CONSTANT_J_PER_MOL_K * temperature * density * z : z;
                        if (o == O::Pressure && center.replayed_pressure) value->c[0] = *center.replayed_pressure;
                    }
                } else if (o == O::TotalGibbs) {
                    if (need[0] && need[2] && !intervals.empty())
                        value = (thermal[0] + ideal_values[0]) - temperature * (thermal[2] + ideal_values[2]);
                } else if (thermal_response(o)) {
                    if (stable && !intervals.empty()) {
                        const auto cp = thermal[3] + ideal_values[3];
                        if (cp.front() > 0.0 && o == O::JouleThomsonCoefficient)
                            value = (temperature * vt - volume) / cp;
                        if (cp.front() > 0.0 && o == O::SpeedOfSound && mass_available) {
                            const auto cv = thermal[4] + ideal_values[4];
                            auto mass = temperature.constant(0.0);
                            const auto& m = parameters_.molar_mass_kg_per_mol;
                            mass.c[0] = std::inner_product(x.begin(), x.end(), m.begin(), 0.0);
                            for (std::size_t a = 0; a < labels.size(); ++a) {
                                const auto& dx = motion[labels[a]].composition;
                                mass.c[Mask{1} << a] = std::inner_product(dx.begin(), dx.end(), m.begin(), 0.0);
                            }
                            if (cv.front() > 0.0) value = (-1.0 * cp / (cv * vp * density * density * mass)).sqrt();
                        }
                    }
                } else if (!is_caloric(o)) {
                    if (stable) {
                        if (o == O::IsothermalCompressibility) value = -1.0 * density * vp;
                        else if (o == O::IsobaricExpansivity) value = density * vt;
                        else value = o == O::MolarVolumeTemperatureDerivative ? vt : vp;
                    }
                } else if ((!is_ideal(o) || !intervals.empty()) && (!is_total(o) || !intervals.empty())
                    && (is_ideal(o) || need[k])) {
                    value = is_ideal(o) ? ideal_values[k] : thermal[k];
                    if (is_total(o)) *value = *value + ideal_values[k];
                }
                results.push_back(value);
            }
            return results;
        };
        projected = series.project([&] {
            auto result = values(ids);
            if (!mixed) return result;
            const auto p = eos(ids);
            const auto radial_values = values({radial});
            for (Mask mask = 1; mask < densities.size; ++mask)
                if (degree(mask) == 2) densities.c[mask] = series.planning ? 0.0
                    : close_pressure_coefficient(slope, 0.0, p.c[mask], work);
            double known = p.back();
            if (count == 3) for (std::size_t i = 0; i < count; ++i) {
                const std::vector<std::size_t> pair{ids[i], radial};
                const double d2 = densities.c[7 ^ (Mask{1} << i)] / rho;
                known += eos(pair).back() * d2;
                const auto cross = values(pair);
                for (std::size_t j = 0; j < result.size(); ++j)
                    if (result[j] && cross[j]) result[j]->c[result[j]->size - 1] += cross[j]->back() * d2;
            }
            if (count == 3 && !series.planning) densities.c[7] = close_pressure_coefficient(slope, 0.0, known, work);
            for (std::size_t j = 0; j < result.size(); ++j)
                if (result[j] && radial_values[j]) result[j]->c[result[j]->size - 1] += radial_values[j]->back() * densities.back() / rho;
            return result;
        });
        if (mixed) out.density_mixed_action = densities.back() * std::accumulate(scale.begin(), scale.end(), 1.0, std::multiplies<>());
        if (root && fugacity) {
            const auto correction = [&] {
                // ln(P phi / RT) = mu_res/RT + ln(rho). Cancel ln(P) before its curvature rounds.
                if (center.fugacity == PressureActionCenter::Fugacity::Reduced) return densities.log();
                auto [temperature, unused] = series.coordinates(ids);
                auto p = temperature.constant(pressure);
                for (std::size_t i = 0; i < count; ++i) p.c[Mask{1} << i] = dp[i] / scale[i];
                return -1.0 * (p / (GAS_CONSTANT_J_PER_MOL_K * temperature * densities)).log();
            }();
            for (std::size_t i = 0; i < rows.size(); ++i)
                if (rows[i].component && projected[i]) *projected[i] = *projected[i] + correction;
        }
    }
    if (single && workspace.tape->unresolved(insertions.front())) {
        smooth_support = Status::SupportChange;
        if (close_density) out.density_status = smooth_support;
    }
    const bool thermal_motion = std::any_of(directions.begin(), directions.end(), [](const auto& d) { return d.temperature != 0; });
    bool singular_entropy = false, singular_product = false;
    for (std::size_t i = 0; count && ideal[2] && i < x.size() && !singular_entropy; ++i) {
        if (x[i] != 0.0) continue;
        const auto tangent = [i](const auto& d) { return d.composition[i] == 0.0; };
        const auto first = std::find_if(directions.begin(), directions.end(), tangent);
        singular_entropy = first == directions.end();
        // In T x ln(x), one label can differentiate T while every other label inserts x.
        if (count > 1 && !singular_entropy && first->temperature != 0.0 &&
            std::none_of(first + 1, directions.end(), tangent)) singular_product = true;
    }
    const bool defect = work.association_residual > policy::ASSOCIATION_ACTION_RESIDUAL.value;
    const double product = std::accumulate(scale.begin(), scale.end(), 1.0, std::multiplies<>());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        auto& row = rows[i];
        const bool only_ideal = is_ideal(row.observable), thermal = only_ideal || is_total(row.observable) || thermal_response(row.observable);
        const auto kind = property_index(row.observable);
        auto& jet = projected[i];
        const bool ion_row = row.component && parameters_.charge_number[*row.component] != 0;
        if (row.component && tape_residual && workspace.tape->unresolved(*row.component)) {
            row.status = Status::SupportChange;
            jet.reset();
        } else if (row.component && (!bond_admissible(row.component) || (undefined_insertion && ion_row) || cation_mixing_insertion(parameters_, x, *row.component, ion_free))) {
            row.status = Status::IonicInsertion;
            jet.reset();
        } else if (thermal && ideal_status != Status::Available) row.status = ideal_status;
        else if (thermal && endpoint && thermal_motion) row.status = Status::ThermalBoundary;
        else if ((!only_ideal || (root && kind == 2)) &&
            (singular_density || (ion_row && singular_ion_fugacity))) row.status = Status::IonicInsertion;
        else if (thermal && kind == 2 && mixing == AbsentIdealMixing::Include &&
                 (singular_entropy || (row.observable == O::TotalGibbs && singular_product)))
            row.status = Status::SupportChange;
        else if (row.component && !x[*row.component] && ((single && *row.component != insertions.front())
            || std::any_of(moving_chains.begin(), moving_chains.end(),
                [&](auto a) { return insertion_corner(parameters_, active_[a], x, *row.component); })))
            row.status = Status::SupportChange;
        else if (smooth_support != Status::Available) row.status = smooth_support;
        else if ((!only_ideal || (root && kind == 2)) && (!available || defect))
            row.status = available ? Status::AssociationResidual : association_status;
        else if ((root || (!only_ideal && kind == 3)) && !(slope > 0.0 && std::isfinite(slope)))
            row.status = Status::PressureSingular;
        else if (row.observable == O::SpeedOfSound && (!mass_available || !mass_direction)) row.status = Status::MissingMolarMass;
        else if (!jet) row.status = Status::CentralPropertyUnavailable;
        else if (row.energy_order > (only_ideal ? maximum_energy_order : energy_limit)) row.status = Status::EnergyOrderUnavailable;
        if (jet && std::isfinite(jet->front())) row.value = jet->front();
        else if (jet) row.status = Status::Nonfinite;
        if (count && jet && row.status == Status::Available) {
            const double action = zero ? 0.0 : jet->back() * product;
            if (std::isfinite(action)) row.action = action;
            else row.status = Status::Nonfinite;
        }
        if (root && row.observable == O::Pressure) pressure_control(row, pressure, count, count ? dp.front() : 0.0);
        out.maximum_energy_order = std::max(out.maximum_energy_order, row.energy_order);
    }
    out.results = std::move(rows);
    if (defect && out.density_status == Status::Available) out.density_status = Status::AssociationResidual;
    if (!all_finite(out.density_action) || (out.density_mixed_action && !std::isfinite(*out.density_mixed_action)))
        out.density_status = Status::Nonfinite;
    if (out.density_status != Status::Available) {
        out.density_action.clear();
        out.density_mixed_action.reset();
    }
    if (root) {
        work.pressure_density_derivative = slope;
        work.pressure_residual = root->pressure_residual;
        work.stability_determinant = slope / (GAS_CONSTANT_J_PER_MOL_K * t);
        work.branch = root->branch;
        work.returned_branch = properties::reported_density_branch(root->density_side());
        work.stable_root_count = root->stable_root_count;
        core::retain_first(work.first_numerical_failure, root->first_numerical_failure, true);
    }
    workspace.counters.maximum_energy_order = std::max(workspace.counters.maximum_energy_order, std::min(energy_limit, out.maximum_energy_order));
    out.diagnostics = std::move(work);
    return association_result(std::move(out), observations);
}

PropertyActionBatch HelmholtzModel::density_actions(
    double temperature, double molar_density, const std::vector<double>& mole_fractions,
    const std::vector<PropertyObservable>& observables,
    const std::vector<DensityActionDirection>& directions, AbsentIdealMixing mixing
) const {
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    require_molar_density(molar_density);
    validate_composition(mole_fractions);
    require(!observables.empty(), "observables");
    validate_action_request(*this, observables, directions);
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    return directional_actions(workspace, temperature, molar_density, mole_fractions, observables, directions,
                               nullptr, {}, 0.0, nullptr, mixing);
}

namespace {
const char* action_unit(PropertyObservable o) {
    using O = PropertyObservable;
    if (is_caloric(o)) return property_kind(o) < 2 ? "J/mol" : "J/(mol*K)";
    switch (o) {
        case O::MolarVolumeTemperatureDerivative: return "m^3/(mol*K)";
        case O::MolarVolumePressureDerivative: return "m^3/(mol*Pa)";
        case O::Pressure: return "Pa";
        case O::IsothermalCompressibility: return "1/Pa";
        case O::IsobaricExpansivity: return "1/K";
        case O::SpeedOfSound: return "m/s";
        case O::JouleThomsonCoefficient: return "K/Pa";
        case O::TotalGibbs: return "J/mol";
        default: return "1";
    }
}

template<class D, class Evaluate>
DensePropertyActions<D> dense_actions(const std::vector<D>& axes, bool hessian, Evaluate evaluate) {
    const auto n = axes.size();
    require(n > 0, "axes");
    DensePropertyActions<D> out;
    out.axes = axes;
    for (std::size_t a = 0; a < n; ++a) {
        const auto first = evaluate(std::vector<D>{axes[a]});
        if (!a) {
            out.jacobian.resize(first.results.size());
            for (const auto& row : first.results) out.units.emplace_back(action_unit(row.observable));
            if (hessian) out.hessian.resize(first.results.size(),
                std::vector(n, std::vector<PropertyActionResult>(n)));
        }
        for (std::size_t i = 0; i < first.results.size(); ++i) out.jacobian[i].push_back(first.results[i]);
        if (hessian) for (std::size_t b = 0; b <= a; ++b) {
            const auto second = evaluate(std::vector<D>{axes[a], axes[b]});
            for (std::size_t i = 0; i < second.results.size(); ++i)
                out.hessian[i][a][b] = out.hessian[i][b][a] = second.results[i];
        }
    }
    return out;
}
}  // namespace

DenseDensityActions HelmholtzModel::density_derivatives(double t, double rho, const std::vector<double>& x,
    const std::vector<PropertyObservable>& observables, const std::vector<DensityActionDirection>& axes, bool hessian) const {
    core::Scope scope("density_derivatives");
    require(std::isfinite(t) && t > 0.0, "temperature");
    require_molar_density(rho);
    validate_electroneutrality(x);
    require(!observables.empty(), "observables");
    const detail::HelmholtzWorkspaceLease lease(*this);
    PressureActionCenter center;
    return dense_actions(axes, hessian, [&](const auto& directions) {
        validate_action_request(*this, observables, directions);
        return directional_actions(lease.get(), t, rho, x, observables, directions, nullptr, {}, 0.0, &center);
    });
}

DensePressureActions HelmholtzModel::pressure_derivatives(double t, double p, const std::vector<double>& x,
    DensityBranch branch, const std::vector<PropertyObservable>& observables,
    const std::vector<PressureActionDirection>& axes, bool hessian, std::optional<double> anchor) const {
    core::Scope scope("pressure_derivatives");
    validate_electroneutrality(x);
    require(!observables.empty(), "observables");
    const detail::HelmholtzWorkspaceLease lease(*this);
    PressureActionCenter center;
    std::optional<DensityRoot> root;
    return dense_actions(axes, hessian, [&](const auto& directions) {
        return pressure_action(lease.get(), t, p, x, branch, observables, directions, anchor, &root, &center);
    });
}

DensePressureActions HelmholtzModel::log_fugacity_amount_jacobian(double t, double p, const std::vector<double>& x,
    DensityBranch branch, double amount, std::optional<double> anchor) const {
    core::Scope scope("log_fugacity_amount_jacobian");
    validate_electroneutrality(x);
    return amount_jacobian(t, p, x, branch, amount, anchor, false);
}

DensePressureActions HelmholtzModel::amount_jacobian(double t, double p, const std::vector<double>& x,
    DensityBranch branch, double amount, std::optional<double> anchor, bool require_snapshot) const {
    require(std::isfinite(amount) && amount > 0.0, "phase amount in mol");
    require(std::isfinite(t) && t > 0.0, "temperature");
    require(std::isfinite(p) && p > 0.0, "pressure");
    const std::vector observables{PropertyObservable::LogFugacityCoefficient};
    auto resolved = pressure_action_root(t, p, x, branch, observables, 1, anchor);
    if (const auto* root = std::get_if<DensityRoot>(&resolved); require_snapshot && root) {
        if (const auto refusal = root->density_loop.snapshot_refusal(root->branch, root->molar_density, branch, parameters_, x))
            resolved = unavailable_pressure_action(std::runtime_error(*refusal), 1, x.size(), observables);
    }
    // Only these internally constructed columns may leave the electroneutral tangent space.
    std::vector<PressureActionDirection> axes(x.size());
    for (std::size_t j = 0; j < x.size(); ++j)
        for (std::size_t i = 0; i < x.size(); ++i)
            axes[j].composition.push_back(((i == j ? 1.0 : 0.0) - x[i]) / amount);
    const detail::HelmholtzWorkspaceLease lease(*this);
    PressureActionCenter center;
    auto out = dense_actions(axes, false, [&](const auto& directions) {
        if (const auto* failure = std::get_if<PropertyActionBatch>(&resolved)) return *failure;
        return pressure_action_at_root(lease.get(), t, p, x, observables,
            {{0.0, 0.0, directions.front().composition, {}}}, {0.0}, std::get<DensityRoot>(resolved), &center);
    });
    out.units.assign(x.size(), "1/mol");
    out.formal_ionic = std::any_of(parameters_.charge_number.begin(), parameters_.charge_number.end(),
        [](auto z) { return z != 0; });
    return out;
}

// EqID maxwell_stefan_factor. Only the amount Jacobian evaluates formal off-neutral directions.
ThermodynamicFactor HelmholtzModel::thermodynamic_factor(double t, double p, const std::vector<double>& x,
    DensityBranch branch, double amount, const std::vector<std::size_t>& dependent,
    const std::vector<std::vector<double>>& combinations) const {
    core::Scope scope("thermodynamic_factor");
    validate_electroneutrality(x);
    const auto n = x.size();
    const auto& z = parameters_.charge_number;
    const bool formal = dependent.size() == 1;
    require(std::all_of(x.begin(), x.end(), [](double v) { return v > 0; }), "factor requires positive support");
    require((formal || dependent.size() == 2) && dependent.size() < n
        && std::all_of(dependent.begin(), dependent.end(), [n](auto i) { return i < n; }), "factor dependent components");
    require(formal || z[dependent[0]] != z[dependent[1]], "dependent charges must differ");
    const std::vector<double> charge(z.begin(), z.end());
    for (const auto& v : combinations)
        require(v.size() == n && core::exact_zero_dot(v, charge), "factor combination must be charge neutral");
    const auto m = amount_jacobian(t, p, x, branch, amount, {}, true);
    require(!formal || !m.formal_ionic || combinations.empty(), "ionic combinations require a charge-neutral chart");
    ThermodynamicFactor out;
    out.basis = formal ? "fixed T,P mole fraction, normalization only, EOS single-ion gauge"
                       : "fixed T,P mole fraction, charge neutral, EOS single-ion gauge";
    out.dependent = dependent;
    out.chart.resize(n);
    out.eos_gauge_rows.resize(n);
    out.row_status.resize(n);
    out.neutral_actions.resize(combinations.size());
    out.neutral_status.resize(combinations.size());
    for (std::size_t j = 0; j < n; ++j) {
        if (std::find(dependent.begin(), dependent.end(), j) != dependent.end()) continue;
        out.axes.push_back(j);
        std::vector<double> b(n), d(n);
        close_composition_column(b, z, j, dependent);
        for (std::size_t i = 0; i < n; ++i) {
            out.chart[i].push_back(b[i]);
            auto status = PropertyActionStatus::Available;
            d[i] = b[i] / x[i];
            for (std::size_t k = 0; k < n; ++k) if (b[k] != 0) {
                const auto& entry = m.jacobian[i][k];
                if (entry.status != PropertyActionStatus::Available) { status = entry.status; break; }
                d[i] += amount * entry.action.value() * b[k];
            }
            if (!std::isfinite(d[i])) status = PropertyActionStatus::Nonfinite;
            out.row_status[i].push_back(status);
            out.eos_gauge_rows[i].push_back(status == PropertyActionStatus::Available
                ? std::optional<double>(x[i] * d[i]) : std::nullopt);
        }
        for (std::size_t r = 0; r < combinations.size(); ++r) {
            auto status = PropertyActionStatus::Available;
            double value = 0;
            for (std::size_t i = 0; i < n; ++i) if (combinations[r][i] != 0) {
                status = out.row_status[i].back();
                if (status != PropertyActionStatus::Available) break;
                value += combinations[r][i] * d[i];
            }
            if (!std::isfinite(value)) status = PropertyActionStatus::Nonfinite;
            out.neutral_status[r].push_back(status);
            out.neutral_actions[r].push_back(status == PropertyActionStatus::Available
                ? std::optional<double>(value) : std::nullopt);
        }
    }
    if (formal) for (auto i : out.axes) out.gamma.push_back(out.eos_gauge_rows[i]);
    return out;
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
        for (const auto o : observables)
            out.push_back({"observable " + std::to_string(static_cast<int>(o)), "unsupported_direction", {}});
        return out;
    }
    const auto exact = pressure_actions(temperature, pressure, x, branch, observables, {d});
    for (const auto& r : exact.results)
        out.push_back({"observable " + std::to_string(static_cast<int>(r.observable))
            + (r.component ? "[" + std::to_string(*r.component) + "]" : ""), "nonfinite", {}});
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
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    return pressure_action(workspace, temperature, pressure, mole_fractions, branch, observables, directions, anchor_density, nullptr, nullptr);
}

std::vector<PropertyActionBatch> HelmholtzModel::pressure_first_actions(
    double temperature, double pressure, const std::vector<double>& mole_fractions,
    DensityBranch branch, const std::vector<PropertyObservable>& observables,
    const std::vector<PressureActionDirection>& directions, std::optional<double> anchor_density, unsigned workers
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
    require(std::isfinite(temperature) && temperature > 0.0, "temperature");
    require(std::isfinite(pressure) && pressure > 0.0, "pressure");
    validate_composition(mole_fractions);
    const auto resolved = pressure_action_root(temperature, pressure, mole_fractions, branch, observables, 1, anchor_density);
    if (const auto* refusal = std::get_if<PropertyActionBatch>(&resolved)) {
        std::vector<PropertyActionBatch> batches(directions.size(), *refusal);
        for (std::size_t i = 0; i < directions.size(); ++i)
            for (auto& row : batches[i].results) if (row.observable == PropertyObservable::Pressure)
                pressure_control(row, pressure, 1, directions[i].pressure);
        return batches;
    }
    const auto& root = std::get<DensityRoot>(resolved);

    std::vector<PropertyActionBatch> batches(directions.size());
    core::parallel_for(directions.size(), workers, [&](std::size_t begin, std::size_t end) {
        const detail::HelmholtzWorkspaceLease lease(*this);
        PressureActionCenter center;
        auto* shared = end - begin > 1 ? &center : nullptr;
        for (auto i = begin; i < end; ++i) {
            const auto& d = directions[i];
            batches[i] = pressure_action_at_root(lease.get(), temperature, pressure, mole_fractions, observables,
                {{d.temperature, 0.0, d.composition, d.parameter}}, {d.pressure}, root, shared);
        }
    });
    return batches;
}

void HelmholtzModel::liquid_fugacity_actions(const State& state,
    const std::function<void(const PressureAction&)>& apply) const {
    const detail::HelmholtzWorkspaceLease lease(*this);
    PressureActionCenter center(PressureActionCenter::Fugacity::Reduced);
    const auto& closure = state.density_pressure_closure.value();
    std::optional root = DensityRoot{state.molar_density, closure.signed_residual_pa, state.pressure_density_derivative,
        state.stable_root_count, state.density_branch, state.density_convergence.value(), state.density_loop,
        state.first_numerical_failure, state.rank_records, closure};
    const std::vector observables{PropertyObservable::LogFugacityCoefficient};
    apply([&](const auto& directions) {
        return pressure_action(lease.get(), state.temperature, state.requested_pressure, state.composition,
            state.requested_density_branch, observables, directions, state.molar_density, &root, &center);
    });
}

void HelmholtzModel::pressure_actions(double T, double P, const std::vector<double>& x, DensityBranch branch,
    const std::vector<PropertyObservable>& observables, std::optional<double> anchor, PressureRootSlot* slot,
    const std::function<void(const PressureAction&)>& apply) const {
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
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
        // A keyed slot already owns the solved root for every direction at this point.
        auto batch = pressure_action(workspace, T, P, x, branch, observables, directions, anchor, root, &center);
        if (!slot && !anchor && batch.molar_density) {
            anchor = batch.molar_density;
            anchored_root.reset();
            root = &anchored_root;
        }
        return batch;
    });
}

PropertyActionBatch HelmholtzModel::pressure_action(
    detail::HelmholtzWorkspace& workspace,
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
    if (retained_root && *retained_root)
        return pressure_action_at_root(workspace, temperature, pressure, mole_fractions,
            observables, validation, pressure_directions, **retained_root, center);

    auto resolved = pressure_action_root(temperature, pressure, mole_fractions, branch,
        observables, directions.size(), anchor_density);
    if (auto* refusal = std::get_if<PropertyActionBatch>(&resolved)) {
        for (auto& row : refusal->results) if (row.observable == PropertyObservable::Pressure)
            pressure_control(row, pressure, directions.size(), directions.empty() ? 0.0 : directions.front().pressure);
        return std::move(*refusal);
    }
    const auto& root = std::get<DensityRoot>(resolved);
    if (retained_root) *retained_root = root;
    return pressure_action_at_root(workspace, temperature, pressure, mole_fractions,
        observables, validation, pressure_directions, root, center);
}

PropertyActionBatch HelmholtzModel::unavailable_pressure_action(const std::runtime_error& error,
    std::size_t count, std::size_t components, const std::vector<PropertyObservable>& observables) const {
    PropertyActionBatch batch;
    batch.maximum_energy_order = count + 2;
    for (const auto observable : observables)
        for (std::size_t i = 0; i < (is_fugacity(observable) ? components : 1); ++i)
            batch.results.push_back({observable,
                is_fugacity(observable) ? std::optional<std::size_t>(i) : std::nullopt,
                std::nullopt, std::nullopt, PropertyActionStatus::DensityUnavailable,
                count + (is_heat_capacity(observable) ? 2 : 1)});
    batch.density_status = PropertyActionStatus::DensityUnavailable;
    batch.solver_options = solver_options_;
    batch.density_message = error.what();
    retain_density_failure(batch.diagnostics.first_numerical_failure, error, "density closure");
    return batch;
}

std::variant<DensityRoot, PropertyActionBatch> HelmholtzModel::pressure_action_root(double temperature, double pressure,
    const std::vector<double>& mole_fractions, DensityBranch branch, const std::vector<PropertyObservable>& observables,
    std::size_t count, std::optional<double> anchor_density) const {
    const auto unavailable = [&](const std::runtime_error& error) {
        return unavailable_pressure_action(error, count, mole_fractions.size(), observables);
    };
    try {
        return solve_density(*this, temperature, pressure, mole_fractions, branch, anchor_density);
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
}

PropertyActionBatch HelmholtzModel::pressure_action_at_root(detail::HelmholtzWorkspace& workspace,
    double temperature, double pressure, const std::vector<double>& mole_fractions,
    const std::vector<PropertyObservable>& observables, const std::vector<DensityActionDirection>& directions,
    const std::vector<double>& pressure_directions, const DensityRoot& root, PressureActionCenter* center) const {
    if (root.convergence.stop != core::Stop::converged) {
        const core::ConvergenceFailure failure(root.convergence, root.first_numerical_failure);
        auto batch = root.convergence.stop == core::Stop::converged_to_floor && !observables.empty()
            ? directional_actions(workspace, temperature, root.molar_density, mole_fractions, observables, {}, &root, {}, pressure, center)
            : unavailable_pressure_action(failure, directions.size(), mole_fractions.size(), observables);
        batch.density_status = PropertyActionStatus::DensityUnavailable;
        batch.density_message = failure.what();
        for (auto& row : batch.results) {
            if (row.observable == PropertyObservable::Pressure)
                pressure_control(row, pressure, directions.size(), directions.empty() ? 0.0 : pressure_directions.front());
            else if (!directions.empty() && row.status == PropertyActionStatus::Available)
                row.status = PropertyActionStatus::DensityUnavailable;
        }
        batch.molar_density = root.molar_density;
        batch.density_convergence = root.convergence;
        batch.density_pressure_closure = root.pressure_closure;
        batch.diagnostics.pressure_residual = root.pressure_residual;
        batch.diagnostics.pressure_density_derivative = root.pressure_density_derivative;
        return batch;
    }
    auto batch = directional_actions(workspace, temperature, root.molar_density, mole_fractions,
        observables, directions, &root, pressure_directions, pressure, center);
    batch.molar_density = root.molar_density;
    batch.density_pressure_closure = root.pressure_closure;
    return batch;
}

NeutralPropertyDerivatives HelmholtzModel::neutral_property(
    double temperature, double molar_density, NeutralProperty property, DerivativeOrder order
) const {
    core::Scope scope("neutral_property");
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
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
    const auto energy = evaluate_point(workspace, temperature, volume, {1.0}, energy_order);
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
        workspace.tape->implicit_taylor(path, 2, nullptr, nullptr, &workspace.counters.forward);
        return coefficient_adjoint(*workspace.tape, 2, nullptr, work, workspace.counters.reverse);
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

StateBatch HelmholtzModel::states(const std::vector<double>& temperature, const std::vector<double>& input,
    const std::vector<std::vector<double>>& composition, bool at_pressure, DensityBranch branch, bool derived, unsigned workers,
    PartialHeatCapacities partial_heat_capacities) const {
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
    StateBatch result;
    result.components = parameters_.component_count();
    result.sites = parameters_.site_count();
    result.parameter_columns = result.components * active_.size();
    result.rows.resize(count); result.status.resize(count, StateStatus::Available); result.cause.resize(count);
    result.failure_record.resize(count); result.failure_first.resize(count);
    core::parallel_for(count, workers, [&](std::size_t begin, std::size_t end) {
        DensityScanCache scan;
        auto* scan_cache = fixed_isotherm ? &scan : nullptr;
        for (std::size_t k = begin; k < end; ++k) {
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
                    false, scan_cache, partial_heat_capacities)
                    : state(temperature[k], value, x, derived, true, false, partial_heat_capacities);
                const auto& row = *result.rows[k];
                if (row.density_convergence && row.density_convergence->stop != core::Stop::converged) {
                    const auto& record = *row.density_convergence;
                    result.status[k] = record.stop == core::Stop::converged_to_floor
                        ? StateStatus::PressurePrecisionLimited : StateStatus::ConvergenceError;
                    result.cause[k] = record.cause;
                    result.failure_record[k] = record;
                    result.failure_first[k] = row.first_numerical_failure;
                }
            } catch (const core::DeclarationError& e) { fail(StateStatus::DeclarationError, e, e.record);
            } catch (const core::ConvergenceFailure& e) { fail(StateStatus::ConvergenceError, e, e.record, e.first_numerical_failure);
            } catch (const DensityStructureError& e) { fail(StateStatus::DensityStructureError, e, e.first_numerical_failure, e.first_numerical_failure);
            } catch (const std::invalid_argument& e) { fail(StateStatus::ParameterError, e);
            } catch (const std::domain_error& e) { fail(StateStatus::DomainError, e);
            } catch (const std::runtime_error& e) { fail(StateStatus::EosError, e); }
        }
    });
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
    bool derived_properties, PartialHeatCapacities partial_heat_capacities
) const {
    return state(temperature, molar_density, mole_fractions, derived_properties, false, false, partial_heat_capacities);
}

double HelmholtzModel::pressure_density_slope(double t, double rho, double fvv) {
    return GAS_CONSTANT_J_PER_MOL_K * t * (1.0 + (fvv / rho) / rho);
}

bool HelmholtzModel::pure_volume_series(bool fixed) const {
    return parameters_.component_count() == 1 && !parameters_.ideal_gas && parameters_.charge_number[0] == 0
        && !local_field_permittivity(parameters_.permittivity_form) && parameters_.site_component.empty() && (fixed || active_.empty());
}

HelmholtzDerivatives HelmholtzModel::state_derivatives(detail::HelmholtzWorkspace& workspace, double t, double v, const std::vector<double>& x, bool fixed,
    detail::StateContributions* contributions) const {
    if (pure_volume_series(fixed) && x[0] == 1.0 && t * t == 0 && std::isfinite(v * v))
        throw std::runtime_error("nonfinite pure thermal derivatives");
    auto result = evaluate_point(workspace, t, v, x, fixed ? DerivativeOrder::FixedParameterStateHessian : DerivativeOrder::StateHessian);
    if (!contributions) return result;
    using Tape = detail::HelmholtzTape;
    contributions->values = workspace.tape->contribution_values();
    if (!parameters_.permittivity_form.declared()) return result;
    const auto& composition = workspace.evaluation.composition;
    const bool charged = detail::charged_support(composition, parameters_);
    double solvent_mass = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) if (dielectric_solvent_component(i, parameters_))
        solvent_mass += composition[i] * parameters_.molar_mass_kg_per_mol[i];
    if (charged && !ion_only_permittivity(parameters_.permittivity_form) && !(solvent_mass > 0.0 && std::isfinite(solvent_mass)))
        throw core::FluidDomainError("electrolyte state has no solvent mass");
    const double eps = contributions->values[Tape::Permittivity];
    if ((charged || solvent_mass != 0.0) && !(eps > 0.0 && std::isfinite(eps)))
        throw core::FluidDomainError("bulk relative permittivity is nonpositive");
    if (charged && born_charging(parameters_.electrolyte_form)) {
        const double rho = composition_total(x, parameters_) / v;
        const double q = local_field_permittivity(parameters_.permittivity_form)
            ? local_field_response(t, rho, composition, parameters_).q : 0;
        (void)born_contribution(t, rho, composition, parameters_, eps, q);
    }
    if (!fixed && !active_.empty() && eps != 0.0) {
        contributions->permittivity_gradient = workspace.tape->contribution_gradient(Tape::Permittivity, workspace.evaluation.weights);
        ++workspace.counters.reverse;
    }
    return result;
}

double State::caloric_on_basis(CaloricQuantity quantity, CaloricBasis basis, bool mass) const {
    core::Scope scope("caloric_on_basis");
    CaloricOffsets offsets;
    for (std::size_t i = 0; i < composition.size(); ++i) {
        const auto x = composition[i];
        if (x == 0.0) continue;
        const auto context = caloric_basis_context(i, basis, quantity);
        if (!thermochemistry_ || thermochemistry_->component_intervals[i].empty())
            throw std::invalid_argument(context + "missing thermal record");
        if (!ideal_interval(thermochemistry_->component_intervals[i], temperature))
            throw std::invalid_argument(context + "temperature outside thermal interval");
        const auto shift = caloric_offsets(*thermochemistry_, i, basis, quantity);
        offsets.enthalpy += x * shift.enthalpy;
        offsets.entropy += x * shift.entropy;
    }
    const auto read = [&](PropertyObservable property, double shift) {
        const auto value = caloric(property);
        if (!value) throw std::invalid_argument("total caloric unavailable on " + std::string(caloric_basis_name(basis)) + " basis");
        return *value + shift;
    };
    double value = 0.0;
    if (quantity != CaloricQuantity::Entropy) value = read(PropertyObservable::TotalEnthalpy, offsets.enthalpy);
    if (quantity == CaloricQuantity::Entropy) value = read(PropertyObservable::TotalEntropy, offsets.entropy);
    if (quantity == CaloricQuantity::Gibbs) value -= temperature * read(PropertyObservable::TotalEntropy, offsets.entropy);
    if (mass) {
        if (!molar_mass) throw std::invalid_argument("mass caloric requires the molar mass of every occupied species");
        value /= *molar_mass;
    }
    if (!std::isfinite(value)) throw std::invalid_argument("nonfinite caloric on " + std::string(caloric_basis_name(basis)) + " basis");
    return value;
}

std::optional<double> HelmholtzModel::state_pressure(double t, double rho, const std::vector<double>& x) const try {
    const detail::HelmholtzWorkspaceLease lease(*this);
    const auto d = evaluate_point(lease.get(), t, 1.0 / rho, x, DerivativeOrder::FixedParameterGradient);
    const double rt = GAS_CONSTANT_J_PER_MOL_K * t;
    const double p = pressure_value(t, rho, d.gradient[1]);
    if (!parameters_.ideal_gas && properties::pressure_cancellation(p,
            properties::pressure_roundoff(rt, rho, d.gradient[1]) + rt * d.gradient_floor))
        return properties::wider_pressure(*this, t, rho, x, &d.site_fractions).pressure;
    return p;
} catch (const std::runtime_error&) { return std::nullopt; }
catch (const std::invalid_argument&) { return std::nullopt; }

State HelmholtzModel::state(double t, double rho, const std::vector<double>& x, bool derived, bool admitted,
    bool fixed, PartialHeatCapacities partial_heat_capacities, const DensityRoot* root, properties::PressurePoint* pressure_sample) const {
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    using Status = PropertyActionStatus;
    core::Scope scope("state");
    core::AssociationObservations observations(true);
    if (!admitted) validate_composition(x);
    require_molar_density(rho);
    const double v = 1.0 / rho, r = GAS_CONSTANT_J_PER_MOL_K;
    detail::StateContributions terms;
    auto d = state_derivatives(workspace, t, v, x, fixed, &terms);
    const auto width = d.gradient.size(), nc = x.size(), columns = fixed ? 0 : active_.size();
    const auto h = [&](std::size_t a, std::size_t b) { return d.hessian[a * width + b]; };
    const double fv = d.gradient[1], fvv = h(1, 1), rt = r * t;
    double p = pressure_value(t, 1.0 / v, fv);
    double z = 1.0 - v * fv;
    double slope = pressure_density_slope(t, rho, fvv);
    const double site_error = rt * d.gradient_floor;
    const double uncertainty = parameters_.ideal_gas ? 0.0 : properties::pressure_roundoff(rt, rho, fv) + site_error;
    const properties::PressurePoint sample{rho, p, slope, 0, uncertainty, site_error, {}, {}};
    if (pressure_sample) *pressure_sample = sample;
    if (!parameters_.ideal_gas) {
        if (!root) {
            if (const auto endpoint = direct_pressure_replay(*this, t, x, sample, d.first_numerical_failure)) {
                p = endpoint->pressure;
                slope = endpoint->slope;
                z = p / (rho * rt);
            }
        } else if (root->pressure_replayed && properties::pressure_publication_replay(sample, rt, solver_options_.value(policy::density))) {
            p = root->pressure_closure.achieved_pressure_pa;
            slope = root->pressure_density_derivative;
            z = p / (rho * rt);
        }
    }
    const double pt = pressure_temperature(t, 1.0 / v, fv, h(0, 1)), pv = pressure_volume(t, rho, fvv);
    const bool stable = std::isfinite(slope) && slope > 0.0;
    const auto thermal = residual_calorics(t, v, [&](std::size_t nt, std::size_t nv) {
        if (nt + nv == 2) return h(nv == 2, nv != 0);
        return nt + nv ? d.gradient[nv] : d.value;
    }, {true, true, true, stable, true}, pt, stable ? 1.0 / pv : 0.0);
    State out;
    std::tie(out.model, out.temperature, out.composition) = std::tie(identity(), t, x);
    out.solver_options = solver_options_;
    out.rank_records = std::move(d.rank_records);
    out.first_numerical_failure = std::move(d.first_numerical_failure);
    auto& screening = msa_screening(parameters_.electrolyte_form) ? out.msa : out.debye_huckel;
    std::tie(out.hard_chain, out.dispersion, out.association, screening, out.born, out.dipolar,
        out.cation_mixing, out.bulk_relative_permittivity) = std::apply([](auto... x) { return std::make_tuple(x...); }, terms.values);
    out.residual_helmholtz = d.value;
    out.compressibility_factor = z;
    out.pressure = p;
    out.pressure_density_derivative = slope;
    out.molar_density = rho;
    out.site_fractions = std::move(d.site_fractions);
    if (!parameters_.pathway_weight.empty()) out.pathway_weight = pathway_weights(t, x, parameters_)[0];

    const auto key = [](const char* field, std::size_t i) { return std::string(field) + "[" + std::to_string(i) + "]"; };
    const auto optional = [&](const std::string& field, double value, Status cause = Status::Nonfinite) {
        if (cause == Status::Nonfinite && std::isfinite(value)) return std::optional(value);
        out.unavailable_properties.emplace_back(field, cause);
        return std::optional<double>{};
    };
    const auto mandatory = [&](const std::string& field, double value) {
        if (!std::isfinite(value)) throw std::runtime_error("nonfinite mandatory state property: " + field + state_coordinates(t, rho));
    };
    using Named = std::pair<const char*, double>;
    for (const auto& [name, value] : {Named{"hard_chain", out.hard_chain}, {"dispersion", out.dispersion},
        {"association", out.association}, {"debye_huckel", out.debye_huckel}, {"msa", out.msa}, {"born", out.born},
        {"dipolar", out.dipolar}, {"cation_mixing", out.cation_mixing}, {"residual_helmholtz", d.value},
        {"compressibility_factor", z}, {"pressure", out.pressure}, {"pressure_density_derivative", slope}})
        mandatory(name, value);
    if (parameters_.permittivity_form.declared()) mandatory("bulk_relative_permittivity", out.bulk_relative_permittivity);
    for (std::size_t i = 0; i < out.site_fractions.size(); ++i) mandatory(key("site_fractions", i), out.site_fractions[i]);
    const bool charged = detail::charged_support(x, parameters_);
    auto& mu = out.residual_chemical_potential_over_rt;
    mu.resize(nc);
    out.component_property_status.resize(nc, Status::Available);
    // The fixed-pressure reference uses the target; published EOS pressure retains the root residual.
    const double reference_pressure = root ? root->pressure_closure.target_pressure_pa : p;
    const double reference_z = root ? reference_pressure / (rt * rho) : z;
    const bool positive_z = reference_z > 0.0 && std::isfinite(reference_z);
    const double log_z = positive_z ? std::log(reference_z) : 0.0;
    const double log_p = positive_z ? std::log(reference_pressure) : 0.0;
    if (positive_z) {
        out.log_fugacity_coefficient.emplace(nc);
        out.fugacity_coefficient.emplace(nc);
        out.fugacity.emplace(nc);
        // Linear Z uses achieved EOS pressure (matching mu^r); log Z uses the target reference pressure.
        out.residual_gibbs = optional("residual_gibbs", rt * (d.value + ((z - 1.0) - log_z)));
    } else {
        for (const char* name : {"log_fugacity_coefficient", "fugacity_coefficient", "fugacity", "residual_gibbs"})
            out.unavailable_properties.emplace_back(name, Status::CentralPropertyUnavailable);
    }
    double mass = 0.0;
    bool physical_mass = true;
    for (std::size_t i = 0; i < nc; ++i) {
        if (x[i] > 0.0) {
            const double component_mass = parameters_.molar_mass_kg_per_mol[i];
            physical_mass = physical_mass && component_mass > 0.0;
            mass += x[i] * component_mass;
        }
        if (workspace.tape->unresolved(i)) {
            out.component_property_status[i] = Status::SupportChange;
            continue;
        }
        if (ionic_insertion_value(parameters_, x, i, charged)) {
            out.component_property_status[i] = Status::IonicInsertion;
            continue;
        }
        mandatory(key("residual_chemical_potential_over_rt", i), d.gradient[2 + i]);
        mu[i] = d.gradient[2 + i];
        if (!positive_z) continue;
        const double ln_phi = *mu[i] - log_z;
        auto& log_coefficient = (*out.log_fugacity_coefficient)[i];
        if (std::isfinite(ln_phi)) {
            log_coefficient = ln_phi;
            const double phi = std::exp(ln_phi);
            (*out.fugacity_coefficient)[i] = std::isfinite(phi) ? std::optional{phi}
                : optional(key("fugacity_coefficient", i), phi);
            // Evaluate the product independently: a representable fugacity can have an overflowing coefficient.
            const double f = x[i] == 0.0 ? 0.0 : std::exp(std::log(x[i]) + log_p + ln_phi);
            (*out.fugacity)[i] = std::isfinite(f) ? std::optional{f} : optional(key("fugacity", i), f);
        } else {
            for (const char* name : {"log_fugacity_coefficient", "fugacity_coefficient", "fugacity"})
                out.unavailable_properties.emplace_back(key(name, i), Status::Nonfinite);
        }
    }
    if (physical_mass && mass > 0.0) out.molar_mass = optional("molar_mass", mass);

    out.density_parameter_derivative.resize(columns);
    out.log_fugacity_parameter_derivative.resize(nc * columns);
    const bool dielectric = parameters_.permittivity_form.declared();
    if (dielectric) out.permittivity_parameter_derivative.resize(columns);
    const auto closure = !out.log_fugacity_coefficient ? Status::CentralPropertyUnavailable
        : stable ? Status::Nonfinite : Status::PressureSingular;
    for (std::size_t a = 0; a < columns; ++a) {
        const auto col = 2 + nc + a;
        const double va = -h(1, col) / (rho * rho + fvv);
        auto& density = out.density_parameter_derivative[a];
        density = optional(key("density_parameter_derivative", a), -rho * rho * va, closure);
        for (std::size_t i = 0; i < nc; ++i) {
            const auto k = i * columns + a;
            if (insertion_corner(parameters_, active_[a], x, i)) {
                out.unavailable_properties.emplace_back(key("log_fugacity_parameter_derivative", k), Status::SupportChange);
                continue;
            }
            out.log_fugacity_parameter_derivative[k] = optional(key("log_fugacity_parameter_derivative", k),
                density && mu[i] ? h(2 + i, col) + (h(2 + i, 1) - 1.0 / v) * va : NAN,
                mu[i] ? closure : out.component_property_status[i]);
        }
        if (!dielectric) continue;
        const double eps_a = density ? detail::pressure_permittivity_derivative(
            *this, t, rho, x, terms.permittivity_gradient, a, *density) : NAN;
        out.permittivity_parameter_derivative[a] = optional(key("permittivity_parameter_derivative", a), eps_a, closure);
    }
    const auto ideal = thermochemistry() ? evaluate_ideal_properties(*thermochemistry(), t, rho, x)
                                       : IdealPropertiesEvaluation{};
    if (thermochemistry()) {
        out.thermochemistry_ = {thermal_record_, &*thermochemistry()};
        out.thermochemistry_status = ideal.status;
    }
    for (std::size_t k = 0; k < thermal.size(); ++k) {
        const auto name = caloric_name(1, k);
        auto& residual = out.calorics[static_cast<std::size_t>(property_observable(1, k))];
        if (k == 3) residual = optional(name, thermal[k], stable ? Status::Nonfinite : Status::PressureSingular);
        else {
            mandatory(name, thermal[k]);
            residual = thermal[k];
        }
        if (!ideal.value) continue;
        const auto& f = *ideal.value;
        const std::array values{f.enthalpy, f.internal_energy, f.entropy, f.isobaric_heat_capacity, f.isochoric_heat_capacity};
        out.calorics[k] = optional(caloric_name(0, k), values[k]);
        if (residual)
            out.calorics[static_cast<std::size_t>(property_observable(2, k))] =
                optional(caloric_name(2, k), values[k] + *residual);
    }
    const auto entropy = out.caloric(PropertyObservable::TotalEntropy);
    out.total_helmholtz = out.free_energy(out.caloric(PropertyObservable::TotalInternalEnergy), entropy);
    out.total_gibbs = out.free_energy(out.caloric(PropertyObservable::TotalEnthalpy), entropy);
    observations.merge(out.rank_records);
    const bool capacities = partial_heat_capacities == PartialHeatCapacities::Include;
    if (!derived && !capacities) return out;

    const double vt = -pt / pv;
    if (stable) {
        out.isothermal_compressibility = optional("isothermal_compressibility", 1.0 / (rho * slope));
        out.isobaric_expansivity = optional("isobaric_expansivity", pt / (rho * slope));
    } else {
        for (const char* name : {"isothermal_compressibility", "isobaric_expansivity", "partial_molar_volume",
            "partial_molar_enthalpy", "partial_molar_entropy", "partial_molar_internal_energy"})
            out.unavailable_properties.emplace_back(name, Status::PressureSingular);
    }
    const double cp = out.caloric(PropertyObservable::TotalIsobaricHeatCapacity).value_or(0.0);
    const double cv = out.caloric(PropertyObservable::TotalIsochoricHeatCapacity).value_or(0.0);
    if (cp > 0.0) {
        out.joule_thomson_coefficient = optional("joule_thomson_coefficient", (t * vt - v) / cp);
        if (cv > 0.0 && out.isothermal_compressibility) {
            out.heat_capacity_ratio = optional("heat_capacity_ratio", cp / cv);
            out.isentropic_compressibility = optional("isentropic_compressibility", *out.isothermal_compressibility * cv / cp);
            if (out.molar_mass && out.heat_capacity_ratio)
                out.speed_of_sound = optional("speed_of_sound", std::sqrt(*out.heat_capacity_ratio * slope / *out.molar_mass));
        }
    }
    auto& volumes = out.partial_molar_volume.emplace(nc);
    auto& enthalpies = out.partial_molar_enthalpy.emplace(nc);
    auto& entropies = out.partial_molar_entropy.emplace(nc);
    auto& energies = out.partial_molar_internal_energy.emplace(nc);
    PressureActionCenter center;
    constexpr std::array capacity_names{"partial_molar_isobaric_heat_capacity", "partial_molar_isochoric_heat_capacity"};
    if (capacities) {
        out.partial_molar_isobaric_heat_capacity.emplace(nc);
        out.partial_molar_isochoric_heat_capacity.emplace(nc);
        if (!stable) for (const auto name : capacity_names)
            out.unavailable_properties.emplace_back(name, Status::PressureSingular);
    }
    for (std::size_t i = 0; stable && i < nc; ++i) {
        const auto refuse = [&](Status cause) {
            out.unavailable_properties.emplace_back(key("partial_molar_internal_energy", i), cause);
            if (capacities) for (const auto name : capacity_names)
                out.unavailable_properties.emplace_back(key(name, i), cause);
        };
        if (!mu[i]) { refuse(out.component_property_status[i]); continue; }
        const double fnt = h(2 + i, 0), fnv = h(2 + i, 1);
        volumes[i] = optional(key("partial_molar_volume", i), -r * t * (1.0 / v - fnv) / pv);
        if (!thermochemistry()) { refuse(Status::MissingThermochemistry); continue; }
        const auto& intervals = thermochemistry()->component_intervals[i];
        const auto* interval = ideal_interval(intervals, t);
        if (!interval) {
            const auto cause = intervals.empty() ? Status::MissingThermochemistry : Status::OutsideInterval;
            refuse(cause);
            for (const auto name : {"partial_molar_enthalpy", "partial_molar_entropy"})
                out.unavailable_properties.emplace_back(key(name, i), cause);
            continue;
        }
        if (!volumes[i]) { refuse(Status::Nonfinite); continue; }
        const auto p0 = thermochemistry()->standard_pressure;
        const auto ideal = evaluate_ideal_correlation(interval->correlation, t, p0);
        const double ln_phi_t = fnt + fnv * vt + 1.0 / t - vt / v;
        const double hi = ideal.h - r * t * t * ln_phi_t;
        if (out.caloric(PropertyObservable::IdealEnthalpy)) {
            enthalpies[i] = optional(key("partial_molar_enthalpy", i), hi);
            if (x[i] > 0) entropies[i] = optional(key("partial_molar_entropy", i),
                ideal.s - r * (std::log(x[i] * rho * r * t / p0) + *mu[i] + t * ln_phi_t));
        }
        const auto status = x[i] || single_dq_insertion(*workspace.tape, {i})
            ? Status::Available : residual_insertion_status(x, i);
        if (status != Status::Available) { refuse(status); continue; }
        energies[i] = optional(key("partial_molar_internal_energy", i), hi - p * *volumes[i]);
        if (!capacities) continue;
        auto& cps = *out.partial_molar_isobaric_heat_capacity;
        auto& cvs = *out.partial_molar_isochoric_heat_capacity;
        if (nc == 1) {
            cps[i] = out.caloric(PropertyObservable::TotalIsobaricHeatCapacity);
            cvs[i] = out.caloric(PropertyObservable::TotalIsochoricHeatCapacity);
            continue;
        }
        // At one mole, D_x v[e_i-x] = vbar_i-v. Reuse this pressure lift in the residual heat capacities.
        DensityActionDirection direction{0.0, rho * (1.0 - rho * *volumes[i]), x, {}};
        for (auto& dx : direction.composition) dx = -dx;
        direction.composition[i] += 1.0;
        const auto actions = directional_actions(workspace, t, rho, x,
            {PropertyObservable::ResidualIsobaricHeatCapacity, PropertyObservable::ResidualIsochoricHeatCapacity},
            {direction}, nullptr, {}, 0.0, &center);
        const auto capacity = [&](const char* name, double value, const PropertyActionResult& row) {
            if (!row.action) return optional(key(name, i), NAN, row.status);
            return optional(key(name, i), value + *row.value + *row.action);
        };
        cps[i] = capacity(capacity_names[0], ideal.cp, actions.results[0]);
        cvs[i] = capacity(capacity_names[1], ideal.cp - r, actions.results[1]);
    }
    return out;
}

// EqID: log_fugacity_coefficient_terms
LogFugacityTerms HelmholtzModel::log_fugacity_terms(double t, double rho, const std::vector<double>& x) const {
    using Tape = detail::HelmholtzTape;
    core::Scope scope("log_fugacity_terms");
    validate_electroneutrality(x);
    require_molar_density(rho);
    const bool implicit = !parameters_.site_pathway.empty() || !parameters_.site_correction.empty();
    const double v = 1.0 / rho, total = composition_total(x, parameters_);
    const detail::HelmholtzWorkspaceLease lease(*this);
    auto& workspace = lease.get();
    const auto center = evaluate_point(workspace, t, v, x, implicit ? DerivativeOrder::FixedParameterGradient : DerivativeOrder::Value);
    const auto values = workspace.tape->contribution_values();
    LogFugacityTerms out;
    const bool msa = msa_screening(parameters_.electrolyte_form), charged = detail::charged_support(x, parameters_);
    auto& screening = msa ? out.msa : out.debye_huckel;
    auto& inactive = msa ? out.debye_huckel : out.msa;
    std::array fields{&out.hard_chain, &out.dispersion, &out.association, &screening,
        &out.born, &out.dipolar, &out.cation_mixing};
    std::vector<double> sum(x.size());
    std::vector<bool> admitted;
    for (std::size_t i = 0; i < x.size(); ++i) admitted.push_back(!workspace.tape->unresolved(i) && !ionic_insertion_value(parameters_, x, i, charged));
    double fv = 0.0;
    for (std::size_t k = 0; k < fields.size(); ++k) {
        fields[k]->resize(x.size());
        const auto derivative = workspace.tape->contribution_gradient(static_cast<Tape::Contribution>(k), workspace.evaluation.weights);
        ++workspace.counters.reverse;
        fv += total * derivative[1];
        for (std::size_t i = 0; i < x.size(); ++i) if (admitted[i]) {
            const double mu = total * derivative[2 + i] + values[k];
            (*fields[k])[i] = mu;
            sum[i] += mu;
        }
    }
    inactive.resize(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) if (admitted[i]) {
        inactive[i] = 0.0;
        if (implicit) *out.association[i] += center.gradient[2 + i] - sum[i];
    }
    const double z = 1.0 - v * (implicit ? center.gradient[1] : fv);
    require(std::isfinite(z) && z > 0.0, "compressibility factor");
    out.log_compressibility_factor = std::log(z);
    return out;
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
    DensityBranch branch, std::optional<double> anchor_density, bool derived_properties, bool fixed_parameters,
    PartialHeatCapacities partial_heat_capacities) const {
    return state_at_pressure_cached(temperature, pressure, mole_fractions, branch, anchor_density, derived_properties,
        fixed_parameters, nullptr, partial_heat_capacities);
}

State HelmholtzModel::state_at_pressure_cached(
    double temperature,
    double pressure,
    const std::vector<double>& mole_fractions,
    DensityBranch branch,
    std::optional<double> anchor_density,
    bool derived_properties, bool fixed_parameters, DensityScanCache* scan, PartialHeatCapacities partial_heat_capacities
) const {
    core::Scope scope("state_at_pressure");
    auto root = solve_density(*this, temperature, pressure, mole_fractions, branch, anchor_density, nullptr, scan);
    properties::PressurePoint sample;
    const auto assemble = [&] {
        return state(temperature, root.molar_density, mole_fractions, derived_properties, true, fixed_parameters,
            partial_heat_capacities, &root, &sample);
    };
    auto result = assemble();
    const double rt = GAS_CONSTANT_J_PER_MOL_K * temperature, tolerance = solver_options_.value(policy::density);
    const auto publication_replay = [&] {
        return !parameters_.ideal_gas && properties::pressure_publication_replay(sample, rt, tolerance);
    };
    auto closure = properties::pressure_closure(sample, rt, pressure, tolerance);
    if (!parameters_.ideal_gas && !root.pressure_replayed && (publication_replay() || !closure.requested_tolerance_met)) {
        core::Scope publication("density_publication_replay");
        const auto evaluations = root.convergence.evaluations;
        root = solve_density(*this, temperature, pressure, mole_fractions, branch, anchor_density, nullptr, scan, true);
        root.convergence.evaluations += evaluations;
        result = assemble();
        closure = properties::pressure_closure(sample, rt, pressure, tolerance);
    }
    if (!root.pressure_replayed || !publication_replay()) {
        root.pressure_closure = closure;
        root.convergence.residual = std::abs(closure.signed_residual_pa) / (root.molar_density * rt);
        root.convergence.floor = sample.site_uncertainty / (root.molar_density * rt);
        root.convergence.amplification = root.molar_density * rt / sample.slope;
        root.convergence.stop = properties::classify_pressure(sample, closure, *root.convergence.criterion, rt,
            root.convergence.stop == core::Stop::budget_exhausted);
        if (closure.requested_tolerance_met) root.convergence.cause.clear();
        else {
            if (root.convergence.cause.empty()) root.convergence.cause = "published pressure does not meet the requested criteria";
            core::retain_first(root.first_numerical_failure, std::optional{root.convergence});
        }
    }
    result.requested_pressure = pressure;
    result.density_convergence = root.convergence;
    result.density_pressure_closure = root.pressure_closure;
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
    auto normalized = mole_fractions;
    if (local_field_permittivity(parameters_.permittivity_form)) {
        const double total = composition_total(normalized, parameters_);
        for (auto& fraction : normalized) fraction /= total;
    }
    const double coefficient = parameters_.ideal_gas ? 0.0
        : packing_fraction_from_geometry(1.0, normalized, parameters_, geometry.diameter);
    return detail::density_upper_bound(temperature, coefficient, normalized, geometry.sigma, parameters_);
}

std::vector<double> HelmholtzModel::active_parameter_values() const {
    std::vector<double> result;
    append_active_parameter_values(*this, result);
    return result;
}

SweepCounters HelmholtzModel::counters() const {
    core::Scope scope("counters");
    std::lock_guard lock(counters_mutex_);
    return counters_;
}

void HelmholtzModel::reset_counters() const {
    core::Scope scope("reset_counters");
    std::lock_guard lock(counters_mutex_);
    counters_ = {};
}

}  // namespace epcsaft
