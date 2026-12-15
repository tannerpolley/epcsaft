#pragma once
#include "core/bitwise_equal.hpp"
#include "core/retained.hpp"
#include "core/wider_scalar.hpp"
#include "core/export.hpp"
#include "core/trace.hpp"

#include "core/convergence.hpp"
#include "core/physical_constants.hpp"
#include "core/numerical_policy.hpp"
#include "core/parameters.hpp"
#include "core/scalar.hpp"
#include "contributions/association_plan.hpp"
#include "properties/parameter_families.hpp"
#include "properties/thermochemistry.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <deque>
#include <functional>
#include <mutex>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <stdexcept>
#include <tuple>
#include <variant>
#include <vector>

namespace epcsaft {

struct AssociationJacobian;
struct AssociationWorkspace;
namespace detail {
// Shared by document admission and direct native construction.
void admit_groups(Parameters& p);
void admit_charge_graph(const Parameters& p);
struct HelmholtzWorkspace;
class HelmholtzWorkspaceLease;
struct HelmholtzWorkspaceChecks;
struct StateContributions;
bool try_acquire_cppad_thread_slot();
std::size_t available_cppad_helper_slots(std::size_t limit);
}
// Reusable unseeded volume evaluations for one model, temperature and composition.
class DensityScanCache final {
    friend class HelmholtzModel;
    explicit DensityScanCache() = default;
public:
    struct Sample {
        Taylor<3> energy;
        double floor;
        std::optional<std::vector<double>> sites;
    };
    std::map<double, Sample> nodes;
};

EPC_API void density_conditioning(core::Convergence& record, double density, double derivative, bool final = false, const char* point_kind = "last_linearization");

using ParameterFamily = detail::ParameterFamily;
using ActiveParameter = detail::ActiveParameter;

// Phase Hessians differentiate only V, positive amounts and (unless isothermal) T; other
// gradient/Hessian entries and the floor's coordinates are uncomputed padding, not physical zeros.
// Dry cation-mixing transverse entries are defined zero storage, not physical insertion derivatives (full EOS 12).
// StateHessian keeps the full gradient and T, V and active-parameter Hessian columns.
enum class DerivativeOrder { Value, Gradient, PressureSlope, Hessian, PhaseHessian, IsothermalPhaseHessian, StateHessian, FixedParameterHessian, FixedParameterGradient, FixedParameterStateHessian, PhaseGradient, IsothermalPhaseGradient };

enum class NeutralProperty { ResidualHelmholtz, Pressure };

struct NeutralPropertyDerivatives final {
    double value = 0.0;
    std::vector<double> gradient;
    std::vector<double> hessian;
};

class HelmholtzModel;

template <typename Base>
struct HelmholtzDerivativeValues final {
    Base value = 0.0;
    std::vector<Base> gradient;
    std::vector<Base> hessian;
    Base volume_second_derivative = 0.0;
    // Per-order association residual floor; zero when no association sites are present.
    Base gradient_floor = 0.0;
    std::vector<Base> gradient_error;
    std::vector<Base> site_fractions;
    Eigen::MatrixXd site_sensitivity;
    std::function<void(const HelmholtzModel&, HelmholtzDerivativeValues&)> complete_hessian;
    std::vector<core::NumericalRank> rank_records;
    std::optional<core::Convergence> first_numerical_failure;
    std::optional<core::Convergence> association_refinement;  // wider replay's site refinement stop, else absent
};

using HelmholtzDerivatives = HelmholtzDerivativeValues<double>;

// Fixed-temperature pure-fluid projection of the shared volume series (EqID pure_isothermal_projection).
template <typename Base>
struct PureIsothermalValues final {
    HelmholtzDerivativeValues<Base> derivative;
    Base pressure = 0.0, chemical_potential_over_rt = 0.0, pressure_density_derivative = 0.0;
};

using PureIsothermal = PureIsothermalValues<double>;

struct SweepCounters final {
    std::size_t forward = 0;
    std::size_t reverse = 0;
    std::size_t hessian_calls = 0;
    std::size_t recordings = 0;
    std::size_t directional_paths = 0;
    std::size_t maximum_energy_order = 0;
};

struct ParameterActionDirection final {
    ParameterFamily family;
    std::vector<std::size_t> indices;
    double value = 0.0;
};
enum class PropertyObservable {
    IdealEnthalpy,
    IdealInternalEnergy,
    IdealEntropy,
    IdealIsobaricHeatCapacity,
    IdealIsochoricHeatCapacity,
    ResidualEnthalpy,
    ResidualInternalEnergy,
    ResidualEntropy,
    ResidualIsobaricHeatCapacity,
    ResidualIsochoricHeatCapacity,
    TotalEnthalpy,
    TotalInternalEnergy,
    TotalEntropy,
    TotalIsobaricHeatCapacity,
    TotalIsochoricHeatCapacity,
    MolarVolumeTemperatureDerivative,
    MolarVolumePressureDerivative,
    LogFugacityCoefficient,  // one result per component, tagged by `component`
    Pressure, CompressibilityFactor, IsothermalCompressibility, IsobaricExpansivity,
    SpeedOfSound, JouleThomsonCoefficient, TotalGibbs
};
// The first CALORIC_PROPERTY_COUNT members are three families (ideal 0, residual 1, total 2) of
// five kinds (enthalpy 0, internal energy 1, entropy 2, Cp 3, Cv 4), in that order.
inline constexpr std::size_t CALORIC_PROPERTY_COUNT = 15;
inline constexpr std::array caloric_families{"ideal_", "residual_", "total_"};
inline constexpr std::array caloric_kinds{"enthalpy", "internal_energy", "entropy",
                                         "isobaric_heat_capacity", "isochoric_heat_capacity"};
inline std::string caloric_name(std::size_t family, std::size_t kind) {
    return std::string(caloric_families[family]) + caloric_kinds[kind];
}
inline std::size_t property_family(PropertyObservable o) noexcept { return static_cast<std::size_t>(o) / 5; }
inline std::size_t property_kind(PropertyObservable o) noexcept { return static_cast<std::size_t>(o) % 5; }
inline PropertyObservable property_observable(std::size_t family, std::size_t kind) noexcept {
    return static_cast<PropertyObservable>(5 * family + kind);
}
enum class PropertyActionStatus {
    Available, MissingThermochemistry, OutsideInterval, ThermalBoundary,
    SupportChange, IonicInsertion, AssociationSingular, AssociationIllConditioned,
    AssociationResidual, DensityUnavailable, PressureSingular,
    CentralPropertyUnavailable, Nonfinite, MissingMolarMass, EnergyOrderUnavailable, UnlikeEnergyRoot
};
struct EPC_EXCEPTION AssociationJacobianFailure final : std::runtime_error {
    AssociationJacobianFailure(PropertyActionStatus status, const std::string& message)
        : std::runtime_error(message), status(status) {}
    PropertyActionStatus status;
};
struct DensityActionDirection final {
    double temperature = 0.0, molar_density = 0.0;
    std::vector<double> composition;
    std::vector<ParameterActionDirection> parameter;
};
struct PressureActionDirection final {
    double temperature = 0.0, pressure = 0.0;
    std::vector<double> composition;
    std::vector<ParameterActionDirection> parameter;
};
struct PropertyActionResult final {
    PropertyObservable observable;
    std::optional<std::size_t> component;
    std::optional<double> value, action;
    PropertyActionStatus status = PropertyActionStatus::Nonfinite;
    std::size_t energy_order = 0;
};

template<class Direction>
struct DensePropertyActions final {
    std::vector<Direction> axes;
    std::vector<std::vector<PropertyActionResult>> jacobian;  // row, axis
    std::vector<std::vector<std::vector<PropertyActionResult>>> hessian;  // row, axis, axis
    std::vector<std::string> units;  // per row, for physical increments
    bool formal_ionic = false;
};
// One normalization row, and optionally one charge row, determine the dependent increments.
inline void close_composition_column(std::vector<double>& column, const std::vector<int>& z,
    std::size_t j, const std::vector<std::size_t>& dependent) {
    column[j] = 1;
    const auto d = dependent[0];
    column[d] = -1;
    if (dependent.size() == 2) {
        const auto e = dependent[1];
        column[d] = (double(z[e]) - z[j]) / (double(z[d]) - z[e]);
        column[e] = -1 - column[d];
    }
}

struct ThermodynamicFactor final {
    std::vector<std::size_t> axes, dependent;
    std::string basis;
    std::vector<std::vector<double>> chart;
    using Matrix = std::vector<std::vector<std::optional<double>>>;
    Matrix gamma, eos_gauge_rows, neutral_actions;
    std::vector<std::vector<PropertyActionStatus>> row_status, neutral_status;
};

using DensePressureActions = DensePropertyActions<PressureActionDirection>;
using DenseDensityActions = DensePropertyActions<DensityActionDirection>;

enum class DensityBranch { Unspecified, Vapor, Liquid };

namespace properties {

enum class DensitySide { NoLoopEvidence, Vapor, Liquid, BetweenLoops };
DensityBranch reported_density_branch(DensitySide side);

// ALG-DENSITY samples in mol/m3. Full enumeration can retain both outer witnesses.
struct DensityLoopWitnesses {
    std::optional<double> negative_slope_density, first_negative_slope_density, last_negative_slope_density;
    std::optional<double> outer(DensityBranch branch) const;
    DensitySide density_side(DensityBranch branch, double density) const;
    std::optional<std::string> density_reference_refusal(DensityBranch branch, double density, DensityBranch requested) const;
    std::optional<std::string> snapshot_refusal(DensityBranch branch, double density, DensityBranch requested,
        const Parameters&, const std::vector<double>& x) const;
};

}  // namespace properties

struct EPC_API DensityStructureError final : std::runtime_error {
    using std::runtime_error::runtime_error;
    DensityStructureError(const std::string& message, const std::optional<core::Convergence>& first, bool marginal_fold = false)
        : std::runtime_error(message), first_numerical_failure(first), unresolved_pressure_extremum(marginal_fold) {}
    std::optional<core::Convergence> first_numerical_failure;
    bool unresolved_pressure_extremum = false;
};
inline void retain_density_failure(std::optional<core::Convergence>& first, const std::exception& error, const char* operation) {
    if (const auto* structure = dynamic_cast<const DensityStructureError*>(&error))
        core::retain_first(first, structure->first_numerical_failure);
    core::retain_failure(first, error, operation);
}
struct DensityPressureWitness final {
    int precision_bits = std::numeric_limits<WiderScalar>::digits;
    double lower_density = 0, upper_density = 0;
    double lower_residual_pa = 0, upper_residual_pa = 0;
    double pressure_uncertainty_pa = 0;
    // Present for a bracket on the equilibrium packing chart.
    std::optional<double> lower_log_packing, upper_log_packing;
};

struct DensityPressureClosure final {
    double target_pressure_pa = 0, achieved_pressure_pa = 0, signed_residual_pa = 0;
    double relative_residual = 0;
    double relative_tolerance = policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value;
    bool requested_tolerance_met = false;
    std::optional<DensityPressureWitness> witness;
};

struct PropertyActionDiagnostics final {
    std::size_t site_rank = 0, site_factorizations = 0, site_solves = 0;
    double site_pivot_ratio = 0.0, association_residual = 0.0;
    double pressure_density_derivative = 0.0, pressure_residual = 0.0;
    double stability_determinant = 0.0;
    std::size_t pressure_factorizations = 0, pressure_solves = 0;
    std::size_t thermal_evaluations = 0, recordings = 0, directional_paths = 0, forward_sweeps = 0;
    DensityBranch branch = DensityBranch::Unspecified;
    DensityBranch returned_branch = DensityBranch::Unspecified;
    std::optional<std::size_t> stable_root_count;
    std::optional<core::Convergence> first_numerical_failure;
    std::shared_ptr<core::NumericalRank> site_conditioning;
    std::string site_adjoint_error(const char* source) const;
    void add_work(const PropertyActionDiagnostics& part) {
        site_factorizations += part.site_factorizations;
        site_solves += part.site_solves;
        pressure_factorizations += part.pressure_factorizations;
        pressure_solves += part.pressure_solves;
        thermal_evaluations += part.thermal_evaluations;
        recordings += part.recordings;
        directional_paths += part.directional_paths;
        forward_sweeps += part.forward_sweeps;
    }
};
struct PropertyActionBatch final {
    policy::SolverOptions solver_options;
    std::vector<PropertyActionResult> results;
    std::size_t maximum_energy_order = 0;
    PropertyActionDiagnostics diagnostics;
    // Pressure chart: root, density derivatives per direction, status, and the blocking operation's message and record.
    std::optional<double> molar_density;
    std::vector<double> density_action;
    std::optional<double> density_mixed_action;  // d^k rho over all k >= 2 directions, when observables are requested
    PropertyActionStatus density_status = PropertyActionStatus::CentralPropertyUnavailable;
    std::string density_message;
    bool density_structure_refused = false;
    std::optional<core::Convergence> density_convergence;
    std::optional<DensityPressureClosure> density_pressure_closure;
};
struct ResidualEnergyAction final {
    std::optional<double> action; PropertyActionStatus status = PropertyActionStatus::Nonfinite; PropertyActionDiagnostics diagnostics;
};
struct ResidualEnergyGradient final {  // D3F[v, v, e_k] for each requested coordinate k, empty unless Available
    std::vector<double> gradient; PropertyActionStatus status = PropertyActionStatus::Nonfinite; PropertyActionDiagnostics diagnostics;
};
class HelmholtzModel;
struct ReferenceTaylorPreparation;
// Byte ordering keeps exact keys and places a point prefix before all its paths.
struct ReferenceTaylorKeyLess final {
    bool operator()(const std::vector<double>& a, const std::vector<double>& b) const {
        const auto common = std::min(a.size(), b.size());
        const int order = common ? std::memcmp(a.data(), b.data(), common * sizeof(double)) : 0;
        return order == 0 ? a.size() < b.size() : order < 0;
    }
};
class ReferenceTaylorBatch final {
    friend class HelmholtzModel;
public:
    enum class Errors { FixedPath, ReactionColumns };
    explicit ReferenceTaylorBatch(core::ModelToken owner, Errors errors = Errors::FixedPath)
        : model(std::move(owner)), errors(errors) {}
    ReferenceTaylorBatch(const HelmholtzModel&, const std::vector<double>& neutral_probe_background);
private:
    const std::vector<double> probe_background;
    const core::ModelToken model;
    const Errors errors = Errors::FixedPath;
    std::mutex mutex;
    std::map<std::vector<double>, std::shared_ptr<const ReferenceTaylorPreparation>, ReferenceTaylorKeyLess> paths;
};
// Ordinary Taylor coefficients along a fixed-composition pressure-closed path.
struct ReferenceTaylor final {
    std::vector<double> contraction, volume;
    PropertyActionStatus status = PropertyActionStatus::Nonfinite;
    PropertyActionDiagnostics diagnostics;
};
struct ReferenceTaylorError final {
    // Same physical path as ReferenceTaylor. Pressure and its floor are in Pa per path unit.
    std::array<double, 2> fixed{}, pressure{}, pressure_floor{};
    double temperature_coefficient = 0.0;
    // Fixed-path evidence before site propagation and upward conversion.
    std::array<WiderScalar, 2> fixed_arithmetic{}, pressure_arithmetic{};
    std::vector<double> sites, site_defects;
    std::string cause;  // When nonempty the error estimates are unavailable.
};
inline double require_component_property(const std::optional<double>& value) {
    if (!value) throw std::invalid_argument("ionic_insertion: absent charged component property");
    return *value;
}
enum class CharacteristicCurve { Zeno, Boyle, Amagat, Charles };
struct CharacteristicLevel final {
    double pressure, residual, residual_error;
    std::array<double, 2> gradient, gradient_error;
    double mechanical_slope, mechanical_error;  // P_rho/(RT)
};

enum class VirialParameterStatus { Available, DipolarChainCap, UnlikeEnergyRoot, UndefinedLoading, Nonfinite };
struct VirialParameterColumn final {
    VirialParameterStatus status;
    std::optional<double> second, third;
};
struct VirialCoefficients final {
    double second = 0.0, third = 0.0;
    std::optional<double> fourth;
    std::vector<VirialParameterColumn> parameter_columns;
};
// B and C with their derivatives along (temperature, composition) direction; zero-sum composition direction.
struct VirialCoefficientActions final {
    double second = 0.0, third = 0.0, second_action = 0.0, third_action = 0.0;
};

enum class PartialHeatCapacities : bool { Omit, Include };

struct State final {
    std::shared_ptr<const char> model;
    double temperature = NAN, requested_pressure = NAN;
    std::vector<double> composition;
    bool at(const std::shared_ptr<const char>& id, double t, const std::vector<double>& x) const {
        return model == id && core::bitwise_equal(temperature, t) && core::bitwise_equal(composition, x);
    }
    bool closed_at(const core::ModelToken& id, double t, double p, const std::vector<double>& x) const {
        return at(id, t, x) && core::bitwise_equal(requested_pressure, p);
    }
    policy::SolverOptions solver_options;
    double hard_chain = 0.0;
    double dispersion = 0.0;
    double association = 0.0;
    double debye_huckel = 0.0;
    double msa = 0.0;
    double born = 0.0;
    double dipolar = 0.0;
    double cation_mixing = 0.0;
    double bulk_relative_permittivity = 0.0;
    double residual_helmholtz = 0.0;
    double compressibility_factor = 0.0;
    double pressure = 0.0;
    std::vector<std::optional<double>> residual_chemical_potential_over_rt;
    std::optional<std::vector<std::optional<double>>> log_fugacity_coefficient;
    std::optional<std::vector<std::optional<double>>> fugacity, fugacity_coefficient;
    std::optional<double> total_helmholtz, total_gibbs, residual_gibbs, molar_mass;
    std::vector<PropertyActionStatus> component_property_status;
    std::array<std::optional<double>, CALORIC_PROPERTY_COUNT> calorics{
        std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt,
        0.0, 0.0, 0.0, std::nullopt, 0.0};
    std::optional<double> caloric(PropertyObservable observable) const {
        return calorics.at(static_cast<std::size_t>(observable));
    }
    EPC_API double caloric_on_basis(CaloricQuantity, CaloricBasis, bool mass = false) const;
    ThermochemistryStatus thermochemistry_status = ThermochemistryStatus::MissingRecord;
    double molar_density = 0.0;
    double molar_volume() const { return 1.0 / molar_density; }
    std::optional<double> mass_density() const {
        return molar_mass ? finite_value(molar_density * *molar_mass) : std::nullopt;
    }
    std::optional<double> mass_specific(std::optional<double> molar) const {
        return molar_mass && molar ? finite_value(*molar / *molar_mass) : std::nullopt;
    }
    std::optional<double> mass_residual_helmholtz() const {
        return mass_specific(GAS_CONSTANT_J_PER_MOL_K * temperature * residual_helmholtz);
    }
    std::optional<double> free_energy(std::optional<double> energy, std::optional<double> entropy) const {
        return energy && entropy ? finite_value(*energy - temperature * *entropy) : std::nullopt;
    }
    double pressure_density_derivative = 0.0;
    std::vector<std::optional<double>> log_fugacity_parameter_derivative;  // component x active, fixed T/P/x
    std::vector<std::optional<double>> density_parameter_derivative, permittivity_parameter_derivative;
    std::vector<std::pair<std::string, PropertyActionStatus>> unavailable_properties;
    std::vector<double> site_fractions;
    std::optional<double> pathway_weight;  // w of a declared pathway weight at this phase's T and x
    std::optional<core::Convergence> density_convergence;
    std::optional<DensityPressureClosure> density_pressure_closure;
    DensityBranch density_branch = DensityBranch::Unspecified;
    DensityBranch requested_density_branch = DensityBranch::Unspecified;
    EPC_API DensityBranch returned_density_branch() const;
    EPC_API bool density_branch_mismatch() const;
    std::optional<std::size_t> stable_root_count;
    properties::DensityLoopWitnesses density_loop;
    properties::DensitySide density_side() const { return density_loop.density_side(density_branch, molar_density); }
    // Derived properties at fixed composition in SI molar units.
    std::optional<double> isothermal_compressibility, isobaric_expansivity, heat_capacity_ratio,
        isentropic_compressibility, speed_of_sound, joule_thomson_coefficient;
    std::optional<std::vector<std::optional<double>>> partial_molar_volume, partial_molar_enthalpy,
        partial_molar_entropy, partial_molar_internal_energy;
    // Third-order mixture actions require an explicit partial_heat_capacities request.
    std::optional<std::vector<std::optional<double>>> partial_molar_isobaric_heat_capacity,
        partial_molar_isochoric_heat_capacity;  // component order
    std::optional<core::Convergence> first_numerical_failure;
    std::vector<core::NumericalRank> rank_records;

private:
    friend class HelmholtzModel;
    std::shared_ptr<const ThermochemistryRecord> thermochemistry_;
    static std::optional<double> finite_value(double value) {
        return std::isfinite(value) ? std::optional{value} : std::nullopt;
    }
};

// d(n a_k)/dn_i at constant T, V and n_j for each residual Helmholtz term k; ln phi_i is their sum minus ln Z.
struct LogFugacityTerms final {
    std::vector<std::optional<double>> hard_chain, dispersion, association, debye_huckel, msa, born, dipolar, cation_mixing;
    double log_compressibility_factor = 0.0;
};

enum class StateStatus { Available, ParameterError, DeclarationError, ConvergenceError, DensityStructureError, EosError, DomainError, PressurePrecisionLimited };
struct StateBatch final {
    std::size_t components = 0, sites = 0, parameter_columns = 0;
    std::vector<std::optional<State>> rows;
    std::vector<StateStatus> status;
    std::vector<std::string> cause;
    std::vector<std::optional<core::Convergence>> failure_record, failure_first;
};

EPC_API std::optional<std::array<double, 2>> superancillary_densities(const class HelmholtzModel&, double temperature);

struct DensityRoot final {
    double molar_density = 0.0;
    double pressure_residual = 0.0;
    double pressure_density_derivative = 0.0;
    std::optional<std::size_t> stable_root_count;
    DensityBranch branch = DensityBranch::Unspecified;
    core::Convergence convergence;
    properties::DensityLoopWitnesses density_loop;
    properties::DensitySide density_side() const { return density_loop.density_side(branch, molar_density); }
    std::optional<core::Convergence> first_numerical_failure;
    std::vector<core::NumericalRank> rank_records;
    DensityPressureClosure pressure_closure;
    bool pressure_replayed = false;
};

namespace properties {
double safeguarded_step(double lower, double upper, double proposal);
struct PressurePoint final {
    double density = 0, pressure = 0, slope = 0, curvature = 0;
    double uncertainty = 0, site_uncertainty = 0;
    std::optional<core::Convergence> association_refinement, first_numerical_failure;
};

bool law_interval_admitted(const Parameters&, double from, double to);
double pressure_limit(double density, double rt, double target, double reduced_tolerance);
double pressure_roundoff(double rt, double density, double phi_v);
bool pressure_cancellation(double pressure, double uncertainty);
bool pressure_publication_replay(const PressurePoint&, double rt, double reduced_tolerance);
EPC_API PressurePoint wider_pressure(const HelmholtzModel&, double t, double rho, const std::vector<double>& x,
                                     const std::vector<double>* sites = nullptr);
DensityPressureClosure pressure_closure(const PressurePoint&, double rt, double target, double reduced_tolerance);
core::Stop classify_pressure(const PressurePoint&, const DensityPressureClosure&, const policy::Tolerance&,
    double rt, bool budget_hit = false);
std::optional<DensityPressureWitness> pressure_witness(const PressurePoint& lower, const PressurePoint& upper,
    double rt, double target, double reduced_tolerance,
    std::optional<std::pair<double, double>> log_packing = {});
}

// Optional root retained across pressure-action requests. Only the model can populate its key and value.
class PressureRootSlot final {
    friend class HelmholtzModel;
    core::ModelToken model;
    double temperature = 0, pressure = 0;
    std::vector<double> composition;
    DensityBranch branch = DensityBranch::Unspecified;
    std::optional<double> anchor;
    std::optional<DensityRoot> root;
public:
    explicit operator bool() const { return root.has_value(); }
};

// Fixed-composition pressure crossings, slope zeros and finite-evaluation brackets (ALG-DENSITY).
enum class DensityBranchScreening { Unclassified, Eligible, ScreenedSecondary, MechanicallyUnstable, Unresolved };
struct DensityDiagnosticPoint final {
    double molar_density = 0.0, lower = 0.0, upper = 0.0;
    double packing_fraction = std::numeric_limits<double>::quiet_NaN();
    double pressure = std::numeric_limits<double>::quiet_NaN();
    double pressure_density_derivative = std::numeric_limits<double>::quiet_NaN();
    double residual = std::numeric_limits<double>::quiet_NaN();
    int mechanical_sign = 0;
    bool linked = false, declared = true;
    std::string cause, stop;
    int slope_sign_below = 0, slope_sign_above = 0; // Signed spinodal bracket; zero denotes unavailable evidence.
    double pressure_density_curvature = std::numeric_limits<double>::quiet_NaN();
    DensityBranchScreening screening = DensityBranchScreening::Unclassified;
    std::string screening_cause;
    const char* physical_branch() const {
        switch (screening) {
        case DensityBranchScreening::Eligible: return "eligible";
        case DensityBranchScreening::ScreenedSecondary: return "screened_secondary";
        case DensityBranchScreening::MechanicallyUnstable: return "mechanically_unstable";
        case DensityBranchScreening::Unresolved: return "unresolved";
        case DensityBranchScreening::Unclassified: return "";
        }
        return "";
    }
};
struct DensityDiagnosticBracket final {
    double lower = 0.0, upper = 0.0, lower_residual = 0.0, upper_residual = 0.0;
};
enum class DensityLoopKind { Primary, Secondary };
struct DensityLoopPair final {
    std::size_t downward_fold, upward_fold;
    DensityLoopKind kind;
    const char* kind_name() const { return kind == DensityLoopKind::Primary ? "primary" : "secondary"; }
};
enum class DensityDiagnosticCoverage { Incomplete, Complete };
enum class DensitySpinodalSentinel { OutsideDeclaredGrid, NoSecondaryPairSampled, SecondaryPairResolved, Unresolved };
struct DensityDiagnostics final {
    policy::SolverOptions solver_options;
    std::vector<DensityDiagnosticPoint> samples, pressure_roots, spinodals;
    std::vector<DensityDiagnosticBracket> declared_brackets;
    std::vector<DensityDiagnosticPoint> unresolved;
    std::optional<DensityDiagnosticPoint> finite_domain;
    DerivativeOrder evaluation_order = DerivativeOrder::PressureSlope;
    double geometric_cap = 0.0;
    std::size_t declared_crossings = 0, evaluations = 0;
    std::string stop;
    std::optional<core::Convergence> first_numerical_failure;
    std::vector<std::size_t> high_density_spinodals;
    std::vector<DensityLoopPair> loop_pairs;
    DensityDiagnosticCoverage coverage = DensityDiagnosticCoverage::Incomplete;
    DensitySpinodalSentinel sentinel = DensitySpinodalSentinel::OutsideDeclaredGrid;
    std::string screening_cause;
    const char* spinodal_sentinel() const {
        switch (sentinel) {
        case DensitySpinodalSentinel::OutsideDeclaredGrid: return "outside_declared_grid";
        case DensitySpinodalSentinel::NoSecondaryPairSampled: return "no_secondary_pair_sampled";
        case DensitySpinodalSentinel::SecondaryPairResolved: return "secondary_pair_resolved";
        case DensitySpinodalSentinel::Unresolved: return "unresolved";
        }
        return "";
    }
};
// One density_diagnostics request; every default is native. Empty `nodes` (increasing positive mol/m3 below
// the geometric cap) selects the policy geometric grid. Bracket widths are
// absolute (mol/m3) and natural-log; `refine` false keeps crossings and folds as their declared sign brackets;
// no `max_seconds` (s) is no time budget; `finite_anchor` and `finite_upper` (mol/m3) bound the finite-domain search.
struct DensityDiagnosticRequest final {
    std::vector<double> nodes;
    double density_tolerance = policy::DENSITY_DIAGNOSTIC_ABSOLUTE_WIDTH.value, log_tolerance = policy::DENSITY_DIAGNOSTIC_LOG_WIDTH.value, finite_upper = 0.0;
    std::size_t max_evaluations = static_cast<std::size_t>(policy::DENSITY_DIAGNOSTIC_MAX_EVALUATIONS.value);
    std::optional<double> max_seconds = policy::DENSITY_DIAGNOSTIC_MAX_SECONDS.value, finite_anchor;
    bool refine = true, adaptive = true;
    DerivativeOrder evaluation_order = DerivativeOrder::PressureSlope;
};

enum class MixingQuantity {
    ExcessGibbs, ExcessEnthalpy, ExcessEntropy, ExcessVolume, ExcessIsobaricHeatCapacity,
    MixingGibbs, MixingEnthalpy, MixingEntropy, MixingVolume
};
enum class MixingStatus {
    Absent, Available, MissingBranch, ChargedSpecies, DensityUnavailable, BranchUnavailable,
    UnstableReference, MissingReference, PropertyUnavailable
};
struct MixingReference final {
    DensityBranch requested = DensityBranch::Unspecified;
    MixingStatus status = MixingStatus::Absent;
    std::string cause;
    std::optional<State> state, sibling;
    std::optional<double> log_phi_gap; // selected minus sibling for the occupied species
};
struct MixingValue final {
    MixingQuantity quantity;
    MixingStatus status;
    std::optional<double> value;
};
struct MixingProperties final {
    MixingReference mixture;
    std::vector<MixingReference> pure; // model order, including absent slots
    std::vector<MixingValue> results;
};

enum class SpeciesReference { InfiniteDilution, PureLiquid, PureGas };

struct NeutralReferenceDeclaration final {
    std::optional<std::size_t> solvent_index;
    std::vector<double> solute_molality_ratios;
    double standard_molality_mol_per_kg = 0.0;
    std::vector<SpeciesReference> species_reference;  // empty retains the existing solvent reference
};
inline bool operator==(const NeutralReferenceDeclaration& a, const NeutralReferenceDeclaration& b) {
    return std::tie(a.solvent_index, a.solute_molality_ratios, a.standard_molality_mol_per_kg, a.species_reference)
        == std::tie(b.solvent_index, b.solute_molality_ratios, b.standard_molality_mol_per_kg, b.species_reference);
}

enum class ReferenceSourceBasis {
    CommonMolalityInfiniteDilution,
    RawMoleFractionInfiniteDilution,
};

struct ReactionReference final {
    std::optional<double> reference_pressure_pa;
    ReferenceSourceBasis source_basis =
        ReferenceSourceBasis::CommonMolalityInfiniteDilution;
};

enum class NeutralReferenceStatus {
    Available,
    InvalidDeclaration,
    NonNeutralDeclaration,
    UnsupportedSourceBasis,
    FreeTemperature,
    FreePressure,
    DensityUnavailable,
    BranchChange,
    Nonfinite,
};

// One reference derivative column: its value when Available, otherwise the cause of the refusal (the reference message,
// empty for an available reference, when the column was not requested).
enum class ReferenceColumnState { NotRequested, Available, Refused };
struct ReferenceColumn final {
    ReferenceColumnState state;
    double value = 0.0;
    const std::string* cause = nullptr;
    std::optional<double> error{};
    const std::string* error_cause = nullptr;
};

struct NeutralReferenceTrace;
struct NeutralReferenceReactionDiagnostic final {
    std::shared_ptr<const NeutralReferenceTrace> trace;
    policy::SolverOptions solver_options;
    std::size_t reaction_index = 0;
    PropertyActionDiagnostics diagnostics;
    std::optional<core::Convergence> density_convergence;
    double reference_pressure_pa = 0.0;
    double solvent_density = 0.0;
    NeutralReferenceStatus status = NeutralReferenceStatus::Nonfinite;
    std::string message;
    struct Derivative final {
        std::size_t temperature_order = 0, pressure_order = 0;
        std::optional<std::size_t> parameter, second_parameter;  // second_parameter >= parameter
        PropertyActionDiagnostics diagnostics;
        std::optional<double> value;
        std::string message;
        std::optional<PropertyActionStatus> action_status;
        std::optional<double> error{};
        std::string error_cause{};
    };
    std::vector<Derivative> derivatives;  // raw SI partials; system-P zeros for fixed sources
    ReferenceColumn column(std::size_t a, std::size_t b, std::optional<std::size_t> p,
                           std::optional<std::size_t> q = std::nullopt) const {
        for (const auto& d : derivatives)
            if (d.temperature_order == a && d.pressure_order == b && d.parameter == p && d.second_parameter == q)
                return d.value ? ReferenceColumn{ReferenceColumnState::Available, *d.value, nullptr, d.error,
                                                 d.error_cause.empty() ? nullptr : &d.error_cause}
                               : ReferenceColumn{ReferenceColumnState::Refused, 0.0, &d.message};
        const bool reached = status == NeutralReferenceStatus::Available;
        return {reached ? ReferenceColumnState::NotRequested : ReferenceColumnState::Refused, 0.0, &message};
    }
    std::optional<double> partial(std::size_t a = 0, std::size_t b = 0,
                                  std::optional<std::size_t> p = std::nullopt) const {
        const auto result = column(a, b, p);
        if (result.state == ReferenceColumnState::Available) return result.value;
        return std::nullopt;
    }
};

struct DomainBounds;
struct ChargeFormFactor {
    std::vector<double> omega;
    double Q;
    std::vector<std::vector<double>> omega_derivatives;
    std::vector<double> Q_derivatives;
};

class HelmholtzModel final : public std::enable_shared_from_this<HelmholtzModel> {
    // Retained references can identify even a stack model without keeping a dangling model pointer.
    const core::ModelToken identity_ = std::make_shared<const char>();
public:
    const auto& identity() const { return identity_; }

    EPC_API explicit HelmholtzModel(
        Parameters parameters,
        std::vector<ActiveParameter> active = {},
        std::optional<ThermochemistryRecord> thermochemistry = std::nullopt,
        policy::SolverOptions solver_options = {}
    );

    // Bound by Surface at model construction, read only by the returned-result bindings.
    std::shared_ptr<const DomainBounds> domains;

    EPC_API ~HelmholtzModel();
    EPC_API ChargeFormFactor charge_form_factor(double k, double rho, const std::vector<double>& x, int order) const;

    EPC_API HelmholtzDerivatives evaluate(
        double temperature,
        double volume,
        const std::vector<double>& amounts,
        DerivativeOrder order, bool isothermal_hessian = false, bool retain_site_sensitivity = false, bool rank_only = false,
        const std::vector<std::size_t>* support = nullptr
    ) const;
    // Errors of E's ordinary Taylor coefficients on a requested path, including the site recurrence.
    // When requested, accumulate work and the adjoint residual of the final coefficient consumed on each path.
    EPC_API std::vector<double> residual_coefficient_errors(const std::vector<std::vector<double>>& regular,
        const std::vector<double>& sites, PropertyActionDiagnostics* adjoints = nullptr) const;
    // Mixed contraction of the extensive residual Helmholtz scalar with three to five
    // directions of width 2 + C + A in [T, V, n, active parameters]: E3, E4 or E5.
    EPC_API std::pair<PropertyActionStatus, std::vector<double>> contracted_energy_hessian(double, double, const std::vector<double>&,
        const std::vector<double>&, const std::vector<std::vector<double>>&) const;
    EPC_API ResidualEnergyAction residual_energy_action(double, double, const std::vector<double>&, const std::vector<std::vector<double>>&) const;
    PropertyActionStatus residual_insertion_status(const std::vector<double>& amounts, std::size_t species) const;
    // D3F[v, v, e_k] for the coordinates k of [T, V, n, active parameters], one direction v of that width.
    EPC_API ResidualEnergyGradient repeated_direction_energy_gradient(double, double, const std::vector<double>&,
        const std::vector<double>&, const std::vector<std::size_t>&) const;
    EPC_API ReferenceTaylor reference_taylor(double temperature, double volume,
        const std::vector<double>& composition, const std::vector<double>& stoichiometry,
        const PressureActionDirection&, std::size_t, bool infinite_dilution = false, ReferenceTaylorError* error = nullptr, ReferenceTaylorBatch* batch = nullptr) const;
    EPC_API NeutralPropertyDerivatives neutral_property(
        double temperature,
        double molar_density,
        NeutralProperty property,
        DerivativeOrder order
    ) const;
    EPC_API StateBatch states(const std::vector<double>& temperature, const std::vector<double>& input,
        const std::vector<std::vector<double>>& composition, bool at_pressure, DensityBranch branch,
        bool derived_properties = false, unsigned workers = 1,
        PartialHeatCapacities partial_heat_capacities = PartialHeatCapacities::Omit) const;
    EPC_API std::vector<double> bulk_relative_permittivity_series(const std::vector<double>& temperature,
        const std::vector<double>& density, const std::vector<std::vector<double>>& composition,
        const std::vector<double>& parameter_direction = {}) const;
    EPC_API State state(
        double temperature,
        double molar_density,
        const std::vector<double>& mole_fractions,
        bool derived_properties = false, PartialHeatCapacities partial_heat_capacities = PartialHeatCapacities::Omit
    ) const;
    EPC_API LogFugacityTerms log_fugacity_terms(
        double temperature, double molar_density, const std::vector<double>& mole_fractions) const;
    EPC_API std::optional<double> state_pressure(double, double, const std::vector<double>&) const;
    // EqID: pressure, (dP/drho)_T at one mole; phi_vv is the residual A/(RT) volume second derivative.
    static double pressure_density_slope(double temperature, double molar_density, double phi_vv);
    // state() evaluates this pure fluid by volume series instead of the tape.
    bool pure_volume_series(bool fixed_parameters) const;
    EPC_API MixingProperties mixing_properties(double temperature, double pressure,
        const std::vector<double>& composition, DensityBranch branch, const std::vector<DensityBranch>& pure_branches,
        const std::vector<MixingQuantity>& quantities) const;
    EPC_API State state_at_pressure(
        double temperature,
        double pressure,
        const std::vector<double>& mole_fractions,
        DensityBranch branch,
        std::optional<double> anchor_density = std::nullopt,
        bool derived_properties = false, bool fixed_parameters = false,
        PartialHeatCapacities partial_heat_capacities = PartialHeatCapacities::Omit
    ) const;
    // RegularPart omits only -R x log(x) of absent species. The caller owns its contribution along the composed path.
    enum class AbsentIdealMixing { Include, RegularPart };
    EPC_API PropertyActionBatch density_actions(
        double, double, const std::vector<double>&,
        const std::vector<PropertyObservable>&,
        const std::vector<DensityActionDirection>&,
        AbsentIdealMixing = AbsentIdealMixing::Include
    ) const;
    EPC_API PropertyActionBatch pressure_actions(
        double, double, const std::vector<double>&, DensityBranch,
        const std::vector<PropertyObservable>&,
        const std::vector<PressureActionDirection>&,
        std::optional<double> = std::nullopt
    ) const;
    EPC_API DenseDensityActions density_derivatives(double, double, const std::vector<double>&,
        const std::vector<PropertyObservable>&, const std::vector<DensityActionDirection>&, bool hessian) const;
    EPC_API DensePressureActions pressure_derivatives(double, double, const std::vector<double>&, DensityBranch,
        const std::vector<PropertyObservable>&, const std::vector<PressureActionDirection>&, bool hessian,
        std::optional<double> anchor = std::nullopt) const;
    EPC_API ThermodynamicFactor thermodynamic_factor(double, double, const std::vector<double>&, DensityBranch,
        double amount_mol, const std::vector<std::size_t>& dependent,
        const std::vector<std::vector<double>>& neutral_combinations = {}) const;
    EPC_API DensePressureActions log_fugacity_amount_jacobian(double, double, const std::vector<double>&, DensityBranch,
        double amount_mol, std::optional<double> anchor = std::nullopt) const;
    // Independent first actions on one pressure-closed center, in input direction order.
    EPC_API std::vector<PropertyActionBatch> pressure_first_actions(
        double, double, const std::vector<double>&, DensityBranch,
        const std::vector<PropertyObservable>&, const std::vector<PressureActionDirection>&,
        std::optional<double> = std::nullopt, unsigned workers = 1
    ) const;
    // Consume the requested directions in order, using one thread-confined workspace for this state.
    using PressureAction = std::function<PropertyActionBatch(const std::vector<PressureActionDirection>&)>;
    void pressure_actions(double, double, const std::vector<double>&, DensityBranch,
        const std::vector<PropertyObservable>&, std::optional<double>, PressureRootSlot*,
        const std::function<void(const PressureAction&)>&) const;
    // Each first-order pressure_actions result along `direction` against central differences of its value at +-step
    // on the anchored central root (verification only). Supported: T, P and a zero-sum composition direction.
    EPC_API std::vector<core::DifferenceCheck> pressure_action_difference(double temperature, double pressure,
        const std::vector<double>& mole_fractions, DensityBranch branch, const std::vector<PropertyObservable>& observables,
        const PressureActionDirection& direction, double step, double tau, double kappa) const;
    EPC_API double packing_fraction_coefficient(
        double temperature,
        const std::vector<double>& mole_fractions
    ) const;
    EPC_API double molar_density_upper_bound(
        double temperature,
        const std::vector<double>& mole_fractions
    ) const;
    EPC_API DensityDiagnostics density_diagnostics(double temperature, double pressure,
        const std::vector<double>& composition, const DensityDiagnosticRequest& request = {}) const;
    EPC_API std::vector<double> density_pathology_nodes(double temperature) const;
    // Physical-state admission (full-eos.md §12): |sum z_i x_i| <= COMPOSITION_SUM_TOLERANCE (absolute).
    // Public state requests and equilibrium feeds only; internal iterates use the unconstrained extension.
    EPC_API void validate_electroneutrality(const std::vector<double>& mole_fractions) const;
    EPC_API SweepCounters counters() const;
    // reaction_references results of this immutable model by exact inputs: a short FIFO (#380).
    // Inputs [first, last) only add columns: a stored result covers smaller ones there (#595).
    std::optional<std::vector<NeutralReferenceReactionDiagnostic>> stored_references(const std::vector<double>& inputs,
        std::size_t first, std::size_t last) const;
    void store_references(std::vector<double> inputs, const std::vector<NeutralReferenceReactionDiagnostic>& result) const;
    EPC_API void reset_counters() const;
    const policy::SolverOptions& solver_options() const { return solver_options_; }
    template <typename Base>
    PureIsothermalValues<Base> pure_isothermal(Base temperature, Base volume, Base amount = 1.0) const;
    template <typename Base>
    HelmholtzDerivativeValues<Base> isothermal(Base temperature, Base volume,
        const std::vector<Base>& amounts, const std::vector<double>* sites = nullptr,
        const AssociationJacobian* prepared = nullptr, Eigen::MatrixXd* site_sensitivity = nullptr,
        const AssociationAction* association = nullptr, const std::vector<std::size_t>* support = nullptr) const;
    EPC_API CharacteristicLevel characteristic_level(CharacteristicCurve, double temperature, double molar_density,
        const std::vector<double>& composition, double temperature_scale, double density_scale) const;
    EPC_API VirialCoefficients virial_coefficients(double temperature, const std::vector<double>& composition,
        bool fourth = false, bool parameter_columns = false) const;
    EPC_API VirialCoefficientActions virial_coefficient_actions(double temperature, const std::vector<double>& composition,
        double temperature_direction, const std::vector<double>& composition_direction) const;
    bool has_association() const { return association_plan_.has_edges; }
    const AssociationPlan& association_plan() const { return association_plan_; }
    const Parameters& parameters() const { return parameters_; }
    const std::vector<ActiveParameter>& active_parameters() const { return active_; }
    EPC_API std::vector<double> active_parameter_values() const;
    const std::optional<ThermochemistryRecord>& thermochemistry() const { return *thermal_record_; }

    void validate_virial_inputs(double temperature, const std::vector<double>& composition) const;
    void validate_composition(const std::vector<double>& composition) const;
    void close_reference(MixingReference&, double, double, const std::vector<double>&, DensityBranch,
        DensityScanCache*, bool sibling = false, bool derived = false) const;
    MixingReference pure_reference(double, double, std::size_t, DensityBranch,
        const MixingReference* endpoint = nullptr) const;

private:
    friend class OsmoticPressureChart;
    // Replay ln(P phi_i / RT) on an admitted, model-owned liquid without another density solve.
    void liquid_fugacity_actions(const State&, const std::function<void(const PressureAction&)>&) const;
    State state_at_pressure_cached(
        double temperature, double pressure, const std::vector<double>& mole_fractions, DensityBranch branch,
        std::optional<double> anchor_density, bool derived_properties, bool fixed_parameters, DensityScanCache* scan,
        PartialHeatCapacities partial_heat_capacities = PartialHeatCapacities::Omit
    ) const;
    // `composition_admitted`: the caller has already validated this composition.
    State state(double temperature, double molar_density, const std::vector<double>& mole_fractions,
        bool derived_properties, bool composition_admitted, bool fixed_parameters, PartialHeatCapacities partial_heat_capacities,
        const DensityRoot* root = nullptr, properties::PressurePoint* pressure_sample = nullptr) const;
    // Packing coefficient for an already validated temperature and composition.
    double admitted_packing_coefficient(double temperature, const std::vector<double>& mole_fractions) const;
    void validate_point(
        double temperature,
        double volume,
        const std::vector<double>& amounts
    ) const;
    detail::PredicateSignature predicate_signature(
        double temperature, const std::vector<double>& composition, bool ideal = false, detail::PredicateSignature result = {}
    ) const;
    friend class detail::HelmholtzWorkspaceLease;
    friend struct detail::HelmholtzWorkspaceChecks;
    static std::size_t idle_workspace_count();
    struct PressureActionCenter;
    DensePressureActions amount_jacobian(double, double, const std::vector<double>&, DensityBranch, double,
        std::optional<double> anchor, bool require_snapshot) const;
    PropertyActionBatch pressure_action(detail::HelmholtzWorkspace&, double, double, const std::vector<double>&, DensityBranch,
        const std::vector<PropertyObservable>&, const std::vector<PressureActionDirection>&,
        std::optional<double>, std::optional<DensityRoot>*, PressureActionCenter*) const;
    PropertyActionBatch unavailable_pressure_action(const std::runtime_error&, std::size_t, std::size_t,
        const std::vector<PropertyObservable>&) const;
    std::variant<DensityRoot, PropertyActionBatch> pressure_action_root(double, double, const std::vector<double>&,
        DensityBranch, const std::vector<PropertyObservable>&, std::size_t, std::optional<double>) const;
    PropertyActionBatch pressure_action_at_root(detail::HelmholtzWorkspace&, double, double, const std::vector<double>&,
        const std::vector<PropertyObservable>&, const std::vector<DensityActionDirection>&,
        const std::vector<double>&, const DensityRoot&, PressureActionCenter*) const;
    PropertyActionBatch directional_actions(detail::HelmholtzWorkspace&, double, double, const std::vector<double>&, const std::vector<PropertyObservable>&, const std::vector<DensityActionDirection>&, const DensityRoot* = nullptr, const std::vector<double>& = {}, double = 0.0, PressureActionCenter* = nullptr, AbsentIdealMixing = AbsentIdealMixing::Include) const;
    bool ensure_tape(detail::HelmholtzWorkspace&, const std::vector<double>&, const std::vector<double>&, const detail::PredicateSignature&,
        const IdealIntervals&, double, bool, bool ion_free_insertion = false) const;
    HelmholtzDerivatives state_derivatives(detail::HelmholtzWorkspace&, double, double, const std::vector<double>&, bool,
        detail::StateContributions* = nullptr) const;
    struct EnergyActionCenter;
    ResidualEnergyAction energy_action(detail::HelmholtzWorkspace&, double, double, const std::vector<double>&,
        const std::vector<std::vector<double>>&, const std::vector<std::size_t>* = nullptr, std::vector<double>* = nullptr, EnergyActionCenter* = nullptr) const;
    HelmholtzDerivatives evaluate_point(
        detail::HelmholtzWorkspace&,
        double temperature,
        double volume,
        const std::vector<double>& amounts,
        DerivativeOrder order, bool isothermal_hessian = false, bool retain_site_sensitivity = false, bool rank_only = false
    ) const;
    std::shared_ptr<const HelmholtzDerivatives> reference_center(
        const std::vector<double>& key, std::shared_ptr<const HelmholtzDerivatives> computed = {}) const;

    const policy::SolverOptions solver_options_;
    Parameters parameters_;
    AssociationPlan association_plan_;
    std::vector<ActiveParameter> active_;
    std::shared_ptr<const std::optional<ThermochemistryRecord>> thermal_record_;
    core::ModelToken lifetime_ = std::make_shared<const char>();
    mutable std::mutex counters_mutex_;
    mutable SweepCounters counters_;
    mutable std::mutex cache_mutex_;
    mutable std::deque<std::pair<std::vector<double>, std::vector<NeutralReferenceReactionDiagnostic>>> references_;
    // reference_taylor central Hessians of this immutable model by exact (T, V, n): a short FIFO (#449).
    mutable std::deque<std::pair<std::vector<double>, std::shared_ptr<const HelmholtzDerivatives>>> centrals_;
};
#if defined(_WIN32) && !defined(EPCSAFT_NATIVE_BUILD) && !defined(EPCSAFT_NATIVE_STATIC)
extern template EPC_API PureIsothermalValues<double> HelmholtzModel::pure_isothermal(double, double, double) const;
#endif


// For TrialStart, the supplied density seeds the cold search instead of selecting local continuation.
template <bool TrialStart = false>
DensityRoot solve_density(
    const HelmholtzModel& model,
    double temperature,
    double pressure,
    const std::vector<double>& mole_fractions,
    DensityBranch branch,
    std::optional<double> start,
    DensityRoot* sibling_root = nullptr,  // unanchored only: the opposite extreme stable root
    DensityScanCache* scan = nullptr,
    bool replay_pressure = false
);

double reaction_reference_log_scale(
    const HelmholtzModel& model,
    const NeutralReferenceDeclaration& declaration,
    const std::vector<double>& stoichiometry
);

EPC_API NeutralReferenceReactionDiagnostic reaction_reference(
    const HelmholtzModel& model,
    double temperature,
    double system_pressure,
    const NeutralReferenceDeclaration& declaration,
    const std::vector<double>& stoichiometry,
    const ReactionReference& reference
);

// Raw source-pressure partial; infinite_dilution selects the ion-free first-insertion limit.
EPC_API ResidualEnergyAction reference_partial_from_state(const HelmholtzModel&, double temperature,
    const std::vector<double>& composition, const std::vector<double>& stoichiometry,
    std::size_t temperature_order, std::size_t pressure_order,
    std::optional<std::size_t> parameter, const State& state, bool infinite_dilution = false, ReferenceTaylorBatch* batch = nullptr,
    std::optional<std::size_t> second_parameter = std::nullopt);

struct SpeciesActivities final {
    std::optional<double> standard_molality_mol_per_kg;
    std::optional<std::size_t> solvent_index;
    std::vector<std::optional<double>> log_activities, activities;
    std::vector<std::string> causes;
};
// EqID reaction_activity_quotient; a null state selects ideal mole fractions.
SpeciesActivities species_activities(const std::vector<double>&, const State*,
    const std::vector<NeutralReferenceReactionDiagnostic::Derivative>& = {},
    const Parameters* = nullptr, const NeutralReferenceDeclaration* = nullptr,
    ReferenceSourceBasis = ReferenceSourceBasis::RawMoleFractionInfiniteDilution);

// Evaluate multiple reaction references while reusing one solvent closure per
// resolved source pressure within the call.
EPC_API std::vector<NeutralReferenceReactionDiagnostic> reaction_references(
    const HelmholtzModel& model,
    double temperature,
    double system_pressure,
    const NeutralReferenceDeclaration& declaration,
    const std::vector<std::vector<double>>& stoichiometries,
    const std::vector<ReactionReference>& references,
    std::size_t pressure_order = 2,  // 1: dC/dP; 2: also d2C/dP2 and, with T live, d2C/dTdP
    std::optional<double> solvent_anchor = std::nullopt,  // tried first for the pure-solvent point
    std::size_t temperature_order = 0,  // 1: dC/dT; 2: also d2C/dT2
    const std::vector<std::size_t>& parameter_jets = {},  // dC/dtheta for these active coordinates, ascending
    std::size_t reference_order = 0,  // consumed C3/C4 and one-theta columns; 0 preserves lower work
    std::vector<std::vector<NeutralReferenceReactionDiagnostic::Derivative>>* species_values = nullptr,
    const std::vector<std::size_t>& pair_coordinates = {},  // ascending; d2C/dtheta_a dtheta_b for a <= b among them
    bool temperature_parameter_jets = true,  // include d2C/dT dtheta when T and parameter jets are requested
    bool errors = false  // absolute errors for the center and first partials in their own SI units
);

// Fixed T, P and background, in active parameter order. Log derivatives use natural logs.
struct HenryParameterColumn final {
    std::optional<double> log_henry, henry_constant_px, log_gamma_infinity;
    PropertyActionStatus insertion_status = PropertyActionStatus::CentralPropertyUnavailable;
    PropertyActionStatus pure_status = PropertyActionStatus::CentralPropertyUnavailable;
};
struct HenryConstant final {
    std::size_t component_index = 0;
    std::optional<double> raw_log_reference, henry_constant_px;  // density standard 1 mol/m3, H in Pa
    NeutralReferenceStatus status = NeutralReferenceStatus::Nonfinite;
    std::string message;
    MixingReference pure_liquid;
    std::optional<double> log_gamma_infinity, gamma_infinity;
    std::optional<double> log_uncertainty;  // endpoint evaluation for a secant
    std::vector<HenryParameterColumn> parameter_columns;
};
EPC_API std::vector<HenryConstant> henry_constants(const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& background, const std::vector<std::size_t>& solute_indices,
    const std::vector<std::size_t>* activity_solutes = nullptr);  // Default: qualify pure liquids for all probes.

struct SechenovEndpoint final {
    double molality;  // mol of formula units / kg of solvent
    std::optional<double> log_henry_pm;  // natural log relative to 1 Pa kg/mol
    NeutralReferenceStatus status;
    std::string message;
};
enum class SechenovStatus { EndpointUnavailable, Nonfinite, Unresolved, Available };
struct SechenovSecant final {
    std::size_t component_index;
    SechenovEndpoint salt_free, brine;
    SechenovStatus status = SechenovStatus::EndpointUnavailable;
    std::optional<double> candidate, uncertainty;  // kg/mol of formula units
    std::optional<double> coefficient() const {
        return status == SechenovStatus::Available ? candidate : std::nullopt;
    }
};
EPC_API std::vector<SechenovSecant> sechenov(const HelmholtzModel&, double temperature, double pressure,
    const std::vector<double>& solvent_fractions, const std::vector<std::size_t>& solute_indices,
    const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry, double molality,
    std::vector<double>* brine_composition = nullptr);

struct EPC_EXCEPTION IonicReferenceBackground final : std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};

EPC_API void validate_ionic_reference(const Parameters&, const std::vector<double>& solvent_fractions,
    const std::array<std::size_t, 2>& ion_indices, const std::array<int, 2>& stoichiometry);

// One regular liquid solvent root and its shared Taylor preparations.
class IonicReferencePoint final {
public:
    IonicReferencePoint(const HelmholtzModel&, double temperature, double pressure,
        const std::vector<double>& solvent_fractions);
    double log_fugacity(std::size_t component, std::size_t temperature_order, std::size_t pressure_order);

private:
    const HelmholtzModel& model_;
    const double temperature_, pressure_;
    const State state_;
    ReferenceTaylorBatch batch_;
};

struct InfiniteDilutionReference final {
    bool matches(const HelmholtzModel&, double, double, const std::vector<double>&) const;
    policy::SolverOptions solver_options;
    std::shared_ptr<const char> model;
    double temperature = 0.0, pressure = 0.0;
    std::vector<double> solvent_fractions;
    PropertyActionStatus solvent_status = PropertyActionStatus::CentralPropertyUnavailable;
    std::string solvent_cause;
    std::optional<core::Convergence> solvent_convergence;
    std::optional<std::array<std::size_t, 2>> ion_indices;
    std::array<double, 2> log_fugacity{};  // analytic ion ln(phi) limit
    double molality = 0.0;  // the zero-solute limit, mol/kg
    std::optional<double> convergence_error;  // no terminal sequence is measured
    std::optional<double> pure_solvent_log_fugacity;
    std::optional<State> pure_solvent_state, solvent_state;
    std::array<PropertyActionDiagnostics, 2> diagnostics;
    std::vector<std::array<ResidualEnergyAction, 2>> parameter_derivative;
};

struct SolventActivity final {
    std::optional<std::variant<double, core::Stop>> mole_fraction_osmotic_coefficient;
    std::optional<double> solvent_activity;
    std::optional<std::variant<double, core::Stop>> osmotic_coefficient;
    std::vector<std::optional<double>> solvent_activity_parameter_derivative, osmotic_parameter_derivative;
    std::vector<PropertyActionStatus> parameter_status;
    std::vector<std::string> parameter_cause;
    PropertyActionStatus status = PropertyActionStatus::CentralPropertyUnavailable;
    std::string cause, osmotic_cause;
    State state;
};
EPC_API InfiniteDilutionReference solvent_reference(const HelmholtzModel&, double, double, const std::vector<double>&,
    std::optional<double> density = std::nullopt);
EPC_API SolventActivity solvent_activity(const HelmholtzModel&, double, double, const std::vector<double>&,
    const InfiniteDilutionReference&, std::optional<State> state = std::nullopt,
    std::optional<double> formula_solute_ratio = std::nullopt);

enum class OsmoticPressureStatus { Available, ConstantVolumeOnly, PressureLimit, NoCrossing, Unresolved };
struct OsmoticEndpoint final {
    State pure;
    double osmotic_pressure_pa, residual_j_per_mol, projected_error_pa, pressure_tolerance_pa;
};
struct OsmoticPressure final {
    OsmoticPressureStatus status = OsmoticPressureStatus::Unresolved;
    std::string cause;
    std::optional<State> solution, pure_at_solution_pressure;
    std::optional<OsmoticEndpoint> lower, upper;
    std::optional<double> osmotic_pressure_constant_volume, ln_solvent_activity, trial_pressure_pa;
    std::optional<DensityPressureClosure> trial_closure;
    double chemical_tolerance_j_per_mol;
    const OsmoticEndpoint* candidate() const {
        if (!lower) return nullptr;
        return std::abs(lower->residual_j_per_mol) <= std::abs(upper->residual_j_per_mol) ? &*lower : &*upper;
    }
    std::optional<double> value() const {
        if (status != OsmoticPressureStatus::Available) return {};
        return candidate()->osmotic_pressure_pa;
    }
};
enum class OsmoticRequest { Exact, ConstantVolume };
EPC_API OsmoticPressure osmotic_pressure(const HelmholtzModel&, double temperature, double pressure,
    const std::vector<double>& composition, std::size_t solvent, OsmoticRequest request = OsmoticRequest::Exact,
    const InfiniteDilutionReference* reference = nullptr);

struct OsmoticAction final {
    std::optional<double> action;
    PropertyActionStatus status = PropertyActionStatus::CentralPropertyUnavailable;
};
// Directional increments of Pi [Pa], Pi_cv [Pa], ln(a_s) [1], in that order.
using OsmoticRows = std::array<OsmoticAction, 3>;
struct OsmoticDerivatives final {
    std::vector<OsmoticRows> first;
    std::vector<std::vector<OsmoticRows>> second;  // symmetric, indexed by the two input axes
};

// One caller-owned liquid point. ConstantVolume prepares both common-pressure rows.
// Exact promotes that same point once, retaining the endpoint or its refusal across orders.
class OsmoticPressureChart final {
    std::size_t solvent_ = 0;
    OsmoticRequest request_ = OsmoticRequest::ConstantVolume;
    OsmoticPressure closure_{};
public:
    const OsmoticPressure& prepare(const HelmholtzModel&, double temperature, double pressure,
        const std::vector<double>& composition, std::size_t solvent, OsmoticRequest);
    OsmoticDerivatives derivatives(const HelmholtzModel&,
        const std::vector<PressureActionDirection>& axes, bool hessian) const;
};

struct ApparentValue final {
    PropertyActionStatus status = PropertyActionStatus::CentralPropertyUnavailable;
    std::string cause;
    std::optional<double> value, subtraction_error;
};
struct ApparentProperties final {
    MixingReference background, solution;
    std::optional<MixingReference> diluted;
    ApparentValue volume, isobaric_heat_capacity, enthalpy, enthalpy_limit, relative_enthalpy;
    std::optional<ApparentValue> dilution_enthalpy;
};
EPC_API ApparentProperties apparent_properties(const HelmholtzModel&, double, double,
    const std::vector<double>& background_moles, const std::array<std::size_t, 2>& ions,
    const std::array<int, 2>& stoichiometry, double increment_mol, std::optional<double> final_increment_mol = {});

struct AqueousPH final {
    PropertyActionStatus status = PropertyActionStatus::CentralPropertyUnavailable;
    std::string cause;
    std::optional<double> activity, ph;
};
EPC_API AqueousPH aqueous_ph(const HelmholtzModel&, double, double, const std::vector<double>&,
    const InfiniteDilutionReference&, std::size_t hydrogen, std::size_t water, double standard_molality,
    const std::string& gauge);

struct ElectrolyteActivity final {
    policy::SolverOptions solver_options;
    std::vector<double> reference_solvent_fractions;
    std::array<double, 2> single_ion{};
    double mean_ionic_mole_fraction_scale = 0.0;
    double mean_ionic_log_molality_scale = 0.0;
    double mean_ionic_molality_scale = 0.0;
    double mean_ionic_molarity_scale = 0.0;
    double ionic_strength_mol_per_kg = 0.0, ionic_strength_mol_per_m3 = 0.0;
    std::vector<double> solute_molalities, solute_molarities;
    std::optional<std::variant<double, core::Stop>> osmotic_coefficient;
    std::vector<double> osmotic_parameter_derivative;
    std::vector<ResidualEnergyAction> mean_ionic_parameter_derivative;
    State state;
};

struct ElectrolyteInputDirection final {
    double temperature = 0.0, pressure = 0.0, molality = 0.0;
};
struct ElectrolyteInputAction final {
    policy::SolverOptions solver_options;
    double mean_ionic = NAN, osmotic = NAN;
    std::array<double, 2> reference_column{};  // analytic limit column
    std::optional<core::Convergence> refusal_convergence, first_numerical_failure;
    PropertyActionStatus status = PropertyActionStatus::Nonfinite;
    std::string message;
};
ElectrolyteInputAction electrolyte_input_action(const HelmholtzModel&, double temperature, double pressure,
    const std::vector<double>& solvent, const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry,
    double molality, const InfiniteDilutionReference&, const ElectrolyteActivity&,
    const ElectrolyteInputDirection&);

EPC_API std::vector<double> formula_composition(
    const std::vector<double>& solvent_fractions,
    const Parameters& parameters,
    const std::array<std::size_t, 2>& ion_indices,
    const std::array<int, 2>& stoichiometry,
    double molality, const std::optional<std::vector<double>>& finite_solute_molalities = std::nullopt,
    double* declared_solute_ratio = nullptr
);

EPC_API InfiniteDilutionReference infinite_dilution_reference(
    const HelmholtzModel& model,
    double temperature,
    double pressure,
    const std::vector<double>& solvent_fractions,
    const std::array<std::size_t, 2>& ion_indices,
    const std::array<int, 2>& stoichiometry,
    std::optional<double> solvent_density = std::nullopt
);

EPC_API ElectrolyteActivity electrolyte_activity(
    const HelmholtzModel& model,
    double temperature,
    double pressure,
    const std::vector<double>& solvent_fractions,
    const std::array<std::size_t, 2>& ion_indices,
    const std::array<int, 2>& stoichiometry,
    double molality,
    const InfiniteDilutionReference& reference,
    std::optional<double> finite_density = std::nullopt,
    const std::optional<std::vector<double>>& finite_solute_molalities = std::nullopt,
    std::vector<double>* returned_composition = nullptr
);

// The packing coefficient c = sum_i component[i] with component[i] = (pi/6) N_A 1e-30 x_i m_i d_i^3 [m^3 per
// amount of x], so eta = c / V; temperature_derivative is dc/dT at fixed x. The ideal-gas base takes c = 1 with zero partials.
template <typename Base>
struct PackingTermsValues final {
    Base coefficient = 0.0;
    Base temperature_derivative = 0.0;
    std::vector<Base> component;
};

namespace properties {
// Unit-amount residual Helmholtz coefficients in V+t.
EPC_API Taylor<3> density_volume_taylor(const HelmholtzModel& model, double temperature, double density,
    const std::vector<double>& composition, double& gradient_floor);

// The factorized mass-action Jacobian of the solved site fractions; a singular or ill-conditioned one
// throws, or with `status` is reported there.
void site_factorization(AssociationJacobian& factorization, const std::vector<double>& sites,
    const std::vector<double>& composition, const Parameters& parameters, double number_density,
    const std::vector<double>& delta, PropertyActionStatus* status = nullptr, AssociationWorkspace* scratch = nullptr);
bool regular_density(double density, double slope, const std::optional<core::Convergence>& record);
// ALG-DENSITY search domain in mol/m3: DENSITY_LOWER_FRACTION of P/RT to DENSITY_UPPER_FRACTION of the
// admitted density cap; log_nodes spaces `intervals` cells geometrically.
std::array<double, 2> density_search_domain(double temperature, double pressure, double cap);
// Bisect a declared feasible/infeasible interval to adjacent representable endpoints.
template<class Predicate>
void finite_boundary(double& inside, double& outside, Predicate admitted) {
    while (std::nextafter(inside, outside) != outside) {
        const double mid = inside + (outside - inside) / 2;
        (admitted(mid) ? inside : outside) = mid;
    }
}

struct IonPairDensityDomain {
    std::optional<core::Convergence> unresolved;
    std::vector<std::array<double, 2>> intervals;
    double minimum_b = std::numeric_limits<double>::infinity();
};
double maximum_ion_pair_coupling(double bjerrum_length, const Parameters& parameters);
IonPairDensityDomain ion_pair_density_domain(double temperature, const std::vector<double>& composition,
    const Parameters& parameters, double lower, double upper, double amount = 1.);
std::vector<double> log_nodes(double log_lower, double log_upper, std::size_t intervals);
inline std::optional<std::string> liquid_reference_refusal(const State& state) {
    return state.density_loop.density_reference_refusal(state.density_branch, state.molar_density, DensityBranch::Liquid);
}
// Anchored closure, regularity-checked; a failed anchor is retried once cold on the same branch.
State close_density(const HelmholtzModel& model, double temperature, double pressure,
                    const std::vector<double>& composition, DensityBranch branch, std::optional<double> prior_density, bool fixed_parameters = false,
                    bool derived_properties = false);
}  // namespace properties

}  // namespace epcsaft
