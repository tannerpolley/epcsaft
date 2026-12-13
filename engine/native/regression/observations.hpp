#pragma once
#include <functional>
#include "core/export.hpp"

#include "equilibrium/problem.hpp"
#include "regression/coordinates.hpp"

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace epcsaft::equilibrium { struct EquilibriumWorkLimits; }

namespace epcsaft::regression {

// The built-in observation inventory. Values come from the shared owners only:
// Properties supplies virials at vacuum and pressure-closed density and heat capacities.
// PartialPressure is P sum_{i in S} y_i on the declared equilibrium problem.
// MixtureOsmoticCoefficient is -ln a_w / (M_w sum_j m_j) of a full electroneutral liquid composition in one solvent.
enum class ObservationKind {
    MeanIonicActivityCoefficient, OsmoticCoefficient, MixtureOsmoticCoefficient, SolvationGibbsEnergy, TransferGibbsEnergy, BulkRelativePermittivity,
    Density, IsobaricHeatCapacity, EquilibriumIsobaricHeatCapacity, PhaseDensity, EquilibriumPressure, EquilibriumTemperature, PhaseMoleFraction,
    PhaseFraction, PartialPressure, PhaseAmountRatio, PhaseSolventActivity, LogEquilibriumConstant, AdditionEnthalpy, SaturationCappedAdditionEnthalpy, SystemEnthalpy, FeedEnthalpy, Stability,
    PhaseBulkRelativePermittivity, AssociationSiteFraction, PhaseSoluteActivity, PhaseConcentration, LogLinear, CountercurrentConcentration,
    IsochoricHeatCapacity, EnthalpyOfVaporization, SolidAmount, SolidSaturationIndex, CellPotential, SecondVirial, ThirdVirial,
    SpeedOfSound, IsothermalCompressibility, ThermalExpansivity, JouleThomson,
    ExcessEnthalpy, ExcessVolume, InfiniteDilutionActivityCoefficient, HenryConstant
};
EPC_API bool addition(ObservationKind kind);
EPC_API bool pressure_closed(ObservationKind kind);
EPC_API bool electrolyte_observation(ObservationKind kind);
bool direct_observation(ObservationKind kind);
bool insertion_observation(ObservationKind kind);
bool batchable(ObservationKind kind);
enum class ResidualForm { Difference, LogRatio };
enum class ObservationStatus {
    NotEvaluated, Available, ReferenceUnavailable, DensityUnavailable, CentralSolveUnavailable, TopologyEvent, MissingMolarMass,
    ThermochemistryUnavailable, NonpositiveLogArgument, ActionUnavailable, Nonfinite, InadmissibleTrial, HeldSpecies
};
EPC_API const char* observation_status_name(ObservationStatus status) noexcept;

struct Countercurrent final {
    std::vector<equilibrium::EquilibriumProblem> stages;
    std::vector<std::vector<double>> fixed_feeds, aqueous_transfer, organic_transfer;  // transfer columns by outlet component
    double volume_m3 = 0.0, link_tolerance = 0.0;
    std::size_t max_sweeps = 0;
};

struct Observation final {
    ObservationKind kind = ObservationKind::Density;
    // Virials use only T (K) and normalized composition. Pressure closure also needs P (Pa) and the branch.
    double temperature = 0.0;
    double pressure = 0.0;
    std::vector<double> composition;
    std::array<std::size_t, 2> ion_indices{};
    std::array<int, 2> stoichiometry{};
    double molality = 0.0;
    double analytical_solute_molality = 0.0;  // mol/kg solvent, before chemical speciation; reporting only
    std::optional<std::vector<double>> finite_solute_molalities;
    std::vector<double> reference_composition;
    DensityBranch branch = DensityBranch::Unspecified;
    // Equilibrium kinds: the declared problem; `phase` indexes its phases, `species` is a
    // nonempty set inside that phase's support (PhaseMoleFraction and PartialPressure sum the set).
    equilibrium::EquilibriumProblem problem;
    equilibrium::EquilibriumProblem final_problem;
    double feed_amount = 0.0;
    double basis_amount = 0, loading_cap = 0;
    std::array<double, 2> loading_bounds{};
    std::vector<double> loading_grid;
    std::string reaction;  // Named reaction source for LogEquilibriumConstant or calibration law for CellPotential.
    std::size_t phase = 0;
    std::vector<std::size_t> species;
    std::size_t denominator_phase = 0;
    std::vector<std::size_t> denominator_species;
    // Density and PhaseDensity: kg/m^3 through the fixed molar masses instead of mol/m^3.
    bool mass_basis = false;
    // The reported value in the prediction's unit, the residual form and, for Difference,
    // the positive nondimensionalization scale in that unit (not an uncertainty).
    double observed = 0.0;
    ResidualForm form = ResidualForm::Difference;
    double scale = 1.0;
    equilibrium::StabilityOptions stability_options;
    std::optional<equilibrium::EquilibriumProblem> pressure_reference;
    double pressure_ratio = 1.0;
    std::optional<std::size_t> site{};
    std::optional<std::size_t> solvent{};
    bool negative_log10 = false;
    std::vector<std::pair<double, Observation>> log_terms{};  // selectors on this row's problem
    std::optional<Countercurrent> countercurrent;
    std::vector<DensityBranch> pure_branches;  // Excess rows, in component order.
    double electron_count = 0.0;  // CellPotential only
};

struct HydrationHold final {
    Observation reference;  // SolvationGibbsEnergy, target in observed (J/mol)
    double lower = 0.0, upper = 0.0;
    double energy_tolerance = 0.0, diameter_tolerance = 0.0;
    int maximum_iterations = 0;
};
// correction is the last Newton step |H/H_d| (Angstrom); uncertainty bounds the achieved diameter
// error, min(correction, bracket width), the quantity the diameter criterion accepts.
struct HoldResult final {
    double energy_error = 0.0, correction = 0.0, uncertainty = 0.0, derivative = 0.0;
    std::vector<double> parameter_derivative;
    int iterations = 0;
    core::NumericalRank rank;
};
struct EvaluatedCoordinates final {
    Parameters parameters;
    std::vector<ActiveParameter> active;
    std::vector<double> physical, map;  // independent EOS, held Born, then reaction rows; row-major D
    std::vector<HoldResult> holds;
    std::map<std::string, ReactionLogPolynomial> reaction_laws;
};
EPC_API EvaluatedCoordinates evaluate_coordinates(const Parameters& parameters, const CoordinateSet& set,
    const std::vector<double>& optimizer, const std::vector<HydrationHold>& holds,
    const std::optional<ThermochemistryRecord>& thermochemistry = {}, const policy::SolverOptions& solver_options = {});

// d(value)/d(theta) in EOS-row order, then the requested reaction-coordinate order;
// Value units per native coefficient unit. Check status before using the dense row.
// On a virial refusal, virial_columns identifies the missing directions and retains the others.
struct PredictionGradient final {
    std::vector<double> value;
    ObservationStatus status = ObservationStatus::ActionUnavailable;
    std::string message;
    std::vector<ResidualEnergyAction> parameter_actions{};
    std::optional<core::Convergence> first_numerical_failure, refusal_convergence;
    std::vector<double> raw_minimum;
    std::optional<double> central_value{};
    std::vector<VirialParameterColumn> virial_columns{};  // Retain individual columns on action refusal.
};
struct ObservationInputDirection final {
    equilibrium::SolvedStateActionDirection state;
    double molality = 0.0;
    double analytical_solute_molality = 0.0;  // mol/kg solvent, before chemical speciation; reporting only
};

class ReferenceCache;

struct Prediction final {
    struct ReferenceCenter final {
        std::shared_ptr<const char> model;
        Observation declaration;
        std::optional<MixingProperties> mixing;
        std::vector<HenryConstant> insertions;
    };
    std::shared_ptr<const ReferenceCenter> reference_center;
    std::shared_ptr<const HenryConstant> insertion;  // Selected probe in the shared reference center.
    class VirialCenter;
    std::shared_ptr<const VirialCenter> virial_center;
    class ElectrolyteCenter;
    struct CountercurrentCenter final {
        Countercurrent declaration;
        std::vector<std::optional<equilibrium::CompiledSystem>> compiled;
        std::vector<std::optional<equilibrium::EquilibriumResult>> solved;
    };
    std::shared_ptr<const ElectrolyteCenter> electrolyte_center;
    std::shared_ptr<const CountercurrentCenter> countercurrent;
    policy::SolverOptions solver_options;
    std::optional<InfiniteDilutionReference> reference, second_reference;
    std::optional<ElectrolyteActivity> activity;
    std::optional<State> state, reference_state;
    std::optional<double> value;
    std::optional<double> analytical_osmotic_coefficient;
    std::string analytical_osmotic_cause;
    std::string unit;
    ObservationStatus status = ObservationStatus::Nonfinite;
    std::string message;
    std::optional<double> residual;  // the declared form, unweighted
    std::vector<std::string> component_ids;
    std::optional<equilibrium::RefusedOperation> refused_operation;
    std::optional<core::Convergence> convergence, refusal_convergence;  // the latter belongs to a blocking operation
    std::optional<core::Convergence> first_numerical_failure;
    // Pressure closure: the branch the closure resolved (Unspecified when one stable root exists) and the count.
    std::optional<DensityBranch> branch;
    std::optional<std::size_t> stable_root_count;
    std::optional<bool> requested_tolerance_met;
    std::optional<equilibrium::EquilibriumResult> solved;  // the accepted central solve or the refused standalone pressure solve
    std::optional<equilibrium::CompiledSystem> compiled;    // the problem it solved, reused by differentiate
    std::shared_ptr<const equilibrium::EquilibriumProblem> solved_request, final_solved_request;  // effective solve declarations
    std::shared_ptr<const equilibrium::SolvedStateCaloricCenter> caloric_center, final_caloric_center;
    std::optional<equilibrium::EquilibriumResult> final_solved;
    std::optional<equilibrium::CompiledSystem> final_compiled;
    std::shared_ptr<const Observation> addition_declaration;
    std::shared_ptr<equilibrium::SaturationSearch> saturation;
    std::optional<double> saturation_loading, endpoint_loading, added_amount, enthalpy_difference;
    std::string cap_branch;
    std::shared_ptr<equilibrium::StabilityMeasure> stability;
    std::shared_ptr<equilibrium::StabilityReport> supplied_stability;
    bool supplied_available = false;
    std::shared_ptr<const Prediction> pressure_reference;
    double reference_pressure_ratio = 1.0;
    std::vector<double> stability_raw_gradient;

};


// Admission by name: finite inputs, phase/species indices inside the declared problem.
using equilibrium::same_reaction;
EPC_API bool same_state(const Observation& left, const Observation& right);
Observation pressure_reference_row(const Observation& observation);
// Returns whether compiled predicates remain after declaration admission.
EPC_API bool validate_declaration(const Observation&, const HelmholtzModel&, const CalibrationLaws& = {});
EPC_API void validate(const Observation& observation, const HelmholtzModel& model,
              const equilibrium::CompiledSystem* prepared = nullptr, const CalibrationLaws& calibration_laws = {});
EPC_API void project_prediction(const HelmholtzModel& model, const Observation& observation, Prediction& prediction,
    const CalibrationLaws& calibration_laws = {});
class ReferenceCache final {
private:
    friend struct ObservationPredictor;
    friend EPC_API std::vector<PredictionGradient> differentiate_group(const HelmholtzModel&, const std::vector<const Observation*>&,
        const Prediction&, const CoordinateSet&, const std::vector<ObservationInputDirection>&,
        const std::function<void(const double*, double*)>&, ReferenceCache*, const CalibrationLaws&);
    friend void set_previous_initial(ReferenceCache&, const Prediction*);
    friend void clear_pressures(ReferenceCache&);
    std::vector<std::pair<Observation, InfiniteDilutionReference>> infinite_dilution;
    std::vector<std::pair<Observation, Prediction>> pressures;
    struct HeatEndpoint {
        bool feed;
        Observation row;
        std::shared_ptr<const equilibrium::EquilibriumProblem> start;
        std::vector<double> start_coordinates;
        Prediction center;
        std::optional<PredictionGradient> gradient;
    };
    std::vector<HeatEndpoint> heat;
    bool fitted_initial = false;
    std::shared_ptr<const char> model_;
    std::vector<ReactionCoordinate> reaction_columns;
    void bind(const HelmholtzModel& model) {
        if (!model_) model_ = model.identity();
        if (model_ != model.identity()) throw std::invalid_argument("observation reference cache model mismatch");
    }
};
void set_previous_initial(ReferenceCache&, const Prediction*);
void clear_pressures(ReferenceCache&);

EPC_API Prediction predict(
    const HelmholtzModel& model, const Observation& observation,
    const std::optional<equilibrium::EquilibriumResult>& start = std::nullopt,
    std::optional<equilibrium::CompiledSystem> prepared = std::nullopt, ReferenceCache* references = nullptr,
    const Prediction* previous = nullptr, const HelmholtzModel* previous_model = nullptr,
    bool same_parameters = false,
    std::chrono::steady_clock::time_point deadline = std::chrono::steady_clock::time_point::max(),
    const std::vector<const Observation*>& admission = {}, bool recover_bubble = false,
    const Prediction* earlier = nullptr, const equilibrium::DriverLimits* limits = nullptr, const CalibrationLaws& calibration_laws = {}
);
EPC_API Prediction predict_validated(const HelmholtzModel& model, const Observation& observation,
    std::shared_ptr<const equilibrium::PreparedSuppliedTrials> supplied = {}, const Prediction* start = nullptr,
    const equilibrium::EquilibriumWorkLimits* limits = nullptr, std::vector<std::string> component_ids = {},
    const CalibrationLaws& calibration_laws = {});
EPC_API PredictionGradient differentiate(
    const HelmholtzModel& model, const Observation& observation, const Prediction& prediction,
    const CalibrationLaws& calibration_laws = {}
);
EPC_API std::vector<PredictionGradient> differentiate_group(
    const HelmholtzModel& model, const std::vector<const Observation*>& observations, const Prediction& prediction,
    const CoordinateSet& coordinates = {},
    const std::vector<ObservationInputDirection>& inputs = {},
    const std::function<void(const double*, double*)>& optimizer_action = {}, ReferenceCache* references = nullptr,
    const CalibrationLaws& calibration_laws = {}
);
enum class CheckMetric { AbsoluteDifference, AbsoluteLog10Ratio };
EPC_API std::pair<double, double> check_error(CheckMetric metric, const Observation& row, double prediction);

// r = (y - y_obs) / scale, or ln(y / y_obs) for positive y and y_obs; dr/dy = 1/scale or 1/y.
EPC_API std::optional<double> residual(const Observation& observation, double value, ObservationStatus& status);
EPC_API double residual_slope(const Observation& observation, double value);

}  // namespace epcsaft::regression
