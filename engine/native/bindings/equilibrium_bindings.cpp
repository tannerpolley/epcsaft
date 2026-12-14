#include "equilibrium/problem.hpp"
#include "equilibrium/one_component_two_density.hpp"
#include "equilibrium/boundary_event.hpp"
#include "equilibrium/characteristic.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "equilibrium/superancillary.hpp"
#include "equilibrium_record.hpp"

#include "domain_reports.hpp"
#include "fields.hpp"
#include "solver_options.hpp"

#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <map>
#include <optional>
#include <utility>

namespace nb = nanobind;
using namespace nb::literals;
namespace epcsaft::equilibrium {

// Python opens this only while the epcsaft logger is at DEBUG; it collects the calling thread's Ipopt iterations.
struct IpoptIterations final {
    bool active = false;
    std::vector<IpoptIterationRecord> records;
    std::vector<IpoptIterationRecord>* previous = nullptr;
    IpoptIterations& enter();
    bool exit(const nb::args&);
};
IpoptIterations& IpoptIterations::enter() {
    core::Scope scope("ipopt_iterations");
    if (active) throw std::runtime_error("capture is already active");
    records.clear();
    active = true;
    previous = std::exchange(ipopt_iteration_log(), &records);
    return *this;
}
bool IpoptIterations::exit(const nb::args&) {
    core::Scope scope("ipopt_iterations");
    if (!active) throw std::runtime_error("capture is not active");
    ipopt_iteration_log() = previous;
    active = false;
    return false;
}

static void phase_domains(std::vector<OutsideDomain>& rows, const HelmholtzModel& model,
                          const EquilibriumResult& result, std::size_t row = 0) {
    if (result.has_state())
        for (std::size_t i = 0; i < result.phase_count; ++i)
            outside_domains(rows, model.parameters(), model.domains.get(), result.mole_fractions, result.temperature, result.pressure, row, i);
}

static auto equilibrium_domains(EquilibriumResult&& result, const HelmholtzModel* model) {
    return bindings::domain_result(std::move(result), model,
        [&](auto& rows, const auto& r) { phase_domains(rows, *model, r); });
}

template<class Function>
static auto native_solve(Function&& solve) {
    nb::gil_scoped_release release;
    return solve();
}

// Preserve each bound signature while tracing the full call, including input refusals.
template<class R, class... Args>
static auto traced(const char* name, R (*function)(Args...)) {
    return [name, function](Args... args) {
        core::Scope scope(name);
        return function(std::forward<Args>(args)...);
    };
}

template<class C, class R, class... Args>
static auto traced(const char* name, R (C::*method)(Args...) const) {
    return [name, method](const C& self, Args... args) {
        core::Scope scope(name);
        return (self.*method)(std::forward<Args>(args)...);
    };
}

void register_equilibrium(nb::module_& module) {
    EPCSAFT_CLASS(module, PureSaturationResult)
        EPCSAFT_READONLY(PureSaturationResult, status, message, temperature_k, pressure_pa, liquid_density_mol_per_m3,
            vapor_density_mol_per_m3, first_derivative, second_derivative, gradient, hessian)
        .def_prop_ro("available", &PureSaturationResult::available);
    module.def("pure_saturation_pressure", traced("pure_saturation_pressure", &pure_saturation_pressure), "model"_a, "temperature_k"_a, "derivative_order"_a = 0);
    module.def("pure_saturation_temperature", traced("pure_saturation_temperature", &pure_saturation_temperature), "model"_a, "pressure_pa"_a, "derivative_order"_a = 0);
    module.def("pure_critical_temperature", traced("pure_critical_temperature", &pure_critical_temperature), "model"_a);
    module.def("model_active_parameters", traced("model_active_parameters", &HelmholtzModel::active_parameters), "model"_a);
    EPCSAFT_ENUM(module, SuperancillaryStop, RequestedLimit, CriticalLimit, DriverRefusal, UnresolvedReference, UnresolvedInterval);
    EPCSAFT_ENUM(module, SuperancillaryQueryCause, Available, OutsideCertifiedDomain);
    EPCSAFT_RESULT(module, SaturationValues, rho_L, rho_V, P_sat);
    EPCSAFT_RESULT_AS(module, SuperancillaryQuery<SaturationValues>, "SuperancillaryTemperatureQuery", value, cause);
    EPCSAFT_RESULT_AS(module, SuperancillaryQuery<double>, "SuperancillaryPressureQuery", value, cause);
    EPCSAFT_RESULT(module, SuperancillaryErrors, discrepancy, reference_uncertainty, combined);
    EPCSAFT_RESULT(module, SuperancillaryStats, driver_solves, intervals, validation_points, minimum_precision_bits,
        maximum_precision_bits, build_seconds);
    EPCSAFT_RESULT(module, SuperancillaryDomain, T_min, T_max, P_min, P_max, T_critical, P_critical, rho_critical);
    EPCSAFT_DOMAIN_CLASS(module, Superancillary)
        .def_prop_ro("domain", &Superancillary::domain)
        .def_prop_ro("observed_errors", &Superancillary::observed_errors, nb::rv_policy::reference_internal)
        .def_prop_ro("build_stats", &Superancillary::build_stats, nb::rv_policy::reference_internal)
        .def_prop_ro("stop", &Superancillary::stop)
        .def_prop_ro("stop_reason", &Superancillary::stop_reason)
        .def("at_temperature", traced("superancillary.at_temperature", &Superancillary::at_temperature), "T"_a)
        .def("temperature_at_pressure", traced("superancillary.temperature_at_pressure", &Superancillary::temperature_at_pressure), "P"_a)
        .def("rho_L", [](const Superancillary& s, double t) -> std::optional<double> {
            const auto result = s.at_temperature(t);
            return result.value ? std::optional(result.value->rho_L) : std::nullopt;
        }, "T"_a)
        .def("rho_V", [](const Superancillary& s, double t) -> std::optional<double> {
            const auto result = s.at_temperature(t);
            return result.value ? std::optional(result.value->rho_V) : std::nullopt;
        }, "T"_a)
        .def("P_sat", [](const Superancillary& s, double t) -> std::optional<double> {
            const auto result = s.at_temperature(t);
            return result.value ? std::optional(result.value->P_sat) : std::nullopt;
        }, "T"_a)
        .def("T_sat", [](const Superancillary& s, double p) { return s.temperature_at_pressure(p).value; }, "P"_a);
    module.def("build_superancillary", [](const HelmholtzModel& model, double t_min, std::optional<double> t_max,
        std::optional<double> tolerance) {
        auto result = native_solve([&] { return build_superancillary(model, t_min, t_max, tolerance); });
        return bindings::domain_result(std::move(result), &model,
            [&](auto& rows, const Superancillary& result) {
                if (const auto& d = result.domain()) {
                    const std::vector<double> pure{1.0};
                    outside_domains(rows, model.parameters(), model.domains.get(), pure, d->T_min, d->P_min, 0);
                    if (d->T_max != d->T_min || d->P_max != d->P_min)
                        outside_domains(rows, model.parameters(), model.domains.get(), pure, d->T_max, d->P_max, 1);
                }
            });
    }, "model"_a, "T_min"_a, "T_max"_a.none() = nb::none(), "tolerance"_a.none() = nb::none());

    EPCSAFT_RESULT_AS(module, core::ConditioningObservation, "ConditioningObservation", operation, basis, norm, method, cause, point_kind, criterion,
            dimension, rank, precision_bits, attempt, stage, iteration, threshold, condition, matrix_norm, error,
            criterion_value, coordinates, row_scale, column_scale, controls, phase, component, export_displacement, available)
        EPCSAFT_REPR(ConditioningObservation, "operation", "basis", "rank", "dimension", "condition", "cause", "available");
    EPCSAFT_RESULT_AS(module, core::NumericalRank, "NumericalRank", basis, dimension, rank, threshold, observation, first_conditioning_warning)
        EPCSAFT_REPR(NumericalRank, "basis", "dimension", "rank", "threshold", "first_conditioning_warning");
    EPCSAFT_ENUM(module, Quantity, Linear, Positive, LogPositive);
    EPCSAFT_ENUM(module, ComparisonMode, Strict, EstimatedError);
    EPCSAFT_RECORD(module, NumericalEstimate, absolute, chart, available, resolved, cause)
        EPCSAFT_REPR(NumericalEstimate, "absolute", "chart", "available", "resolved", "cause");
    EPCSAFT_RECORD(module, ComparisonEligibility, declaration, branch, phase_matching, inventory,
            residual_a, residual_b, admission_a, admission_b);
    EPCSAFT_RESULT(module, EquilibriumComparison, judgment, cause, difference, chart_difference, radius_sum);
    module.def("compare_equilibrium_quantity", &compare_equilibrium_quantity,
        "quantity"_a, "a"_a, "b"_a, "ordinary_allowance"_a,
        "estimate_a"_a, "estimate_b"_a, "eligibility"_a, "mode"_a);
    module.def("project_numerical_estimate", &project_numerical_estimate<double>,
        "value"_a, "mapped"_a, "radius"_a, "positive"_a, "constant"_a);
    EPCSAFT_RESULT(module, EquilibriumNumericalEstimates, basis, cause, source_reference_method, rank, dimension, precision_bits, threshold,
            condition, inverse_norm, backward_error, residuals, row_terms, row_inner, row_floor, physical_scale,
            temperature, pressure, loading, densities, packing, composition, amounts);
    module.def("equilibrium_numerical_estimates", nb::overload_cast<const HelmholtzModel&, const EquilibriumResult&>(
        &equilibrium_numerical_estimates), "model"_a, "result"_a);
    module.def("equilibrium_numerical_estimates", nb::overload_cast<const IdealMoleFraction&, const EquilibriumResult&>(
        &equilibrium_numerical_estimates), "model"_a, "result"_a);
    module.def("property_asl_record", &asl_property_record, "document"_a, "model"_a, "require_phase_identity"_a,
        "solids"_a, "neutral_reference"_a.none(), "solvent"_a.none() = nb::none());
    module.def("property_asl_rows", [](const HelmholtzModel& model, std::size_t solid_count) {
        const AslPropertyRows rows(model.parameters().component_count(), solid_count);
        return std::map<std::string, std::size_t>{
            {"density", rows.density}, {"molar_enthalpy", rows.molar_enthalpy},
            {"first_ln_fugacity_coefficient", rows.first_ln_fugacity_coefficient}, {"first_solid", rows.first_solid},
            {"osmotic_pressure", rows.osmotic_pressure}, {"osmotic_pressure_constant_volume", rows.osmotic_pressure_constant_volume},
            {"ln_solvent_activity", rows.ln_solvent_activity}, {"compressibility_factor", rows.compressibility_factor},
            {"speed_of_sound", rows.speed_of_sound}, {"isothermal_compressibility", rows.isothermal_compressibility},
            {"isobaric_expansivity", rows.isobaric_expansivity}, {"joule_thomson_coefficient", rows.joule_thomson_coefficient}};
    }, "model"_a, "solid_count"_a);
    module.def("ionic_reference_asl_record", [](const ParameterDocument& document, const HelmholtzModel& model,
            const std::vector<double>& solvent, const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry) {
        validate_ionic_reference(model.parameters(), solvent, ions, stoichiometry);
        AslRecordWriter writer;
        AslModelRecord snapshot{document, model.active_parameters(), model.thermochemistry()};
        auto options = model.solver_options();
        AslIonicReference reference{solvent, ions, stoichiometry};
        visit(writer, snapshot, options, reference);
        return writer.finish();
    }, "document"_a, "model"_a, "solvent_fractions"_a, "ions"_a, "stoichiometry"_a);
    module.attr("IDEAL_MOLE_FRACTION_STANDARD_STATE_ID") = IDEAL_MOLE_FRACTION_STANDARD_STATE_ID;
    module.attr("IDEAL_MOLARITY_STANDARD_STATE_ID") = IDEAL_MOLARITY_STANDARD_STATE_ID;
    EPCSAFT_CLASS(module, IdealMoleFraction)
        .def("__init__", [](IdealMoleFraction* self, std::vector<std::string> ids, std::vector<int> charges, nb::object options,
            std::optional<std::string> basis, std::optional<double> volume, std::optional<std::string> solvent) {
            new (self) IdealMoleFraction(std::move(ids), std::move(charges), bindings::solver_options(options, ROW_SCOPE),
                std::move(basis), volume, std::move(solvent));
        }, "component_ids"_a, "charge_number"_a, "solver_options"_a.none() = nb::none(),
           "activity_basis"_a.none() = nb::none(), "solution_volume_m3"_a.none() = nb::none(),
           "unit_activity_solvent"_a.none() = nb::none())
        EPCSAFT_READONLY(IdealMoleFraction, component_ids, charge_number, activity_basis, solution_volume_m3, unit_activity_solvent)
        EPCSAFT_SOLVER_OPTIONS(IdealMoleFraction, ROW_SCOPE);
    EPCSAFT_RESULT(module, SpeciesActivities, log_activities, activities, causes, solvent_index, standard_molality_mol_per_kg);
    EPCSAFT_RESULT(module, ReactionActivities, phase_index, reaction_index, basis, cause, reference_pressure_pa,
            log_quotient, standard_pressure_pa, log_pressure_quotient, log_pressure_quotient_actions, pressure_cause, species);
    module.def("solid_activities", &solid_activities, "result"_a);
    module.def("reaction_activities", nb::overload_cast<const HelmholtzModel&, const EquilibriumResult&>(&reaction_activities), "model"_a, "result"_a);
    module.def("reaction_activities", nb::overload_cast<const IdealMoleFraction&, const EquilibriumResult&>(&reaction_activities), "model"_a, "result"_a);
    module.attr("EOS_STANDARD_STATE_ID") = EOS_STANDARD_STATE_ID;
    EPCSAFT_ENUM(module, PhaseKind, Liquid, Vapor);
    EPCSAFT_RECORD(module, PhaseSnapshot, temperature, pressure, kind, mole_fractions, support, amount_mol, standard_state_id);
    EPCSAFT_ENUM(module, DrivingForceStatus, Available, GaugeDependent, SpeciesUnavailable, StandardUnavailable, PhaseUnavailable, Nonfinite);
    EPCSAFT_DOMAIN_CLASS(module, DrivingForce)
        EPCSAFT_READONLY(DrivingForce, status, affinity_j_per_mol, affinity_over_rt, cause);
    module.def("reaction_affinity", [](const HelmholtzModel& model, const PhaseSnapshot& phase, const ReactionSpec& reaction,
        const std::vector<std::vector<double>>& rows, const std::optional<NeutralReferenceDeclaration>& reference) {
        return bindings::domain_point_if(reaction_affinity(model, phase, reaction, rows, reference), model,
            phase.mole_fractions, phase.temperature, phase.pressure, std::nullopt, bindings::available<&DrivingForce::affinity_over_rt>);
    }, "model"_a, "phase"_a, "reaction"_a, "conserved_rows"_a, "source_reference"_a);
    module.def("reaction_affinity", nb::overload_cast<const IdealMoleFraction&, const PhaseSnapshot&, const ReactionSpec&,
        const std::vector<std::vector<double>>&>(&reaction_affinity), "model"_a, "phase"_a, "reaction"_a, "conserved_rows"_a);
    module.def("phase_transfer_driving_force", [](const HelmholtzModel& model, const PhaseSnapshot& donor,
        const PhaseSnapshot& receiver, const std::vector<double>& transfer) {
        return bindings::domain_result(phase_transfer_driving_force(model, donor, receiver, transfer), &model,
            [&](auto& rows, const DrivingForce& result) {
                if (!result.affinity_over_rt) return;
                auto x = donor.mole_fractions;
                x.insert(x.end(), receiver.mole_fractions.begin(), receiver.mole_fractions.end());
                outside_domains(rows, model.parameters(), model.domains.get(), x, donor.temperature, donor.pressure, 0, 0);
                outside_domains(rows, model.parameters(), model.domains.get(), x, receiver.temperature, receiver.pressure, 0, 1);
            });
    }, "model"_a, "donor"_a, "receiver"_a, "transfer"_a);
    EPCSAFT_ENUM(module, AmountKind, Free, Pinned);
    EPCSAFT_ENUM(module, FeedKind, MoleFractions, Amounts, MassFractions, Molalities);
    EPCSAFT_RECORD(module, AmountSpec, kind, fraction)
        .def_static("free", &AmountSpec::free)
        .def_static("pinned", &AmountSpec::pinned, "value"_a);
    EPCSAFT_RECORD(module, FreeValue, free, value)
        .def_static("fixed", &FreeValue::fixed, "value"_a)
        .def_static("variable", [](std::optional<double> guess) {
            return guess.has_value() ? FreeValue::variable(*guess) : FreeValue::variable();
        }, "guess"_a = nb::none());
    EPCSAFT_RECORD(module, PhaseSpec, name, kind, support, support_declared, amount, composition_guess, packing_guess);
    EPCSAFT_RECORD(module, FeedSpec, kind, values, solvent, solvent_mass_kg);
    module.def("salt_solute_molalities", &salt_solute_molalities,
        "model"_a, "solvent"_a, "salts"_a);
    EPCSAFT_ENUM(module, SpeciesReference, InfiniteDilution, PureLiquid, PureGas);
    EPCSAFT_RECORD(module, NeutralReferenceDeclaration, solvent_index, solute_molality_ratios,
            standard_molality_mol_per_kg, species_reference);
    EPCSAFT_ENUM(module, ReferenceSourceBasis, CommonMolalityInfiniteDilution, RawMoleFractionInfiniteDilution);
    EPCSAFT_ENUM(module, NeutralReferenceStatus, Available, InvalidDeclaration, NonNeutralDeclaration,
            UnsupportedSourceBasis, FreeTemperature, FreePressure, DensityUnavailable, BranchChange, Nonfinite);
    EPCSAFT_CLASS(module, NeutralReferenceReactionDiagnostic)
        EPCSAFT_SOLVER_OPTIONS(NeutralReferenceReactionDiagnostic, PROPERTY_SCOPE)
        .def_prop_ro("terminal_contraction", [](const NeutralReferenceReactionDiagnostic& d) { return d.partial(); })
        .def_prop_ro("terminal_contraction_pressure_derivative", [](const NeutralReferenceReactionDiagnostic& d) { return d.partial(0, 1); })
        .def_prop_ro("terminal_contraction_pressure_second_derivative", [](const NeutralReferenceReactionDiagnostic& d) { return d.partial(0, 2); })
        EPCSAFT_READONLY(NeutralReferenceReactionDiagnostic, reaction_index, diagnostics, density_convergence,
            reference_pressure_pa, status, message);
    EPCSAFT_CLASS(module, ReactionReference)
        .def("__init__", [](ReactionReference* self, ReferenceSourceBasis basis, std::optional<double> pressure) {
            new (self) ReactionReference{pressure, basis};
        }, "source_basis"_a, "reference_pressure_pa"_a = nb::none())
        EPCSAFT_READWRITE(ReactionReference, source_basis, reference_pressure_pa);
    EPCSAFT_RECORD(module, ReactionSpec, name, stoichiometry, equilibrium_constant, affinity_j_per_mol, correlation,
            reference);
    EPCSAFT_RECORD(module, SolidSpec, name, stoichiometry, equilibrium_constant, correlation, reference,
            molar_volume_m3_per_mol, amount, calorics, pressure_min_pa, pressure_max_pa);
    EPCSAFT_ENUM(module, DiscoveryMode, Full, Fast, FastTested);
    EPCSAFT_CLASS(module, PreparedSuppliedTrials)
        .def_ro("temperature", &PreparedSuppliedTrials::temperature)
        .def_prop_ro("work", [](const PreparedSuppliedTrials& s) { return s.work; })
        .def("__len__", [](const PreparedSuppliedTrials& s) { return s.trials.size(); });
    module.def("prepare_supplied_trials", traced("prepare_supplied_trials", &prepare_supplied_trials), "model"_a, "temperature"_a,
        "trials"_a, nb::keep_alive<0, 1>());
    EPCSAFT_RECORD(module, StabilityOptions, mode, evaluate_supplied_trials, prepared_trials, declaration_budget, trial_budget,
            standard_uncertainty_over_rt, retry_condensed_refusals, plane_value_errors)
        EPCSAFT_COPIED(StabilityOptions, trials);
    EPCSAFT_RECORD(module, CriticalDeclaration, density_guess_mol_per_m3, mode_guess);
    nb::class_<SpinodalDeclaration, CriticalDeclaration>(module, "SpinodalDeclaration")
        .def(nb::init<>()) EPCSAFT_READWRITE(SpinodalDeclaration, density_nodes);
    EPCSAFT_ENUM(module, EnvelopeCoordinate, LogTemperature, LogPressure, LogK);
    EPCSAFT_RECORD(module, EnvelopeCondition, kind, component, target);
    EPCSAFT_CLASS(module, EquilibriumProblem)
        .def_prop_rw("solver_options", [](const EquilibriumProblem& v) { return bindings::solver_options_view(v.solver_options, ROW_SCOPE); },
            [](EquilibriumProblem& v, nb::object mapping) { v.solver_options = bindings::solver_options(mapping, ROW_SCOPE); }, nb::for_setter("mapping"_a.none()))
        .def_prop_rw("row_tolerance", [](const EquilibriumProblem& v) { return v.solver_options.value(policy::row); },
            [](EquilibriumProblem& v, nb::object value) { bindings::solver_option(v.solver_options, policy::EQUILIBRIUM_ROW_RESIDUAL.name, value, ROW_SCOPE); }, nb::for_setter("value"_a.none()))
        .def(nb::init<>())
        EPCSAFT_READWRITE(EquilibriumProblem, temperature, pressure, feed) EPCSAFT_COPIED(EquilibriumProblem, phases, reactions, solids)
        .def_rw("neutral_reference", &EquilibriumProblem::source_reference)
        EPCSAFT_READWRITE(EquilibriumProblem, standard_gibbs_j_per_mol, topology_declared, enthalpy_j,
            entropy_j_per_k, volume_m3, internal_energy_j, enthalpy_j_per_mol, entropy_j_per_mol_k,
            volume_m3_per_mol, internal_energy_j_per_mol, critical, spinodal, envelope, azeotrope, discovery, prescribed_liquid_composition);
    EPCSAFT_ENUM(module, RowKind, Chemical, Pressure, Moiety, Electro, Normalization, PrescribedComposition, Enthalpy, Entropy, InternalEnergy, Volume, CriticalMode,
            CriticalNormalization, CriticalCubic, SpinodalMode, SpinodalNormalization, EnvelopeCondition, AzeotropeCondition, SolidAffinity, ReactionMassAction, ReactionMolarity, SaturationPressure);
    EPCSAFT_RESULT(module, Row, kind, phase, index)
        EPCSAFT_REPR(Row, "kind", "phase", "index")
        .def_prop_ro("eqid", [](const Row& row) { return row_kind_name(row.kind); });
    EPCSAFT_RESULT(module, PointEvaluation, values, objective, floor);
    EPCSAFT_CLASS(module, CompiledSystem)
        .def("_phase_names", [](const CompiledSystem& system) {
            std::vector<std::string> names;
            for (const auto& phase : system.problem.phases) names.push_back(phase.name);
            return names;
        })
        .def_prop_ro("rows", [](const CompiledSystem& system) { return system.rows; })
        .def_prop_ro("flash_pair", [](const CompiledSystem& system) { return system.flash_pair; })
        EPCSAFT_READONLY(CompiledSystem, rank_records, last_rank, pinned_count, free_intensive_count, rank, charge_row_count, primal_size,
            generic_nullity, feed_total, feed_composition, has_ions, has_reaction, conserves_total_moles, jacobian_rank, removed_species)
        .def("solve", [](const CompiledSystem& system) {
            return equilibrium_domains(native_solve([&] { return solve_compiled(system); }), system.model);
        }, nb::keep_alive<0, 1>())
        .def("solve_saturation", [](const CompiledSystem& system) {
            return equilibrium_domains(native_solve([&] { return solve_saturation(system); }), system.model);
        }, nb::keep_alive<0, 1>())
        .def("at_temperature", &CompiledSystem::at_temperature, "temperature"_a, nb::keep_alive<0, 1>())
        .def("generic_point", &CompiledSystem::generic_point)
        .def("coordinate_labels", traced("coordinate_labels", &CompiledSystem::coordinate_labels))
        .def("jacobian_difference", traced("jacobian_difference", &CompiledSystem::jacobian_difference), "point"_a, "relative_step"_a,
            "tau"_a, "kappa"_a)
        .def("numerical_estimates", [](const CompiledSystem& system, std::vector<double> coordinates,
                double temperature, double pressure, std::vector<double> amounts, std::vector<double> composition,
                std::vector<double> densities, std::vector<double> packing, const std::vector<double>& prescribed_errors) {
            const auto phases = system.problem.phases.size(), components = system.component_count();
            if (coordinates.size() != system.unknown_count()
                || amounts.size() != (system.problem.prescribed_liquid_composition ? 0 : phases) || composition.size() != phases * components
                || (!system.ideal && (densities.size() != phases || packing.size() != phases)))
                throw std::invalid_argument("numerical estimate snapshot shape: coordinates " + std::to_string(coordinates.size())
                    + " of " + std::to_string(system.unknown_count()) + ", amounts " + std::to_string(amounts.size())
                    + ", composition " + std::to_string(composition.size()) + " of phases x components "
                    + std::to_string(phases) + " x " + std::to_string(components) + ", densities "
                    + std::to_string(densities.size()) + ", packing " + std::to_string(packing.size()));
            EquilibriumResult result = result_origin(system);
            result.success = true; result.temperature = temperature; result.pressure = pressure;
            result.coordinates = std::move(coordinates); result.amounts = std::move(amounts);
            result.mole_fractions = std::move(composition); result.molar_densities = std::move(densities);
            result.packing_fractions = std::move(packing);
            return equilibrium_numerical_estimates(system, result, nullptr, false, false, prescribed_errors);
        }, "coordinates"_a, "temperature"_a, "pressure"_a, "amounts"_a,
           "composition"_a, "densities"_a, "packing"_a,
           "prescribed_errors"_a = std::vector<double>{})
        .def("evaluate", [](const CompiledSystem& system, const std::vector<double>& point) {
            return system.evaluate(point); }, "point"_a)
        .def("jacobian", [](const CompiledSystem& system, const std::vector<double>& point) {
            return system.jacobian(point); }, "point"_a)
        .def("lever_jacobian", traced("equilibrium_lever_jacobian", &CompiledSystem::lever_jacobian), "point"_a)
        .def("objective_gradient", [](const CompiledSystem& system, const std::vector<double>& point) {
            return system.objective_gradient(point); }, "point"_a)
        .def("hessian", [](const CompiledSystem& system, const std::vector<double>& point,
                           const std::vector<double>& multipliers) {
            return system.hessian(point, multipliers); },
            "point"_a, "constraint_multipliers"_a = std::vector<double>{});
    EPCSAFT_RESULT(module, LinearSolveDiagnostics, point_kind, system, reason, residual_norm, evaluation_floor, jacobian_inverse_norm,
            condition_estimate, forward_error_estimate, precision_bits, refinement_iterations);
    EPCSAFT_RESULT(module, IpoptIteration, mode, iteration, line_search_trials, objective, inf_pr, inf_du, mu, step_norm, regularization, alpha_du, alpha_pr);
    EPCSAFT_RESULT(module, IpoptIterationRecord, run, iteration);
    EPCSAFT_CLASS(module, IpoptIterations)
        .def(nb::init<>())
        .def("__enter__", &IpoptIterations::enter, nb::rv_policy::reference_internal)
        .def("__exit__", &IpoptIterations::exit)
        .def_ro("records", &IpoptIterations::records);
    EPCSAFT_RESULT(module, IpoptPoint, tnlp_coordinates, coordinate_scale, tnlp_lower_multipliers, tnlp_upper_multipliers,
            tnlp_constraint_multipliers, declaration, rows, constraint_rows, objective_factor);
    EPCSAFT_RESULT(module, IpoptDiagnostics, last, first_restoration_iteration, initialization_return, application_return,
            restoration_entries, callbacks, warm_initialized, predicted, physical_amounts, failed_point)
        EPCSAFT_REPR(IpoptDiagnostics, "initialization_return", "application_return", "restoration_entries", "callbacks", "warm_initialized");
    EPCSAFT_ENUM(module, BranchEndCondition, LoadingFold, VaporMechanicalLimit, VaporKindRefused);
    EPCSAFT_RESULT(module, BubbleBranchEnd, condition, feed_bracket_mol, limiting_feed_mol, limiting_pressure_pa);
    EPCSAFT_RESULT_AS(module, EquilibriumResult::HeldSpecies, "HeldSpecies", phase, species, fraction, chemical_row, complementarity, response);
    EPCSAFT_ENUM(module, Attempt, Cold, Warm, Newton, PhysicalAmounts);
    EPCSAFT_RESULT(module, CoexistenceEnthalpyGap, value, temperature, pressure, liquid_composition, vapor_composition, quantity, unit);
    nb::class_<EquilibriumResult>(module, "EquilibriumResult", "Phases in declared order; K, Pa, mol, mol/m^3; per-phase-per-component lists are phase-major in component_ids order.", nb::dynamic_attr())
        EPCSAFT_DOMAIN_VIOLATIONS
        .def_prop_ro("declaration", [](const EquilibriumResult& r) {
            return r.declaration ? std::optional(*r.declaration) : std::nullopt;
        })
        .def_prop_ro("fluid_amount_mol", &EquilibriumResult::fluid_amount_mol)
        .def_prop_ro("phase_fractions", &EquilibriumResult::phase_fractions)
        .def("identified_phase_states", traced("identified_phase_states", &EquilibriumResult::identified_phase_states), "compiled"_a)
        .def("system_property", &EquilibriumResult::system_property, "compiled"_a, "kind"_a, nb::kw_only(), "molar"_a = false)
        .def("phase_caloric", &EquilibriumResult::phase_caloric, "compiled"_a, "phase"_a, "quantity"_a, "basis"_a, "mass"_a = false)
        .def("coexistence_enthalpy_gap", &EquilibriumResult::coexistence_enthalpy_gap,
            "compiled"_a, "liquid"_a, "vapor"_a, nb::kw_only(), "mass"_a = false)
        .def_ro("feed_composition", &EquilibriumResult::feed_composition)
        .def("_belongs_to", [](const EquilibriumResult& r, const HelmholtzModel& m) { return r.belongs_to(m); })
        EPCSAFT_OPTIONAL_COPY(EquilibriumResult, critical_search, rejected_reduction, recovery_stability, vanished_phase_stability)
        .def_prop_ro("solver_options", [](const EquilibriumResult& v) { return v.declaration ? bindings::solver_options_view(v.declaration->solver_options, PROPERTY_SCOPE) : nb::list(); })
        EPCSAFT_READONLY(EquilibriumResult, attempt, solver_settings, diagnostic_options_file, linear_solver, first_numerical_failure, rank_records, ipopt_diagnostics, recovered_ipopt_diagnostics)
        .def_ro("neutral_reference_diagnostics", &EquilibriumResult::reference_diagnostics)
        .def_ro("branch_end", &EquilibriumResult::branch_end)
        .def_ro("electric_potential_difference_v", &EquilibriumResult::electric_potential_difference_v)
        .def_ro("held_species", &EquilibriumResult::held_species)
        .def_ro("phase_pressure_closures", &EquilibriumResult::phase_pressure_closures)
        EPCSAFT_READONLY(EquilibriumResult, terminal_numerical_failure, last_full_evaluation, phase_pressures, discovery, success, message, solver_status, temperature, pressure, amounts,
            mole_fractions, molar_densities, packing_fractions,
            // Dimensionless reduced-energy balance/charge stationarity coordinates of the solution.
            multipliers,
            // Extensive-objective multipliers of the non-chemical, non-pressure `rows` in order, formed at
            // the returned point from `multipliers`; raw optimizer duals only when a phase amount is pinned.
            constraint_multipliers, residuals, classified_residuals, coordinates, phase_count, iterations, evaluations,
            hessian_calls, objective, reduced_hessian_minimum, convergence, last_rank, linear_solve_diagnostics, numerical_estimates, rows, unknown_count, jacobian_rank,
            generic_nullity, requested_tolerance_met, topology_event, topology_phase, topology_pair, critical, spinodal,
            // Per declared solid: amount in mol and saturation index SI_s in decades.
            solid_amounts, solid_affinity_decades)
        EPCSAFT_READONLY(EquilibriumResult, solid_present, solid_weak, tied_with, solid_diagnostic_coordinates, solid_classification_errors)
        EPCSAFT_REPR(EquilibriumResult, "success", "temperature", "pressure", "amounts", "mole_fractions")
        .def("phase_mole_fractions", [](const EquilibriumResult& r, std::ptrdiff_t phase) {  // Python sequence indexing
            const auto count = static_cast<std::ptrdiff_t>(r.phase_count);
            if (phase < -count || phase >= count) throw nb::index_error("phase outside the declared phases");
            const auto n = static_cast<std::ptrdiff_t>(r.mole_fractions.size()) / count;
            const auto first = (phase < 0 ? phase + count : phase) * n;
            return std::vector<double>(r.mole_fractions.begin() + first, r.mole_fractions.begin() + first + n);
        }, "phase"_a);
    EPCSAFT_RESULT(module, HelmholtzModeRecord, eigenvalues, mode, zero_band, condition_estimate, backward_error, rank);
    nb::class_<CriticalRecord, HelmholtzModeRecord>(module, "CriticalRecord")
        EPCSAFT_READONLY(CriticalRecord, cubic);
    EPCSAFT_RESULT(module, SpinodalBracket, lower, upper, lower_eigenvalue, upper_eigenvalue);
    EPCSAFT_RESULT(module, SpinodalSearch, brackets, finite_limits, unresolved_densities, lower, upper, seed, geometric_cap, evaluation_order, evaluations);
    nb::class_<SpinodalRecord, HelmholtzModeRecord>(module, "SpinodalRecord")
        EPCSAFT_READONLY(SpinodalRecord, search, normalized_null_residual);
    EPCSAFT_RESULT(module, CriticalSearch, seeds, results, added_work, scheduled, budget_exhausted, selected);
    EPCSAFT_RESULT(module, StabilityPhaseComparison, phase, added_species, missing_species, composition_max_distance, volume_log_distance);
    EPCSAFT_CLASS(module, StabilityTrial)
        .def_prop_ro("evidence", &StabilityTrial::evidence_name)
        EPCSAFT_READONLY(StabilityTrial, phase, seed, message, optimizer, raw_coordinates, raw_residuals,
            composition, split_coordinates, basis, row_transformation, quantities, split_checks, present_phase_comparisons, diagnostic_cause, donor,
            resolved_descent);
    EPCSAFT_CLASS(module, StabilityReport)
        .def("evidence_counts", traced("stability_evidence_counts", &StabilityReport::evidence_counts), "multiplicities"_a = std::vector<std::size_t>{})
        .def_prop_ro("unresolved_reasons", &StabilityReport::unresolved_reasons)
        .def_prop_ro("descent", &StabilityReport::descent_name)
        .def_prop_ro("undecided", &StabilityReport::undecided)
        .def_prop_ro("witnesses", &StabilityReport::witnesses)
        .def_prop_ro("supplied_minima", &StabilityReport::supplied_minima)
        EPCSAFT_READONLY(StabilityReport, first_numerical_failure, last_rank, completed, message, trials, candidate_coordinates, standard_over_rt,
            plane_over_rt, present_phases, work, no_descent_in_trial_set);
    EPCSAFT_RESULT(module, StabilityGridCoverage, phase, omitted_species, nodes, planned, visited, admitted,
            rounding_bound, h, mapping_allowance, worst_gap, nearest_admitted, cause, uninformative);
    EPCSAFT_RESULT(module, StabilityGridResult, raw_attempts, ceiling, coverage, raw, refined, elapsed_seconds);
    module.def("stability_grid", traced("stability_grid", &stability_grid), "compiled"_a, "parent"_a, "phases"_a,
        "denominator"_a, "ceiling"_a = 2048, "refine"_a = false, "trial_budget"_a = nb::none(), nb::call_guard<nb::gil_scoped_release>());
    EPCSAFT_RESULT(module, StabilityMeasure, report, raw_minimum, value, uncertainty, minimizing_trial, minima, cause, event, available);
    EPCSAFT_RESULT(module, DiscoveryRecord, mode, termination, unsearched, declaration, candidate, rounds, declarations, declaration_roles,
            declaration_attempt_coordinates, work);
    module.def("stability_measure", [](const CompiledSystem& compiled, const EquilibriumResult& result, StabilityOptions options) {
        return native_solve([&] { return stability_measure(compiled, result, options); });
    }, "compiled"_a, "result"_a, "options"_a = StabilityOptions{});
    module.def("cooling_onset", traced("cooling_onset", &cooling_onset), "compiled"_a, nb::call_guard<nb::gil_scoped_release>());
    module.def("stability_test", [](const CompiledSystem& compiled, const EquilibriumResult& central, StabilityOptions options) {
        return native_solve([&] { return stability_test(compiled, central, options); });
    }, "compiled"_a, "central"_a, "options"_a = StabilityOptions{});
    nb::enum_<TopologyEvent>(module, "TopologyEvent")
        .value("None_", TopologyEvent::None)
        EPCSAFT_VALUES(TopologyEvent, PhaseDisappeared, PhasesCoalesced, BranchEnd);
    bindings::named_enum(module, "ContinuationStop", ContinuationStop::reached_target, ContinuationStop::held_species,
        continuation_stop_name);
    nb::class_<ContinuationOptions>(module, "ContinuationOptions", "Ordinary path: path-fraction steps only halve, so initial_step is the largest. Envelope: steps are capped at envelope_max_log_step; a rejected crossing or closing step ends the trace.")
        .def(nb::init<>())
        .def(nb::init<double, double, std::size_t, std::size_t, double, double>(), nb::kw_only(), "initial_step"_a, "minimum_step"_a, "max_steps"_a, "max_retries_per_step"_a,
            "envelope_max_log_step"_a = 0.0, "envelope_straddle"_a = 0.0)
        EPCSAFT_READWRITE(ContinuationOptions, initial_step, minimum_step, max_steps, max_retries_per_step,
            envelope_max_log_step, envelope_straddle);
    EPCSAFT_ENUM(module, CharacteristicCurve, Zeno, Boyle, Amagat, Charles);
    EPCSAFT_ENUM(module, CharacteristicCause, Bound, MechanicalLimit, Unstable, Singular, NonIsolated, NoBracket,
        Transversality, Domain, Evaluation, Resolution, StepBudget);
    EPCSAFT_RECORD(module, CharacteristicRequest, curve, composition, scales, lower, upper, start, end, direction,
        options, tolerance);
    EPCSAFT_RESULT(module, CharacteristicLevel, pressure, residual, residual_error, gradient, gradient_error,
        mechanical_slope, mechanical_error);
    EPCSAFT_RESULT(module, CharacteristicPoint, temperature, molar_density, level, projected_error);
    EPCSAFT_DOMAIN_CLASS(module, CharacteristicTrace)
        EPCSAFT_READONLY(CharacteristicTrace, request, stop, cause, message, points, rejected, last_finite,
            invalid_trials, first_numerical_failure, brackets, mechanical_bracket, first_failure, first_message,
            attempts, accepted_steps, retries, evaluations);
    module.def("trace_characteristic", [](const HelmholtzModel& model, CharacteristicRequest request) {
        auto result = native_solve([&] { return trace_characteristic(model, request); });
        return bindings::domain_result(std::move(result), &model, [&](auto& rows, const CharacteristicTrace& trace) {
            for (std::size_t i = 0; i < trace.points.size(); ++i) {
                const auto& p = trace.points[i];
                outside_domains(rows, model.parameters(), model.domains.get(), request.composition,
                    p.temperature, p.level.pressure, i);
            }
        });
    }, "model"_a, "request"_a);
    EPCSAFT_RECORD(module, ContinuationRequest, start_problem, target_problem, start_result, options, parameter_targets);
    EPCSAFT_DOMAIN_CLASS(module, ContinuationResult)
        .def_prop_ro("first_numerical_failure", [](const ContinuationResult& r) { return r.observations.first_numerical_failure; })
        .def_prop_ro("rank_records", [](const ContinuationResult& r) { return r.observations.rank_records; })
        .def_prop_ro("ipopt_diagnostics", [](const ContinuationResult& r) { return r.observations.ipopt_diagnostics; })
        .def_prop_ro("recovered_ipopt_diagnostics", [](const ContinuationResult& r) { return r.observations.recovered_ipopt_diagnostics; })
        EPCSAFT_READONLY(ContinuationResult, success, message, stop, path_values, parameter_values, states,
            reached_path, attempted_path, event_phase, event_pair, attempts, accepted_steps, retries, last_result,
            cause_stop, cause_convergence, cause_message, conditions, critical_points, critical_seeds)
        EPCSAFT_REPR(ContinuationResult, "success", "stop", "reached_path", "accepted_steps", "message");
    EPCSAFT_CLASS(module, EquilibriumStart)
        .def(nb::init<std::vector<double>, std::vector<double>, std::vector<std::vector<double>>,
             std::vector<std::optional<double>>, std::optional<double>, std::optional<double>, std::optional<EquilibriumResult>>(), nb::kw_only(), "coordinates"_a = std::vector<double>{}, "amounts"_a = std::vector<double>{},
            "compositions"_a = std::vector<std::vector<double>>{}, "packing_fractions"_a = std::vector<std::optional<double>>{},
            "temperature"_a = nb::none(), "pressure"_a = nb::none(), "previous"_a = nb::none())
        EPCSAFT_READWRITE(EquilibriumStart, coordinates, amounts, compositions, packing_fractions, temperature,
            pressure, previous);
    EPCSAFT_CLASS(module, EquilibriumWorkLimits)
        .def(nb::init<std::optional<std::size_t>, std::optional<std::size_t>, std::optional<std::size_t>,
             std::optional<double>, std::optional<double>>(), nb::kw_only(), "attempts"_a = nb::none(), "iterations"_a = nb::none(),
            "attempt_iterations"_a = nb::none(), "seconds"_a = nb::none(), "attempt_seconds"_a = nb::none())
        EPCSAFT_READWRITE(EquilibriumWorkLimits, attempts, iterations, attempt_iterations, seconds, attempt_seconds);
    EPCSAFT_CLASS(module, DensityPathologyIsotherm)
        EPCSAFT_READONLY(DensityPathologyIsotherm, temperature_k, diagnostics)
        .def_prop_ro("loop_pairs", &DensityPathologyIsotherm::loop_pairs);
    EPCSAFT_RESULT(module, DensityPathologyCriticalCandidate, temperature_bracket_k, source_fold_indices, result, confirmed, cause);
    EPCSAFT_RESULT(module, DensityPathologyReport, probe_pressure_pa, isotherms, critical_candidates,
        additional_dense_loop, multiple_critical_points, partial, stop);
    module.def("density_pathology_report", &density_pathology_report, "model"_a, "temperature_nodes"_a,
        "pressure"_a, "density_request"_a, "critical_limits"_a);
    EPCSAFT_DOMAIN_CLASS(module, EquilibriumStartsResult)
        EPCSAFT_READONLY(EquilibriumStartsResult, selected, results, causes, attempt_seconds, iterations, seconds,
            overrun_seconds, budget_exhausted);
    module.def("solve_equilibrium_starts", [](const HelmholtzModel& model, EquilibriumProblem problem,
        const std::vector<EquilibriumStart>& starts, EquilibriumWorkLimits limits) {
        auto result = native_solve([&] { return solve_equilibrium_starts(model, problem, starts, limits); });
        return bindings::domain_result(std::move(result), &model,
            [&](auto& rows, const EquilibriumStartsResult& r) {
                for (std::size_t i = 0; i < r.results.size(); ++i) if (r.results[i]) phase_domains(rows, model, *r.results[i], i);
            });
    }, "model"_a, "problem"_a, "starts"_a, "limits"_a);
    module.def("continue_equilibrium", [](const HelmholtzModel& model, ContinuationRequest request) {
        auto result = native_solve([&] { return continue_equilibrium(model, request); });
        return bindings::domain_result(std::move(result), &model, [&](auto& rows, const ContinuationResult& r) {
            for (std::size_t i = 0; i < r.states.size(); ++i) phase_domains(rows, model, r.states[i], i);
            for (std::size_t i = 0; i < r.critical_points.size(); ++i) phase_domains(rows, model, r.critical_points[i], r.states.size() + i);
            if (r.last_result) phase_domains(rows, model, *r.last_result, r.states.size() + r.critical_points.size());
        });
    }, "model"_a, "request"_a);
    // Solved-state actions: the existing native records and owner, transported unchanged.
    EPCSAFT_ENUM(module, SolvedStateObservableKind, Temperature, Pressure, PhaseAmount, PhaseComponentAmount,
            PhaseMoleFraction, PhaseVolume, PhaseMolarDensity, PhasePackingFraction, PhasePressure,
            PhaseResidualChemicalPotentialOverRt, PhaseProperty, PhaseLogActivity, PhaseGibbsMolarVolume, SystemEnthalpy, SystemEntropy, SystemInternalEnergy, SystemVolume,
            EquilibriumIsobaricHeatCapacity, SolidAmount, SolidSaturationIndex, PhaseCompressibilityFactor,
            PhaseIsothermalCompressibility, PhaseIsobaricExpansivity, PhaseSpeedOfSound, PhaseJouleThomsonCoefficient,
            PhaseLogFugacityCoefficient, PhaseFraction, PhaseEnthalpy, SolidEnthalpy);
    const auto selector = [](std::size_t SolvedStateObservable::*member) {
        return [member](const SolvedStateObservable& o) -> std::optional<std::size_t> {
            if (o.*member == SolvedStateObservable::omitted) return std::nullopt;
            return o.*member;
        };
    };
    EPCSAFT_CLASS(module, SolvedStateObservable)
        .def("__init__", [](SolvedStateObservable* self, SolvedStateObservableKind kind, std::optional<std::size_t> phase,
                std::optional<std::size_t> component, std::optional<PropertyObservable> property) {
            const auto index = SolvedStateObservable::default_index(kind);
            if (phase == SolvedStateObservable::omitted || component == SolvedStateObservable::omitted ||
                (property && index == SolvedStateObservable::omitted))
                throw std::invalid_argument("unexpected solved-state observable selector");
            new (self) SolvedStateObservable{kind, phase.value_or(index), component.value_or(index), property};
        }, "kind"_a, "phase"_a = nb::none(), "component"_a = nb::none(), "property"_a = nb::none())
        .def_prop_ro("phase", selector(&SolvedStateObservable::phase))
        .def_prop_ro("component", selector(&SolvedStateObservable::component))
        .def_prop_ro("property", &SolvedStateObservable::resolved_property)
        EPCSAFT_READONLY(SolvedStateObservable, kind)
        EPCSAFT_REPR(SolvedStateObservable, "kind", "phase", "component", "property");
    EPCSAFT_CLASS(module, SolvedStateActionDirection)
        .def("__init__", [](SolvedStateActionDirection* self, double t, double p, std::vector<double> feed,
                std::vector<double> active, std::vector<std::array<double, 4>> reactions, double h, double s, double v, double u,
                double hm, double sm, double vm, double um) {
            new (self) SolvedStateActionDirection{t, p, std::move(feed), std::move(active), std::move(reactions),
                h, s, v, u, {}, hm, sm, vm, um};
        },
             "temperature_k"_a, "pressure_pa"_a, "feed_amounts_mol"_a,
             "active_parameters"_a,
             "reaction_coefficients"_a = std::vector<std::array<double, 4>>{},
             "enthalpy_j"_a = 0.0, "entropy_j_per_k"_a = 0.0, "volume_m3"_a = 0.0, "internal_energy_j"_a = 0.0,
             nb::kw_only(), "enthalpy_j_per_mol"_a = 0.0, "entropy_j_per_mol_k"_a = 0.0,
             "volume_m3_per_mol"_a = 0.0, "internal_energy_j_per_mol"_a = 0.0)
        EPCSAFT_READONLY(SolvedStateActionDirection, temperature_k, pressure_pa, feed_amounts_mol, active_parameters,
            reaction_coefficients, enthalpy_j, entropy_j_per_k, volume_m3, internal_energy_j,
            enthalpy_j_per_mol, entropy_j_per_mol_k, volume_m3_per_mol, internal_energy_j_per_mol)
        .def_rw("solid_log_k", &SolvedStateActionDirection::solid_log_k);
    EPCSAFT_CLASS(module, SolvedStateActionRequest)
        .def(nb::init<std::vector<SolvedStateObservable>, std::vector<SolvedStateActionDirection>>(), "observables"_a, "directions"_a)
        EPCSAFT_READONLY(SolvedStateActionRequest, observables, directions);
    EPCSAFT_ENUM(module, SolvedStateActionStatus, Available, CentralSolveUnavailable, DefiningEquationsNotSatisfied,
            PhaseBoundaryNotDifferentiable, NonuniqueCoalescedPhases, RankDeficient, NonfiniteJacobian,
            LinearSolveResidual, SupportChange, IonicInsertion, EnergyOrderUnavailable, DensityUnavailable,
            PressureSingular, AssociationSingular, AssociationIllConditioned, AssociationResidual,
            MissingThermochemistry, ReferenceUnavailable, OutsideInterval, ThermalBoundary, CentralPropertyUnavailable,
            Nonfinite, IllConditioned);
    EPCSAFT_RESULT(module, SolvedStateActionResult, observable, unit, order, value, action, status, property_diagnostics,
            diagnostic_message);
    EPCSAFT_RESULT(module, SolvedStateActionDiagnostics, equation_count, state_dimension, maximum_energy_order,
            state_factorizations, linear_solves, rank, condition_estimate, maximum_linear_residual, central_residual,
            central_floor);
    EPCSAFT_DOMAIN_CLASS(module, SolvedStateActionBatch)
        EPCSAFT_READONLY(SolvedStateActionBatch, results, diagnostics);
    EPCSAFT_ENUM(module, BoundaryKind, PhaseAppears, PhaseDisappears, SolidOnset, SolidExhausted);
    EPCSAFT_ENUM(module, BoundarySide, Before, After, Both);
    EPCSAFT_ENUM(module, BoundaryQuantity, FluidAmountFraction, SolidAmountFraction, StationaryTPD, NegativeSaturationIndex);
    EPCSAFT_ENUM(module, BoundaryStatus, Supplied, Located, Unlocated, Transverse, GrazingEvent, InconsistentEventSide,
            SimultaneousEvents, CoalescedPhases, SingularJacobian, Unavailable);
    EPCSAFT_RESULT(module, BoundaryIndicator, quantity, value, slope, error, correction, floor, defect, center,
            arithmetic, inner, status, cause)
        .def_prop_ro("resolved", &BoundaryIndicator::resolved);
    EPCSAFT_CLASS(module, BoundaryBranch)
        .def(nb::init<std::optional<EquilibriumProblem>>(), "declaration"_a = nb::none())
        EPCSAFT_READONLY(BoundaryBranch, declaration, indicator, actions, path_rate);
    EPCSAFT_CLASS(module, BoundaryPath)
        .def(nb::init<SolvedStateActionDirection, std::optional<SolvedStateActionDirection>, std::optional<double>,
             std::optional<double>>(), "direction"_a, "uncertainty"_a = nb::none(), "lever"_a = nb::none(), "arclength"_a = nb::none())
        EPCSAFT_READONLY(BoundaryPath, direction, uncertainty, lever, arclength);
    EPCSAFT_CLASS(module, BoundaryControls)
        .def(nb::init<double, double, std::vector<double>>(), "temperature_k"_a, "pressure_pa"_a, "feed_amounts_mol"_a)
        EPCSAFT_READONLY(BoundaryControls, temperature_k, pressure_pa, feed_amounts_mol);
    EPCSAFT_CLASS(module, BoundaryEvent)
        .def("__init__", [](BoundaryEvent* self, BoundaryKind kind, std::string name, EquilibriumResult boundary,
                BoundaryPath path, BoundaryBranch before, BoundaryBranch after, BoundarySide side,
                std::optional<std::pair<double, double>> bracket, BoundaryStatus status, std::string cause,
                std::optional<BoundaryControls> locator_radii, std::optional<BoundaryControls> locator) {
            new (self) BoundaryEvent{kind, std::move(name), std::move(boundary), std::move(before), std::move(after),
                std::move(path), side, bracket, status, std::move(cause), std::move(locator_radii), std::move(locator), {}};
        }, "kind"_a, "name"_a, "boundary"_a, "path"_a, nb::kw_only(), "before"_a = BoundaryBranch{},
            "after"_a = BoundaryBranch{}, "side"_a = BoundarySide::Both, "bracket"_a = nb::none(),
            "status"_a = BoundaryStatus::Supplied, "cause"_a = "", "locator_radii"_a = nb::none(), "locator"_a = nb::none())
        EPCSAFT_READONLY(BoundaryEvent, kind, name, boundary, path, before, after, side, bracket, status, cause,
            locator_radii, locator, center_radii);
    EPCSAFT_CLASS(module, BoundaryLocation)
        .def(nb::init<std::string, BoundaryPath, BoundaryPath>(), "coordinate"_a, "lambda_"_a, "theta"_a)
        .def_ro("lambda_", &BoundaryLocation::lambda)
        EPCSAFT_READONLY(BoundaryLocation, coordinate, theta, denominator, numerator, action, cause);
    EPCSAFT_DOMAIN_CLASS(module, BoundaryActions)
        EPCSAFT_READONLY(BoundaryActions, event, location);
    module.def("boundary_actions", [](const CompiledSystem& system, BoundaryEvent event,
            const std::vector<SolvedStateObservable>& observables, std::optional<BoundaryLocation> location) {
        auto result = native_solve([&] { return boundary_actions(system, std::move(event), observables, std::move(location)); });
        return bindings::domain_result(std::move(result), system.model, [&](auto& rows, const BoundaryActions& actions) {
            if (actions.event.boundary.belongs_to(*system.model)) phase_domains(rows, *system.model, actions.event.boundary);
        });
    }, "compiled"_a, "event"_a, "observables"_a, "location"_a = nb::none());
    EPCSAFT_RESULT(module, SolidBoundaryBranch, entering, entering_names, amount_slopes, dual_slopes, slope_errors,
        rank, backward_error, degenerate, path_rate, actions, cause);
    EPCSAFT_RESULT(module, SolidSolutionFamily, vertices, null_space, invariants, totals);
    EPCSAFT_RESULT(module, SolidBoundarySide, branches, families, complete, degenerate, nonunique, cause);
    EPCSAFT_DOMAIN_CLASS(module, SolidBoundaryActions)
        EPCSAFT_READONLY(SolidBoundaryActions, boundary, weak_solid_names, forcing_h, reduced_matrix_m, feed_scale,
            slope_basis, center_radii, before, after, status, cause);
    module.def("solid_lcp", &solid_lcp, "forcing_h"_a, "reduced_matrix_m"_a);
    module.def("solid_boundary_actions", [](const CompiledSystem& system, const EquilibriumResult& boundary,
            const std::vector<std::string>& weak, const BoundaryPath& path, const std::vector<SolvedStateObservable>& reads,
            const std::vector<BoundaryControls>& locators, const std::optional<BoundaryControls>& radii) {
        auto result = native_solve([&] { return solid_boundary_actions(system, boundary, weak, path, reads, locators, radii); });
        return bindings::domain_result(std::move(result), system.model, [&](auto& rows, const SolidBoundaryActions& actions) {
            if (actions.boundary.belongs_to(*system.model)) phase_domains(rows, *system.model, actions.boundary);
        });
    }, "compiled"_a, "boundary"_a, "weak_solid_names"_a, "path"_a, "observables"_a,
       "locators"_a, "locator_radii"_a = nb::none());
    module.def("solved_state_difference", &solved_state_difference, "compiled"_a, "central"_a,
        "observables"_a, "direction"_a, "step"_a, "tau"_a, "kappa"_a);
    module.def("solved_state_actions", [](const CompiledSystem& system, const EquilibriumResult& central,
        const SolvedStateActionRequest& request) {
        return bindings::domain_result(solved_state_actions(system, central, request), system.model,
            [&](auto& rows, const auto&) { phase_domains(rows, *system.model, central); });
    },
               "compiled"_a, "central"_a, "request"_a,
               "Exact order 1-3 actions at `central`, the accepted solve of this same compiled problem.\n\n"
               "Directions carry K, Pa, absolute feed mol (component width) and active-parameter increments\n"
               "(active width, native units); a free T or P entry must be zero. No solve is repeated.");
    module.def("solved_state_first_actions", [](const CompiledSystem& system, const EquilibriumResult& central,
        const std::vector<SolvedStateObservable>& observables, const std::vector<SolvedStateActionDirection>& directions) {
        return bindings::domain_result(solved_state_first_actions(system, central, observables, directions), system.model,
            [&](auto& rows, const auto& r) { if (!r.empty()) phase_domains(rows, *system.model, central); });
    }, "compiled"_a, "central"_a, "observables"_a, "directions"_a);
    EPCSAFT_RESULT(module, InventoryBound, species, status, termination, maximum, feed_normalized_amount, log_fraction,
            balance_residual, normalization_residual, lower_bound_residual, witness, amounts_mol, finite_witness,
            limiting, supported, floor, lp_error, finite_residual, feasibility_termination);
    module.def("inventory_bounds", &inventory_bounds, "compiled"_a, "species"_a,
        "fraction"_a, "floor"_a);
    module.def("equilibrium_asl_record", [](const ParameterDocument& document, const HelmholtzModel& model, const EquilibriumProblem& problem,
            const ContinuationOptions& continuation, std::vector<double> offset, std::vector<std::vector<double>> matrix,
            std::vector<double> anchor, std::size_t identity_component, double minimum_gap, bool warm_start, bool candidate_solids) {
        AslFeedMap map{std::move(offset), std::move(anchor), std::move(matrix), identity_component, minimum_gap, warm_start, candidate_solids};
        map.validate(problem, model.parameters());
        compile_problem(model, problem);
        return asl_record(document, model.active_parameters(), model.thermochemistry(), problem, continuation, map, model.solver_options());
    }, "document"_a, "model"_a, "problem"_a, "continuation"_a, "feed_offset"_a,
       "feed_matrix"_a, "anchor_controls"_a, "identity_component"_a, "minimum_gap"_a,
       nb::kw_only(), "warm_start"_a = false, "candidate_solids"_a = false);
    module.def("linear_solver", [] { return linear_solver(); });  // the process-level record
    module.def("feed_inventory", &feed_inventory, "model"_a, "feed"_a);
    module.def("feed_composition", [](const HelmholtzModel& model, const FeedSpec& feed) {
        return feed_inventory(model, feed).first;
    }, "model"_a, "feed"_a);
    module.def("compile_problem", nb::overload_cast<const HelmholtzModel&, const EquilibriumProblem&, const std::vector<std::string>&>(&compile_problem),
        "model"_a, "problem"_a, "component_ids"_a = std::vector<std::string>{}, nb::keep_alive<0, 1>());
    module.def("compile_problem", nb::overload_cast<const IdealMoleFraction&, const EquilibriumProblem&>(&compile_problem), "model"_a,
        "problem"_a, nb::keep_alive<0, 1>());
    module.def("sensitivity", [](const CompiledSystem& compiled, const std::vector<double>& point, const std::vector<double>& lever) {
        std::optional<core::Convergence> failure;
        auto result = sensitivity(compiled, point, lever, &failure);
        if (failure) throw core::ConvergenceFailure(*failure);
        return result;
    }, "compiled"_a, "point"_a, "lever"_a);
    module.def("solve_equilibrium", [](const HelmholtzModel& model, EquilibriumProblem problem,
        const std::optional<EquilibriumResult>& start, const std::vector<std::string>& ids,
        std::optional<std::size_t> work_limit, std::optional<std::size_t> branch_end_work_limit,
        const CompiledSystem* prepared) {
        auto result = native_solve([&] {
            return prepared && !work_limit && !branch_end_work_limit
                ? solve_equilibrium(model, problem, start, ids, *prepared)
                : solve_equilibrium(model, problem, start, ids, work_limit, branch_end_work_limit);
        });
        return equilibrium_domains(std::move(result), &model);
    },
        "model"_a, "problem"_a, "start"_a = std::nullopt, "component_ids"_a = std::vector<std::string>{},
        "work_limit"_a = std::nullopt, nb::kw_only(), "branch_end_work_limit"_a = std::nullopt,
        "prepared"_a.none() = nb::none(), nb::keep_alive<0, 1>());
    module.def("solve_equilibrium", [](const IdealMoleFraction& model, EquilibriumProblem problem, const std::optional<EquilibriumResult>& start) {
        return native_solve([&] { return solve_equilibrium(model, problem, start); });
    }, "model"_a, "problem"_a, "start"_a = std::nullopt, nb::keep_alive<0, 1>());
}

}  // namespace epcsaft::equilibrium
