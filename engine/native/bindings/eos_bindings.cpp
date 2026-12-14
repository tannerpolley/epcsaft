#include "properties/helmholtz_model.hpp"
#include "asl_calorics.hpp"
#include "domain_reports.hpp"

#include "equilibrium_record.hpp"
#include "fields.hpp"
#include "solver_options.hpp"

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;
using epcsaft::PROPERTY_SCOPE;
using epcsaft::State;
using epcsaft::StateBatch;

namespace {

template <class Getter>
nb::list state_column(const StateBatch& batch, Getter get) {
    nb::list result;
    for (const auto& row : batch.rows) result.append(row ? nb::cast(std::invoke(get, *row)) : nb::none());
    return result;
}
template <class T>
const T* available(const T& value) { return &value; }

template <class T>
const T* available(const std::optional<T>& value) { return value ? &*value : nullptr; }

template <class T>
double array_number(const T& value) {
    const auto* number = available(value);
    return number ? static_cast<double>(*number) : NAN;
}

struct StateColumns {
    nb::class_<StateBatch>& batch;
    std::map<std::string, std::function<nb::object(const StateBatch&)>, std::less<>> arrays;

    template <class Getter>
    void add(const char* name, Getter get, std::size_t StateBatch::*width = &StateBatch::components) {
        batch.def_prop_ro(name, [get](const StateBatch& value) { return state_column(value, get); });
        using Value = std::remove_const_t<std::remove_pointer_t<decltype(available(std::invoke(get, std::declval<const State&>())))>>;
        constexpr bool scalar = std::is_arithmetic_v<Value>;
        constexpr bool vector = std::is_same_v<Value, std::vector<double>>
            || std::is_same_v<Value, std::vector<std::optional<double>>>;
        if constexpr (scalar || vector) {
            arrays.emplace(name, [get, width](const StateBatch& value) {
                const auto shape = scalar ? nb::make_tuple(value.rows.size())
                    : nb::make_tuple(value.rows.size(), value.*width);
                auto result = nb::module_::import_("numpy").attr("empty")(shape, "float64");
                auto out = nb::cast<nb::ndarray<nb::numpy, double, nb::c_contig>>(result, false).data();
                for (const auto& row : value.rows) {
                    if constexpr (scalar) {
                        *out++ = row ? array_number(std::invoke(get, *row)) : NAN;
                    } else {
                        const auto size = value.*width;
                        if (size == 0) continue;
                        if (row) {
                            const auto& column = std::invoke(get, *row);
                            const auto* entries = available(column);
                            if (entries && entries->size() == size) {
                                out = std::transform(entries->begin(), entries->end(), out,
                                    [](const auto& entry) { return array_number(entry); });
                                continue;
                            }
                        }
                        out = std::fill_n(out, size, NAN);
                    }
                }
                return result;
            });
        }
    }
};

template <class Value>
void state_field(nb::class_<State>& scalar, StateColumns& columns, const char* name, Value State::*member,
    std::size_t StateBatch::*width = &StateBatch::components) {
    scalar.def_ro(name, member);
    columns.add(name, member, width);
}

template <class Getter>
void state_property(nb::class_<State>& scalar, StateColumns& columns, const char* name, Getter get) {
    scalar.def_prop_ro(name, get);
    columns.add(name, get);
}
#define STATE_FIELD(T, name) state_field(state, columns, #name, &T::name);

// Physical input records: every field is required and transported unchanged; the native
// model copies them at construction and native admission owns their consistency.
void register_thermal_inputs(nb::module_& module) {
    using namespace epcsaft;
    module.attr("GAS_CONSTANT_J_PER_MOL_K") = GAS_CONSTANT_J_PER_MOL_K;
    EPCSAFT_CLASS(module, IdealPolynomial)
        .def(nb::init<std::vector<double>, double, double, double>(), "coefficients"_a, "reference_temperature"_a,
            "reference_enthalpy"_a, "reference_entropy"_a)
        EPCSAFT_READWRITE(IdealPolynomial, coefficients, reference_temperature, reference_enthalpy, reference_entropy);
    EPCSAFT_CLASS(module, IdealShomate)
        .def(nb::init<std::array<double, 8>, double>(), "coefficients"_a, "formation_enthalpy"_a)
        EPCSAFT_READWRITE(IdealShomate, coefficients, formation_enthalpy);
    EPCSAFT_CLASS(module, IdealNASA7)
        .def(nb::init<std::array<double, 7>>(), "coefficients"_a)
        .def_rw("coefficients", &IdealNASA7::coefficients);
    EPCSAFT_CLASS(module, IdealNASA9)
        .def(nb::init<std::array<double, 9>>(),
             "coefficients"_a)
        .def_rw("coefficients", &IdealNASA9::coefficients);
    EPCSAFT_CLASS(module, IdealDIPPR107)
        .def(nb::init<std::array<double, 5>, double, double, double>(), "coefficients"_a, "reference_temperature"_a,
            "reference_enthalpy"_a, "reference_entropy"_a)
        EPCSAFT_READWRITE(IdealDIPPR107, coefficients, reference_temperature, reference_enthalpy, reference_entropy);
    EPCSAFT_CLASS(module, IdealOscillatorSum)
        .def(nb::init<std::vector<double>, double, double, double>(), "coefficients"_a, "reference_temperature"_a,
            "reference_enthalpy"_a, "reference_entropy"_a)
        EPCSAFT_READWRITE(IdealOscillatorSum, coefficients, reference_temperature, reference_enthalpy, reference_entropy);
    EPCSAFT_CLASS(module, IdealScaledPolynomial)
        .def(nb::init<std::array<double, 7>, double, double, double>(), "coefficients"_a, "reference_temperature"_a,
            "reference_enthalpy"_a, "reference_entropy"_a)
        EPCSAFT_READWRITE(IdealScaledPolynomial, coefficients, reference_temperature, reference_enthalpy, reference_entropy);
    EPCSAFT_CLASS(module, IdealCorrelation)
        .def(nb::init<decltype(IdealCorrelation::form), double>(), "form"_a, "source_pressure"_a)
        EPCSAFT_READWRITE(IdealCorrelation, form, source_pressure);
    EPCSAFT_CLASS(module, IdealInterval)
        .def(nb::init<double, double, bool, bool, IdealCorrelation>(), "lower"_a, "upper"_a,
            "lower_inclusive"_a, "upper_inclusive"_a, "correlation"_a)
        EPCSAFT_READWRITE(IdealInterval, lower, upper, lower_inclusive, upper_inclusive, correlation);
    EPCSAFT_ENUM(module, CaloricBasis, Declared, Formation, NonFormation);
    EPCSAFT_ENUM(module, CaloricQuantity, Enthalpy, Entropy, Gibbs);
    EPCSAFT_CLASS(module, FormationReference)
        .def(nb::init<CaloricBasis, CaloricBasis, std::string, double, std::optional<double>, std::optional<double>>(),
            "enthalpy_basis"_a, "entropy_basis"_a, "reference_state"_a, "reference_temperature"_a,
            "enthalpy_offset"_a = std::nullopt, "entropy_offset"_a = std::nullopt)
        EPCSAFT_READONLY(FormationReference, enthalpy_basis, entropy_basis, reference_state, reference_temperature,
            enthalpy_offset, entropy_offset);
    EPCSAFT_CLASS(module, ThermochemistryRecord)
        .def(nb::init<double, std::vector<std::vector<IdealInterval>>, std::vector<std::optional<FormationReference>>>(),
             "standard_pressure"_a, "component_intervals"_a, "formation_references"_a = std::vector<std::optional<FormationReference>>{})
        EPCSAFT_READWRITE(ThermochemistryRecord, standard_pressure)
        EPCSAFT_COPIED(ThermochemistryRecord, component_intervals, formation_references);
    EPCSAFT_CLASS(module, ReactionLogPolynomial)
        .def(nb::init<double, double, double, double, double, double, double, std::string, double, double>(), "a"_a, "b"_a, "c"_a, "d"_a,
            "reference_temperature"_a, "temperature_min"_a,
            "temperature_max"_a, "standard_state_id"_a, "e"_a = 0.0, "f"_a = 0.0)
        EPCSAFT_READWRITE(ReactionLogPolynomial, a, b, c, d, reference_temperature, temperature_min, temperature_max,
            standard_state_id, e, f);
    EPCSAFT_ENUM(module, ParameterFamily, BornCDielectric, IonicRegionRelativePermittivity, BornDiameter,
            DebyeHuckelDiameter, PackingDiameter, IonSuppressionCoefficient, SegmentCount, SigmaConstant,
            DispersionEnergyOverK, Kij, Lij, AssociationEnergyOverK, AssociationVolume, KijReciprocalTemperatureSlope,
            DielectricVolume, DielectricTemperature, TemperatureLawCoefficient, CationPairMixing, CationTripleMixing, PathwayWeight,
            MsaDiameter, DipoleMoment, QuadrupoleMoment, SigmaTermAmplitude, PermittivityTermCoefficient, ContactDistance, KijQQ, KijMuQ);
    // Native slot indices of one coordinate; a reciprocal pair lists both of its slots.
    EPCSAFT_CLASS(module, ActiveParameter)
        .def(nb::init<ParameterFamily, std::vector<std::size_t>>(), "family"_a, "indices"_a)
        EPCSAFT_READWRITE(ActiveParameter, family, indices);
}

}  // namespace

void register_eos(nb::module_& module) {
    using namespace epcsaft;
    using bindings::domain_point;
    using bindings::domain_point_if;
    static constexpr auto dense_available = [](const auto& result) {
        return std::any_of(result.jacobian.begin(), result.jacobian.end(), bindings::any_available<&PropertyActionResult::value>);
    };
    using bindings::domain_result;
    register_thermal_inputs(module);
    EPCSAFT_ENUM(module, DomainQuantity, SoluteMolality, IonicStrength, IonMoleFraction, Temperature, Pressure);
    EPCSAFT_ENUM(module, DomainLimit, Minimum, Maximum);
    EPCSAFT_CLASS(module, DomainBound)
        .def(nb::init<std::string, std::string, std::string, std::string, DomainQuantity, DomainLimit, std::size_t, std::vector<std::size_t>, double>());
    EPCSAFT_CLASS(module, DomainBounds);
    module.def("admit_domains", &admit_domains, "parameters"_a, "bounds"_a);
    EPCSAFT_RESULT(module, OutsideDomain, packet, domain_id, variable, side, unit, solute, value, bound, row, phase);
    module.def("outside_domains", [](const Parameters& p, const DomainBounds* bounds, const std::vector<double>& x,
        std::optional<double> temperature, std::optional<double> pressure) {
        std::vector<OutsideDomain> rows;
        outside_domains(rows, p, bounds, x, temperature, pressure, 0, 0, true);
        return rows;
    }, "parameters"_a, "bounds"_a.none(), "x"_a,
        "temperature"_a = std::nullopt, "pressure"_a = std::nullopt);
    EPCSAFT_ENUM(module, DipoleChainPolicy, CapMixedAtTwo, RequireAtMostTwo);
    nb::enum_<PolarFamily>(module, "PolarFamily")
        .value("None_", PolarFamily::None)
        .value("DipoleDipole", PolarFamily::DipoleDipole)
        .value("QuadrupoleQuadrupole", PolarFamily::QuadrupoleQuadrupole)
        .value("DipoleQuadrupole", PolarFamily::DipoleQuadrupole);
    EPCSAFT_RECORD(module, ParameterEntry, identity, field, index, magnitude, unit);
    EPCSAFT_RECORD(module, ParameterDocument, component_ids, site_ids, site_component, site_multiplicity, base_choice,
            association_choice, electrolyte_choice, ionic_dispersion_choice, permittivity_choice, polar_choice,
            association_volume_scale, dipole_chain_policy)
        .def(nb::init<const ParameterDocument&>(), "source"_a)
        EPCSAFT_COPIED(ParameterDocument, entries);
    module.def("build_parameters", &build_parameters, "document"_a);
    module.def("validate_thermochemistry", [](const ThermochemistryRecord& record, std::size_t count) {
        core::Scope scope("validate_thermochemistry");
        validate_thermochemistry(record, count);
    }, "record"_a, "component_count"_a);
    module.def("prepare_thermochemistry", &prepare_thermochemistry, "record"_a, "source_gas_constant"_a);
    module.def("fitted_document", &fitted_document, "start"_a, "fitted"_a);

    EPCSAFT_CLASS(module, Parameters)
        .def_prop_ro("component_count", &Parameters::component_count)
        .def_prop_ro("site_count", &Parameters::site_count)
        .def_ro("ideal_gas", &Parameters::ideal_gas)
        .def_ro("molar_masses", &Parameters::molar_mass_kg_per_mol, "kg/mol, in component_ids order")
        .def_ro("charge_number", &Parameters::charge_number, "elementary charges, in component_ids order")
        .def_ro("sigma_term_amplitude_identities", &Parameters::sigma_term_amplitude_identity,
            "source identity of each SigmaTermAmplitude slot")
        .def_ro("permittivity_term_coefficient_identities", &Parameters::permittivity_term_coefficient_identity,
            "source identity of each PermittivityTermCoefficient slot")
        .def_ro("temperature_law_coefficient_identities", &Parameters::temperature_law_coefficient_identity,
            "source identity of each TemperatureLawCoefficient slot");
    EPCSAFT_ENUM(module, DerivativeOrder, Value, Gradient, PressureSlope, Hessian);
    EPCSAFT_ENUM(module, NeutralProperty, ResidualHelmholtz, Pressure);
    EPCSAFT_RESULT(module, NeutralPropertyDerivatives, value, gradient, hessian);
    EPCSAFT_ENUM(module, PropertyObservable, IdealEnthalpy, IdealInternalEnergy, IdealEntropy,
            IdealIsobaricHeatCapacity, IdealIsochoricHeatCapacity, ResidualEnthalpy, ResidualInternalEnergy,
            ResidualEntropy, ResidualIsobaricHeatCapacity, ResidualIsochoricHeatCapacity, TotalEnthalpy,
            TotalInternalEnergy, TotalEntropy, TotalIsobaricHeatCapacity, TotalIsochoricHeatCapacity,
            LogFugacityCoefficient, MolarVolumeTemperatureDerivative, MolarVolumePressureDerivative,
            Pressure, CompressibilityFactor, IsothermalCompressibility, IsobaricExpansivity, SpeedOfSound, JouleThomsonCoefficient,
            TotalGibbs);
    module.def("caloric_asl_rows", [] {
        nb::dict rows;
        for (const auto& [name, observable] : epcsaft::bindings::caloric_rows) rows[name] = nb::len(rows);
        return rows;
    });
    EPCSAFT_ENUM(module, PropertyActionStatus, Available, MissingThermochemistry, OutsideInterval,
            ThermalBoundary, SupportChange, IonicInsertion, AssociationSingular, AssociationIllConditioned,
            AssociationResidual, DensityUnavailable, PressureSingular, CentralPropertyUnavailable, Nonfinite,
            MissingMolarMass, EnergyOrderUnavailable, UnlikeEnergyRoot);
    // A native family/slot coordinate increment in its ALG-PARAMETERS unit.
    EPCSAFT_CLASS(module, ParameterActionDirection)
        .def(nb::init<ParameterFamily, std::vector<std::size_t>, double>(), "family"_a, "indices"_a, "value"_a)
        EPCSAFT_READONLY(ParameterActionDirection, family, indices, value);
    EPCSAFT_CLASS(module, DensityActionDirection)
        .def(nb::init<double, double, std::vector<double>, std::vector<ParameterActionDirection>>(), "temperature"_a = 0.0, "molar_density"_a = 0.0,
            "composition"_a = std::vector<double>{},
            "parameter"_a = std::vector<ParameterActionDirection>{})
        EPCSAFT_READONLY(DensityActionDirection, temperature, molar_density, composition, parameter);
    EPCSAFT_CLASS(module, PressureActionDirection)
        .def(nb::init<double, double, std::vector<double>, std::vector<ParameterActionDirection>>(), "temperature"_a = 0.0, "pressure"_a = 0.0,
            "composition"_a = std::vector<double>{},
            "parameter"_a = std::vector<ParameterActionDirection>{})
        EPCSAFT_READONLY(PressureActionDirection, temperature, pressure, composition, parameter);
    EPCSAFT_RESULT(module, PropertyActionResult, observable, component, value, action, status, energy_order);
    EPCSAFT_DOMAIN_CLASS(module, DenseDensityActions)
        EPCSAFT_READONLY(DenseDensityActions, axes, jacobian, hessian, units, formal_ionic);
    EPCSAFT_DOMAIN_CLASS(module, ThermodynamicFactor)
        EPCSAFT_READONLY(ThermodynamicFactor, axes, dependent, basis, chart, gamma, eos_gauge_rows, neutral_actions,
            row_status, neutral_status);
    EPCSAFT_DOMAIN_CLASS(module, DensePressureActions)
        EPCSAFT_READONLY(DensePressureActions, axes, jacobian, hessian, units, formal_ionic);
    EPCSAFT_ENUM(module, DensityBranch, Unspecified, Vapor, Liquid)
        .def("__int__", [](DensityBranch value) { return static_cast<int>(value); });
    using Diagnostics = PropertyActionDiagnostics;
    EPCSAFT_RESULT_AS(module, Diagnostics, "PropertyActionDiagnostics", site_conditioning, site_rank, site_factorizations, site_solves, site_pivot_ratio,
            association_residual, pressure_density_derivative, pressure_residual, stability_determinant,
            pressure_factorizations, pressure_solves, thermal_evaluations, recordings, directional_paths,
            forward_sweeps, branch, returned_branch, stable_root_count, first_numerical_failure);
    EPCSAFT_RESULT(module, DensityPressureWitness, precision_bits, lower_density, upper_density, lower_residual_pa,
        upper_residual_pa, pressure_uncertainty_pa, lower_log_packing, upper_log_packing);
    EPCSAFT_RESULT(module, DensityPressureClosure, target_pressure_pa, achieved_pressure_pa, signed_residual_pa,
        relative_residual, relative_tolerance, requested_tolerance_met, witness);
    EPCSAFT_RESULT(module, ResidualEnergyAction, action, status, diagnostics);
    EPCSAFT_DOMAIN_CLASS(module, PropertyActionBatch)
        EPCSAFT_SOLVER_OPTIONS(PropertyActionBatch, PROPERTY_SCOPE)
        EPCSAFT_READONLY(PropertyActionBatch, results, maximum_energy_order, diagnostics, molar_density,
            density_action, density_mixed_action, density_message, density_convergence, density_pressure_closure, density_status);
    EPCSAFT_ENUM(module, ThermochemistryStatus, MissingRecord, Available, OutsideInterval, Nonfinite);
    EPCSAFT_RESULT(module, ReactionThermochemistry, gibbs, enthalpy, heat_capacity, pressure_gibbs, ln_k_pressure, ln_k_density,
            k_pressure, k_density, gibbs_derivatives, status, cause);
    module.def("reaction_thermochemistry_density", &reaction_thermochemistry_density,
        "record"_a, "stoichiometry"_a, "temperature"_a);
    EPCSAFT_ENUM(module, VirialParameterStatus, Available, DipolarChainCap, UnlikeEnergyRoot, UndefinedLoading, Nonfinite);
    EPCSAFT_CLASS(module, VirialParameterColumn)
        EPCSAFT_READONLY(VirialParameterColumn, status, second, third);
    EPCSAFT_DOMAIN_CLASS(module, VirialCoefficients)
        EPCSAFT_READONLY(VirialCoefficients, second, third, fourth, parameter_columns);
    EPCSAFT_DOMAIN_CLASS(module, LogFugacityTerms)
        EPCSAFT_READONLY(LogFugacityTerms, hard_chain, dispersion, association, debye_huckel, msa, born, dipolar,
            cation_mixing, log_compressibility_factor);
    EPCSAFT_DOMAIN_CLASS(module, VirialCoefficientActions)
        EPCSAFT_READONLY(VirialCoefficientActions, second, third, second_action, third_action);
    EPCSAFT_ENUM(module, StateStatus, Available, ParameterError, DeclarationError, ConvergenceError, DensityStructureError, EosError, DomainError, PressurePrecisionLimited);
    nb::class_<StateBatch> batch(module, "StateBatch", nb::dynamic_attr());
    batch EPCSAFT_DOMAIN_VIOLATIONS EPCSAFT_READONLY(StateBatch, rows, status, cause, failure_record)
        .def_prop_ro("first_numerical_failure", [](const StateBatch& value) {
            std::vector<std::optional<core::Convergence>> result;
            for (std::size_t k = 0; k < value.rows.size(); ++k)
                result.push_back(value.rows[k] ? value.rows[k]->first_numerical_failure : value.failure_first[k]);
            return result;
        });
    nb::class_<State> state(module, "State", "One homogeneous state in SI units; mass-basis fields are named explicitly and component lists follow component_ids order.", nb::dynamic_attr());
    state EPCSAFT_DOMAIN_VIOLATIONS.def_prop_ro("returned_density_branch", &State::returned_density_branch)
        .def_prop_ro("density_branch_mismatch", &State::density_branch_mismatch)
        .def("caloric_on_basis", &State::caloric_on_basis, "quantity"_a, "basis"_a, "mass"_a = false)
        .def_ro("first_numerical_failure", &State::first_numerical_failure)
        EPCSAFT_SOLVER_OPTIONS(State, PROPERTY_SCOPE)
        EPCSAFT_REPR(State, "pressure", "molar_density", "compressibility_factor", "density_branch", "residual_helmholtz");
    state.def("_mass_specific", [](const State& row, std::optional<double> molar) {
        core::Scope scope("mass_specific");
        return row.mass_specific(molar);
    }, nb::arg("molar").none())
        .def("_free_energy", [](const State& row, std::optional<double> energy, std::optional<double> entropy) {
            core::Scope scope("free_energy");
            return row.free_energy(energy, entropy);
        }, nb::arg("energy").none(), nb::arg("entropy").none());
    StateColumns columns{batch, {}};
    state_field(state, columns, "site_fractions", &State::site_fractions, &StateBatch::sites);
    state_field(state, columns, "log_fugacity_parameter_derivative", &State::log_fugacity_parameter_derivative,
        &StateBatch::parameter_columns);
    state_property(state, columns, "molar_volume", &State::molar_volume);
    state_property(state, columns, "mass_density", &State::mass_density);
    state_property(state, columns, "mass_residual_helmholtz", &State::mass_residual_helmholtz);
    state_property(state, columns, "mass_volume", [](const State& row) { return row.mass_specific(row.molar_volume()); });
    state_property(state, columns, "mass_total_helmholtz", [](const State& row) { return row.mass_specific(row.total_helmholtz); });
    state_property(state, columns, "mass_total_gibbs", [](const State& row) { return row.mass_specific(row.total_gibbs); });
    state_property(state, columns, "mass_residual_gibbs", [](const State& row) { return row.mass_specific(row.residual_gibbs); });
    state_field(state, columns, "requested_density_branch", &State::requested_density_branch);
    const auto pressure_target = [](const State& row) -> std::optional<double> {
        if (row.density_pressure_closure) return row.requested_pressure;
        return std::nullopt;
    };
    state_property(state, columns, "requested_pressure", pressure_target);
    batch.def_prop_ro("returned_density_branch", [](const StateBatch& v) {
        return state_column(v, [](const State& r) { return r.returned_density_branch(); });
    }).def_prop_ro("density_branch_mismatch", [](const StateBatch& v) {
        return state_column(v, [](const State& r) { return r.density_branch_mismatch(); });
    }).def_prop_ro("solver_options", [](const StateBatch& v) {
        nb::list result;
        for (const auto& row : v.rows) result.append(row ? bindings::solver_options_view(row->solver_options, PROPERTY_SCOPE) : nb::none());
        return result;
    });
        EPCSAFT_EACH(STATE_FIELD, State, hard_chain, dispersion, association, debye_huckel, msa, born, dipolar, cation_mixing,
            bulk_relative_permittivity, residual_helmholtz, compressibility_factor, pressure,
            // None for a charged component on an ion-free support; see component_property_status (IonicInsertion).
            residual_chemical_potential_over_rt, component_property_status,
            log_fugacity_coefficient, molar_density, pressure_density_derivative, pathway_weight,
            density_convergence, density_pressure_closure, thermochemistry_status,
            // Unspecified and absent in the T-rho chart: no pressure-root search was performed.
            density_branch, stable_root_count)
        EPCSAFT_EACH(STATE_FIELD, State, unavailable_properties, rank_records, isothermal_compressibility, isobaric_expansivity, heat_capacity_ratio,
            isentropic_compressibility, speed_of_sound, joule_thomson_coefficient, partial_molar_volume,
            partial_molar_enthalpy, partial_molar_entropy, partial_molar_internal_energy,
            partial_molar_isobaric_heat_capacity, partial_molar_isochoric_heat_capacity)
        EPCSAFT_EACH(STATE_FIELD, State, total_helmholtz, total_gibbs, residual_gibbs, fugacity, fugacity_coefficient, molar_mass)
    for (std::size_t i = 0; i < CALORIC_PROPERTY_COUNT; ++i) {
        const auto observable = static_cast<PropertyObservable>(i);
        const auto name = caloric_name(property_family(observable), property_kind(observable));
        const auto get = [observable](const State& row) { return row.caloric(observable); };
        if (property_family(observable) == 1 && observable != PropertyObservable::ResidualIsobaricHeatCapacity) {
            state.def_prop_ro(name.c_str(), [get](const State& row) { return get(row).value(); });
            columns.add(name.c_str(), get);
        } else state_property(state, columns, name.c_str(), get);
        if (property_family(observable) != 0)
            state_property(state, columns, ("mass_" + name).c_str(), [get](const State& row) { return row.mass_specific(get(row)); });
    }
    batch.def("array", [arrays = std::move(columns.arrays)](const StateBatch& value, std::string_view name) {
        const auto it = arrays.find(name);
        if (it == arrays.end()) throw nb::value_error("name must identify a numeric StateBatch column");
        return it->second(value);
    }, "name"_a, "Copy a numeric state column to an owned float64 NumPy array; missing entries become NaN.");
    EPCSAFT_CLASS(module, DensityDiagnosticPoint)
        EPCSAFT_READONLY(DensityDiagnosticPoint, molar_density, packing_fraction, pressure,
            pressure_density_derivative, lower, upper, residual, mechanical_sign, linked, declared, cause, stop,
            slope_sign_below, slope_sign_above, pressure_density_curvature, screening_cause)
        .def_prop_ro("physical_branch", &DensityDiagnosticPoint::physical_branch);
    EPCSAFT_RESULT(module, DensityDiagnosticBracket, lower, upper, lower_residual, upper_residual);
    EPCSAFT_CLASS(module, DensityLoopPair)
        EPCSAFT_READONLY(DensityLoopPair, downward_fold, upward_fold)
        .def_prop_ro("kind", &DensityLoopPair::kind_name);
    EPCSAFT_RECORD(module, DensityDiagnosticRequest, nodes, density_tolerance, log_tolerance, finite_upper,
            max_evaluations, max_seconds, finite_anchor, refine, adaptive, evaluation_order);
    EPCSAFT_CLASS(module, DensityDiagnostics)
        EPCSAFT_SOLVER_OPTIONS(DensityDiagnostics, PROPERTY_SCOPE)
        EPCSAFT_READONLY(DensityDiagnostics, samples, pressure_roots, spinodals, declared_brackets, unresolved,
            evaluation_order, finite_domain, geometric_cap, declared_crossings, evaluations, stop, first_numerical_failure,
            high_density_spinodals, loop_pairs, screening_cause)
        .def_prop_ro("spinodal_sentinel", &DensityDiagnostics::spinodal_sentinel);
    EPCSAFT_RESULT(module, SweepCounters, forward, reverse, hessian_calls, recordings, directional_paths, maximum_energy_order);
    EPCSAFT_RESULT(module, ChargeFormFactor, omega, Q, omega_derivatives, Q_derivatives);
    EPCSAFT_CLASS(module, HelmholtzModel)
        .def("__init__", [](HelmholtzModel* self, Parameters p, std::vector<ActiveParameter> a,
                         std::optional<ThermochemistryRecord> t, nb::object options, std::shared_ptr<const DomainBounds> domains) {
            new (self) HelmholtzModel(std::move(p), std::move(a), std::move(t), bindings::solver_options(options, PROPERTY_SCOPE));
            self->domains = std::move(domains);
        },
             "parameters"_a, "active_parameters"_a = std::vector<ActiveParameter>{},
             "thermochemistry"_a = std::nullopt, "solver_options"_a = nb::none(), "domains"_a = nb::none())
        .def_prop_ro("solver_options", [](const HelmholtzModel& v) { return bindings::solver_options_view(v.solver_options(), PROPERTY_SCOPE); })
        .def_prop_ro("active_parameter_values", &HelmholtzModel::active_parameter_values)
        .def_prop_ro("thermochemistry", [](const HelmholtzModel& v) -> std::optional<ThermochemistryRecord> { return v.thermochemistry(); })
        .def("charge_form_factor", &HelmholtzModel::charge_form_factor, "k"_a, "rho"_a, "x"_a, "order"_a)
        .def("virial_coefficients", [](const HelmholtzModel& model, double t, const std::vector<double>& x,
            bool fourth, bool parameter_columns) {
            return domain_point(model.virial_coefficients(t, x, fourth, parameter_columns), model, x, t);
        }, "temperature"_a, "composition"_a, "fourth"_a = false, "parameter_columns"_a = false)
        .def("virial_coefficient_actions", [](const HelmholtzModel& model, double t, const std::vector<double>& x,
            double dt, const std::vector<double>& dx) {
            return domain_point(model.virial_coefficient_actions(t, x, dt, dx), model, x, t);
        }, "temperature"_a, "composition"_a, "temperature_direction"_a, "composition_direction"_a)
        .def("state", [](const HelmholtzModel& model, double t, double rho, const std::vector<double>& x,
                         bool derived, bool partial_heat_capacities) {
            model.validate_electroneutrality(x);
            return domain_result(model.state(t, rho, x, derived, PartialHeatCapacities{partial_heat_capacities}), &model,
                [&](auto& rows, const State& r) { outside_domains(rows, model.parameters(), model.domains.get(), x, t, r.pressure); });
        }, "temperature"_a, "molar_density"_a, "mole_fractions"_a,
             "derived_properties"_a = false, "partial_heat_capacities"_a = false)
        .def("log_fugacity_terms", [](const HelmholtzModel& model, double t, double rho, const std::vector<double>& x) {
            return domain_point(model.log_fugacity_terms(t, rho, x), model, x, t, std::nullopt, rho);
        }, "temperature"_a, "molar_density"_a, "mole_fractions"_a)
        .def("states", [](const HelmholtzModel& model, const std::vector<double>& t, const std::vector<double>& input,
            const std::vector<std::vector<double>>& x, bool at_pressure, DensityBranch branch, bool derived, unsigned workers,
            bool partial_heat_capacities) {
            auto batch = [&] {
                nb::gil_scoped_release release;
                return model.states(t, input, x, at_pressure, branch, derived, workers, PartialHeatCapacities{partial_heat_capacities});
            }();
            return domain_result(std::move(batch), &model, [&](auto& rows, const StateBatch& r) {
                for (std::size_t i = 0; i < r.rows.size(); ++i) if (r.rows[i]) {
                    const double pressure = at_pressure ? input[input.size() == 1 ? 0 : i] : r.rows[i]->pressure;
                    outside_domains(rows, model.parameters(), model.domains.get(), x[x.size() == 1 ? 0 : i], t[i], pressure, i);
                }
            });
        }, "temperature"_a, "input"_a, "composition"_a, "at_pressure"_a, "branch"_a,
             "derived_properties"_a, "workers"_a = 1, "partial_heat_capacities"_a = false)
        .def("neutral_property", &HelmholtzModel::neutral_property, "temperature"_a, "molar_density"_a,
             "property"_a, "order"_a)
        .def("density_actions", [](const HelmholtzModel& model,
                                    double temperature, double molar_density,
                                    const std::vector<double>& composition,
                                    const std::vector<PropertyObservable>& observables,
                                    const std::vector<DensityActionDirection>& directions) {
            core::Scope scope("density_actions");
            model.validate_electroneutrality(composition);
            return domain_point_if(model.density_actions(temperature, molar_density, composition, observables, directions),
                model, composition, temperature, std::nullopt, molar_density,
                [](const auto& batch) { return bindings::any_available<&PropertyActionResult::value>(batch.results); });
        }, "temperature"_a, "molar_density"_a, "mole_fractions"_a, "observables"_a,
             "directions"_a)
        .def("pressure_actions", [](const HelmholtzModel& model,
                                     double temperature, double pressure,
                                     const std::vector<double>& composition,
                                     DensityBranch branch,
                                     const std::vector<PropertyObservable>& observables,
                                     const std::vector<PressureActionDirection>& directions,
                                     std::optional<double> anchor_density,
                                     const std::optional<std::vector<double>>& active_parameter_values) {
            core::Scope scope("pressure_actions");
            const auto shifted = active_parameter_values && *active_parameter_values != model.active_parameter_values()
                ? epcsaft::equilibrium::model_at(model, *active_parameter_values) : nullptr;
            const auto& current = shifted ? *shifted : model;
            current.validate_electroneutrality(composition);
            return domain_result(current.pressure_actions(temperature, pressure, composition, branch, observables, directions, anchor_density),
                &model, [&](auto& rows, const PropertyActionBatch& r) {
                    if (r.molar_density) outside_domains(rows, current.parameters(), model.domains.get(), composition, temperature, pressure);
                });
        },
             "temperature"_a, "pressure"_a, "mole_fractions"_a,
             "branch"_a, "observables"_a, "directions"_a,
             "anchor_density"_a = std::nullopt, nb::kw_only(), "active_parameter_values"_a = std::nullopt)
        .def("pressure_first_actions", [](const HelmholtzModel& model,
                                           double temperature, double pressure,
                                           const std::vector<double>& composition, DensityBranch branch,
                                           const std::vector<PropertyObservable>& observables,
                                           const std::vector<PressureActionDirection>& directions,
                                           std::optional<double> anchor_density, unsigned workers) {
            auto batches = [&] {
                nb::gil_scoped_release release;
                core::Scope scope("pressure_first_actions");
                model.validate_electroneutrality(composition);
                return model.pressure_first_actions(temperature, pressure, composition, branch, observables,
                    directions, anchor_density, workers);
            }();
            return domain_point_if(std::move(batches), model, composition, temperature, pressure, std::nullopt,
                bindings::any_available<&PropertyActionBatch::molar_density>);
        }, "temperature"_a, "pressure"_a, "mole_fractions"_a, "branch"_a,
             "observables"_a, "directions"_a, "anchor_density"_a = std::nullopt, "workers"_a = 1)
        .def("density_derivatives", [](const HelmholtzModel& model, double t, double rho, const std::vector<double>& x,
                                       const std::vector<PropertyObservable>& rows,
                                       const std::vector<DensityActionDirection>& axes, bool hessian) {
            return domain_point_if(model.density_derivatives(t, rho, x, rows, axes, hessian), model, x, t,
                std::nullopt, rho, dense_available);
        }, "temperature"_a, "molar_density"_a, "mole_fractions"_a, "observables"_a, "axes"_a, "hessian"_a)
        .def("pressure_derivatives", [](const HelmholtzModel& model, double t, double p, const std::vector<double>& x,
                                        DensityBranch branch, const std::vector<PropertyObservable>& rows,
                                        const std::vector<PressureActionDirection>& axes, bool hessian, std::optional<double> anchor) {
            return domain_point_if(model.pressure_derivatives(t, p, x, branch, rows, axes, hessian, anchor),
                model, x, t, p, std::nullopt, dense_available);
        }, "temperature"_a, "pressure"_a, "mole_fractions"_a, "branch"_a, "observables"_a, "axes"_a, "hessian"_a, "anchor_density"_a)
        .def("thermodynamic_factor", [](const HelmholtzModel& model, double t, double p, const std::vector<double>& x,
            DensityBranch branch, double amount, const std::vector<std::size_t>& dependent,
            const std::vector<std::vector<double>>& combinations) {
            return domain_point_if(model.thermodynamic_factor(t, p, x, branch, amount, dependent, combinations),
                model, x, t, p, std::nullopt, [](const ThermodynamicFactor& factor) {
                    for (const auto& row : factor.row_status)
                        if (std::find(row.begin(), row.end(), PropertyActionStatus::Available) != row.end()) return true;
                    return false;
                });
        }, "temperature"_a, "pressure"_a, "mole_fractions"_a, "branch"_a, "amount_mol"_a, "dependent"_a, "neutral_combinations"_a)
        .def("log_fugacity_amount_jacobian", [](const HelmholtzModel& model, double t, double p, const std::vector<double>& x,
                                                 DensityBranch branch, double n, std::optional<double> anchor) {
            return domain_point_if(model.log_fugacity_amount_jacobian(t, p, x, branch, n, anchor),
                model, x, t, p, std::nullopt, dense_available);
        }, "temperature"_a, "pressure"_a, "mole_fractions"_a, "branch"_a, "amount_mol"_a, "anchor_density"_a)
        .def("pressure_action_difference", &HelmholtzModel::pressure_action_difference, "temperature"_a,
             "pressure"_a, "mole_fractions"_a, "branch"_a, "observables"_a, "direction"_a,
             "step"_a, "tau"_a, "kappa"_a)
        .def("packing_fraction_coefficient", [](const HelmholtzModel& model,
                                               double temperature, const std::vector<double>& composition) {
            core::Scope scope("packing_fraction_coefficient");
            return model.packing_fraction_coefficient(temperature, composition);
        }, "temperature"_a, "composition"_a)
        .def("state_at_pressure", [](const HelmholtzModel& model, double temperature, double pressure,
                                     const std::vector<double>& composition, DensityBranch branch,
                                     std::optional<double> anchor_density, bool derived_properties, bool partial_heat_capacities) {
            model.validate_electroneutrality(composition);
            return domain_point(model.state_at_pressure(temperature, pressure, composition, branch, anchor_density,
                derived_properties, false, PartialHeatCapacities{partial_heat_capacities}),
                model, composition, temperature, pressure);
        },
             "temperature"_a, "pressure"_a, "mole_fractions"_a,
             "branch"_a, "anchor_density"_a = std::nullopt, "derived_properties"_a = false, "partial_heat_capacities"_a = false)
        .def("molar_density_upper_bound", &HelmholtzModel::molar_density_upper_bound, "temperature"_a,
             "composition"_a)
        .def("density_diagnostics", &HelmholtzModel::density_diagnostics, "temperature"_a,
             "pressure"_a, "composition"_a, "request"_a)
        .def("counters", &HelmholtzModel::counters)
        .def("reset_counters", &HelmholtzModel::reset_counters);
    EPCSAFT_ENUM(module, MixingQuantity, ExcessGibbs, ExcessEnthalpy, ExcessEntropy, ExcessVolume,
        ExcessIsobaricHeatCapacity, MixingGibbs, MixingEnthalpy, MixingEntropy, MixingVolume);
    EPCSAFT_ENUM(module, MixingStatus, Absent, Available, MissingBranch, ChargedSpecies, DensityUnavailable,
        BranchUnavailable, UnstableReference, MissingReference, PropertyUnavailable);
    EPCSAFT_RESULT(module, MixingReference, requested, status, cause, state, sibling, log_phi_gap);
    EPCSAFT_RESULT(module, MixingValue, quantity, status, value);
    EPCSAFT_DOMAIN_CLASS(module, MixingProperties)
        EPCSAFT_READONLY(MixingProperties, mixture, pure, results);
    module.def("mixing_properties", [](const HelmholtzModel& model, double t, double p,
        const std::vector<double>& x, DensityBranch branch, const std::vector<DensityBranch>& pure,
        const std::vector<MixingQuantity>& quantities) {
        return bindings::domain_point(model.mixing_properties(t, p, x, branch, pure, quantities), model, x, t, p);
    }, "model"_a, "temperature"_a, "pressure"_a, "composition"_a, "branch"_a, "pure_branches"_a, "quantities"_a);
    EPCSAFT_DOMAIN_CLASS(module, InfiniteDilutionReference)
        EPCSAFT_SOLVER_OPTIONS(InfiniteDilutionReference, PROPERTY_SCOPE)
        EPCSAFT_READONLY(InfiniteDilutionReference, log_fugacity, molality, convergence_error,
            parameter_derivative, pure_solvent_log_fugacity, pure_solvent_state, solvent_state, diagnostics,
            solvent_status, solvent_cause, solvent_convergence);
    EPCSAFT_DOMAIN_CLASS(module, SolventActivity)
        EPCSAFT_READONLY(SolventActivity, solvent_activity, osmotic_coefficient, mole_fraction_osmotic_coefficient,
            solvent_activity_parameter_derivative, osmotic_parameter_derivative, parameter_status, parameter_cause,
            status, cause, osmotic_cause, state);
    EPCSAFT_RESULT(module, HenryParameterColumn, log_henry, henry_constant_px, log_gamma_infinity,
        insertion_status, pure_status);
    EPCSAFT_DOMAIN_CLASS(module, HenryConstant)
        EPCSAFT_READONLY(HenryConstant, component_index, raw_log_reference, henry_constant_px, status, message,
            pure_liquid, log_gamma_infinity, gamma_infinity, parameter_columns);
    module.def("henry_constants", [](const HelmholtzModel& model, double t, double p, const std::vector<double>& x,
        const std::vector<std::size_t>& solutes) {
        return domain_point_if(henry_constants(model, t, p, x, solutes), model, x, t, p, std::nullopt,
            bindings::any_available<&HenryConstant::henry_constant_px>);
    }, "model"_a, "temperature"_a, "pressure"_a, "solvent_fractions"_a, "solute_indices"_a);
    EPCSAFT_RESULT(module, SechenovEndpoint, molality, log_henry_pm, status, message);
    EPCSAFT_ENUM(module, SechenovStatus, EndpointUnavailable, Nonfinite, Unresolved, Available);
    EPCSAFT_DOMAIN_CLASS(module, SechenovSecant)
        EPCSAFT_READONLY(SechenovSecant, component_index, salt_free, brine, status, candidate, uncertainty)
        .def_prop_ro("coefficient", &SechenovSecant::coefficient);
    module.def("sechenov", [](const HelmholtzModel& model, double t, double p, const std::vector<double>& solvent,
        const std::vector<std::size_t>& solutes, const std::array<std::size_t, 2>& ions,
        const std::array<int, 2>& stoichiometry, double molality) {
        std::vector<double> x;
        auto result = sechenov(model, t, p, solvent, solutes, ions, stoichiometry, molality, &x);
        return domain_point_if(std::move(result), model, x, t, p, std::nullopt,
            bindings::any_available<&SechenovSecant::candidate>);
    }, "model"_a, "temperature"_a, "pressure"_a, "solvent_fractions"_a, "solute_indices"_a, "ion_indices"_a,
       "stoichiometry"_a, "molality"_a);
    module.def("solvent_reference", [](const HelmholtzModel& model, double T, double P, const std::vector<double>& x) {
        return domain_point_if(epcsaft::solvent_reference(model, T, P, x), model, x, T, P, std::nullopt,
            bindings::available<&InfiniteDilutionReference::pure_solvent_log_fugacity>);
    }, "model"_a, "temperature"_a, "pressure"_a, "solvent_fractions"_a);
    module.def("solvent_activity", [](const HelmholtzModel& model, double T, double P,
        const std::vector<double>& x, const InfiniteDilutionReference& reference) {
        return domain_point_if(epcsaft::solvent_activity(model, T, P, x, reference), model, x, T, P, std::nullopt,
            bindings::available<&SolventActivity::solvent_activity>);
    }, "model"_a, "temperature"_a, "pressure"_a, "composition"_a, "reference"_a);
    EPCSAFT_ENUM(module, OsmoticPressureStatus, Available, ConstantVolumeOnly, PressureLimit, NoCrossing, Unresolved);
    EPCSAFT_RESULT(module, OsmoticEndpoint, pure, osmotic_pressure_pa, residual_j_per_mol, projected_error_pa,
        pressure_tolerance_pa);
    EPCSAFT_DOMAIN_CLASS(module, OsmoticPressure)
        EPCSAFT_READONLY(OsmoticPressure, status, cause, solution, pure_at_solution_pressure, lower, upper,
            osmotic_pressure_constant_volume, chemical_tolerance_j_per_mol, trial_pressure_pa, trial_closure)
        .def_prop_ro("candidate", &OsmoticPressure::candidate, nb::rv_policy::reference_internal)
        .def_prop_ro("value", &OsmoticPressure::value);
    module.def("osmotic_pressure", [](const HelmholtzModel& model, double t, double p, const std::vector<double>& x,
        std::size_t solvent, const InfiniteDilutionReference& reference, bool constant_volume_only) {
        const auto request = constant_volume_only ? OsmoticRequest::ConstantVolume : OsmoticRequest::Exact;
        return domain_result(osmotic_pressure(model, t, p, x, solvent, request, &reference), &model,
            [&](auto& rows, const OsmoticPressure& result) {
                if (result.solution) outside_domains(rows, model.parameters(), model.domains.get(), x, t, p, 0);
                if (const auto* candidate = result.candidate())
                    outside_domains(rows, model.parameters(), model.domains.get(), candidate->pure.composition,
                        t, candidate->pure.requested_pressure, 1);
            });
    }, "model"_a, "temperature"_a, "pressure"_a, "composition"_a, "solvent"_a, "reference"_a, "constant_volume_only"_a);
    EPCSAFT_RESULT(module, ApparentValue, status, cause, value, subtraction_error);
    EPCSAFT_DOMAIN_CLASS(module, ApparentProperties)
        EPCSAFT_READONLY(ApparentProperties, background, solution, diluted, volume, isobaric_heat_capacity,
            enthalpy, enthalpy_limit, relative_enthalpy, dilution_enthalpy);
    module.def("apparent_properties", [](const HelmholtzModel& model, double t, double p,
        const std::vector<double>& background, const std::array<std::size_t, 2>& ions,
        const std::array<int, 2>& nu, double increment, std::optional<double> final) {
        return domain_result(apparent_properties(model, t, p, background, ions, nu, increment, final), &model,
            [&](auto& rows, const ApparentProperties& result) {
                const auto check = [&](const MixingReference& ref, std::size_t i) {
                    if (ref.state) outside_domains(rows, model.parameters(), model.domains.get(),
                        ref.state->composition, t, p, i);
                };
                check(result.background, 0);
                check(result.solution, 1);
                if (result.diluted) check(*result.diluted, 2);
            });
    }, "model"_a, "temperature"_a, "pressure"_a, "background_moles"_a, "ion_indices"_a, "stoichiometry"_a,
       "increment_mol"_a, "final_increment_mol"_a = nb::none());
    EPCSAFT_DOMAIN_CLASS(module, AqueousPH)
        EPCSAFT_READONLY(AqueousPH, status, cause, activity, ph);
    module.def("aqueous_ph", [](const HelmholtzModel& model, double t, double p, const std::vector<double>& x,
        const InfiniteDilutionReference& reference, std::size_t hydrogen, std::size_t water,
        double standard, const std::string& gauge) {
        return domain_point(aqueous_ph(model, t, p, x, reference, hydrogen, water, standard, gauge), model, x, t, p);
    }, "model"_a, "temperature"_a, "pressure"_a, "composition"_a, "reference"_a, "hydrogen_ion"_a,
       "aqueous_solvent"_a, "standard_molality"_a, "gauge"_a);
    nb::class_<ElectrolyteActivity>(module, "ElectrolyteActivity", "Selected salt coefficients on the declared solvent infinite-dilution reference; mean_ionic_molality_scale is the molality-scale gamma+-.", nb::dynamic_attr())
        EPCSAFT_DOMAIN_VIOLATIONS
        EPCSAFT_SOLVER_OPTIONS(ElectrolyteActivity, PROPERTY_SCOPE)
        EPCSAFT_READONLY(ElectrolyteActivity, single_ion, mean_ionic_mole_fraction_scale,
            mean_ionic_log_molality_scale, mean_ionic_molality_scale, osmotic_coefficient, mean_ionic_parameter_derivative,
            mean_ionic_molarity_scale, ionic_strength_mol_per_kg, ionic_strength_mol_per_m3,
            solute_molalities, solute_molarities, reference_solvent_fractions)
        EPCSAFT_REPR(ElectrolyteActivity, "mean_ionic_molality_scale", "osmotic_coefficient", "single_ion");
    module.def("infinite_dilution_reference", [](const HelmholtzModel& model, double temperature, double pressure,
        const std::vector<double>& solvent, const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry) {
        return domain_point(epcsaft::infinite_dilution_reference(model, temperature, pressure, solvent, ions, stoichiometry),
            model, solvent, temperature, pressure);
    }, "model"_a, "temperature"_a, "pressure"_a, "solvent_fractions"_a, "ion_indices"_a,
       "stoichiometry"_a);
    module.def("electrolyte_activity", [](const HelmholtzModel& model, double temperature, double pressure,
        const std::vector<double>& solvent, const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry,
        double molality, const InfiniteDilutionReference& reference,
        const std::optional<std::vector<double>>& solute_molalities) {
        const auto evaluate = [&](std::vector<double>* composition) {
            return epcsaft::electrolyte_activity(model, temperature, pressure, solvent, ions, stoichiometry, molality, reference,
                std::nullopt, solute_molalities, composition);
        };
        if (!model.domains) return nb::cast(evaluate(nullptr));
        std::vector<double> x;
        auto result = evaluate(&x);
        return domain_point(std::move(result), model, x, temperature, pressure);
    }, "model"_a, "temperature"_a, "pressure"_a, "solvent_fractions"_a, "ion_indices"_a,
       "stoichiometry"_a, "molality"_a, "reference"_a, "solute_molalities"_a = nb::none());
}
