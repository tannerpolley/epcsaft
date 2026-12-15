#pragma once

#include "core/declared.hpp"

#include <array>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

// The parameter arrays the equations read. Plain data, no validation: the model
// layer builds and checks one of these once, and the physics layer trusts it.
// Shared parameter data lives in Core because physics may not include the model layer.

namespace epcsaft {

// Published forms. Ion suppression eps_sf / (1 + sum_i alpha_i x_i) covers
// ion-specific suppression directly, ion-fraction suppression with alpha_i equal
// for every ion, and solvent-only with alpha_i = 0; the model layer fills
// ion_suppression_coefficient accordingly.
enum class PermittivityForm {
    SolventMoleWeighting = 5, // declared solvent mole fractions
    IonSuppression = 1,      // eps_sf / (1 + sum alpha_i x_i)
    ComponentMixing = 2,     // linear mixing over components
    DensityTemperature = 3,  // density and temperature correlation
    DipolarPerturbation = 4, // dipolar density perturbation
    DensityTemperatureIonSuppression = 6,
    DensityTemperatureSusceptibilitySuppression = 7,
    SolventVolumeWeighting,
    DensityTemperatureArithmetic,
    FullSpeciesMoleWeighting,
    SolventVolumeWeightingIonSuppression,
    LocalFieldDensity,
    LocalFieldDensityIonSuppression,
};
enum class LocalFieldReduction { PartialDensity, CommonReducedDensity };
enum class OrientationLaw { None, IapwsR897, LogReducedDensity };
enum class BornWorkForm { Legacy, DirectGasSafe, C1Shell };

inline bool local_field_ion_suppression(core::Declared<PermittivityForm> form) {
    return form.is(PermittivityForm::LocalFieldDensityIonSuppression);
}
inline bool local_field_permittivity(core::Declared<PermittivityForm> form) {
    return form.is(PermittivityForm::LocalFieldDensity) || local_field_ion_suppression(form);
}

inline bool volume_weighted_permittivity(core::Declared<PermittivityForm> form) {
    return form.is(PermittivityForm::SolventVolumeWeighting) || form.is(PermittivityForm::SolventVolumeWeightingIonSuppression);
}
inline bool solvent_weighted_permittivity(core::Declared<PermittivityForm> form) {
    return form.is(PermittivityForm::SolventMoleWeighting) || volume_weighted_permittivity(form);
}
inline bool ion_only_permittivity(core::Declared<PermittivityForm> form) {
    return form.is(PermittivityForm::ComponentMixing) || form.is(PermittivityForm::FullSpeciesMoleWeighting);
}
inline bool density_temperature_ion_suppression(core::Declared<PermittivityForm> form) {
    return form.is(PermittivityForm::DensityTemperatureIonSuppression) || form.is(PermittivityForm::DensityTemperatureSusceptibilitySuppression);
}
inline bool density_temperature_permittivity(core::Declared<PermittivityForm> form) {
    return form.is(PermittivityForm::DensityTemperature) || form.is(PermittivityForm::DensityTemperatureArithmetic)
        || density_temperature_ion_suppression(form);
}
inline bool condensed_only_permittivity(core::Declared<PermittivityForm> form) {
    return (form.is(PermittivityForm::DensityTemperatureIonSuppression) || !density_temperature_permittivity(form))
        && !form.is(PermittivityForm::DipolarPerturbation) && !local_field_permittivity(form);
}

enum class ElectrolyteForm {
    DebyeHuckel = 1,
    DebyeHuckelBorn = 2,
    Msa,
    MsaBorn,
    SymmetricBiMsa,
};

inline bool msa_screening(core::Declared<ElectrolyteForm> form) {
    return form.is(ElectrolyteForm::Msa) || form.is(ElectrolyteForm::MsaBorn) || form.is(ElectrolyteForm::SymmetricBiMsa);
}

inline bool born_charging(core::Declared<ElectrolyteForm> form) {
    return form.is(ElectrolyteForm::DebyeHuckelBorn) || form.is(ElectrolyteForm::MsaBorn);
}

// The registered case split same_sign_ionic_dispersion. Declared by the parameter
// source, never defaulted: a set with a charged component and no declaration is
// rejected by the model constructor, and a neutral set may not declare one.
enum class IonicDispersion {
    AllIonPairs = 1,      // every pair takes sqrt(eps_i eps_j)(1 - k_ij)
    ExcludeSameSign = 2,  // pairs with z_i z_j > 0, the diagonal included, take 0 unless both are charged molecules
};

enum class PolarFamily { None, DipoleDipole, QuadrupoleQuadrupole, DipoleQuadrupole };
enum class DipoleChainPolicy { CapMixedAtTwo, RequireAtMostTwo };
enum class AssociationVolumeScale { SigmaCubed, DiameterCubed };
enum class AssociationRuleKind { ArithmeticGeometric, WolbachSandler, GeometricMeanStrength, Induced };
inline constexpr int ASSOCIATION_GEOMETRIC_MEAN_EDGE = 3;
inline constexpr int ASSOCIATION_ION_PAIR_EDGE = 4;

inline bool association_uses_size_mixing(int edge) {
    return edge == 1 || edge == 2;
}

struct AssociationThermalRule {
    AssociationRuleKind kind;
    int edge, mirror;
    int first_self, second_self;  // The second self edge is absent for induced association.
    int volume_correction, energy_correction;  // Temperature-law slots or -1.
    int volume_source;  // Explicit self-edge slot for induced association or -1.
};

// Quantities a temperature law may own (equation pair_parameter_temperature_law).
enum class TemperatureLaw {
    KijComplement = 0,          // component pair, the complement pathway's k_ij (pathway_weighted_cross_dispersion)
    Kij = 1,                    // component pair
    Lij = 2,                    // component pair
    AssociationEnergyOverK = 3, // explicit site-pair edge, K
    AssociationVolume = 4,      // explicit site-pair edge
};

enum class ElectrostaticMixing { LegacyCations, None, Unsymmetrical, Local };
enum class IonMixingKernel { Legacy, L, X };
enum class IonMixingContact { Unity, Additive };

struct IonMixing {
    std::array<int, 4> participants;  // first solvent, unordered like-sign ions, counter-ion
    std::vector<int> additional_solvents;
    ElectrostaticMixing form = ElectrostaticMixing::LegacyCations;
    int reference_solvent = -1, slope_law = -1;

    IonMixingKernel kernel = IonMixingKernel::Legacy;
    IonMixingContact contact = IonMixingContact::Unity;
    double reference_density_kg_per_m3 = 0, reference_packing_fraction = 0;
    std::vector<int> counter_ions;

    std::size_t triple_count() const { return kernel == IonMixingKernel::Legacy ? 1 : counter_ions.size(); }

    IonMixing(int s, int i, int j, int k) : participants{s, i, j, k} {}

    bool unsymmetrical(const std::vector<int>& charge) const {
        return (form == ElectrostaticMixing::Unsymmetrical || form == ElectrostaticMixing::Local)
            && charge[participants[1]] != charge[participants[2]];
    }
    template<class Scalar>
    bool dry(const std::vector<Scalar>& x) const {
        if (!(x[participants[0]] == Scalar(0))) return false;
        for (int s : additional_solvents) if (!(x[s] == Scalar(0))) return false;
        return true;
    }
};

// Fixed group rows, in declaration order. m includes the occurrence count.
struct SegmentGroups {
    struct Row {
        std::size_t component;
        double m, sigma, epsilon;
        double dipole = 0.0;
        std::size_t occurrences = 1;
    };
    struct Bond { std::size_t first, second; double count; };
    struct Pair { double k, l; };
    std::vector<Row> rows;
    std::vector<Bond> bonds;
    std::map<std::pair<std::size_t, std::size_t>, Pair> pairs;
    std::vector<double> phi;
    std::vector<std::size_t> site_rows;

    Pair pair(std::size_t a, std::size_t b) const {
        if (rows[a].component == rows[b].component) return {};
        // Only same-sign excluded parent pairs may omit a cross record.
        const auto it = pairs.find(a < b ? std::pair{a, b} : std::pair{b, a});
        return it == pairs.end() ? Pair{} : it->second;
    }
};

// Charge centers are physical sites, independent of the weighted packing counts.
struct ChargeGraph {
    enum class Energy { FormFactorOnly, ChargedHardChain };
    struct Center {
        std::size_t row;
        double numerator;
        std::optional<double> gaussian_width;
    };
    struct Link {
        double length;
        std::optional<SegmentGroups::Bond> charged_bond;
    };
    struct Chain {
        std::size_t component;
        double denominator;
        std::vector<Center> centers;
        std::vector<Link> links;
    };
    Energy energy;
    std::vector<Chain> chains;
};

struct FixedParameters {
    std::shared_ptr<const ChargeGraph> charge_graph;
    bool charged_chain() const {
        return charge_graph && charge_graph->energy == ChargeGraph::Energy::ChargedHardChain;
    }
    std::shared_ptr<const SegmentGroups> groups;
    bool ideal_gas = false;
    // Chain and segment geometry
    std::vector<int> sigma_term_component;
    std::vector<std::string> sigma_term_amplitude_identity;
    std::vector<double> sigma_term_exponent;
    std::vector<double> molar_mass_kg_per_mol;

    // Pair corrections, row-major over component pairs
    std::vector<double> k_ij_reference_temperature_k;

    // Association sites; pair arrays are row-major over sites
    std::vector<std::string> site_ids;  // "component_id/site_id" per site, or empty; names sites in messages
    std::vector<int> site_component;
    std::vector<int> site_multiplicity;
    std::vector<int> association_active;  // 0 inactive, 1 ordinary, 2 Wolbach--Sandler size factor, 3 geometric-mean strength, 4 ion pair
    // Pathway blocks (pathway_weighted_association_helmholtz): per site 0 unweighted, 1 weight w, 2 weight 1 - w;
    // per site 1 for the symmetric_reactive_site_correction. Each empty unless declared.
    std::vector<int> site_pathway;
    std::vector<int> site_correction;
    std::array<int, 2> pathway_loading{-1, -1};  // components of the loading n_a / n_b in the pathway weight

    // Temperature laws q(T) = sum_p a_p (T - T_r)^p + s (1/T - 1/T_r): a reference per law; per coefficient
    // its law, power p (-1 for s) and source identity; per owned slot (target, row-major slot with the
    // smaller index first, law). Empty unless declared.
    std::vector<double> temperature_law_reference_k;
    std::vector<int> temperature_law_term_law;
    std::vector<int> temperature_law_term_power;
    std::vector<std::string> temperature_law_coefficient_identity;
    std::vector<std::array<int, 3>> temperature_law_slot;
    std::vector<AssociationThermalRule> association_thermal_rule;

    // Electrolyte
    std::vector<int> charge_number;
    std::vector<int> molecular_ion;  // 1: an ion keeping the neutral short-range terms (#641); empty means none
    std::vector<double> solvation_factor;
    std::vector<int> born_solvation_membership;  // ions and declared solvents; empty means all components
    std::vector<IonMixing> cation_mixing;
    double born_c_shell = 0.0;
    core::Declared<ElectrolyteForm> electrolyte_form;
    core::Declared<IonicDispersion> ionic_dispersion;

    BornWorkForm born_work_form = BornWorkForm::Legacy;
    double born_shell_dielectric_fraction = 0;
    std::vector<double> born_shell_loading_volume, born_shell_thickness; // m³/mol, dimensionless
    LocalFieldReduction local_field_reduction = LocalFieldReduction::PartialDensity;
    std::vector<OrientationLaw> local_field_orientation_law;
    std::vector<std::size_t> local_field_order; // stable component ID order
    std::vector<double> local_field_dipole, local_field_polarizability, local_field_reducing_volume; // SI
    std::vector<double> local_field_b, local_field_d, local_field_e, local_field_reference_temperature;
    std::vector<double> local_field_cross_even, local_field_cross_odd, local_field_suppression_volume;

    // Permittivity
    core::Declared<PermittivityForm> permittivity_form;
    std::vector<int> permittivity_solvent;
    bool permittivity_solvent_normalized = false;
    std::vector<double> solvent_molar_volume_m3_per_mol;
    std::vector<double> ion_solvent_suppression_coefficient;  // symmetric component-pair slots
    std::vector<double> relative_permittivity;
    std::vector<int> permittivity_term_component;
    std::vector<std::string> permittivity_term_coefficient_identity;
    std::vector<int> permittivity_term_power;
    std::vector<double> permittivity_reference_temperature_k;
    std::vector<double> dipole_scaling_debye2;
    std::vector<double> polarizability_scaling_angstrom3;
    std::vector<double> correlation_integral_parameter;

    // Legacy packets declare their single family through the moment arrays.
    core::Declared<PolarFamily> polar_family;
    DipoleChainPolicy dipole_chain_policy = DipoleChainPolicy::CapMixedAtTwo;
    std::vector<int> k_ij_qq_declared, k_ij_mu_q_declared;  // reciprocal component-pair masks
    std::vector<double> dipole_count;
    std::vector<double> quadrupole_count;
    AssociationVolumeScale association_volume_scale = AssociationVolumeScale::SigmaCubed;

    bool local_mixing() const {
        for (const auto& record : cation_mixing) if (record.form == ElectrostaticMixing::Local) return true;
        return false;
    }

    std::vector<int> form_identity() const {
        const auto selector = [](const auto& form) { return form.declared() ? static_cast<int>(form.require("form")) : 0; };
        std::vector<int> result = {static_cast<int>(ideal_gas), selector(electrolyte_form),
            selector(ionic_dispersion), selector(permittivity_form)};
        for (const auto& record : cation_mixing) {
            result.insert(result.end(), record.participants.begin(), record.participants.end());
            if (record.kernel != IonMixingKernel::Legacy) {
                result.insert(result.end(), {-9, int(record.kernel), int(record.contact), int(record.counter_ions.size())});
                result.insert(result.end(), record.counter_ions.begin(), record.counter_ions.end());
                for (double scale : {record.reference_density_kg_per_m3, record.reference_packing_fraction}) {
                    std::uint64_t bits;
                    static_assert(sizeof(bits) == sizeof(scale));
                    std::memcpy(&bits, &scale, sizeof(bits));
                    for (int shift = 0; shift < 64; shift += 16) result.push_back(int((bits >> shift) & 0xffff));
                }
            }
            if (record.form != ElectrostaticMixing::LegacyCations) {
                result.insert(result.end(), {-3, static_cast<int>(record.form), record.reference_solvent, record.slope_law,
                                             static_cast<int>(record.additional_solvents.size())});
                result.insert(result.end(), record.additional_solvents.begin(), record.additional_solvents.end());
            }
        }
        if (local_field_permittivity(permittivity_form)) {
            result.insert(result.end(), {-8, int(local_field_reduction), int(born_work_form)});
            for (auto law : local_field_orientation_law) result.push_back(int(law));
        }
        if (solvent_weighted_permittivity(permittivity_form)) {
            result.push_back(permittivity_solvent_normalized);
            result.insert(result.end(), permittivity_solvent.begin(), permittivity_solvent.end());
        }
        if (!born_solvation_membership.empty()) {
            result.push_back(-1);
            result.insert(result.end(), born_solvation_membership.begin(), born_solvation_membership.end());
        }
        if (charge_graph) {
            const auto append = [&](double value) {
                std::array<int, sizeof(double) / sizeof(int)> words;
                std::memcpy(words.data(), &value, sizeof(value));
                result.insert(result.end(), words.begin(), words.end());
            };
            result.insert(result.end(), {-11, int(charge_graph->energy), int(charge_graph->chains.size())});
            for (const auto& chain : charge_graph->chains) {
                result.insert(result.end(), {int(chain.component), int(chain.centers.size())});
                append(chain.denominator);
                for (const auto& center : chain.centers) {
                    result.push_back(int(center.row));
                    append(center.numerator);
                    append(center.gaussian_width.value_or(0));
                }
                for (const auto& link : chain.links) {
                    append(link.length);
                    append(link.charged_bond ? link.charged_bond->count : 0);
                }
            }
        }
        if (groups) {
            result.insert(result.end(), {-10, int(groups->rows.size()), int(groups->bonds.size())});
            for (const auto& row : groups->rows) result.push_back(int(row.component));
            for (const auto& bond : groups->bonds) result.insert(result.end(), {int(bond.first), int(bond.second)});
            result.insert(result.end(), groups->site_rows.begin(), groups->site_rows.end());
        }
        // A distinct tag for diameter-cubed preserves existing optimizer identities.
        if (association_volume_scale == AssociationVolumeScale::DiameterCubed) result.push_back(-2);
        if (polar_family.is(PolarFamily::DipoleQuadrupole)) result.push_back(-4);  // DD + QQ + FeOs DQ35
        if (dipole_chain_policy == DipoleChainPolicy::RequireAtMostTwo) result.push_back(-5);
        if (!k_ij_qq_declared.empty() || !k_ij_mu_q_declared.empty()) {
            result.push_back(-6);
            result.insert(result.end(), k_ij_qq_declared.begin(), k_ij_qq_declared.end());
            result.push_back(-7);
            result.insert(result.end(), k_ij_mu_q_declared.begin(), k_ij_mu_q_declared.end());
        }
        return result;
    }

};

// Active parameter families; topology and source conventions remain fixed.
// Scalar is supplied by the consuming layer; Core's scalar dispatch (core/scalar.hpp) names CppAD.
template <class Scalar>
struct ParameterRecord final : FixedParameters {
    Scalar ionic_region_relative_permittivity = Scalar(0.0);
    Scalar born_c_dielectric = Scalar(0.0);
    std::vector<Scalar> packing_diameter_angstrom;
    std::vector<Scalar> debye_huckel_diameter_angstrom;
    std::vector<Scalar> msa_diameter_angstrom;  // empty unless declared for every ion
    std::vector<Scalar> born_diameter_angstrom;
    std::vector<Scalar> ion_suppression_coefficient;
    std::vector<Scalar> segment_count;
    std::vector<Scalar> sigma_constant;
    std::vector<Scalar> sigma_term_amplitude;
    std::vector<Scalar> permittivity_term_coefficient;
    std::vector<Scalar> dipole_moment_debye;
    std::vector<Scalar> quadrupole_moment_debye_angstrom;
    std::vector<Scalar> dispersion_energy_over_k;
    std::vector<Scalar> k_ij;
    std::vector<Scalar> k_ij_qq, k_ij_mu_q;
    std::vector<Scalar> k_ij_reciprocal_temperature_slope;
    std::vector<Scalar> l_ij;
    std::vector<Scalar> association_energy_over_k;
    std::vector<Scalar> association_volume;
    std::vector<Scalar> contact_distance_angstrom;  // site-pair slots, empty without ion pairs
    std::vector<Scalar> dielectric_volume_m3_per_mol;
    std::vector<Scalar> dielectric_temperature_k;
    std::vector<Scalar> temperature_law_coefficient;
    std::vector<Scalar> cation_pair_mixing;
    std::vector<Scalar> cation_triple_mixing;
    std::vector<Scalar> pathway_weight;  // b_0, b_alpha, b_T of pathway_weight; empty unless declared

    std::size_t component_count() const { return ideal_gas ? molar_mass_kg_per_mol.size() : segment_count.size(); }
    std::size_t site_count() const { return site_component.size(); }
};

using Parameters = ParameterRecord<double>;

}  // namespace epcsaft
