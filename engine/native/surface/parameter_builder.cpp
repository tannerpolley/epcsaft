#include "surface/parameter_builder.hpp"

#include "core/trace.hpp"
#include "core/numerical_policy.hpp"
#include "properties/helmholtz_model.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <map>
#include <optional>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>

namespace epcsaft {
namespace {

using Index = std::vector<std::size_t>;

[[noreturn]] void reject(const std::string& message) {
    throw std::invalid_argument(message);
}

std::string where(const ParameterEntry& entry) {
    return entry.identity.empty() ? entry.field : entry.identity;
}

using Family = detail::ParameterFamily;
enum class Kind { Component, Pair, Site, Scalar, Cation, Term, Correction };
enum class Admission { Always, Born, DielectricLaw, Suppression, VolumeWeighted, DensityTemperature,
    Dipolar, Dipole, Quadrupole };

// Document fields stored one value per component, component pair or site pair, and the fitted families.
struct Field final {
    const char* name;
    Kind kind;
    const char* unit;
    std::vector<double> Parameters::* values;
    std::optional<Family> family;
    Admission admission = Admission::Always;
    double Parameters::* scalar = nullptr;
    int law_target = -1;
    int power_index = 0;  // zero: constant, negative: reciprocal, positive: index carrying the power


    int power(const ParameterEntry& entry) const {
        return power_index > 0 ? static_cast<int>(entry.index[power_index]) : power_index;
    }
    bool reciprocal() const { return kind == Kind::Pair || kind == Kind::Site || kind == Kind::Correction; }
    bool nonnegative() const { return admission == Admission::Dipole || admission == Admission::Quadrupole; }
};
constexpr Field FIELDS[] = {
    {"molar_mass", Kind::Component, "molar mass", &Parameters::molar_mass_kg_per_mol, std::nullopt},
    {"segment_count", Kind::Component, "dimensionless", &Parameters::segment_count, Family::SegmentCount},
    {"sigma_constant", Kind::Component, "length", &Parameters::sigma_constant, Family::SigmaConstant},
    {"dispersion_energy_over_k", Kind::Component, "kelvin", &Parameters::dispersion_energy_over_k, Family::DispersionEnergyOverK},
    {"solvation_factor", Kind::Component, "dimensionless", &Parameters::solvation_factor, std::nullopt, Admission::Born},
    {"relative_permittivity", Kind::Component, "dimensionless", &Parameters::relative_permittivity, std::nullopt, Admission::DielectricLaw},
    {"solvent_molar_volume", Kind::Component, "molar volume", &Parameters::solvent_molar_volume_m3_per_mol, std::nullopt, Admission::VolumeWeighted},
    {"packing_diameter", Kind::Component, "length", &Parameters::packing_diameter_angstrom, Family::PackingDiameter},
    {"debye_huckel_diameter", Kind::Component, "length", &Parameters::debye_huckel_diameter_angstrom, Family::DebyeHuckelDiameter},
    {"born_diameter", Kind::Component, "length", &Parameters::born_diameter_angstrom, Family::BornDiameter, Admission::Born},
    {"ion_suppression_coefficient", Kind::Component, "dimensionless", &Parameters::ion_suppression_coefficient, Family::IonSuppressionCoefficient, Admission::Suppression},
    {"permittivity_reference_temperature", Kind::Component, "kelvin", &Parameters::permittivity_reference_temperature_k, std::nullopt, Admission::DielectricLaw},
    {"dielectric_volume", Kind::Component, "molar volume", &Parameters::dielectric_volume_m3_per_mol, Family::DielectricVolume, Admission::DensityTemperature},
    {"dielectric_temperature", Kind::Component, "kelvin", &Parameters::dielectric_temperature_k, Family::DielectricTemperature, Admission::DensityTemperature},
    {"dipole_scaling", Kind::Component, "debye ** 2", &Parameters::dipole_scaling_debye2, std::nullopt, Admission::Dipolar},
    {"polarizability_scaling", Kind::Component, "angstrom ** 3", &Parameters::polarizability_scaling_angstrom3, std::nullopt, Admission::Dipolar},
    {"correlation_integral_parameter", Kind::Component, "dimensionless", &Parameters::correlation_integral_parameter, std::nullopt, Admission::Dipolar},
    {"dipole_moment", Kind::Component, "debye", &Parameters::dipole_moment_debye, std::nullopt, Admission::Dipole},
    {"dipole_count", Kind::Component, "dimensionless", &Parameters::dipole_count, std::nullopt, Admission::Dipole},
    {"quadrupole_moment", Kind::Component, "debye * angstrom", &Parameters::quadrupole_moment_debye_angstrom, std::nullopt, Admission::Quadrupole},
    {"quadrupole_count", Kind::Component, "dimensionless", &Parameters::quadrupole_count, std::nullopt, Admission::Quadrupole},
    {"k_ij", Kind::Pair, "dimensionless", &Parameters::k_ij, Family::Kij, Admission::Always, nullptr, 1},
    {"l_ij", Kind::Pair, "dimensionless", &Parameters::l_ij, Family::Lij, Admission::Always, nullptr, 2},
    {"k_ij_reciprocal_temperature_slope", Kind::Pair, "kelvin", &Parameters::k_ij_reciprocal_temperature_slope, Family::KijReciprocalTemperatureSlope},
    {"k_ij_reference_temperature", Kind::Pair, "kelvin", &Parameters::k_ij_reference_temperature_k, std::nullopt},
    {"association_energy_over_k", Kind::Site, "kelvin", &Parameters::association_energy_over_k, Family::AssociationEnergyOverK, Admission::Always, nullptr, 3},
    {"association_volume", Kind::Site, "dimensionless", &Parameters::association_volume, Family::AssociationVolume, Admission::Always, nullptr, 4},
    {"born_c_dielectric", Kind::Scalar, "dimensionless", nullptr, Family::BornCDielectric, Admission::Born, &Parameters::born_c_dielectric},
    {"ionic_region_relative_permittivity", Kind::Scalar, "dimensionless", nullptr, Family::IonicRegionRelativePermittivity, Admission::Born, &Parameters::ionic_region_relative_permittivity},
    {"cation_pair_mixing", Kind::Cation, "kilogram / mole", &Parameters::cation_pair_mixing, Family::CationPairMixing},
    {"cation_triple_mixing", Kind::Cation, "kilogram ** 2 / mole ** 2", &Parameters::cation_triple_mixing, Family::CationTripleMixing},
    {"temperature_law_coefficient", Kind::Term, nullptr, nullptr, Family::TemperatureLawCoefficient, Admission::Always, nullptr, -1, 1},
    {"temperature_law_reciprocal_slope", Kind::Term, nullptr, nullptr, Family::TemperatureLawCoefficient, Admission::Always, nullptr, -1, -1},
    {"association_volume_correction", Kind::Correction, nullptr, nullptr, Family::TemperatureLawCoefficient, Admission::Always, nullptr, 5},
    {"k_ij_complement", Kind::Pair, nullptr, nullptr, std::nullopt, Admission::Always, nullptr, static_cast<int>(TemperatureLaw::KijComplement)},
    {"no_cross_association", Kind::Pair, "dimensionless", nullptr, std::nullopt},
    {"born_c_shell", Kind::Scalar, "dimensionless", nullptr, std::nullopt, Admission::Born, &Parameters::born_c_shell},
    {"born_solvent", Kind::Component, "dimensionless", nullptr, std::nullopt, Admission::Born},
    {"permittivity_term_coefficient", Kind::Term, nullptr, nullptr, std::nullopt, Admission::DielectricLaw, nullptr, -1, 2},
    {"permittivity_reciprocal_temperature_coefficient", Kind::Term, nullptr, nullptr, std::nullopt, Admission::DielectricLaw, nullptr, -1, -1},
};


const Field* find_field(const std::string& name) {
    const auto found = std::find_if(std::begin(FIELDS), std::end(FIELDS), [&](const Field& field) { return name == field.name; });
    return found == std::end(FIELDS) ? nullptr : &*found;
}

Index canonical_index(const ParameterEntry& entry, const Field* field) {
    Index result = entry.index;
    if (!field) return result;
    if (field->kind == Kind::Cation && result.size() == 4 && result[1] > result[2])
        std::swap(result[1], result[2]);
    if (field->reciprocal() && result.size() == 2 && result[0] > result[1])
        std::swap(result[0], result[1]);
    return result;
}

double unit_factor(const ParameterEntry& entry, const std::string& expected) {
    struct Unit { const char* quantity; const char* unit; double factor = 1.0; };
    constexpr Unit units[] = {
        {"molar mass", "kilogram / mole"},
        {"molar mass", "kg / mol"},
        {"molar mass", "gram / mole", 1.0e-3},
        {"molar volume", "liter / mole", 1.0e-3},
        {"length", "angstrom"},
        {"charge", "elementary-charge"},
        {"reciprocal temperature", "1 / kelvin"},
    };
    for (const auto& unit : units)
        if (expected == unit.quantity && entry.unit == unit.unit) return unit.factor;
    constexpr std::string_view literal[] = {"dimensionless", "kelvin", "pascal", "debye", "debye ** 2",
        "debye * angstrom", "angstrom ** 3", "kilogram / mole", "kilogram ** 2 / mole ** 2"};
    if (entry.unit == expected && std::find(std::begin(literal), std::end(literal), expected) != std::end(literal)) return 1.0;
    reject("unit " + entry.unit + " for " + where(entry) + ": expected " + expected);
}

// The unit kelvin ** exponent, in the closed vocabulary dimensionless, kelvin ** n and 1 / kelvin ** n.
double unit_factor(const ParameterEntry& entry, int exponent) {
    const int magnitude = std::abs(exponent);
    const std::string kelvin = magnitude == 1 ? "kelvin" : "kelvin ** " + std::to_string(magnitude);
    const std::string expected = exponent == 0 ? "dimensionless" : exponent > 0 ? kelvin : "1 / " + kelvin;
    if (entry.unit != expected) {
        reject("unit " + entry.unit + " for " + where(entry) + ": expected " + expected);
    }
    return 1.0;
}

void require_index(const ParameterEntry& entry, std::size_t size, const char* kind) {
    if (entry.index.size() != size) {
        reject("invalid index for " + where(entry) + ": expected " + kind);
    }
}

std::size_t component_index(const ParameterEntry& entry, std::size_t components) {
    require_index(entry, 1, "component index");
    if (entry.index[0] >= components) reject("component index out of range for " + where(entry));
    return entry.index[0];
}

std::pair<std::size_t, std::size_t> pair_index(
    const ParameterEntry& entry,
    std::size_t components
) {
    require_index(entry, 2, "pair index");
    if (entry.index[0] >= components || entry.index[1] >= components
        || entry.index[0] == entry.index[1]) {
        reject("invalid component pair for " + where(entry));
    }
    return {entry.index[0], entry.index[1]};
}

std::pair<std::size_t, std::size_t> site_index(
    const ParameterEntry& entry,
    std::size_t sites
) {
    require_index(entry, 2, "site index");
    if (entry.index[0] >= sites || entry.index[1] >= sites) {
        reject("site index out of range for " + where(entry));
    }
    return {entry.index[0], entry.index[1]};
}

struct Rule final {
    std::string identity;
    std::array<std::size_t, 6> index{};
};

struct FieldSlots {
    std::size_t direct;
    std::size_t reverse;
};

FieldSlots ordinary_slots(const Field& field, const ParameterEntry& entry, std::size_t components, std::size_t sites) {
    if (field.kind == Kind::Component) {
        const auto i = component_index(entry, components);
        return {i, i};
    }
    const bool site = field.kind == Kind::Site;
    const auto [i, j] = site ? site_index(entry, sites) : pair_index(entry, components);
    const auto width = site ? sites : components;
    return {i * width + j, j * width + i};
}

std::size_t canonical_slot(std::size_t a, std::size_t b, std::size_t size) {
    return std::min(a, b) * size + std::max(a, b);
}

std::optional<std::size_t> fitted_slot(const Field& field, const ParameterEntry& entry, const Parameters& base) {
    switch (field.kind) {
    case Kind::Scalar:
        return 0;
    case Kind::Cation: {
        const auto index = canonical_index(entry, &field);
        const auto found = std::find_if(base.cation_mixing.begin(), base.cation_mixing.end(), [&](const auto& r) {
            return r[1] == int(index[1]) && r[2] == int(index[2]);
        });
        if (found == base.cation_mixing.end()) return {};
        return found - base.cation_mixing.begin();
    }
    case Kind::Correction:
    case Kind::Term: {
        const auto& identities = base.temperature_law_coefficient_identity;
        const auto found = std::find(identities.begin(), identities.end(), entry.identity);
        if (found == identities.end()) return {};
        return found - identities.begin();
    }
    case Kind::Component:
        if (field.admission == Admission::Suppression && entry.index.empty()) {
            const auto charged = std::find_if(base.charge_number.begin(), base.charge_number.end(), [](int z) { return z != 0; });
            if (charged == base.charge_number.end()) return {};
            return charged - base.charge_number.begin();
        }
        [[fallthrough]];
    case Kind::Pair:
    case Kind::Site:
        return ordinary_slots(field, entry, base.component_count(), base.site_count()).direct;
    }
    return {};
}

template <typename Form, std::size_t N>
std::optional<Form> choice(const std::string& name, const char* kind, const std::pair<const char*, Form> (&forms)[N]) {
    if (name == "none") return {};
    for (const auto& [label, form] : forms)
        if (name == label) return form;
    reject(std::string("unknown ") + kind + " choice " + name);
}

}  // namespace

Parameters build_parameters(const ParameterDocument& document) {
    core::Scope scope("build_parameters");
    const std::size_t components = document.component_ids.size();
    const std::size_t sites = document.site_component.size();
    if (document.site_multiplicity.size() != sites || (!document.site_ids.empty() && document.site_ids.size() != sites))
        reject("site structural lists have different sizes");
    if (document.base_choice == "ideal-gas") {
        if (sites || !document.ionic_dispersion_choice.empty() || document.association_choice != "none" || document.electrolyte_choice != "none"
            || document.permittivity_choice != "none" || (!document.polar_choice.empty() && document.polar_choice != "none"))
            reject("ideal-gas has unconsumed residual families or sites");
        Parameters ideal;
        ideal.ideal_gas = true;
        ideal.molar_mass_kg_per_mol.assign(components, 0.0);
        ideal.charge_number.assign(components, 0);
        std::set<std::pair<std::string, Index>> seen;
        for (const auto& entry : document.entries) {
            if (!seen.emplace(entry.field, entry.index).second) reject("repeated " + where(entry));
            if (entry.field != "molar_mass" && entry.field != "charge_number") reject("ideal-gas unconsumed " + where(entry));
            const auto i = component_index(entry, components);
            if (entry.field == "charge_number") {
                if (entry.magnitude != 0.0 || unit_factor(entry, "dimensionless") != 1.0) reject("ideal-gas requires neutral species");
            } else ideal.molar_mass_kg_per_mol[i] = entry.magnitude * unit_factor(entry, "molar mass");
        }
        return ideal;
    }
    if (document.base_choice != "pc-saft") reject("unknown base choice " + document.base_choice);
    if (document.association_choice == "none") {
        if (sites != 0) reject("association none has unconsumed site topology");
    } else if (document.association_choice != "general-site") {
        reject("unknown association choice " + document.association_choice);
    }

    Parameters result;
    result.charge_number.assign(components, 0);
    result.molecular_ion.assign(components, 0);
    result.site_ids = document.site_ids;
    result.site_component = document.site_component;
    result.site_multiplicity = document.site_multiplicity;
    result.association_active.assign(sites * sites, 0);

    constexpr std::pair<const char*, ElectrolyteForm> electrolytes[] = {
        {"fully-dissociated-debye-huckel", ElectrolyteForm::DebyeHuckel},
        {"born", ElectrolyteForm::DebyeHuckelBorn},
        {"msa", ElectrolyteForm::Msa},
        {"msa-born", ElectrolyteForm::MsaBorn},
    };
    if (const auto form = choice(document.electrolyte_choice, "electrolyte", electrolytes)) result.electrolyte_form = *form;
    if (document.electrolyte_choice == "none") {
        if (!document.ionic_dispersion_choice.empty()) reject("unconsumed model/electrolyte/ionic_dispersion");
    } else if (document.ionic_dispersion_choice == "all-ion-pairs") {
        result.ionic_dispersion = IonicDispersion::AllIonPairs;
    } else if (document.ionic_dispersion_choice == "exclude-same-sign-ion-pairs") {
        result.ionic_dispersion = IonicDispersion::ExcludeSameSign;
    } else if (document.ionic_dispersion_choice.empty()) {
        reject("missing model/electrolyte/ionic_dispersion");
    } else reject("unknown ionic_dispersion choice " + document.ionic_dispersion_choice);

    constexpr std::pair<const char*, PermittivityForm> permittivities[] = {
        {"solvent-only", PermittivityForm::IonSuppression},
        {"ion-fraction-suppression", PermittivityForm::IonSuppression},
        {"ion-specific-suppression", PermittivityForm::IonSuppression},
        {"solvent-mole-weighting", PermittivityForm::SolventMoleWeighting},
        {"solvent-volume-weighting", PermittivityForm::SolventVolumeWeighting},
        {"full-species-mole-weighting", PermittivityForm::FullSpeciesMoleWeighting},
        {"component-permittivity-mixing", PermittivityForm::ComponentMixing},
        {"solvent-density-temperature", PermittivityForm::DensityTemperature},
        {"solvent-density-temperature-arithmetic", PermittivityForm::DensityTemperatureArithmetic},
        {"solvent-density-temperature-ion-specific-suppression", PermittivityForm::DensityTemperatureIonSuppression},
        {"solvent-density-temperature-ion-specific-susceptibility-suppression", PermittivityForm::DensityTemperatureSusceptibilitySuppression},
        {"dipolar-perturbation", PermittivityForm::DipolarPerturbation},
    };
    if (const auto form = choice(document.permittivity_choice, "permittivity", permittivities)) result.permittivity_form = *form;
    if (solvent_weighted_permittivity(result.permittivity_form)) result.permittivity_solvent.assign(components, 0);
    result.permittivity_solvent_normalized = result.permittivity_form.is(PermittivityForm::SolventVolumeWeighting);

    // The polar family is optional (ADRs 0011, 0014): absent or none adds no term.
    const bool polar = document.polar_choice == "dipole-dipole";
    const bool quadrupolar = document.polar_choice == "quadrupole-quadrupole";
    if (!polar && !quadrupolar && !document.polar_choice.empty() && document.polar_choice != "none") reject("unknown polar choice " + document.polar_choice);
    const bool density_temperature = density_temperature_permittivity(result.permittivity_form);
    const bool quotient = density_temperature_ion_suppression(result.permittivity_form);
    const bool dipolar = document.permittivity_choice == "dipolar-perturbation";
    const bool volume_weighted = result.permittivity_form.is(PermittivityForm::SolventVolumeWeighting);
    const bool born = born_charging(result.electrolyte_form);
    const bool bulk_suppression = document.permittivity_choice == "ion-fraction-suppression";
    const bool ion_suppression = document.permittivity_choice == "ion-specific-suppression";
    for (const auto& field : FIELDS) {
        if (!field.values || field.kind == Kind::Cation || (field.admission == Admission::Dipole && !polar)
            || (field.admission == Admission::Quadrupole && !quadrupolar)
            || (field.admission == Admission::VolumeWeighted && !volume_weighted)) continue;
        const auto count = field.kind == Kind::Component ? components : field.kind == Kind::Pair ? components * components : sites * sites;
        (result.*field.values).assign(count, 0.0);
    }

    std::map<std::pair<std::string, Index>, std::string> seen;  // (field, canonical index) -> where(entry)
    const auto declared_field = [&](const char* field, const Index& index = {}) { return seen.count({field, index}) != 0; };
    std::set<std::string> mixing_identities;
    const auto& names = document.component_ids;
    std::map<std::pair<std::string, std::string>, std::size_t> mixing_slots;
    for (const auto& e : document.entries) if (e.field == "cation_pair_mixing" || e.field == "cation_triple_mixing") {
        require_index(e, 4, "cation mixing indices");
        mixing_slots.emplace(std::minmax(names.at(e.index[1]), names.at(e.index[2])), 0);
    }
    for (auto& item : mixing_slots) item.second = result.cation_mixing.size(), result.cation_mixing.push_back({-1,-1,-1,-1});
    result.cation_pair_mixing.resize(mixing_slots.size(), std::numeric_limits<double>::quiet_NaN());
    result.cation_triple_mixing.resize(mixing_slots.size(), std::numeric_limits<double>::quiet_NaN());
    double ion_fraction_suppression = 0.0;
    std::vector<Rule> rules;
    std::set<std::pair<std::size_t, std::size_t>> no_cross;
    std::map<std::size_t, std::size_t> sigma_term_components;
    std::map<std::size_t, std::size_t> permittivity_term_components;
    std::map<std::size_t, std::pair<std::string, double>> laws;  // quantity, reference (0: constant correction)
    std::set<std::pair<int, std::size_t>> law_slots;   // (target, canonical slot)
    std::map<std::size_t, std::size_t> corrections;   // canonical rule edge -> law
    for (const auto& entry : document.entries) {
        const Field* field = find_field(entry.field);
        if (field) {
            bool consumed = true;
            switch (field->admission) {
            case Admission::Always: break;
            case Admission::Born: consumed = born; break;
            case Admission::DielectricLaw: consumed = !dipolar && !density_temperature; break;
            case Admission::Suppression:
                consumed = bulk_suppression || (quotient ? !entry.index.empty() : ion_suppression);
                break;
            case Admission::VolumeWeighted: consumed = volume_weighted; break;
            case Admission::DensityTemperature: consumed = density_temperature; break;
            case Admission::Dipolar: consumed = dipolar; break;
            case Admission::Dipole: consumed = polar; break;
            case Admission::Quadrupole: consumed = quadrupolar; break;
            }
            if (!consumed) reject("unconsumed " + where(entry));
        }
        // A law [law, a, b] or volume correction owns its quantity's (a, b) value: one of value or law.
        const std::string suffix = "_temperature_law";
        const bool law = entry.field.size() > suffix.size() && entry.field.substr(entry.field.size() - suffix.size()) == suffix;
        const bool correction = law || entry.field == "association_volume_correction";
        ParameterEntry owned = entry;
        if (correction) {
            require_index(entry, 3, "temperature law index");
            owned.field = law ? entry.field.substr(0, entry.field.size() - suffix.size()) : entry.field;
            owned.index = {entry.index[1], entry.index[2]};
        }
        if (!seen.emplace(std::pair{owned.field, canonical_index(owned, correction ? find_field(owned.field) : field)}, where(entry)).second) reject("duplicate " + where(entry));
        if (field && field->kind == Kind::Cation) {
            require_index(entry, 4, "solvent/cation/cation/anion indices");
            std::array<int, 4> topology{};
            const auto indices = canonical_index(entry, field);
            for (std::size_t r = 0; r < 4; ++r) {
                if (indices[r] >= components) reject("cation mixing index for " + where(entry));
                topology[r] = static_cast<int>(indices[r]);
            }
            const auto slot = mixing_slots.at(std::minmax(names[indices[1]], names[indices[2]]));
            if (result.cation_mixing[slot][0] < 0) result.cation_mixing[slot] = topology;
            if (entry.identity.empty() || !mixing_identities.insert(entry.identity).second) reject("cation mixing identity");
            if (result.cation_mixing[slot] != topology) reject("conflicting cation mixing topology");
            (result.*field->values)[slot] = entry.magnitude * unit_factor(entry, field->unit);
        } else if (field && field->values && !(field->admission == Admission::Suppression && entry.index.empty())) {
            const auto [direct, reverse] = ordinary_slots(*field, entry, components, sites);
            const double factor = unit_factor(entry, field->unit);
            if (field->nonnegative() && (!std::isfinite(entry.magnitude) || entry.magnitude < 0.0))
                reject("negative or nonfinite " + where(entry));
            auto& values = result.*field->values;
            values[direct] = values[reverse] = entry.magnitude * factor;
            if (field->kind == Kind::Site) result.association_active[direct] = result.association_active[reverse] = 1;
        } else if (field && (field->scalar || field->admission == Admission::Suppression)) {
            require_index(entry, 0, "scalar index");
            (field->scalar ? result.*field->scalar : ion_fraction_suppression) = entry.magnitude * unit_factor(entry, field->unit);
        } else if (entry.field == "charge_number") {
            const double factor = unit_factor(entry, "charge");
            const auto i = component_index(entry, components);
            if (!std::isfinite(entry.magnitude) || std::trunc(entry.magnitude) != entry.magnitude) {
                reject("charge " + where(entry) + " is not integral");
            }
            result.charge_number[i] = static_cast<int>(entry.magnitude * factor);
        } else if (entry.field == "solvent_volume_reference_temperature" || entry.field == "solvent_volume_reference_pressure") {
            if (!volume_weighted) reject("unconsumed " + where(entry));
            require_index(entry, 0, "solvent volume reference state");
            const double value = entry.magnitude * unit_factor(entry, entry.field == "solvent_volume_reference_temperature" ? "kelvin" : "pascal");
            if (!(value > 0.0) || !std::isfinite(value)) reject("invalid " + where(entry));
        } else if (entry.field == "permittivity_solvent" || entry.field == "permittivity_normalization") {
            if (!result.permittivity_form.is(PermittivityForm::SolventMoleWeighting)) reject("unconsumed " + where(entry));
            const double value = entry.magnitude * unit_factor(entry, "dimensionless");
            if (entry.field == "permittivity_solvent") {
                const auto i = component_index(entry, components);
                if (value != 1.0) reject("invalid permittivity solvent membership");
                result.permittivity_solvent[i] = 1;
            } else {
                require_index(entry, 0, "permittivity normalization");
                if (value != 0.0 && value != 1.0) reject("invalid permittivity normalization");
                result.permittivity_solvent_normalized = value == 1.0;
            }
        } else if (entry.field == "born_solvent") {
            const auto i = component_index(entry, components);
            const double value = entry.magnitude * unit_factor(entry, "dimensionless");
            if (value != 0.0 && value != 1.0) reject("invalid " + where(entry));
            result.born_solvation_membership.resize(components, 0);
            result.born_solvation_membership[i] = static_cast<int>(value);
        } else if (entry.field == "charged_molecule_ion") {
            const auto i = component_index(entry, components);
            if (entry.magnitude * unit_factor(entry, "dimensionless") != 1.0) reject("charged_molecule_ion is not 1: " + where(entry));
            result.molecular_ion[i] = 1;
        } else if (entry.field == "sigma_term_amplitude" || entry.field == "sigma_term_exponent") {
            require_index(entry, 2, "sigma term index");
            if (entry.index[0] >= sigma_term_components.size() + 1 || entry.index[1] >= components) {
                reject("sigma term index out of range for " + where(entry));
            }
            sigma_term_components[entry.index[0]] = entry.index[1];  // units are converted in the term pass below
        } else if (field && field->kind == Kind::Term && !field->family) {
            const bool reciprocal = field->power_index < 0;
            require_index(entry, reciprocal ? 2 : 3, "permittivity term index");
            if (entry.index[0] >= permittivity_term_components.size() + 1 || entry.index[1] >= components) {
                reject("permittivity term index out of range for " + where(entry));
            }
            if (!reciprocal && entry.index[2] > static_cast<std::size_t>(std::numeric_limits<int>::max()))
                reject("permittivity polynomial power out of range for " + where(entry));
            if (!permittivity_term_components.emplace(entry.index[0], entry.index[1]).second)
                reject("duplicate permittivity term index for " + where(entry));
        } else if (entry.field == "association_combining_rule") {
            if (entry.identity != "arithmetic-energy-geometric-volume" && entry.identity != "wolbach-sandler") reject("unknown association rule " + entry.identity);
            require_index(entry, 6, "combining rule index");
            for (const auto index : entry.index) if (index >= sites) reject("site index out of range for " + where(entry));
            rules.push_back({entry.identity, {entry.index[0], entry.index[1], entry.index[2], entry.index[3], entry.index[4], entry.index[5]}});
        } else if (correction) {
            const auto* quantity = find_field(owned.field);
            if (!quantity || quantity->law_target < 0) reject("unknown temperature law target " + owned.field);
            const int target = quantity->law_target;
            const bool site = target > 2;
            const auto [a, b] = site ? site_index(owned, sites) : pair_index(owned, components);
            const std::pair declared{owned.field, law ? entry.magnitude * unit_factor(entry, "kelvin") : 0.0};
            if (law && !(std::isfinite(declared.second) && declared.second > 0.0)) reject("invalid reference temperature for " + where(entry));
            if (laws.emplace(entry.index[0], declared).first->second != declared) reject("conflicting temperature law " + where(entry));
            const auto slot = canonical_slot(a, b, site ? sites : components);
            if (target == 5) {
                corrections[slot] = entry.index[0];
            } else {
                law_slots.insert({target, slot});
                result.temperature_law_slot.push_back({target, static_cast<int>(slot), static_cast<int>(entry.index[0])});
                if (site) result.association_active[a * sites + b] = result.association_active[b * sites + a] = 1;
            }
        } else if (entry.field == "pathway_weight") {
            require_index(entry, 1, "pathway weight term");
            if (entry.index[0] > 2) reject("pathway weight term out of range for " + where(entry));
            result.pathway_weight.resize(3, 0.0);
            result.pathway_weight[entry.index[0]] = entry.magnitude * unit_factor(entry, "dimensionless");
        } else if (entry.field == "pathway_loading") {
            const auto [i, j] = pair_index(entry, components);
            if (result.pathway_loading[0] >= 0 || entry.magnitude * unit_factor(entry, "dimensionless") != 0.0) reject("repeated or nonzero " + where(entry));
            result.pathway_loading = {static_cast<int>(i), static_cast<int>(j)};
        } else if (entry.field == "site_pathway" || entry.field == "site_correction") {
            require_index(entry, 1, "site index");
            if (entry.index[0] >= sites) reject("site index out of range for " + where(entry));
            const double value = entry.magnitude * unit_factor(entry, "dimensionless");
            const bool pathway = entry.field == "site_pathway";
            if (value != std::trunc(value) || value < 1 || value > (pathway ? 2 : 1)) reject("invalid " + where(entry));  // block codes 1, 2
            auto& target = pathway ? result.site_pathway : result.site_correction;
            target.resize(sites, 0);
            target[entry.index[0]] = static_cast<int>(value);
        } else if (field && field->family == Family::TemperatureLawCoefficient) {
            // Read in the term pass below, after every law is declared.
        } else if (entry.field == "no_cross_association") {
            // A declaration marker, not an association quantity: every unlike site edge stays inactive.
            const auto [i, j] = pair_index(entry, components);
            if (unit_factor(entry, "dimensionless") * entry.magnitude != 0.0) reject("nonzero declaration " + where(entry));
            no_cross.emplace(std::min(i, j), std::max(i, j));
        } else reject("unknown parameter field " + entry.field + " for " + where(entry));
    }

    const std::size_t sigma_terms = sigma_term_components.empty() ? 0 : sigma_term_components.rbegin()->first + 1;
    result.sigma_term_component.assign(sigma_terms, 0);
    result.sigma_term_amplitude.assign(sigma_terms, 0.0);
    result.sigma_term_exponent.assign(sigma_terms, 0.0);
    const std::size_t permittivity_terms = permittivity_term_components.empty() ? 0 : permittivity_term_components.rbegin()->first + 1;
    result.permittivity_term_component.assign(permittivity_terms, 0);
    result.permittivity_term_coefficient.assign(permittivity_terms, 0.0);
    result.permittivity_term_power.assign(permittivity_terms, 0);
    std::set<std::size_t> sigma_amplitude, sigma_exponent, permittivity_coefficients, intercepts;
    std::set<std::string> coefficient_identities;
    for (const auto& entry : document.entries) {
        const auto* field = find_field(entry.field);
        if (entry.field == "sigma_term_amplitude" || entry.field == "sigma_term_exponent") {
            const auto term = entry.index[0];
            result.sigma_term_component[term] = static_cast<int>(entry.index[1]);
            const double value = entry.field == "sigma_term_amplitude"
                ? entry.magnitude * unit_factor(entry, "length")
                : entry.magnitude * unit_factor(entry, "reciprocal temperature");
            if (entry.field == "sigma_term_amplitude") {
                result.sigma_term_amplitude[term] = value; sigma_amplitude.insert(term);
            } else { result.sigma_term_exponent[term] = value; sigma_exponent.insert(term); }
        } else if (field && field->kind == Kind::Term && !field->family) {
            const auto term = entry.index[0];
            const int power = field->power(entry);
            result.permittivity_term_component[term] = static_cast<int>(entry.index[1]);
            result.permittivity_term_power[term] = power;
            result.permittivity_term_coefficient[term] = entry.magnitude * unit_factor(entry, -power);
            permittivity_coefficients.insert(term);
        } else if (field && field->family == Family::TemperatureLawCoefficient
                   && (field->kind != Kind::Correction || !intercepts.count(entry.index[0]))) {
            // Coefficient a_p has unit K^(e-p) and s unit K^(e+1), e = 1 for an energy law and 0 otherwise.
            const bool slope = field->power_index < 0;
            const bool constant = field->kind == Kind::Correction;
            require_index(entry, slope ? 1 : (constant ? 3 : 2), "temperature law term index");
            const auto found = laws.find(entry.index[0]);
            if (found == laws.end()) reject("temperature law term without its law: " + where(entry));
            if ((!slope && !constant && entry.index[1] > 3) || (found->second.second == 0.0) != constant)
                reject("invalid temperature law term " + where(entry));
            const int power = field->power(entry);
            const int energy = found->second.first == "association_energy_over_k" ? 1 : 0;
            const double value = entry.magnitude * unit_factor(entry, energy + (slope ? 1 : -power));
            if (!std::isfinite(value)) reject("nonfinite " + where(entry));
            if (!coefficient_identities.insert(entry.identity).second) reject("repeated temperature law coefficient " + where(entry));
            if (power == 0) intercepts.insert(entry.index[0]);
            result.temperature_law_term_law.push_back(static_cast<int>(entry.index[0]));
            result.temperature_law_term_power.push_back(power);
            result.temperature_law_coefficient_identity.push_back(entry.identity);
            result.temperature_law_coefficient.push_back(value);
        }
    }
    for (const auto& [number, law] : laws) {
        if (number != result.temperature_law_reference_k.size()) reject("temperature laws are not numbered consecutively");
        if (!intercepts.count(number)) reject("temperature law without its power-0 coefficient: " + law.first);
        result.temperature_law_reference_k.push_back(law.second);
    }
    if (sigma_amplitude != sigma_exponent || sigma_amplitude.size() != sigma_terms) reject("incomplete sigma term");
    if (permittivity_coefficients.size() != permittivity_terms) reject("incomplete permittivity term");

    if (!result.born_solvation_membership.empty()) {
        auto& membership = result.born_solvation_membership;
        for (std::size_t i = 0; i < components; ++i) {
            if (result.charge_number[i] == 0) continue;
            if (result.solvation_factor[i] != 1.0)
                reject("component/" + document.component_ids[i] + "/solvation_factor must equal 1 when born_solvent is declared");
            membership[i] = 1;
        }
        if (std::all_of(membership.begin(), membership.end(), [](int member) { return member == 1; }))
            membership.clear();
    }
    const bool full_species = result.permittivity_form.is(PermittivityForm::FullSpeciesMoleWeighting);
    if (solvent_weighted_permittivity(result.permittivity_form) || full_species) {
        if (volume_weighted) {
            for (const auto* field : {"solvent_volume_reference_temperature", "solvent_volume_reference_pressure"})
                if (!declared_field(field)) reject(std::string("missing ") + field);
        } else if (!full_species && !declared_field("permittivity_normalization")) reject("missing permittivity normalization");
        for (std::size_t i = 0; i < components; ++i) {
            const bool constant = declared_field("relative_permittivity", {i});
            const bool law = constant
                || std::find(result.permittivity_term_component.begin(), result.permittivity_term_component.end(), i) != result.permittivity_term_component.end();
            if (volume_weighted) result.permittivity_solvent[i] = declared_field("solvent_molar_volume", {i});
            if (full_species) {
                if (!(result.charge_number[i] == 0 ? law : constant)) reject("missing component/" + document.component_ids[i] + "/relative_permittivity");
            } else if (law != bool(result.permittivity_solvent[i])) reject("missing or unconsumed solvent dielectric law");
        }
    }
    for (std::size_t i = 0; i < components; ++i) {
        const auto path = "component/" + document.component_ids[i] + "/";
        const bool charged = result.charge_number[i] != 0;
        const auto require_field = [&](const char* field, const char* label = nullptr) {
            if (!declared_field(field, {i})) reject("missing " + path + (label ? label : field));
        };
        require_field("charge_number");
        if (!charged) require_field("molar_mass");
        require_field("segment_count");
        require_field("sigma_constant", "segment_diameter");
        require_field("dispersion_energy_over_k");
        if (born) require_field("solvation_factor");
        if (result.molecular_ion[i] && !charged) reject("unconsumed " + path + "charged_molecule_ion");
        const bool packing = declared_field("packing_diameter", {i});
        if (charged && packing == bool(result.molecular_ion[i])) reject((packing ? "unconsumed " : "missing ") + path + "packing_diameter");
        if (charged && !msa_screening(result.electrolyte_form)) require_field("debye_huckel_diameter");
        if (born && charged) require_field("born_diameter");
        for (const auto& field : FIELDS) {
            if (field.admission == Admission::DensityTemperature && density_temperature
                && declared_field(field.name, {i}) == charged)
                reject((charged ? "unconsumed " : "missing ") + path + field.name);
            if ((dipolar && field.admission == Admission::Dipolar) || (polar && field.admission == Admission::Dipole)
                || (quadrupolar && field.admission == Admission::Quadrupole))
                require_field(field.name);
        }
    }
    for (std::size_t i = 0; i < components; ++i) for (std::size_t j = i + 1; j < components; ++j) {
        const bool same_sign = result.charge_number[i] * result.charge_number[j] > 0;
        const bool k_law = law_slots.count({1, i * components + j}) != 0;
        if (k_law && result.k_ij_reference_temperature_k[i * components + j] != 0.0) reject("unconsumed k_ij slope of a temperature law pair");
        if (same_sign && result.ionic_dispersion.is(IonicDispersion::ExcludeSameSign) && !(result.molecular_ion[i] && result.molecular_ion[j])) {
            if (k_law) reject("unconsumed k_ij temperature law under exclude-same-sign-ion-pairs");
            for (const char* field : {"k_ij", "k_ij_reciprocal_temperature_slope", "k_ij_reference_temperature"}) {
                const auto found = seen.find({field, {i, j}});
                if (found != seen.end()) reject("unconsumed " + found->second + " under exclude-same-sign-ion-pairs");
            }
            continue;
        }
        if (!k_law && !seen.count({"k_ij", {i, j}})) {
            const auto& first = std::min(document.component_ids[i], document.component_ids[j]);
            const auto& second = std::max(document.component_ids[i], document.component_ids[j]);
            reject("missing pair/" + first + "/" + second + "/k_ij");
        }
        if (result.k_ij_reciprocal_temperature_slope[i * components + j] != 0.0 && result.k_ij_reference_temperature_k[i * components + j] == 0.0) reject("missing pair reference temperature/" + document.component_ids[i] + "/" + document.component_ids[j]);
    }
    if (born)
        for (const char* field : {"ionic_region_relative_permittivity", "born_c_shell", "born_c_dielectric"})
            if (!declared_field(field)) reject(std::string("missing ") + field);
    if (bulk_suppression) {
        if (!declared_field("ion_suppression_coefficient")) reject("missing model/relative_permittivity/ion_fraction_suppression_coefficient");
        for (std::size_t i = 0; i < components; ++i) result.ion_suppression_coefficient[i] = result.charge_number[i] == 0 ? 0.0 : ion_fraction_suppression;
    } else if (document.permittivity_choice == "solvent-only" || document.permittivity_choice == "none") {
        std::fill(result.ion_suppression_coefficient.begin(), result.ion_suppression_coefficient.end(), 0.0);
    } else if (quotient || ion_suppression) {
        for (std::size_t i = 0; i < components; ++i) {
            const bool present = declared_field("ion_suppression_coefficient", {i});
            if (!present && result.charge_number[i] != 0)
                reject("missing component/" + document.component_ids[i] + "/ion_suppression_coefficient");
            if (quotient && present && result.charge_number[i] == 0)
                reject("unconsumed component/" + document.component_ids[i] + "/ion_suppression_coefficient");
        }
    }
    for (const auto& rule : rules) {
        const auto output = rule.index[0] * sites + rule.index[1];
        const auto self1 = rule.index[2] * sites + rule.index[3];
        const auto self2 = rule.index[4] * sites + rule.index[5];
        if (result.association_active[self1] == 0 || result.association_active[self2] == 0) reject("combining rule self edge inactive: " + rule.identity);
        if (result.association_active[output] != 0) reject("duplicate " + rule.identity);
        const auto reverse = rule.index[1] * sites + rule.index[0];
        result.association_active[output] = result.association_active[reverse] = rule.identity == "wolbach-sandler" ? 2 : 1;
        // A declared correction or self-edge law evaluates this edge at each temperature (association_volume_correction).
        const auto first = canonical_slot(rule.index[2], rule.index[3], sites), second = canonical_slot(rule.index[4], rule.index[5], sites);
        const auto correction = corrections.find(canonical_slot(rule.index[0], rule.index[1], sites));
        if (correction != corrections.end() || law_slots.count({3, first}) || law_slots.count({4, first})
            || law_slots.count({3, second}) || law_slots.count({4, second})) {
            result.association_thermal_rule.push_back({static_cast<int>(output), static_cast<int>(reverse), static_cast<int>(first), static_cast<int>(second),
                correction == corrections.end() ? -1 : static_cast<int>(correction->second)});
            if (correction != corrections.end()) corrections.erase(correction);
            continue;
        }
        const double energy = 0.5 * (result.association_energy_over_k[self1] + result.association_energy_over_k[self2]);
        const double volume = std::sqrt(result.association_volume[self1] * result.association_volume[self2]);
        result.association_energy_over_k[output] = energy;
        result.association_energy_over_k[reverse] = energy;
        result.association_volume[output] = volume;
        result.association_volume[reverse] = volume;
    }
    if (!corrections.empty()) reject("unconsumed association_volume_correction");
    // Pathway blocks: no edge crosses blocks, and a complete weight is declared exactly when a block or k_ij_complement uses it.
    const bool complement = std::any_of(law_slots.begin(), law_slots.end(), [](const auto& slot) { return slot.first == 0; });
    const auto terms = std::count_if(document.entries.begin(), document.entries.end(), [](const auto& e) { return e.field == "pathway_weight"; });
    if (!result.site_pathway.empty() || complement || terms) {
        if (result.site_pathway.empty() || terms != 3 || result.pathway_loading[0] < 0) reject("incomplete or unconsumed pathway_weight declaration");
        for (std::size_t s = 0; s < sites; ++s)
            for (std::size_t t = 0; t < sites; ++t)
                if (result.association_active[s * sites + t] != 0 && result.site_pathway[s] != result.site_pathway[t])
                    reject("association edge crosses pathway blocks: sites " + std::to_string(s) + "/" + std::to_string(t));
    }
    // Full EOS §5: omitted cross edges stay inactive, so each site-bearing component pair declares a cross
    // edge or no_cross_association; nothing is inferred.
    std::map<std::pair<std::size_t, std::size_t>, bool> cross;  // site-bearing component pair -> any active cross edge
    for (std::size_t s = 0; s < sites; ++s) {
        for (std::size_t t = 0; t < sites; ++t) {
            const std::pair<std::size_t, std::size_t> pair(document.site_component[s], document.site_component[t]);
            if (pair.first < pair.second) cross[pair] = cross[pair] || result.association_active[s * sites + t] != 0;
        }
    }
    for (const auto& [pair, active] : cross)
        if (no_cross.count(pair) == static_cast<std::size_t>(active))
            reject((active ? "no_cross_association contradicts a cross edge: " : "missing cross association or no_cross_association: ")
                   + document.component_ids[pair.first] + "/" + document.component_ids[pair.second]);
    // Selection fixes topology (full EOS §12): an uncharged selection has no
    // ionic term, so its packet-level electrolyte choices have no consumer.
    if (std::none_of(result.charge_number.begin(), result.charge_number.end(), [](int z) { return z != 0; })) {
        result.electrolyte_form = {};
        result.ionic_dispersion = {};
        result.permittivity_form = {};
        result.permittivity_solvent.clear();
        result.permittivity_solvent_normalized = false;
    }
    return result;
}

// NASA9 coefficients in units of the source gas constant, rescaled once to the Engine's.
ThermochemistryRecord prepare_thermochemistry(ThermochemistryRecord record, double source_gas_constant) {
    core::Scope scope("prepare_thermochemistry");
    if (!std::isfinite(source_gas_constant) || source_gas_constant <= 0.0) reject("invalid source gas constant");
    const double scale = source_gas_constant / GAS_CONSTANT_J_PER_MOL_K;
    for (auto& intervals : record.component_intervals) {
        validate_ideal_intervals(intervals);  // also refuses a species without intervals
        for (auto& interval : intervals) {
            auto* nasa9 = std::get_if<IdealNASA9>(&interval.correlation.form);
            if (nasa9 == nullptr) reject("thermochemistry packet interval is not NASA9");
            for (double& coefficient : nasa9->coefficients) coefficient *= scale;
        }
    }
    return record;
}

ParameterDocument fitted_document(const ParameterDocument& start, const Parameters& fitted) {
    core::Scope scope("fitted_document");
    // A fitted PathwayWeight is not written to a document; every other family has its FIELDS row.
    const auto family_name = [](std::size_t f) {
        return std::find_if(std::begin(FIELDS), std::end(FIELDS), [&](const Field& row) { return row.family == Family(f); })->name;
    };
    const Parameters base = build_parameters(start);
    if (fitted.pathway_weight != base.pathway_weight) reject("fitted pathway_weight cannot be written to the document");
    ParameterDocument result = start;
    std::map<std::pair<std::size_t, std::size_t>, std::string> units;
    for (auto& entry : result.entries) {
        const auto* field = find_field(entry.field);
        if (!field || !field->family) continue;
        const auto slot = fitted_slot(*field, entry, base);
        if (!slot) continue;
        const auto k = *slot;
        const auto family = *field->family;
        units[{static_cast<std::size_t>(family), k}] = entry.unit;
        const auto now = detail::family_values(fitted, family), was = detail::family_values(base, family);
        if (now.second != was.second || std::memcmp(now.first + k, was.first + k, sizeof(double)) == 0) continue;
        const double scale = field->unit ? unit_factor(entry, field->unit) : 1.0;
        entry.magnitude = now.first[k] / scale;
    }
    const Parameters rebuilt = build_parameters(result);
    for (std::size_t f = 0; f < detail::PARAMETER_FAMILY_COUNT - 1; ++f) {
        const auto family = static_cast<Family>(f);
        const auto want = detail::family_values(fitted, family), got = detail::family_values(rebuilt, family);
        if (want.second != got.second) reject("fitted " + std::string(family_name(f)) + " slot count differs from the document's");
        for (std::size_t k = 0; k < want.second; ++k) {
            if (std::memcmp(want.first + k, got.first + k, sizeof(double)) == 0) continue;
            const auto unit = units.find({f, k});
            reject("fitted " + std::string(family_name(f)) + " slot " + std::to_string(k)
                + (unit == units.end() ? " has no document entry" : " does not round-trip in " + unit->second));
        }
    }
    return result;
}

DomainBounds admit_domains(const Parameters& p, std::vector<DomainBound> bounds) {
    core::Scope scope("admit_domains");
    for (auto& b : bounds) {
        if (b.quantity == DomainQuantity::Pressure && (b.unit == "bar" || b.unit == "megapascal")) {
            // Shift the shortest decimal magnitude to pascal before rounding to double.
            char decimal[std::numeric_limits<double>::max_digits10 - std::numeric_limits<double>::min_exponent10 + 8];
            const auto digits = std::to_chars(decimal, decimal + sizeof(decimal) - 2, b.bound, std::chars_format::fixed);
            std::memcpy(digits.ptr, b.unit == "bar" ? "e5" : "e6", 2);
            if (digits.ec != std::errc{} || std::from_chars(decimal, digits.ptr + 2, b.bound).ec != std::errc{})
                reject("invalid parameter domain bound or unit");
            b.unit = "pascal";
        }
    }
    for (const auto& b : bounds) {
        const bool temperature = b.quantity == DomainQuantity::Temperature;
        const bool pressure = b.quantity == DomainQuantity::Pressure;
        const bool fraction = b.quantity == DomainQuantity::IonMoleFraction;
        if (!std::isfinite(b.bound) || b.bound < 0 || b.unit != (temperature ? "kelvin" : pressure ? "pascal" : fraction ? "dimensionless" : "mole / kilogram") ||
            (!temperature && !pressure && !fraction && (b.solvent >= p.component_count() || b.solutes.empty())) ||
            std::any_of(b.solutes.begin(), b.solutes.end(), [&](auto i) { return i >= p.component_count(); }))
            reject("invalid parameter domain bound or unit");
        for (const auto& other : bounds)
            if (b.packet == other.packet && b.domain_id == other.domain_id && b.quantity == other.quantity &&
                b.solutes == other.solutes && b.limit == DomainLimit::Minimum && other.limit == DomainLimit::Maximum && b.bound > other.bound)
                reject("parameter domain minimum exceeds maximum");
    }
    const bool pressure = std::any_of(bounds.begin(), bounds.end(), [](const auto& b) { return b.quantity == DomainQuantity::Pressure; });
    return {std::move(bounds), pressure};
}

void outside_domains(std::vector<OutsideDomain>& result, const Parameters& p, const DomainBounds* bounds,
    const std::vector<double>& composition, std::optional<double> temperature, std::optional<double> pressure,
    std::size_t row, std::size_t phase, bool validate_composition) {
    const auto count = p.component_count();
    if (validate_composition && (composition.size() != count ||
        std::any_of(composition.begin(), composition.end(), [](double v) { return !std::isfinite(v) || v < 0; }) ||
        std::abs(std::accumulate(composition.begin(), composition.end(), 0.0) - 1.0) > policy::COMPOSITION_SUM_TOLERANCE.value))
        reject("outside_domains requires phase mole fractions summing to one");
    if (!bounds) return;
    static constexpr const char* variables[] = {"solute_molality", "ionic_strength", "ion_mole_fraction", "temperature", "pressure"};
    const double* x = composition.data() + phase * count;
    for (const auto& b : bounds->values) {
        std::optional<double> value;
        if (b.quantity == DomainQuantity::Temperature) value = temperature;
        else if (b.quantity == DomainQuantity::Pressure) value = pressure;
        else {
            const bool fraction = b.quantity == DomainQuantity::IonMoleFraction;
            if (!fraction && (x[b.solvent] <= 0 || std::none_of(b.solutes.begin(), b.solutes.end(), [&](auto i) { return x[i] > 0; }))) continue;
            double concentration = 0;
            if (b.quantity == DomainQuantity::SoluteMolality) concentration = x[b.solutes.front()];
            else for (std::size_t i = 0; i < count; ++i) {
                const double z = p.charge_number[i];
                if (z != 0) concentration += x[i] * (fraction ? 1.0 : 0.5 * z * z);
            }
            value = fraction ? concentration : concentration / (x[b.solvent] * p.molar_mass_kg_per_mol[b.solvent]);
        }
        const bool below = b.limit == DomainLimit::Minimum;
        if (value && (below ? *value < b.bound : *value > b.bound))
            result.push_back({b.packet, b.domain_id, variables[static_cast<std::size_t>(b.quantity)],
                below ? "below" : "above", b.unit, b.solute, *value, b.bound, row, phase});
    }
}

}  // namespace epcsaft
