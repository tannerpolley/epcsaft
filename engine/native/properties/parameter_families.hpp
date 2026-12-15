#pragma once

#include "core/parameters.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace epcsaft::detail {

enum class ParameterFamily {
    SegmentCount,
    SigmaConstant,
    DispersionEnergyOverK,
    Kij,
    Lij,
    AssociationEnergyOverK,
    AssociationVolume,
    BornDiameter, DebyeHuckelDiameter, PackingDiameter, IonSuppressionCoefficient,
    BornCDielectric, IonicRegionRelativePermittivity,
    KijReciprocalTemperatureSlope,  // b_ij in k_ij(T) = k_ij + b_ij (1/T - 1/T_ref,ij), K
    DielectricVolume, DielectricTemperature,  // Schreckenberg d_V (m3/mol) and d_T (K) of a neutral solvent
    CationPairMixing, CationTripleMixing,
    TemperatureLawCoefficient,  // a_p or s of a declared temperature law, by coefficient slot
    PathwayWeight,  // b_0, b_alpha, b_T of the declared pathway_weight
    MsaDiameter,
    DipoleMoment, QuadrupoleMoment, SigmaTermAmplitude, PermittivityTermCoefficient, ContactDistance,
    KijQQ, KijMuQ,
};
constexpr std::size_t PARAMETER_FAMILY_COUNT = static_cast<std::size_t>(ParameterFamily::KijMuQ) + 1;

inline bool moment_family(ParameterFamily family) {
    return family == ParameterFamily::DipoleMoment || family == ParameterFamily::QuadrupoleMoment;
}

// Both the document builder and direct model construction admit the same two ordinary sites.
inline void validate_bimsa(const Parameters& p) {
    if (!p.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)) return;
    const auto n = p.component_count(), s = p.site_count();
    if (!p.permittivity_form.declared() || p.msa_diameter_angstrom.size() != n)
        throw core::DeclarationError("symmetric-bimsa requires permittivity and explicit msa_diameter");
    if (p.site_multiplicity.size() != s || (!p.site_pathway.empty() && p.site_pathway.size() != s)
        || (!p.site_correction.empty() && p.site_correction.size() != s))
        throw core::DeclarationError("symmetric-bimsa invalid site arrays");
    std::size_t ions = 0, endpoints = 0, edges = 0;
    for (int z : p.charge_number) if (z) ++ions;
    for (std::size_t i = 0; i < s; ++i) {
        const auto c = p.site_component[i];
        if (!p.charge_number.at(c)) continue;
        ++endpoints;
        if ((!p.site_pathway.empty() && p.site_pathway[i]) || (!p.site_correction.empty() && p.site_correction[i]))
            throw core::DeclarationError("symmetric-bimsa requires unweighted and uncorrected ion sites");
        if (p.site_multiplicity[i] != 1) throw core::DeclarationError("symmetric-bimsa requires unit ion multiplicity");
        for (std::size_t j = 0; j < s; ++j) {
            const auto slot = i*s+j;
            if (!p.association_active.at(slot)) continue;
            const auto other = p.site_component[j];
            if (p.association_active[slot] != ASSOCIATION_ION_PAIR_EDGE ||
                static_cast<long long>(p.charge_number[c]) + p.charge_number.at(other) != 0)
                throw core::DeclarationError("symmetric-bimsa requires one opposite equal-magnitude ion pair only");
            ++edges;
            const double d = p.msa_diameter_angstrom[c];
            if (!(d > 0 && std::isfinite(d) && d == p.msa_diameter_angstrom[other]))
                throw core::DeclarationError("symmetric-bimsa requires equal positive msa_diameter");
            if (p.contact_distance_angstrom.size() != s*s || !(p.contact_distance_angstrom[slot] > 0 &&
                p.contact_distance_angstrom[slot] <= d))
                throw core::DeclarationError("symmetric-bimsa requires 0 < a <= D");
        }
    }
    if (ions != 2 || endpoints != 2 || edges != 2)
        throw core::DeclarationError("symmetric-bimsa requires two ions with one ion-pair edge");
}

inline void validate_active_support(const Parameters& parameters, ParameterFamily family,
                                    const std::vector<std::size_t>& indices) {
    if (family == ParameterFamily::MsaDiameter && parameters.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)
        && (indices.size() != 2 || indices[0] >= indices[1] || indices[1] >= parameters.component_count()
            || !parameters.charge_number[indices[0]] || !parameters.charge_number[indices[1]]))
        throw std::invalid_argument("symmetric-bimsa requires one common msa_diameter for both ions");
    if (parameters.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)
        && (family == ParameterFamily::BornDiameter || family == ParameterFamily::BornCDielectric
            || family == ParameterFamily::IonicRegionRelativePermittivity))
        throw std::invalid_argument("symmetric-bimsa does not consume Born coordinates");
    if (local_field_permittivity(parameters.permittivity_form) &&
        (family == ParameterFamily::IonSuppressionCoefficient || family == ParameterFamily::BornCDielectric ||
         family == ParameterFamily::IonicRegionRelativePermittivity || family == ParameterFamily::DielectricVolume ||
         family == ParameterFamily::DielectricTemperature || family == ParameterFamily::PermittivityTermCoefficient ||
         (family == ParameterFamily::BornDiameter && !born_charging(parameters.electrolyte_form))))
        throw std::invalid_argument("unconsumed coordinate on local-field permittivity");
    if (family == ParameterFamily::DebyeHuckelDiameter && msa_screening(parameters.electrolyte_form))
        throw std::invalid_argument("debye_huckel_diameter cannot be an active coordinate with MSA screening");
    if (family == ParameterFamily::SigmaTermAmplitude)
        for (auto i : indices)
            if (i >= parameters.sigma_term_component.size())
                throw std::invalid_argument("sigma amplitude requires a declared diameter term");
    if (family == ParameterFamily::PermittivityTermCoefficient) {
        const auto form = parameters.permittivity_form;
        for (auto i : indices) {
            if (i >= parameters.permittivity_term_component.size() || i >= parameters.permittivity_term_power.size()
                || parameters.permittivity_term_power[i] < -1)
                throw std::invalid_argument("permittivity coefficient requires a declared permittivity term");
            const auto component = static_cast<std::size_t>(parameters.permittivity_term_component[i]);
            if (!(ion_only_permittivity(form)
                  || (form.is(PermittivityForm::IonSuppression) && parameters.charge_number.at(component) == 0)
                  || (solvent_weighted_permittivity(form) && parameters.permittivity_solvent.at(component))))
                throw std::invalid_argument("permittivity term is not consumed by the declared permittivity form");
        }
    }
    if (family == ParameterFamily::ContactDistance || family == ParameterFamily::AssociationEnergyOverK
        || family == ParameterFamily::AssociationVolume)
        for (auto i : indices)
            if (i < parameters.association_active.size() &&
                (parameters.association_active[i] == ASSOCIATION_ION_PAIR_EDGE) != (family == ParameterFamily::ContactDistance))
                throw std::invalid_argument("contact_distance is the sole coordinate of an ion-pair edge");
    if (family == ParameterFamily::KijQQ || family == ParameterFamily::KijMuQ) {
        const auto& slots = family == ParameterFamily::KijQQ ? parameters.k_ij_qq_declared : parameters.k_ij_mu_q_declared;
        for (auto i : indices)
            if (i >= slots.size() || !slots[i]) throw std::invalid_argument("undeclared polar pair coordinate");
    }
    if (!moment_family(family)) return;
    const bool dipole = family == ParameterFamily::DipoleMoment;
    const auto& moment = dipole ? parameters.dipole_moment_debye : parameters.quadrupole_moment_debye_angstrom;
    const auto& count = dipole ? parameters.dipole_count : parameters.quadrupole_count;
    if (moment.empty()) throw std::invalid_argument(dipole ? "undeclared dipole-dipole family" : "undeclared quadrupole-quadrupole family");
    for (auto i : indices) {
        if (i >= moment.size() || i >= count.size()) throw std::invalid_argument("invalid polar component index");
        if (!(moment[i] > 0)) throw std::invalid_argument("active polar moment must be positive");
        if (!(count[i] > 0)) throw std::invalid_argument("active polar count must be positive");
    }
}

enum class SlotLayout { Single, Charged, NeutralDielectric, ComponentPair, SitePair };

template<class Record>
struct FamilyStorage {
    using Scalar = decltype(Record::born_c_dielectric);
    std::vector<Scalar> Record::* values = nullptr;
    Scalar Record::* scalar = nullptr;
    SlotLayout layout = SlotLayout::Single;
    std::optional<TemperatureLaw> law = std::nullopt;
};

template<class ParameterSet>
const auto& family_storage(ParameterFamily family) {
    using Record = std::remove_const_t<ParameterSet>;
    using Slots = SlotLayout;
    using Law = TemperatureLaw;
    static constexpr std::array<FamilyStorage<Record>, PARAMETER_FAMILY_COUNT> storage{{
        {&Record::segment_count},
        {&Record::sigma_constant},
        {&Record::dispersion_energy_over_k},
        {&Record::k_ij, nullptr, Slots::ComponentPair, Law::Kij},
        {&Record::l_ij, nullptr, Slots::ComponentPair, Law::Lij},
        {&Record::association_energy_over_k, nullptr, Slots::SitePair, Law::AssociationEnergyOverK},
        {&Record::association_volume, nullptr, Slots::SitePair, Law::AssociationVolume},
        {&Record::born_diameter_angstrom, nullptr, Slots::Charged},
        {&Record::debye_huckel_diameter_angstrom, nullptr, Slots::Charged},
        {&Record::packing_diameter_angstrom, nullptr, Slots::Charged},
        {&Record::ion_suppression_coefficient, nullptr, Slots::Charged},
        {nullptr, &Record::born_c_dielectric},
        {nullptr, &Record::ionic_region_relative_permittivity},
        {&Record::k_ij_reciprocal_temperature_slope, nullptr, Slots::ComponentPair, Law::Kij},
        {&Record::dielectric_volume_m3_per_mol, nullptr, Slots::NeutralDielectric},
        {&Record::dielectric_temperature_k, nullptr, Slots::NeutralDielectric},
        {&Record::cation_pair_mixing},
        {&Record::cation_triple_mixing},
        {&Record::temperature_law_coefficient},
        {&Record::pathway_weight},
        {&Record::msa_diameter_angstrom, nullptr, Slots::Charged},
        {&Record::dipole_moment_debye},
        {&Record::quadrupole_moment_debye_angstrom},
        {&Record::sigma_term_amplitude},
        {&Record::permittivity_term_coefficient},
        {&Record::contact_distance_angstrom, nullptr, Slots::SitePair},
        {&Record::k_ij_qq, nullptr, Slots::ComponentPair},
        {&Record::k_ij_mu_q, nullptr, Slots::ComponentPair},
    }};
    const auto index = static_cast<std::size_t>(family);
    if (index >= storage.size()) throw std::invalid_argument("invalid parameter family");
    return storage[index];
}

template <class ParameterSet>
auto family_values(ParameterSet& parameters, ParameterFamily family, std::size_t size = 0) {
    const auto& slot = family_storage<ParameterSet>(family);
    if (slot.scalar) return std::pair{&(parameters.*slot.scalar), std::size_t{1}};
    auto& values = parameters.*slot.values;
    if constexpr (!std::is_const_v<ParameterSet>) if (size) values.resize(size);
    return std::pair{values.data(), values.size()};
}

struct ActiveParameter final {
    ParameterFamily family;
    std::vector<std::size_t> indices;
};

using PredicateSignature = std::vector<unsigned char>;

}  // namespace epcsaft::detail
