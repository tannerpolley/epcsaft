#pragma once

#include "core/parameters.hpp"

#include <array>
#include <cstddef>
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
};
constexpr std::size_t PARAMETER_FAMILY_COUNT = static_cast<std::size_t>(ParameterFamily::MsaDiameter) + 1;

inline void validate_active_screening_coordinate(const Parameters& parameters, ParameterFamily family) {
    if (family == ParameterFamily::DebyeHuckelDiameter && msa_screening(parameters.electrolyte_form))
        throw std::invalid_argument("debye_huckel_diameter cannot be an active coordinate with MSA screening");
}

enum class SlotLayout { Single, Charged, NeutralDielectric, ComponentPair, SitePair };

template<class Record>
struct FamilyStorage {
    using Scalar = decltype(Record::born_c_dielectric);
    std::vector<Scalar> Record::* values = nullptr;
    Scalar Record::* scalar = nullptr;
    SlotLayout layout = SlotLayout::Single;
    TemperatureLaw law = TemperatureLaw::Kij;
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
