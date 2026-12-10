#pragma once

#include "properties/helmholtz_model.hpp"
#include "core/physical_constants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace properties_support {

inline epcsaft::Parameters parameters(std::size_t components) {
    epcsaft::Parameters p;
    p.segment_count.resize(components);
    p.sigma_constant.resize(components);
    p.dispersion_energy_over_k.resize(components);
    p.molar_mass_kg_per_mol.resize(components);
    p.charge_number.assign(components, 0);
    p.packing_diameter_angstrom.assign(components, 0.0);
    p.debye_huckel_diameter_angstrom.assign(components, 0.0);
    p.born_diameter_angstrom.assign(components, 0.0);
    p.solvation_factor.assign(components, 1.0);
    p.relative_permittivity.assign(components, 0.0);
    p.permittivity_reference_temperature_k.assign(components, 298.15);
    p.ion_suppression_coefficient.assign(components, 0.0);
    p.dielectric_volume_m3_per_mol.assign(components, 0.0);
    p.dielectric_temperature_k.assign(components, 0.0);
    p.dipole_scaling_debye2.assign(components, 0.0);
    p.polarizability_scaling_angstrom3.assign(components, 0.0);
    p.correlation_integral_parameter.assign(components, 0.0);
    p.k_ij.assign(components * components, 0.0);
    p.k_ij_reciprocal_temperature_slope.assign(components * components, 0.0);
    p.k_ij_reference_temperature_k.assign(components * components, 0.0);
    p.l_ij.assign(components * components, 0.0);
    return p;
}

inline epcsaft::Parameters ethane() {
    auto p = parameters(1);
    p.segment_count[0] = 1.6069;
    p.sigma_constant[0] = 3.5206;
    p.dispersion_energy_over_k[0] = 191.42;
    p.molar_mass_kg_per_mol[0] = 0.03007;
    return p;
}

// Two identical ethane() components.
inline epcsaft::Parameters identical_ethane_pair() {
    auto p = parameters(2);
    p.segment_count = {1.6069, 1.6069};
    p.sigma_constant = {3.5206, 3.5206};
    p.dispersion_energy_over_k = {191.42, 191.42};
    p.molar_mass_kg_per_mol = {0.03007, 0.03007};
    return p;
}

// Pa: the 200 K pressure at which ethane() has both a liquid and a vapor density root.
inline constexpr double ethane_two_root_pressure = 217800.69494692178;

inline epcsaft::Parameters neutral_binary() {
    auto p = parameters(2);
    p.segment_count = {1.0, 1.6069};
    p.sigma_constant = {3.7039, 3.5206};
    p.dispersion_energy_over_k = {150.03, 191.42};
    p.molar_mass_kg_per_mol = {0.016043, 0.03007};
    return p;
}

inline epcsaft::Parameters neutral_ternary() {
    auto p = parameters(3);
    p.segment_count = {1.0, 1.6069, 2.0020};
    p.sigma_constant = {3.7039, 3.5206, 3.6184};
    p.dispersion_energy_over_k = {150.03, 191.42, 208.11};
    p.molar_mass_kg_per_mol = {0.016043, 0.03007, 0.044097};
    return p;
}

inline epcsaft::Parameters associating_binary() {
    auto p = parameters(2);
    p.segment_count = {4.5354, 2.1945};
    p.sigma_constant = {2.6019, 2.229};
    p.dispersion_energy_over_k = {204.0438, 141.66};
    p.molar_mass_kg_per_mol = {0.06108, 0.01801528};
    p.k_ij[1] = p.k_ij[2] = -0.052;
    p.site_component = {0, 0, 1, 1};
    p.site_multiplicity = {2, 1, 2, 2};
    p.association_active.assign(16, 0);
    p.association_energy_over_k.assign(16, 0.0);
    p.association_volume.assign(16, 0.0);
    const auto set_edge = [&](std::size_t a, std::size_t b, double energy, double volume) {
        p.association_active[a * 4 + b] = 1;
        p.association_active[b * 4 + a] = 1;
        p.association_energy_over_k[a * 4 + b] = energy;
        p.association_energy_over_k[b * 4 + a] = energy;
        p.association_volume[a * 4 + b] = volume;
        p.association_volume[b * 4 + a] = volume;
    };
    set_edge(0, 1, 2383.4744, 0.118488);
    set_edge(0, 3, 2093.8222, 0.1540467874409226);
    set_edge(1, 2, 2093.8222, 0.1540467874409226);
    set_edge(2, 3, 1804.17, 0.2039);
    return p;
}

// mol/m3: the associating_binary() state density at 313.15 K and x = (0.25, 0.75).
inline constexpr double associating_binary_density = 42441.09427799721;

// #658 manufactured aqueous Li/Mg/Cl liquid; `mixing` adds the cation pair (-0.2) and triple (0.02) corrections.
inline epcsaft::Parameters li_mg_cl_water(bool mixing = true) {
    auto p = parameters(4);
    p.segment_count = {1.2047, 1, 1, 1};
    p.sigma_constant = {2.7927, 2.8, 3, 2.756};
    p.dispersion_energy_over_k = {353.95, 230, 230, 170};
    p.molar_mass_kg_per_mol = {0.01801528, 0.00694, 0.024305, 0.035453};
    p.charge_number = {0, 1, 2, -1};
    p.packing_diameter_angstrom = {0, 2.5, 2.5, 2.5};
    p.debye_huckel_diameter_angstrom = {0, 3, 3, 3};
    p.relative_permittivity = {78.09, 0, 0, 0};
    p.electrolyte_form = epcsaft::ElectrolyteForm::DebyeHuckel;
    p.ionic_dispersion = epcsaft::IonicDispersion::ExcludeSameSign;
    p.permittivity_form = epcsaft::PermittivityForm::IonSuppression;
    if (mixing) {
        p.cation_mixing = {{0, 1, 2, 3}};
        p.cation_pair_mixing = {-0.2};
        p.cation_triple_mixing = {0.02};
    }
    return p;
}

inline epcsaft::Parameters aqueous_electrolyte() {
    auto p = parameters(3);
    p.segment_count = {1.2047, 1.0, 1.0};
    p.sigma_constant = {2.7927, 2.8232, 2.756};
    p.sigma_term_component = {0, 0};
    p.sigma_term_amplitude = {10.11, -1.417};
    p.sigma_term_exponent = {-0.01775, -0.01146};
    p.dispersion_energy_over_k = {353.95, 230.0, 170.0};
    p.molar_mass_kg_per_mol = {0.0180153, 0.02298977, 0.0354527};
    p.charge_number = {0, 1, -1};
    p.packing_diameter_angstrom = {0.0, 2.484416, 2.42528};
    p.debye_huckel_diameter_angstrom = {0.0, 2.484416, 2.42528};
    p.born_diameter_angstrom = {0.0, 3.445, 4.1};
    p.solvation_factor = {1.5, 1.0, 1.0};
    p.relative_permittivity = {78.09, 0.0, 0.0};
    p.ion_suppression_coefficient = {0.0, 7.01, 7.01};
    p.electrolyte_form = epcsaft::ElectrolyteForm::DebyeHuckelBorn;
    p.ionic_dispersion = epcsaft::IonicDispersion::ExcludeSameSign;
    p.permittivity_form = epcsaft::PermittivityForm::IonSuppression;
    p.ionic_region_relative_permittivity = 8.0;
    p.site_component = {0, 0};
    p.site_multiplicity = {1, 1};
    p.association_active = {0, 1, 1, 0};
    p.association_energy_over_k = {0.0, 2425.7, 2425.7, 0.0};
    p.association_volume = {0.0, 0.04509, 0.04509, 0.0};
    p.k_ij[1] = p.k_ij[3] = -0.3;
    p.k_ij[5] = p.k_ij[7] = 0.8;
    return p;
}

inline epcsaft::Parameters nine_species() {
    auto p = parameters(9);
    p.segment_count = {1.2047, 3.0353, 2.079, 1, 1, 1, 1, 1, 1};
    p.sigma_constant = {2.7927, 3.0435, 2.7852, 3.48508556586, 3.53543525721,
                        2.9296, 2.4422, 3.4654, 2.0177};
    p.sigma_term_component = {0, 0};
    p.sigma_term_amplitude = {10.11, -1.417};
    p.sigma_term_exponent = {-0.01775, -0.01146};
    p.dispersion_energy_over_k = {353.95, 277.174, 173.44025, 232.687201645,
                                  453.265244384, 70.0, 249.26, 500.0, 650.0};
    p.molar_mass_kg_per_mol = {0.01801528, 0.06108, 0.04401, 0.06209, 0.10408,
                               0.0610168, 0.06001, 0.01902, 0.01701};
    p.charge_number = {0, 0, 0, 1, -1, -1, -2, 1, -1};
    p.packing_diameter_angstrom = {0, 0, 0, 3.0668752979568, 3.1111830263448,
                                   2.578048, 2.149136, 3.049552, 1.775576};
    p.debye_huckel_diameter_angstrom = p.packing_diameter_angstrom;
    p.born_diameter_angstrom = {0, 0, 0, 3.53322927146, 3.54107030822, 3, 3,
                                1.218, 3.08107689400404};
    p.solvation_factor = {1.5, 1, 1, 1, 1, 1, 1, 1, 1};
    p.relative_permittivity = {78.41043478578715, 32, 0, 0, 0, 0, 0, 0, 0};
    p.permittivity_term_component = {0, 0};
    p.permittivity_term_coefficient = {-0.36133766233691506, 0.00076555618295};
    p.permittivity_term_power = {1, 2};
    p.ion_suppression_coefficient = {0, 0, 0, 0, 0, 0, 0, 0, 0};  // revision 2 declares solvent-only; the physics layer spells that IonSuppression with alpha = 0
    p.k_ij[2 * 9 + 0] = p.k_ij[0 * 9 + 2] = 0.013262879176919628;
    p.electrolyte_form = epcsaft::ElectrolyteForm::DebyeHuckelBorn;
    p.ionic_dispersion = epcsaft::IonicDispersion::ExcludeSameSign;
    p.permittivity_form = epcsaft::PermittivityForm::IonSuppression;
    p.ionic_region_relative_permittivity = 8.0;
    p.site_component = {1, 1, 0, 0, 2, 2};
    p.site_multiplicity = {1, 1, 1, 1, 1, 1};
    p.association_active.assign(36, 0);
    p.association_energy_over_k.assign(36, 0.0);
    p.association_volume.assign(36, 0.0);
    const auto set_edge = [&](std::size_t a, std::size_t b, double energy, double volume) {
        p.association_active[a * 6 + b] = p.association_active[b * 6 + a] = 1;
        p.association_energy_over_k[a * 6 + b] = p.association_energy_over_k[b * 6 + a] = energy;
        p.association_volume[a * 6 + b] = p.association_volume[b * 6 + a] = volume;
    };
    set_edge(0, 1, 2586.3, 0.03747);
    set_edge(2, 3, 2425.7, 0.04509);
    set_edge(4, 3, 1212.85, 0.04509);
    set_edge(5, 2, 1212.85, 0.04509);
    set_edge(0, 3, 2506.0, 0.0411037990944876);
    set_edge(1, 2, 2506.0, 0.0411037990944876);
    p.k_ij[1] = p.k_ij[9] = -0.07352749874985018;
    p.k_ij[6 * 9] = p.k_ij[6] = -0.25;
    p.k_ij[7 * 9] = p.k_ij[7] = 0.25;
    p.k_ij[8 * 9] = p.k_ij[8] = -0.25;
    p.k_ij[3 * 9 + 4] = p.k_ij[4 * 9 + 3] = -0.00201813457644;
    return p;
}

// P4 thermal test records: one nonconstant ideal form per correlation family (cp = 30 J/(mol K)
// with h(300 K) = 1000 J/mol and s(300 K) = 50 J/(mol K)), one component interval each.
inline std::vector<std::pair<const char*, epcsaft::IdealCorrelation>> p3_forms() {
    const double R = epcsaft::GAS_CONSTANT_J_PER_MOL_K;
    return {
        {"polynomial", epcsaft::IdealCorrelation{
            epcsaft::IdealPolynomial{{30.0, 0.0}, 300.0, 1000.0, 50.0}, 1.0e5}},
        {"shomate", epcsaft::IdealCorrelation{
            epcsaft::IdealShomate{{30.0, 0.0, 0.0, 0.0, 0.0, -9.0,
                                   50.0 - 30.0 * std::log(0.3), 0.0}, 1000.0}, 1.0e5}},
        {"nasa7", epcsaft::IdealCorrelation{
            epcsaft::IdealNASA7{{30.0 / R, 0.0, 0.0, 0.0, 0.0,
                                 1000.0 / R - 30.0 * 300.0 / R,
                                 50.0 / R - 30.0 * std::log(300.0) / R}}, 1.0e5}},
        {"nasa9", epcsaft::IdealCorrelation{
            epcsaft::IdealNASA9{{0.0, 0.0, 30.0 / R, 0.0, 0.0, 0.0, 0.0,
                                 1000.0 / R - 30.0 * 300.0 / R,
                                 50.0 / R - 30.0 * std::log(300.0) / R}}, 1.0e5}},
        {"dippr107", epcsaft::IdealCorrelation{
            epcsaft::IdealDIPPR107{{0.0, 30.0, 0.0, 0.0, 0.0},
                                   300.0, 1000.0, 50.0}, 1.0e5}},
    };
}

inline epcsaft::ThermochemistryRecord p3_record(const epcsaft::IdealCorrelation& correlation) {
    epcsaft::ThermochemistryRecord result;
    result.standard_pressure = 1.0e5;
    result.component_intervals.push_back({
        epcsaft::IdealInterval{250.0, 350.0, true, true, correlation}
    });
    return result;
}

inline epcsaft::ThermochemistryRecord p3_binary_record() {
    epcsaft::ThermochemistryRecord result;
    result.standard_pressure = 1.0e5;
    result.component_intervals = {
        {epcsaft::IdealInterval{250.0, 350.0, true, true, p3_forms()[0].second}},
        {epcsaft::IdealInterval{250.0, 350.0, true, true,
            epcsaft::IdealCorrelation{epcsaft::IdealPolynomial{{40.0, 0.0}, 300.0, 2000.0, 70.0}, 1.0e5}}}
    };
    return result;
}

}  // namespace properties_support
