// Native inputs from tools/fixtures/mea-cp.json.gz, observation 0.
// Packet SHA-256 0901d11f800a5d1645229ddc38d99fa84ff3e649ff119656d6a83ff64e542240
// Compressed file SHA-256 c0cc5235ac63078cd3a653abf66bd85fa70ebb445d48cb509f151fe5f61b3b08
ParameterDocument document;
document.component_ids = {"carbon-dioxide", "monoethanolamine", "water", "protonated-monoethanolamine", "carbamate-anion", "bicarbonate-anion", "carbonate-anion", "hydronium-cation", "hydroxide-anion"};
document.site_component = {1, 1, 2, 2, 0, 0};
document.site_multiplicity = {1, 1, 1, 1, 1, 1};
document.base_choice = "pc-saft";
document.association_choice = "general-site";
document.electrolyte_choice = "born";
document.ionic_dispersion_choice = "exclude-same-sign-ion-pairs";
document.permittivity_choice = "solvent-density-temperature";
document.polar_choice = "none";
document.entries = {
    {"component/carbon-dioxide/molar_mass", "molar_mass", {0}, 0.04401, "kilogram / mole"},
    {"component/carbon-dioxide/charge_number", "charge_number", {0}, 0.0, "elementary-charge"},
    {"component/carbon-dioxide/dispersion_energy_over_k", "dispersion_energy_over_k", {0}, 169.21, "kelvin"},
    {"component/carbon-dioxide/segment_count", "segment_count", {0}, 2.0729, "dimensionless"},
    {"component/carbon-dioxide/segment_diameter", "sigma_constant", {0}, 2.7852, "angstrom"},
    {"component/carbon-dioxide/solvation_factor", "solvation_factor", {0}, 1.0, "dimensionless"},
    {"component/carbon-dioxide/dielectric_volume", "dielectric_volume", {0}, 1e-08, "liter / mole"},
    {"component/carbon-dioxide/dielectric_temperature", "dielectric_temperature", {0}, 1403.0, "kelvin"},
    {"component/monoethanolamine/molar_mass", "molar_mass", {1}, 0.06108, "kilogram / mole"},
    {"component/monoethanolamine/charge_number", "charge_number", {1}, 0.0, "elementary-charge"},
    {"component/monoethanolamine/dispersion_energy_over_k", "dispersion_energy_over_k", {1}, 277.174, "kelvin"},
    {"component/monoethanolamine/segment_count", "segment_count", {1}, 3.0353, "dimensionless"},
    {"component/monoethanolamine/segment_diameter", "sigma_constant", {1}, 3.0435, "angstrom"},
    {"component/monoethanolamine/solvation_factor", "solvation_factor", {1}, 1.0, "dimensionless"},
    {"component/monoethanolamine/dielectric_volume", "dielectric_volume", {1}, 0.7309888238084122, "liter / mole"},
    {"component/monoethanolamine/dielectric_temperature", "dielectric_temperature", {1}, 1019.0786110170793, "kelvin"},
    {"component/water/molar_mass", "molar_mass", {2}, 0.01801528, "kilogram / mole"},
    {"component/water/charge_number", "charge_number", {2}, 0.0, "elementary-charge"},
    {"component/water/dispersion_energy_over_k", "dispersion_energy_over_k", {2}, 432.3788130932931, "kelvin"},
    {"component/water/segment_count", "segment_count", {2}, 1.252753837934407, "dimensionless"},
    {"component/water/solvation_factor", "solvation_factor", {2}, 1.5, "dimensionless"},
    {"component/water/dielectric_volume", "dielectric_volume", {2}, 0.3777, "liter / mole"},
    {"component/water/dielectric_temperature", "dielectric_temperature", {2}, 1403.0, "kelvin"},
    {"component/protonated-monoethanolamine/molar_mass", "molar_mass", {3}, 0.06209, "kilogram / mole"},
    {"component/protonated-monoethanolamine/charge_number", "charge_number", {3}, 1.0, "elementary-charge"},
    {"component/protonated-monoethanolamine/born_diameter", "born_diameter", {3}, 3.563, "angstrom"},
    {"component/protonated-monoethanolamine/debye_huckel_diameter", "debye_huckel_diameter", {3}, 3.13544, "angstrom"},
    {"component/protonated-monoethanolamine/dispersion_energy_over_k", "dispersion_energy_over_k", {3}, 228.71, "kelvin"},
    {"component/protonated-monoethanolamine/packing_diameter", "packing_diameter", {3}, 3.13544, "angstrom"},
    {"component/protonated-monoethanolamine/segment_count", "segment_count", {3}, 1.0, "dimensionless"},
    {"component/protonated-monoethanolamine/segment_diameter", "sigma_constant", {3}, 3.563, "angstrom"},
    {"component/protonated-monoethanolamine/solvation_factor", "solvation_factor", {3}, 1.0, "dimensionless"},
    {"component/carbamate-anion/molar_mass", "molar_mass", {4}, 0.10408, "kilogram / mole"},
    {"component/carbamate-anion/charge_number", "charge_number", {4}, -1.0, "elementary-charge"},
    {"component/carbamate-anion/born_diameter", "born_diameter", {4}, 3.5605, "angstrom"},
    {"component/carbamate-anion/debye_huckel_diameter", "debye_huckel_diameter", {4}, 3.1332400000000002, "angstrom"},
    {"component/carbamate-anion/dispersion_energy_over_k", "dispersion_energy_over_k", {4}, 533.11, "kelvin"},
    {"component/carbamate-anion/packing_diameter", "packing_diameter", {4}, 3.1332400000000002, "angstrom"},
    {"component/carbamate-anion/segment_count", "segment_count", {4}, 1.0, "dimensionless"},
    {"component/carbamate-anion/segment_diameter", "sigma_constant", {4}, 3.5605, "angstrom"},
    {"component/carbamate-anion/solvation_factor", "solvation_factor", {4}, 1.0, "dimensionless"},
    {"component/bicarbonate-anion/molar_mass", "molar_mass", {5}, 0.0610168, "kilogram / mole"},
    {"component/bicarbonate-anion/charge_number", "charge_number", {5}, -1.0, "elementary-charge"},
    {"component/bicarbonate-anion/born_diameter", "born_diameter", {5}, 3.0, "angstrom"},
    {"component/bicarbonate-anion/debye_huckel_diameter", "debye_huckel_diameter", {5}, 2.5780480000000003, "angstrom"},
    {"component/bicarbonate-anion/dispersion_energy_over_k", "dispersion_energy_over_k", {5}, 70.0, "kelvin"},
    {"component/bicarbonate-anion/packing_diameter", "packing_diameter", {5}, 2.5780480000000003, "angstrom"},
    {"component/bicarbonate-anion/segment_count", "segment_count", {5}, 1.0, "dimensionless"},
    {"component/bicarbonate-anion/segment_diameter", "sigma_constant", {5}, 2.9296, "angstrom"},
    {"component/bicarbonate-anion/solvation_factor", "solvation_factor", {5}, 1.0, "dimensionless"},
    {"component/carbonate-anion/molar_mass", "molar_mass", {6}, 0.06001, "kilogram / mole"},
    {"component/carbonate-anion/charge_number", "charge_number", {6}, -2.0, "elementary-charge"},
    {"component/carbonate-anion/born_diameter", "born_diameter", {6}, 3.0, "angstrom"},
    {"component/carbonate-anion/debye_huckel_diameter", "debye_huckel_diameter", {6}, 2.149136, "angstrom"},
    {"component/carbonate-anion/dispersion_energy_over_k", "dispersion_energy_over_k", {6}, 249.26, "kelvin"},
    {"component/carbonate-anion/packing_diameter", "packing_diameter", {6}, 2.149136, "angstrom"},
    {"component/carbonate-anion/segment_count", "segment_count", {6}, 1.0, "dimensionless"},
    {"component/carbonate-anion/segment_diameter", "sigma_constant", {6}, 2.4422, "angstrom"},
    {"component/carbonate-anion/solvation_factor", "solvation_factor", {6}, 1.0, "dimensionless"},
    {"component/hydronium-cation/molar_mass", "molar_mass", {7}, 0.01902, "kilogram / mole"},
    {"component/hydronium-cation/charge_number", "charge_number", {7}, 1.0, "elementary-charge"},
    {"component/hydronium-cation/born_diameter", "born_diameter", {7}, 1.218, "angstrom"},
    {"component/hydronium-cation/debye_huckel_diameter", "debye_huckel_diameter", {7}, 3.049552, "angstrom"},
    {"component/hydronium-cation/dispersion_energy_over_k", "dispersion_energy_over_k", {7}, 500.0, "kelvin"},
    {"component/hydronium-cation/packing_diameter", "packing_diameter", {7}, 3.049552, "angstrom"},
    {"component/hydronium-cation/segment_count", "segment_count", {7}, 1.0, "dimensionless"},
    {"component/hydronium-cation/segment_diameter", "sigma_constant", {7}, 3.4654, "angstrom"},
    {"component/hydronium-cation/solvation_factor", "solvation_factor", {7}, 1.0, "dimensionless"},
    {"component/hydroxide-anion/molar_mass", "molar_mass", {8}, 0.01701, "kilogram / mole"},
    {"component/hydroxide-anion/charge_number", "charge_number", {8}, -1.0, "elementary-charge"},
    {"component/hydroxide-anion/born_diameter", "born_diameter", {8}, 3.08107689400404, "angstrom"},
    {"component/hydroxide-anion/debye_huckel_diameter", "debye_huckel_diameter", {8}, 1.775576, "angstrom"},
    {"component/hydroxide-anion/dispersion_energy_over_k", "dispersion_energy_over_k", {8}, 650.0, "kelvin"},
    {"component/hydroxide-anion/packing_diameter", "packing_diameter", {8}, 1.775576, "angstrom"},
    {"component/hydroxide-anion/segment_count", "segment_count", {8}, 1.0, "dimensionless"},
    {"component/hydroxide-anion/segment_diameter", "sigma_constant", {8}, 2.0177, "angstrom"},
    {"component/hydroxide-anion/solvation_factor", "solvation_factor", {8}, 1.0, "dimensionless"},
    {"component/water/segment_diameter/constant-plus-sum-of-exponentials/constant", "sigma_constant", {2}, 2.780432614942962, "angstrom"},
    {"component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude", "sigma_term_amplitude", {0, 2}, 10.11, "angstrom"},
    {"component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient", "sigma_term_exponent", {0, 2}, -0.01775, "1 / kelvin"},
    {"component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude", "sigma_term_amplitude", {1, 2}, -1.417, "angstrom"},
    {"component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient", "sigma_term_exponent", {1, 2}, -0.01146, "1 / kelvin"},
    {"pair/bicarbonate-anion/hydronium-cation/k_ij", "k_ij", {5, 7}, 0.0, "dimensionless"},
    {"pair/carbamate-anion/hydronium-cation/k_ij", "k_ij", {4, 7}, 0.0, "dimensionless"},
    {"pair/bicarbonate-anion/carbon-dioxide/k_ij", "k_ij", {5, 0}, 0.0, "dimensionless"},
    {"pair/carbamate-anion/carbon-dioxide/k_ij", "k_ij", {4, 0}, 0.0, "dimensionless"},
    {"pair/carbon-dioxide/carbonate-anion/k_ij", "k_ij", {0, 6}, 0.0, "dimensionless"},
    {"pair/carbon-dioxide/hydronium-cation/k_ij", "k_ij", {0, 7}, 0.0, "dimensionless"},
    {"pair/carbon-dioxide/hydroxide-anion/k_ij", "k_ij", {0, 8}, 0.0, "dimensionless"},
    {"pair/carbon-dioxide/monoethanolamine/k_ij", "k_ij", {0, 1}, 0.0, "dimensionless"},
    {"pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope", "k_ij_reciprocal_temperature_slope", {0, 1}, 0.0, "kelvin"},
    {"pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope/reference_temperature", "k_ij_reference_temperature", {0, 1}, 313.15, "kelvin"},
    {"pair/carbon-dioxide/protonated-monoethanolamine/k_ij", "k_ij", {0, 3}, 0.0, "dimensionless"},
    {"pair/carbon-dioxide/water/k_ij", "k_ij", {0, 2}, -0.046416901120577676, "dimensionless"},
    {"pair/carbon-dioxide/water/k_ij/reciprocal_temperature_slope", "k_ij_reciprocal_temperature_slope", {0, 2}, -35.66505220645838, "kelvin"},
    {"pair/carbon-dioxide/water/k_ij/reciprocal_temperature_slope/reference_temperature", "k_ij_reference_temperature", {0, 2}, 313.15, "kelvin"},
    {"pair/carbonate-anion/hydronium-cation/k_ij", "k_ij", {6, 7}, 0.0, "dimensionless"},
    {"pair/hydronium-cation/hydroxide-anion/k_ij", "k_ij", {7, 8}, 0.0, "dimensionless"},
    {"pair/bicarbonate-anion/monoethanolamine/k_ij", "k_ij", {5, 1}, 0.0, "dimensionless"},
    {"pair/carbamate-anion/monoethanolamine/k_ij", "k_ij", {4, 1}, 0.0, "dimensionless"},
    {"pair/carbonate-anion/monoethanolamine/k_ij", "k_ij", {6, 1}, 0.0, "dimensionless"},
    {"pair/hydronium-cation/monoethanolamine/k_ij", "k_ij", {7, 1}, 0.0, "dimensionless"},
    {"pair/hydroxide-anion/monoethanolamine/k_ij", "k_ij", {8, 1}, 0.0, "dimensionless"},
    {"pair/monoethanolamine/protonated-monoethanolamine/k_ij", "k_ij", {1, 3}, 0.0, "dimensionless"},
    {"pair/monoethanolamine/water/k_ij", "k_ij", {1, 2}, -0.0843938800264992, "dimensionless"},
    {"pair/bicarbonate-anion/protonated-monoethanolamine/k_ij", "k_ij", {5, 3}, 0.0, "dimensionless"},
    {"pair/carbamate-anion/protonated-monoethanolamine/k_ij", "k_ij", {4, 3}, -0.7072858902151943, "dimensionless"},
    {"pair/carbonate-anion/protonated-monoethanolamine/k_ij", "k_ij", {6, 3}, 0.0, "dimensionless"},
    {"pair/hydroxide-anion/protonated-monoethanolamine/k_ij", "k_ij", {8, 3}, 0.0, "dimensionless"},
    {"pair/bicarbonate-anion/water/k_ij", "k_ij", {5, 2}, 0.5, "dimensionless"},
    {"pair/carbamate-anion/water/k_ij", "k_ij", {4, 2}, 0.13408074131722733, "dimensionless"},
    {"pair/carbonate-anion/water/k_ij", "k_ij", {6, 2}, -0.25, "dimensionless"},
    {"pair/hydronium-cation/water/k_ij", "k_ij", {7, 2}, 0.25, "dimensionless"},
    {"pair/hydroxide-anion/water/k_ij", "k_ij", {8, 2}, -0.25, "dimensionless"},
    {"pair/protonated-monoethanolamine/water/k_ij", "k_ij", {3, 2}, -0.3795540800656849, "dimensionless"},
    {"pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope", "k_ij_reciprocal_temperature_slope", {3, 2}, -112.56775058400221, "kelvin"},
    {"pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope/reference_temperature", "k_ij_reference_temperature", {3, 2}, 313.15, "kelvin"},
    {"model/electrolyte/c_shell", "born_c_shell", {}, 1.0, "dimensionless"},
    {"model/electrolyte/c_dielectric", "born_c_dielectric", {}, 1.0, "dimensionless"},
    {"model/relative_permittivity/ionic_region_relative_permittivity", "ionic_region_relative_permittivity", {}, 8.0, "dimensionless"},
    {"association/monoethanolamine/a/monoethanolamine/b/energy_over_k", "association_energy_over_k", {0, 1}, 2586.3, "kelvin"},
    {"association/monoethanolamine/a/monoethanolamine/b/volume", "association_volume", {0, 1}, 0.036287, "dimensionless"},
    {"association/water/a/water/b/energy_over_k", "association_energy_over_k", {2, 3}, 1756.6497964508999, "kelvin"},
    {"association/water/a/water/b/volume", "association_volume", {2, 3}, 0.0376197279502706, "dimensionless"},
    {"association/carbon-dioxide/a/water/b/energy_over_k", "association_energy_over_k", {4, 3}, 878.3248982254499, "kelvin"},
    {"association/carbon-dioxide/a/water/b/volume", "association_volume", {4, 3}, 0.0376197279502706, "dimensionless"},
    {"association/carbon-dioxide/b/water/a/energy_over_k", "association_energy_over_k", {5, 2}, 878.3248982254499, "kelvin"},
    {"association/carbon-dioxide/b/water/a/volume", "association_volume", {5, 2}, 0.0376197279502706, "dimensionless"},
    {"wolbach-sandler", "association_combining_rule", {0, 3, 0, 1, 2, 3}, 0.0, "dimensionless"},
    {"wolbach-sandler", "association_combining_rule", {1, 2, 0, 1, 2, 3}, 0.0, "dimensionless"},
    {"no_cross_association/carbon-dioxide/monoethanolamine", "no_cross_association", {0, 1}, 0.0, "dimensionless"},
};
EquilibriumProblem input_1{};
input_1.azeotrope = false;
FeedSpec input_2{};
input_2.kind = FeedKind::Amounts;
input_2.solvent = {};
input_2.solvent_mass_kg = 1.0;
input_2.values = {0.358, 1.0, 7.929776437398854, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
input_1.feed = input_2;
NeutralReferenceDeclaration input_3{};
input_3.solute_molality_ratios = {0.125, 0.125, 0.0, 0.625, 0.25, 0.125, 0.125, 0.125, 0.125};
input_3.solvent_index = 2;
input_3.species_reference = {};
input_3.standard_molality_mol_per_kg = 1.0;
input_1.source_reference = input_3;
PhaseSpec input_4{};
AmountSpec input_5{};
input_5.fraction = 0.0;
input_5.kind = AmountKind::Free;
input_4.amount = input_5;
input_4.composition_guess = {};
input_4.kind = PhaseKind::Liquid;
input_4.name = "L";
input_4.support = {0, 1, 2, 3, 4, 5, 6, 7, 8};
input_4.support_declared = true;
input_1.phases = {input_4};
FreeValue input_6{};
input_6.free = false;
input_6.value = 101325.0;
input_1.pressure = input_6;
ReactionSpec input_7{};
ReactionLogPolynomial input_8{};
input_8.a = 3.7290977365566675;
input_8.b = -13445.9;
input_8.c = -22.4773;
input_8.d = 0.0;
input_8.reference_temperature = 313.15;
input_8.standard_state_id = "aqueous-mole-fraction-infinite-dilution-water-v1";
input_8.temperature_max = 498.15;
input_8.temperature_min = 273.15;
input_7.correlation = input_8;
input_7.name = "R1";
ReactionReference input_9{};
input_9.source_basis = ReferenceSourceBasis::RawMoleFractionInfiniteDilution;
input_7.reference = input_9;
input_7.stoichiometry = {0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0};
ReactionSpec input_10{};
ReactionLogPolynomial input_11{};
input_11.a = 24.109364976636783;
input_11.b = -12092.1;
input_11.c = -36.7816;
input_11.d = 0.0;
input_11.reference_temperature = 313.15;
input_11.standard_state_id = "aqueous-molality-infinite-dilution-water-v1";
input_11.temperature_max = 393.15;
input_11.temperature_min = 293.15;
input_10.correlation = input_11;
input_10.name = "R2";
ReactionReference input_12{};
input_12.source_basis = ReferenceSourceBasis::CommonMolalityInfiniteDilution;
input_10.reference = input_12;
input_10.stoichiometry = {-1.0, 0.0, -2.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0};
ReactionSpec input_13{};
ReactionLogPolynomial input_14{};
input_14.a = 12.145792981306897;
input_14.b = -12431.7;
input_14.c = -35.4819;
input_14.d = 0.0;
input_14.reference_temperature = 313.15;
input_14.standard_state_id = "aqueous-mole-fraction-infinite-dilution-water-v1";
input_14.temperature_max = 498.15;
input_14.temperature_min = 273.15;
input_13.correlation = input_14;
input_13.name = "R3";
ReactionReference input_15{};
input_15.source_basis = ReferenceSourceBasis::RawMoleFractionInfiniteDilution;
input_13.reference = input_15;
input_13.stoichiometry = {0.0, 0.0, -1.0, 0.0, 0.0, -1.0, 1.0, 1.0, 0.0};
ReactionSpec input_16{};
ReactionLogPolynomial input_17{};
input_17.a = 2.151;
input_17.b = -1545.3;
input_17.c = 0.0;
input_17.d = 0.0;
input_17.reference_temperature = 313.15;
input_17.standard_state_id = "aqueous-molality-infinite-dilution-water-v1";
input_17.temperature_max = 393.15;
input_17.temperature_min = 293.15;
input_16.correlation = input_17;
input_16.name = "R4";
ReactionReference input_18{};
input_18.reference_pressure_pa = 100000.0;
input_18.source_basis = ReferenceSourceBasis::CommonMolalityInfiniteDilution;
input_16.reference = input_18;
input_16.stoichiometry = {0.0, 1.0, -1.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0};
ReactionSpec input_19{};
ReactionLogPolynomial input_20{};
input_20.a = -0.8908701724793964;
input_20.b = -6166.115646379685;
input_20.c = 0.0;
input_20.d = -0.0009848156442735533;
input_20.reference_temperature = 313.15;
input_20.standard_state_id = "aqueous-molality-infinite-dilution-water-v1";
input_20.temperature_max = 393.15;
input_20.temperature_min = 293.15;
input_19.correlation = input_20;
input_19.name = "R5";
ReactionReference input_21{};
input_21.reference_pressure_pa = 100000.0;
input_21.source_basis = ReferenceSourceBasis::CommonMolalityInfiniteDilution;
input_19.reference = input_21;
input_19.stoichiometry = {0.0, 1.0, -1.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
input_1.reactions = {input_7, input_10, input_13, input_16, input_19};
input_1.solver_options.values[epcsaft::policy::row] = 1e-10;
input_1.standard_gibbs_j_per_mol = {};
FreeValue input_22{};
input_22.free = false;
input_22.value = 353.15;
input_1.temperature = input_22;
input_1.topology_declared = true;
ThermochemistryRecord input_23{};
IdealInterval input_24{};
IdealCorrelation input_25{};
IdealShomate input_26{};
input_26.coefficients = {24.99735, 55.18696, -33.69137, 7.948387, -0.136638, -403.6075, 228.2431, -393.5224};
input_26.formation_enthalpy = -393510.0;
input_25.form = input_26;
input_25.source_pressure = 100000.0;
input_24.correlation = input_25;
input_24.lower = 298.0;
input_24.lower_inclusive = true;
input_24.upper = 1200.0;
input_24.upper_inclusive = true;
IdealInterval input_27{};
IdealCorrelation input_28{};
IdealPolynomial input_29{};
input_29.coefficients = {87.50763066735702, 0.1960250939687725, -0.00012190742784999999, 3.1287e-08};
input_29.reference_enthalpy = 0.0;
input_29.reference_entropy = 0.0;
input_29.reference_temperature = 313.15;
input_28.form = input_29;
input_28.source_pressure = 100000.0;
input_27.correlation = input_28;
input_27.lower = 283.0;
input_27.lower_inclusive = true;
input_27.upper = 1000.0;
input_27.upper_inclusive = true;
IdealInterval input_30{};
IdealCorrelation input_31{};
IdealShomate input_32{};
input_32.coefficients = {30.092, 6.832514, 6.793435, -2.53448, 0.082139, -250.881, 223.3967, -241.8264};
input_32.formation_enthalpy = -241826.0;
input_31.form = input_32;
input_31.source_pressure = 100000.0;
input_30.correlation = input_31;
input_30.lower = 273.15;
input_30.lower_inclusive = true;
input_30.upper = 1700.0;
input_30.upper_inclusive = true;
input_23.component_intervals = {{input_24}, {input_27}, {input_30}, {}, {}, {}, {}, {}, {}};
input_23.standard_pressure = 100000.0;
auto problem = std::move(input_1);
const HelmholtzModel model(build_parameters(document), {}, std::move(input_23));
