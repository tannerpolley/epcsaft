// Shared physical constants and unit bridges. Values are SI unless the name
// says otherwise; each is defined here once and reused by consumers.
// Vacuum permittivity retains the CODATA 2018 central value (https://physics.nist.gov/cuu/pdf/wall_2018.pdf), with relative
// standard uncertainty 1.5e-10; updates require replaying affected evidence.

// Measured or defined physical constants, each defined here and nowhere else (the
// architecture checker rejects a second gas constant). Values are the 2019 SI
// definitions (https://www.bipm.org/en/measurement-units/si-defining-constants), exact where the SI fixes them.

pub const ELEMENTARY_CHARGE_C: f64 = 1.602176634e-19;
pub const VACUUM_PERMITTIVITY_F_PER_M: f64 = 8.8541878128e-12;
pub const PARTICLE_THERMAL_ENERGY_J_PER_K: f64 = 1.380649e-23;
pub const PARTICLES_PER_MOL: f64 = 6.02214076e23;
pub const MOLAR_CHARGE_C_PER_MOL: f64 = PARTICLES_PER_MOL * ELEMENTARY_CHARGE_C;
pub const GAS_CONSTANT_J_PER_MOL_K: f64 = PARTICLES_PER_MOL * PARTICLE_THERMAL_ENERGY_J_PER_K;
pub const SPEED_OF_LIGHT_M_PER_S: f64 = 299792458.0;

pub const PI: f64 = core::f64::consts::PI;

// Unit bridges. The equations work in angstrom and Debye because the published
// parameter tables do; these are the only places that conversion appears. Debye in C m: https://cccbdb.nist.gov/dipunitsx.asp
pub const ANGSTROM_M: f64 = 1.0e-10;
pub const DIPOLE_UNIT_C_M: f64 = 1.0e-21 / SPEED_OF_LIGHT_M_PER_S;
// mu^2/(4 pi epsilon_0) in J A^3 for mu in Debye; 1e-19 only under the pre-2019 mu_0.
pub const DIPOLE_UNIT_SQUARED_J_ANGSTROM3: f64 = DIPOLE_UNIT_C_M * DIPOLE_UNIT_C_M
    / (4.0 * PI * VACUUM_PERMITTIVITY_F_PER_M * ANGSTROM_M * ANGSTROM_M * ANGSTROM_M);

// Segment geometry is written in angstrom, so a molar density in mol/m^3 becomes
// a number density per angstrom^3 with this factor.
pub const NUMBER_DENSITY_PER_ANGSTROM3: f64 =
    PARTICLES_PER_MOL * ANGSTROM_M * ANGSTROM_M * ANGSTROM_M;

pub const ORIENTATION_CRITICAL_MOLAR_DENSITY_MOL_PER_M3: f64 = 322.0 / 0.018015268;
pub const ORIENTATION_REFERENCE_TEMPERATURE_K: f64 = 647.096;
pub const ORIENTATION_SINGULARITY_TEMPERATURE_K: f64 = 228.0;
