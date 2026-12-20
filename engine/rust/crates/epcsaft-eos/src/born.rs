//! Radial charging work per particle, reduced by thermal energy.
use crate::{dielectric::LocalFieldResponse, geometry::Geometry};
use epcsaft_core::{
    Failure, Parameters, Scalar,
    parameters::{ChargingWorkForm, has_charging},
    physical_constants::*,
};

pub fn charging_work<S: Scalar>(
    g: &Geometry<S>,
    p: &Parameters<S>,
    response: &LocalFieldResponse<S>,
) -> Result<S, Failure> {
    let f = &p.fixed;
    if !has_charging(f.electrolyte_form) {
        return Ok(S::ZERO);
    }
    let c = S::from_f64;
    let mut work = S::ZERO;
    if f.charging_work_form == ChargingWorkForm::Legacy {
        let members = &f.charging_solvation_membership;
        let (mut fraction, mut weighted) = (S::ZERO, S::ZERO);
        for (i, &x) in g.x.iter().enumerate() {
            if members.is_empty() || members[i] != 0 {
                fraction += x;
                weighted += x * c(f.solvation_factor[i]);
            }
        }
        // At an empty selected face use the unexpanded shell, including on insertion paths.
        if !members.is_empty() && fraction.center() == S::Real::ZERO {
            weighted = S::ONE;
            fraction = S::ONE;
        }
        if fraction.center() <= S::Real::ZERO || !fraction.is_finite() || !weighted.is_finite() {
            return Err(Failure::Domain("invalid solvation-factor mixture".into()));
        }
        let mix = weighted / fraction;
        let shell = c(f.charging_c_shell) * (mix - S::ONE);
        let bulk = S::ONE - S::ONE / response.epsilon;
        let inner =
            p.charging_c_dielectric * (S::ONE - S::ONE / p.ionic_region_relative_permittivity);
        for (i, &z) in f.charge_number.iter().enumerate() {
            if z == 0 {
                continue;
            }
            let z = c(z as f64);
            let d = p.charging_diameter_angstrom[i] * c(ANGSTROM_M);
            let outer = d * (S::ONE + shell / z.abs());
            if outer.center() <= S::Real::ZERO || !outer.is_finite() {
                return Err(Failure::Domain(
                    "invalid charging outer-shell diameter".into(),
                ));
            }
            let radial = bulk / outer + inner * (S::ONE / d - S::ONE / outer);
            work += g.x[i] * (z * z * radial);
        }
    } else {
        let q = response.susceptibility;
        let direct = q / response.epsilon;
        for &i in &f.local_field_order {
            let z = f.charge_number[i];
            if z == 0 {
                continue;
            }
            let radial = if f.charging_work_form == ChargingWorkForm::C1Shell {
                let (mut numerator, mut denominator) = (S::ZERO, S::ONE);
                for &j in &f.local_field_order {
                    if f.charge_number[j] == 0 {
                        let slot = i * g.x.len() + j;
                        let loading = g.rho * g.x[j] * c(f.charging_shell_loading_volume[slot]);
                        numerator += loading * c(f.charging_shell_thickness[slot]);
                        denominator += loading;
                    }
                }
                let h = numerator / denominator;
                let inner = c(f.charging_shell_dielectric_fraction) * q;
                (direct + h * (inner / (S::ONE + inner))) / (S::ONE + h)
            } else {
                direct
            };
            let z = c(z as f64);
            work += radial * g.x[i] * z * z / (p.charging_diameter_angstrom[i] * c(ANGSTROM_M));
        }
    }
    Ok(-c(ELEMENTARY_CHARGE_C) * c(ELEMENTARY_CHARGE_C) * work
        / (c(4. * PI) * c(VACUUM_PERMITTIVITY_F_PER_M) * c(PARTICLE_THERMAL_ENERGY_J_PER_K) * g.t))
}
