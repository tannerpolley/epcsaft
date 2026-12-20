//! Bulk relative permittivity at temperature in K and density in mol/m³.

use epcsaft_core::parameters::{
    LocalFieldReduction, OrientationLaw, PermittivityForm as Form,
    density_temperature_ion_suppression, density_temperature_permittivity,
    local_field_ion_suppression, local_field_permittivity, solvent_weighted_permittivity,
    volume_weighted_permittivity,
};
use epcsaft_core::physical_constants::*;
use epcsaft_core::{Failure, Parameters, Scalar};

#[derive(Clone, Copy, Debug)]
pub struct LocalFieldResponse<S> {
    pub epsilon: S,
    /// Carried separately in local-field models even when epsilon rounds to one.
    pub susceptibility: S,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DielectricUseMode {
    State,
    Interval,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DielectricError {
    BulkPermittivityDomain(String),
    FluidDomain(String),
    Declaration(String),
}

impl From<DielectricError> for Failure {
    fn from(error: DielectricError) -> Self {
        match error {
            DielectricError::Declaration(msg) => Failure::Declaration(msg, None),
            DielectricError::BulkPermittivityDomain(msg) | DielectricError::FluidDomain(msg) => {
                Failure::Domain(msg)
            }
        }
    }
}

#[derive(Debug)]
pub struct DielectricScratch<S> {
    values: Vec<S>,
    partial: Vec<S>,
    reduced: Vec<S>,
}
impl<S> Default for DielectricScratch<S> {
    fn default() -> Self {
        Self {
            values: vec![],
            partial: vec![],
            reduced: vec![],
        }
    }
}

fn check(condition: bool, cause: &str) -> Result<(), DielectricError> {
    if condition {
        Ok(())
    } else {
        Err(DielectricError::BulkPermittivityDomain(cause.into()))
    }
}

fn positive<S: Scalar>(s: S, cause: &str) -> Result<(), DielectricError> {
    check(s.center() > S::Real::ZERO && s.center().is_finite(), cause)
}

fn fill_values<S: Scalar>(t: S, p: &Parameters<S>, values: &mut Vec<S>) {
    let f = &p.fixed;
    values.clear();
    values.extend(f.relative_permittivity.iter().copied().map(S::from_f64));
    for (term, &component) in f.permittivity_term_component.iter().enumerate() {
        let i = component as usize;
        let power = f.permittivity_term_power[term];
        let coefficient = p.permittivity_term_coefficient[term];
        values[i] += if power == -1 {
            coefficient / t
        } else {
            let mut basis = S::ONE;
            if power > 0 {
                let shift = t - S::from_f64(f.permittivity_reference_temperature_k[i]);
                for _ in 0..power {
                    basis *= shift;
                }
            }
            coefficient * basis
        };
    }
}

pub fn component_values<S: Scalar>(t: S, p: &Parameters<S>) -> Vec<S> {
    let mut values = Vec::new();
    fill_values(t, p, &mut values);
    values
}

fn weighted<S: Scalar>(values: &[S], x: &[S], p: &Parameters<S>) -> Result<S, DielectricError> {
    let f = &p.fixed;
    let form = f.permittivity_form;
    let full = form.is(Form::FullSpeciesMoleWeighting);
    let volume = volume_weighted_permittivity(form);
    let suppressed = form.is(Form::SolventVolumeWeightingIonSuppression);
    let (mut numerator, mut denominator, mut suppression) = (S::ZERO, S::ZERO, S::ZERO);
    for (i, &fraction) in x.iter().enumerate() {
        if !full && f.permittivity_solvent[i] == 0 {
            continue;
        }
        let weight = if volume {
            fraction * S::from_f64(f.solvent_molar_volume_m3_per_mol[i])
        } else {
            fraction
        };
        numerator += weight * values[i];
        if !full {
            denominator += weight;
        }
        if suppressed {
            for (j, &ion) in x.iter().enumerate() {
                if f.charge_number[j] != 0 {
                    suppression += weight
                        * ion
                        * S::from_f64(f.ion_solvent_suppression_coefficient[i * x.len() + j]);
                }
            }
        }
    }
    let mut factor = S::ONE;
    if !full && f.permittivity_solvent_normalized {
        if denominator.center().partial_cmp(&S::Real::ZERO) != Some(std::cmp::Ordering::Greater) {
            return Err(DielectricError::FluidDomain(
                "permittivity has no solvent denominator".into(),
            ));
        }
        numerator /= denominator;
        if suppressed {
            factor += suppression / denominator;
        }
    }
    if suppressed {
        positive(factor, "invalid permittivity suppression denominator")?;
        numerator /= factor;
        positive(numerator, "invalid bulk relative permittivity")?;
    }
    Ok(numerator)
}

fn suppression<S: Scalar>(x: &[S], p: &Parameters<S>) -> S {
    let mut sum = S::ZERO;
    for (i, &fraction) in x.iter().enumerate() {
        if p.fixed.charge_number[i] != 0 {
            sum += fraction * p.ion_suppression_coefficient[i];
        }
    }
    S::ONE + sum
}

// Only the multipliers are invariant for the density-temperature forms.
// Preserve the multiplication order of the live density and each multiplier.
#[derive(Clone, Copy)]
pub(crate) enum Fixed<S> {
    Constant(S),
    Arithmetic(S),
    Density {
        fraction: S,
        volume: S,
        thermal: S,
        suppression: Option<S>,
    },
}

fn density_inputs<S: Scalar>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
) -> Result<Fixed<S>, DielectricError> {
    let form = p.fixed.permittivity_form;
    let arithmetic = form.is(Form::DensityTemperatureArithmetic);
    let (mut fraction, mut volume, mut temperature) = (S::ZERO, S::ZERO, S::ZERO);
    for (i, &xi) in x.iter().enumerate() {
        if p.fixed.charge_number[i] != 0 {
            continue;
        }
        let v = xi * p.dielectric_volume_m3_per_mol[i];
        if arithmetic {
            volume += v * (p.dielectric_temperature_k[i] / t - S::ONE);
        } else {
            fraction += xi;
            volume += v;
            temperature += xi * p.dielectric_temperature_k[i];
        }
    }
    if arithmetic {
        return Ok(Fixed::Arithmetic(volume));
    }
    let suppressed = density_temperature_ion_suppression(form);
    if suppressed {
        positive(fraction, "invalid permittivity solvent fraction")?;
    }
    let factor = suppressed.then(|| suppression(x, p));
    if let Some(value) = factor {
        positive(value, "invalid permittivity suppression denominator")?;
    }
    Ok(Fixed::Density {
        fraction,
        volume: volume / fraction,
        thermal: (temperature / fraction) / t - S::ONE,
        suppression: factor,
    })
}

impl<S: Scalar> Fixed<S> {
    fn evaluate(
        self,
        rho: S,
        p: &Parameters<S>,
        mode: DielectricUseMode,
    ) -> Result<S, DielectricError> {
        let form = p.fixed.permittivity_form;
        let (susceptibility, factor) = match self {
            Self::Constant(epsilon) => return Ok(epsilon),
            Self::Arithmetic(volume) => return Ok(S::ONE + rho * volume),
            Self::Density {
                fraction,
                volume,
                thermal,
                suppression,
            } => (rho * fraction * volume * thermal, suppression),
        };
        let Some(factor) = factor else {
            return Ok(S::ONE + susceptibility);
        };
        let bulk = if form.is(Form::DensityTemperatureIonSuppression) {
            (S::ONE + susceptibility) / factor
        } else {
            S::ONE + susceptibility / factor
        };
        if mode == DielectricUseMode::State {
            positive(bulk, "invalid bulk relative permittivity")?;
        }
        Ok(bulk)
    }
}

fn dipolar<S: Scalar>(t: S, rho: S, x: &[S], p: &Parameters<S>) -> S {
    let f = &p.fixed;
    let number = rho * S::from_f64(NUMBER_DENSITY_PER_ANGSTROM3);
    let (mut effective, mut correlation) = (S::ZERO, S::ZERO);
    for (i, &xi) in x.iter().enumerate() {
        effective += number
            * xi
            * (S::from_f64(f.dipole_scaling_dipole_unit2[i])
                * S::from_f64(DIPOLE_UNIT_SQUARED_J_ANGSTROM3)
                / (S::from_f64(PARTICLE_THERMAL_ENERGY_J_PER_K) * t)
                + S::from_f64(3.) * S::from_f64(f.polarizability_scaling_angstrom3[i]));
        correlation += xi * S::from_f64(f.correlation_integral_parameter[i]);
    }
    let y = S::from_f64(4. * PI) / S::from_f64(9.) * effective;
    let integral = S::ONE + correlation * ((-y).exp() - S::ONE);
    S::ONE
        + S::from_f64(3.) * y * (S::ONE + y + (S::from_f64(17. / 16.) * integral - S::ONE) * y * y)
}

fn mass_weighted<S: Scalar>(values: &[S], x: &[S], p: &Parameters<S>) -> S {
    let f = &p.fixed;
    let (mut mass, mut dielectric, mut fraction, mut ionic) = (S::ZERO, S::ZERO, S::ZERO, S::ZERO);
    let (mut solvent, mut count) = (0, 0);
    for (i, &xi) in x.iter().enumerate() {
        if f.charge_number[i] != 0 {
            ionic += xi * values[i];
        } else if f.relative_permittivity[i] > 0.
            || f.permittivity_term_component.contains(&(i as i32))
        {
            solvent = i;
            count += 1;
            fraction += xi;
            let weight = xi * S::from_f64(f.molar_mass_kg_per_mol[i]);
            mass += weight;
            dielectric += weight * values[i];
        }
    }
    if f.permittivity_form.is(Form::ComponentMixing) {
        if !f.charge_number.contains(&0) {
            return ionic;
        }
        if count == 1 && mass.center() == S::Real::ZERO {
            return x[solvent] * values[solvent] + ionic;
        }
        dielectric / mass * fraction + ionic
    } else {
        dielectric / mass / suppression(x, p)
    }
}

fn orientation_coefficients<S: Scalar>(t: S) -> Result<[S; 11], DielectricError> {
    let singular = S::from_f64(ORIENTATION_SINGULARITY_TEMPERATURE_K);
    check(
        t.center() > singular.center(),
        "IAPWS R8-97 requires T > 228 K",
    )?;
    let log_tau = (S::from_f64(ORIENTATION_REFERENCE_TEMPERATURE_K) / t).log();
    let mut coefficients = [S::ZERO; 11];
    coefficients[0] = S::ONE;
    for (n, i, j) in [
        (0.978224486826, 1, 0.25),
        (-0.957771379375, 1, 1.),
        (0.237511794148, 1, 2.5),
        (0.714692244396, 2, 1.5),
        (-0.298217036956, 3, 1.5),
        (-0.108863472196, 3, 2.5),
        (0.0949327488264, 4, 2.),
        (-0.00980469816509, 5, 2.),
        (0.0000165167634970, 6, 5.),
        (0.0000937359795772, 7, 0.5),
        (-0.000000000123179218720, 10, 10.),
    ] {
        coefficients[i] += S::from_f64(n) * (S::from_f64(j) * log_tau).exp();
    }
    coefficients[1] +=
        S::from_f64(0.00196096504426) * (S::from_f64(-1.2) * (t / singular - S::ONE).log()).exp();
    Ok(coefficients)
}

/// Positive root of 2(1-b)q² + (3-a-9b)q - (a+9b) = 0.
pub fn local_field_root<S: Scalar>(a: S, b: S) -> LocalFieldResponse<S> {
    let c = a + S::from_f64(9.) * b;
    let gap = S::ONE - b;
    let shift = c - S::from_f64(3.);
    let radical = (shift * shift + S::from_f64(8.) * gap * c).sqrt();
    let q = S::select_less(
        shift,
        S::ZERO,
        || S::from_f64(2.) * c / (radical - shift),
        || (shift + radical) / (S::from_f64(4.) * gap),
    );
    LocalFieldResponse {
        epsilon: S::ONE + q,
        susceptibility: q,
    }
}

fn local_field<S: Scalar>(
    t: S,
    rho: S,
    x: &[S],
    p: &Parameters<S>,
    scratch: &mut DielectricScratch<S>,
) -> Result<LocalFieldResponse<S>, DielectricError> {
    let f = &p.fixed;
    let common = f.local_field_reduction == LocalFieldReduction::CommonReducedDensity;
    let order = &f.local_field_order;
    let n = x.len();
    let partial = &mut scratch.partial;
    let u = &mut scratch.reduced;
    partial.resize(n, S::ZERO);
    u.resize(n, S::ZERO);
    u.fill(S::ZERO);
    let (mut total, mut a, mut b, mut cross) = (S::ZERO, S::ZERO, S::ZERO, S::ZERO);
    let mut susceptible = false;
    positive(t, "invalid local-field temperature")?;
    check(
        rho.center() >= S::Real::ZERO && rho.center().is_finite(),
        "invalid local-field density",
    )?;
    for &i in order {
        check(
            x[i].center() >= S::Real::ZERO && x[i].center().is_finite(),
            "invalid local-field fraction",
        )?;
        susceptible |= rho.center() > S::Real::ZERO
            && x[i].center() > S::Real::ZERO
            && (f.local_field_polarizability[i] > 0. || f.local_field_dipole[i] > 0.);
        partial[i] = rho * x[i];
        b += partial[i]
            * S::from_f64(
                PARTICLES_PER_MOL * f.local_field_polarizability[i]
                    / (3. * VACUUM_PERMITTIVITY_F_PER_M),
            );
        if f.charge_number[i] == 0 {
            u[i] = partial[i] * S::from_f64(f.local_field_reducing_volume[i]);
            total += u[i];
        }
    }
    check(
        b.center() >= S::Real::ZERO && b.center() < S::Real::ONE,
        "local-field B outside [0,1)",
    )?;
    if common {
        let inverse = S::ONE / (S::ONE + total);
        for (k, &i) in order.iter().enumerate() {
            for &j in &order[k + 1..] {
                let slot = i * n + j;
                let even = f.local_field_cross_even[slot];
                let odd = f.local_field_cross_odd[slot];
                if even == 0. && odd == 0. {
                    continue;
                }
                let difference = (u[j] - u[i]) * inverse;
                cross += S::from_f64(16.)
                    * u[i]
                    * u[j]
                    * inverse
                    * inverse
                    * (S::from_f64(even) + S::from_f64(odd) * difference);
            }
        }
    }
    for &i in order {
        let g = match f.local_field_orientation_law[i] {
            OrientationLaw::None => continue,
            OrientationLaw::WaterReference => {
                let poly = orientation_coefficients(t)?;
                let density = if common {
                    total / S::from_f64(f.local_field_reducing_volume[i])
                } else {
                    partial[i]
                };
                let delta = density / S::from_f64(ORIENTATION_CRITICAL_MOLAR_DENSITY_MOL_PER_M3);
                let mut g = poly[10];
                for &c in poly[..10].iter().rev() {
                    g = g * delta + c;
                }
                if common {
                    g *= cross.exp();
                }
                g
            }
            OrientationLaw::LogReducedDensity => {
                let y = if common { total } else { u[i] };
                let thermal = S::from_f64(f.local_field_e[i])
                    * (S::from_f64(f.local_field_reference_temperature[i]) / t - S::ONE);
                (y * (S::from_f64(f.local_field_b[i])
                    + thermal
                    + S::from_f64(f.local_field_d[i]) * y)
                    + cross)
                    .exp()
            }
        };
        positive(g, "invalid local-field orientation factor")?;
        let mut denominator = S::ONE;
        if local_field_ion_suppression(f.permittivity_form) {
            for &j in order {
                if f.charge_number[j] != 0 {
                    denominator +=
                        partial[j] * S::from_f64(f.local_field_suppression_volume[i * n + j]);
                }
            }
        }
        let mu = f.local_field_dipole[i];
        a += partial[i]
            * S::from_f64(
                PARTICLES_PER_MOL * mu * mu
                    / (VACUUM_PERMITTIVITY_F_PER_M * PARTICLE_THERMAL_ENERGY_J_PER_K),
            )
            * g
            / (denominator * t);
    }
    check(
        a.center() >= S::Real::ZERO && a.center().is_finite(),
        "invalid local-field A",
    )?;
    let result = local_field_root(a, b);
    let q = result.susceptibility.center();
    check(
        q.is_finite()
            && result.epsilon.center().is_finite()
            && if susceptible {
                q > S::Real::ZERO
            } else {
                q == S::Real::ZERO
            },
        "invalid local-field susceptibility",
    )?;
    Ok(result)
}

/// Evaluate a declared model with validated, component-indexed parameters.
/// Only suppressed density correlations allow signed interval trial values.
pub fn response<S: Scalar>(
    t: S,
    rho: S,
    x: &[S],
    p: &Parameters<S>,
    use_mode: DielectricUseMode,
    scratch: &mut DielectricScratch<S>,
) -> Result<LocalFieldResponse<S>, DielectricError> {
    response_on_path(t, rho, x, p, use_mode, scratch, None)
}

pub(crate) fn response_on_path<S: Scalar>(
    t: S,
    rho: S,
    x: &[S],
    p: &Parameters<S>,
    use_mode: DielectricUseMode,
    scratch: &mut DielectricScratch<S>,
    fixed: Option<&mut Option<Fixed<S>>>,
) -> Result<LocalFieldResponse<S>, DielectricError> {
    let form = p.fixed.permittivity_form;
    if !form.declared() {
        return Err(DielectricError::Declaration(
            "no permittivity form selected".into(),
        ));
    }
    if local_field_permittivity(form) {
        return local_field(t, rho, x, p, scratch);
    }
    let epsilon = if form.is(Form::DipolarPerturbation) {
        dipolar(t, rho, x, p)
    } else if let Some(inputs) = fixed.as_deref().copied().flatten() {
        inputs.evaluate(rho, p, use_mode)?
    } else {
        let inputs = if density_temperature_permittivity(form) {
            density_inputs(t, x, p)?
        } else {
            fill_values(t, p, &mut scratch.values);
            Fixed::Constant(
                if solvent_weighted_permittivity(form) || form.is(Form::FullSpeciesMoleWeighting) {
                    weighted(&scratch.values, x, p)?
                } else {
                    mass_weighted(&scratch.values, x, p)
                },
            )
        };
        if let Some(slot) = fixed {
            *slot = Some(inputs);
        }
        inputs.evaluate(rho, p, use_mode)?
    };
    Ok(LocalFieldResponse {
        epsilon,
        susceptibility: S::ZERO,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use DielectricUseMode::{Interval, State};
    use epcsaft_core::parameters::FixedParameters;
    use epcsaft_core::{Jet, Taylor, WiderFloat};
    use std::sync::Arc;

    fn close(actual: f64, expected: f64) {
        let bound = 1e-12 * expected.abs();
        assert!((actual - expected).abs() <= bound, "{actual} vs {expected}");
    }

    fn mixture() -> Parameters {
        Parameters {
            fixed: Arc::new(FixedParameters {
                charge_number: vec![0, 0, 1, -1],
                molar_mass_kg_per_mol: vec![0.02, 0.04, 0.02, 0.03],
                relative_permittivity: vec![80., 20., 8., 12.],
                permittivity_solvent: vec![1, 1, 0, 0],
                permittivity_solvent_normalized: true,
                solvent_molar_volume_m3_per_mol: vec![1e-5, 3e-5, 0., 0.],
                ion_solvent_suppression_coefficient: vec![
                    0., 0., 1., 3., 0., 0., 2., 4., 0., 0., 0., 0., 0., 0., 0., 0.,
                ],
                dipole_scaling_dipole_unit2: vec![2., 0., 0., 0.],
                polarizability_scaling_angstrom3: vec![0., 3., 0., 0.],
                correlation_integral_parameter: vec![0.5, 0., 0., 0.],
                ..Default::default()
            }),
            ion_suppression_coefficient: vec![0., 0., 1., 3.],
            dielectric_temperature_k: vec![900., 600., 0., 0.],
            dielectric_volume_m3_per_mol: vec![0.01, 0.02, 0., 0.],
            ..Default::default()
        }
    }

    #[test]
    fn legacy_mixing_and_suppression_bases() {
        let mut p = mixture();
        let mut scratch = DielectricScratch::default();
        let x = [0.6, 0.2, 0.1, 0.1];
        let y = 4. * PI / 9.
            * 1000.
            * NUMBER_DENSITY_PER_ANGSTROM3
            * (1.2 * DIPOLE_UNIT_SQUARED_J_ANGSTROM3 / (300. * PARTICLE_THERMAL_ENERGY_J_PER_K)
                + 1.8);
        let integral = 0.7 + 0.3 * (-y).exp();
        for (form, expected) in [
            (Form::SolventMoleWeighting, 65.),
            (Form::FullSpeciesMoleWeighting, 54.),
            (Form::SolventVolumeWeighting, 50.),
            (Form::SolventVolumeWeightingIonSuppression, 50. / 1.5),
            (Form::ComponentMixing, 56. * 0.8 + 2.),
            (Form::IonSuppression, 56. / 1.4),
            (Form::DensityTemperature, 18.5),
            (Form::DensityTemperatureArithmetic, 17.),
            (Form::DensityTemperatureIonSuppression, 18.5 / 1.4),
            (
                Form::DensityTemperatureSusceptibilitySuppression,
                1. + 17.5 / 1.4,
            ),
            (
                Form::DipolarPerturbation,
                1. + 3. * y * (1. + y + (17. * integral / 16. - 1.) * y * y),
            ),
        ] {
            Arc::make_mut(&mut p.fixed).permittivity_form = form.into();
            let value = response(300., 1000., &x, &p, State, &mut scratch).unwrap();
            close(value.epsilon, expected);
            assert_eq!(value.susceptibility, 0.);
        }
        let f = Arc::make_mut(&mut p.fixed);
        f.permittivity_form = Form::SolventMoleWeighting.into();
        f.permittivity_solvent_normalized = false;
        f.permittivity_solvent[1] = 0;
        close(
            response(300., 1000., &x, &p, State, &mut scratch)
                .unwrap()
                .epsilon,
            48.,
        );
    }

    #[test]
    fn component_laws_and_zero_solvent_tangent() {
        type J = Jet<f64, 4>;
        let mut p = Parameters::<J> {
            fixed: Arc::new(FixedParameters {
                permittivity_form: Form::ComponentMixing.into(),
                charge_number: vec![0, 1, -1],
                relative_permittivity: vec![80., 11., 11.],
                molar_mass_kg_per_mol: vec![0.018, 0.023, 0.035],
                permittivity_term_component: vec![0, 0, 0],
                permittivity_term_power: vec![1, 2, -1],
                permittivity_reference_temperature_k: vec![300., 0., 0.],
                ..Default::default()
            }),
            permittivity_term_coefficient: vec![
                J::constant(-0.2),
                J::constant(0.001),
                J::constant(300.),
            ],
            ..Default::default()
        };
        let t = J::seed(300., &[1., 1.]);
        let value = component_values(t, &p)[0];
        close(value.lanes()[0], 81.);
        close(value.lanes()[1], -0.2 - 1. / 300.);
        close(value.lanes()[3], 0.002 + 2. / 90000.);
        let x = J::seed(0., &[1., 1.]);
        let ion = (J::ONE - x) * J::constant(0.5);
        let mut scratch = Default::default();
        let result = response(
            J::constant(300.),
            J::ONE,
            &[x, ion, ion],
            &p,
            State,
            &mut scratch,
        )
        .unwrap();
        assert_eq!(result.epsilon.lanes(), &[11., 70., 70., 0.]);
        Arc::make_mut(&mut p.fixed).charge_number[0] = 1;
        let result = response(t, J::ONE, &[J::ZERO, ion, ion], &p, State, &mut scratch).unwrap();
        close(result.epsilon.center(), 11.);
    }

    #[test]
    fn solvent_and_interval_domains_remain_distinct() {
        let mut p = mixture();
        let absent = [0., 0., 0.5, 0.5];
        let mut scratch = Default::default();
        let run = |p: &Parameters, mode, x: &[f64], scratch: &mut _| {
            response(300., 1000., x, p, mode, scratch)
        };
        assert!(matches!(
            run(&p, State, &absent, &mut scratch),
            Err(DielectricError::Declaration(_))
        ));
        Arc::make_mut(&mut p.fixed).permittivity_form = Form::SolventVolumeWeighting.into();
        assert!(matches!(
            run(&p, State, &absent, &mut scratch),
            Err(DielectricError::FluidDomain(_))
        ));
        let x = [0.8, 0., 0.1, 0.1];
        p.dielectric_temperature_k[0] = 150.;
        for form in [
            Form::DensityTemperatureIonSuppression,
            Form::DensityTemperatureSusceptibilitySuppression,
        ] {
            Arc::make_mut(&mut p.fixed).permittivity_form = form.into();
            assert!(matches!(
                run(&p, Interval, &absent, &mut scratch),
                Err(DielectricError::BulkPermittivityDomain(_))
            ));
            assert!(matches!(
                run(&p, State, &x, &mut scratch),
                Err(DielectricError::BulkPermittivityDomain(_))
            ));
            assert!(run(&p, Interval, &x, &mut scratch).unwrap().epsilon < 0.);
        }
        p.ion_suppression_coefficient[2] = -20.;
        assert!(matches!(
            run(&p, Interval, &x, &mut scratch),
            Err(DielectricError::BulkPermittivityDomain(_))
        ));
    }

    fn field<S: Scalar>() -> Parameters<S> {
        Parameters {
            fixed: Arc::new(FixedParameters {
                permittivity_form: Form::LocalFieldDensity.into(),
                charge_number: vec![0, 0, 1],
                local_field_order: vec![1, 0, 2],
                local_field_orientation_law: vec![
                    OrientationLaw::WaterReference,
                    OrientationLaw::None,
                    OrientationLaw::None,
                ],
                local_field_dipole: vec![6.138e-30, 0., 0.],
                local_field_polarizability: vec![1.636e-40, 0., 0.],
                local_field_reducing_volume: vec![0.00002, 0.00001, 0.],
                local_field_cross_even: vec![0.; 9],
                local_field_cross_odd: vec![0.; 9],
                local_field_suppression_volume: vec![0.; 9],
                local_field_b: vec![0.2, 0., 0.],
                local_field_e: vec![0.3, 0., 0.],
                local_field_d: vec![-0.1, 0., 0.],
                local_field_reference_temperature: vec![330., 0., 0.],
                ..Default::default()
            }),
            ..Default::default()
        }
    }

    #[test]
    fn vacuum_optical_and_reference_limits() {
        let p = field();
        let mut scratch = Default::default();
        let mut at = |rho| response(300., rho, &[1., 0., 0.], &p, State, &mut scratch).unwrap();
        let vacuum = at(0.);
        assert_eq!((vacuum.epsilon, vacuum.susceptibility), (1., 0.));
        let slope = PARTICLES_PER_MOL / VACUUM_PERMITTIVITY_F_PER_M
            * (1.636e-40 + 6.138e-30_f64.powi(2) / (3. * PARTICLE_THERMAL_ENERGY_J_PER_K * 300.));
        let rho = 2_f64.powi(-55) / slope;
        let dilute = at(rho);
        assert_eq!(dilute.epsilon, 1.);
        close(dilute.susceptibility / rho, slope);
        // Native local_field_response at the reference release point with Engine constants.
        close(at(55317.35).epsilon, 77.7479132812964);
        close(local_field_root(0., 0.125).epsilon, 1.25 / 0.875);
        let value = response(300., 100., &[0., 0., 1.], &p, State, &mut scratch).unwrap();
        assert_eq!(value.susceptibility, 0.);
    }

    #[test]
    fn ordered_common_density_and_ion_attenuation() {
        let mut p = field();
        let f = Arc::make_mut(&mut p.fixed);
        f.local_field_orientation_law[0] = OrientationLaw::LogReducedDensity;
        f.local_field_cross_even[3] = 0.1;
        f.local_field_cross_odd[3] = -0.2;
        f.local_field_suppression_volume[2] = 0.00016;
        let mut scratch = Default::default();
        for common in [false, true] {
            let (u, v) = (0.6_f64, 0.15);
            let y = if common { u + v } else { u };
            let cross = if common {
                16. * v * u / (1. + y).powi(2) * (0.1 - 0.2 * (u - v) / (1. + y))
            } else {
                0.
            };
            let g = (y * (0.23 - 0.1 * y) + cross).exp();
            for attenuated in [false, true] {
                let f = Arc::make_mut(&mut p.fixed);
                f.local_field_reduction = if common {
                    LocalFieldReduction::CommonReducedDensity
                } else {
                    LocalFieldReduction::PartialDensity
                };
                f.permittivity_form = if attenuated {
                    Form::LocalFieldDensityIonSuppression
                } else {
                    Form::LocalFieldDensity
                }
                .into();
                let e = response(300., 50000., &[0.6, 0.3, 0.1], &p, State, &mut scratch)
                    .unwrap()
                    .epsilon;
                let b = 30000. * PARTICLES_PER_MOL * 1.636e-40 / (3. * VACUUM_PERMITTIVITY_F_PER_M);
                let recovered = (2. * (1. - b) * e * e - (1. + 5. * b) * e - (1. + 2. * b)) / e;
                let factor = if attenuated { 1.8 } else { 1. };
                close(
                    recovered,
                    30000. * PARTICLES_PER_MOL * 6.138e-30_f64.powi(2) * g
                        / (VACUUM_PERMITTIVITY_F_PER_M
                            * PARTICLE_THERMAL_ENERGY_J_PER_K
                            * 300.
                            * factor),
                );
            }
        }
    }

    #[test]
    fn reference_density_reduction_and_suppression_actions() {
        type T = Taylor<f64, 6>;
        let mut p = field::<T>();
        let f = Arc::make_mut(&mut p.fixed);
        f.local_field_polarizability[0] = 0.;
        f.local_field_suppression_volume[2] = 0.00016;
        let rho = T::seed(50000., 50000.);
        let t = T::constant(300.);
        let mut scratch = Default::default();
        let x = [T::constant(0.6), T::constant(0.3), T::constant(0.1)];
        // With V_1 / V_0 = 1/2 the common density for solvent 0
        // equals the pure partial-density result evaluated at 0.75 rho.
        let base = response(
            t,
            rho * T::constant(0.75),
            &[T::ONE, T::ZERO, T::ZERO],
            &p,
            State,
            &mut scratch,
        )
        .unwrap();
        let f = Arc::make_mut(&mut p.fixed);
        f.local_field_reduction = LocalFieldReduction::CommonReducedDensity;
        f.permittivity_form = Form::LocalFieldDensityIonSuppression.into();
        let mixed = response(t, rho, &x, &p, State, &mut scratch).unwrap();
        let recover = |e: T| (T::constant(2.) * e + T::ONE) * (e - T::ONE) / e;
        let expected = recover(base.epsilon) * T::constant(0.6 / 0.75)
            / (T::ONE + rho * T::constant(0.000016));
        for i in 0..6 {
            close(recover(mixed.epsilon).derivative(i), expected.derivative(i));
        }
    }

    #[test]
    fn field_operand_boundaries() {
        let mut p = field();
        let mut scratch = Default::default();
        for (t, rho, x) in [
            (0., 1., 1.),
            (ORIENTATION_SINGULARITY_TEMPERATURE_K, 1., 1.),
            (300., -1., 1.),
            (300., f64::INFINITY, 1.),
            (300., 1., -1.),
            (300., 1., f64::NAN),
            (300., 1e6, 1.),
        ] {
            assert!(matches!(
                response(t, rho, &[x, 0., 0.], &p, State, &mut scratch),
                Err(DielectricError::BulkPermittivityDomain(_))
            ));
        }
        // At 300 K the reference polynomial changes sign while B is still below one.
        assert!(response(300., 100000., &[1., 0., 0.], &p, State, &mut scratch).is_ok());
        assert_eq!(
            response(300., 120000., &[1., 0., 0.], &p, State, &mut scratch).unwrap_err(),
            DielectricError::BulkPermittivityDomain(
                "invalid local-field orientation factor".into()
            )
        );
        let f = Arc::make_mut(&mut p.fixed);
        f.local_field_orientation_law[0] = OrientationLaw::None;
        f.local_field_polarizability[0] = 0.;
        assert!(matches!(
            response(300., 1., &[1., 0., 0.], &p, State, &mut scratch),
            Err(DielectricError::BulkPermittivityDomain(_))
        ));
    }

    #[test]
    fn root_quadratic_across_switch_through_fifth_order() {
        type T = Taylor<WiderFloat, 6>;
        for center in [
            0.25,
            1.875_f64.next_down(),
            1.875,
            1.875_f64.next_up(),
            100.,
        ] {
            let a = T::seed(WiderFloat::from_f64(center), WiderFloat::from_f64(0.8));
            let b = T::seed(WiderFloat::from_f64(0.125), WiderFloat::from_f64(-0.03));
            let q = local_field_root(a, b).susceptibility;
            let c = a + T::from_f64(9.) * b;
            let first = T::from_f64(2.) * (T::ONE - b) * q * q;
            let second = (T::from_f64(3.) - c) * q;
            for i in 0..6 {
                let scale =
                    first.derivative(i).abs() + second.derivative(i).abs() + c.derivative(i).abs();
                assert!(
                    (first + second - c).derivative(i).abs() <= WiderFloat::from_f64(1e-12) * scale
                );
            }
        }
    }
}
