//! Physical values and first directional derivatives in observation units.
use super::*;
use crate::coordinates::reaction_direction;
use DensityBranch::{Liquid, Unspecified};
use Status::{
    ActionUnavailable as NoAction, DensityUnavailable as NoDensity, InadmissibleTrial as Invalid,
    MissingMolarMass, ReferenceUnavailable as NoReference, ThermochemistryUnavailable as NoThermal,
};
use epcsaft_core::{
    numerical_policy::{COMPOSITION_SUM_TOLERANCE, OSMOTIC_MOLALITY_FLOOR},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eq::declared::{Intensive, ReactionLaw};
use epcsaft_props::{
    ReactionLogPolynomial,
    actions::{
        ParameterActionDirection, PressureActionDirection as Direction, PropertyActionBatch,
        PropertyActionStatus as Action,
    },
    density::DensityError,
    reaction_log_value,
    reference::{ElectrolyteInputDirection, Formula},
};

#[derive(Clone, Copy)]
pub(super) enum Axis<'a> {
    Parameter(usize),
    Input(&'a ObservationInputDirection),
}
use Axis::*;
fn require(condition: bool) -> Outcome<()> {
    condition.then_some(()).ok_or(Invalid)
}
fn formula(r: &Observation) -> Formula {
    Formula {
        ions: r.ion_indices,
        stoichiometry: r.stoichiometry,
    }
}
fn mass(m: &HelmholtzModel, x: &[f64]) -> Outcome<f64> {
    let masses = &m.parameters().fixed.molar_mass_kg_per_mol;
    x.iter()
        .enumerate()
        .filter(|(_, v)| **v != 0.)
        .try_fold(0., |sum, (i, v)| {
            masses
                .get(i)
                .copied()
                .filter(|a| positive(*a))
                .map(|a| sum + a * v)
                .ok_or(MissingMolarMass)
        })
}
fn solvent(m: &HelmholtzModel, x: &[f64]) -> Outcome<usize> {
    let mut indices = x
        .iter()
        .zip(&m.parameters().fixed.charge_number)
        .enumerate()
        .filter(|(_, (v, z))| **v > 0. && **z == 0);
    let i = indices.next().ok_or(Invalid)?.0;
    require(indices.next().is_none())?;
    let mw = m
        .parameters()
        .fixed
        .molar_mass_kg_per_mol
        .get(i)
        .copied()
        .filter(|v| positive(*v))
        .ok_or(MissingMolarMass)?;
    let solute = x
        .iter()
        .enumerate()
        .filter(|(j, _)| *j != i)
        .map(|(_, v)| v)
        .sum::<f64>();
    require(solute / (x[i] * mw) >= OSMOTIC_MOLALITY_FLOOR.value)?;
    Ok(i)
}
pub(super) fn validate(r: &Observation, m: &HelmholtzModel) -> Outcome<()> {
    let s = spec(r.kind);
    let x = &r.composition;
    if r.kind == LogEquilibriumConstant {
        require(r.form == ResidualForm::Difference)?;
        // Keep an out-of-interval declaration as an inadmissible trial.
        // Design scoring still needs the other candidate rows.
        if r.problem.is_none()
            && r.reactions.iter().any(|v| {
                v.name == r.reaction
                    && matches!(
                        &v.law, ReactionLaw::Correlation(c)
                        if !(c.temperature_min..=c.temperature_max).contains(&r.temperature)
                    )
            })
        {
            return require(
                positive(r.temperature)
                    && !r.reaction.is_empty()
                    && r.reactions.iter().filter(|v| v.name == r.reaction).count() == 1,
            );
        }
        return law(r, None, &mut ReferenceCache::new(m)).map(|_| ());
    }
    require(positive(r.temperature))?;
    m.validate_electroneutrality(x).map_err(|_| Invalid)?;
    if s.virial {
        return require(m.parameters().fixed.charge_number.iter().all(|&z| z == 0));
    }
    require(positive(r.pressure))?;
    if r.mass_basis || r.kind == SpeedOfSound {
        mass(m, x)?;
    }
    if s.mixing {
        require(
            r.branch != Unspecified
                && r.pure_branches.len() == x.len()
                && x.iter()
                    .zip(&r.pure_branches)
                    .all(|(v, b)| *v == 0. || *b != Unspecified),
        )?
    }
    if s.insertion {
        require(r.branch == Liquid && r.species.len() == 1 && x.get(r.species[0]) == Some(&0.))?
    }
    if s.family == Family::Response {
        require(r.branch != Unspecified)?
    }
    if !s.electrolyte {
        return Ok(());
    }
    require(r.branch == Liquid && r.molality.is_finite() && r.molality >= 0.)?;
    if r.kind == BulkRelativePermittivity {
        if !r.reference_composition.is_empty() {
            m.validate_electroneutrality(&r.reference_composition)
                .map_err(|_| Invalid)?;
        }
        return Ok(());
    }
    if r.kind == MixtureOsmoticCoefficient {
        return solvent(m, x).map(|_| ());
    }
    let check = |a: &[f64]| {
        m.validate_composition(a).map_err(|_| Invalid)?;
        mass(m, a)?;
        m.formula_composition(a, formula(r), 1.)
            .map_err(|_| Invalid)
    };
    check(x)?;
    if let Some(v) = &r.finite_solute_molalities {
        require(
            v.len() == x.len()
                && v.iter().all(|a| a.is_finite() && *a >= 0.)
                && x.iter().filter(|a| **a > 0.).count() == 1
                && v.iter().zip(x).all(|(a, b)| *b == 0. || *a == 0.)
                && r.molality > 0.
                && r.ion_indices.iter().all(|&i| v[i] > 0.),
        )?;
        // Mixed salts may share the anion. Match the selected cation on the
        // same mole-fraction basis as the full solution charge balance.
        let z = &m.parameters().fixed.charge_number;
        let mw = mass(m, x)?;
        let total = 1. + mw * v.iter().sum::<f64>();
        let charge = v.iter().zip(z).map(|(a, &b)| a * f64::from(b)).sum::<f64>();
        let j = usize::from(z[r.ion_indices[0]] < 0);
        let gap = v[r.ion_indices[j]] - f64::from(r.stoichiometry[j]) * r.molality;
        require(
            total.is_finite()
                && [charge, gap]
                    .into_iter()
                    .all(|a| (mw * a / total).abs() <= COMPOSITION_SUM_TOLERANCE.value),
        )?;
    }
    if r.kind == OsmoticCoefficient {
        require(
            r.molality >= OSMOTIC_MOLALITY_FLOOR.value
                && x.iter().filter(|a| **a > 0.).count() == 1,
        )?
    }
    if matches!(r.kind, SolvationGibbsEnergy | TransferGibbsEnergy) {
        require(r.species.len() == 1 && r.ion_indices.contains(&r.species[0]))?
    }
    if r.kind == TransferGibbsEnergy {
        check(&r.reference_composition)?;
    }
    Ok(())
}
fn law(r: &Observation, axis: Option<Axis>, cache: &mut ReferenceCache<'_>) -> Outcome<f64> {
    let (t, laws) = if let Some(problem) = &r.problem {
        let Intensive::Fixed(t) = problem.inputs().specification.temperature else {
            return Err(Invalid);
        };
        (t, &problem.inputs().reactions)
    } else {
        (r.temperature, &r.reactions)
    };
    require(positive(t) && !r.reaction.is_empty())?;
    let mut named = laws.iter().filter(|a| a.name == r.reaction);
    let source = named.next().ok_or(NoThermal)?;
    require(named.next().is_none())?;
    let (value, dt, tref) = match &source.law {
        ReactionLaw::EquilibriumConstant(k) if positive(*k) => (k.ln(), 0., 1.),
        ReactionLaw::EquilibriumConstant(_) => return Err(Status::NonpositiveLogArgument),
        ReactionLaw::Correlation(c) => {
            require((c.temperature_min..=c.temperature_max).contains(&t))?;
            let [a, b, cc, d, e, f] = c.coefficients;
            let law = ReactionLogPolynomial {
                a,
                b,
                c: cc,
                d,
                e,
                f,
                reference_temperature: c.reference_temperature,
                temperature_min: c.temperature_min,
                temperature_max: c.temperature_max,
                standard_state_id: c.standard_state_id.clone(),
            };
            let v = cache.reaction_properties(&law, t).map_err(|_| NoThermal)?;
            (v.ln_k, v.derivative, c.reference_temperature)
        }
        _ => return Err(NoThermal),
    };
    match axis {
        None => Ok(value),
        Some(Parameter(_)) => Ok(0.),
        Some(Input(i)) => {
            let mut v = dt * i.temperature;
            if let Some(target) = &i.reaction {
                if target.coefficient == crate::coordinates::ReactionCoefficient::EnthalpyShift
                    && !positive(target.pivot_temperature)
                {
                    return Err(NoAction);
                }
                let [a, b, c, d] = reaction_direction(target);
                let shift = ReactionLogPolynomial {
                    a,
                    b,
                    c,
                    d,
                    reference_temperature: tref,
                    ..Default::default()
                };
                v += target.multiplier(&r.reaction)
                    * reaction_log_value(&shift, t, 0).map_err(|_| NoAction)?;
            }
            Ok(v)
        }
    }
}
fn pressure(
    m: &HelmholtzModel,
    r: &Observation,
    x: &[f64],
    branch: DensityBranch,
    obs: &[PropertyObservable],
    d: Option<&Direction>,
) -> Outcome<PropertyActionBatch> {
    let b = m
        .pressure_actions(
            r.temperature,
            r.pressure,
            x,
            branch,
            obs,
            d.map_or(&[], std::slice::from_ref),
        )
        .map_err(|_| if d.is_some() { NoAction } else { NoDensity })?;
    if b.density_status != Action::Available {
        return Err(NoDensity);
    }
    Ok(b)
}
fn read(b: &PropertyActionBatch, index: usize, derivative: bool) -> Outcome<f64> {
    let a = b.results.get(index).ok_or(NoAction)?;
    if derivative { a.action } else { a.value }.ok_or(match a.status {
        Action::MissingThermochemistry | Action::OutsideInterval => NoThermal,
        Action::MissingMolarMass => MissingMolarMass,
        Action::DensityUnavailable => NoDensity,
        Action::Nonfinite => Status::Nonfinite,
        _ => NoAction,
    })
}
fn phi(m: &HelmholtzModel, r: &Observation, x: &[f64], i: usize, d: &Direction) -> Outcome<f64> {
    read(
        &pressure(
            m,
            r,
            x,
            Liquid,
            &[PropertyObservable::LogFugacityCoefficient],
            Some(d),
        )?,
        i,
        true,
    )
}
fn pure(n: usize, i: usize) -> Vec<f64> {
    let mut x = vec![0.; n];
    x[i] = 1.;
    x
}
fn fixed(d: &Direction) -> Direction {
    Direction {
        composition: vec![0.; d.composition.len()],
        ..d.clone()
    }
}
pub(super) fn predict(
    m: &HelmholtzModel,
    r: &Observation,
    cache: &mut ReferenceCache<'_>,
    anchor: Option<f64>,
) -> Prediction {
    let mut p = Prediction::default();
    if !is_pressure_closed(r.kind) {
        let value = match spec(r.kind).family {
            Family::Excess => excess(m, r, None, Some(&mut p)),
            Family::Insertion => insertion(m, r, None, Some(&mut p)),
            _ => evaluate(m, r, None, cache),
        };
        p.finish(r, value);
        return p;
    }
    let point = reference::PressurePoint {
        temperature: r.temperature,
        pressure: r.pressure,
        composition: &r.composition,
        branch: r.branch,
    };
    let property = spec(r.kind).response;
    let continued = anchor
        .and_then(|rho| {
            m.density_root(
                r.temperature,
                r.pressure,
                &r.composition,
                epcsaft_props::density::DensityRequest {
                    branch: r.branch,
                    start: epcsaft_props::density::DensityStart::Anchor(rho),
                    ..Default::default()
                },
            )
            .inspect_err(|error| {
                p.first_numerical_failure = match error {
                    DensityError::Structure(e) => e.first_numerical_failure.clone(),
                    DensityError::DensityUnavailable(epcsaft_core::Failure::Convergence(c)) => {
                        Some((**c).clone())
                    }
                    _ => None,
                };
            })
            .ok()
        })
        .filter(|v| v.regular() && v.branch == r.branch);
    let result = match continued {
        Some(root) => m.pressure_actions_at_root(
            r.temperature,
            r.pressure,
            &r.composition,
            property.as_slice(),
            &[],
            &root,
        ),
        None => cache.pressure_value(point, property.as_slice()),
    };
    match result {
        Ok(batch) => {
            if let Some(root) = &batch.root {
                p.convergence = Some(root.convergence.clone());
                if p.first_numerical_failure.is_none() {
                    p.first_numerical_failure
                        .clone_from(&root.first_numerical_failure);
                }
                p.branch = Some(root.branch);
                p.stable_root_count = root.stable_root_count;
                p.anchor_density = root.regular().then_some(root.molar_density);
            }
            p.finish(r, fluid_value(m, r, &batch, property.map(|_| 0), None));
            if p.status == NoDensity {
                p.refused_operation = Some(RefusedOperation::DensityClosure);
                p.message = batch.density_message;
            }
        }
        Err(e) => p.fail(NoDensity, format!("{e:?}")),
    }
    p
}
fn fluid(m: &HelmholtzModel, r: &Observation, d: Option<&Direction>) -> Outcome<f64> {
    let prop = spec(r.kind).response;
    let b = pressure(m, r, &r.composition, r.branch, prop.as_slice(), d)?;
    fluid_value(m, r, &b, prop.map(|_| 0), d)
}
pub(super) fn fluid_value(
    m: &HelmholtzModel,
    r: &Observation,
    b: &PropertyActionBatch,
    property: Option<usize>,
    d: Option<&Direction>,
) -> Outcome<f64> {
    if b.density_status != Action::Available {
        return Err(NoDensity);
    }
    if let Some(j) = property {
        return read(b, j, d.is_some());
    }
    let rho = b.molar_density.ok_or(NoDensity)?;
    let mw = if r.mass_basis {
        mass(m, &r.composition)?
    } else {
        1.
    };
    if let Some(d) = d {
        let drho = b.density_action.first().ok_or(NoAction)?;
        let dm = if r.mass_basis {
            mass(m, &d.composition)?
        } else {
            0.
        };
        Ok(drho * mw + rho * dm)
    } else {
        Ok(rho * mw)
    }
}
fn excess(
    m: &HelmholtzModel,
    r: &Observation,
    d: Option<&Direction>,
    evidence: Option<&mut Prediction>,
) -> Outcome<f64> {
    let x = &r.composition;
    let v = m
        .mixing_properties(r.temperature, r.pressure, x, r.branch, &r.pure_branches)
        .map_err(|_| NoReference)?;
    if let Some(p) = evidence {
        p.mixing = Some(Arc::new(v.clone()));
    }
    let heat = r.kind == ExcessEnthalpy;
    let y = if heat {
        v.excess_enthalpy
    } else {
        v.excess_volume
    }
    .ok_or(NoReference)?;
    let Some(d) = d else { return Ok(y) };
    // Keep the admitted pure branches and mixture root for every term of
    // dY^E = dY - sum_i (x_i dY_i + Y_i dx_i).
    let endpoint = |reference: &epcsaft_props::reference::MixingReference,
                    d: &Direction|
     -> Outcome<(f64, f64)> {
        let state = reference.state.as_ref().ok_or(NoReference)?;
        let observable = heat.then_some(PropertyObservable::ResidualEnthalpy);
        let b = m
            .pressure_actions_at_root(
                r.temperature,
                r.pressure,
                &state.composition,
                observable.as_slice(),
                std::slice::from_ref(d),
                &state.root,
            )
            .map_err(|_| NoAction)?;
        if heat {
            Ok((read(&b, 0, false)?, read(&b, 0, true)?))
        } else {
            let rho = b.molar_density.ok_or(NoDensity)?;
            Ok((
                rho.recip(),
                -b.density_action.first().ok_or(NoAction)? / rho.powi(2),
            ))
        }
    };
    let mut dy = endpoint(&v.mixture, d)?.1;
    for (i, &amount) in x.iter().enumerate().filter(|(_, a)| **a > 0.) {
        let (a, da) = endpoint(&v.pure[i], &fixed(d))?;
        dy -= d.composition[i] * a + amount * da;
    }
    Ok(dy)
}
fn insertion(
    m: &HelmholtzModel,
    r: &Observation,
    d: Option<&Direction>,
    evidence: Option<&mut Prediction>,
) -> Outcome<f64> {
    let x = &r.composition;
    let i = r.species[0];
    let h = m
        .henry_constants(r.temperature, r.pressure, x, &r.species)
        .map_err(|_| NoReference)?
        .pop()
        .ok_or(NoReference)?;
    if let Some(p) = evidence {
        p.insertion = Some(Arc::new(h.clone()));
    }
    let henry = r.kind == HenryConstant;
    let y = if henry {
        h.henry_constant_px
    } else {
        h.log_gamma_infinity
    }
    .ok_or(NoReference)?;
    let Some(d) = d else { return Ok(y) };
    let dl = phi(m, r, x, i, d).map_err(|_| NoAction)?;
    Ok(if henry {
        y * dl
    } else {
        dl - phi(m, r, &pure(x.len(), i), i, &fixed(d))?
    })
}
fn permittivity(
    m: &HelmholtzModel,
    r: &Observation,
    d: &Direction,
    column: Option<usize>,
    derivative: bool,
) -> Outcome<f64> {
    let mut theta = vec![0.; m.active_parameters().len()];
    if let Some(i) = column {
        theta[i] = 1.
    }
    let endpoint = |x: &[f64], d: &Direction| -> Outcome<(f64, f64)> {
        let b = pressure(m, r, x, Liquid, &[], derivative.then_some(d))?;
        // Valid neutral models without a dielectric law have zero response.
        if !m.parameters().fixed.permittivity_form.declared() {
            return Ok((0., 0.));
        }
        let width = if derivative { 2 } else { 1 };
        let fractions = x
            .iter()
            .zip(&d.composition)
            .map(|(&a, &b)| [a, b][..width].to_vec())
            .collect::<Vec<_>>();
        let e = m
            .bulk_relative_permittivity_series(
                &[r.temperature, d.temperature][..width],
                &[
                    b.molar_density.ok_or(NoDensity)?,
                    if derivative {
                        *b.density_action.first().ok_or(NoAction)?
                    } else {
                        0.
                    },
                ][..width],
                &fractions,
                &theta,
            )
            .map_err(|_| NoReference)?;
        Ok((e[0], if derivative { e[1] } else { 0. }))
    };
    let (a, da) = endpoint(&r.composition, d)?;
    let (b, db) = if r.reference_composition.is_empty() {
        (1., 0.)
    } else {
        endpoint(&r.reference_composition, &fixed(d))?
    };
    Ok(if derivative {
        (da - a * db / b) / b
    } else {
        a / b
    })
}
fn electrolyte(
    m: &HelmholtzModel,
    r: &Observation,
    d: &Direction,
    axis: Option<Axis>,
    cache: &mut ReferenceCache<'_>,
) -> Outcome<f64> {
    let (t, p, x) = (r.temperature, r.pressure, &r.composition);
    if r.kind == BulkRelativePermittivity {
        return permittivity(
            m,
            r,
            d,
            if let Some(Parameter(i)) = axis {
                Some(i)
            } else {
                None
            },
            axis.is_some(),
        );
    }
    if r.kind == MixtureOsmoticCoefficient {
        let s = solvent(m, x)?;
        let solvent = pure(x.len(), s);
        let reference = cache
            .solvent_reference(t, p, &solvent, None)
            .map_err(|_| NoReference)?;
        let a = m
            .solvent_activity(t, p, x, &reference)
            .map_err(|_| NoReference)?;
        let value = a.osmotic_coefficient.ok_or(NoReference)?;
        return match axis {
            None => Ok(value),
            Some(Parameter(j)) => a.osmotic_parameter_derivative[j].ok_or(NoAction),
            Some(Input(_)) => Err(NoAction),
        };
    }
    if r.kind == MeanIonicActivityCoefficient && r.molality == 0. {
        return match axis {
            None => Ok(1.),
            Some(Parameter(_)) => Ok(0.),
            _ => Err(NoAction),
        };
    }
    let mut reference = |x: &[f64]| {
        cache
            .solvent_reference(t, p, x, Some(formula(r)))
            .map_err(|_| NoReference)
    };
    let a = reference(x)?;
    if activity(r.kind) {
        let v = if let Some(values) = &r.finite_solute_molalities {
            m.electrolyte_activity_with_molalities(t, p, x, r.molality, &a, values)
        } else {
            m.electrolyte_activity(t, p, x, r.molality, &a)
        }
        .map_err(|_| NoReference)?;
        let mean = r.kind == MeanIonicActivityCoefficient;
        return match axis {
            None => {
                if mean {
                    Ok(v.mean_ionic_molality_scale)
                } else {
                    v.solvent
                        .and_then(|s| s.osmotic_coefficient)
                        .ok_or(NoReference)
                }
            }
            Some(Parameter(j)) => if mean {
                v.mean_ionic_parameter_derivative[j]
            } else {
                v.solvent.and_then(|s| s.osmotic_parameter_derivative[j])
            }
            .ok_or(NoAction),
            Some(Input(i)) => {
                if r.finite_solute_molalities.is_some() || d.composition.iter().any(|&a| a != 0.) {
                    return Err(NoAction);
                }
                let g = m
                    .electrolyte_input_action(
                        &a,
                        &v,
                        r.molality,
                        ElectrolyteInputDirection {
                            temperature: i.temperature,
                            pressure: i.pressure,
                            molality: i.molality,
                        },
                    )
                    .map_err(|_| NoAction)?;
                if mean {
                    Ok(g.mean_ionic)
                } else {
                    g.osmotic.ok_or(NoAction)
                }
            }
        };
    }
    let i = r.species[0];
    let slot = usize::from(i == r.ion_indices[1]);
    let endpoint =
        |a: std::rc::Rc<epcsaft_props::reference::InfiniteDilutionReference>| -> Outcome<f64> {
            let value = a.log_fugacity.ok_or(NoReference)?[slot];
            Ok(R * match axis {
                None => t * value,
                Some(Parameter(j)) => t * a.parameter_derivative[j][slot].ok_or(NoAction)?,
                Some(Input(_)) => return Err(NoAction),
            })
        };
    let mut v = endpoint(a)?;
    if r.kind == TransferGibbsEnergy {
        v -= endpoint(reference(&r.reference_composition)?)?
    }
    Ok(v)
}
pub(super) fn evaluate(
    m: &HelmholtzModel,
    r: &Observation,
    axis: Option<Axis>,
    cache: &mut ReferenceCache<'_>,
) -> Outcome<f64> {
    let s = spec(r.kind);
    let x = &r.composition;
    let mut d = Direction {
        composition: vec![0.; x.len()],
        ..Default::default()
    };
    match axis {
        Some(Parameter(j)) => d.parameter.push(ParameterActionDirection {
            coordinate: m.active_parameters()[j].clone(),
            value: 1.,
        }),
        Some(Input(i)) => {
            if i.reaction.is_some() && r.kind != LogEquilibriumConstant {
                if i.temperature != 0.
                    || i.pressure != 0.
                    || i.molality != 0.
                    || i.analytical_solute_molality != 0.
                    || !i.feed.is_empty()
                    || !i.composition.is_empty()
                {
                    return Err(NoAction);
                }
                return Ok(0.);
            }
            if s.reference
                || s.virial
                || (s.electrolyte && !activity(r.kind))
                || ![i.temperature, i.pressure, i.molality]
                    .into_iter()
                    .all(f64::is_finite)
                || i.analytical_solute_molality != 0.
                || i.molality != 0. && !activity(r.kind)
                || i.pressure != 0. && r.kind == LogEquilibriumConstant
                || !i.feed.is_empty() && !i.composition.is_empty()
            {
                return Err(NoAction);
            }
            let dx = if i.feed.is_empty() {
                &i.composition
            } else {
                &i.feed
            };
            if !dx.is_empty() {
                if r.kind == LogEquilibriumConstant
                    || dx.len() != x.len()
                    || dx
                        .iter()
                        .zip(x)
                        .any(|(v, a)| !v.is_finite() || *a == 0. && *v != 0.)
                {
                    return Err(NoAction);
                }
                d.composition.clone_from(dx);
            }
            d.temperature = i.temperature;
            d.pressure = i.pressure;
        }
        None => {}
    }
    let dir = axis.map(|_| &d);
    match s.family {
        Family::Law => law(r, axis, cache),
        Family::Pressure | Family::Response => fluid(m, r, dir),
        Family::Excess => excess(m, r, dir, None),
        Family::Insertion => insertion(m, r, dir, None),
        Family::Electrolyte => electrolyte(m, r, &d, axis, cache),
        Family::Virial => {
            let second = r.kind == SecondVirial;
            // Parameter columns are read as one batch by differentiate.
            if axis.is_some() {
                return Err(NoAction);
            }
            let v = m
                .virial_coefficients(r.temperature, x, false, false)
                .map_err(|_| Status::CentralSolveUnavailable)?;
            Ok(if second { v.second } else { v.third })
        }
        _ => Err(Status::NotEvaluated),
    }
}
