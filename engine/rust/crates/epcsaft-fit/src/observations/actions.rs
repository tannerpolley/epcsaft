//! Physical columns are ordered as active EOS, reaction coefficients, then inputs.
use super::*;
use crate::coordinates::reaction_direction;
use epcsaft_eq::declared::{ReactionLaw, SolvedStateActionDirection as Direction};
use epcsaft_props::actions::{ParameterActionDirection, PressureActionDirection};

pub(super) struct Axes<'a> {
    active: usize,
    reactions: Vec<&'a ReactionCoordinate>,
    pub inputs: &'a [ObservationInputDirection],
    pub optimizer_width: usize,
}
pub(super) fn law_shift(a: &ReactionCoordinate, name: &str, t: f64, tref: f64) -> f64 {
    let w = a.multiplier(name);
    if w == 0. {
        return 0.;
    }
    let [a, b, c, d] = reaction_direction(a);
    w * (a + b / t + c * (t / tref).ln() + d * t)
}
impl Axes<'_> {
    pub fn width(&self) -> usize {
        self.active + self.reactions.len()
    }
    pub fn reaction(&self, k: usize) -> Option<&ReactionCoordinate> {
        if k < self.active {
            None
        } else if k < self.width() {
            Some(self.reactions[k - self.active])
        } else {
            self.inputs[k - self.width()].reaction.as_ref()
        }
    }
    pub fn valid_input(&self, k: usize) -> bool {
        k < self.width() || {
            let i = &self.inputs[k - self.width()];
            (i.feed.is_empty() || i.composition.is_empty())
                && i.molality == 0.
                && i.analytical_solute_molality == 0.
        }
    }
    pub fn directions(&self, p: &DeclaredProblem) -> Vec<Direction> {
        let a = p.inputs();
        (0..self.width() + self.inputs.len())
            .map(|k| {
                let mut d = Direction::default();
                if k < self.active {
                    d.active_parameters = vec![0.; self.active];
                    d.active_parameters[k] = 1.;
                }
                if k >= self.width() {
                    let i = &self.inputs[k - self.width()];
                    d.temperature_k = i.temperature;
                    d.pressure_pa = i.pressure;
                    d.feed_amounts_mol = if !i.feed.is_empty() {
                        i.feed.clone()
                    } else {
                        i.composition.iter().map(|x| x * p.total_mol()).collect()
                    };
                }
                if let Some(q) = self.reaction(k) {
                    d.reaction_coefficients = a
                        .reactions
                        .iter()
                        .map(|v| reaction_direction(q).map(|x| x * q.multiplier(&v.name)))
                        .collect();
                    d.solid_log_k = a
                        .solids
                        .iter()
                        .map(|v| {
                            let law = &v.dissolution;
                            let tref = match &law.law {
                                ReactionLaw::Correlation(c) => c.reference_temperature,
                                _ => 1.,
                            };
                            law_shift(
                                q,
                                &law.name,
                                a.specification.temperature.seed().unwrap_or(f64::NAN),
                                tref,
                            )
                        })
                        .collect();
                }
                d
            })
            .collect()
    }
}
pub(super) fn failed(p: &Prediction, status: Status) -> PredictionGradient {
    PredictionGradient {
        central_value: p.value,
        status,
        message: if status == Status::Available {
            String::new()
        } else if p.status == status {
            p.message.clone()
        } else {
            status.as_str().into()
        },
        first_numerical_failure: p.first_numerical_failure.clone(),
        refusal_convergence: p.refusal_convergence.clone(),
        ..Default::default()
    }
}
pub(super) fn append(g: &mut PredictionGradient, v: Outcome<f64>) {
    match v {
        Ok(v) if v.is_finite() => g.value.push(v),
        _ => {
            let e = v.err().unwrap_or(Status::Nonfinite);
            if g.status == Status::Available {
                g.status = e;
            }
            g.message
                .push_str(&format!(" column {}: {}", g.value.len(), e.as_str()));
            g.value.push(f64::NAN)
        }
    }
}
#[allow(clippy::too_many_arguments)]
pub(super) fn group(
    m: &HelmholtzModel,
    rows: &[&Observation],
    p: &Prediction,
    coordinates: Option<&CoordinateSet>,
    inputs: &[ObservationInputDirection],
    optimizer: Option<OptimizerAction<'_>>,
    cache: &mut ReferenceCache<'_>,
    laws: &CalibrationLaws,
) -> Vec<PredictionGradient> {
    let Some(&r) = rows.first() else {
        return vec![];
    };
    let axes = Axes {
        active: m.active_parameters().len(),
        reactions: coordinates
            .into_iter()
            .flat_map(|v| v.coordinates.iter().filter_map(|a| a.reaction.as_ref()))
            .collect(),
        inputs,
        optimizer_width: coordinates.map_or(0, |v| v.coordinates.len()),
    };
    if p.source.is_none()
        || p.status != Status::Available
            && p.compiled.is_none()
            && spec(r.kind).owner != ObservationOwner::Direct
    {
        return vec![failed(p, p.status); rows.len()];
    }
    if !p.intact() {
        let mut g = failed(p, Status::ActionUnavailable);
        g.message = "prediction model or state mismatch".into();
        return vec![g; rows.len()];
    }
    let owner = spec(r.kind).owner;
    let valid = |a: &Observation| -> Outcome<()> {
        validate_declaration_with(a, m, laws)?;
        if spec(a.kind).insertion
            && (!p.matches(m, a)
                || (rows.len() == 1 && p.source.as_ref().is_some_and(|s| s.species != a.species)))
        {
            return Err(Status::CentralSolveUnavailable);
        }
        if (a.kind != Density && !p.matches(m, a)) || spec(a.kind).owner != owner {
            return Err(Status::ActionUnavailable);
        }
        Ok(())
    };
    if rows.iter().any(|a| valid(a).is_err()) || rows.len() > 1 && !is_batchable(r.kind) {
        return rows
            .iter()
            .map(|&a| match valid(a) {
                // A mismatched origin cannot supply the requested row's central value.
                Err(e) => failed(&refusal(a, e), e),
                Ok(()) => group(m, &[a], p, coordinates, inputs, optimizer, cache, laws).remove(0),
            })
            .collect();
    }
    if p.status != Status::Available
        && !(owner == ObservationOwner::Solved
            && p.solved.as_ref().is_some_and(|s| s.success())
            && p.status != Status::TopologyEvent)
        && owner != ObservationOwner::Direct
    {
        return vec![failed(p, p.status); rows.len()];
    }
    match owner {
        ObservationOwner::Solved => solved::gradients(m, rows, p, &axes, cache, laws),
        ObservationOwner::Addition => vec![addition::gradient(m, r, p, &axes, cache)],
        ObservationOwner::Countercurrent => vec![countercurrent::gradient(m, r, p, &axes)],
        ObservationOwner::Stability => vec![stability::gradient(m, r, p, &axes, optimizer)],
        ObservationOwner::Direct => direct_group(m, rows, &axes, cache),
    }
}
pub(super) fn direct_group(
    m: &HelmholtzModel,
    rows: &[&Observation],
    axes: &Axes<'_>,
    cache: &mut ReferenceCache<'_>,
) -> Vec<PredictionGradient> {
    let r = rows[0];
    let virial = if spec(r.kind).virial {
        m.virial_coefficients(r.temperature, &r.composition, false, true)
            .ok()
    } else {
        None
    };
    let mut obs = vec![];
    for item in rows {
        if let Some(o) = spec(item.kind).response
            && !obs.contains(&o)
        {
            obs.push(o)
        }
    }
    let mut dirs: Vec<_> = m
        .active_parameters()
        .iter()
        .map(|a| PressureActionDirection {
            composition: vec![0.; r.composition.len()],
            parameter: vec![ParameterActionDirection {
                coordinate: a.clone(),
                value: 1.,
            }],
            ..Default::default()
        })
        .collect();
    let mut input_slots = vec![None; axes.inputs.len()];
    if is_pressure_closed(r.kind) {
        for (j, i) in axes.inputs.iter().enumerate() {
            if axes.valid_input(axes.width() + j)
                && i.reaction.is_none()
                && i.temperature.is_finite()
                && i.pressure.is_finite()
            {
                let dx = if i.feed.is_empty() {
                    &i.composition
                } else {
                    &i.feed
                };
                if dx.is_empty()
                    || dx.len() == r.composition.len()
                        && dx
                            .iter()
                            .zip(&r.composition)
                            .all(|(d, x)| d.is_finite() && (*x != 0. || *d == 0.))
                {
                    input_slots[j] = Some(dirs.len());
                    dirs.push(PressureActionDirection {
                        temperature: i.temperature,
                        pressure: i.pressure,
                        composition: if dx.is_empty() {
                            vec![0.; r.composition.len()]
                        } else {
                            dx.clone()
                        },
                        ..Default::default()
                    })
                }
            }
        }
    }
    let batch = if is_pressure_closed(r.kind) && !dirs.is_empty() {
        cache
            .pressure_columns(
                reference::PressurePoint {
                    temperature: r.temperature,
                    pressure: r.pressure,
                    composition: &r.composition,
                    branch: r.branch,
                },
                &obs,
                &dirs,
            )
            .ok()
    } else {
        None
    };
    rows.iter()
        .map(|&r| {
            let property = obs.iter().position(|v| Some(*v) == spec(r.kind).response);
            let mut p = Prediction::default();
            let center = if let Some(v) = &virial {
                Ok(if r.kind == SecondVirial {
                    v.second
                } else {
                    v.third
                })
            } else if let Some(v) = &batch {
                direct::fluid_value(m, r, &v[0], property, None)
            } else {
                direct::evaluate(m, r, None, cache)
            };
            p.finish(r, center);
            let mut g = failed(&p, p.status);
            if g.status != Status::Available {
                return g;
            }
            if let Some(v) = &virial {
                g.virial_columns.clone_from(&v.parameter_columns);
                // An absent component and all its unlike pairs have zero
                // weight on this fixed-composition face.
                for (col, a) in g.virial_columns.iter_mut().zip(m.active_parameters()) {
                    if col.status == epcsaft_props::VirialParameterStatus::UnlikeEnergyRoot
                        && a.family == epcsaft_props::ParameterFamily::DispersionEnergyOverK
                        && a.indices.iter().all(|&i| r.composition[i] == 0.)
                    {
                        col.second = Some(0.);
                        col.third = Some(0.);
                        col.status = epcsaft_props::VirialParameterStatus::Available;
                    }
                }
            }
            for k in 0..axes.active {
                let v = if spec(r.kind).virial {
                    g.virial_columns
                        .get(k)
                        .and_then(|v| {
                            if r.kind == SecondVirial {
                                v.second
                            } else {
                                v.third
                            }
                        })
                        .ok_or(Status::ActionUnavailable)
                } else if let Some(columns) = &batch {
                    direct::fluid_value(m, r, &columns[k], property, Some(&dirs[k]))
                } else {
                    direct::evaluate(m, r, Some(direct::Axis::Parameter(k)), cache)
                };
                append(&mut g, v)
            }
            for &reaction in &axes.reactions {
                let input = ObservationInputDirection {
                    reaction: Some(reaction.clone()),
                    ..Default::default()
                };
                let v = if r.kind == LogEquilibriumConstant {
                    direct::evaluate(m, r, Some(direct::Axis::Input(&input)), cache)
                } else {
                    Ok(0.)
                };
                append(&mut g, v)
            }
            for (i, slot) in axes.inputs.iter().zip(&input_slots) {
                let v = if let (Some(columns), Some(k)) = (&batch, *slot) {
                    direct::fluid_value(m, r, &columns[k], property, Some(&dirs[k]))
                } else {
                    direct::evaluate(m, r, Some(direct::Axis::Input(i)), cache)
                };
                append(&mut g, v)
            }
            g
        })
        .collect()
}
