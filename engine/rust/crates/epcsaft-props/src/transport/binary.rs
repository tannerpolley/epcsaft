//! Binary self and reciprocal pair diffusion (ALG-TRANSPORT).
use super::{
    critical::PreparedBinaryCritical,
    minima::{Collision, Minimum},
    projection::Projection,
    *,
};
use crate::HelmholtzModel;
use Issue::*;
use epcsaft_core::numerical_policy as policy;
use std::cell::OnceCell;

#[derive(Clone, Debug)]
pub struct DiffusionReference {
    pub solvent: usize,
    pub critical_temperature: f64,
    pub critical_pressure: f64,
    pub critical_density: f64,
    pub critical_residual: (f64, f64),
    pub critical_pivots: (f64, f64),
    pub dilute_entropy: f64,
    pub start: f64,
    pub basin: (f64, f64),
    pub log_temperature: f64,
    pub gradient: f64,
    pub curvature: f64,
    pub minimum: f64,
}

pub(crate) type Prepared = OnceCell<Result<Box<[PreparedBinaryCritical; 2]>, Issue>>;

pub(crate) fn selected<S>(
    p: &Parameters<S>,
    o: O,
    component: Option<usize>,
    amounts: &[f64],
) -> bool {
    if o != O::SelfDiffusion {
        return o == O::MaxwellStefanDiffusion;
    }
    let mut occupied = amounts
        .iter()
        .enumerate()
        .filter_map(|(i, &n)| (n > 0.).then_some(i));
    if let Some(i) = occupied.next()
        && occupied.next().is_none()
        && component == Some(i)
        && row(p, o, i).is_some()
    {
        return false;
    }
    p.component_count() > 1
        && p.fixed
            .properties
            .rows
            .iter()
            .any(|r| matches!(r.form, BinaryPure | BinaryTracer | BinaryPair))
}

pub(crate) struct Binary<'a> {
    pub model: &'a HelmholtzModel,
    pub p: &'a Parameters<J>,
    pub theta: &'a [J],
    pub t: J,
    pub rho: J,
    pub x: &'a [J],
    pub entropy: J,
    pub k: usize,
    pub prepared: &'a Prepared,
}

impl Binary<'_> {
    pub fn evaluate(
        &self,
        component: Option<usize>,
        pair: Option<(usize, usize)>,
        mut observe: impl FnMut(&PropertyRow),
    ) -> Result<(J, Vec<DiffusionReference>), Issue> {
        let p = self.p;
        let x = self.x;
        let support = x
            .iter()
            .enumerate()
            .filter_map(|(i, a)| (a.center() > 0.).then_some(i))
            .collect::<Vec<_>>();
        let (i, j) = match *support.as_slice() {
            [i, j] => (i, j),
            [_] if x.len() == 2 => (0, 1),
            _ => return Err(UnsupportedTransport),
        };
        if pair.is_some_and(|q| q != (i, j))
            || component.is_some_and(|q| q != i && q != j)
            || x.iter()
                .enumerate()
                .any(|(l, a)| l != i && l != j && a.lanes().iter().any(|&v| v != 0.))
        {
            return Err(UnsupportedTransport);
        }
        let c = J::from_f64;
        let lookup = |form, ids: &[usize]| {
            p.fixed
                .properties
                .rows
                .iter()
                .find(|r| r.form == form && r.components == ids)
                .ok_or(MissingTransport)
        };
        let correction = lookup(BinaryPair, &[i, j])?;
        observe(correction);
        let xi = p.binary_correction[correction.offset];
        if xi.center() <= 0. {
            return Err(InvalidTransportReference);
        }
        let mut alpha = [J::ZERO; 2];
        for (solvent, other) in [(i, j), (j, i)] {
            let r = if component == Some(solvent) {
                lookup(BinaryPure, &[solvent])?
            } else {
                lookup(BinaryTracer, &[other, solvent])?
            };
            observe(r);
            for (k, a) in alpha.iter_mut().enumerate() {
                *a += x[solvent] * p.binary_diffusion[r.offset + k];
            }
        }
        let mass = &p.fixed.molar_mass_kg_per_mol;
        if mass[i] <= 0. || mass[j] <= 0. {
            return Err(MissingMolarMass);
        }
        let reduced = c(2. / (mass[i].recip() + mass[j].recip()));
        let m = component.map_or(reduced, |l| {
            x[l] * c(mass[l]) + x[if l == i { j } else { i }] * reduced
        });
        // One immutable Path fixes the model, pair, values and every label.
        let prepared = self
            .prepared
            .get_or_init(|| {
                let solve = |l| {
                    PreparedBinaryCritical::solve(
                        Projection::new(self.model, self.theta, l)?,
                        self.k,
                    )
                };
                Ok(Box::new([solve(i)?, solve(j)?]))
            })
            .as_ref()
            .map_err(|e| *e)?;
        let [a, b] = prepared.each_ref().map(Collision::pure);
        let cross = Collision {
            diameter: (a.diameter + b.diameter) / c(2.),
            energy: xi * (a.energy * b.energy).sqrt(),
        };
        let mut inverse = J::ZERO;
        let mut inverse_min = J::ZERO;
        let mut records = vec![];
        for ((critical, solvent), like) in prepared.iter().zip([i, j]).zip([a, b]) {
            let collision = if component == Some(solvent) {
                like
            } else {
                cross
            };
            let pure = &critical.pure;
            let virial = pure
                .model
                .dilute_entropy(self.t, &[J::ONE], &pure.theta)
                .map_err(|_| InvalidTransportReference)?;
            if component.is_some() {
                inverse += x[solvent] / collision.reference(self.t, virial)?;
            }
            let min = Minimum::solve(critical, collision, self.k)?;
            inverse_min += x[solvent] / min.value;
            records.push(DiffusionReference {
                solvent,
                critical_temperature: critical.temperature.center(),
                critical_pressure: critical.pressure.center(),
                critical_density: critical.density,
                critical_residual: critical.residual,
                critical_pivots: critical.scaled_pivots,
                dilute_entropy: virial.center(),
                start: min.start,
                basin: (min.basin[0], min.basin[1]),
                log_temperature: min.log_temperature,
                gradient: min.gradient,
                curvature: min.curvature,
                minimum: min.value.center(),
            });
        }
        let mut h = -self.entropy / c(GAS_CONSTANT_J_PER_MOL_K);
        let dilute = h.center().abs() <= f64::EPSILON.sqrt();
        if component.is_none() || dilute {
            let mix = self
                .model
                .dilute_entropy(self.t, x, self.theta)
                .map_err(|_| InvalidTransportReference)?;
            if component.is_none() {
                inverse = cross.reference(self.t, mix)?.recip();
            }
            if dilute && (self.rho * mix).center() <= policy::DIFFUSION_ROUNDOFF.value {
                h = self.rho * mix;
            }
        }
        if h.center() <= 0. {
            return Err(InvalidTransportReference);
        }
        let v = h / (x[i] * p.segment_count[i] + x[j] * p.segment_count[j]);
        let z = c(20.) * (v - c(0.5));
        // Branch on the center only. Taking |z| on a jet is singular at v=1/2.
        let small = if z.center() > 0. { -z } else { z }.exp();
        let large = (J::ONE + small).recip();
        let (w, complement) = if z.center() > 0. {
            (small * large, large)
        } else {
            (large, small * large)
        };
        let log = v.powi(2) * (alpha[0] + alpha[1] * v)
            / (J::ONE + c(0.6632) * v.log1p() + c(9.4714) * v);
        let factor = if log.center().abs() < policy::DIFFUSION_EXP_SWITCH.value {
            J::ONE + log.expm1()
        } else {
            log.exp()
        };
        let value = factor / (w * inverse + complement * inverse_min)
            * (c(GAS_CONSTANT_J_PER_MOL_K) * self.t / m).sqrt()
            / (self.rho * (c(PARTICLES_PER_MOL) * (h / self.rho).powi(2)).pow(c(1. / 3.)));
        if !value.is_finite() || value.center() <= 0. {
            return Err(Nonfinite);
        }
        Ok((value, records))
    }
}
