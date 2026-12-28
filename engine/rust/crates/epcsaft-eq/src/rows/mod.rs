//! Physical defining equations and derivatives. The solver chart lives in nlp_view.
pub mod classification;
pub mod membrane;
mod open;
pub mod phase;
pub mod reaction;
pub mod series;
pub mod targets;

pub use classification::*;
pub use phase::{PhaseEvaluation, PhasePoint, PrepareOptions, prepare_point};
mod loci;
mod segments;
pub use reaction::{cage_occupancy, solid_affinity, solid_gibbs};
pub(crate) use segments::prescribed;
pub use series::{
    RowSeries, control_width, evaluate_row_series, extended_control_width, target_control,
};
pub use targets::enthalpy_adjoint;

use crate::{
    compile::{CompiledModel, CompiledSystem},
    layout::{Condition, Coordinate, EnvelopeCoordinate, RowKind},
    problem::*,
};
use epcsaft_core::{
    Jet, Scalar, Taylor, implicit::Lanes, numerical_policy as policy,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_props::{DerivativeOrder, HelmholtzDerivatives, ideal};
use phase::Geometry;

fn invalid(msg: impl std::fmt::Debug) -> DeclaredError {
    DeclaredError::InvalidInput(format!("{msg:?}"))
}
fn unavailable(msg: impl Into<String>) -> DeclaredError {
    DeclaredError::RefusedOperation {
        operation: RefusedOperation::SolvedStateAction,
        detail: msg.into(),
    }
}
fn dot<S: Lanes>(a: &[f64], x: &[S]) -> S {
    let mut out = S::ZERO;
    for (&a, v) in a.iter().zip(x) {
        let coefficient = S::Real::from_f64(a);
        for j in 0..S::COUNT {
            out.set(j, out.get(j) + coefficient * v.get(j));
        }
    }
    out
}
fn sum<S: Scalar>(x: &[S]) -> S {
    let mut total = S::ZERO;
    for &v in x {
        total += v;
    }
    total
}

/// One derivative sweep owns its storage. Every seed starts from zero,
/// including after an unavailable thermal or reference action.
struct Kernel<S> {
    curvature: bool,
    calorics: bool,
    standards: Vec<S>,
    gradients: Vec<Vec<S>>,
    delta: Vec<S>,
    geometry: Option<Geometry<S>>,
    rows: Vec<S>,
    conditions: Vec<crate::open::ConditionValue<S>>,
    objective: S,
    enthalpy: S,
    entropy: S,
    internal: S,
    volume: S,
    solid_gibbs: Vec<S>,
    affinity: Vec<S>,
    plane: Vec<S>,
}
impl<S: Lanes<Real = f64>> Kernel<S> {
    fn new(curvature: bool, calorics: bool) -> Self {
        Self {
            curvature,
            calorics,
            standards: vec![],
            gradients: vec![],
            delta: vec![],
            geometry: None,
            rows: vec![],
            conditions: vec![],
            objective: S::ZERO,
            enthalpy: S::ZERO,
            entropy: S::ZERO,
            internal: S::ZERO,
            volume: S::ZERO,
            solid_gibbs: vec![],
            affinity: vec![],
            plane: vec![],
        }
    }

    fn evaluate(
        &mut self,
        c: &CompiledSystem,
        at: &PhasePoint,
        y: &[S],
        control: &[S],
    ) -> Result<()> {
        // Only the storage survives between seeds. Rebuild all coordinates,
        // including zero-support entries, and discard scratch on failure.
        let geo = Geometry::with_storage(c, y, control, self.geometry.take(), Some(at))?;
        kernel_at(c, at, y, control, &geo, self)?;
        self.geometry = Some(geo);
        Ok(())
    }
}

/// The row algebra is shared by value, labelled state derivatives and ordinary
/// Taylor coefficients. Only the residual energy partials need EOS contractions.
fn kernel_at<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    y: &[S],
    control: &[S],
    geo: &Geometry<S>,
    out: &mut Kernel<S>,
) -> Result<()> {
    let k = S::from_f64;
    let rt = k(R) * geo.t;
    reaction::standards(c, at, geo, control, &mut out.standards)?;
    out.plane.clear();
    // Project the duals once per species. Chemical rows subtract the
    // projection last, before forming the reported density-gauge offset.
    out.plane
        .extend((0..out.standards.len()).map(|i| reaction::species_plane(c, y, i)));
    out.conditions.clear();
    out.rows.clear();
    out.rows.reserve(c.layout().rows().len());
    out.solid_gibbs.clear();
    out.affinity.clear();
    out.gradients.resize_with(geo.phases.len(), Vec::new);
    out.objective = S::ZERO;
    out.enthalpy = S::ZERO;
    out.entropy = S::ZERO;
    out.internal = S::ZERO;
    out.volume = S::ZERO;
    let pair = c
        .path
        .as_ref()
        .map_or(&c.inputs().specification, |p| &p.physical)
        .pair();
    let isochoric = pair.is_some_and(FlashPair::isochoric);
    let thermal = out.calorics || phase::has_calorics(c);
    for (p, f) in geo.phases.iter().enumerate() {
        if c.inputs().model.is_ideal_solution() {
            continue;
        }
        let a = series::energy(c, at, geo, p, thermal, out)?;
        // Row forcing at an absent conserved species does not consume the
        // singular ideal insertion derivative of the objective.
        if control.is_empty() {
            let ideal = ideal::mechanical(&f.x, f.v, S::ONE, false).map_err(invalid)?;
            out.objective += f.amount
                * (a + ideal
                    + if isochoric || f.rigid {
                        S::ZERO
                    } else {
                        f.pressure * f.v / rt
                    }
                    + dot_scalar(&out.standards, &f.x));
        }
        out.volume += f.amount * f.v;
        if thermal {
            targets::caloric(c, geo, p, a, control, &at.present, out)?;
        }
    }
    reaction::solids(c, at, geo, y, control, out)?;
    if thermal {
        for (i, solid) in c.solids().iter().enumerate() {
            let Some(j) = solid.column else { continue };
            let spec = &c.inputs().solids[i];
            if spec.cage.is_some() {
                return Err(unavailable(
                    "system enthalpy and entropy unavailable with present cage hydrate",
                ));
            }
            let th = targets::solid_reference(c, i, geo.t)?;
            let p0 = spec
                .dissolution
                .reference
                .and_then(|r| r.reference_pressure_pa)
                .ok_or_else(|| invalid("missing solid reference pressure"))?;
            let v = k(spec.molar_volume_m3_per_mol);
            out.enthalpy += y[j] * (th.h + v * (geo.p - k(p0)));
            out.entropy += y[j] * th.s;
            out.internal += y[j] * (th.h - v * k(p0));
            out.volume += y[j] * v;
        }
    }
    if pair == Some(FlashPair::Uv) {
        out.objective = -out.entropy / k(R);
    }
    let mut log_volume = None;
    for (r, row) in c.layout().rows().iter().enumerate() {
        let i = row.index;
        let p = row.phase;
        let f = &geo.phases[p];
        let v = if let Some(col) = at.clamped[r] {
            y[col] - k(policy::EQUILIBRIUM_TRACE_FRACTION.value.ln())
        } else {
            match row.kind {
                RowKind::Chemical => {
                    let electric = c.layout().phases()[p]
                        .charge_dual
                        .and_then(|j| y.get(j))
                        .copied()
                        .unwrap_or(S::ZERO);
                    let log_density = if S::DEGREE == 0 {
                        (f.x[i] / f.v).log()
                    } else {
                        let log_v = match log_volume {
                            Some((phase, v)) if phase == p => v,
                            _ => {
                                let v = f.v.log();
                                log_volume = Some((p, v));
                                v
                            }
                        };
                        f.x[i].log() - log_v
                    };
                    log_density + out.gradients[p][2 + i] + out.standards[i]
                        - out.plane[i]
                        - k(c.inputs().species[i].charge as f64) * electric
                }
                RowKind::Pressure => {
                    let ideal = if c.model().kind() == ModelKind::IdealGas {
                        sum(&f.x)
                    } else {
                        S::ONE
                    };
                    if S::DEGREE == 0 {
                        f.v * (ideal / f.v - out.gradients[p][1] - f.pressure / rt)
                    } else {
                        ideal - f.pressure * f.v / rt - f.v * out.gradients[p][1]
                    }
                }
                RowKind::Fugacity
                | RowKind::PartialPressure
                | RowKind::WaterActivity
                | RowKind::PH
                | RowKind::Redox
                | RowKind::LoadingRatio => {
                    let condition = open::evaluate(c, geo, control, &out.gradients, i)?;
                    out.conditions.push(condition);
                    condition.residual
                }
                RowKind::PhaseVolume => membrane::volume(c, p, geo, control)?,
                RowKind::CageNormalization | RowKind::CageOccupancy => {
                    reaction::cage_row(c, y, i, geo.t, out)
                }
                RowKind::SolidAffinity => {
                    if at.present[i] || c.solids()[i].column.is_none() {
                        -out.affinity[i]
                    } else {
                        y[c.solids()[i]
                            .column
                            .ok_or_else(|| invalid("missing solid column"))?]
                    }
                }
                RowKind::ReactionMassAction | RowKind::ReactionMolarity => {
                    reaction::mass_action(c, i, y)?
                }
                _ => targets::row(c, row, y, control, geo, out)?,
            }
        };
        require(v.is_finite(), "nonfinite equilibrium row")?;
        out.rows.push(v);
    }
    for (v, &standard) in out.plane.iter_mut().zip(&out.standards) {
        *v = standard - *v;
    }
    require(
        out.objective.is_finite(),
        "nonfinite thermodynamic objective",
    )?;
    Ok(())
}
fn dot_scalar<S: Scalar>(a: &[S], x: &[S]) -> S {
    let mut total = S::ZERO;
    for (&a, &x) in a.iter().zip(x) {
        total += a * x;
    }
    total
}

#[cfg(test)]
mod specification_tests;
