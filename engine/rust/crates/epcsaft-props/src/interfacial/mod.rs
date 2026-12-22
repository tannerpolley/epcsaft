//! Planar density-gradient theory on a specified pair of coexisting fluid states.
//! Internal units are rho*, RT rho*, and sqrt(c* rho*/RT). See ALG-INTERFACIAL.
mod bulk;
mod coupled;
mod geometric;
mod influence;
mod sensitivity;
use crate::{DerivativeOrder, HelmholtzModel, ParameterFamily, Workspace};
use bulk::{Field, Node};
use epcsaft_core::{
    math::{
        Factor, MathError, Matrix, RotationControls, bordered_chain, dot, restricted,
        symmetric_eigen,
    },
    numerical_policy::{EQUILIBRIUM_POLISH_CORRECTION, EQUILIBRIUM_ROW_RESIDUAL},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use influence::Influence;
pub use influence::inertia;
pub use sensitivity::Direction;

type Vector = Vec<f64>;
type Result<T> = std::result::Result<T, Error>;
#[derive(Debug)]
pub enum Error {
    Invalid(&'static str),
    Linear(MathError),
    Eos(epcsaft_core::Failure),
    Unresolved(String),
    /// Opposing continuations, on the same increasing q mesh in scaled density units.
    Competing {
        gap: f64,
        paths: [Vec<Vector>; 2],
    },
}
impl From<MathError> for Error {
    fn from(e: MathError) -> Self {
        Self::Linear(e)
    }
}
impl From<epcsaft_core::Failure> for Error {
    fn from(e: epcsaft_core::Failure) -> Self {
        Self::Eos(e)
    }
}
use Error::{Invalid, Unresolved};
const CANCELLATION_FLOOR: f64 = 128. * f64::EPSILON;
const PIVOT: f64 = 64. * f64::EPSILON;
const ROT: RotationControls = RotationControls {
    tolerance: 4. * f64::EPSILON,
    max_sweeps: 64,
};
fn peak(v: &[f64]) -> f64 {
    v.iter().map(|x| x.abs()).fold(0., f64::max)
}
fn diff(a: &[f64], b: &[f64]) -> Vector {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}
fn add(a: &[f64], s: f64, b: &[f64]) -> Vector {
    a.iter().zip(b).map(|(x, y)| s.mul_add(*y, *x)).collect()
}
fn quadratic(a: &Matrix, x: &[f64]) -> f64 {
    dot(x, &a.apply(x))
}
fn stable(h: &Matrix) -> Result<()> {
    let (e, _) = symmetric_eigen(h, ROT)?;
    if !e.is_empty() && e[0] <= PIVOT * peak(&e) {
        return Err(Unresolved(format!(
            "nonpositive or unresolved curvature {e:?}"
        )));
    }
    Ok(())
}
#[derive(Clone, Debug)]
pub struct Endpoint {
    pub density: f64,
    pub composition: Vector,
}
#[derive(Clone, Debug)]
pub struct Limits {
    pub intervals: usize,
    pub refinements: usize,
    pub tail_lengths: f64,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            intervals: 64,
            refinements: 3,
            tail_lengths: 12.,
        }
    }
}
#[derive(Clone, Debug, Default)]
pub struct Diagnostics {
    pub rank: usize,
    pub eigenvalues: Vector,
    pub bulk_pressure_error: [f64; 2],
    pub bulk_mu_error: f64,
    pub bulk_energy_error: [f64; 2],
    pub residual: f64,
    pub min_pivot_ratio: f64,
    pub backward_error: f64,
    pub multiplier: f64,
    pub end_slopes: [f64; 2],
    pub first_integral: f64,
    pub tensions: [f64; 3],
    pub refinement: Vector,
    pub tail_error: [f64; 2],
    pub mesh_error: f64,
    pub action_error: Vector,
    pub tangent_mismatch: Vector,
    pub branch_difference: f64,
    pub pin_error: f64,
    pub off_grid_error: f64,
    pub history: Vec<String>,
    pub rejected_profiles: Vec<Vec<Vector>>,
}
#[derive(Clone, Debug, Default)]
pub struct Interface {
    pub sigma: f64,
    pub z: Vector,
    pub densities: Vec<Vector>,
    pub support: Vec<usize>,
    pub endpoints: [Vector; 2],
    pub actions: Vector,
    pub diagnostics: Diagnostics,
}
pub fn planar_interface(
    model: &HelmholtzModel,
    t: f64,
    p: f64,
    ends: [Endpoint; 2],
    directions: &[Direction],
    limits: Limits,
) -> Result<Interface> {
    if !(16..=4096).contains(&limits.intervals)
        || !limits.intervals.is_multiple_of(4)
        || !(2..=8).contains(&limits.refinements)
        || limits.intervals << limits.refinements > 32768
        || !(4.0..=64.0).contains(&limits.tail_lengths)
    {
        return Err(Invalid("invalid mesh, refinement count or tail length"));
    }
    let mut out = Interface::default();
    out.diagnostics.min_pivot_ratio = 1.;
    let mut field = Field::new(model, t, p, ends, directions, &mut out)?;
    let c = Influence::new(model, &field.ids, directions)?;
    out.diagnostics.eigenvalues = c.eigen.clone();
    out.diagnostics.rank = if c.geometric { 1 } else { field.ids.len() };
    let length = (c.scale * field.scale / (R * t)).sqrt();
    let tension = R * t * field.scale * length;
    if c.geometric {
        geometric::solve(&mut field, &c, &limits, &mut out)?
    } else {
        coupled::solve(&mut field, &c, &limits, &mut out)?
    }
    out.sigma *= tension;
    for x in &mut out.z {
        *x *= length
    }
    for x in out.densities.iter_mut().flatten() {
        *x *= field.scale
    }
    let d = &mut out.diagnostics;
    for x in d
        .tensions
        .iter_mut()
        .chain(&mut d.refinement)
        .chain(&mut d.tail_error)
        .chain(&mut out.actions)
        .chain(&mut d.action_error)
    {
        *x *= tension
    }
    d.mesh_error *= tension;
    d.off_grid_error *= tension;
    Ok(out)
}
