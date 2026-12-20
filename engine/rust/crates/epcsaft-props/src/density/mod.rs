//! Fixed-composition molar density [mol/m³] at T [K] and P [Pa].
//! A finite search records the mechanical evidence it saw, never global stability.

pub mod ancillary;
mod diagnostics;
mod domain;
mod pressure;
mod search;
mod table;

pub use diagnostics::*;
pub use domain::{
    DensityDomain, DensityInterval, density_bounds, require_polar_interval,
    verify_wider_polar_interval,
};
pub use pressure::*;
pub use search::{density_root, superancillary_starts};

use epcsaft_core::{
    Failure, Jet, Parameters, Scalar, Taylor, WiderFloat as W,
    convergence::{Convergence, NumericalRank},
    numerical_policy::{self as policy, SolverOption, SolverOptions},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::Workspace;
use epcsaft_eos::helmholtz::VolumePath;
use std::{collections::BTreeMap, sync::Weak};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum DensityBranch {
    Liquid,
    Vapor,
    #[default]
    Unspecified,
}
impl std::str::FromStr for DensityBranch {
    type Err = Failure;
    fn from_str(s: &str) -> Result<Self, Failure> {
        match s {
            "Liquid" | "liquid" => Ok(Self::Liquid),
            "Vapor" | "vapor" => Ok(Self::Vapor),
            "Any" | "any" | "Unspecified" | "unspecified" => Ok(Self::Unspecified),
            _ => Err(Failure::Declaration("unknown density branch".into(), None)),
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DensitySide {
    NoLoopEvidence,
    Vapor,
    Liquid,
    BetweenLoops,
}
pub fn reported_density_branch(side: DensitySide) -> DensityBranch {
    match side {
        DensitySide::Vapor => DensityBranch::Vapor,
        DensitySide::Liquid => DensityBranch::Liquid,
        _ => DensityBranch::Unspecified,
    }
}
#[derive(Clone, Copy, Debug, Default)]
pub struct DensityLoopWitnesses {
    pub negative_slope_density: Option<f64>,
    pub first_negative_slope_density: Option<f64>,
    pub last_negative_slope_density: Option<f64>,
}
impl DensityLoopWitnesses {
    pub fn outer(&self, b: DensityBranch) -> Option<f64> {
        if b == DensityBranch::Vapor {
            self.first_negative_slope_density
        } else {
            self.last_negative_slope_density
        }
        .or(self.negative_slope_density)
    }
    pub fn density_side(&self, b: DensityBranch, rho: f64) -> DensitySide {
        use DensityBranch::*;
        match b {
            Vapor => DensitySide::Vapor,
            Liquid => DensitySide::Liquid,
            Unspecified if self.outer(Vapor).is_some_and(|x| rho < x) => DensitySide::Vapor,
            Unspecified if self.outer(Liquid).is_some_and(|x| rho > x) => DensitySide::Liquid,
            _ if self.outer(Vapor).is_some() || self.outer(Liquid).is_some() => {
                DensitySide::BetweenLoops
            }
            _ => DensitySide::NoLoopEvidence,
        }
    }
    pub fn density_reference_refusal(
        &self,
        b: DensityBranch,
        rho: f64,
        requested: DensityBranch,
    ) -> Option<String> {
        let side = self.density_side(b, rho);
        if side == DensitySide::NoLoopEvidence || reported_density_branch(side) == requested {
            return None;
        }
        use epcsaft_core::convergence::optional_number;
        let (branch, side) = if requested == DensityBranch::Vapor {
            ("vapor", "above")
        } else {
            ("liquid", "below")
        };
        let witness = self
            .outer(requested)
            .map_or_else(|| "none".into(), |v| optional_number(Some(v)));
        Some(format!(
            "{branch} branch not admitted by the finite search: the sole stable root {} mol/m3 lies {side} the negative-slope sample {witness} mol/m3",
            optional_number(Some(rho))
        ))
    }
    pub fn snapshot_refusal(
        &self,
        b: DensityBranch,
        rho: f64,
        requested: DensityBranch,
        p: &Parameters,
        x: &[f64],
    ) -> Option<String> {
        let side = self.density_side(b, rho);
        if side != DensitySide::Liquid
            && epcsaft_core::parameters::condensed_only_permittivity(p.fixed.permittivity_form)
            && p.fixed
                .charge_number
                .iter()
                .zip(x)
                .any(|(&z, &v)| z != 0 && v > 0.)
        {
            return Some(
                "charged snapshot outside the condensed domain of the selected permittivity".into(),
            );
        }
        if requested == DensityBranch::Unspecified {
            return (side == DensitySide::BetweenLoops)
                .then(|| "snapshot density lies between loops".into());
        }
        self.density_reference_refusal(b, rho, requested)
    }
}
#[derive(Clone, Debug)]
pub struct DensityStructureError {
    pub message: String,
    pub first_numerical_failure: Option<Convergence>,
    pub unresolved_pressure_extremum: bool,
}
#[derive(Clone, Debug)]
pub enum DensityError {
    Structure(Box<DensityStructureError>),
    DensityUnavailable(Failure),
}
impl From<Failure> for DensityError {
    fn from(e: Failure) -> Self {
        Self::DensityUnavailable(e)
    }
}
impl std::fmt::Display for DensityError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Structure(e) => f.write_str(&e.message),
            Self::DensityUnavailable(e) => e.fmt(f),
        }
    }
}
impl std::error::Error for DensityError {}
#[derive(Clone, Copy, Debug, Default)]
pub enum DensityStart {
    #[default]
    Automatic,
    Trial(f64),
    Anchor(f64),
}
#[derive(Clone, Copy, Debug, Default)]
pub struct DensityRequest {
    pub branch: DensityBranch,
    pub start: DensityStart,
    pub sibling: bool,
    pub replay_pressure: bool,
}
#[derive(Clone, Debug)]
pub struct DensityRoot {
    pub molar_density: f64,
    pub pressure_residual: f64,
    pub pressure_density_derivative: f64,
    pub stable_root_count: Option<usize>,
    pub branch: DensityBranch,
    pub requested_branch: DensityBranch,
    pub convergence: Convergence,
    pub density_loop: DensityLoopWitnesses,
    pub first_numerical_failure: Option<Convergence>,
    pub rank_records: Vec<NumericalRank>,
    pub pressure_closure: DensityPressureClosure,
    pub pressure_replayed: bool,
    pub sibling: Option<Box<DensityRoot>>,
}
impl DensityRoot {
    pub fn density_side(&self) -> DensitySide {
        self.density_loop
            .density_side(self.branch, self.molar_density)
    }
    pub fn regular(&self) -> bool {
        let c = &self.convergence;
        c.stop == epcsaft_core::convergence::Stop::Converged
            && positive(self.molar_density)
            && positive(self.pressure_density_derivative)
            && c.criterion.zip(c.amplification).is_some_and(|(crit, amp)| {
                positive(amp)
                    && (crit.value.max(c.residual) + c.floor.unwrap_or_default()) * amp
                        / self.molar_density
                        <= policy::DENSITY_ANCHOR_REGULARITY.value
            })
    }
}

struct BoundPath {
    owner: Option<Weak<()>>,
    temperature: f64,
    path: VolumePath<Taylor<f64, 4>>,
}

struct ScanCache {
    coupled: bool,
    nodes: BTreeMap<u64, Sample>,
}
#[derive(Default)]
pub struct DensityWorkspace {
    pub(crate) state_chart: Option<crate::energy::StateChart>,
    volume: Option<Box<BoundPath>>,
    geometry: epcsaft_eos::geometry::Geometry<f64>,
    wide: Workspace<Taylor<W, 4>>,
    site_linear: epcsaft_eos::association::Work<Taylor<W, 2>>,
    third: Workspace<Jet<W, 8>>,
    fourth: Workspace<Jet<W, 16>>,
    gradient: Workspace<Jet<f64, 2>>,
    hessian: Workspace<Jet<f64, 4>>,
    cache: BTreeMap<u64, Sample>,
    // Fixed T and x within one state-array partition. Search meshes stay local.
    scan_cache: Option<ScanCache>,
    pub evaluations: usize,
    pub wider_evaluations: usize,
}
impl DensityWorkspace {
    // A model token covers every parameter and the resolved solver options.
    // Raw parameters may change in place, even when their fixed Arc is shared.
    fn bind_volume(
        &mut self,
        owner: Option<Weak<()>>,
        p: &Parameters,
        opts: &SolverOptions,
        t: f64,
        x: &[f64],
    ) {
        let criterion = opts.criterion(SolverOption::Association);
        let amounts = || x.iter().copied().map(Taylor::from_f64).collect();
        if let Some(bound) = &mut self.volume
            && let Some((old, new)) = bound.owner.as_ref().zip(owner.as_ref())
            && old.ptr_eq(new)
        {
            if bound.temperature.to_bits() == t.to_bits()
                && bound.path.amounts().len() == x.len()
                && bound
                    .path
                    .amounts()
                    .iter()
                    .zip(x)
                    .all(|(a, b)| a.center().to_bits() == b.to_bits())
            {
                return;
            }
            bound.temperature = t;
            bound
                .path
                .restart(Taylor::from_f64(t), amounts(), criterion);
        } else {
            self.volume = Some(Box::new(BoundPath {
                owner,
                temperature: t,
                path: VolumePath::new(Taylor::from_f64(t), amounts(), constants(p))
                    .with_association_criterion(criterion),
            }));
        }
        if let Some(scan) = &mut self.scan_cache {
            scan.nodes.clear();
        }
    }
    fn discard_volume(&mut self) {
        self.volume = None;
        self.cache.clear();
        if let Some(scan) = &mut self.scan_cache {
            scan.nodes.clear();
        }
    }

    pub(crate) fn model_root(
        &mut self,
        model: &crate::HelmholtzModel,
        t: f64,
        target: f64,
        x: &[f64],
        request: DensityRequest,
    ) -> Result<DensityRoot, DensityError> {
        search::solve(
            (
                model.parameters(),
                model.solver_options(),
                Some(model.identity()),
            ),
            t,
            target,
            x,
            request,
            self,
        )
    }

    pub(crate) fn reuse_isotherm_samples(
        &mut self,
        plan: Option<epcsaft_eos::association_plan::Plan>,
    ) {
        self.scan_cache = plan.map(|plan| ScanCache {
            coupled: !plan.one_partner_per_site,
            nodes: BTreeMap::new(),
        });
    }
}
const MAX: usize = policy::DENSITY_MAX_ITERATIONS.value as usize;
const HALF: f64 = policy::DENSITY_BISECTION_FRACTION.value;
fn positive(x: f64) -> bool {
    x > 0. && x.is_finite()
}
fn sign(x: f64) -> i8 {
    (x > 0.) as i8 - (x < 0.) as i8
}
fn mid(lo: f64, hi: f64) -> f64 {
    lo + (hi - lo) * HALF
}
fn validate(p: &Parameters, t: f64, x: &[f64]) -> Result<(), Failure> {
    if !positive(t)
        || x.len() != p.component_count()
        || x.iter().any(|&v| v < 0. || !v.is_finite())
        || (x.iter().sum::<f64>() - 1.).abs() > policy::COMPOSITION_SUM_TOLERANCE.value
    {
        return Err(Failure::Declaration(
            "invalid temperature or mole fractions".into(),
            None,
        ));
    }
    Ok(())
}
// Fixed isotherm parameters carry no derivative directions. Keep the lift
// exhaustive so a new active family cannot silently disappear.
fn constants<S: Scalar>(p: &Parameters) -> Parameters<S> {
    let lift = |v: &[f64]| v.iter().copied().map(S::from_f64).collect();
    Parameters {
        fixed: p.fixed.clone(),
        ionic_region_relative_permittivity: S::from_f64(p.ionic_region_relative_permittivity),
        charging_c_dielectric: S::from_f64(p.charging_c_dielectric),
        packing_diameter_angstrom: lift(&p.packing_diameter_angstrom),
        screening_diameter_angstrom: lift(&p.screening_diameter_angstrom),
        msa_diameter_angstrom: lift(&p.msa_diameter_angstrom),
        charging_diameter_angstrom: lift(&p.charging_diameter_angstrom),
        ion_suppression_coefficient: lift(&p.ion_suppression_coefficient),
        segment_count: lift(&p.segment_count),
        sigma_constant: lift(&p.sigma_constant),
        sigma_term_amplitude: lift(&p.sigma_term_amplitude),
        permittivity_term_coefficient: lift(&p.permittivity_term_coefficient),
        dipole_moment_dipole_unit: lift(&p.dipole_moment_dipole_unit),
        quadrupole_moment_dipole_unit_angstrom: lift(&p.quadrupole_moment_dipole_unit_angstrom),
        dispersion_energy_over_k: lift(&p.dispersion_energy_over_k),
        k_ij: lift(&p.k_ij),
        k_ij_qq: lift(&p.k_ij_qq),
        k_ij_mu_q: lift(&p.k_ij_mu_q),
        k_ij_reciprocal_temperature_slope: lift(&p.k_ij_reciprocal_temperature_slope),
        l_ij: lift(&p.l_ij),
        association_energy_over_k: lift(&p.association_energy_over_k),
        association_volume: lift(&p.association_volume),
        contact_distance_angstrom: lift(&p.contact_distance_angstrom),
        dielectric_volume_m3_per_mol: lift(&p.dielectric_volume_m3_per_mol),
        dielectric_temperature_k: lift(&p.dielectric_temperature_k),
        temperature_law_coefficient: lift(&p.temperature_law_coefficient),
        cation_pair_mixing: lift(&p.cation_pair_mixing),
        cation_triple_mixing: lift(&p.cation_triple_mixing),
        pathway_weight: lift(&p.pathway_weight),
    }
}
