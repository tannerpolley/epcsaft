//! Equality of solvent chemical potentials across a semipermeable membrane.
use super::*;
use crate::density::pressure_limit;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OsmoticPressureStatus {
    Available,
    ConstantVolumeOnly,
    PressureLimit,
    NoCrossing,
    Unresolved,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OsmoticRequest {
    Exact,
    ConstantVolume,
}
#[derive(Clone, Debug)]
pub struct OsmoticEndpoint {
    pub pure: ReferenceState,
    pub osmotic_pressure_pa: f64,
    pub residual_j_per_mol: f64,
    pub projected_error_pa: f64,
    pub pressure_tolerance_pa: f64,
}
#[derive(Clone, Debug)]
pub struct OsmoticPressure {
    pub status: OsmoticPressureStatus,
    pub cause: String,
    pub solution: Option<ReferenceState>,
    pub pure_at_solution_pressure: Option<ReferenceState>,
    pub lower: Option<OsmoticEndpoint>,
    pub upper: Option<OsmoticEndpoint>,
    pub osmotic_pressure_constant_volume: Option<f64>,
    pub ln_solvent_activity: Option<f64>,
    pub trial_pressure_pa: Option<f64>,
    pub chemical_tolerance_j_per_mol: f64,
    solvent: usize,
}
impl OsmoticPressure {
    pub fn candidate(&self) -> Option<&OsmoticEndpoint> {
        let (a, b) = (self.lower.as_ref()?, self.upper.as_ref()?);
        Some(
            if a.residual_j_per_mol.abs() <= b.residual_j_per_mol.abs() {
                a
            } else {
                b
            },
        )
    }
    pub fn value(&self) -> Option<f64> {
        self.candidate()
            .filter(|_| self.status == OsmoticPressureStatus::Available)
            .map(|v| v.osmotic_pressure_pa)
    }
    fn refuse(mut self, status: OsmoticPressureStatus, cause: impl Into<String>) -> Self {
        self.status = status;
        self.cause = cause.into();
        self
    }
}
pub type OsmoticAction = Result<f64, Status>;
/// Exact osmotic pressure, constant-volume pressure and ln solvent activity.
pub type OsmoticRows = [OsmoticAction; 3];
#[derive(Clone, Debug)]
pub struct OsmoticDerivatives {
    pub first: Vec<OsmoticRows>,
    pub second: Vec<Vec<OsmoticRows>>,
}

impl HelmholtzModel {
    pub fn osmotic_pressure(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        s: usize,
        request: OsmoticRequest,
    ) -> Result<OsmoticPressure, Failure> {
        use OsmoticPressureStatus::*;
        self.validate_electroneutrality(x)?;
        require(
            s < x.len() && x[s] > 0. && self.parameters().fixed.charge_number[s] == 0,
            "positive neutral solvent required",
        )?;
        let pure = unit(x.len(), s);
        let rt = R * t;
        let mut out = OsmoticPressure {
            status: Unresolved,
            cause: String::new(),
            solution: None,
            pure_at_solution_pressure: None,
            lower: None,
            upper: None,
            osmotic_pressure_constant_volume: None,
            ln_solvent_activity: None,
            trial_pressure_pa: None,
            chemical_tolerance_j_per_mol: rt * self.solver_options().value(SolverOption::Row),
            solvent: s,
        };
        let refuse = |a: MixingStatus| {
            if a == MixingStatus::BranchUnavailable {
                PressureLimit
            } else {
                Unresolved
            }
        };
        let common = self.close_reference(t, p, &pure, Branch::Liquid)?;
        let Some(base) = common.admitted() else {
            return Ok(out.refuse(refuse(common.status), common.cause));
        };
        out.pure_at_solution_pressure = Some(base.clone());
        let mixture = if x == pure {
            common.clone()
        } else {
            self.close_reference(t, p, x, Branch::Liquid)?
        };
        let Some(solution) = mixture.admitted() else {
            return Ok(out.refuse(refuse(mixture.status), mixture.cause));
        };
        out.solution = Some(solution.clone());
        let mu = |a: &ReferenceState| Some(a.log_phi[s]? + (a.pressure / (rt * a.density())).ln());
        let endpoint = |state: &ReferenceState| {
            let rho = state.density();
            let residual = rt
                * ((mu(state)? - mu(solution)?)
                    + ((rho - solution.density()) / solution.density()).ln_1p()
                    - x[s].ln());
            let projected = finite(residual.abs() * rho)?;
            Some(OsmoticEndpoint {
                pure: state.clone(),
                osmotic_pressure_pa: p - state.pressure,
                residual_j_per_mol: residual,
                projected_error_pa: projected,
                pressure_tolerance_pa: pressure_limit(
                    rho,
                    rt,
                    state.pressure,
                    self.solver_options().value(SolverOption::Density),
                ),
            })
        };
        let Some(first) = endpoint(base) else {
            return Ok(out.refuse(Unresolved, "solvent potential unavailable"));
        };
        out.osmotic_pressure_constant_volume = Some(first.residual_j_per_mol * base.density());
        out.ln_solvent_activity = Some(-first.residual_j_per_mol / rt);
        out.lower = Some(first.clone());
        out.upper = Some(first);
        if request == OsmoticRequest::ConstantVolume {
            out.status = ConstantVolumeOnly;
            return Ok(out);
        }
        let budget = policy::DENSITY_MAX_ITERATIONS.value as usize;
        let half = policy::DENSITY_BISECTION_FRACTION.value;
        let window = half * policy::DENSITY_ANCHOR_LOG_WINDOW.value;
        let mut attempts = [0usize; 2];
        let mut limit = budget;
        loop {
            let best = out.candidate().unwrap().clone();
            let q = best.pure.pressure;
            let rho = best.pure.density();
            let correction = best.residual_j_per_mol * rho;
            let lo = out.lower.as_ref().unwrap();
            let hi = out.upper.as_ref().unwrap();
            let bracket = lo.residual_j_per_mol <= 0. && hi.residual_j_per_mol >= 0.;
            if bracket
                && best.residual_j_per_mol.abs() <= out.chemical_tolerance_j_per_mol
                && best.projected_error_pa <= best.pressure_tolerance_pa
            {
                out.status = Available;
                return Ok(out);
            }
            let mut next = if bracket {
                let (l, u) = (lo.pure.pressure, hi.pure.pressure);
                let proposal = q - correction;
                if proposal > l && proposal < u {
                    proposal
                } else {
                    l + (u - l) * half
                }
            } else {
                let span = rho * best.pure.root.pressure_density_derivative * window.exp_m1();
                let distance = (if attempts[0] == 0 {
                    best.projected_error_pa
                } else {
                    2. * best.projected_error_pa
                })
                .max(2. * best.pressure_tolerance_pa);
                // Lower endpoint of the qualified liquid pressure interval, in Pa.
                if correction > 0. && q <= 1. {
                    return Ok(out.refuse(
                        if q < p { NoCrossing } else { PressureLimit },
                        "lower pressure limit of pure liquid interval",
                    ));
                }
                let proposed = q - distance.min(span).copysign(correction);
                if correction > 0. {
                    proposed.max(1.)
                } else {
                    proposed
                }
            };
            if !next.is_finite()
                || next == q
                || (bracket && (next == lo.pure.pressure || next == hi.pure.pressure))
            {
                return Ok(out.refuse(Unresolved, "no representable pressure correction"));
            }
            let trial = loop {
                if !bracket && attempts[0] == limit {
                    let travel = rho.ln() - base.density().ln();
                    let forward = if correction > 0. { -travel } else { travel };
                    limit = budget + (forward.max(0.) / window) as usize
                }
                let count = &mut attempts[usize::from(bracket)];
                if *count >= if bracket { budget } else { limit } {
                    return Ok(out.refuse(Unresolved, "osmotic pressure search budget exhausted"));
                }
                *count += 1;
                out.trial_pressure_pa = Some(next);
                let point = self.close_at(t, next, &pure, Branch::Liquid, Some(rho))?;
                if point.status == MixingStatus::Available {
                    break point.into_state()?;
                }
                if point.status != MixingStatus::BranchUnavailable {
                    return Ok(out.refuse(Unresolved, point.cause));
                }
                let shorter = q + (next - q) * half;
                if shorter == q || shorter == next {
                    return Ok(out.refuse(PressureLimit, point.cause));
                }
                next = shorter;
            };
            if trial.density() == rho {
                return Ok(out.refuse(Unresolved, "pressure correction retained same density"));
            }
            let Some(point) = endpoint(&trial) else {
                return Ok(out.refuse(Unresolved, "nonfinite solvent potential difference"));
            };
            out.trial_pressure_pa = None;
            let lower = if bracket {
                point.residual_j_per_mol < 0.
            } else {
                next < q
            };
            if !bracket && (best.residual_j_per_mol < 0.) != (point.residual_j_per_mol < 0.) {
                if lower {
                    out.upper = Some(best)
                } else {
                    out.lower = Some(best)
                }
            }
            if lower {
                out.lower = Some(point)
            } else {
                out.upper = Some(point)
            }
        }
    }

    pub fn osmotic_derivatives(
        &self,
        closure: &OsmoticPressure,
        axes: &[Direction],
        hessian: bool,
    ) -> Result<OsmoticDerivatives, Failure> {
        let solution = closure
            .solution
            .as_ref()
            .ok_or_else(|| invalid("solution unavailable"))?;
        let common = closure
            .pure_at_solution_pressure
            .as_ref()
            .ok_or_else(|| invalid("pure solvent unavailable"))?;
        let s = closure.solvent;
        let x = &solution.composition;
        let t = solution.temperature;
        self.validate_actions(t, solution.pressure, x, &[], axes, false)?;
        require(
            solution.owner.ptr_eq(&self.identity()) && !axes.is_empty(),
            "osmotic closure model or axes",
        )?;
        let log_a = closure
            .ln_solvent_activity
            .ok_or_else(|| invalid("solvent activity unavailable"))?;
        let n = axes.len();
        let w = unit(x.len(), s);
        let unavailable = Err(Status::CentralPropertyUnavailable);
        let mut out = OsmoticDerivatives {
            first: vec![[unavailable; 3]; n],
            second: if hessian {
                vec![vec![[unavailable; 3]; n]; n]
            } else {
                vec![]
            },
        };
        let mut pure = axes.to_vec();
        for a in &mut pure {
            a.composition.fill(0.)
        }
        let mut shifted = pure.clone();
        let mut scale = vec![unavailable; n];
        let reduced = |a: &ReferenceState, d: &[Direction]| {
            self.reference_column(t, a.pressure, &a.composition, d, &a.root, &w)
        };
        let checked = |v| finite(v).ok_or(Status::Nonfinite);
        for mixed in [false, true] {
            if mixed && !hessian {
                break;
            }
            for i in 0..n {
                for j in if mixed { 0..=i } else { i..=i } {
                    let dirs = |a: &[Direction]| {
                        if mixed {
                            vec![a[i].clone(), a[j].clone()]
                        } else {
                            vec![a[i].clone()]
                        }
                    };
                    let dx = axes[i].composition[s] / x[s];
                    let log_x = if mixed {
                        -dx * (axes[j].composition[s] / x[s])
                    } else {
                        dx
                    };
                    let sol = reduced(solution, &dirs(axes)).and_then(|v| checked(v + log_x));
                    let q = dirs(&pure);
                    let activity = sol.and_then(|v| checked(v - reduced(common, &q)?));
                    let batch = self.at_root(
                        t,
                        common.pressure,
                        &common.composition,
                        &[],
                        &q,
                        &common.root,
                    );
                    let rho = common.density();
                    let cv = activity.and_then(|a| {
                        if batch.density_status != Status::Available {
                            return Err(batch.density_status);
                        }
                        let mut product = R * t * rho * a;
                        if mixed {
                            let scale2 = R
                                * (t * batch
                                    .density_mixed_action
                                    .ok_or(Status::DensityUnavailable)?
                                    + axes[i].temperature * batch.density_action[1]
                                    + axes[j].temperature * batch.density_action[0]);
                            product += scale2 * log_a
                                + scale[i]? * out.first[j][2]?
                                + scale[j]? * out.first[i][2]?;
                        } else {
                            scale[i] = checked(
                                R * (axes[i].temperature * rho + t * batch.density_action[0]),
                            );
                            product += scale[i]? * log_a
                        }
                        checked(-product)
                    });
                    let exact = if closure.value().is_some() {
                        let a = &closure.candidate().unwrap().pure;
                        sol.and_then(|v| {
                            if mixed {
                                out.first[i][0]?;
                                out.first[j][0]?;
                            }
                            checked(R * t * a.density() * (reduced(a, &dirs(&shifted))? - v))
                        })
                    } else {
                        unavailable
                    };
                    let rows = [exact, cv, activity];
                    if mixed {
                        out.second[i][j] = rows;
                        out.second[j][i] = rows
                    } else {
                        out.first[i] = rows;
                        if let Ok(pi) = exact {
                            shifted[i].pressure -= pi
                        }
                    }
                }
            }
        }
        Ok(out)
    }
}
