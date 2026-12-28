//! Independent logarithmic compositions, phase amounts and volume chart.
use super::*;
use crate::activities::{StandardTerm, reaction_standard_series};
use epcsaft_core::physical_constants::{NUMBER_DENSITY_PER_ANGSTROM3, PI};
use epcsaft_props::{HelmholtzModel, ParameterFamily};

#[derive(Clone, Debug, Default)]
pub struct PrepareOptions {
    pub parameter_actions: bool,
    /// Include inactive species columns for insertion actions.
    pub fixed_parameter_hessian: bool,
    pub thermal: bool,
    pub gradient_only: bool,
    /// Defining chemical row indices pinned at the trace fraction.
    pub clamped_rows: Vec<usize>,
    /// Classified S6 face. Defaults to the compiler's current face.
    pub solid_present: Option<Vec<bool>>,
}
#[derive(Clone, Debug)]
pub struct PhaseEvaluation {
    pub pressure: f64,
    pub composition: Vec<f64>,
    pub amount: f64,
    pub volume: f64,
    pub eta: f64,
    pub derivative: HelmholtzDerivatives,
}
impl PhaseEvaluation {
    /// The log-composition chart represents amounts on a common volume basis.
    pub fn normalized_composition(&self) -> Result<Vec<f64>> {
        let total = self.composition.iter().sum::<f64>();
        require(positive(total), "invalid composition sum")?;
        Ok(self.composition.iter().map(|x| x / total).collect())
    }

    pub fn molar_density(&self) -> f64 {
        self.composition.iter().sum::<f64>() / self.volume
    }
}
#[derive(Clone, Debug)]
pub struct PhasePoint {
    pub point: Vec<f64>,
    pub temperature: f64,
    pub pressure: f64,
    pub feed: Vec<f64>,
    pub feed_total: f64,
    pub phases: Vec<PhaseEvaluation>,
    pub standard: StandardTerm,
    pub(crate) solid_log_k: Vec<f64>,
    pub parameter_actions: bool,
    pub clamped: Vec<Option<usize>>,
    pub present: Vec<bool>,
    pub(super) thermal: bool,
}
pub(super) struct Fluid<S> {
    pub pressure: S,
    pub offset: S,
    pub rigid: bool,
    pub x: Vec<S>,
    pub amount: S,
    pub v: S,
    pub eta: S,
}
pub(super) struct Geometry<S> {
    pub t: S,
    pub p: S,
    pub feed: Vec<S>,
    pub total: S,
    pub theta: Vec<S>,
    pub phases: Vec<Fluid<S>>,
}
pub(super) fn has_calorics(c: &CompiledSystem) -> bool {
    c.inputs()
        .specification
        .targets
        .iter()
        .any(|(kind, _)| *kind != TargetKind::Volume)
}
/// Third diameter moment on *independent*, possibly unnormalized amounts.
/// The property composition API requires sum(x)=1, which is itself a row here.
pub(crate) fn packing<S: Scalar>(model: &HelmholtzModel, t: S, x: &[S], theta: &[S]) -> S {
    use ParameterFamily::*;
    let k = S::from_f64;
    let p = model.parameters();
    let f = &p.fixed;
    let active = |family, index, base| {
        model
            .active_parameters()
            .iter()
            .position(|a| a.family == family && a.indices.contains(&index))
            .map_or(k(base), |j| theta[j])
    };
    let scale = k(PI) / k(6.) * k(NUMBER_DENSITY_PER_ANGSTROM3);
    let mut moment = S::ZERO;
    for j in 0..f.groups.as_ref().map_or(x.len(), |g| g.rows.len()) {
        let (i, m, sigma, epsilon) = if let Some(g) = &f.groups {
            let r = &g.rows[j];
            (r.component, k(r.m), k(r.sigma), k(r.epsilon))
        } else {
            let mut sigma = active(SigmaConstant, j, p.sigma_constant[j]);
            for (a, &i) in f.sigma_term_component.iter().enumerate() {
                if i as usize == j {
                    sigma += active(SigmaTermAmplitude, a, p.sigma_term_amplitude[a])
                        * (k(f.sigma_term_exponent[a]) * t).exp();
                }
            }
            (
                j,
                active(SegmentCount, j, p.segment_count[j]),
                sigma,
                active(DispersionEnergyOverK, j, p.dispersion_energy_over_k[j]),
            )
        };
        let d = if f.charge_number[i] == 0 || f.molecular_ion.get(i).is_some_and(|&v| v != 0) {
            sigma * (S::ONE - k(0.12) * (k(-3.) * epsilon / t).exp())
        } else {
            active(PackingDiameter, i, p.packing_diameter_angstrom[i])
        };
        moment += scale * x[i] * m * d * d * d;
    }
    moment
}

impl<S: Lanes<Real = f64>> Geometry<S> {
    pub fn new(c: &CompiledSystem, y: &[S], control: &[S]) -> Result<Self> {
        Self::with_storage(c, y, control, None, None)
    }

    pub(super) fn with_storage(
        c: &CompiledSystem,
        y: &[S],
        control: &[S],
        storage: Option<Self>,
        prepared: Option<&PhasePoint>,
    ) -> Result<Self> {
        let k = S::from_f64;
        let delta = |i| control.get(i).copied().unwrap_or(S::ZERO);
        let col = |co| c.layout().column(co).map(|j| y[j]);
        let spec = &c.inputs().specification;
        let t = match spec.temperature {
            Intensive::Fixed(t) => k(t) + delta(0),
            Intensive::Free(_) => col(Coordinate::Temperature).unwrap(),
        };
        let p = match spec.pressure {
            Intensive::Fixed(p) => k(p) + delta(1),
            Intensive::Free(_) => col(Coordinate::Pressure).unwrap(),
        };
        require(
            positive(t.center()) && positive(p.center()),
            "invalid temperature or pressure",
        )?;
        let n = c.inputs().species.len();
        let (mut feed, mut theta, mut phases) = storage
            .map(|g| (g.feed, g.theta, g.phases))
            .unwrap_or_default();
        feed.clear();
        feed.reserve(c.n_feed().len());
        let loading = c
            .inputs()
            .loading
            .as_ref()
            .map(|a| (a, col(Coordinate::Loading).unwrap()));
        let initial = if c.base_feed.is_empty() {
            c.n_feed()
        } else {
            &c.base_feed
        };
        for (i, &base) in initial.iter().enumerate() {
            let v = if let Some((a, amount)) = loading {
                k(a.initial[i]) + amount * k(a.direction[i])
            } else {
                k(base)
            };
            feed.push(v + delta(2 + i));
        }
        if let Some(path) = &c.path {
            for (j, lever) in path.levers.iter().enumerate() {
                let q = col(Coordinate::Lever(j)).unwrap();
                for (v, &d) in feed.iter_mut().zip(&lever.direction) {
                    *v += q * k(d);
                }
            }
            require(
                feed.iter()
                    .zip(c.n_feed())
                    .all(|(v, base)| v.center() >= 0. && (*base == 0. || v.center() > 0.)),
                "path left feed simplex",
            )?;
        }
        for (i, t) in c.topology().titrants.iter().enumerate() {
            let extent = col(Coordinate::Titrant(i)).unwrap();
            crate::loading::add_direction(&mut feed, extent, &t.direction)?;
        }
        let total = if feed.is_empty() {
            k(c.feed_total())
        } else {
            sum(&feed)
        };
        require(positive(total.center()), "invalid feed amount")?;
        theta.clear();
        if let Some(m) = c.model().helmholtz() {
            theta.extend(
                m.active_parameters().iter().enumerate().map(|(i, a)| {
                    k(a.family.values(m.parameters())[a.indices[0]]) + delta(2 + n + i)
                }),
            );
        }
        phases.resize_with(c.phases().len(), || Fluid {
            pressure: S::ZERO,
            offset: S::ZERO,
            rigid: false,
            x: Vec::with_capacity(n),
            amount: S::ZERO,
            v: S::ZERO,
            eta: S::ZERO,
        });
        for (pidx, (block, spec)) in c.layout().phases().iter().zip(c.phases()).enumerate() {
            let phase = &mut phases[pidx];
            (phase.pressure, phase.offset) = membrane::pressure(c, pidx, p, y, control)?;
            phase.rigid = matches!(
                c.topology().compartments.get(pidx).map(|s| s.offset),
                Some(crate::declared::PressureOffset::Free { .. })
            );
            let x = &mut phase.x;
            let amount = || match spec.amount {
                AmountKind::Saturated => unreachable!("validated fluid"),
                AmountKind::Free => block.amount.map_or(total, |i| y[i]),
                AmountKind::Pinned(a) => k(a) * total,
            };
            x.clear();
            // A seed on another phase, an amount or a dual leaves this
            // phase's intensive geometry equal to the prepared center.
            if let (Some(at), Some(j)) = (prepared, block.volume)
                && control.is_empty()
                && !c.inputs().specification.temperature.is_free()
                && block.composition.clone().chain([j]).all(|col| {
                    y[col].center() == at.point[col]
                        && (1..S::COUNT).all(|lane| y[col].get(lane) == 0.)
                })
            {
                let f = &at.phases[pidx];
                x.extend(f.composition.iter().copied().map(k));
                phase.v = k(f.volume);
                phase.eta = k(f.eta);
                phase.amount = amount();
                continue;
            }
            x.resize(n, S::ZERO);
            for (j, &i) in block.composition.clone().zip(&spec.support) {
                x[i] = y[j].exp();
                require(positive(x[i].center()), "invalid phase fraction")?;
            }
            let (amount, v, eta) = if let Some(j) = block.volume {
                let amount = amount();
                for &(i, phase) in c.conserved_traces() {
                    if phase == pidx
                        && !control.is_empty()
                        && (1..S::COUNT).any(|l| feed[i].get(l) != 0.)
                    {
                        x[i] = feed[i] / amount;
                    }
                }
                let eta = y[j].exp();
                require(positive(eta.center()), "nonpositive density coordinate")?;
                let coefficient = if let Some(m) = c
                    .model()
                    .helmholtz()
                    .filter(|m| !m.parameters().fixed.ideal_gas)
                {
                    require(
                        eta.center() < policy::CLOSE_PACKING_FRACTION.value,
                        "packing exceeds close packing",
                    )?;
                    packing(m, t, x, &theta)
                } else {
                    S::ONE
                };
                let v = coefficient / eta;
                require(positive(v.center()), "invalid phase volume")?;
                (amount, v, eta)
            } else {
                let q = sum(x);
                require(positive(q.center()), "invalid relative amounts")?;
                for a in x {
                    *a /= q;
                }
                (q * total, S::ZERO, S::ZERO)
            };
            phase.amount = amount;
            phase.v = v;
            phase.eta = eta;
        }
        Ok(Self {
            t,
            p,
            feed,
            total,
            theta,
            phases,
        })
    }
}

pub fn prepare_point(
    c: &CompiledSystem,
    point: &[f64],
    options: PrepareOptions,
) -> Result<PhasePoint> {
    let l = c.layout();
    require(
        (point.len() == l.primal_size() || point.len() == l.unknown_count())
            && point.iter().all(|a| a.is_finite()),
        "invalid equilibrium coordinates",
    )?;
    let geo = Geometry::new(c, point, &[])?;
    let thermal = options.thermal
        || has_calorics(c)
        || c.inputs().specification.temperature.is_free()
        || options.parameter_actions
        || options.fixed_parameter_hessian;
    use DerivativeOrder::*;
    let order = match (options.parameter_actions, thermal, options.gradient_only) {
        (true, _, _) if !options.fixed_parameter_hessian => PhaseParameterHessian,
        (true, _, _) => Hessian,
        _ if options.fixed_parameter_hessian => FixedParameterHessian,
        (_, true, true) => PhaseGradient,
        (_, true, false) => PhaseHessian,
        (_, false, true) => IsothermalPhaseGradient,
        (_, false, false) => IsothermalPhaseHessian,
    };
    let mut phases = Vec::with_capacity(geo.phases.len());
    for f in geo.phases {
        let mut derivative = HelmholtzDerivatives::default();
        if let Some(m) = c.model().helmholtz() {
            derivative = if !thermal
                && f.x.len() == 1
                && c.phases().len() == 2
                && c.inputs().species[0].charge == 0
            {
                m.pure_isothermal(geo.t, f.v, f.x[0])
                    .map_err(invalid)?
                    .derivative
            } else {
                m.evaluate(geo.t, f.v, &f.x, order).map_err(invalid)?
            };
        } else {
            let w = 2 + f.x.len();
            derivative.gradient = vec![0.; w];
            derivative.hessian = vec![0.; w * w];
        }
        phases.push(PhaseEvaluation {
            pressure: f.pressure,
            composition: f.x,
            amount: f.amount,
            volume: f.v,
            eta: f.eta,
            derivative,
        });
    }
    let standard = if let Some(a) = c.fixed_standard() {
        a.clone()
    } else if !thermal
        && c.inputs().specification.pressure.is_free()
        && !c.reference_diagnostics().is_empty()
    {
        reaction::pressure_standard(c, geo.t, geo.p)?
    } else {
        reaction_standard_series(c.model(), c.inputs(), geo.t, geo.p, 2)?.standard
    };
    let mut clamped = vec![None; l.rows().len()];
    for r in options.clamped_rows {
        let row = l
            .rows()
            .get(r)
            .filter(|r| r.kind == RowKind::Chemical)
            .ok_or_else(|| invalid("clamp requires a chemical row"))?;
        clamped[r] = l.column(Coordinate::LogMoleFraction {
            phase: row.phase,
            species: row.index,
        });
    }
    let present = options
        .solid_present
        .unwrap_or_else(|| c.solids().iter().map(|s| s.present).collect());
    require(present.len() == c.solids().len(), "solid face width")?;
    Ok(PhasePoint {
        point: point.to_vec(),
        temperature: geo.t,
        pressure: geo.p,
        feed: geo.feed,
        feed_total: geo.total,
        phases,
        standard,
        solid_log_k: c
            .solids()
            .iter()
            .zip(&c.inputs().solids)
            .map(|(s, spec)| {
                if geo.t == c.seed_temperature() && geo.p == c.seed_pressure() {
                    return Ok(s.log_k);
                }
                Ok(crate::activities::solid_log_k_and_slope(
                    c.model()
                        .helmholtz()
                        .ok_or_else(|| invalid("solid requires EOS"))?,
                    c.inputs()
                        .source_reference
                        .as_ref()
                        .ok_or_else(|| invalid("missing solid reference"))?,
                    spec,
                    geo.t,
                    geo.p,
                )?
                .log_k)
            })
            .collect::<Result<_>>()?,
        parameter_actions: options.parameter_actions,
        thermal,
        clamped,
        present,
    })
}
impl PhasePoint {
    pub fn complete_hessian(&mut self, c: &CompiledSystem) -> Result<()> {
        if let Some(m) = c.model().helmholtz() {
            for f in &mut self.phases {
                if f.derivative.hessian.is_empty() {
                    m.complete_phase_hessian(&mut f.derivative)
                        .map_err(invalid)?;
                }
            }
        }
        Ok(())
    }
}
