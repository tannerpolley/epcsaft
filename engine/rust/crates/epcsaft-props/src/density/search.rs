//! Mechanical branch discovery on a single connected isotherm.
use super::*;
use crate::workspace::trace_probe_values;
use DensityBranch::*;
use epcsaft_core::{
    convergence::Stop,
    physical_constants::NUMBER_DENSITY_PER_ANGSTROM3,
    trace::{retain_failure, retain_first},
};
use std::{sync::Arc, time::Instant};

pub(super) const DENSE: [f64; 11] = [
    0.480, 0.505, 0.530, 0.555, 0.580, 0.605, 0.630, 0.655, 0.680, 0.705, 0.730,
];
pub(super) const SECONDARY: &str =
    "increasing branch beyond a separate high-packing-fraction spinodal pair";
const ROUND: f64 = policy::DENSITY_STRUCTURE_ROUNDOFF.value;

impl crate::HelmholtzModel {
    /// Signed pure-component laws, before mixing and ion suppression.
    pub fn component_permittivities(&self, temperature: f64) -> Vec<f64> {
        epcsaft_eos::dielectric::component_values(temperature, self.parameters())
    }
}

pub fn superancillary_starts(p: &Parameters, t: f64) -> Option<[f64; 2]> {
    let f = &p.fixed;
    if f.ideal_gas
        || f.charge_graph.is_some()
        || f.groups.is_some()
        || p.component_count() != 1
        || f.charge_number
            .iter()
            .chain(&f.molecular_ion)
            .any(|&z| z != 0)
        || p.site_count() != 0
        || p.dipole_moment_dipole_unit
            .iter()
            .chain(&p.quadrupole_moment_dipole_unit_angstrom)
            .any(|&v| v != 0.)
        || !f.sigma_term_component.is_empty()
    {
        return None;
    }
    let values =
        ancillary::superancillary_densities(p.segment_count[0], t / p.dispersion_energy_over_k[0])?;
    Some(values.map(|v| v / (NUMBER_DENSITY_PER_ANGSTROM3 * p.sigma_constant[0].powi(3))))
}
pub(super) fn nodes(lower: f64, upper: f64, n: usize) -> Vec<f64> {
    let mut v: Vec<_> = (0..=n)
        .map(|i| (lower.ln() + (upper.ln() - lower.ln()) * i as f64 / n as f64).exp())
        .collect();
    v[0] = lower;
    v[n] = upper;
    v
}
#[derive(Clone, Copy, Debug)]
pub(super) struct Crossing {
    pub best: Sample,
    pub lo: Sample,
    pub hi: Sample,
    pub steps: usize,
}
impl Crossing {
    fn new(a: Sample, b: Sample, target: f64) -> Self {
        let (lo, hi) = if a.rho < b.rho { (a, b) } else { (b, a) };
        Self {
            lo,
            hi,
            best: if lo.gap(target).abs() < hi.gap(target).abs() {
                lo
            } else {
                hi
            },
            steps: 0,
        }
    }
}
#[derive(Clone, Copy)]
struct Candidate {
    cross: Crossing,
    interval: DensityInterval,
    loops: DensityLoopWitnesses,
    subdivide: bool,
}
pub(super) struct Isotherm<'a> {
    pub p: &'a Parameters,
    pub opts: &'a SolverOptions,
    pub t: f64,
    pub target: f64,
    pub rt: f64,
    pub tol: f64,
    pub x: &'a [f64],
    pub domain: DensityDomain,
    pub ws: &'a mut DensityWorkspace,
    pub first: Option<Convergence>,
    pub request: DensityDiagnosticRequest,
    pub report: DensityDiagnostics,
    polar_path: Option<Box<epcsaft_eos::multipole::PolarPath<Taylor<f64, 5>>>>,
    started: Instant,
    loops: DensityLoopWitnesses,
    subdivide: bool,
    marginal: bool,
}
impl<'a> Isotherm<'a> {
    pub fn new(
        p: &'a Parameters,
        opts: &'a SolverOptions,
        t: f64,
        target: f64,
        x: &'a [f64],
        ws: &'a mut DensityWorkspace,
    ) -> Result<Self, Failure> {
        Self::bound((p, opts, None), t, target, x, ws)
    }
    fn bound(
        (p, opts, owner): Source<'a>,
        t: f64,
        target: f64,
        x: &'a [f64],
        ws: &'a mut DensityWorkspace,
    ) -> Result<Self, Failure> {
        ws.cache.clear();
        ws.evaluations = 0;
        ws.wider_evaluations = 0;
        let domain = density_bounds(p, t, target, x, ws)?;
        let first = domain.unresolved.clone();
        ws.bind_volume(owner, p, opts, t, x);
        Ok(Self {
            p,
            opts,
            t,
            target,
            rt: R * t,
            tol: opts.value(SolverOption::Density),
            x,
            domain,
            ws,
            first,
            request: DensityDiagnosticRequest {
                max_seconds: None,
                ..Default::default()
            },
            report: DensityDiagnostics::default(),
            polar_path: domain::polar_path(p, t, x),
            started: Instant::now(),
            loops: Default::default(),
            subdivide: false,
            marginal: false,
        })
    }
    fn structure(&self, message: impl Into<String>) -> DensityError {
        DensityError::Structure(Box::new(DensityStructureError {
            message: message.into(),
            first_numerical_failure: self.first.clone(),
            unresolved_pressure_extremum: self.marginal,
        }))
    }
    pub fn charge(&mut self) -> Result<(), Failure> {
        if self.ws.evaluations >= self.request.max_evaluations
            || self
                .request
                .max_seconds
                .is_some_and(|s| self.started.elapsed().as_secs_f64() >= s)
        {
            return Err(Failure::Convergence(Box::new(Convergence {
                stop: Stop::BudgetExhausted,
                evaluations: self.ws.evaluations,
                cause: "density diagnostic budget exhausted".into(),
                ..Default::default()
            })));
        }
        self.ws.evaluations += 1;
        Ok(())
    }
    pub fn at(&mut self, r: f64) -> Result<Sample, Failure> {
        self.sample_at(r, true)
    }
    fn sample_at(&mut self, r: f64, reusable: bool) -> Result<Sample, Failure> {
        if let Some(&point) = self.ws.cache.get(&r.to_bits()) {
            return Ok(point);
        }
        self.charge()?;
        // A memo hit still counts against this search's evaluation budget.
        if reusable
            && self.first.is_none()
            && let Some(&point) = self
                .ws
                .scan_cache
                .as_ref()
                .and_then(|memo| memo.nodes.get(&r.to_bits()))
        {
            self.ws.cache.insert(r.to_bits(), point);
            return Ok(point);
        }
        let path = &mut self.ws.volume.as_mut().expect("bound isotherm").path;
        let result = ordinary(path, self.t, r);
        retain_first(
            &mut self.first,
            path.scratch().association.diagnostics.first.clone(),
            false,
        );
        let point =
            match result.inspect_err(|err| retain_failure(&mut self.first, err, "density scan")) {
                Ok(point) => {
                    if reusable
                        && self.first.is_none()
                        && let Some(memo) = &mut self.ws.scan_cache
                    {
                        memo.nodes.insert(r.to_bits(), point);
                    }
                    point
                }
                Err(Failure::Convergence(c))
                    if c.stop == Stop::ConvergedToFloor
                        && c.criterion
                            .is_some_and(|v| v.name == policy::ASSOCIATION_RESIDUAL.name) =>
                {
                    let q = wider_pressure(self.p, self.t, r, self.x, self.ws)?;
                    if !q.uncertainty.is_finite()
                        || !q.association_refinement.is_some_and(|v| {
                            v.residual <= self.opts.value(SolverOption::Association)
                        })
                    {
                        return Err(Failure::Convergence(c));
                    }
                    Sample {
                        rho: r,
                        pressure: q.pressure,
                        slope: q.slope,
                        curvature: q.curvature,
                        uncertainty: q.uncertainty,
                        site: q.site_uncertainty,
                        fold_gap: None,
                    }
                }
                Err(e) => return Err(e),
            };
        self.ws.cache.insert(r.to_bits(), point);
        Ok(point)
    }
    pub fn polar(&mut self, l: f64, h: f64) -> Result<(), Failure> {
        domain::polar(self.polar_path.as_deref_mut(), l, h)
    }
    fn reduced(&self, p: Sample) -> f64 {
        p.gap(self.target) / (p.rho * self.rt)
    }
    fn derivative(&self, p: Sample) -> f64 {
        (p.slope - p.gap(self.target) / p.rho) / (p.rho * self.rt)
    }
    fn witness(&mut self, p: Sample, fold: bool) {
        if p.slope >= 0. {
            return;
        }
        let l = &mut self.loops;
        if !fold {
            l.negative_slope_density.get_or_insert(p.rho);
        }
        l.first_negative_slope_density = Some(
            l.first_negative_slope_density
                .map_or(p.rho, |x| x.min(p.rho)),
        );
        l.last_negative_slope_density = Some(
            l.last_negative_slope_density
                .map_or(p.rho, |x| x.max(p.rho)),
        );
    }
    fn slope_radius(&self, p: Sample) -> f64 {
        // Each slope is RT times a sum of ideal and residual contributions.
        ROUND * (self.rt + self.rt + p.slope.abs())
    }
    fn contradiction(&self, a: Sample, b: Sample) -> bool {
        let radius =
            |p: Sample| ROUND * (p.curvature.abs() + 4. * (self.rt + p.slope.abs()) / p.rho);
        let convex = |p: Sample| p.curvature > radius(p);
        let concave = |p: Sample| p.curvature < -radius(p);
        let reversal = if concave(a) {
            b.slope - a.slope
        } else {
            a.slope - b.slope
        };
        (convex(a) && concave(b))
            || (b.rho - a.rho > policy::DENSITY_SLOPE_SEPARATION.value * b.rho
                && ((convex(a) && convex(b)) || (concave(a) && concave(b)))
                && reversal > self.slope_radius(a) + self.slope_radius(b))
    }
    fn marginal_fold(&mut self, p: &mut Sample) -> Result<bool, Failure> {
        let limit = self.tol * p.rho * self.rt;
        if p.gap(self.target).abs() > limit + ROUND * (p.pressure.abs() + self.target)
            && (!self.subdivide || self.p.site_count() > 0)
        {
            return Ok(false);
        }
        let q = wide(
            &constants(self.p),
            self.t,
            W::from_f64(p.rho),
            self.x,
            self.opts,
            self.ws,
        )?;
        let gap = (q.pressure - W::from_f64(self.target)).checked_f64()?;
        p.fold_gap = Some(gap);
        Ok(gap.abs() <= limit)
    }
    pub fn crossing(
        &mut self,
        mut lo: Sample,
        mut hi: Sample,
        fold: bool,
        refine: bool,
        strict: bool,
    ) -> Result<Crossing, Failure> {
        self.polar(lo.rho, hi.rho)?;
        let target = self.target;
        let value = |p: Sample| if fold { p.slope } else { p.gap(target) };
        let checked = !strict && !fold && self.subdivide && self.p.site_count() > 0;
        let rt = self.rt;
        let tol = self.tol;
        let side = |p: Sample| {
            if checked && (p.gap(target) / (p.rho * rt)).abs() <= tol {
                0
            } else {
                sign(value(p))
            }
        };
        for steps in 0..=MAX {
            let best = if value(lo).abs() <= value(hi).abs() {
                lo
            } else {
                hi
            };
            let result = Crossing {
                lo,
                hi,
                best,
                steps,
            };
            let width = hi.rho - lo.rho;
            let closed = if strict {
                width <= self.request.density_tolerance
                    && (hi.rho / lo.rho).ln() <= self.request.log_tolerance
            } else if fold {
                best.slope.abs() <= ROUND * rt
            } else {
                self.reduced(best).abs() <= tol
                    && (value(best) / best.slope).abs() <= tol.min(f64::EPSILON.sqrt()) * best.rho
                    && (!checked || width * self.derivative(best).abs() <= tol)
            };
            if !refine || value(best) == 0. || closed {
                return Ok(result);
            }
            let middle = mid(lo.rho, hi.rho);
            if steps == MAX || middle == lo.rho || middle == hi.rho {
                if strict
                    || (checked
                        && !(side(lo) < 0
                            && side(hi) > 0
                            && lo.slope > 0.
                            && hi.slope > 0.
                            && lo.rho.next_up() == hi.rho))
                {
                    return Err(Failure::Domain(
                        if strict {
                            "density diagnostic bracket unresolved within search budget"
                        } else {
                            "density root bracket unresolved within the search budget"
                        }
                        .into(),
                    ));
                }
                return Ok(result);
            }
            let lower = best.rho == lo.rho;
            let next = if checked && side(best) == 0 {
                best.rho
                    + (HALF * HALF * tol / self.derivative(best).abs()).copysign(if lower {
                        1.
                    } else {
                        -1.
                    })
            } else {
                best.rho - value(best) / if fold { best.curvature } else { best.slope }
            };
            let trial = self.at(if next > lo.rho && next < hi.rho {
                next
            } else {
                middle
            })?;
            let replace = if checked && side(best) == 0 {
                lower
            } else if checked && side(trial) == 0 {
                !lower
            } else {
                side(trial) != side(lo)
            };
            if replace { hi = trial } else { lo = trial }
        }
        unreachable!()
    }
    pub fn reversal(
        &mut self,
        mut lo: Sample,
        mut hi: Sample,
        sentinel: bool,
        diagnostic: bool,
    ) -> Result<Option<Sample>, Failure> {
        let slope = lo.slope;
        for _ in 0..MAX {
            let m = mid(lo.rho, hi.rho);
            if m == lo.rho || m == hi.rho {
                break;
            }
            let p = self.at(m)?;
            if diagnostic {
                let mut row = self.row(p, m, m, false);
                row.declared = false;
                row.linked = true;
                self.report.samples.push(row)
            }
            if p.slope * slope <= 0. || (sentinel && p.slope.abs() <= self.slope_radius(p)) {
                return Ok(Some(p));
            }
            if (!self.subdivide || sentinel)
                && p.slope.abs() > lo.curvature.abs().max(hi.curvature.abs()) * (hi.rho - lo.rho)
            {
                break;
            }
            if p.curvature * lo.curvature > 0. {
                lo = p
            } else {
                hi = p
            }
        }
        Ok(None)
    }
    fn cell(
        &mut self,
        a: Sample,
        b: Sample,
        adaptive: bool,
        roots: &mut Vec<Crossing>,
        folds: &mut Vec<(f64, bool)>,
    ) -> Result<(), Failure> {
        self.polar(a.rho, b.rho)?;
        self.subdivide |= self.contradiction(a, b);
        let (mut l, mut h) = (a, b);
        if (a.slope > 0.) != (b.slope > 0.) {
            let mut fold = self.crossing(a, b, true, true, false)?;
            self.witness(if a.slope > 0. { fold.hi } else { fold.lo }, true);
            let marginal = self.marginal_fold(&mut fold.best)?;
            self.marginal |= marginal;
            folds.push((fold.best.rho, marginal));
            if marginal {
                return Ok(());
            }
            if a.slope > 0. {
                h = fold.best
            } else {
                l = fold.best
            }
        } else if adaptive
            && a.curvature * a.slope < 0.
            && b.curvature * b.slope > 0.
            && let Some(m) = self.reversal(a, b, false, false)?
        {
            let before = folds.len();
            self.cell(a, m, false, roots, folds)?;
            self.cell(m, b, false, roots, folds)?;
            if a.slope > 0.
                && self.loops.negative_slope_density.is_none()
                && folds.len() == before + 2
            {
                let q = self.at(mid(folds[before].0, folds[before + 1].0))?;
                self.witness(q, false)
            }
            self.witness(m, false);
            return Ok(());
        } else if a.slope < 0. || b.slope < 0. {
            return Ok(());
        }
        if sign(l.gap(self.target)) * sign(h.gap(self.target)) < 0 {
            roots.push(Crossing::new(l, h, self.target))
        }
        Ok(())
    }
    fn scan(&mut self, grid: &[f64]) -> Result<Vec<Crossing>, DensityError> {
        let mut roots = vec![];
        let mut folds = vec![];
        let mut last = None;
        let mut interruption = None;
        for &rho in grid {
            let p = match self.at(rho) {
                Ok(p) => p,
                Err(Failure::Convergence(c))
                    if c.criterion
                        .is_some_and(|t| t.name == policy::ASSOCIATION_RESIDUAL.name) =>
                {
                    interruption.get_or_insert(c);
                    last = None;
                    continue;
                }
                Err(e) => return Err(e.into()),
            };
            if p.gap(self.target) == 0. && p.slope > 0. {
                roots.push(Crossing::new(p, p, self.target))
            }
            if let Some(a) = last {
                self.cell(a, p, true, &mut roots, &mut folds)?
            }
            self.witness(p, false);
            last = Some(p)
        }
        if let Some(c) = interruption {
            return Err(self.structure(format!(
                "density scan interrupted by association: {}",
                c.cause
            )));
        }
        roots.retain(|r| {
            let i = folds.partition_point(|f| f.0 < mid(r.lo.rho, r.hi.rho));
            !(folds.get(i).is_some_and(|f| f.1) || i > 0 && folds[i - 1].1)
        });
        roots.sort_by(|a, b| a.best.rho.total_cmp(&b.best.rho));
        Ok(roots)
    }
    fn mesh(
        &mut self,
        d: DensityInterval,
        start: Option<f64>,
        linear: bool,
    ) -> Result<Vec<Crossing>, DensityError> {
        let DensityInterval { lower: l, upper: h } = d;
        if l == h {
            return self.scan(&[l]);
        }
        let n = policy::DENSITY_BRACKET_INTERVALS.value as usize;
        let mut grid = nodes(l, h, n);
        let scale = self.domain.geometric_cap / policy::CLOSE_PACKING_FRACTION.value;
        for r in [self.target / self.rt, 0.133 * scale, 0.38 * scale]
            .into_iter()
            .chain(start)
        {
            if r > l && r < h {
                grid.push(r)
            }
        }
        if linear {
            for i in 1..n / 2 {
                grid.push(l + (h - l) * i as f64 / (n / 2) as f64)
            }
        }
        grid.sort_by(f64::total_cmp);
        grid.dedup();
        self.scan(&grid)
    }
    fn dense(
        &mut self,
        d: DensityInterval,
    ) -> Result<Option<(Crossing, Crossing, f64)>, DensityError> {
        let before = self.ws.evaluations;
        let result = self.dense_folds(d, before);
        if let Err(error) = &result {
            trace_probe_values(
                "density_spinodal_unresolved",
                &[(self.ws.evaluations - before) as f64],
                0,
                &error.to_string(),
            );
        }
        result
    }
    fn dense_folds(
        &mut self,
        d: DensityInterval,
        before: usize,
    ) -> Result<Option<(Crossing, Crossing, f64)>, DensityError> {
        let coeff = self.domain.packing_coefficient;
        if d.upper * coeff < DENSE[0] {
            return Ok(None);
        }
        let mut grid: Vec<_> = DENSE
            .iter()
            .map(|v| v / coeff)
            .filter(|&r| r > d.lower && r < d.upper)
            .collect();
        grid.push(d.upper);
        grid.extend(
            self.ws
                .cache
                .values()
                .map(|p| p.rho)
                .filter(|&r| d.contains(r) && r * coeff >= DENSE[0]),
        );
        grid.sort_by(f64::total_cmp);
        grid.dedup();
        let mut dense = Vec::new();
        for r in grid {
            let point = match self.at(r) {
                Ok(p) => p,
                Err(e) => {
                    return Err(
                        self.structure(format!("high-density spinodal screening unresolved: {e}"))
                    );
                }
            };
            if !point.curvature.is_finite() {
                return Err(self.structure("nonfinite dense pressure curvature"));
            }
            dense.push(point)
        }
        trace_probe_values(
            "density_spinodal_sentinel",
            &[
                dense[0].rho,
                dense.last().unwrap().rho,
                (self.ws.evaluations - before) as f64,
            ],
            0,
            "",
        );
        let mut down = dense
            .windows(2)
            .position(|v| v[0].slope > 0. && v[1].slope < 0.);
        if down.is_none()
            && let Some((i, v)) = dense
                .windows(2)
                .enumerate()
                .filter(|(_, v)| {
                    v[0].slope > 0. && v[1].slope > 0. && v[0].curvature < 0. && v[1].curvature > 0.
                })
                .min_by(|(_, a), (_, b)| {
                    a[0].slope
                        .min(a[1].slope)
                        .total_cmp(&b[0].slope.min(b[1].slope))
                })
            && let Some(m) = self.reversal(v[0], v[1], true, false)?
        {
            if m.slope.abs() <= self.slope_radius(m) {
                self.marginal = true;
                return Err(self.structure("unresolved tangent high-density spinodal"));
            }
            dense.insert(i + 1, m);
            down = Some(i)
        }
        let Some(i) = down else { return Ok(None) };
        let Some(j) = dense
            .windows(2)
            .enumerate()
            .skip(i + 1)
            .find_map(|(i, v)| (v[0].slope < 0. && v[1].slope > 0.).then_some(i))
        else {
            self.witness(*dense.last().unwrap(), false);
            return Ok(None);
        };
        let earlier =
            |loops: DensityLoopWitnesses| loops.outer(Vapor).is_some_and(|v| v < dense[i].rho);
        if !earlier(self.loops) {
            let seed = 0.133 / coeff;
            if seed > d.lower && seed < dense[i].rho {
                let q = self.at(seed)?;
                self.witness(q, false)
            }
            if !earlier(self.loops) {
                return Ok(None);
            }
        }
        // The structured search may only have recorded an ordinary loop
        // witness. Preserve it before the secondary fold extends the range.
        self.loops.first_negative_slope_density = self.loops.outer(Vapor);
        let falling = self.crossing(dense[i], dense[i + 1], true, true, true)?;
        let rising = self.crossing(dense[j], dense[j + 1], true, true, true)?;
        if falling.hi.rho >= rising.lo.rho || falling.best.pressure <= rising.best.pressure {
            self.marginal = true;
            return Err(self.structure("unresolved high-density spinodal pair"));
        }
        trace_probe_values(
            "density_secondary_folds",
            &[
                falling.best.rho,
                falling.best.pressure,
                rising.best.rho,
                rising.best.pressure,
                (self.ws.evaluations - before) as f64,
            ],
            0,
            "",
        );
        Ok(Some((falling, rising, dense.last().unwrap().pressure)))
    }
    fn secondary_witness(&mut self, up: Crossing) {
        let q = up.best;
        if q.gap(self.target) <= self.tol * q.rho * self.rt + q.uncertainty
            || self
                .p
                .fixed
                .charge_number
                .iter()
                .zip(self.x)
                .any(|(&z, &v)| z != 0 && v > 0.)
        {
            self.witness(up.lo, true)
        }
    }
    fn enumerate(
        &mut self,
        mut d: DensityInterval,
        start: Option<f64>,
        request: DensityRequest,
    ) -> Result<Vec<Candidate>, DensityError> {
        self.loops = Default::default();
        self.subdivide = false;
        let mut structured = Structured {
            iso: self,
            d,
            points: vec![],
        };
        let mut roots = structured.roots(request, start).unwrap_or_default();
        let sampled_dense = structured
            .points
            .iter()
            .any(|s| s.rho * structured.iso.domain.packing_coefficient >= DENSE[0]);
        let cold = self.p.dispersion_energy_over_k.len() == 1
            && self.t < self.p.dispersion_energy_over_k[0];
        let coeff = self.domain.packing_coefficient;
        let reaches = |roots: &[Crossing]| roots.iter().any(|q| q.hi.rho * coeff >= DENSE[0]);
        let inspect = reaches(&roots)
            || (self.subdivide && sampled_dense)
            || (cold && self.loops.negative_slope_density.is_some());
        let mut secondary = if inspect { self.dense(d)? } else { None };
        if roots.is_empty() && secondary.is_none() {
            roots = self.mesh(d, start, false)?;
            if !inspect
                && (reaches(&roots)
                    || (cold && self.loops.negative_slope_density.is_some())
                    || (sampled_dense && self.subdivide))
            {
                secondary = self.dense(d)?
            }
            if self.subdivide && secondary.is_none() {
                self.loops = Default::default();
                roots = self.mesh(d, start, true)?
            }
        }
        if let Some((down, up, outer)) = secondary {
            let excluded = roots.iter().any(|q| q.best.rho > up.best.rho);
            d.upper = down.lo.rho;
            if roots.is_empty() || roots.iter().any(|q| q.hi.rho >= d.upper) {
                let mut endpoint = down.lo;
                let marginal = self.marginal_fold(&mut endpoint)?;
                self.loops = Default::default();
                self.subdivide = false;
                roots = self.mesh(d, start, false)?;
                if marginal {
                    self.marginal = true;
                    roots.retain(|q| q.hi.rho != d.upper)
                }
            }
            self.secondary_witness(up);
            if roots.is_empty()
                && (excluded || (self.target > up.best.pressure && self.target <= outer))
            {
                return Err(self.structure(format!(
                    "no admitted stable density root (count 0), {SECONDARY}, folds {} and {} mol/m3",
                    down.best.rho, up.best.rho
                )));
            }
        }
        Ok(roots
            .into_iter()
            .map(|cross| Candidate {
                cross,
                interval: d,
                loops: self.loops,
                subdivide: self.subdivide,
            })
            .collect())
    }
    // Keep a closing anchor at its public coordinate. A moved anchor must
    // be connected by positive slopes and bracketed inside the local window.
    fn local_newton(
        &mut self,
        mut p: Sample,
        d: DensityInterval,
    ) -> Result<Option<Crossing>, Failure> {
        for steps in 0..MAX {
            if p.slope <= 0. {
                break;
            }
            let step = p.gap(self.target) / p.slope;
            let next = p.rho - step;
            if !d.contains(next) {
                break;
            }
            if self.reduced(p).abs() <= self.tol
                && step.abs() <= self.tol.min(f64::EPSILON.sqrt()) * p.rho
            {
                let edge = self.at(if p.curvature > 0. { d.lower } else { d.upper })?;
                if edge.slope <= 0. || sign(edge.curvature) != sign(p.curvature) {
                    break;
                }
                self.polar(p.rho.min(edge.rho), p.rho.max(edge.rho))?;
                if p.gap(self.target) != 0. {
                    let beyond =
                        next - (HALF * HALF * self.tol / self.derivative(p).abs()).copysign(step);
                    if !d.contains(beyond) {
                        break;
                    }
                    self.polar(p.rho.min(beyond), p.rho.max(beyond))?;
                    let far = self.at(beyond)?;
                    if far.slope <= 0. || sign(p.gap(self.target)) * sign(far.gap(self.target)) >= 0
                    {
                        break;
                    }
                    if steps > 0 && next != p.rho && next != far.rho {
                        let moved = self.at(next)?;
                        if moved.slope > 0.
                            && moved.gap(self.target).abs() < p.gap(self.target).abs()
                        {
                            return Ok(Some(Crossing {
                                steps: steps + 1,
                                ..Crossing::new(moved, moved, self.target)
                            }));
                        }
                    }
                }
                return Ok(Some(Crossing {
                    steps,
                    ..Crossing::new(p, p, self.target)
                }));
            }
            if next == p.rho || next == d.lower || next == d.upper {
                break;
            }
            self.polar(p.rho.min(next), p.rho.max(next))?;
            let moved = self.at(next)?;
            if moved.slope <= 0. || self.at(mid(p.rho, next))?.slope <= 0. {
                break;
            }
            p = moved;
        }
        Ok(None)
    }
    fn anchor(&mut self, start: f64, branch: DensityBranch) -> Result<Candidate, DensityError> {
        let fail = |stop, cause: &str, residual, evaluations| {
            Failure::Convergence(Box::new(Convergence {
                stop,
                cause: cause.into(),
                criterion: Some(self.opts.criterion(SolverOption::Density)),
                residual,
                evaluations,
                ..Default::default()
            }))
        };
        let Some(&d) = self.domain.intervals.iter().find(|d| {
            d.contains(start)
                && start > self.domain.offered.lower
                && start < self.domain.offered.upper
        }) else {
            return Err(fail(
                Stop::LeftDomain,
                &format!("density anchor outside the admitted density domain, anchor={start}, lower={}, upper={}",
                    self.domain.offered.lower, self.domain.offered.upper),
                0.,
                0,
            )
            .into());
        };
        let window = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
        let local = DensityInterval {
            lower: d.lower.max((start.ln() - window).exp()),
            upper: d.upper.min((start.ln() + window).exp()),
        };
        let a = self.at(start)?;
        let roots = if let Some(q) = self.local_newton(a, local)? {
            vec![q]
        } else {
            let mut grid = nodes(
                local.lower,
                local.upper,
                policy::DENSITY_ANCHOR_SCAN_INTERVALS.value as usize,
            );
            grid.push(start);
            grid.sort_by(f64::total_cmp);
            grid.dedup();
            self.scan(&grid)?
        };
        let mut interval = local;
        let in_dense_band = |r: f64| r * self.domain.packing_coefficient >= DENSE[0];
        let inspect = in_dense_band(start)
            || matches!(roots.as_slice(), [root]
            if in_dense_band(root.hi.rho) || (self.subdivide && in_dense_band(local.upper)));
        if inspect && let Some((down, up, _)) = self.dense(d)? {
            if start > up.best.rho || roots.iter().any(|q| q.best.rho > up.best.rho) {
                return Err(self.structure(format!(
                    "density anchor on screened secondary liquid branch, anchor={start} mol/m3, downward fold={} mol/m3, upward fold={} mol/m3",
                    down.best.rho, up.best.rho
                )));
            }
            interval.upper = interval.upper.min(down.lo.rho);
            self.secondary_witness(up)
        }
        if let [cross] = roots.as_slice() {
            let cross = if cross.lo.rho == cross.hi.rho {
                *cross
            } else {
                self.crossing(cross.lo, cross.hi, false, true, false)?
            };
            let r = cross.best.rho;
            let opposite = a.slope < 0.
                && if branch == Vapor {
                    r >= start
                } else {
                    r <= start
                };
            let disconnected = opposite.then_some(start).or_else(|| {
                self.ws
                    .cache
                    .values()
                    .find(|p| {
                        // A continuation from inside the loop must cross its fold.
                        // A sample already satisfying the fold stopping criterion
                        // cannot demonstrate a second unstable interval.
                        p.rho > r.min(start)
                            && p.rho < r.max(start)
                            && p.slope < 0.
                            && (a.slope >= 0. || p.slope.abs() > ROUND * self.rt)
                    })
                    .map(|p| p.rho)
            });
            if let Some(witness) = disconnected {
                return Err(fail(
                    Stop::Infeasible,
                    &format!("density anchor {start}, unstable witness {witness} mol/m3"),
                    self.reduced(a).abs(),
                    self.ws.evaluations,
                )
                .into());
            }
            return Ok(Candidate {
                cross,
                interval,
                loops: self.loops,
                subdivide: self.subdivide,
            });
        }
        Err(fail(
            if roots.is_empty() {
                Stop::LeftDomain
            } else {
                Stop::Infeasible
            },
            "density anchor cannot reach a unique root inside its local window",
            self.reduced(a).abs(),
            self.ws.evaluations,
        )
        .into())
    }
    fn enumeration_error(
        &mut self,
        interval: DensityInterval,
        error: DensityError,
    ) -> DensityError {
        use epcsaft_core::convergence::optional_number;
        if !self.subdivide {
            return error;
        }
        if let DensityError::DensityUnavailable(failure) = &error {
            retain_failure(&mut self.first, failure, "density enumeration");
        }
        self.structure(format!(
            "could not resolve the density structure; curvature order; T={} K; P={} Pa; enumeration interval=[{},{}] mol/m3; unresolved: {error}",
            optional_number(Some(self.t)), optional_number(Some(self.target)),
            optional_number(Some(interval.lower)), optional_number(Some(interval.upper))
        ))
    }
    fn selected(
        &mut self,
        c: Candidate,
        requested: DensityBranch,
        count: Option<usize>,
        replay: bool,
    ) -> Result<DensityRoot, DensityError> {
        self.subdivide = c.subdivide;
        let refined = if c.cross.lo.rho == c.cross.hi.rho {
            c.cross
        } else {
            self.crossing(c.cross.lo, c.cross.hi, false, true, false)
                .map_err(|e| self.enumeration_error(c.interval, e.into()))?
        };
        trace_probe_values(
            "density_selected_bracket",
            &[
                c.cross.lo.rho,
                c.cross.hi.rho,
                refined.lo.rho,
                refined.hi.rho,
            ],
            0,
            "",
        );
        let p = refined.best;
        if p.slope <= 0. {
            return Err(self.structure("pressure crossing has nonpositive slope"));
        }
        let mut point = p.point();
        let mut witness = None;
        let mut cause = String::new();
        let mut steps = 0;
        let mut replayed = false;
        if !self.p.fixed.ideal_gas
            && (replay
                || pressure_publication_replay(&point, self.rt, self.tol)
                || p.gap(self.target).abs() + p.uncertainty
                    >= pressure_limit(p.rho, self.rt, self.target, self.tol))
        {
            let mut interval = c.interval;
            if let Some(r) = c.loops.outer(Vapor)
                && r > p.rho
            {
                interval.upper = interval.upper.min(r)
            }
            if let Some(r) = c.loops.outer(Liquid)
                && r < p.rho
            {
                interval.lower = interval.lower.max(r)
            }
            let request = RefinementRequest {
                start: p.rho,
                target: self.target,
                interval,
            };
            match density_refine_pressure(self.p, self.opts, self.t, self.x, request, self.ws) {
                Ok(result) => {
                    point = result.point;
                    steps = result.iterations;
                    cause = result.cause;
                    witness = result.witness;
                    replayed = true
                }
                Err(e) => {
                    retain_failure(&mut self.first, &e, "wider density pressure");
                    cause = e.to_string()
                }
            }
        }
        retain_first(
            &mut self.first,
            point.first_numerical_failure.clone(),
            false,
        );
        let mut closure = pressure_closure(&point, self.rt, self.target, self.tol);
        closure.witness = witness;
        let criterion = self.opts.criterion(SolverOption::Density);
        let stop = classify_pressure(&point, &closure, criterion, self.rt, steps == MAX);
        if stop == Stop::ConvergedToFloor {
            cause = "pressure closure limited by adjacent representable densities".into()
        } else if stop == Stop::Converged {
            cause.clear()
        } else if cause.is_empty() {
            cause = "pressure closure criterion unresolved".into()
        }
        let scale = point.density * self.rt;
        let rank = NumericalRank {
            basis: "scalar_density".into(),
            dimension: 1,
            rank: positive((point.slope / scale).abs()) as usize,
            ..Default::default()
        };
        let record = Convergence {
            stop,
            cause,
            criterion: Some(criterion),
            residual: closure.signed_residual_pa.abs() / scale,
            floor: Some(point.site_uncertainty / scale),
            amplification: Some(scale / point.slope),
            evaluations: self.ws.evaluations,
            iterations: refined.steps
                + if c.cross.lo.rho == c.cross.hi.rho {
                    0
                } else {
                    c.cross.steps
                }
                + steps,
            rank: Some(Arc::new(rank.clone())),
            ..Default::default()
        };
        // A checked association enclosure relies on the signs at both
        // adjacent densities. A disjoint replay witness disproves those signs.
        if c.subdivide
            && self.p.site_count() > 0
            && refined.lo.rho.next_up() == refined.hi.rho
            && let Some(w) = &closure.witness
            && (w.upper_density < refined.lo.rho || w.lower_density > refined.hi.rho)
        {
            if !matches!(stop, Stop::Converged | Stop::ConvergedToFloor) {
                retain_first(&mut self.first, Some(record), false);
            } else {
                retain_first(
                    &mut self.first,
                    Some(epcsaft_core::convergence::refusal(
                        "density enumeration: density root bracket unresolved within the search budget"
                            .into(),
                        epcsaft_core::convergence::WorkLimit::None,
                    )),
                    false,
                );
            }
            return Err(self.enumeration_error(
                c.interval,
                self.structure("density root bracket unresolved within the search budget"),
            ));
        }
        let mut first = self.first.clone();
        if !matches!(stop, Stop::Converged | Stop::ConvergedToFloor) {
            retain_first(&mut first, Some(record.clone()), false)
        }
        Ok(DensityRoot {
            molar_density: point.density,
            pressure_residual: closure.signed_residual_pa,
            pressure_density_derivative: point.slope,
            stable_root_count: count.filter(|_| self.domain.unresolved.is_none()),
            branch: if self.p.fixed.ideal_gas {
                Vapor
            } else if count == Some(1)
                || (count.is_none()
                    && c.loops.density_side(Unspecified, point.density)
                        == DensitySide::BetweenLoops)
            {
                Unspecified
            } else {
                requested
            },
            requested_branch: requested,
            convergence: record,
            density_loop: c.loops,
            first_numerical_failure: first,
            rank_records: vec![rank],
            pressure_closure: closure,
            pressure_replayed: replayed,
            sibling: None,
        })
    }
}

struct Structured<'a, 'b> {
    iso: &'a mut Isotherm<'b>,
    d: DensityInterval,
    points: Vec<Sample>,
}
impl Structured<'_, '_> {
    fn sample(&mut self, r: f64) -> Option<Sample> {
        if !(r > self.d.lower && r < self.d.upper) || self.points.len() >= MAX {
            return None;
        }
        let i = self.points.partition_point(|p| p.rho < r);
        if self.points.get(i).is_some_and(|p| p.rho == r) {
            return None;
        }
        // Only the first sample of a coupled structured search is independent
        // of its earlier site series. Keep subsequent samples search-local.
        let reusable = self.points.is_empty()
            || self
                .iso
                .ws
                .scan_cache
                .as_ref()
                .is_none_or(|memo| !memo.coupled);
        let q = self.iso.sample_at(r, reusable).ok()?;
        if !q.curvature.is_finite() || q.curvature == 0. || q.slope == 0. {
            return None;
        }
        let mut broken = false;
        for &p in &self.points {
            let (a, b) = if p.rho < r { (p, q) } else { (q, p) };
            let apart = b.rho - a.rho > policy::DENSITY_SLOPE_SEPARATION.value * r;
            if (a.curvature > 0. && b.curvature < 0.)
                || (a.curvature * b.curvature > 0.
                    && apart
                    && if a.curvature < 0. {
                        a.slope <= b.slope
                    } else {
                        a.slope >= b.slope
                    })
            {
                self.iso.subdivide |= self.iso.contradiction(a, b);
                broken = true;
                break;
            }
        }
        self.points.insert(i, q);
        (!broken).then_some(q)
    }
    fn toward(&self, p: Sample, past: f64) -> f64 {
        let f = p.gap(self.iso.target);
        let s = p.slope;
        let c = p.curvature;
        let d = self.iso.derivative(p);
        if self.iso.reduced(p).abs() <= self.iso.tol && d.is_finite() && d != 0. {
            return p.rho - self.iso.reduced(p) / d
                + (HALF * HALF * self.iso.tol / d.abs()).copysign(past);
        }
        let disc = s * s - 2. * f * c;
        if c > 0. && s > 0. && disc >= 0. {
            p.rho - 2. * f / (s + disc.sqrt())
        } else if f * c <= s * s {
            p.rho - 2. * f * s / (2. * s * s - f * c)
        } else {
            p.rho - f / s
        }
    }
    fn envelope(&self, dir: f64, l: f64, h: f64) -> (f64, f64) {
        let lines: Vec<_> = self
            .points
            .iter()
            .filter(|q| dir * q.curvature < 0.)
            .collect();
        let bound = |r: f64| {
            lines
                .iter()
                .map(|p| dir * (p.pressure + p.slope * (r - p.rho)))
                .fold(f64::INFINITY, f64::min)
        };
        let mut best = (bound(l), l);
        let mut inspect = |r| {
            let v = bound(r);
            if v > best.0 {
                best = (v, r)
            }
        };
        inspect(h);
        for (i, a) in lines.iter().enumerate() {
            for b in &lines[i + 1..] {
                let r = (b.pressure - a.pressure + a.slope * a.rho - b.slope * b.rho)
                    / (a.slope - b.slope);
                if r > l && r < h {
                    inspect(r)
                }
            }
        }
        (dir * best.0, best.1)
    }
    // None means the sampled curvature model broke. Some(None) rules out a
    // side by its tangent envelope and leaves the opposite search intact.
    fn side(&mut self, vapor: bool, start: f64, locate: bool) -> Option<Option<Crossing>> {
        let dir = if vapor { 1. } else { -1. };
        let target = self.iso.target;
        let upper = self.d.upper;
        let midpoint = |r: f64| HALF * (r + if vapor { 0. } else { upper });
        loop {
            let (mut inner, mut outer) = (None, None);
            for i in 0..self.points.len() {
                let p = self.points[if vapor { i } else { self.points.len() - 1 - i }];
                let on = dir * p.curvature < 0.;
                let excess = dir * p.gap(target);
                if excess >= 0. && (on || p.slope < 0.) {
                    inner = Some(p);
                    break;
                }
                if excess < 0. && on && p.slope > 0. {
                    outer = Some(p)
                }
            }
            let mut next = start;
            if let Some(a) = inner {
                let stable = a.slope > 0. && dir * a.curvature < 0.;
                let existence_only = !locate && (vapor || (outer.is_some() && stable));
                if a.slope > 0. && a.gap(target) == 0. || existence_only && vapor {
                    outer = Some(a)
                }
                if let Some(b) = outer {
                    let width = (a.rho - b.rho).abs();
                    let closed = |p: Sample| {
                        p.gap(target) == 0.
                            || (self.iso.reduced(p).abs() <= self.iso.tol
                                && self.iso.derivative(p) != 0.
                                && width * self.iso.derivative(p).abs() <= self.iso.tol)
                    };
                    if existence_only || closed(a) || closed(b) {
                        let extremum = a.gap(target)
                            - if a.slope > 0. {
                                a.slope * a.slope / (2. * a.curvature)
                            } else {
                                0.
                            };
                        if extremum.abs()
                            <= self.iso.tol * a.rho * self.iso.rt
                                + ROUND * (a.pressure.abs() + target)
                        {
                            return None;
                        }
                        return Some(Some(Crossing::new(a, b, target)));
                    }
                    let near = if a.gap(target).abs() < b.gap(target).abs() {
                        a
                    } else {
                        b
                    };
                    next = if near.slope > 0. {
                        self.toward(near, if near.rho == a.rho { -dir } else { dir })
                    } else {
                        0.
                    };
                    if !(a.rho.min(b.rho) < next && next < a.rho.max(b.rho)) {
                        next = (a.rho + b.rho) * HALF
                    }
                } else {
                    next = if a.slope > 0. && dir * a.curvature < 0. {
                        self.toward(a, -dir)
                    } else {
                        midpoint(a.rho)
                    }
                }
            } else if outer.is_some() || self.points.iter().any(|p| dir * p.rho <= dir * start) {
                let i = self.points.partition_point(|q| q.curvature < 0.);
                let end = if vapor {
                    self.points.get(i).map_or(self.d.upper, |q| q.rho)
                } else if i == 0 {
                    self.d.lower
                } else {
                    self.points[i - 1].rho
                };
                let (bound, r) = if vapor {
                    self.envelope(dir, self.d.lower, end)
                } else {
                    self.envelope(dir, end, self.d.upper)
                };
                if dir * (bound - target) < -self.iso.tol * r * self.iso.rt {
                    return Some(None);
                }
                if let Some(b) = outer {
                    next = if vapor && !locate {
                        b.rho - b.slope / b.curvature
                    } else if vapor {
                        self.toward(b, dir).min(r)
                    } else {
                        self.toward(b, dir).max(r)
                    };
                    if !(dir * b.rho < dir * next && dir * next < dir * end)
                        || self.points.iter().any(|p| p.rho == next)
                    {
                        next = (b.rho + end) * HALF
                    }
                } else {
                    next = if vapor {
                        HALF * HALF * self.points[0].rho
                    } else {
                        midpoint(self.points.last()?.rho)
                    }
                }
            }
            self.sample(next)?;
        }
    }
    fn roots(&mut self, req: DensityRequest, start: Option<f64>) -> Option<Vec<Crossing>> {
        let scale = self.d.upper
            / policy::DENSITY_UPPER_FRACTION.value
            / policy::CLOSE_PACKING_FRACTION.value;
        let seed = start.filter(|&v| !req.sibling && v > self.d.lower && v < self.d.upper);
        let locate_liquid = req.branch != Vapor || req.sibling;
        let locate_vapor = req.branch != Liquid || req.sibling;
        let ideal = self.iso.target / self.iso.rt;
        let mut l = self.side(
            false,
            seed.filter(|_| req.branch == Liquid)
                .unwrap_or(0.38 * scale),
            locate_liquid,
        )?;
        if !self.points.iter().any(|p| p.slope < 0.) {
            self.sample(0.133 * scale)?;
        }
        let vapor_start = ideal.min(0.037 * scale);
        let vapor_seed = if locate_vapor {
            seed.filter(|_| req.branch == Vapor && l.is_some())
                .unwrap_or(vapor_start)
        } else {
            (2. * ideal).min(0.037 * scale)
        };
        let mut v = self.side(true, vapor_seed, locate_vapor)?;
        if v.is_none() && l.is_some() && !locate_liquid {
            l = self.side(false, 0.38 * scale, true)?
        }
        if v.is_some() && l.is_none() {
            v = Structured {
                iso: self.iso,
                d: self.d,
                points: vec![],
            }
            .side(true, vapor_start, true)?;
        }
        if let (Some(a), Some(b)) = (v, l)
            && a.best.rho < b.best.rho
        {
            let q = self
                .points
                .iter()
                .min_by(|a, b| a.slope.total_cmp(&b.slope))?;
            if q.slope < 0. {
                self.iso.loops.negative_slope_density = Some(q.rho)
            }
            if self.iso.polar(a.lo.rho, b.hi.rho).is_ok() {
                return Some(vec![a, b]);
            }
        }
        if v.is_some() == l.is_some() {
            return None;
        }
        // Slope tangents can locate a negative sample, never certify its
        // absence. Require a grid witness before using a single side.
        while !self.points.iter().any(|q| q.slope < 0.) {
            let i = self.points.partition_point(|q| q.curvature < 0.);
            if i == 0 || i == self.points.len() {
                return None;
            }
            let (a, b) = (self.points[i - 1], self.points[i]);
            let r = (b.slope - a.slope + a.curvature * a.rho - b.curvature * b.rho)
                / (a.curvature - b.curvature);
            if a.slope + a.curvature * (r - a.rho) > 0. {
                return None;
            }
            self.sample(if a.rho < r && r < b.rho {
                r
            } else {
                mid(a.rho, b.rho)
            })?;
        }
        let i = self.points.iter().position(|q| q.slope < 0.)?;
        let lower = if i == 0 {
            self.d.lower
        } else {
            self.points[i - 1].rho
        };
        let grid = nodes(
            self.d.lower,
            self.d.upper,
            policy::DENSITY_BRACKET_INTERVALS.value as usize,
        );
        let mut first = grid.partition_point(|&r| r <= lower);
        let mut past = grid.partition_point(|&r| r <= self.points[i].rho);
        let mut slope = |r| match self.points.iter().find(|q| q.rho == r) {
            Some(q) => Some(q.slope),
            None => Some(self.sample(r)?.slope),
        };
        while first < past {
            let i = first + (past - first) / 2;
            if slope(grid[i])? >= 0. {
                first = i + 1
            } else {
                past = i
            }
        }
        let r = *grid.get(first)?;
        if slope(r)? >= 0. {
            return None;
        }
        self.iso.loops.negative_slope_density = Some(r);
        Some(vec![v.or(l)?])
    }
}

pub fn density_root(
    p: &Parameters,
    options: &SolverOptions,
    t: f64,
    target: f64,
    x: &[f64],
    request: DensityRequest,
    ws: &mut DensityWorkspace,
) -> Result<DensityRoot, DensityError> {
    solve((p, options, None), t, target, x, request, ws)
}

type Source<'a> = (&'a Parameters, &'a SolverOptions, Option<Weak<()>>);

pub(super) fn solve(
    source: Source<'_>,
    t: f64,
    target: f64,
    x: &[f64],
    request: DensityRequest,
    ws: &mut DensityWorkspace,
) -> Result<DensityRoot, DensityError> {
    crate::workspace::with_density_span(|| {
        density_root_inner(source, t, target, x, request, ws).inspect_err(|_| ws.discard_volume())
    })
}

fn density_root_inner(
    source: Source<'_>,
    t: f64,
    target: f64,
    x: &[f64],
    request: DensityRequest,
    ws: &mut DensityWorkspace,
) -> Result<DensityRoot, DensityError> {
    let p = source.0;
    let branch = request.branch;
    if let DensityStart::Anchor(v) = request.start
        && (!positive(v) || request.sibling || (!p.fixed.ideal_gas && branch == Unspecified))
    {
        return Err(Failure::Declaration(
            "density anchor requires positive density, explicit side and no sibling".into(),
            None,
        )
        .into());
    }
    if p.fixed.ideal_gas {
        validate(p, t, x)?;
        let rt = R * t;
        let rho = target / rt;
        if !positive(target) || !positive(rt) || !positive(rho) || !positive(rt * rho) {
            return Err(Failure::Domain("nonfinite ideal-gas density closure".into()).into());
        }
        if branch == Liquid {
            return Err(Failure::Declaration(
                "ideal-gas has only a vapor density root".into(),
                None,
            )
            .into());
        }
        let mut iso = Isotherm::bound(source, t, target, x, ws)?;
        let q = Sample {
            rho,
            pressure: rt * rho,
            slope: rt,
            ..Default::default()
        };
        let mut root = iso.selected(
            Candidate {
                cross: Crossing::new(q, q, target),
                interval: iso.domain.offered,
                loops: Default::default(),
                subdivide: false,
            },
            branch,
            Some(1),
            false,
        )?;
        if request.sibling {
            root.sibling = Some(Box::new(root.clone()))
        }
        return Ok(root);
    }
    let mut iso = Isotherm::bound(source, t, target, x, ws)?;
    let offered = iso.domain.offered;
    if !positive(offered.lower) || offered.lower >= offered.upper {
        return Err(Failure::Domain("density domain is empty".into()).into());
    }
    if let DensityStart::Anchor(r) = request.start {
        let c = iso.anchor(r, branch)?;
        return iso.selected(c, branch, None, request.replay_pressure);
    }
    if iso.domain.intervals.is_empty() && iso.domain.unresolved.is_none() {
        return Err(Failure::Domain(format!(
            "ion-pair Ebeling b outside [0,{}]: minimum b={}",
            policy::PAIRING_SERIES_MAX_B.value,
            iso.domain.minimum_b
        ))
        .into());
    }
    let start = match request.start {
        DensityStart::Trial(v) => Some(v),
        // Ancillary saturation densities belong to the phase-boundary initializer.
        _ => None,
    };
    let mut roots = vec![];
    for d in iso.domain.intervals.clone() {
        roots.extend(
            iso.enumerate(d, start, request)
                .map_err(|e| iso.enumeration_error(d, e))?,
        )
    }
    let n = roots.len();
    if let Some(gap) = &iso.domain.unresolved
        && (n == 0 || branch == Unspecified)
    {
        return Err(Failure::Convergence(Box::new(gap.clone())).into());
    }
    if n == 0 {
        return Err(iso.structure("no stable density root (count 0), check the units (K, Pa)"));
    }
    if n > 1 && branch == Unspecified {
        return Err(iso.structure(format!("density root is ambiguous (stable count {n})")));
    }
    let choose = |b| roots[if b == Vapor { 0 } else { n - 1 }];
    let mut root = iso.selected(choose(branch), branch, Some(n), request.replay_pressure)?;
    if request.sibling {
        let opposite = if branch == Vapor { Liquid } else { Vapor };
        let other = if n == 1 {
            root.clone()
        } else {
            iso.selected(choose(opposite), opposite, Some(n), request.replay_pressure)?
        };
        root.sibling = Some(Box::new(other));
        root.convergence.evaluations = iso.ws.evaluations;
    }
    Ok(root)
}
