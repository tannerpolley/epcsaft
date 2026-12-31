//! Locate extrema on solved sections in a single fixed projection.
use super::{arclength::*, *};
use crate::{declared::Section, math::FullPivLU};

#[derive(Debug, Clone)]
pub struct TurningPoint {
    pub coordinate: Coordinate,
    pub sides: [Record; 2],
    pub best: Record,
    pub derivative: f64,
    pub extremum: f64,
    pub last_change: f64,
    /// Empirical location error, including corrected sides and last refinement.
    pub location_error: f64,
    pub width: f64,
    pub second_derivative: f64,
    pub simple: bool,
}

fn determinant(t: &ArcTangent, b: &[f64]) -> Result<f64> {
    let mut a = t.jac.clone();
    a.extend(b);
    let n = b.len();
    // Positive column and row scaling preserve the sign and avoid
    // treating pressure units as numerical rank information.
    for j in 0..n {
        let scale = a[j..].iter().step_by(n).map(|x| x.abs()).fold(0., f64::max);
        if scale > 0. {
            for x in a[j..].iter_mut().step_by(n) {
                *x /= scale;
            }
        }
    }
    for row in a.chunks_exact_mut(n) {
        let scale = row.iter().map(|x| x.abs()).fold(0., f64::max);
        if scale > 0. {
            for x in row {
                *x /= scale;
            }
        }
    }
    let matrix = Matrix::new(n, n, a).map_err(refused)?;
    let lu = FullPivLU::factor(&matrix, lu_controls(&matrix)).map_err(refused)?;
    if lu.rank() != n {
        return Ok(0.);
    }
    let mut sign = 1.;
    for p in [lu.row_permutation(), lu.column_permutation()] {
        for (i, j) in p.iter().enumerate() {
            for k in &p[..i] {
                if k > j {
                    sign = -sign;
                }
            }
        }
    }
    for i in 0..n {
        sign *= lu.packed()[(i, i)].signum();
    }
    Ok(sign)
}

#[derive(Clone)]
struct Side {
    id: Record,
    t: ArcTangent,
    s: f64,
    x: f64,
    slope: f64,
}
fn hermite([a, b]: &[Side; 2]) -> f64 {
    let h = b.s - a.s;
    let d = b.x - a.x;
    let m = a.slope * h;
    let n = b.slope * h;
    let v = 3. * d - 2. * m - n;
    let w = m + n - 2. * d;
    let disc = (v * v - 3. * w * m).max(0.).sqrt();
    let u = if m == 0. {
        0.
    } else if n == 0. {
        1.
    } else {
        m / (disc.copysign(m) - v)
    };
    a.x + u * (m + u * (v + w * u))
}
/// Retrace a missed ordinary extremum or a refused determinant locator
/// on a resolved three-phase line from the near side.
#[derive(Debug)]
pub(crate) enum LocateError {
    Retry(DeclaredError),
    Terminal(DeclaredError),
}
impl From<DeclaredError> for LocateError {
    fn from(e: DeclaredError) -> Self {
        Self::Terminal(e)
    }
}
type LocateResult = std::result::Result<(), LocateError>;

impl Run<'_> {
    /// Withdraw the last section from the admitted prefix while retaining
    /// every reference to its corrected state in the evidence ledger.
    pub(crate) fn demote_last(&mut self) -> Record {
        let id = Record::Auxiliary(self.out.arc.auxiliary.len());
        self.out.arc.auxiliary.push(self.out.states.pop().unwrap());
        self.out.arc.tangents.pop();
        self.out.arc.distance.pop();
        self.out.path_values.pop();
        let from = Record::Accepted(self.out.states.len());
        let replace = |r: &mut Record| {
            if *r == from {
                *r = id;
            }
        };
        for entry in &mut self.out.arc.log {
            if let Some(r) = &mut entry.result {
                replace(r);
            }
        }
        if let Some(pair) = &mut self.out.arc.bracket {
            pair.iter_mut().for_each(replace);
        }
        for turn in &mut self.out.arc.turns {
            replace(&mut turn.best);
            turn.sides.iter_mut().for_each(replace);
        }
        id
    }

    /// Callers that cannot retry must still stop at the original failure.
    pub(crate) fn events(&mut self) -> Result<()> {
        self.try_events().map_err(|e| match e {
            LocateError::Retry(e) | LocateError::Terminal(e) => e,
        })
    }

    pub(crate) fn try_events(&mut self) -> LocateResult {
        let k = self.out.states.len() - 1;
        let left = &self.out.arc.tangents[k - 1];
        let right = &self.out.arc.tangents[k];
        let b = border(left);
        let c = &self.out.states[k].compiled;
        let axes: Vec<_> = c
            .layout()
            .columns()
            .iter()
            .enumerate()
            .filter_map(|(i, &col)| {
                (self.o.bounds(c, col).is_some()
                    && left.direction[i] * right.direction[i] < 0.
                    && left.direction[i].abs() > left.uncertainty[i]
                    && right.direction[i].abs() > right.uncertainty[i])
                    .then_some(i)
            })
            .collect();
        let warning = determinant(left, &b)? * determinant(right, &b)? < 0.;
        self.out.arc.log.last_mut().unwrap().factorizations += 2;
        if warning {
            let outcome = self.locate(k, None, &b);
            // The far side of a suspected branch point is evidence only.
            // Never return a prefix implying an implicit branch choice.
            self.demote_last();
            self.out.arc.unlocated = self.out.arc.branch_point.is_none();
            return outcome;
        }
        let turns = self.out.arc.turns.len();
        for j in axes {
            if let Err(e) = self.locate(k, Some(j), &b) {
                if matches!(e, LocateError::Retry(_)) {
                    // All turns on this provisional step will be checked again.
                    self.out.arc.turns.truncate(turns);
                    self.demote_last();
                }
                return Err(e);
            }
        }
        Ok(())
    }

    fn locate(&mut self, k: usize, axis: Option<usize>, b: &[f64]) -> LocateResult {
        let j = axis.unwrap_or(0);
        let origin = point(&self.out.states[k - 1]).point.clone();
        let side = |id, t: ArcTangent, at: &PhasePoint| Side {
            id,
            s: project(&at.point, &origin, b),
            x: at.point[j],
            slope: t.direction[j] / dot(b, &t.direction),
            t,
        };
        let mut sides = [k - 1, k].map(|i| {
            side(
                Record::Accepted(i),
                self.out.arc.tangents[i].clone(),
                point(&self.out.states[i]),
            )
        });
        self.out.arc.bracket = Some(sides.each_ref().map(|v| v.id));
        let mut best = if sides[0].slope.abs() < sides[1].slope.abs() {
            sides[0].clone()
        } else {
            sides[1].clone()
        };
        let mut value = hermite(&sides);
        let mut change = f64::INFINITY;
        for _ in 0..self.o.max_refinements {
            self.check()?;
            let h = (sides[1].s - sides[0].s) / 2.;
            let a = &sides[0];
            let r = self.out.result(a.id);
            let at = point(r);
            let start = projected(at, &a.t, h / dot(b, &a.t.direction));
            let cell = r.compiled.with_section(Section {
                normal: b.to_vec(),
                origin: start.coordinates.clone(),
            })?;
            let q = a.s + h;
            let next = self.correct(&cell, &start, Operation::Locate, q);
            if !next.as_ref().is_ok_and(admitted) {
                let limit = next
                    .as_ref()
                    .ok()
                    .and_then(|r| r.attempts.last())
                    .map_or(WorkLimit::None, |a| a.limit);
                let stop = self.reject(q, next)?;
                let failure = self.out.failure.clone().unwrap_or_else(|| refused(stop));
                if matches!(failure, DeclaredError::Budget(_))
                    && !matches!(limit, WorkLimit::None | WorkLimit::AttemptIterations)
                {
                    self.out.arc.exhausted = Some(ArcLimit::Driver(limit));
                }
                let options = &self.o.options;
                let reversal_ends = axis.is_none()
                    && (options.max_retries_per_step == 0
                        || !three_phase_resolved(
                            &self.out.states[k - 1],
                            options.envelope_straddle,
                        )?);
                if reversal_ends
                    || self.w.exhausted()
                    || (limit != WorkLimit::AttemptIterations
                        && matches!(failure, DeclaredError::Budget(_)))
                    || matches!(
                        stop,
                        Stop::SingularJacobian | Stop::PhaseDisappeared | Stop::SpeciesConstraint
                    )
                {
                    return Err(failure.into());
                }
                return Err(LocateError::Retry(failure));
            }
            let r = next?;
            let id = Record::Auxiliary(self.out.arc.auxiliary.len());
            self.out.arc.auxiliary.push(r.clone());
            self.out.arc.log.last_mut().unwrap().result = Some(id);
            let tangent = self.tangent(&r, Some(&a.t))?;
            self.out.arc.log.last_mut().unwrap().result = Some(id);
            let trial = side(id, tangent, point(&r));
            if let Err(e) = require(
                trial.s > a.s
                    && trial.s < sides[1].s
                    && dot(b, &trial.t.direction) > 0.
                    && !swapped(point(self.out.result(a.id)), point(&r)),
                "lost locator projection",
            ) {
                return Err(if axis.is_some() && !self.w.exhausted() {
                    LocateError::Retry(e)
                } else {
                    LocateError::Terminal(e)
                });
            }
            if trial.slope.abs() < best.slope.abs() {
                best = trial.clone();
            }
            let same = if axis.is_some() {
                trial.slope.signum() == a.slope.signum()
            } else {
                self.out.arc.log.last_mut().unwrap().factorizations += 2;
                determinant(&trial.t, b)? * determinant(&a.t, b)? > 0.
            };
            sides[usize::from(!same)] = trial;
            self.out.arc.bracket = Some(sides.each_ref().map(|v| v.id));
            let next = hermite(&sides);
            change = (next - value).abs();
            value = next;
            let width = sides[1].s - sides[0].s;
            if axis.is_some() && (width <= self.o.resolution || best.slope == 0.) {
                break;
            }
            if axis.is_none() && width <= self.o.resolution {
                break;
            }
        }
        let width = sides[1].s - sides[0].s;
        if width > self.o.resolution && (axis.is_none() || best.slope != 0.) {
            self.out.arc.exhausted = Some(ArcLimit::Refinements);
            return Err(DeclaredError::Budget(None).into());
        }
        if axis.is_none() {
            return Err(refused("unlocated determinant reversal").into());
        }
        let before = self.w.budget_spent();
        self.charge(true)?;
        let seed = point(self.out.result(best.id)).point.clone();
        let log = self.log(Operation::Curvature, best.s, seed, before);
        log.result = Some(best.id);
        let r = self.out.result(best.id);
        let at = point(r);
        let c = &r.compiled;
        let coordinate = c.layout().columns()[j];
        let n = at.point.len();
        let projection = dot(b, &best.t.direction);
        let slope = best.t.direction.iter().map(|x| x / projection).collect();
        let s = rows::evaluate_row_series(
            c,
            at,
            &[at.point.clone(), slope, vec![0.; n]],
            &vec![0.; rows::control_width(c)],
        )?;
        if let Some((_, e)) = s.unavailable {
            return Err(e.into());
        }
        let mut rhs: Vec<_> = s.rows[2].iter().map(|v| -2. * v).collect();
        rhs.remove(c.layout().section_row().unwrap());
        rhs.push(0.);
        let mut matrix = best.t.jac.clone();
        matrix.extend(b);
        let factor = self.jacobian(factor_linear(matrix, n))?;
        let derivative = self.jacobian(factor.solve(&rhs).map_err(refused))?;
        let info = factor.diagnostics();
        let magnitude = derivative
            .value
            .iter()
            .zip(&info.column)
            .map(|(v, s)| (v / s).abs())
            .fold(0., f64::max);
        let second = derivative.value[j];
        let band = 2.
            * info.condition.unwrap()
            * magnitude
            * info.column[j]
            * derivative.diagnostics.backward_error.max(f64::EPSILON);
        let location_error = sides
            .iter()
            .map(|v| {
                (v.x - value).abs()
                    + self
                        .out
                        .result(v.id)
                        .correction
                        .get(j)
                        .map_or(0., |d| d.abs())
            })
            .fold(change, f64::max);
        let log = self.out.arc.log.last_mut().unwrap();
        log.condition = info.condition;
        log.rank = Some(info.rank);
        log.result = Some(best.id);
        log.factorizations = 1;
        self.out.arc.turns.push(TurningPoint {
            coordinate,
            sides: sides.each_ref().map(|v| v.id),
            best: best.id,
            derivative: best.slope,
            extremum: value,
            last_change: change,
            location_error,
            width,
            second_derivative: second,
            simple: second.abs() > band && second.signum() == sides[1].slope.signum(),
        });
        self.out.arc.bracket = None;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{boundary::boundary_start, declared::*, nlp::PounceBackend};
    use AmountKind::{Free, Pinned};
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_props::HelmholtzModel;
    #[allow(dead_code)]
    mod fixture {
        include!("../../tests/common/gibbs.rs");
    }

    fn bubble_step() -> (ArclengthRequest, ContinuationResult) {
        let m = fixture::model(&[0, 0]);
        let mut inputs = fixture::inputs(&m, vec![0.5, 0.5]);
        inputs.specification.temperature = Intensive::Free(Some(120.));
        inputs.specification.pressure = Intensive::Fixed(1e5);
        let physical = fixture::compile(&m, fixture::vle(2, Pinned(0.)), inputs);
        let c = release_intensive(&physical, Coordinate::Pressure).unwrap();
        let seed = boundary_start(&physical).unwrap();
        let start = path_start(&c, &physical, &seed.coordinates).unwrap();
        let o = ArclengthRequest {
            options: ContinuationOptions {
                initial_step: 0.05,
                minimum_step: 1e-6,
                max_steps: 1,
                max_retries_per_step: 10,
                envelope_max_log_step: 0.05,
                envelope_straddle: 0.01,
            },
            maximum_step: 0.05,
            resolution: 1e-6,
            max_refinements: 1,
            initial_axis: Coordinate::Pressure,
            sign: 1.,
            temperature: [80., 400.],
            pressure: [1e4, 1e7],
            target: None,
            straddle: false,
        };
        let mut out = trace_arclength(
            &mut PounceBackend,
            &c,
            &start,
            &o,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert_eq!(out.states.len(), 2);
        out.arc.exhausted = None;
        (o, out)
    }

    #[test]
    fn corrector_error_without_a_state_is_not_a_domain_exit() {
        let mut out = ContinuationResult::default();
        let error = refused(crate::math::MathError::IterationLimit);
        assert_eq!(out.reject(0.01, Err(error.clone())).unwrap(), Stop::Stalled);
        assert_eq!(out.failure, Some(error));
        assert!(out.rejected.is_empty());
    }

    #[test]
    fn singular_border_stops_at_the_failed_tangent() {
        let (o, out) = bubble_step();
        let mut run = Run {
            b: &mut PounceBackend,
            w: &mut DriverLimits::default(),
            o: &o,
            out,
        };
        let mut old = run.out.arc.tangents[0].clone();
        old.direction.fill(0.);
        let state = run.out.states[1].clone();
        let err = run.tangent(&state, Some(&old)).unwrap_err();
        assert_eq!(run.failure_stop(&err), Stop::SingularJacobian);
        assert_eq!(run.out.arc.kernel.len(), 1);
        assert_eq!(
            run.out.arc.log.last().unwrap().rank,
            Some(old.direction.len() - 1)
        );
    }

    #[test]
    fn lost_axis_projection_can_retry() {
        let (o, out) = bubble_step();
        let mut run = Run {
            b: &mut PounceBackend,
            w: &mut DriverLimits::default(),
            o: &o,
            out,
        };
        // Reversing the fixed border leaves the midpoint section unchanged
        // but loses the forward ordering required for bisection.
        let b = border(&run.out.arc.tangents[0])
            .into_iter()
            .map(|v| -v)
            .collect::<Vec<_>>();
        let axis = run.out.states[0]
            .compiled
            .layout()
            .column(Coordinate::Pressure);
        assert!(
            matches!(run.locate(1, axis, &b), Err(LocateError::Retry(DeclaredError::InvalidInput(s))) if s == "lost locator projection")
        );
        assert_eq!(run.out.arc.exhausted, None);
    }

    #[test]
    fn unresolved_crossing_demotes_far_side() {
        let (o, out) = bubble_step();
        let mut run = Run {
            b: &mut PounceBackend,
            w: &mut DriverLimits::default(),
            o: &o,
            out,
        };
        // On the solved branch replace F0 by g(s) F0, with g=1 through
        // the midpoint and g=-1 at the far end. At g=0 the first row
        // vanishes, as in yz=0. One bisection cannot reach that crossing.
        let right = &mut run.out.arc.tangents[1];
        let n = right.direction.len();
        let mut crossing = right.jac.clone();
        crossing[..n].fill(0.);
        assert_eq!(kernel(&crossing, n).unwrap().len(), 2);
        for x in &mut right.jac[..n] {
            *x = -*x;
        }
        let err = run.events().unwrap_err();
        assert!(matches!(err, DeclaredError::Budget(_)));
        assert_eq!(run.failure_stop(&err), Stop::BudgetExhausted);
        let out = run.out;
        assert_eq!(out.arc.exhausted, Some(ArcLimit::Refinements));
        assert!(out.arc.unlocated);
        assert!(out.arc.turns.is_empty() && out.arc.branch_point.is_none());
        assert_eq!(out.states.len(), 1);
        assert_eq!(out.arc.tangents.len(), 1);
        assert_eq!(out.arc.distance.len(), 1);
        assert_eq!(out.path_values.len(), 1);
        assert_eq!(out.arc.auxiliary.len(), 2);
        assert_eq!(
            out.arc.bracket,
            Some([Record::Auxiliary(0), Record::Auxiliary(1)])
        );
        assert!(out.arc.log.iter().any(|a| a.operation == Operation::Locate && a.result == Some(Record::Auxiliary(0))));
        assert!(
            out.arc
                .log
                .iter()
                .any(|a| a.operation == Operation::Step && a.result == Some(Record::Auxiliary(1)))
        );
        assert!(
            out.arc
                .log
                .iter()
                .all(|a| a.result != Some(Record::Accepted(1)))
        );
    }

    /// Refuse every corrector. Without an endpoint there is no polish, so
    /// the refusal does not depend on rounding.
    struct Refuse(Status);
    impl NlpBackend for Refuse {
        fn solve(
            &mut self,
            _: std::rc::Rc<std::cell::RefCell<dyn crate::nlp::NlpProblem>>,
            _: &crate::nlp::Start,
            _: &crate::nlp::Options,
        ) -> std::result::Result<crate::nlp::SolveOutcome, crate::nlp::DriverDefect> {
            Ok(crate::nlp::SolveOutcome {
                status: self.0,
                stop: None,
                evidence: Default::default(),
            })
        }
    }

    /// One short step on the methane/n-pentane L1-V-L2 line, 0.09 K below
    /// its critical endpoint. The liquids stay separated by about 0.05.
    fn three_phase_step() -> (ArclengthRequest, ContinuationResult) {
        use crate::{
            DiagramSeed, FixedSection, LineOptions, PhaseSeed, SegmentResult, three_phase_line,
        };
        let mut p = fixture::model(&[0, 0]).parameters().clone();
        p.segment_count[1] = 2.6896;
        p.sigma_constant[1] = 3.7729;
        p.dispersion_energy_over_k[1] = 231.2;
        let m = HelmholtzModel::new(p, vec![]).unwrap();
        let phase = |kind, composition: [f64; 2], density| PhaseSeed {
            kind,
            composition: composition.to_vec(),
            density,
        };
        let seed = DiagramSeed {
            temperature: 115.91769360920082,
            pressure: 128784.35001214467,
            phases: vec![
                phase(
                    Liquid,
                    [0.7189461580279467, 0.2810538419720534],
                    18819.527805328747,
                ),
                phase(
                    Vapor,
                    [0.9999999995904554, 4.095446223910744e-10],
                    138.9809040561705,
                ),
                phase(
                    Liquid,
                    [0.6668389090356602, 0.3331610909643397],
                    17876.31875345229,
                ),
            ],
        };
        let (base, _) = bubble_step();
        let o = ArclengthRequest {
            options: ContinuationOptions {
                initial_step: 0.005,
                ..base.options
            },
            maximum_step: 0.005,
            initial_axis: Coordinate::Temperature,
            temperature: [100., 1000.],
            pressure: [1., 2e8],
            ..base
        };
        let mut line = SegmentResult::default();
        three_phase_line(
            &mut PounceBackend,
            &m,
            &seed,
            FixedSection::Neither,
            &LineOptions {
                arc: o.clone(),
                floor: 1e-5,
                monitor: None,
            },
            &mut DriverLimits::default(),
            &mut line,
        )
        .unwrap();
        let mut out = line.path;
        assert_eq!(out.states.len(), 2);
        assert!(out.rejected.is_empty() && out.arc.auxiliary.is_empty());
        out.arc.exhausted = None;
        (o, out)
    }

    #[test]
    fn refused_reversal_retries_only_on_a_resolved_three_phase_line() {
        for (status, limit) in [
            (Status::RestorationFailed, WorkLimit::None),
            (
                Status::MaximumIterationsExceeded,
                WorkLimit::AttemptIterations,
            ),
        ] {
            for (name, three_phases, retries, straddle, halves) in [
                ("resolved three-phase line", true, 10, 0.01, true),
                ("no retry allowed", true, 0, 0.01, false),
                ("pair within the straddle", true, 10, 0.1, false),
                ("two phases", false, 10, 0.01, false),
            ] {
                let (mut o, mut out) = if three_phases {
                    three_phase_step()
                } else {
                    bubble_step()
                };
                o.options.max_retries_per_step = retries;
                o.options.envelope_straddle = straddle;
                // Reverse the determinant as in `unresolved_crossing_demotes_far_side`.
                let right = &mut out.arc.tangents[1];
                let n = right.direction.len();
                for x in &mut right.jac[..n] {
                    *x = -*x;
                }
                let mut run = Run {
                    b: &mut Refuse(status),
                    w: &mut DriverLimits::default(),
                    o: &o,
                    out,
                };
                let result = run.try_events();
                let out = run.out;
                let case = format!("{name}, {status:?}: {result:?}");
                assert!(result.is_err(), "{case}");
                assert_eq!(
                    matches!(result, Err(LocateError::Retry(_))),
                    halves,
                    "{case}"
                );
                // The corrector was refused once, by the backend.
                assert_eq!(out.rejected.len(), 1, "{case}");
                assert_eq!(out.rejected[0].attempts.len(), 1, "{case}");
                assert_eq!(out.rejected[0].attempts[0].limit, limit, "{case}");
                let log = out.arc.log.last().unwrap();
                assert_eq!(
                    (log.operation, log.result, log.status),
                    (Operation::Locate, Some(Record::Rejected(0)), Some(status)),
                    "{case}"
                );
                // The far state is evidence only, whatever the outcome.
                assert_eq!(
                    [
                        out.states.len(),
                        out.path_values.len(),
                        out.arc.tangents.len(),
                        out.arc.distance.len(),
                        out.arc.auxiliary.len(),
                    ],
                    [1; 5],
                    "{case}"
                );
                assert_eq!(
                    out.arc.bracket,
                    Some([Record::Accepted(0), Record::Auxiliary(0)]),
                    "{case}"
                );
                assert!(out.arc.unlocated, "{case}");
                assert!(out.arc.branch_point.is_none(), "{case}");
                assert!(out.arc.exhausted.is_none(), "{case}");
            }
        }
    }

    #[test]
    fn only_a_granted_retry_clears_an_unlocated_reversal() {
        for (retry, h, stop, exhausted) in [
            (0, 0.05, None, None),
            (
                10,
                0.05,
                Some(Stop::BudgetExhausted),
                Some(ArcLimit::Retries),
            ),
            (0, 1.5e-6, Some(Stop::StepTooSmall), None),
        ] {
            let (o, mut out) = bubble_step();
            let bracket = Some([Record::Accepted(0), Record::Auxiliary(0)]);
            out.arc.bracket = bracket;
            out.arc.unlocated = true;
            let before = out.retries;
            let mut run = Run {
                b: &mut PounceBackend,
                w: &mut DriverLimits::default(),
                o: &o,
                out,
            };
            let mut step = h;
            assert_eq!(run.retry(retry, h, &mut step), stop);
            let granted = stop.is_none();
            assert_eq!(run.out.arc.unlocated, !granted, "{stop:?}");
            assert_eq!(run.out.arc.bracket, bracket.filter(|_| !granted));
            assert_eq!(run.out.retries, before + usize::from(granted));
            assert_eq!(run.out.arc.exhausted, exhausted);
            if granted {
                assert_eq!(step, h / 2.);
            }
        }
    }

    #[test]
    fn crossing_has_two_directions_even_after_column_scaling() {
        // F=(x, yz), evaluated at the intersection of the y and z axes.
        let crossing = [1e6, 0., 0., 0., 0., 0.];
        let basis = kernel(&crossing, 3).unwrap();
        assert_eq!(basis.len(), 2);
        assert!(basis.iter().all(|t| t[0] == 0.));
        let regular = [1e6, 0., 0., 0., 0., 1e-6];
        let v = kernel(&regular, 3).unwrap();
        assert_eq!(v.len(), 1);
        assert_eq!(v[0][1].abs(), 1.);
    }
}
