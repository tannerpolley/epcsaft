//! One stationary trial per record and pressure point, shared by every selector and mask.
use crate::{Centers, Request, Row, pressure::Composition};
use epcsaft_core::identity::bitwise_equal;
use epcsaft_eq::{
    problem::PhaseKind,
    stability::margin::{
        MarginAction, MarginError, MarginFirst, MarginPhase, MarginRefusal, PhaseMargin,
    },
};
use epcsaft_props::{HelmholtzModel, surface::asl_record::PhaseMarginAslRecord};
use std::collections::VecDeque;

pub(crate) struct Margin {
    model: HelmholtzModel,
    record: PhaseMarginAslRecord,
    points: Centers<Result<Point, MarginError>>,
    #[cfg(test)]
    evaluations: usize,
}

struct Point {
    model: HelmholtzModel,
    composition: Composition,
    margin: Result<PhaseMargin, MarginError>,
    states: VecDeque<State>,
}

struct State {
    live: Vec<bool>,
    rows: Vec<Row>,
    first: Vec<MarginFirst>,
    order: usize,
}

fn invalid(cause: impl Into<String>) -> MarginError {
    MarginError::new(MarginRefusal::InvalidInput, MarginPhase::None, cause)
}

impl Margin {
    pub fn prepare(raw: &str, selector: usize) -> Result<Self, String> {
        let record = PhaseMarginAslRecord::decode(raw).map_err(|e| invalid(e).message(selector))?;
        let model = record
            .model
            .build_model()
            .map_err(|e| invalid(e.to_string()).message(selector))?;
        PhaseMargin::trial_seed(&model, &record.support, &record.composition)
            .map_err(|e| e.message(selector))?;
        Ok(Self {
            model,
            record,
            points: Centers(VecDeque::new()),
            #[cfg(test)]
            evaluations: 0,
        })
    }

    pub fn evaluate(&mut self, r: &Request<'_>) -> Result<Row, String> {
        // Insert the result, including a refused trial, before reading any selector.
        let point = self.points.select(false, r.q, |_| {
            Ok(Point::new(
                &self.model,
                &self.record,
                r.q,
                #[cfg(test)]
                &mut self.evaluations,
            ))
        })?;
        point.as_mut().map_err(|e| e.message(r.selector))?.read(r)
    }
}

impl Point {
    fn new(
        base: &HelmholtzModel,
        record: &PhaseMarginAslRecord,
        q: &[f64],
        #[cfg(test)] evaluations: &mut usize,
    ) -> Result<Self, MarginError> {
        let end = 2 + base.parameters().component_count();
        if q.len() != end + base.active_parameters().len() {
            return Err(invalid("argument count differs"));
        }
        let w = &q[2..end];
        let sum = w.iter().sum::<f64>();
        if w.iter().any(|&v| v < 0.) || !sum.is_finite() || sum <= 0. {
            return Err(invalid(
                "expected nonnegative weights with positive finite sum",
            ));
        }
        let theta = &q[end..];
        let model = if bitwise_equal(&base.active_parameter_values(), theta) {
            base.clone()
        } else {
            base.with_active_values(theta)
                .map_err(|e| invalid(e.to_string()))?
        };
        let composition = Composition::new(&model, w)
            .map_err(|e| MarginError::new(MarginRefusal::InvalidInput, MarginPhase::Parent, e))?;
        let kinds = [PhaseKind::Liquid, PhaseKind::Vapor];
        #[cfg(test)]
        {
            *evaluations += 1;
        }
        let margin = PhaseMargin::evaluate(
            &model,
            q[0],
            q[1],
            &composition.x,
            kinds[record.parent],
            kinds[record.trial],
            &record.support,
            &record.composition,
        );
        Ok(Self {
            model,
            composition,
            margin,
            states: VecDeque::new(),
        })
    }

    fn read(&mut self, r: &Request<'_>) -> Result<Row, String> {
        let margin = self.margin.as_ref().map_err(|e| e.message(r.selector))?;
        let value = margin
            .value(r.selector)
            .map_err(|e| e.message(r.selector))?;
        if r.order == 0 {
            return Ok(Row {
                value,
                ..Default::default()
            });
        }
        if let Some(i) = self.states.iter().position(|s| s.live == r.live) {
            self.states.make_contiguous()[..=i].rotate_right(1);
        } else {
            let rows = std::iter::once(margin.tau())
                .chain(margin.composition().iter().copied())
                .map(|value| Row {
                    value,
                    ..Default::default()
                })
                .collect();
            self.states.push_front(State {
                live: r.live.to_vec(),
                rows,
                first: vec![],
                order: 0,
            });
            self.states.truncate(8);
        }
        let state = self.states.front_mut().unwrap();
        if state.order < r.order {
            let axes = self.composition.axes(&self.model, r);
            for row in &mut state.rows {
                row.allocate(r.q.len(), r.order);
            }
            let mut store = |i, j, action: &MarginAction| {
                let values = std::iter::once(action.tau).chain(action.composition.iter().copied());
                for (row, v) in state.rows.iter_mut().zip(values) {
                    self.composition.store(row, i, j, v);
                }
            };
            if state.order == 0 {
                for (&i, axis) in axes.index.iter().zip(&axes.directions) {
                    match margin.first(axis) {
                        Ok(first) => {
                            store(i, None, first.action());
                            state.first.push(first);
                        }
                        Err(e) => return state.refuse(1, e, r),
                    }
                }
                state.order = 1;
            }
            if r.order == 2 {
                for (b, &j) in axes.index.iter().enumerate() {
                    for (a, &i) in axes.index[..=b].iter().enumerate() {
                        match margin.second(&state.first[a], &state.first[b]) {
                            Ok(action) => store(i, Some(j), &action),
                            Err(e) => return state.refuse(2, e, r),
                        }
                    }
                }
                state.order = 2;
            }
        }
        state.rows[r.selector].read(r.order)
    }
}

impl State {
    fn refuse(&mut self, degree: usize, e: MarginError, r: &Request<'_>) -> Result<Row, String> {
        for (i, row) in self.rows.iter_mut().enumerate() {
            row.fail(degree, e.message(i));
        }
        self.order = 2;
        self.rows[r.selector].read(r.order)
    }
}

#[test]
fn one_trial_across_masks_orders_and_selectors_even_on_refusal() {
    use epcsaft_props::surface::asl_record::PropertyAslRecord;
    let model = PropertyAslRecord::decode(include_str!(
        "../../../../tests/fixtures/asl/property.v5.txt"
    ))
    .unwrap()
    .model;
    let record = PhaseMarginAslRecord {
        model,
        parent: 0,
        trial: 0,
        support: vec![0],
        composition: vec![1.],
    }
    .encode()
    .unwrap();
    let mut context = Margin::prepare(&record, 0).unwrap();
    // The restricted liquid differs from brine, but coincides with pure water.
    for (count, q) in [
        (1, [298.15, 1e5, 0.96, 0.02, 0.02]),
        (2, [298.15, 1e5, 1., 0., 0.]),
    ] {
        for live in [[true; 5], [true, false, false, false, false]] {
            for order in 0..=2 {
                for selector in 0..=3 {
                    let result = context.evaluate(&Request {
                        record: &record,
                        q: &q,
                        live: &live,
                        selector,
                        phase: 0,
                        order,
                        gradient: order > 0,
                    });
                    if count == 2 || selector > 1 {
                        let status = if count == 2 {
                            "returned_to_parent"
                        } else {
                            "inactive_support"
                        };
                        assert!(result.err().unwrap().starts_with(&format!(
                            "epcsaft_phase_margin:{status}:{selector}:trial: "
                        )));
                    } else {
                        assert!(result.unwrap().value.is_finite());
                    }
                }
            }
        }
        assert_eq!(context.evaluations, count);
    }
}
