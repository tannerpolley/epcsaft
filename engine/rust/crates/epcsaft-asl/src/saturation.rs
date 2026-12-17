#![forbid(unsafe_code)]
use crate::{Centers, Request, Row, packed, pressure::Property};
use epcsaft_eq::{
    nlp::PounceBackend,
    pure_saturation::{PureSaturation, pure_saturation_pressure, pure_saturation_temperature},
};
use epcsaft_props::HelmholtzModel;

pub(crate) struct Saturation {
    model: HelmholtzModel,
    states: Centers<PureSaturation>,
}
impl Saturation {
    pub fn prepare(record: &str) -> Result<Self, String> {
        Ok(Self {
            model: Property::prepare(record)?.model,
            states: Centers(Default::default()),
        })
    }
    pub fn evaluate(&mut self, r: &Request<'_>) -> Result<Row, String> {
        let q = r.q;
        if q.len() != 1 + self.model.active_parameters().len() {
            return Err("argument count differs".into());
        }
        let inverse = r.selector == 2;
        let state = self.states.select(inverse, q, |_| {
            let model = self
                .model
                .with_active_values(&q[1..])
                .map_err(|e| e.to_string())?;
            let solve = if inverse {
                pure_saturation_temperature
            } else {
                pure_saturation_pressure
            };
            solve(&mut PounceBackend, &model, q[0], &mut Default::default())
                .map_err(|e| format!("epcsaft_pure_saturation:central_solve_unavailable:{e:?}"))
        })?;
        if r.selector == 1 {
            if r.order == 2 && r.live.contains(&true) {
                return Err("epcsaft_pure_saturation:unavailable_derivative:third order required for slope Hessian".into());
            }
            return Ok(Row {
                value: state.gradient[0],
                gradient: (0..q.len()).map(|i| state.hessian[packed(0, i)]).collect(),
                ..Default::default()
            });
        }
        Ok(Row {
            value: if inverse {
                state.temperature
            } else {
                state.pressure
            },
            gradient: state.gradient.clone(),
            hessian: if r.order == 2 {
                state.hessian.clone()
            } else {
                vec![]
            },
            failure: None,
        })
    }
}
