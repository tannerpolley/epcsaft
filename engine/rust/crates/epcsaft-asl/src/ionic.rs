#![forbid(unsafe_code)]
//! Infinite dilution on a common ion-free liquid background.
use crate::{Request, Row, packed};
use epcsaft_props::{
    HelmholtzModel,
    actions::{PressureActionDirection as Axis, PropertyObservable::LogFugacityCoefficient},
    density::DensityBranch,
    reference::{MixingStatus, ReferenceState},
    surface::asl_record::IonicReferenceAslRecord,
};

pub(crate) struct Ionic {
    model: HelmholtzModel,
    solvent: Vec<f64>,
    ions: [usize; 2],
    center: Option<Center>,
}

struct Center {
    state: ReferenceState,
    // T, P, TT, TP, PP. A single pressure action supplies both ions.
    columns: [Option<[Option<f64>; 2]>; 5],
}

impl Ionic {
    pub fn prepare(record: &str) -> Result<Self, String> {
        let r = IonicReferenceAslRecord::decode(record)?;
        let model = r.model.build_model().map_err(|e| e.to_string())?;
        let f = &model.parameters().fixed;
        r.validate(&f.charge_number, &f.molar_mass_kg_per_mol)?;
        Ok(Self {
            model,
            solvent: r.solvent_fractions,
            ions: r.ions,
            center: None,
        })
    }
    pub fn evaluate(&mut self, request: &Request<'_>) -> Result<Row, String> {
        let (t, p) = (request.q[0], request.q[1]);
        if self
            .center
            .as_ref()
            .is_none_or(|c| c.state.temperature != t || c.state.pressure != p)
        {
            let point = self
                .model
                .close_reference(t, p, &self.solvent, DensityBranch::Liquid)
                .map_err(|e| e.to_string())?;
            if point.status != MixingStatus::Available {
                return Err(point.cause);
            }
            self.center = Some(Center {
                state: point.state.ok_or("missing reference center")?,
                columns: [None; 5],
            });
        }
        let center = self.center.as_mut().unwrap();
        let ion = request.selector;
        let mut row = Row {
            value: center.state.log_phi[self.ions[ion]].ok_or("ionic reference unavailable")?,
            ..Default::default()
        };
        row.allocate(2, request.order);
        let axis = |i| Axis {
            temperature: if i == 0 { 1. } else { 0. },
            pressure: if i == 1 { 1. } else { 0. },
            composition: vec![0.; self.solvent.len()],
            ..Default::default()
        };
        let mut column = |index: usize, axes: &[Axis]| -> Result<f64, String> {
            if center.columns[index].is_none() {
                let batch = self
                    .model
                    .pressure_actions_at_root(
                        t,
                        p,
                        &self.solvent,
                        &[LogFugacityCoefficient],
                        axes,
                        &center.state.root,
                    )
                    .map_err(|e| e.to_string())?;
                center.columns[index] = Some(self.ions.map(|i| batch.results[i].action));
            }
            center.columns[index].unwrap()[ion]
                .ok_or_else(|| "ionic reference derivative unavailable".into())
        };
        if request.order > 0 {
            for j in 0..2 {
                if !request.live[j] {
                    continue;
                }
                row.gradient[j] = column(j, &[axis(j)])?;
                if request.order == 2 {
                    for i in 0..=j {
                        if request.live[i] {
                            let k = packed(i, j);
                            row.hessian[k] = column(2 + k, &[axis(i), axis(j)])?;
                        }
                    }
                }
            }
        }
        Ok(row)
    }
}
