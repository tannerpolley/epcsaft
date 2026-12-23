use super::{HelmholtzModel, model};

pub(super) fn thermal() -> HelmholtzModel {
    use epcsaft_props::{
        ThermochemistryRecord,
        ideal::{Anchor, Correlation, Form, Interval},
    };
    let interval = Interval {
        lower: 100.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![40., 0.],
                Anchor {
                    t: 300.,
                    h: 1000.,
                    s: 40.,
                },
            ),
        },
    };
    HelmholtzModel::with_options(
        model(&[0, 0]).parameters().clone(),
        vec![],
        Some(ThermochemistryRecord {
            standard_pressure: 1e5,
            component_intervals: vec![vec![interval]; 2],
            formation_references: vec![],
        }),
        Default::default(),
    )
    .unwrap()
}
