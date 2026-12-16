//! Residual forms, check metrics, and scalar residual evaluation.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ResidualForm {
    #[default]
    Difference,
    LogRatio,
}
