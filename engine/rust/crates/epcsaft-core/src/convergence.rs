use core::fmt;

/// Placeholder convergence diagnostics record; 1A-1 owns the full schema and implementation.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Convergence;

/// Typed failure returned by native core and EOS operations.
#[derive(Clone, Debug, PartialEq)]
pub enum Failure {
    Declaration(String, Option<Box<Convergence>>),
    Domain(String),
    Convergence(Box<Convergence>),
    Arithmetic(&'static str),
    Shape(&'static str),
    Unavailable { order: usize, cause: String },
}

impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Declaration(msg, _) => write!(f, "declaration error: {msg}"),
            Self::Domain(msg) => write!(f, "domain error: {msg}"),
            Self::Convergence(conv) => write!(f, "convergence failure: {conv:?}"),
            Self::Arithmetic(msg) => write!(f, "arithmetic error: {msg}"),
            Self::Shape(msg) => write!(f, "shape error: {msg}"),
            Self::Unavailable { order, cause } => {
                write!(f, "unavailable at order {order}: {cause}")
            }
        }
    }
}

impl std::error::Error for Failure {}
