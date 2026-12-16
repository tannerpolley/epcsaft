//! Standalone ASL bindings for the native Engine.
#![deny(unsafe_code)]

pub mod ffi;
mod ionic;
mod pressure;
mod registry;

struct Request<'a> {
    record: &'a str,
    q: &'a [f64],
    live: &'a [bool],
    selector: usize,
    phase: usize,
    order: usize,
}

fn packed(i: usize, j: usize) -> usize {
    j * (j + 1) / 2 + i
}

#[derive(Clone, Default)]
struct Row {
    value: f64,
    gradient: Vec<f64>,
    hessian: Vec<f64>,
    failure: Option<(usize, String)>,
}

impl Row {
    fn allocate(&mut self, n: usize, order: usize) {
        if order >= 1 {
            self.gradient.resize(n, 0.);
        }
        if order == 2 {
            self.hessian.resize(packed(0, n), 0.);
        }
    }
    fn fail(&mut self, degree: usize, cause: String) {
        if self.failure.as_ref().is_none_or(|(k, _)| degree < *k) {
            self.failure = Some((degree, cause));
        }
    }
    fn read(&self, order: usize) -> Result<Self, String> {
        if let Some((k, cause)) = &self.failure
            && *k <= order
        {
            return Err(cause.clone());
        }
        Ok(Self {
            value: self.value,
            gradient: if order >= 1 {
                self.gradient.clone()
            } else {
                vec![]
            },
            hessian: if order == 2 {
                self.hessian.clone()
            } else {
                vec![]
            },
            failure: None,
        })
    }
}
