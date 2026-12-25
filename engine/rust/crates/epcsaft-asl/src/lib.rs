//! Standalone ASL bindings for the native Engine.
#![deny(unsafe_code)]

mod equilibrium;
pub mod ffi;
mod ionic;
mod phase_margin;
mod pressure;
mod registry;
mod saturation;

struct Request<'a> {
    record: &'a str,
    q: &'a [f64],
    live: &'a [bool],
    selector: usize,
    phase: usize,
    order: usize,
    gradient: bool,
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

fn solid_interval_error(
    t: f64,
    p: f64,
    t_min: f64,
    t_max: f64,
    p_min: Option<f64>,
    p_max: Option<f64>,
) -> Option<String> {
    if p_min.is_some_and(|a| p < a) || p_max.is_some_and(|a| p > a) {
        Some("pressure outside reaction correlation".into())
    } else if t < t_min || t > t_max {
        Some(format!(
            "temperature outside reaction correlation; T={t:.6} K; interval=[{t_min:.6},{t_max:.6}] K"
        ))
    } else {
        None
    }
}

/// Each prepared record owns its centers. Inverse saturation has a distinct chart.
#[derive(Default)]
struct Centers<T>(std::collections::VecDeque<(bool, Vec<f64>, T)>);
impl<T> Centers<T> {
    fn select(
        &mut self,
        inverse: bool,
        q: &[f64],
        solve: impl FnOnce(&Self) -> Result<T, String>,
    ) -> Result<&mut T, String> {
        if let Some(i) = self
            .0
            .iter()
            .position(|(b, x, _)| *b == inverse && epcsaft_core::identity::bitwise_equal(x, q))
        {
            self.0.make_contiguous()[..=i].rotate_right(1);
        } else {
            let center = solve(self)?;
            self.0.push_front((inverse, q.to_owned(), center));
            self.0.truncate(8);
        }
        Ok(&mut self.0.front_mut().unwrap().2)
    }
}
#[test]
fn signed_zero_inverse_and_ninth_key() {
    let mut states = Centers::default();
    for i in 0..8 {
        states.select(false, &[i as f64], |_| Ok(i)).unwrap();
    }
    states.select(false, &[0.], |_| panic!()).unwrap();
    states.select(false, &[-0.], |_| Ok(8)).unwrap();
    assert_eq!(
        states.0.iter().map(|x| x.2).collect::<Vec<_>>(),
        [8, 0, 7, 6, 5, 4, 3, 2]
    );
    assert_eq!(*states.select(true, &[0.], |_| Ok(9)).unwrap(), 9);
}
