use super::*;

// Longest decay length is the square root of the largest eigenvalue
// of H^(-1/2) C H^(-1/2). Both endpoint Hessians are positive definite.
fn decay(h: &Matrix, c: &Matrix) -> Result<f64> {
    let (e, v) = symmetric_eigen(h, ROT)?;
    let n = e.len();
    let a = Matrix::from_fn(n, n, |i, j| {
        dot(&v.column(i), &c.apply(&v.column(j))) / (e[i] * e[j]).sqrt()
    });
    Ok(symmetric_eigen(&a.symmetric_part(), ROT)?.0[n - 1].sqrt())
}

#[derive(Clone)]
struct Mesh {
    x: Vec<Node>,
    center: usize,
    h: f64,
}
impl Mesh {
    fn refine(&self, field: &mut impl bulk::Potential) -> Result<Self> {
        let mut x = vec![self.x[0].clone()];
        for p in self.x.windows(2) {
            x.push(field.at(&add(&p[0].r, 0.5, &diff(&p[1].r, &p[0].r)))?);
            x.push(p[1].clone());
        }
        Ok(Self {
            x,
            center: 2 * self.center,
            h: self.h / 2.,
        })
    }
    fn extend(&self, k: usize, count: usize) -> Self {
        let mut mesh = self.clone();
        let i = if k == 0 { 0 } else { self.x.len() - 1 };
        mesh.x
            .splice(i..i, std::iter::repeat_n(self.x[i].clone(), count));
        if k == 0 {
            mesh.center += count
        }
        mesh
    }
    fn residual(&self, c: &Matrix, pin: &[f64], lambda: f64) -> (Vec<Vector>, f64, f64) {
        let mut error = 0_f64;
        let mut rhs = vec![];
        for (i, p) in self.x.windows(3).enumerate() {
            let lap = add(&diff(&p[0].r, &p[1].r), 1., &diff(&p[2].r, &p[1].r));
            let mut r = add(&c.apply(&lap), -self.h * self.h, &p[1].g);
            if i + 1 == self.center {
                r = add(&r, -lambda, pin)
            }
            error = error.max(peak(&r));
            rhs.push(r);
        }
        let center = self.x[self.center].r.as_slice();
        let target =
            0.5 * dot(pin, &add(&self.x[0].r, 1., &self.x.last().unwrap().r)) - dot(pin, center);
        (rhs, target, error.max(target.abs()))
    }
    fn correct(
        &mut self,
        field: &mut impl bulk::Potential,
        c: &Matrix,
        d: &mut Diagnostics,
    ) -> Result<()> {
        let pin = diff(&self.x.last().unwrap().r, &self.x[0].r);
        let n = pin.len();

        let mut lambda = 0.;
        for _ in 0..60 {
            let (mut rhs, target, error) = self.residual(c, &pin, lambda);
            // Symmetric equilibration preserves inertia. A dilute species can
            // have an ideal diagonal many orders larger than its neighbours.
            let scales: Vec<Vector> = self.x[1..self.x.len() - 1]
                .iter()
                .map(|node| {
                    (0..n)
                        .map(|i| {
                            (2. * c[(i, i)] + self.h.powi(2) * node.h[(i, i)].abs())
                                .sqrt()
                                .recip()
                        })
                        .collect()
                })
                .collect();
            for (v, s) in rhs.iter_mut().zip(&scales) {
                for (x, a) in v.iter_mut().zip(s) {
                    *x *= a;
                }
            }
            let upper: Vec<_> = scales
                .windows(2)
                .map(|s| Matrix::from_fn(n, n, |i, j| -c[(i, j)] * s[0][i] * s[1][j]))
                .collect();
            let border: Vector = pin
                .iter()
                .zip(&scales[self.center - 1])
                .map(|(v, s)| v * s)
                .collect();
            let diag: Vec<_> = self.x[1..self.x.len() - 1]
                .iter()
                .zip(&scales)
                .map(|(node, s)| {
                    Matrix::from_fn(n, n, |i, j| {
                        (2. * c[(i, j)] + self.h * self.h * node.h[(i, j)]) * (s[i] * s[j])
                    })
                })
                .collect();
            let mut step =
                bordered_chain(&diag, &upper, &rhs, self.center - 1, &border, target, PIVOT)?;
            for (v, s) in step.x.iter_mut().zip(&scales) {
                for (x, a) in v.iter_mut().zip(s) {
                    *x *= a;
                }
            }
            d.min_pivot_ratio = d.min_pivot_ratio.min(step.min_pivot_ratio);
            d.backward_error = d.backward_error.max(step.backward_error);
            if step.backward_error > EQUILIBRIUM_ROW_RESIDUAL.value {
                return Err(Unresolved(format!(
                    "bordered backward error {}",
                    step.backward_error
                )));
            }
            if error <= EQUILIBRIUM_POLISH_CORRECTION.value
                && step.x.iter().map(|x| peak(x)).fold(0., f64::max)
                    <= EQUILIBRIUM_ROW_RESIDUAL.value
            {
                d.residual = self.residual(c, &pin, 0.).2 / self.h.powi(2);
                d.multiplier = lambda / self.h;
                d.pin_error = target.abs();
                if !step.positive_on_constraint {
                    return Err(Unresolved(format!(
                        "saddle on pinned subspace, residual {error}, pivot ratio {}",
                        step.min_pivot_ratio
                    )));
                }
                return Ok(());
            }
            let mut damping = 1.;
            loop {
                let mut trial = self.clone();
                let mut valid = true;
                for (node, dx) in trial.x[1..].iter_mut().zip(&step.x) {
                    if let Ok(x) = field.at(&add(&node.r, damping, dx)) {
                        *node = x
                    } else {
                        valid = false;
                        break;
                    }
                }
                let next = lambda + damping * step.multiplier;
                if valid && trial.residual(c, &pin, next).2 < error {
                    *self = trial;
                    lambda = next;
                    break;
                }
                damping *= 0.5;
                if damping < f64::EPSILON {
                    return Err(Unresolved(format!(
                        "coupled damping stalled, scaled defect {error}, pivot ratio {}",
                        step.min_pivot_ratio
                    )));
                }
            }
        }
        Err(Unresolved(format!(
            "coupled corrector limit, scaled defect {}",
            self.residual(c, &pin, lambda).2
        )))
    }
    fn integrals(&self, c: &Influence) -> ([f64; 3], Vector) {
        let mut pot = 0.;
        let mut grad = 0.;
        let mut actions = vec![0.; c.delta.len()];
        for p in self.x.windows(2) {
            let v: Vector = diff(&p[1].r, &p[0].r).iter().map(|x| x / self.h).collect();
            pot += self.h * (p[0].w + p[1].w);
            grad += self.h * quadratic(&c.matrix, &v);
            for x in p {
                for (a, b) in actions.iter_mut().zip(sensitivity::action(x, &v, c)) {
                    *a += 0.5 * self.h * b
                }
            }
        }
        ([0.5 * (pot + grad), pot, grad], actions)
    }
    fn check(
        &self,
        field: &mut impl bulk::Potential,
        c: &Influence,
        d: &mut Diagnostics,
    ) -> Result<()> {
        let mut midpoint = 0.;
        let mut maximum = 0_f64;
        let mut defect = 0_f64;
        for (i, p) in self.x.windows(2).enumerate() {
            if i != 0 && p[0].w < -peak(&d.bulk_energy_error) - CANCELLATION_FLOOR {
                return Err(Unresolved(format!(
                    "lower tangent at node {i}, W={}",
                    p[0].w
                )));
            }
            let dr = diff(&p[1].r, &p[0].r);
            let w = field.at(&add(&p[0].r, 0.5, &dr))?.w;
            if w < -peak(&d.bulk_energy_error) - CANCELLATION_FLOOR {
                return Err(Unresolved(format!("lower tangent at cell {i}, W={w}")));
            }
            let grad = 0.5 * quadratic(&c.matrix, &dr) / self.h.powi(2);
            if i == 0 {
                d.end_slopes[0] = peak(&dr) / self.h
            }
            if i + 2 == self.x.len() {
                d.end_slopes[1] = peak(&dr) / self.h
            }
            maximum = maximum.max(w).max(grad);
            defect = defect.max((grad - w).abs());
            midpoint += self.h * (w + grad);
        }
        d.first_integral = defect / maximum;
        d.off_grid_error = (midpoint - d.tensions[0]).abs();
        Ok(())
    }
}
pub(super) fn solve(
    field: &mut impl bulk::Potential,
    c: &Influence,
    limits: &Limits,
    out: &mut Interface,
) -> Result<()> {
    let d = &mut out.diagnostics;
    let (a, b) = (field.ends()[0].clone(), field.ends()[1].clone());
    let delta = diff(&b.r, &a.r);
    let lengths = [decay(&a.h, &c.matrix)?, decay(&b.h, &c.matrix)?];
    let mid = field.at(&add(&a.r, 0.5, &delta))?;
    if mid.w <= 0. {
        return Err(Unresolved(format!(
            "lower tangent on initial path, W={}",
            mid.w
        )));
    }
    let width = (quadratic(&c.matrix, &delta) / (32. * mid.w)).sqrt();
    let half = limits.tail_lengths * peak(&lengths).max(width);
    let h = 2. * half / limits.intervals as f64;
    let center = limits.intervals / 2;
    let mut x = vec![a.clone()];
    for i in 1..limits.intervals {
        let z = (i as f64 - center as f64) * h;
        let u = 1. / (1. + (-z / width).exp());
        x.push(field.at(&add(&a.r, u, &delta))?);
    }
    x.push(b);
    let mut mesh = Mesh { x, center, h };
    let mut previous = vec![];
    for level in 0..=limits.refinements {
        if level > 0 {
            mesh = mesh.refine(field)?
        }
        if level == 0 {
            let seed = mesh.clone();
            if let Err(error) = mesh.correct(field, &c.matrix, d) {
                d.history.push(format!("direct coupled start: {error:?}"));
                d.rejected_profiles
                    .push(mesh.x.iter().map(|node| node.r.clone()).collect());
                // C(s) = (1-s)bb^T + s C, so beta(s) = s beta.
                // Every positive continuation parameter preserves full rank.
                mesh = seed;
                let mut geom = Interface::default();
                let geometric = Influence {
                    b: c.b.clone(),
                    matrix: Matrix::from_fn(delta.len(), delta.len(), |i, j| c.b[i] * c.b[j]),
                    delta: c.delta.clone(),
                    geometric: true,
                    scale: c.scale,
                    eigen: vec![],
                };
                let seed_limits = Limits {
                    intervals: limits.intervals,
                    refinements: 2,
                    ..limits.clone()
                };
                let seed_result = geometric::solve(field, &geometric, &seed_limits, &mut geom);
                if let Err(Error::Competing { gap, paths }) = seed_result {
                    d.rejected_profiles.extend(paths);
                    d.history
                        .push(format!("competing geometric seeds, scaled gap {gap}"));
                } else if let Err(reason) = seed_result {
                    d.history.push(format!("geometric seed: {reason:?}"));
                } else {
                    // Translate the constrained path onto the same pin before interpolation.
                    let offset = |r: &[f64]| dot(&delta, &diff(r, &mid.r));
                    if let Some(j) = geom
                        .densities
                        .windows(2)
                        .position(|p| offset(&p[0]) <= 0. && offset(&p[1]) >= 0.)
                    {
                        let v = offset(&geom.densities[j]);
                        let origin = geom.z[j]
                            - (geom.z[j + 1] - geom.z[j]) * v
                                / (offset(&geom.densities[j + 1]) - v);
                        for i in 1..limits.intervals {
                            let z = origin + (i as f64 - center as f64) * h;
                            let j = geom.z.partition_point(|u| *u < z);
                            mesh.x[i] = if j == 0 {
                                mesh.x[0].clone()
                            } else if j == geom.z.len() {
                                mesh.x[limits.intervals].clone()
                            } else {
                                let u = (z - geom.z[j - 1]) / (geom.z[j] - geom.z[j - 1]);
                                let left = &geom.densities[j - 1];
                                field.at(&add(left, u, &diff(&geom.densities[j], left)))?
                            };
                        }
                        d.history.push("translated geometric seed".into());
                    }
                }
                for s in (1..=16).map(|k| k as f64 / 16.) {
                    let matrix = Matrix::from_fn(delta.len(), delta.len(), |i, j| {
                        (1. - s) * c.b[i] * c.b[j] + s * c.matrix[(i, j)]
                    });
                    mesh.correct(field, &matrix, d).map_err(|cause| {
                        Unresolved(format!(
                            "beta continuation at {s}: {cause:?}, direct start: {error:?}"
                        ))
                    })?;
                }
            }
        } else {
            mesh.correct(field, &c.matrix, d)?;
        }
        d.history.push(format!(
            "{} intervals, unpinned defect {}, multiplier {}",
            mesh.x.len() - 1,
            d.residual,
            d.multiplier
        ));
        let (values, actions) = mesh.integrals(c);
        d.tensions = values;
        d.refinement.push(values[0]);
        d.action_error = diff(&actions, &previous)
            .into_iter()
            .map(f64::abs)
            .collect();
        previous = actions;
    }
    let last = limits.refinements;
    out.sigma = d.tensions[0];
    out.actions = previous;
    d.mesh_error = (out.sigma - d.refinement[last - 1]).abs();
    for (k, &length) in lengths.iter().enumerate() {
        let mut extended = mesh.extend(k, (4. * length / mesh.h).ceil() as usize);
        let mut record = Diagnostics {
            min_pivot_ratio: 1.,
            ..Default::default()
        };
        extended.correct(field, &c.matrix, &mut record)?;
        let (v, actions) = extended.integrals(c);
        d.tail_error[k] = (v[0] - out.sigma).abs();
        for (e, a) in d.action_error.iter_mut().zip(diff(&actions, &out.actions)) {
            *e += a.abs()
        }
    }
    mesh.check(field, c, d)?;
    out.z = (0..mesh.x.len())
        .map(|i| (i as f64 - mesh.center as f64) * mesh.h)
        .collect();
    out.densities = mesh.x.into_iter().map(|v| v.r).collect();
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use bulk::Potential;
    struct Well(Vec<Node>);
    impl Potential for Well {
        fn ends(&self) -> &[Node] {
            &self.0
        }
        fn at(&mut self, r: &[f64]) -> Result<Node> {
            let u = r[0] - 1.;
            let y = r[1] - 1.;
            let w = (u * (1. - u)).powi(2) + y * y;
            let g = vec![2. * u * (1. - u) * (1. - 2. * u), 2. * y];
            let h = Matrix::new(2, 2, vec![2. - 12. * u * (1. - u), 0., 0., 2.])?;
            Ok(Node {
                r: r.to_vec(),
                w,
                g,
                h,
                dw: vec![0.],
            })
        }
    }
    #[test]
    fn coupled_double_well() {
        let mut field = Well(vec![]);
        field.0 = vec![field.at(&[1., 1.]).unwrap(), field.at(&[2., 1.]).unwrap()];
        let c = Influence {
            b: vec![1.; 2],
            matrix: Matrix::identity(2),
            delta: vec![Matrix::identity(2)],
            geometric: false,
            scale: 1.,
            eigen: vec![1.; 2],
        };
        let mut out = Interface::default();
        solve(&mut field, &c, &Limits::default(), &mut out).unwrap();
        let exact = 2_f64.sqrt() / 6.;
        let d = &out.diagnostics;
        let error = (out.sigma - exact).abs();
        println!(
            "coupled sigma={} error={} first={} mesh={} tails={:?}",
            out.sigma, error, d.first_integral, d.mesh_error, d.tail_error
        );
        assert!(error < d.mesh_error && d.mesh_error < (d.refinement[1] - d.refinement[2]).abs());
        assert!(d.pin_error < 1e-12 && d.multiplier.abs() < 1e-10);
        assert!((out.actions[0] - exact / 2.).abs() <= d.action_error[0]);
        for (z, r) in out.z.iter().zip(&out.densities) {
            let u = 1. / (1. + (-2_f64.sqrt() * z).exp());
            assert!((r[0] - 1. - u).abs() <= d.first_integral);
        }
    }
}
