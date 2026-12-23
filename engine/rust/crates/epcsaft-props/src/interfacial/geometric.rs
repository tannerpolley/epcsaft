use super::*;
use std::f64::consts::PI;

fn bordered(node: &Node, b: &[f64], diag: &mut Diagnostics) -> Result<Factor> {
    let n = b.len();
    let a = Matrix::from_fn(n + 1, n + 1, |i, j| match (i == n, j == n) {
        (true, true) => 0.,
        (true, false) => b[j],
        (false, true) => -b[i],
        _ => node.h[(i, j)],
    });
    let lu = Factor::new(&a, PIVOT)?;
    diag.min_pivot_ratio = diag.min_pivot_ratio.min(lu.pivot_ratio);
    Ok(lu)
}
fn tangent(node: &Node, b: &[f64], diag: &mut Diagnostics) -> Result<Vector> {
    let n = b.len();
    if n == 1 {
        return Ok(vec![1. / b[0]]);
    }
    stable(&restricted(&node.h, b)?)?;
    let mut rhs = vec![0.; n + 1];
    rhs[n] = 1.;
    let (mut v, e) = bordered(node, b, diag)?.solve(&rhs)?;
    diag.backward_error = diag.backward_error.max(e);
    v.pop();
    Ok(v)
}
fn constrained(
    field: &mut impl bulk::Potential,
    q: f64,
    b: &[f64],
    last: &Node,
    v: &[f64],
    diag: &mut Diagnostics,
) -> Result<Node> {
    if b.len() == 1 {
        return field.at(&[q / b[0]]);
    }
    let dq = q - dot(b, &last.r);
    let mut step = 1.;
    let mut node = loop {
        if let Ok(x) = field.at(&add(&last.r, dq * step, v)) {
            break x;
        }
        step *= 0.5;
        if step < f64::EPSILON {
            return Err(Invalid("constrained predictor outside packing domain"));
        }
    };
    let residual = |x: &Node| {
        let mut y = add(&x.g, -dot(&x.g, b) / dot(b, b), b);
        y.push(dot(&x.r, b) - q);
        y
    };
    for _ in 0..40 {
        let rhs = residual(&node);
        let error = peak(&rhs);
        if error <= EQUILIBRIUM_POLISH_CORRECTION.value {
            diag.residual = diag.residual.max(error);
            return Ok(node);
        }
        let (dx, e) = bordered(&node, b, diag)?.solve(&rhs)?;
        diag.backward_error = diag.backward_error.max(e);
        let mut damping = 1.;
        loop {
            if let Ok(trial) = field.at(&add(&node.r, -damping, &dx))
                && peak(&residual(&trial)) < error
            {
                node = trial;
                break;
            }
            damping *= 0.5;
            if damping < f64::EPSILON {
                return Err(Unresolved(format!(
                    "constrained fold or packing limit at q={q}, scaled defect={error}, r={:?}",
                    node.r
                )));
            }
        }
    }
    Err(Unresolved(format!(
        "constrained iteration at q={q}, defect={:?}",
        residual(&node)
    )))
}
fn path(
    field: &mut impl bulk::Potential,
    b: &[f64],
    n: usize,
    start: usize,
    diag: &mut Diagnostics,
) -> Result<Vec<(Node, Vector)>> {
    let a = field.ends()[start].clone();
    let z = field.ends()[1 - start].clone();
    let q = dot(b, &a.r);
    let span = dot(b, &z.r) - q;
    if span.abs() <= f64::EPSILON.sqrt() * q.abs().max((q + span).abs()) {
        return Err(Invalid("indistinguishable endpoint influence coordinates"));
    }
    let v = tangent(&a, b, diag)?;
    let mut rows = vec![(a, v)];
    for i in 1..n {
        let target = q + span * (0.5 * PI * i as f64 / n as f64).sin().powi(2);
        let (last, v) = rows.last().unwrap();
        let x = constrained(field, target, b, last, v, diag)?;
        if x.w <= 0. {
            return Err(Unresolved(format!(
                "lower tangent or intervening zero at q={target}, W={}",
                x.w
            )));
        }
        let v = tangent(&x, b, diag)?;
        rows.push((x, v));
    }
    let v = tangent(&z, b, diag)?;
    rows.push((z, v));
    if span < 0. {
        rows.reverse()
    }
    Ok(rows)
}
pub(super) fn solve(
    field: &mut impl bulk::Potential,
    c: &Influence,
    limits: &Limits,
    out: &mut Interface,
) -> Result<()> {
    let d = &mut out.diagnostics;
    let b = &c.b;
    let span = dot(b, &diff(&field.ends()[1].r, &field.ends()[0].r));
    let start = usize::from(span < 0.);
    let mut previous = vec![];
    for level in 0..=limits.refinements {
        let n = limits.intervals << level;
        let rows = path(field, b, n, start, d)?;
        if level == limits.refinements && b.len() > 1 {
            let reverse = path(field, b, n, 1 - start, d)?;
            for ((x, _), (y, _)) in rows.iter().zip(&reverse) {
                d.branch_difference = d.branch_difference.max(peak(&diff(&x.r, &y.r)));
            }
            if d.branch_difference > EQUILIBRIUM_ROW_RESIDUAL.value {
                return Err(Error::Competing {
                    gap: d.branch_difference,
                    paths: [rows, reverse].map(|path| path.into_iter().map(|(x, _)| x.r).collect()),
                });
            }
        }
        let dt = PI / n as f64;
        let mut sigma = 0.;
        let mut midpoints = 0.;
        let mut dz = vec![0.; n + 1];
        let mut actions = vec![0.; c.delta.len()];
        for i in 1..n {
            let (x, v) = &rows[i];
            let dq = 0.5 * span.abs() * (dt * i as f64).sin() * dt;
            let speed = (2. * x.w).sqrt();
            let weight = if i % 2 == 0 { 2. / 3. } else { 4. / 3. };
            sigma += weight * speed * dq;
            if i % 2 == 1 {
                midpoints += 2. * speed * dq
            }
            dz[i] = dq / speed;
            let grad: Vector = v.iter().map(|a| a * speed).collect();
            for (a, y) in actions.iter_mut().zip(sensitivity::action(x, &grad, c)) {
                *a += weight * dz[i] * y
            }
        }
        d.off_grid_error = (sigma - midpoints).abs();
        d.refinement.push(sigma);
        d.history.push(format!(
            "{n} cosine intervals, scaled constraint defect {}",
            d.residual
        ));
        d.action_error = diff(&actions, &previous)
            .into_iter()
            .map(f64::abs)
            .collect();
        previous = actions;
        if level != limits.refinements {
            continue;
        }
        out.sigma = sigma;
        d.mesh_error = (sigma - d.refinement[level - 1]).abs();
        let mut z = vec![0.; n + 1];
        for i in (4..n).step_by(2) {
            z[i] = z[i - 2] + (dz[i - 2] + 4. * dz[i - 1] + dz[i]) / 3.;
        }
        for i in (2..n).step_by(2) {
            out.z.push(z[i] - z[n / 2]);
            out.densities.push(rows[i].0.r.clone());
        }
        for (k, i) in [0, n].into_iter().enumerate() {
            let (end, v) = &rows[i];
            let root = quadratic(&end.h, v).sqrt();
            let mut cutoff = [0.; 2];
            for (slot, j) in [2, 4].into_iter().enumerate() {
                let node = &rows[i.abs_diff(j)].0;
                let dq = dot(b, &diff(&node.r, &end.r)).abs();
                cutoff[slot] = dq;
                let ratio = (2. * node.w).sqrt() / (root * dq);
                d.tail_error[k] = d.tail_error[k].max(0.5 * root * dq * dq * ratio.max(1.));
            }
            let log_distance = (cutoff[1] / cutoff[0]).ln() / root;
            let observed = (z[i.abs_diff(4)] - z[i.abs_diff(2)]).abs();
            d.history.push(format!(
                "tail {k} scaled logarithmic distance {log_distance}, observed {observed}"
            ));
        }
        // Check the first integral on the interleaved nodes independently
        // of the quadrature speed, using the returned piecewise linear profile.
        let mut potential = 0.;
        let mut gradient = 0.;
        let mut defect = 0_f64;
        let mut maximum = 0_f64;
        for i in (3..n - 2).step_by(2) {
            let h = z[i + 1] - z[i - 1];
            let dr = diff(&rows[i + 1].0.r, &rows[i - 1].0.r);
            let kinetic = quadratic(&c.matrix, &dr) / h.powi(2);
            let w = 2. * rows[i].0.w;
            potential += w * h;
            gradient += kinetic * h;
            defect = defect.max((kinetic - w).abs());
            maximum = maximum.max(w).max(kinetic);
        }
        d.first_integral = defect / maximum;
        d.tensions = [0.5 * (potential + gradient), potential, gradient];
        if start == 1 {
            out.z.reverse();
            for z in &mut out.z {
                *z = -*z
            }
            out.densities.reverse();
            d.tail_error.reverse();
        }
    }
    out.actions = previous;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use bulk::Potential;

    // q = sum r, u = q - 1, y = r_2 - (1/3 + u(1-u)/2).
    // W = u²(1-u)² + y²/2, so r_2 turns at u = 1/2.
    struct Valley(Vec<Node>);
    impl Potential for Valley {
        fn ends(&self) -> &[Node] {
            &self.0
        }
        fn at(&mut self, r: &[f64]) -> Result<Node> {
            let u = r.iter().sum::<f64>() - 1.;
            let y = r[1] - 1. / 3. - 0.5 * u * (1. - u);
            let dy = [u - 0.5, u + 0.5];
            let w = (u * (1. - u)).powi(2) + 0.5 * y * y;
            let g = dy
                .iter()
                .map(|d| 2. * u * (1. - u) * (1. - 2. * u) + y * d)
                .collect();
            let h = Matrix::from_fn(2, 2, |i, j| 2. - 12. * u * (1. - u) + dy[i] * dy[j] + y);
            Ok(Node {
                r: r.to_vec(),
                w,
                g,
                h,
                dw: vec![],
            })
        }
    }
    #[test]
    fn turning_valley_and_double_well() {
        let mut field = Valley(vec![]);
        field.0 = vec![
            field.at(&[2. / 3., 1. / 3.]).unwrap(),
            field.at(&[5. / 3., 1. / 3.]).unwrap(),
        ];
        let c = Influence {
            b: vec![1.; 2],
            matrix: Matrix::from_fn(2, 2, |_, _| 1.),
            delta: vec![],
            geometric: true,
            scale: 1.,
            eigen: vec![0., 2.],
        };
        let mut out = Interface::default();
        let limits = Limits {
            intervals: 256,
            ..Default::default()
        };
        solve(&mut field, &c, &limits, &mut out).unwrap();
        let exact = 2_f64.sqrt() / 6.;
        let error = (out.sigma - exact).abs();
        println!(
            "double well sigma={} error={} tails={:?}",
            out.sigma, error, out.diagnostics.tail_error
        );
        assert!(error <= 1e-10 * exact && error <= out.diagnostics.mesh_error);
        for (&z, r) in out.z.iter().zip(&out.densities) {
            let u = 1. / (1. + (-2_f64.sqrt() * z).exp());
            if z.abs() < 2. {
                assert!((r[0] + r[1] - 1. - u).abs() < 1e-10);
                assert!((r[1] - 1. / 3. - 0.5 * u * (1. - u)).abs() < 1e-10);
            }
        }
        let cut = out.densities[0].iter().sum::<f64>() - 1.;
        assert!(
            2_f64.sqrt() * (cut * cut / 2. - cut.powi(3) / 3.) <= out.diagnostics.tail_error[0]
        );
    }

    #[test]
    fn distinct_constrained_minima_retain_both_paths() {
        // At each fixed q two separated minima have identical energy.
        struct Split(Vec<Node>);
        impl Potential for Split {
            fn ends(&self) -> &[Node] {
                &self.0
            }
            fn at(&mut self, r: &[f64]) -> Result<Node> {
                let u = r[0] + r[1] - 1.;
                let y = r[1] - 0.375;
                let v = y * y - 0.125_f64.powi(2);
                let g = 2. * u * (1. - u) * (1. - 2. * u);
                let mut h = Matrix::from_fn(2, 2, |_, _| 2. - 12. * u * (1. - u));
                h[(1, 1)] += 4. * v + 8. * y * y;
                Ok(Node {
                    r: r.to_vec(),
                    w: (u * (1. - u)).powi(2) + v * v,
                    g: vec![g, g + 4. * y * v],
                    h,
                    dw: vec![],
                })
            }
        }
        let mut field = Split(vec![]);
        field.0 = vec![
            field.at(&[0.75, 0.25]).unwrap(),
            field.at(&[1.5, 0.5]).unwrap(),
        ];
        let c = Influence {
            b: vec![1.; 2],
            matrix: Matrix::from_fn(2, 2, |_, _| 1.),
            delta: vec![],
            geometric: true,
            scale: 1.,
            eigen: vec![0., 2.],
        };
        let err = solve(
            &mut field,
            &c,
            &Limits::default(),
            &mut Interface::default(),
        )
        .unwrap_err();
        let Error::Competing { gap, paths } = err else {
            panic!("{err:?}")
        };
        assert!((gap - 0.25).abs() <= 1e-10);
        for (path, y) in paths.iter().zip([0.25, 0.5]) {
            assert!((path[path.len() / 2][1] - y).abs() <= 1e-10);
        }
    }
}
