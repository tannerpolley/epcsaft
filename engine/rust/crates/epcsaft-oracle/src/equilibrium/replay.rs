//! Independent wider actions for the Stage 3 cancellation witnesses.
use super::report::debug;
use epcsaft_core::{
    Base, Jet, Scalar, WiderFloat as W, numerical_policy as policy,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eq::{
    driver::EquilibriumResult,
    math::{FullPivLU, LuControls, Matrix},
};
use epcsaft_props::{HelmholtzModel, ideal};

type Result<T> = std::result::Result<T, String>;
pub(super) const CALORIC_DENSITY: f64 = 42441.09427799721;

// At the specified density the one-phase liquid has fixed composition and
// constant ideal heat capacities. Differentiate 1/V - F_V = P/(RT) twice
// along its isobar, then H = H_ideal - RT - RT² F_T + PV. F is the reduced
// residual Helmholtz energy. This replay is independent of both TP solves.
pub(super) fn caloric(r: &EquilibriumResult) -> Result<(W, W)> {
    let w = W::from_f64;
    let m = r.compiled.model().helmholtz().unwrap();
    let x = r
        .compiled
        .feed_composition()
        .iter()
        .copied()
        .map(w)
        .collect::<Vec<_>>();
    let t = w(r.compiled.seed_temperature());
    let v = W::ONE / w(CALORIC_DENSITY);
    let gas = w(R);

    // Scale the labelled directions by an exact power of two to keep
    // association series coefficients small. Undo it by multilinearity.
    let h = w(1. / 256.);
    let mut dt = vec![W::ZERO; x.len() + 2];
    let mut dv = dt.clone();
    dt[0] = h;
    dv[1] = h * v;
    let d = |a: &[&[W]]| {
        m.residual_contraction(t, v, &x, a)
            .map(|z| a.iter().fold(z, |y, u| y / (u[0] + u[1])))
            .map_err(debug)
    };
    let p = gas * t * (W::ONE / v - d(&[&dv])?);
    let fv_t = d(&[&dt, &dv])?;
    let slope = -W::ONE / (v * v) - d(&[&dv, &dv])?;
    let vp = (fv_t - p / (gas * t * t)) / slope;
    let fv_tt = d(&[&dt, &dt, &dv])?;
    let fv_tv = d(&[&dt, &dv, &dv])?;
    let vpp = (w(2.) * p / (gas * t * t * t)
        + fv_tt
        + w(2.) * vp * fv_tv
        + vp * vp * (d(&[&dv, &dv, &dv])? - w(2.) / (v * v * v)))
        / slope;
    // Keep each signed term in molar enthalpy per K² before cancellation.
    let terms = [
        -w(2.) * gas * d(&[&dt])?,
        -w(4.) * gas * t * d(&[&dt, &dt])?,
        -w(4.) * gas * t * fv_t * vp,
        -gas * t * t * d(&[&dt, &dt, &dt])?,
        -w(2.) * gas * t * t * vp * fv_tt,
        -gas * t * t * vp * vp * fv_tv,
        -gas * t * t * fv_t * vpp,
        p * vpp,
    ];
    let value = terms.iter().fold(W::ZERO, |sum, x| sum + *x);
    let scale = terms.iter().fold(W::ZERO, |sum, x| sum + x.abs());
    Ok((value, scale))
}

// The v9 two-liquid fixture has A + B = C, K = 1, and zero standards.
// Work in extensive T, V, n_A, n_B, n_C, P coordinates for each liquid.
type Phase = [W; 6];
type Direction = [Phase; 2];

// Labelled derivatives of G/(RT) along the affine inventory subspace.
fn gibbs<const N: usize>(
    m: &HelmholtzModel,
    x: &Direction,
    directions: &[&Direction],
) -> Result<W> {
    let mut value = W::ZERO;
    for (l, phase) in x.iter().enumerate() {
        let seed = |i: usize| {
            Jet::<W, N>::seed(
                phase[i],
                &directions.iter().map(|v| v[l][i]).collect::<Vec<_>>(),
            )
        };
        let ideal = ideal::mechanical(&[seed(2), seed(3), seed(4)], seed(1), Jet::ONE, false)
            .map_err(debug)?;
        let pv = seed(5) * seed(1) / (Jet::from_f64(R) * seed(0));
        let h = W::from_f64(1. / 1024.);
        let scaled = directions
            .iter()
            .map(|v| v[l][..5].iter().map(|a| *a * h).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let residual = m
            .residual_contraction(
                phase[0],
                phase[1],
                &phase[2..5],
                &scaled.iter().map(Vec::as_slice).collect::<Vec<_>>(),
            )
            .map_err(debug)?;
        value += (ideal + pv).mixed() + directions.iter().fold(residual, |a, _| a / h);
    }
    Ok(value)
}

// Use the Engine LU as a preconditioner. Residuals, corrections and the
// final componentwise backward-error test are evaluated in wider arithmetic.
fn refined(lu: &FullPivLU, a: &[Phase; 6], rhs: Phase) -> Result<Phase> {
    let mut q = [W::ZERO; 6];
    for _ in 0..3 {
        let mut residual = [0.; 6];
        let mut closed = true;
        for (i, row) in a.iter().enumerate() {
            let mut r = rhs[i];
            let mut scale = r.abs();
            for (&v, x) in row.iter().zip(q) {
                r -= v * x;
                scale += (v * x).abs();
            }
            closed &= r.abs() <= W::from_f64((2 * row.len() + 1) as f64) * W::EPSILON * scale;
            residual[i] = r.checked_f64().map_err(debug)?;
        }
        if closed {
            return Ok(q);
        }
        for (x, v) in q.iter_mut().zip(lu.solve(&residual).map_err(debug)?) {
            *x += W::from_f64(v);
        }
    }
    Err("unresolved wider linear response".into())
}

pub(super) fn reactive_tp(r: &EquilibriumResult) -> Result<(W, W)> {
    let w = W::from_f64;
    let st = r.state.as_ref().ok_or("missing v9 state")?;
    let m = r.compiled.model().helmholtz().unwrap();
    let t = w(st.temperature);
    let p = w(st.pressure);
    // Two volumes, three component transfers and a reaction extent.
    // The first five basis vectors are scaled by their phase inventories.
    let mut basis = [[[W::ZERO; 6]; 2]; 6];
    let mut x = [[W::ZERO; 6]; 2];
    for (i, f) in st.phases.iter().enumerate() {
        x[i][0] = t;
        x[i][5] = p;
        x[i][1] = w(f.volume) * w(f.amount);
        basis[i][i][1] = x[i][1];
        for (v, &fraction) in x[i][2..5].iter_mut().zip(&f.composition) {
            *v = w(f.amount) * w(fraction);
        }
    }
    for (j, &nu) in r.compiled.inputs().reactions[0]
        .stoichiometry
        .iter()
        .enumerate()
    {
        let col = 2 + j;
        basis[col][0][col] = x[0][col];
        basis[col][1][col] = -x[0][col];
        basis[5][1][col] = w(nu);
    }
    let mut a = [[W::ZERO; 6]; 6];
    for (i, u) in basis.iter().enumerate() {
        for (j, v) in basis.iter().enumerate() {
            a[i][j] = gibbs::<4>(m, &x, &[u, v])?;
        }
    }
    let mat = Matrix::new(
        6,
        6,
        a.iter()
            .flatten()
            .map(|v| v.checked_f64())
            .collect::<std::result::Result<_, _>>()
            .map_err(debug)?,
    )
    .map_err(debug)?;
    let lu = FullPivLU::factor(
        &mat,
        LuControls {
            pivot_tolerance: mat.rows() as f64 * f64::EPSILON,
            residual_tolerance: policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
        },
    )
    .map_err(debug)?;
    // Differentiate the six stationarity conditions twice along (T, ±P).
    let mut terms = [W::ZERO; 2];
    for (term, sign) in terms.iter_mut().zip([-W::ONE, W::ONE]) {
        let mut path = [[t, W::ZERO, W::ZERO, W::ZERO, W::ZERO, sign * p]; 2];
        let mut rhs = [W::ZERO; 6];
        for (v, u) in rhs.iter_mut().zip(&basis) {
            *v = -gibbs::<4>(m, &x, &[u, &path])?;
        }
        for (q, u) in refined(&lu, &a, rhs)?.into_iter().zip(&basis) {
            for (v, &du) in path.iter_mut().flatten().zip(u.iter().flatten()) {
                *v += du * q;
            }
        }
        for (v, u) in rhs.iter_mut().zip(&basis) {
            *v = -gibbs::<8>(m, &x, &[u, &path, &path])?;
        }
        *term = refined(&lu, &a, rhs)?[2] * x[0][2] / (w(4.) * t * p);
    }
    Ok((terms[1] - terms[0], terms[1].abs() + terms[0].abs()))
}
