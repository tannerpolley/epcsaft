//! Local diffusive spinodal on a caller-declared, finite density scan.
//! Use ModeKind::Spinodal with the same ModePath/ModeChart as critical rows.
pub use crate::critical::{ModeChart, ModeKind, ModePath, ModeSeries};
use crate::{
    critical::{HelmholtzModeRecord, dot},
    layout::Condition,
    math::{JacobiControls, MathError, Matrix, symmetric_eigen},
    problem::positive,
};
use epcsaft_core::{
    Failure,
    numerical_policy::{DENSITY_MAX_ITERATIONS, EQUILIBRIUM_ROW_RESIDUAL},
};
use epcsaft_props::{
    DerivativeOrder, HelmholtzDerivatives, HelmholtzModel, density::DensityDiagnosticPoint,
};

#[derive(Debug, Clone)]
pub struct HelmholtzSpectrum {
    pub matrix: Matrix,
    pub eigenvalues: Vec<f64>,
    pub mode: Vec<f64>,
    pub band: f64,
}

impl HelmholtzSpectrum {
    /// Scale the fixed-T,V residual amount Hessian by sqrt(z_i z_j).
    /// z is x on the scan and the feed composition at a corrected point.
    pub fn from_hessian(
        h: &HelmholtzDerivatives,
        x: &[f64],
        z: &[f64],
        previous: Option<&[f64]>,
        controls: JacobiControls,
    ) -> Result<Self, MathError> {
        let n = x.len();
        let width = h.gradient.len();
        if n == 0 || z.len() != n || width < n + 2 || h.hessian.len() != width * width {
            return Err(MathError::Dimension);
        }
        if !x.iter().chain(z).copied().all(positive) {
            return Err(MathError::InvalidInput);
        }
        let matrix = Matrix::from_fn(n, n, |i, j| {
            (z[i] * z[j]).sqrt() * h.hessian[(2 + i) * width + 2 + j]
                + if i == j { z[i] / x[i] } else { 0.0 }
        });
        let (eigenvalues, vectors) = symmetric_eigen(&matrix, controls)?;
        let mut mode = vectors.column(0);
        orient_mode(&mut mode, previous)?;
        let defect = (0..n)
            .map(|i| dot(matrix.row(i), &mode) - eigenvalues[0] * mode[i])
            .fold(0.0, f64::hypot);
        let mut out = Self {
            matrix,
            eigenvalues,
            mode,
            band: defect,
        };
        out.band += n as f64 * f64::EPSILON * out.norm();
        Ok(out)
    }

    pub fn lowest_eigenvalue(&self) -> f64 {
        self.eigenvalues[0]
    }
    pub fn second_eigenvalue(&self) -> Option<f64> {
        self.eigenvalues.get(1).copied()
    }

    pub(crate) fn norm(&self) -> f64 {
        (0..self.matrix.rows())
            .flat_map(|i| self.matrix.row(i))
            .copied()
            .fold(0.0, f64::hypot)
    }
}

/// First largest-magnitude component positive for a new mode. Follow the
/// previous orientation whenever the overlap resolves its sign.
pub fn orient_mode(mode: &mut [f64], previous: Option<&[f64]>) -> Result<(), MathError> {
    if mode.is_empty() || previous.is_some_and(|p| p.len() != mode.len()) {
        return Err(MathError::Dimension);
    }
    if !mode
        .iter()
        .chain(previous.unwrap_or_default())
        .all(|v| v.is_finite())
    {
        return Err(MathError::NonFinite);
    }
    let pivot = mode
        .iter()
        .copied()
        .fold(0.0_f64, |a, b| if b.abs() > a.abs() { b } else { a });
    if pivot == 0.0 {
        return Err(MathError::InvalidInput);
    }
    let overlap = previous.map_or(0.0, |p| dot(mode, p));
    if overlap < 0.0 || (overlap == 0.0 && pivot < 0.0) {
        for v in mode {
            *v = -*v;
        }
    }
    Ok(())
}

/// Borrow the scan declaration from the compiled layout without copying nodes.
#[derive(Debug, Clone, Copy)]
pub struct SpinodalDeclaration<'a> {
    pub density_guess: f64,
    pub mode_guess: &'a [f64],
    pub density_nodes: &'a [f64],
}
impl<'a> TryFrom<&'a Condition> for SpinodalDeclaration<'a> {
    type Error = Failure;
    fn try_from(value: &'a Condition) -> Result<Self, Failure> {
        match value {
            Condition::Spinodal {
                density_guess,
                mode_guess,
                density_nodes,
            } => Ok(Self {
                density_guess: *density_guess,
                mode_guess,
                density_nodes,
            }),
            _ => Err(Failure::Shape("spinodal condition required")),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct SpinodalBracket {
    pub lower: f64,
    pub upper: f64,
    pub lower_eigenvalue: f64,
    pub upper_eigenvalue: f64,
}

#[derive(Debug, Clone)]
pub struct SpinodalSearch {
    pub brackets: Vec<SpinodalBracket>,
    pub finite_limits: Vec<DensityDiagnosticPoint>,
    pub unresolved_densities: Vec<f64>,
    pub geometric_cap: f64,
    pub evaluation_order: DerivativeOrder,
    pub evaluations: usize,
    pub selected: Option<SpinodalBracket>,
    pub seed: Option<f64>,
    pub spectrum: Option<HelmholtzSpectrum>,
}

#[derive(Debug, Clone)]
pub struct SpinodalRecord {
    pub diagnostics: HelmholtzModeRecord,
    pub search: SpinodalSearch,
    pub normalized_null_residual: f64,
}

impl SpinodalRecord {
    pub fn new(diagnostics: HelmholtzModeRecord, search: SpinodalSearch) -> Self {
        let normalized_null_residual = diagnostics.null_residual / diagnostics.matrix_norm;
        Self {
            diagnostics,
            search,
            normalized_null_residual,
        }
    }

    pub fn accepted(&self, density: f64) -> bool {
        self.diagnostics.resolved()
            && self.normalized_null_residual <= EQUILIBRIUM_ROW_RESIDUAL.value
            && self.search.seed.is_some()
            && self
                .search
                .selected
                .is_some_and(|b| (b.lower..=b.upper).contains(&density))
    }
}

/// Scan connected nodes and refine the nearest crossing in log density.
/// A carried crossing must keep its orientation and overlap its old bracket.
/// No selection or a failed refinement leaves the scan evidence and no seed.
pub fn scan_spinodal_brackets(
    model: &HelmholtzModel,
    temperature: f64,
    x: &[f64],
    declared: SpinodalDeclaration<'_>,
    carried: Option<(&SpinodalSearch, f64)>,
    controls: JacobiControls,
) -> Result<SpinodalSearch, Failure> {
    let anchor = carried.map_or(declared.density_guess, |(_, rho)| rho);
    let nodes = declared.density_nodes;
    if x.len() < 2
        || !positive(anchor)
        || !positive(declared.density_guess)
        || nodes.len() < 2
        || !nodes.iter().copied().all(positive)
        || nodes.windows(2).any(|w| w[0] >= w[1])
        || !x.iter().copied().all(positive)
        || (!declared.mode_guess.is_empty()
            && (declared.mode_guess.len() != x.len()
                || !declared.mode_guess.iter().all(|v| v.is_finite())))
    {
        return Err(Failure::Shape("invalid spinodal scan"));
    }
    let cap = model.molar_density_upper_bound(temperature, x)?;
    let mut out = SpinodalSearch {
        brackets: vec![],
        finite_limits: vec![],
        unresolved_densities: vec![],
        geometric_cap: cap,
        evaluation_order: DerivativeOrder::Hessian,
        evaluations: 0,
        selected: None,
        seed: None,
        spectrum: None,
    };
    let previous = carried
        .and_then(|(scan, _)| scan.spectrum.as_ref())
        .map(|s| s.mode.as_slice())
        .or_else(|| (!declared.mode_guess.is_empty()).then_some(declared.mode_guess));
    let sample = |out: &mut SpinodalSearch, rho: f64, lower: f64| -> Option<HelmholtzSpectrum> {
        out.evaluations += 1;
        let at = if rho >= cap {
            Err(Failure::Domain("density outside packing domain".into()))
        } else {
            model.evaluate(temperature, 1.0 / rho, x, out.evaluation_order)
        };
        let result = at.and_then(|h| {
            HelmholtzSpectrum::from_hessian(&h, x, x, previous, controls)
                .map_err(|e| Failure::Domain(format!("spinodal eigensolve: {e:?}")))
        });
        match result {
            Ok(s) => Some(s),
            Err(e) => {
                out.finite_limits.push(DensityDiagnosticPoint {
                    lower,
                    upper: rho,
                    molar_density: rho,
                    cause: e.to_string(),
                    stop: "hessian_unavailable".into(),
                    ..Default::default()
                });
                None
            }
        }
    };
    let mut last: Option<(f64, f64)> = None;
    for &rho in nodes {
        let Some(at) = sample(&mut out, rho, last.map_or(f64::NAN, |(r, _)| r)) else {
            last = None;
            continue;
        };
        let value = at.lowest_eigenvalue();
        if value.abs() <= at.band {
            out.unresolved_densities.push(rho);
            continue;
        }
        if let Some((lower, lower_eigenvalue)) = last
            && lower_eigenvalue.is_sign_negative() != value.is_sign_negative()
        {
            out.brackets.push(SpinodalBracket {
                lower,
                upper: rho,
                lower_eigenvalue,
                upper_eigenvalue: value,
            });
        }
        last = Some((rho, value));
    }
    let mut distance = f64::INFINITY;
    for &b in &out.brackets {
        let mid = (b.lower * b.upper).sqrt();
        if let Some((prior, _)) = carried {
            let Some(old) = prior.selected else { continue };
            if old.lower_eigenvalue.is_sign_negative() != b.lower_eigenvalue.is_sign_negative()
                || b.lower > old.upper
                || b.upper < old.lower
                || out.finite_limits.iter().any(|gap| {
                    gap.upper >= anchor.min(mid)
                        && (!gap.lower.is_finite() || gap.lower <= anchor.max(mid))
                })
            {
                continue;
            }
        }
        let delta = (mid / anchor).ln().abs();
        if delta < distance {
            distance = delta;
            out.selected = Some(b);
        }
    }
    if let Some(b) = out.selected {
        let (mut lo, mut hi) = (b.lower, b.upper);
        for _ in 0..DENSITY_MAX_ITERATIONS.value as usize {
            let mid = (lo * hi).sqrt();
            let Some(at) = sample(&mut out, mid, lo) else {
                out.seed = None;
                out.spectrum = None;
                break;
            };
            let value = at.lowest_eigenvalue();
            let done = value.abs() <= at.band || mid == lo || mid == hi;
            out.seed = Some(mid);
            out.spectrum = Some(at);
            if done {
                break;
            }
            if value.is_sign_negative() == b.lower_eigenvalue.is_sign_negative() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
    }
    Ok(out)
}
