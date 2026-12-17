//! Feed basis and units at the boundary between physical and solver coordinates.
use crate::layout::Layout;
use crate::nlp::Dual;
use crate::problem::{
    DeclaredError, Feed, FeedKind, Result, Species, Tolerances, nonnegative, positive, require,
};

fn mass(species: &Species) -> Result<f64> {
    species
        .molar_mass_kg_per_mol
        .filter(|m| positive(*m))
        .ok_or_else(|| {
            DeclaredError::InvalidInput(format!("missing or invalid molar mass for {}", species.id))
        })
}

/// Resolve mol amounts. Fraction bases are one mol and one kg respectively.
pub fn resolve_feed(species: &[Species], feed: &Feed, tolerance: &Tolerances) -> Result<Vec<f64>> {
    let mut n = feed.values.clone();
    require(
        n.len() == species.len() && !n.is_empty() && n.iter().copied().all(nonnegative),
        "invalid feed width or values",
    )?;
    require(
        nonnegative(tolerance.composition_sum),
        "invalid composition tolerance",
    )?;
    if matches!(feed.kind, FeedKind::MoleFractions | FeedKind::MassFractions) {
        require(
            (n.iter().sum::<f64>() - 1.0).abs() <= tolerance.composition_sum,
            if feed.kind == FeedKind::MoleFractions {
                "mole fractions must sum to one"
            } else {
                "mass fractions must sum to one"
            },
        )?;
    }
    match feed.kind {
        FeedKind::MoleFractions | FeedKind::Amounts => {}
        FeedKind::MassFractions => {
            for (v, s) in n.iter_mut().zip(species) {
                *v /= mass(s)?;
            }
        }
        FeedKind::Molalities => {
            require(
                !feed.solvent.is_empty() && positive(feed.solvent_mass_kg),
                "invalid solvent mass or missing solvent",
            )?;
            let mut solvent = vec![false; n.len()];
            let mut kg = 0.0;
            for &i in &feed.solvent {
                require(i < n.len() && !solvent[i], "invalid solvent set")?;
                solvent[i] = true;
                if n[i] > 0.0 {
                    kg += n[i] * mass(&species[i])?;
                }
            }
            if kg == 0.0 {
                let i = feed.solvent[0];
                require(
                    feed.solvent.len() == 1 && n[i] == 0.0,
                    "missing relative solvent amounts",
                )?;
                n[i] = feed.solvent_mass_kg / mass(&species[i])?;
                kg = feed.solvent_mass_kg;
            }
            require(positive(kg), "invalid solvent weight")?;
            for (v, is_solvent) in n.iter_mut().zip(solvent) {
                *v *= if is_solvent {
                    feed.solvent_mass_kg / kg
                } else {
                    feed.solvent_mass_kg
                };
            }
        }
    }
    require(positive(n.iter().sum()), "invalid resolved feed total")?;
    Ok(n)
}

// Error-free two-sum expansion of integer-charge products and their FMA residuals.
// A rounded dot equal to zero cannot certify an exactly neutral addition.
pub(crate) fn neutral(species: &[Species], n: &[f64]) -> bool {
    let mut terms = Vec::<f64>::new();
    for (s, &value) in species.iter().zip(n) {
        let z = f64::from(s.charge);
        let product = z * value;
        for mut x in [z.mul_add(value, -product), product] {
            let mut next = Vec::new();
            for y in terms {
                let sum = x + y;
                let b = sum - x;
                let error = (x - (sum - b)) + (y - b);
                if error != 0.0 {
                    next.push(error);
                }
                x = sum;
            }
            if x != 0.0 {
                next.push(x);
            }
            terms = next;
        }
    }
    terms.is_empty()
}

pub(crate) fn check_composition(species: &[Species], x: &[f64], tol: f64) -> Result<()> {
    require(
        x.len() == species.len()
            && x.iter().copied().all(nonnegative)
            && (x.iter().sum::<f64>() - 1.0).abs() <= tol,
        "invalid mole fractions",
    )?;
    let charge = species
        .iter()
        .zip(x)
        .map(|(s, v)| f64::from(s.charge) * v)
        .sum::<f64>();
    if charge.abs() <= tol {
        Ok(())
    } else {
        use epcsaft_core::convergence::optional_number;
        Err(DeclaredError::InvalidInput(format!(
            "non-electroneutral composition: charge sum {}; expected 0 within {}",
            optional_number(Some(charge)),
            optional_number(Some(tol))
        )))
    }
}

/// Return normalized mole fractions and total mol after removing the admitted
/// rounding excess of the more abundant charge sign.
pub fn feed_inventory(
    species: &[Species],
    feed: &Feed,
    tolerance: &Tolerances,
) -> Result<(Vec<f64>, f64)> {
    let mut n = resolve_feed(species, feed, tolerance)?;
    let mut total = n.iter().sum::<f64>();
    let mut x: Vec<_> = n.iter().map(|v| v / total).collect();
    check_composition(species, &x, tolerance.composition_sum).map_err(|e| match e {
        DeclaredError::InvalidInput(detail) => {
            DeclaredError::InvalidInput(format!("feed carries net z: {detail}"))
        }
        other => other,
    })?;
    let mut positive_charge = 0.0;
    let mut negative_charge = 0.0;
    for (s, v) in species.iter().zip(&n) {
        let z = f64::from(s.charge);
        if z > 0.0 {
            positive_charge += z * v;
        } else {
            negative_charge -= z * v;
        }
    }
    require(
        positive_charge.is_finite() && negative_charge.is_finite(),
        "charge inventory overflow",
    )?;
    if positive_charge != negative_charge && !neutral(species, &n) {
        let scale = positive_charge.min(negative_charge) / positive_charge.max(negative_charge);
        for (s, v) in species.iter().zip(&mut n) {
            if s.charge != 0 && (s.charge > 0) == (positive_charge > negative_charge) {
                *v *= scale;
            }
        }
        total = n.iter().sum();
        require(positive(total), "empty neutral feed")?;
        for (y, v) in x.iter_mut().zip(n) {
            *y = v / total;
        }
    }
    Ok((x, total))
}

pub fn feed_composition(
    species: &[Species],
    feed: &Feed,
    tolerance: &Tolerances,
) -> Result<Vec<f64>> {
    Ok(feed_inventory(species, feed, tolerance)?.0)
}

/// Positive diagonal C for q = C x, and units for persisting optimizer multipliers.
#[derive(Clone, Debug)]
pub struct Chart {
    diagonal: Vec<f64>,
    unit: Vec<f64>,
    constraints: usize,
    objective_scale: f64,
}

impl Chart {
    pub fn new(
        layout: &Layout,
        start: &[f64],
        total_mol: f64,
        physical_amounts: bool,
    ) -> Result<Self> {
        require(
            positive(total_mol) && positive(total_mol.recip()),
            "invalid feed scale",
        )?;
        require(
            start.len() == layout.optimizer_size() && start.iter().all(|v| v.is_finite()),
            "invalid chart start",
        )?;
        let mut diagonal = vec![1.0; start.len()];
        let mut unit = diagonal.clone();
        for i in layout.free_amounts() {
            unit[i] = total_mol;
            if !layout.feasibility() && !physical_amounts {
                diagonal[i] = start[i].max(layout.policy().phase_disappearance_amount * total_mol);
            }
        }
        if let Some(i) = layout.prescribed_pressure() {
            diagonal[i] = start[i];
        }
        require(
            diagonal.iter().copied().all(positive),
            "invalid chart scale",
        )?;
        Ok(Self {
            diagonal,
            unit,
            constraints: layout.constraint_rows().count(),
            objective_scale: total_mol.recip(),
        })
    }
    pub fn diagonal(&self) -> &[f64] {
        &self.diagonal
    }
    pub fn objective_scale(&self) -> f64 {
        self.objective_scale
    }
    pub fn physical(&self, x: &[f64]) -> Result<Vec<f64>> {
        self.transform(x, false)
    }
    pub fn solver(&self, q: &[f64]) -> Result<Vec<f64>> {
        self.transform(q, true)
    }

    fn transform(&self, point: &[f64], inverse: bool) -> Result<Vec<f64>> {
        require(point.len() == self.diagonal.len(), "chart width mismatch")?;
        let values: Vec<_> = point
            .iter()
            .zip(&self.diagonal)
            .map(|(v, c)| if inverse { v / c } else { v * c })
            .collect();
        require(
            values.iter().all(|v| v.is_finite()),
            "nonfinite coordinates",
        )?;
        Ok(values)
    }

    /// The backend returns z_x. Divide by C to obtain z_q before persisting a unit z_q.
    pub fn persist_dual(&self, solver: &Dual) -> Result<Dual> {
        self.dual(solver, false)
    }
    pub fn warm_dual(&self, persisted: &Dual) -> Result<Dual> {
        self.dual(persisted, true)
    }
    fn dual(&self, input: &Dual, inverse: bool) -> Result<Dual> {
        require(
            input.lambda.len() == self.constraints
                && input.z_l.len() == self.diagonal.len()
                && input.z_u.len() == self.diagonal.len(),
            "dual width mismatch",
        )?;
        let scale = |v: f64, factor: f64| if inverse { v / factor } else { v * factor };
        let mut out = input.clone();
        for v in &mut out.lambda {
            *v = scale(*v, self.objective_scale);
        }
        for bounds in [&mut out.z_l, &mut out.z_u] {
            for ((v, unit), c) in bounds.iter_mut().zip(&self.unit).zip(&self.diagonal) {
                let factor = self.objective_scale * unit / c;
                require(
                    positive(factor) && nonnegative(*v),
                    "invalid bound multiplier or scale",
                )?;
                *v = scale(*v, factor);
            }
        }
        require(
            out.lambda
                .iter()
                .chain(&out.z_l)
                .chain(&out.z_u)
                .all(|v| v.is_finite()),
            "nonfinite dual",
        )?;
        Ok(out)
    }
}
