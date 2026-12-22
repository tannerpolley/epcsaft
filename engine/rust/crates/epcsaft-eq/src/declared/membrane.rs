//! S11. Carriers are ordinary EOS species. Their charge is a readout,
//! never an additional term in the phase electroneutrality equation.
use super::*;
use crate::{
    compile::lu_controls,
    math::{FullPivLU, Matrix},
};
use epcsaft_core::{
    Scalar,
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as F},
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PressureOffset {
    Fixed(f64),
    Free { guess_pa: f64, volume_m3: f64 },
}
impl Default for PressureOffset {
    fn default() -> Self {
        Self::Fixed(0.)
    }
}
impl PressureOffset {
    pub fn seed_pa(self) -> f64 {
        match self {
            Self::Fixed(v) => v,
            Self::Free { guess_pa, .. } => guess_pa,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CompartmentSpec {
    pub offset: PressureOffset,
    pub confined_carriers: Vec<usize>,
}

pub fn phase_pressure<S: Scalar<Real = f64>>(base: S, offset: S) -> Result<S> {
    let p = base + offset;
    require(
        positive(base.center()) && positive(p.center()),
        "nonpositive compartment pressure",
    )?;
    Ok(p)
}

pub fn relative_pressure<S: Scalar>(reference_offset: S, offset: S) -> S {
    offset - reference_offset
}

pub fn pressure_work<S: Scalar>(pressure: S, volume_per_mol: S, t: S) -> S {
    pressure * volume_per_mol / (S::from_f64(R) * t)
}

pub fn volume_residual<S: Scalar>(amount: S, volume_per_mol: S, target_m3: S) -> S {
    amount * volume_per_mol / target_m3 - S::ONE
}

impl CompartmentSpec {
    pub fn confined_charge<S: Scalar>(&self, species: &[Species], feed: &[S]) -> Result<S> {
        require(feed.len() == species.len(), "carrier feed width")?;
        let mut q = S::ZERO;
        for &i in &self.confined_carriers {
            require(i < feed.len(), "carrier index")?;
            q += S::from_f64(f64::from(species[i].charge)) * feed[i];
        }
        Ok(q)
    }
    pub fn check_amount(
        &self,
        amount: f64,
        total_feed: f64,
        policy: &EquilibriumPolicy,
    ) -> Result<()> {
        require(
            positive(total_feed)
                && positive(amount)
                && amount / total_feed > policy.phase_disappearance_amount,
            if self.confined_carriers.is_empty() {
                "vanishing compartment"
            } else {
                "vanishing carrier compartment"
            },
        )
    }
}

/// One record per phase in topology order. ModelKind::Helmholtz requires an
/// explicit species parameter row at compilation (compile::check_model).
pub fn validate_compartments(
    topology: &DeclaredTopology,
    a: &DeclaredInputs,
    specs: &[CompartmentSpec],
) -> Result<()> {
    let (_, p) = topology.extension_state(a)?;
    let phases = topology.phases();
    require(
        topology.titrants.is_empty() && specs.len() == phases.len(),
        "expected one compartment per phase and no titrants",
    )?;
    let laws = || a.reactions.iter().chain(a.solids.iter().map(solid_law));
    let feed = resolve_feed(&a.species, &a.feed, &a.policy.tolerances)?;
    let mut carriers = HashSet::new();
    let mut fixed = 0;
    for (phase, spec) in phases.iter().zip(specs) {
        phase_pressure(p, spec.offset.seed_pa())?;
        match spec.offset {
            PressureOffset::Fixed(_) => fixed += 1,
            PressureOffset::Free { volume_m3, .. } => require(
                positive(volume_m3),
                "free pressure requires positive volume",
            )?,
        }
        for &i in &spec.confined_carriers {
            require(
                a.model == ModelKind::Helmholtz
                    && phase.kind == PhaseKind::Liquid
                    && phase.support.contains(&i)
                    && carriers.insert(i)
                    && a.species[i].charge != 0
                    && positive(feed[i])
                    && phases.iter().filter(|ph| ph.support.contains(&i)).count() == 1,
                "expected unique charged EOS carrier with positive feed confined to one liquid",
            )?;
            require(
                laws().all(|law| law.stoichiometry[i] == 0.),
                "reaction changes confined carrier inventory",
            )?;
            require(
                phase.support.iter().any(|&j| {
                    a.species[j].charge.signum() == -a.species[i].charge.signum()
                        && (feed[j] > 0. || laws().any(|law| law.stoichiometry[j] != 0.))
                }),
                "carrier has no countercharge",
            )?;
        }
    }
    require(
        fixed > 0,
        "at least one fixed compartment pressure is required",
    )?;
    if fixed < specs.len() {
        require(
            laws().all(|r| {
                r.reference
                    .is_none_or(|s| s.reference_pressure_pa.is_some_and(positive))
            }),
            "volume-constrained compartments require fixed-source standards",
        )?;
    }
    Ok(())
}

/// Independent local rows and liquid gauges in effective phase order.
#[derive(Clone, Debug, PartialEq)]
pub struct ChargeGauges {
    pub independent: Vec<usize>,
    pub gauges: Vec<usize>,
    shared: Vec<Vec<Vec<usize>>>,
}

impl ChargeGauges {
    /// Factor [B; Q] on supported species-phase amounts. A gauge is omitted
    /// only if its charge follows from the retained rows with zero RHS.
    /// Shared ions have identical B columns, so a dependency has equal
    /// coefficients across every edge of their connected component.
    pub fn analyze(
        phases: &[PhaseSpec],
        species: &[Species],
        b: &Matrix,
        feed: &[f64],
    ) -> Result<Self> {
        let n = species.len();
        require(
            b.cols() == n
                && feed.len() == n
                && feed.iter().copied().all(nonnegative)
                && positive(feed.iter().sum())
                && phases.iter().all(|p| p.support.iter().all(|&i| i < n)),
            "invalid charge analysis dimensions or feed",
        )?;
        let columns: Vec<_> = phases
            .iter()
            .enumerate()
            .flat_map(|(p, ph)| ph.support.iter().map(move |&i| (p, i)))
            .collect();
        let charged = |ph: &PhaseSpec| ph.support.iter().any(|&i| species[i].charge != 0);
        let mut independent = Vec::new();
        let mut gauges = Vec::new();
        let matrix = |rows: &[usize]| {
            Matrix::from_fn(b.rows() + rows.len(), columns.len(), |r, c| {
                let (p, i) = columns[c];
                if r < b.rows() {
                    b[(r, i)]
                } else if rows[r - b.rows()] == p {
                    f64::from(species[i].charge)
                } else {
                    0.
                }
            })
        };
        let factor = |m: &Matrix| {
            FullPivLU::factor(m, lu_controls(m)).map_err(|e| {
                DeclaredError::InvalidInput(format!("compartment balance rank: {e:?}"))
            })
        };
        require(
            factor(&matrix(&[]))?.rank() == b.rows(),
            "dependent effective conserved rows",
        )?;
        // Prefer the first positive liquid as gauge. Vapor rows are never omitted.
        let mut order: Vec<_> = (0..phases.len()).filter(|&p| charged(&phases[p])).collect();
        order.reverse();
        order.sort_by_key(|&p| phases[p].kind == PhaseKind::Liquid);
        for p in order {
            independent.push(p);
            let m = matrix(&independent);
            if factor(&m)?.rank() < m.rows() {
                require(
                    phases[p].kind == PhaseKind::Liquid
                        && phases[p].amount != AmountKind::Pinned(0.),
                    "no positive liquid charge gauge",
                )?;
                independent.pop();
                gauges.push(p);
            }
        }
        independent.sort_unstable();
        gauges.sort_unstable();
        let all = matrix(&[independent.as_slice(), gauges.as_slice()].concat());
        // Apply the ordinary unit-sum charge tolerance independently of
        // the supplied mol basis, including sub-micromole inventories.
        let total = feed.iter().sum::<f64>();
        let fractions: Vec<_> = feed.iter().map(|n| n / total).collect();
        let mut rhs = crate::stoichiometry::product(b, &fractions);
        rhs.resize(all.rows(), 0.);
        factor(&all)?.solve(&rhs).map_err(|_| {
            DeclaredError::InvalidInput("inconsistent component charge inventory".into())
        })?;
        require(
            independent.is_empty() || !gauges.is_empty(),
            "unresolved electrical gauge",
        )?;
        let shared = phases
            .iter()
            .map(|a| {
                phases
                    .iter()
                    .map(|b| {
                        a.support
                            .iter()
                            .copied()
                            .filter(|&i| species[i].charge != 0 && b.support.contains(&i))
                            .collect()
                    })
                    .collect()
            })
            .collect();
        Ok(Self {
            independent,
            gauges,
            shared,
        })
    }

    /// EqID interphase_potential_equality. A positive shared mobile ion
    /// fixes the difference even when other components have separate gauges.
    pub fn voltage<S: Scalar<Real = f64>>(
        &self,
        t: S,
        phi: &[S],
        x: &[Vec<S>],
        a: usize,
        b: usize,
    ) -> Result<Option<S>> {
        let n = self.shared.len();
        require(
            positive(t.center()) && phi.len() == n && x.len() == n && a < n && b < n,
            "invalid compartment voltage state",
        )?;
        let positive_at = |p: usize, i: usize| x[p].get(i).is_some_and(|v| positive(v.center()));
        if a == b
            || !self.shared[a][b]
                .iter()
                .any(|&i| positive_at(a, i) && positive_at(b, i))
        {
            return Ok(None);
        }
        let v = -S::from_f64(R) * t * (phi[b] - phi[a]) / S::from_f64(F);
        require(v.is_finite(), "nonfinite compartment voltage")?;
        Ok(Some(v))
    }
}
