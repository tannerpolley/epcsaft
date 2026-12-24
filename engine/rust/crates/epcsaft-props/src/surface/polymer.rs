//! Number-measure quadrature and explicit PC-SAFT polymer documents.
//! Masses and moments use the caller's declared mass unit throughout. Only
//! the materialized molecular records are converted to kg/mol.
use super::{ParameterDocument, ParameterEntry, build_parameters};
use crate::parameters::{invalid, positive, require};
use epcsaft_core::{
    Failure,
    math::{Matrix, RotationControls, symmetric_eigen},
};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, Failure>;
const ONE: &str = "dimensionless";

#[derive(Clone, Copy, Debug)]
pub enum Measure {
    Number,
    Weight,
}
#[derive(Clone, Copy, Debug)]
pub enum Distribution {
    Single {
        mass: f64,
    },
    SchulzZimm {
        mn: f64,
        dispersity: f64,
        nodes: usize,
    },
    SchulzFlory {
        mn: f64,
        nodes: usize,
    },
    GeometricSchulzFlory,
    LogNormal {
        median: f64,
        form: Measure,
        sigma: f64,
        nodes: usize,
    },
    Wesslau {
        median: f64,
        beta: f64,
        nodes: usize,
    },
}
#[derive(Clone, Copy, Debug)]
pub struct Moments {
    pub sum_x: f64,
    pub mn: f64,
    pub mw: f64,
    pub mz: f64,
}
#[derive(Clone, Debug)]
pub struct Spectrum {
    pub relative_residual: f64,
    pub orthogonality: f64,
    pub min_gap: Option<f64>,
    /// Smallest mass and absolute first-order uncertainty in the same unit.
    pub smallest_mass: f64,
    pub mass_error: f64,
    /// First-order relative sensitivity of the smallest weight to eigenvector error.
    pub tail_sensitivity: f64,
}
#[derive(Clone, Debug)]
pub struct NumberDistribution {
    pub masses: Vec<f64>,
    pub x: Vec<f64>,
    pub w: Vec<f64>,
    pub moments: Moments,
    pub spectrum: Option<Spectrum>,
}

fn sum(values: impl Iterator<Item = f64>) -> f64 {
    let (mut total, mut error) = (0., 0.);
    for value in values {
        let y = value - error;
        let next = total + y;
        error = (next - total) - y;
        total = next;
    }
    total
}
impl NumberDistribution {
    /// Explicit support, including repeated masses for split-equivalence tests.
    pub fn new(masses: Vec<f64>, x: Vec<f64>) -> Result<Self> {
        require(
            !x.is_empty() && x.len() == masses.len(),
            "invalid number distribution",
        )?;
        require(
            masses.iter().copied().all(positive),
            "nonpositive or nonfinite node mass",
        )?;
        require(
            x.iter().copied().all(positive),
            "nonpositive or underflowed number weight",
        )?;
        let mut nodes: Vec<_> = masses.into_iter().zip(x).collect();
        nodes.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (masses, x): (Vec<_>, Vec<_>) = nodes.into_iter().unzip();
        let scale = masses[masses.len() - 1];
        let moment = |p| {
            sum(masses
                .iter()
                .zip(&x)
                .map(|(&m, &x)| x * (m / scale).powi(p)))
        };
        let [sum_x, s1, s2, s3] = [0, 1, 2, 3].map(moment);
        require(
            (sum_x - 1.).abs() <= super::COMPOSITION_SUM_TOLERANCE,
            "number weights must sum to one",
        )?;
        let moments = Moments {
            sum_x,
            mn: scale * (s1 / sum_x),
            mw: scale * (s2 / s1),
            mz: scale * (s3 / s2),
        };
        require(
            [moments.mn, moments.mw, moments.mz]
                .into_iter()
                .all(positive),
            "unresolved mass moment",
        )?;
        let w: Vec<_> = masses
            .iter()
            .zip(&x)
            .map(|(&m, &x)| x * (m / scale) / s1)
            .collect();
        require(w.iter().copied().all(positive), "underflowed mass weight")?;
        Ok(Self {
            masses,
            x,
            w,
            moments,
            spectrum: None,
        })
    }
}

pub fn quadrature(distribution: &Distribution) -> Result<NumberDistribution> {
    use Distribution::*;
    match *distribution {
        Single { mass } => NumberDistribution::new(vec![mass], vec![1.]),
        GeometricSchulzFlory => Err(invalid("discrete geometric Schulz-Flory is unsupported")),
        SchulzFlory { mn, nodes } => quadrature(&SchulzZimm {
            mn,
            dispersity: 2.,
            nodes,
        }),
        SchulzZimm {
            mn,
            dispersity,
            nodes,
        } => {
            require(positive(mn), "invalid number-average mass")?;
            require(
                dispersity.is_finite() && dispersity > 1.,
                "Schulz-Zimm dispersity must exceed one",
            )?;
            let d = dispersity - 1.; // 1/k
            let shift = f64::from(d < 1.);
            gauss(
                nodes,
                |j| 1. - shift + 2. * j * d,
                |j| ((j + 1.) * d).sqrt() * (1. + j * d).sqrt(),
                |l| mn * (l + shift),
                |_, error| mn * error,
            )
        }
        Wesslau {
            median,
            beta,
            nodes,
        } => {
            require(beta.is_finite() && beta >= 0., "invalid Wesslau beta")?;
            quadrature(&LogNormal {
                median,
                form: Measure::Weight,
                sigma: beta / std::f64::consts::SQRT_2,
                nodes,
            })
        }
        LogNormal {
            median,
            form,
            sigma,
            nodes,
        } => {
            require(positive(median), "invalid log-normal median")?;
            require(sigma.is_finite() && sigma >= 0., "invalid log-normal sigma")?;
            let mu = median.ln()
                - match form {
                    Measure::Number => 0.,
                    Measure::Weight => sigma * sigma,
                };
            gauss(
                nodes,
                |_| 0.,
                |j| (j + 1.).sqrt(),
                |z| (mu + sigma * z).exp(),
                |m, error| m * sigma * error,
            )
        }
    }
}

fn gauss(
    n: usize,
    diagonal: impl Fn(f64) -> f64,
    off: impl Fn(f64) -> f64,
    mass: impl Fn(f64) -> f64,
    uncertainty: impl Fn(f64, f64) -> f64,
) -> Result<NumberDistribution> {
    require(
        n > 0
            && n.checked_mul(n)
                .is_some_and(|size| size <= isize::MAX as usize / size_of::<f64>()),
        "invalid quadrature node count",
    )?;
    let j = Matrix::from_fn(n, n, |a, b| match a.abs_diff(b) {
        0 => diagonal(a as f64),
        1 => off(a.min(b) as f64),
        _ => 0.,
    });
    let (lambda, v) = symmetric_eigen(
        &j,
        RotationControls {
            tolerance: f64::EPSILON,
            max_sweeps: 64,
        },
    )
    .map_err(|e| invalid(format!("quadrature eigen solve failed: {e:?}")))?;
    let (mut norm, mut residual, mut orthogonality) = (0_f64, 0_f64, 0_f64);
    let mut error = vec![0_f64; n];
    for i in 0..n {
        for k in 0..n {
            norm = norm.hypot(j[(i, k)]);
            let product =
                sum((i.saturating_sub(1)..=(i + 1).min(n - 1)).map(|a| j[(i, a)] * v[(a, k)]));
            let defect = product - v[(i, k)] * lambda[k];
            residual = residual.hypot(defect);
            error[k] = error[k].hypot(defect);
            orthogonality =
                orthogonality.hypot(sum((0..n).map(|a| v[(a, i)] * v[(a, k)])) - f64::from(i == k));
        }
    }
    let min_gap = lambda.windows(2).map(|l| l[1] - l[0]).reduce(f64::min);
    let smallest_mass = mass(lambda[0]);
    // For unit eigenvectors each column residual bounds distance to the
    // spectrum. Adjacent eigenvalue uncertainty intervals must be disjoint.
    let mass_error = uncertainty(smallest_mass, error[0]);
    let resolved = lambda
        .windows(2)
        .zip(error.windows(2))
        .all(|(l, e)| l[1] - l[0] > e[0] + e[1]);
    require(
        smallest_mass > mass_error && resolved,
        "unresolved quadrature node",
    )?;
    let mut result = NumberDistribution::new(
        lambda.into_iter().map(mass).collect(),
        v.row(0).iter().map(|x| x * x).collect(),
    )?;
    let tail = result.x.iter().copied().fold(1., f64::min);
    result.spectrum = Some(Spectrum {
        relative_residual: if norm == 0. { 0. } else { residual / norm },
        orthogonality,
        min_gap,
        smallest_mass,
        mass_error,
        tail_sensitivity: min_gap.map_or(0., |gap| 2. * residual / gap / tail.sqrt()),
    });
    Ok(result)
}

/// The template names the parent and partners. Parent site counts are per
/// repeat. Its molar mass and segment count are replaced at each node.
pub struct PolymerSpec {
    pub template: ParameterDocument,
    pub parent: String,
    pub mass_unit: String,
    pub segments_per_mass: Option<(f64, String)>,
    pub repeat_mass: Option<f64>,
}
#[derive(Debug)]
pub struct PolymerExpansion {
    pub document: ParameterDocument,
    pub original: NumberDistribution,
    pub nodes: NumberDistribution,
}
impl PolymerSpec {
    fn repeats(&self, m: f64) -> Result<i32> {
        let repeat = self
            .repeat_mass
            .ok_or_else(|| invalid("associating polymer requires repeat mass"))?;
        require(
            positive(repeat) && m >= repeat,
            "invalid repeat mass or node below one repeat",
        )?;
        // f64::round resolves half ties away from zero.
        let r = (m / repeat).round();
        require(r <= i32::MAX as f64, "site multiplicity overflow")?;
        Ok(r as i32)
    }
    fn position(&self) -> Result<usize> {
        self.template
            .component_ids
            .iter()
            .position(|id| id == &self.parent)
            .ok_or_else(|| invalid("unknown polymer parent"))
    }
}

pub fn build_polymer(spec: &PolymerSpec, distribution: &Distribution) -> Result<PolymerExpansion> {
    let original = quadrature(distribution)?;
    let parent = spec.position()?;
    if !spec.template.site_component.contains(&(parent as i32)) {
        return expand_polymer(spec, &original);
    }
    let mut merged = BTreeMap::<i32, Vec<f64>>::new();
    for (&m, &x) in original.masses.iter().zip(&original.x) {
        merged.entry(spec.repeats(m)?).or_default().push(x);
    }
    let repeat = spec.repeat_mass.unwrap();
    let (masses, x) = merged
        .into_iter()
        .map(|(r, weights)| (f64::from(r) * repeat, sum(weights.into_iter())))
        .unzip();
    let mut result = expand_polymer(spec, &NumberDistribution::new(masses, x)?)?;
    result.original = original;
    Ok(result)
}

fn add(d: &mut ParameterDocument, field: &str, index: &[usize], magnitude: f64, unit: &str) {
    d.entries.push(ParameterEntry {
        identity: format!("{field}/{index:?}"),
        field: field.into(),
        index: index.to_vec(),
        magnitude,
        unit: unit.into(),
    })
}

/// Expand already rounded, ordered support without merging coincident nodes.
pub fn expand_polymer(spec: &PolymerSpec, nodes: &NumberDistribution) -> Result<PolymerExpansion> {
    let p = spec.position()?;
    let src = &spec.template;
    let mut support = NumberDistribution::new(nodes.masses.clone(), nodes.x.clone())?;
    support.spectrum = nodes.spectrum.clone();
    let n = support.x.len();
    let (s, unit) = spec
        .segments_per_mass
        .as_ref()
        .ok_or_else(|| invalid("missing m/M"))?;
    let scale = match unit.as_str() {
        "mol/g" => 1000. * s,
        "mol/kg" => *s,
        _ => return Err(invalid("incompatible m/M unit")),
    };
    let divisor = match spec.mass_unit.as_str() {
        "g/mol" => 1000.,
        "kg/mol" => 1.,
        _ => return Err(invalid("incompatible mass unit")),
    };
    require(positive(scale), "invalid m/M")?;
    if let Some(rep) = spec.repeat_mass {
        require(
            positive(rep) && support.masses[0] >= rep,
            "invalid repeat mass or node below one repeat",
        )?;
    }
    let mut ids: BTreeSet<_> = src.component_ids.iter().cloned().collect();
    require(
        ids.len() == src.component_ids.len() && !spec.parent.is_empty(),
        "duplicate component ID",
    )?;
    let mut d = src.clone();
    d.component_ids.clear();
    d.entries.clear();
    d.site_ids.clear();
    d.site_component.clear();
    d.site_multiplicity.clear();
    let mut components = Vec::new();
    for (c, id) in src.component_ids.iter().enumerate() {
        let start = d.component_ids.len();
        if c == p {
            for i in 0..n {
                let name = format!("{id}__p{i}");
                require(ids.insert(name.clone()), "pseudo-component ID collision")?;
                d.component_ids.push(name);
                let m = support.masses[i] / divisor;
                add(&mut d, "molar_mass", &[start + i], m, "kilogram / mole");
                add(&mut d, "segment_count", &[start + i], scale * m, ONE);
            }
        } else {
            d.component_ids.push(id.clone())
        }
        components.push(start..d.component_ids.len());
    }
    require(
        src.site_ids.len() == src.site_component.len()
            && src.site_ids.len() == src.site_multiplicity.len(),
        "invalid site lists",
    )?;
    let mut sites = Vec::new();
    for (a, &c) in src.site_component.iter().enumerate() {
        let c = c as usize;
        let start = d.site_ids.len();
        for (i, b) in components
            .get(c)
            .ok_or_else(|| invalid("invalid site owner"))?
            .clone()
            .enumerate()
        {
            let mut count = src.site_multiplicity[a];
            if c == p {
                let m = support.masses[i];
                let r = spec.repeats(m)?;
                require(
                    m == f64::from(r) * spec.repeat_mass.unwrap(),
                    "post-merge mass must be an integer repeat",
                )?;
                count = count
                    .checked_mul(r)
                    .ok_or_else(|| invalid("site multiplicity overflow"))?;
            }
            let name = src.site_ids[a]
                .strip_prefix(&format!("{}/", src.component_ids[c]))
                .unwrap_or(&src.site_ids[a]);
            d.site_ids.push(format!("{}/{name}", d.component_ids[b]));
            d.site_component.push(b as i32);
            d.site_multiplicity.push(count);
        }
        sites.push(start..d.site_ids.len());
    }
    for e in &src.entries {
        let mut copy = |index: Vec<usize>| {
            d.entries.push(ParameterEntry {
                identity: format!("{}/{index:?}", e.identity),
                index,
                ..e.clone()
            });
        };
        match (e.field.as_str(), e.index.as_slice()) {
            ("molar_mass" | "segment_count", [i]) if *i == p => (),
            ("dipole_moment" | "quadrupole_moment", [i]) if *i == p && e.magnitude != 0. => {
                return Err(invalid("polar polymer unsupported"));
            }
            (
                "charge_number"
                | "segment_count"
                | "molar_mass"
                | "sigma_constant"
                | "dispersion_energy_over_k"
                | "dipole_moment"
                | "dipole_count"
                | "quadrupole_moment"
                | "quadrupole_count",
                [i],
            ) => {
                for a in components
                    .get(*i)
                    .ok_or_else(|| invalid("invalid component index"))?
                    .clone()
                {
                    copy(vec![a])
                }
            }
            (kind, [i, j]) => {
                let map = match kind {
                    "k_ij"
                    | "l_ij"
                    | "k_ij_reciprocal_temperature_slope"
                    | "k_ij_reference_temperature"
                    | "no_cross_association" => &components,
                    "association_energy_over_k" | "association_volume" => &sites,
                    _ => return Err(invalid(format!("unsupported polymer pair record {kind}"))),
                };
                let first = map.get(*i).ok_or_else(|| invalid("invalid pair index"))?;
                let second = map.get(*j).ok_or_else(|| invalid("invalid pair index"))?;
                // Cartesian product includes both A_i-B_j and A_j-B_i.
                for a in first.clone() {
                    for b in second.clone() {
                        if i != j || a <= b {
                            copy(vec![a, b])
                        }
                    }
                }
            }
            _ => return Err(invalid(format!("unsupported polymer record {}", e.field))),
        }
    }
    let has_l = src.entries.iter().any(|e| e.field == "l_ij");
    for a in components[p].clone() {
        for b in a + 1..components[p].end {
            add(&mut d, "k_ij", &[a, b], 0., ONE);
            if has_l {
                add(&mut d, "l_ij", &[a, b], 0., ONE);
            }
        }
    }
    build_parameters(&d)?;
    Ok(PolymerExpansion {
        document: d,
        original: support.clone(),
        nodes: support,
    })
}

#[derive(Clone, Debug)]
pub struct SegmentFraction {
    pub id: String,
    pub z: f64,
    pub sigma_angstrom: f64,
    pub epsilon_over_k: f64,
}
#[derive(Clone, Debug)]
pub struct BondFraction {
    pub first: String,
    pub second: String,
    pub fraction: f64,
}
/// The parent supplies its fixed mass, charge and optional explicit site
/// topology. All sites belong to the one declared functional row.
pub struct CopolymerSpec {
    pub parent: ParameterDocument,
    pub m: f64,
    pub rows: Vec<SegmentFraction>,
    pub bonds: Vec<BondFraction>,
    pub associating_row: Option<String>,
}
pub struct Copolymer {
    pub document: ParameterDocument,
    pub row_ids: Vec<String>,
}

fn normalized(values: impl Iterator<Item = f64>) -> bool {
    // Compensated addition of nonnegative fractions, allowing rounding of
    // individual inputs and of the final sum.
    let total = sum(values);
    let input_error = total * f64::EPSILON;
    (total - 1.).abs() <= input_error + f64::EPSILON
}

pub fn build_copolymer(spec: &CopolymerSpec) -> Result<Copolymer> {
    let mut d = spec.parent.clone();
    require(
        d.component_ids.len() == 1 && !d.component_ids[0].is_empty(),
        "expected one copolymer parent",
    )?;
    require(
        spec.m.is_finite() && spec.m >= 1.,
        "copolymer requires m >= 1",
    )?;
    require(
        d.entries.iter().all(|e| {
            matches!(
                e.field.as_str(),
                "molar_mass" | "charge_number" | "association_energy_over_k" | "association_volume"
            )
        }),
        "unexpected copolymer parent field",
    )?;
    let mut ids = BTreeMap::new();
    let mut row_ids = Vec::new();
    for row in &spec.rows {
        require(
            !row.id.is_empty()
                && ids
                    .insert(&row.id, (row.z > 0.).then_some(row_ids.len()))
                    .is_none(),
            "invalid or duplicate row ID",
        )?;
        require(
            row.z.is_finite()
                && row.z >= 0.
                && positive(row.sigma_angstrom)
                && row.epsilon_over_k.is_finite()
                && row.epsilon_over_k >= 0.,
            "invalid segment fraction, size or energy",
        )?;
        if row.z == 0. {
            continue;
        }
        let ix = [row_ids.len(), 0];
        row_ids.push(row.id.clone());
        add(&mut d, "group_m", &ix, spec.m * row.z, ONE);
        add(&mut d, "group_occurrences", &ix, 1., ONE);
        add(&mut d, "group_sigma", &ix, row.sigma_angstrom, "angstrom");
        add(&mut d, "group_epsilon", &ix, row.epsilon_over_k, "kelvin");
        add(&mut d, "group_dipole", &ix, 0., "debye");
    }
    require(
        normalized(spec.rows.iter().map(|r| r.z)),
        "segment fractions must sum to one",
    )?;
    let active = |id: &String| {
        ids.get(id)
            .copied()
            .flatten()
            .ok_or_else(|| invalid("unknown or inactive segment row"))
    };
    require(
        spec.associating_row.is_some() != d.site_component.is_empty(),
        "sites require one associating row",
    )?;
    if let Some(id) = &spec.associating_row {
        let row = active(id)?;
        for site in 0..d.site_component.len() {
            add(&mut d, "group_site", &[site, row], 1., ONE);
        }
    }
    let mut pairs = BTreeSet::new();
    for b in &spec.bonds {
        let ij = [active(&b.first)?, active(&b.second)?];
        require(
            ij[0] <= ij[1] && pairs.insert(ij),
            "duplicate or reversed bond pair",
        )?;
        require(
            b.fraction.is_finite() && b.fraction >= 0.,
            "invalid bond fraction",
        )?;
        add(&mut d, "group_bond", &ij, (spec.m - 1.) * b.fraction, ONE);
    }
    require(
        if spec.m == 1. {
            spec.bonds.is_empty()
        } else {
            normalized(spec.bonds.iter().map(|b| b.fraction))
        },
        "m = 1 requires no bonds, otherwise bond fractions must sum to one",
    )?;
    add(&mut d, "group_bond_count", &[], pairs.len() as f64, ONE);
    build_parameters(&d)?;
    Ok(Copolymer {
        document: d,
        row_ids,
    })
}
