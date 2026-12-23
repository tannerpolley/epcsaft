//! Temperature-dependent segment geometry and density-independent moments.
use epcsaft_core::{
    Base, Failure, Jet, Parameters, Scalar,
    implicit::{ChartKind, Lanes},
    numerical_policy::CLOSE_PACKING_FRACTION,
    parameters::TemperatureLaw,
    physical_constants::{NUMBER_DENSITY_PER_ANGSTROM3, PI},
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Mode {
    #[default]
    Physical,
    Vacuum,
}

#[derive(Debug, Clone)]
pub struct Geometry<S> {
    pub t: S,
    pub rho: S,
    pub r: S,
    pub x: Vec<S>,
    pub sigma: Vec<S>,
    pub d: Vec<S>,
    pub m_moments: [S; 4],
    pub zeta: [S; 4],
    pub eta: S,
    pub mean_count: S,
    pub ratio: S,
    pub laws: Vec<S>,
    pub pathway_weights: Option<[S; 2]>,
    pub mode: Mode,
}
impl<S: Scalar> Default for Geometry<S> {
    fn default() -> Self {
        Self {
            t: S::ZERO,
            rho: S::ZERO,
            r: S::ZERO,
            x: vec![],
            sigma: vec![],
            d: vec![],
            m_moments: [S::ZERO; 4],
            zeta: [S::ZERO; 4],
            eta: S::ZERO,
            mean_count: S::ZERO,
            ratio: S::ZERO,
            laws: vec![],
            pathway_weights: None,
            mode: Mode::Physical,
        }
    }
}
pub struct SegmentView<'a, S>(&'a Parameters<S>);
pub fn segment_view<S>(p: &Parameters<S>) -> SegmentView<'_, S> {
    SegmentView(p)
}
impl<S: Scalar> SegmentView<'_, S> {
    pub fn grouped(&self) -> bool {
        self.0.fixed.groups.is_some()
    }
    pub fn size(&self) -> usize {
        self.0
            .fixed
            .groups
            .as_ref()
            .map_or(self.0.segment_count.len(), |g| g.rows.len())
    }
    pub fn owner(&self, i: usize) -> usize {
        self.0
            .fixed
            .groups
            .as_ref()
            .map_or(i, |g| g.rows[i].component)
    }
    pub fn count(&self, i: usize) -> S {
        self.0
            .fixed
            .groups
            .as_ref()
            .map_or_else(|| self.0.segment_count[i], |g| S::from_f64(g.rows[i].m))
    }
    pub fn energy(&self, i: usize) -> S {
        self.0.fixed.groups.as_ref().map_or_else(
            || self.0.dispersion_energy_over_k[i],
            |g| S::from_f64(g.rows[i].epsilon),
        )
    }
    pub fn site(&self, a: usize) -> usize {
        self.0.fixed.groups.as_ref().map_or_else(
            || self.0.fixed.site_component[a] as usize,
            |g| g.site_rows[a],
        )
    }
    pub fn bonds(&self) -> impl Iterator<Item = (usize, usize, S)> + '_ {
        let groups = self.0.fixed.groups.as_ref();
        (0..groups.map_or(self.size(), |g| g.bonds.len())).map(move |i| match groups {
            Some(g) => {
                let b = g.bonds[i];
                (b.first, b.second, S::from_f64(b.count))
            }
            None => (i, i, self.count(i) - S::ONE),
        })
    }
}

// Regrouping perturbs trace equilibrium and osmotic pressure cancellation.
// Retain transverse actions at zero amounts and bitwise labelled Hessians
// for ordinary neutral mixtures on the direct path.
pub(crate) fn local_support<S: Scalar>(x: &[S], p: &Parameters<S>) -> bool {
    x.len() > 3
        && x.iter().all(|v| v.center() != S::Real::ZERO)
        && (p.fixed.groups.is_some() || p.fixed.charge_number.iter().any(|&z| z != 0))
}

/// Packed state sweeps may omit T altogether or place it in a block.
/// A local temperature jet is valid only when all variation fits one axis.
#[derive(Clone, Copy)]
pub(crate) struct ThermalAxis {
    first: usize,
    second: Option<usize>,
}
impl ThermalAxis {
    pub(crate) fn of<S: Lanes>(t: &S, x: &[S], p: &Parameters<S>) -> Option<Self> {
        if !matches!(
            S::CHART,
            ChartKind::FirstChart | ChartKind::PartialStateChart | ChartKind::FullStateChart
        ) {
            return None;
        }
        if !local_support(x, p) {
            return None;
        }
        let i = (0..S::AXES)
            .find(|&i| t.get(S::first_lane(i)) != S::Real::ZERO)
            .unwrap_or(0);
        let axis = Self {
            first: S::first_lane(i),
            second: S::pair_lane(i, i),
        };
        axis.contains(t).then_some(axis)
    }
    pub(crate) fn contains<S: Lanes>(self, v: &S) -> bool {
        (1..S::COUNT)
            .all(|k| k == self.first || Some(k) == self.second || v.get(k) == S::Real::ZERO)
    }
    pub(crate) fn project<S: Lanes, const N: usize>(self, v: &S) -> Jet<S::Real, N> {
        let mut jet = Jet::constant(v.get(0));
        jet.set(1, v.get(self.first));
        if N == 4 {
            jet.set(2, v.get(self.first));
            if let Some(k) = self.second {
                jet.set(3, v.get(k));
            }
        }
        jet
    }
    pub(crate) fn expand<S: Lanes, const N: usize>(self, v: Jet<S::Real, N>) -> S {
        let mut result = S::constant(v.center());
        result.set(self.first, v.get(1));
        if let Some(k) = self.second {
            result.set(k, v.get(3));
        }
        result
    }
    /// x times a thermal coefficient. Include both cross terms on a raw
    /// diagonal, also when only the T,V columns are represented.
    pub(crate) fn product<S: Lanes, const N: usize>(self, x: &S, d: &Jet<S::Real, N>) -> S {
        let mut out = S::constant(x.get(0) * d.center());
        for k in 1..S::COUNT {
            out.set(k, x.get(k) * d.center());
        }
        out.set(self.first, out.get(self.first) + x.get(0) * d.get(1));
        if N == 4 {
            S::pairs(|k, i, j| {
                let a = S::first_lane(i);
                let b = S::first_lane(j);
                let mut v = out.get(k);
                if a == self.first {
                    v += x.get(b) * d.get(1);
                }
                if b == self.first {
                    v += x.get(a) * d.get(1);
                }
                if Some(k) == self.second {
                    v += x.get(0) * d.get(3);
                }
                out.set(k, v);
            });
        }
        out
    }
}

pub(crate) fn fixed<S: Lanes>(values: &[S]) -> bool {
    values
        .iter()
        .all(|v| (1..S::COUNT).fold(true, |zero, k| zero & (v.get(k) == S::Real::ZERO)))
}

pub(crate) fn fixed_segments<S: Lanes>(p: &Parameters<S>) -> bool {
    fixed(&p.segment_count)
        && fixed(&p.dispersion_energy_over_k)
        && fixed(&p.sigma_constant)
        && fixed(&p.sigma_term_amplitude)
        && fixed(&p.packing_diameter_angstrom)
}
pub(crate) fn live<S: Lanes>(s: S) -> bool {
    (0..S::COUNT).any(|i| s.get(i) != S::Real::ZERO)
}
pub fn molecular_ion<S>(p: &Parameters<S>, i: usize) -> bool {
    p.fixed.molecular_ion.get(i).is_some_and(|&v| v != 0)
}
fn fill_laws<S: Scalar>(t: S, p: &Parameters<S>, values: &mut Vec<S>) -> Result<(), Failure> {
    let f = &p.fixed;
    values.clear();
    values.resize(f.temperature_law_reference_k.len(), S::ZERO);
    for (i, &law) in f.temperature_law_term_law.iter().enumerate() {
        let l = law as usize;
        let reference = S::from_f64(
            *f.temperature_law_reference_k
                .get(l)
                .ok_or(Failure::Shape("temperature law index"))?,
        );
        let dt = t - reference;
        let basis = match f.temperature_law_term_power.get(i) {
            Some(-1) => S::ONE / t - S::ONE / reference,
            Some(0) => S::ONE,
            Some(1) => dt,
            Some(2) => dt * dt,
            Some(3) => dt * dt * dt,
            _ => return Err(Failure::Shape("temperature law power")),
        };
        values[l] += *p
            .temperature_law_coefficient
            .get(i)
            .ok_or(Failure::Shape("temperature law coefficient"))?
            * basis;
    }
    Ok(())
}
pub fn law_values<S: Scalar>(t: S, p: &Parameters<S>) -> Result<Vec<S>, Failure> {
    let mut v = vec![];
    fill_laws(t, p, &mut v)?;
    Ok(v)
}
pub fn law_value<S: Scalar>(
    target: TemperatureLaw,
    slot: usize,
    width: usize,
    laws: &[S],
    p: &Parameters<S>,
    t: S,
) -> Result<Option<S>, Failure> {
    law_value_ref(target, slot, width, laws, p, &t)
}
pub(crate) fn law_value_ref<S: Scalar>(
    target: TemperatureLaw,
    slot: usize,
    width: usize,
    laws: &[S],
    p: &Parameters<S>,
    t: &S,
) -> Result<Option<S>, Failure> {
    for &[owner, index, law] in &p.fixed.temperature_law_slot {
        if owner != target as i32 || index as usize != slot {
            continue;
        }
        let v = *laws
            .get(law as usize)
            .ok_or(Failure::Shape("temperature law slot"))?;
        if !v.is_finite()
            || match target {
                TemperatureLaw::Lij if S::Real::ENCLOSURE => {
                    v.center().partial_cmp(&S::Real::ONE) != Some(std::cmp::Ordering::Less)
                }
                TemperatureLaw::Lij => v.center() >= S::Real::ONE,
                TemperatureLaw::AssociationVolume | TemperatureLaw::AssociationEnergyOverK => {
                    v.center() < S::Real::ZERO
                }
                _ => false,
            }
        {
            return Err(Failure::Domain(format!(
                "{target:?} slot {slot} (width {width}) at T={:?}",
                t.center()
            )));
        }
        return Ok(Some(v));
    }
    Ok(None)
}
pub fn pair_correction<S: Scalar>(
    target: TemperatureLaw,
    i: usize,
    j: usize,
    t: S,
    p: &Parameters<S>,
    laws: &[S],
) -> Result<S, Failure> {
    pair_correction_ref(target, i, j, &t, p, laws)
}
pub(crate) fn pair_correction_ref<S: Scalar>(
    target: TemperatureLaw,
    i: usize,
    j: usize,
    t: &S,
    p: &Parameters<S>,
    laws: &[S],
) -> Result<S, Failure> {
    projected_correction(target, i, j, t, p, laws, |v| *v)
}

pub(crate) fn projected_correction<P: Scalar, S: Scalar>(
    target: TemperatureLaw,
    i: usize,
    j: usize,
    t: &P,
    p: &Parameters<P>,
    laws: &[P],
    project: impl Fn(&P) -> S,
) -> Result<S, Failure> {
    let n = p.segment_count.len();
    if !p.fixed.temperature_law_slot.is_empty()
        && let Some(v) = law_value_ref(target, i.min(j) * n + i.max(j), n, laws, p, t)?
    {
        return Ok(project(&v));
    }
    let a = i * n + j;
    if target == TemperatureLaw::Lij {
        return p.l_ij.get(a).map(project).ok_or(Failure::Shape("l_ij"));
    }
    let mut k = project(p.k_ij.get(a).ok_or(Failure::Shape("k_ij"))?);
    if let Some(&tr) = p.fixed.k_ij_reference_temperature_k.get(a)
        && tr > 0.0
    {
        k += project(
            p.k_ij_reciprocal_temperature_slope
                .get(a)
                .ok_or(Failure::Shape("k_ij slope"))?,
        ) * (S::ONE / project(t) - S::ONE / S::from_f64(tr));
    }
    Ok(k)
}
pub fn pathway_weights<S: Lanes>(t: S, x: &[S], p: &Parameters<S>) -> Result<[S; 2], Failure> {
    let &[a, b, c] = p.pathway_weight.as_slice() else {
        return Err(Failure::Shape("pathway coefficients"));
    };
    let mut z = a + c * (t - S::from_f64(353.15)) / S::from_f64(40.);
    if live(b) {
        let [i, j] = p.fixed.pathway_loading;
        let get = |i: i32| {
            x.get(i as usize)
                .copied()
                .ok_or(Failure::Shape("pathway loading"))
        };
        let den = get(j)?;
        if den.center() <= S::Real::ZERO {
            return Err(Failure::Domain("zero loading denominator".into()));
        }
        z += b * (get(i)? / den - S::from_f64(0.5));
    }
    let neg = z.center() < S::Real::ZERO;
    let e = if neg { z } else { -z }.exp();
    let large = S::ONE / (S::ONE + e);
    let small = e / (S::ONE + e);
    Ok(if neg { [small, large] } else { [large, small] })
}

pub fn prepare<S: Lanes>(
    t: S,
    rho: S,
    x: &[S],
    p: &Parameters<S>,
    mode: Mode,
    g: &mut Geometry<S>,
) -> Result<(), Failure> {
    let c = S::from_f64;
    if !t.is_finite()
        || t.center() <= S::Real::ZERO
        || (S::Real::ENCLOSURE && t.center().partial_cmp(&S::Real::ZERO).is_none())
        || !rho.is_finite()
        || rho.center() < S::Real::ZERO
        || (S::Real::ENCLOSURE && rho.center().partial_cmp(&S::Real::ZERO).is_none())
        || (mode == Mode::Physical && rho.center() == S::Real::ZERO)
    {
        return Err(Failure::Domain("invalid temperature or density".into()));
    }
    let rows = segment_view(p);
    let f = &p.fixed;
    if x.len() != p.segment_count.len()
        || f.charge_number.len() != x.len()
        || (!rows.grouped()
            && (p.sigma_constant.len() != x.len() || p.dispersion_energy_over_k.len() != x.len()))
    {
        return Err(Failure::Shape("segment parameters"));
    }
    g.t = t;
    g.mode = mode;
    g.x.clear();
    g.x.extend_from_slice(x);
    g.sigma.clear();
    if let Some(groups) = &f.groups {
        g.sigma.extend(groups.rows.iter().map(|r| c(r.sigma)))
    } else {
        g.sigma.extend_from_slice(&p.sigma_constant);
        for (k, &i) in f.sigma_term_component.iter().enumerate() {
            g.sigma[i as usize] +=
                p.sigma_term_amplitude[k] * (c(f.sigma_term_exponent[k]) * t).exp();
        }
    }
    g.d.clear();
    g.m_moments = [S::ZERO; 4];
    for i in 0..rows.size() {
        let a = rows.owner(i);
        // Admit every segment, including absent components on insertion paths.
        let sigma = g.sigma[i].center();
        if !sigma.is_finite()
            || sigma <= S::Real::ZERO
            || (S::Real::ENCLOSURE && sigma.partial_cmp(&S::Real::ZERO).is_none())
        {
            return Err(Failure::Domain("invalid sigma correlation".into()));
        }
        let d = if f.charge_number[a] == 0 || molecular_ion(p, a) {
            g.sigma[i] * (S::ONE - c(0.12) * (c(-3.) * rows.energy(i) / t).exp())
        } else {
            *p.packing_diameter_angstrom
                .get(a)
                .ok_or(Failure::Shape("ionic diameter"))?
        };
        if !d.center().is_finite()
            || d.center() <= S::Real::ZERO
            || (S::Real::ENCLOSURE && d.center().partial_cmp(&S::Real::ZERO).is_none())
        {
            return Err(Failure::Domain("invalid segment diameter".into()));
        }
        g.d.push(d);
        let segments = x[a] * rows.count(i);
        g.m_moments[0] += segments;
        let mut power = S::ONE;
        for moment in &mut g.m_moments[1..] {
            power *= d;
            *moment += segments * power;
        }
    }
    let m = g.m_moments;
    if rows.grouped()
        && [m[0], m[3]]
            .iter()
            .any(|v| !v.is_finite() || v.center() <= S::Real::ZERO)
    {
        return Err(Failure::Domain(
            "invalid grouped packing moment M0 or M3".into(),
        ));
    }
    g.mean_count = m[0];
    g.ratio = m[2] / m[3];
    update_density(rho, g)?;
    fill_laws(t, p, &mut g.laws)?;
    g.pathway_weights = (!p.pathway_weight.is_empty())
        .then(|| pathway_weights(t, x, p))
        .transpose()?;
    Ok(())
}

/// Only the density moments change along a fixed-temperature, fixed-composition path.
pub(crate) fn update_density<S: Scalar>(rho: S, g: &mut Geometry<S>) -> Result<(), Failure> {
    if !rho.is_finite()
        || rho.center() < S::Real::ZERO
        || (S::Real::ENCLOSURE && rho.center().partial_cmp(&S::Real::ZERO).is_none())
        || (g.mode == Mode::Physical && rho.center() == S::Real::ZERO)
    {
        return Err(Failure::Domain("invalid temperature or density".into()));
    }
    let c = S::from_f64;
    let m = g.m_moments;
    g.rho = rho;
    g.r = rho * c(NUMBER_DENSITY_PER_ANGSTROM3);
    let factor = c(PI) / c(6.);
    g.zeta = m.map(|v| factor * g.r * v);
    g.eta = factor * rho * c(NUMBER_DENSITY_PER_ANGSTROM3) * m[3];
    g.zeta[3] = g.eta;
    let ceiling = S::Real::from_f64(CLOSE_PACKING_FRACTION.value);
    if !g.eta.is_finite()
        || g.eta.center() >= ceiling
        || (S::Real::ENCLOSURE && g.eta.center().partial_cmp(&ceiling).is_none())
    {
        return Err(Failure::Domain(
            "packing fraction outside the fluid domain".into(),
        ));
    }
    Ok(())
}
