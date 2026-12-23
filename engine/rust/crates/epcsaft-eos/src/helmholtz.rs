//! Extensive reduced Helmholtz energy in the independent (T, V, n) chart.
//! The caller requests one labelled contraction at a time.
use crate::{
    association::{self, SiteBase},
    association_plan, bimsa, born, charge_graph, dielectric, dispersion, electrolyte, geometry,
    hard_chain, ideal, multipole,
};
use epcsaft_core::{
    Failure, Parameters, Scalar,
    implicit::Lanes,
    parameters::{
        ASSOCIATION_ION_PAIR_EDGE, ElectrolyteForm, IonMixingKernel, local_field_permittivity,
        msa_screening,
    },
    physical_constants::{ANGSTROM_M, GAS_CONSTANT_J_PER_MOL_K as R},
};

#[derive(Clone, Debug)]
pub struct IdealRequest<S> {
    pub density_scale: S,
    pub clamp: bool,
    /// None requests just the mechanical chart. An empty component record
    /// in a thermal request denotes a missing reference.
    pub intervals: Option<Vec<Vec<ideal::Interval>>>,
    pub pressure: f64,
}
#[derive(Clone, Debug)]
pub struct State<S> {
    pub temperature: S,
    pub volume: S,
    pub amounts: Vec<S>,
    /// Ordered component labels, including external amount basis labels.
    pub touched: Vec<usize>,
    pub order: usize,
    pub regular: bool,
    pub ideal: Option<IdealRequest<S>>,
}
impl<S: Lanes> State<S> {
    pub fn new(temperature: S, volume: S, amounts: Vec<S>) -> Self {
        let touched = amounts
            .iter()
            .enumerate()
            .filter_map(|(i, &a)| {
                (1..S::COUNT)
                    .any(|j| a.get(j) != S::Real::ZERO)
                    .then_some(i)
            })
            .collect();
        Self {
            temperature,
            volume,
            amounts,
            touched,
            order: S::DEGREE,
            regular: false,
            ideal: None,
        }
    }
}
#[derive(Clone, Debug)]
pub struct Availability {
    pub residual: usize,
    pub ideal: Option<usize>,
    pub total: Option<usize>,
    pub status: Result<(), Failure>,
    pub ideal_failure: Option<Failure>,
}
fn unavailable(order: usize, cause: &str) -> Failure {
    Failure::Unavailable {
        order,
        cause: cause.into(),
    }
}
#[derive(Clone, Debug)]
pub struct Terms<S> {
    pub hard_chain: S,
    pub charged_bond: S,
    pub dispersion: S,
    pub association: S,
    pub dd: S,
    pub qq: S,
    pub dq: S,
    pub dipolar: S,
    pub screening: S,
    pub charging: S,
    pub cation_mixing: S,
    pub response: electrolyte::Screening<S>,
    pub site_fraction: Vec<S>,
    /// A/(RT), mol. Ideal fields are present only on their requested chart.
    pub residual: S,
    pub ideal_mechanical: Option<S>,
    pub ideal_thermal: Option<S>,
    pub ideal: Option<S>,
    pub total: Option<S>,
    pub availability: Availability,
}
pub struct Workspace<S: Scalar> {
    x: Vec<S>,
    reference: Vec<f64>,
    pub geometry: geometry::Geometry<S>,
    dispersion: dispersion::Scratch<S>,
    pub polar: multipole::PolarWork<S>,
    pub screening: electrolyte::ScreeningWork<S>,
    /// Preserve the typed bulk-domain distinction for interval consumers.
    pub dielectric_failure: Option<dielectric::DielectricError>,
    pub contacts: Vec<charge_graph::ChargedContact<S>>,
    pub inputs: Option<bimsa::PairedInputs<S>>,
    pub paired: bimsa::PairedWork<S>,
    pub plan: association_plan::Plan,
    pub association: association::Work<S>,
    pub availability: Option<Availability>,
    /// Last completed contraction, including when the next request is refused.
    pub last: Option<Box<Terms<S>>>,
    scratch_terms: Option<Box<Terms<S>>>,
}
impl<S: Scalar> Default for Workspace<S> {
    fn default() -> Self {
        Self {
            x: vec![],
            reference: vec![],
            geometry: Default::default(),
            dispersion: Default::default(),
            polar: Default::default(),
            screening: Default::default(),
            dielectric_failure: None,
            contacts: vec![],
            inputs: None,
            paired: Default::default(),
            plan: Default::default(),
            association: Default::default(),
            availability: None,
            last: None,
            scratch_terms: None,
        }
    }
}

fn composition_total<S: Scalar>(amounts: &[S], p: &Parameters<S>) -> Result<S, Failure> {
    if !local_field_permittivity(p.fixed.permittivity_form) {
        let mut total = S::ZERO;
        for &amount in amounts {
            total += amount;
        }
        return Ok(total);
    }
    let order = &p.fixed.local_field_order;
    if order.len() != amounts.len() {
        return Err(Failure::Shape("local field order"));
    }
    // Descending component IDs preserve the native reference summation.
    let mut total = S::ZERO;
    for (pos, &i) in order.iter().enumerate().rev() {
        if i >= amounts.len() || order[..pos].contains(&i) {
            return Err(Failure::Shape("local field order"));
        }
        total += amounts[i];
    }
    Ok(total)
}

fn clear_point<S: Scalar>(w: &mut Workspace<S>, reuse_edges: bool) {
    w.availability = None;
    w.dielectric_failure = None;
    w.paired = Default::default();
    w.inputs = None;
    w.contacts.clear();
    w.polar.guards.clear();
    w.polar.support.clear();
    if !reuse_edges {
        w.association.edges.clear();
        w.plan = Default::default();
    }
    w.association.sites.clear();
    w.association.diagnostics = Default::default();
    w.association.clear_factor();
    w.association.delta.clear();
    w.association.products.q.clear();
    w.association.products.residuals.clear();
}
fn prepare<S: Lanes>(
    s: &State<S>,
    p: &Parameters<S>,
    w: &mut Workspace<S>,
    fixed: Option<&Fixed<S>>,
) -> Result<S, Failure>
where
    S::Real: SiteBase,
{
    clear_point(w, fixed.is_some_and(|v| v.edges_ready));
    if let Some(total) = fixed.and_then(|v| v.total) {
        // Composition, support and temperature were validated on entry.
        if !s.volume.is_finite() || s.volume.center() <= S::Real::ZERO {
            return Err(Failure::Domain(
                "invalid temperature, volume or amounts".into(),
            ));
        }
        return Ok(total);
    }
    let n = s.amounts.len();
    if n != p.component_count()
        || s.touched.iter().any(|&i| i >= n)
        || ((!p.fixed.ideal_gas || !p.fixed.charge_number.is_empty())
            && p.fixed.charge_number.len() != n)
    {
        return Err(Failure::Shape("energy components"));
    }
    let total = composition_total(&s.amounts, p)?;
    if [s.temperature, s.volume, total]
        .into_iter()
        .any(|v| !v.is_finite() || v.center() <= S::Real::ZERO)
        || s.amounts
            .iter()
            .any(|v| !v.is_finite() || v.center() < S::Real::ZERO)
    {
        return Err(Failure::Domain(
            "invalid temperature, volume or amounts".into(),
        ));
    }
    w.x.clear();
    w.reference.clear();
    for &amount in &s.amounts {
        let x = amount / total;
        w.x.push(x);
        w.reference.push(x.center().binary()?);
    }
    Ok(total)
}

/// Dry solvent has no ordinary ionic insertion direction. Treat an
/// absent ion separately from a neutral solute on this boundary.
pub fn has_ions(charge: &[i32], x: &[f64]) -> bool {
    charge.iter().zip(x).any(|(&z, &xi)| z != 0 && xi > 0.)
}

fn support<S: Lanes>(s: &State<S>, p: &Parameters<S>, x: &[f64]) -> Availability {
    let f = &p.fixed;
    let mut residual = 5;
    let mut cause = "EnergyOrderUnavailable";
    let mut ideal = s.ideal.as_ref().map(|_| 5);
    let charged = has_ions(&f.charge_number, x);
    for &i in &s.touched {
        if x[i] != 0. {
            continue;
        }
        ideal = ideal.map(|_| 0);
        if f.charge_number.get(i).copied().unwrap_or_default() != 0 {
            if (!charged && !s.regular)
                || f.cation_mixing.iter().any(|r| {
                    r.kernel == IonMixingKernel::Legacy
                        && r.dry(x)
                        && r.participants[1..3].contains(&(i as i32))
                })
            {
                residual = 0;
                cause = "IonicInsertion";
            }
        } else if (!f.dipole_count.is_empty() || !f.quadrupole_count.is_empty())
            && (s.touched.iter().filter(|&&j| x[j] == 0.).count() > 1
                || (s.order > 1
                    && S::COUNT > 1
                    && S::COUNT == S::DEGREE + 1
                    && s.amounts[i].get(1) != S::Real::ZERO)
                || (1..S::COUNT)
                    .filter(|&k| S::degree(k) == 1 && s.amounts[i].get(k) != S::Real::ZERO)
                    .count()
                    > 1)
        {
            residual = residual.min(1);
            if residual != 0 {
                cause = "SupportChange";
            }
        }
    }
    let support_limit = residual;
    for order in 1..=support_limit.min(2) {
        if charge_graph::charge_admissible(f, x, order, Some(&s.touched)).is_err() {
            residual = order - 1;
            cause = "IonicInsertion";
            break;
        }
    }
    let status = if s.order > 5 {
        Err(unavailable(s.order, "EnergyOrderUnavailable"))
    } else if s.order > residual {
        Err(unavailable(s.order, cause))
    } else {
        Ok(())
    };
    Availability {
        residual,
        ideal,
        total: ideal.map(|k| k.min(residual)),
        status,
        ideal_failure: ideal
            .filter(|&k| s.order > k)
            .map(|_| unavailable(s.order, "ideal insertion at zero amount")),
    }
}

/// Query support on this chart, including exact mixing joins and term guards.
pub fn availability<S: Lanes>(
    s: &State<S>,
    p: &Parameters<S>,
    w: &mut Workspace<S>,
) -> Result<Availability, Failure>
where
    S::Real: SiteBase,
{
    match energy(s, p, w) {
        Ok(t) => Ok(t.availability),
        Err(Failure::Unavailable { .. }) if w.availability.is_some() => {
            Ok(w.availability.clone().unwrap())
        }
        Err(e) => Err(e),
    }
}

fn thermal<S: Lanes>(
    s: &State<S>,
    request: &IdealRequest<S>,
    intervals: &[Vec<ideal::Interval>],
) -> Result<S, Failure>
where
    S::Real: SiteBase,
{
    if intervals.len() != s.amounts.len() {
        return Err(Failure::Shape("thermal component count"));
    }
    let t = s.temperature;
    let r = S::from_f64(R);
    let mut value = S::ZERO;
    for (i, (&a, records)) in s.amounts.iter().zip(intervals).enumerate() {
        if a.center() == S::Real::ZERO && !s.touched.contains(&i) {
            continue;
        }
        if !records.is_empty() {
            ideal::validate_intervals(records)?;
        }
        let center = t.center().binary()?;
        let record = ideal::interval(records, center).ok_or_else(|| {
            unavailable(
                s.order,
                if records.is_empty() {
                    "MissingIdealReference"
                } else {
                    "OutsideInterval"
                },
            )
        })?;
        if s.order != 0
            && (center == record.lower || center == record.upper)
            && (1..S::COUNT).any(|j| t.get(j) != S::Real::ZERO)
        {
            return Err(unavailable(s.order, "ThermalBoundary"));
        }
        let v = ideal::thermal(&record.correlation, t, request.pressure)?;
        value += a
            * (v.h / (r * t) - v.s / r
                + (request.density_scale * r * t / S::from_f64(request.pressure)).log());
    }
    Ok(value)
}

fn paired_slot<S: Lanes>(p: &Parameters<S>) -> Result<usize, Failure> {
    let invalid = || {
        Failure::Declaration(
            "invalid symmetric paired ions, sites or distances".into(),
            None,
        )
    };
    let f = &p.fixed;
    let n = p.site_count();
    if !f.permittivity_form.declared()
        || p.msa_diameter_angstrom.len() != p.component_count()
        || f.charge_number.iter().filter(|&&z| z != 0).count() != 2
        || f.association_active.len() != n * n
        || p.contact_distance_angstrom.len() != n * n
        || f.site_multiplicity.len() != n
        || [&f.site_correction, &f.site_pathway]
            .iter()
            .any(|v| !v.is_empty() && v.len() != n)
    {
        return Err(invalid());
    }
    let mut first = None;
    let mut endpoints = 0;
    for (a, &component) in f.site_component.iter().enumerate() {
        let i = component as usize;
        let z = *f.charge_number.get(i).ok_or_else(invalid)?;
        if z == 0 {
            continue;
        }
        endpoints += 1;
        if f.site_multiplicity[a] != 1
            || [&f.site_correction, &f.site_pathway]
                .iter()
                .any(|v| v.get(a).is_some_and(|&x| x != 0))
        {
            return Err(invalid());
        }
        let mut edges = 0;
        for b in 0..n {
            let slot = a * n + b;
            if f.association_active[slot] == 0 {
                continue;
            }
            edges += 1;
            let j = f.site_component[b] as usize;
            let d = p.msa_diameter_angstrom[i];
            let contact = p.contact_distance_angstrom[slot];
            if f.association_active[slot] != ASSOCIATION_ION_PAIR_EDGE
                || f.charge_number.get(j).copied().and_then(i32::checked_neg) != Some(z)
                || !d.is_finite()
                || !contact.is_finite()
                || contact.center() <= S::Real::ZERO
                || contact.center() > d.center()
                || (0..S::COUNT).any(|k| {
                    d.get(k) != p.msa_diameter_angstrom[j].get(k)
                        || contact.get(k) != p.contact_distance_angstrom[b * n + a].get(k)
                })
            {
                return Err(invalid());
            }
            first.get_or_insert(slot);
        }
        if edges != 1 {
            return Err(invalid());
        }
    }
    if endpoints != 2 {
        return Err(invalid());
    }
    first.ok_or_else(invalid)
}

fn complete<S: Lanes>(
    slot: usize,
    p: &Parameters<S>,
    w: &mut Workspace<S>,
    e: &mut electrolyte::Screening<S>,
) -> Result<(), Failure>
where
    S::Real: SiteBase,
{
    let Some(density) = e.primitive_density.take() else {
        return Ok(());
    };
    let g = &w.geometry;
    let component = |a: usize| p.fixed.site_component[a] as usize;
    let i = component(slot / p.site_count());
    let j = component(slot % p.site_count());
    let z = |i: usize| S::from_f64(p.fixed.charge_number[i] as f64);
    let lambda = -z(i) * z(j) * e.length;
    let diameter = p.msa_diameter_angstrom[i];
    let a = p.contact_distance_angstrom[slot];
    let h = g.d[i] * g.d[j] / (g.d[i] + g.d[j]);
    let contact = S::ONE + hard_chain::contact_departure(h, g.zeta[2], g.eta);
    let strength = electrolyte::pair_volume(lambda / a, a)? * contact;
    let (pos, neg) = if p.fixed.charge_number[i] > 0 {
        (i, j)
    } else {
        (j, i)
    };
    let inputs = w.inputs.insert(bimsa::PairedInputs {
        positive: g.r * g.x[pos],
        negative: g.r * g.x[neg],
        lambda,
        diameter,
        strength,
    });
    let paired = bimsa::paired_field(inputs, &mut w.paired)?;
    e.screening = (density + paired.change) / g.r;
    e.inverse = paired.u / diameter;
    e.coupling = S::ZERO;
    Ok(())
}

// The path owns the fixed inputs and scratch so no caller can change the
// temperature, composition or parameters underneath the prepared coefficients.
pub struct VolumePath<S: Scalar> {
    state: State<S>,
    p: Parameters<S>,
    work: Box<Workspace<S>>,
    fixed: Fixed<S>,
}
struct Fixed<S: Scalar> {
    total: Option<S>,
    screening: Option<electrolyte::Fixed<S>>,
    edges_ready: bool,
    dispersion: Option<dispersion::Fixed<S>>,
    polar: [Option<multipole::Like<S>>; 2],
}
impl<S: Scalar> Default for Fixed<S> {
    fn default() -> Self {
        Self {
            total: None,
            screening: None,
            edges_ready: false,
            dispersion: None,
            polar: [None, None],
        }
    }
}
impl<S: Lanes> VolumePath<S>
where
    S::Real: SiteBase,
{
    pub fn new(t: S, amounts: Vec<S>, p: Parameters<S>) -> Self {
        Self {
            state: State::new(t, S::ONE, amounts),
            p,
            work: Box::default(),
            fixed: Fixed::default(),
        }
    }
    /// Start a different isotherm with the same immutable parameter lift.
    /// Retain allocation capacity, never a previous point or site solution.
    pub fn restart(
        &mut self,
        t: S,
        amounts: Vec<S>,
        criterion: epcsaft_core::numerical_policy::Tolerance,
    ) {
        self.state = State::new(t, S::ONE, amounts);
        self.fixed = Fixed::default();
        let w = &mut self.work;
        w.x.clear();
        w.reference.clear();
        w.last = None;
        w.geometry = Default::default();
        clear_point(w, false);
        w.association.criterion = Some(criterion);
    }
    pub fn with_association_criterion(
        mut self,
        tol: epcsaft_core::numerical_policy::Tolerance,
    ) -> Self {
        self.work.association.criterion = Some(tol);
        self
    }
    pub fn amounts(&self) -> &[S] {
        &self.state.amounts
    }
    pub fn parameters(&self) -> &Parameters<S> {
        &self.p
    }
    pub fn scratch(&self) -> &Workspace<S> {
        &self.work
    }
    /// Evaluate a volume series without requiring the full site series.
    pub fn residual_energy_only(&mut self, volume: S) -> Result<S, Failure> {
        self.sample(volume, false)
    }
    pub fn residual(&mut self, volume: S) -> Result<S, Failure> {
        self.sample(volume, true)
    }
    fn sample(&mut self, volume: S, need_site_derivatives: bool) -> Result<S, Failure> {
        self.work
            .association
            .request_sweep(&self.p.fixed, need_site_derivatives);
        self.state.volume = volume;
        let result = evaluate(&self.state, &self.p, &mut self.work, Some(&mut self.fixed))
            .map(|terms| terms.residual);
        if result.is_err() {
            // Keep the failure diagnostics for the caller. The next sample
            // must validate and prepare the complete isotherm again.
            self.fixed = Fixed::default();
        }
        result
    }
}
pub fn energy<S: Lanes>(
    s: &State<S>,
    p: &Parameters<S>,
    w: &mut Workspace<S>,
) -> Result<Terms<S>, Failure>
where
    S::Real: SiteBase,
{
    energy_ref(s, p, w).cloned()
}

/// Read the completed contraction in place until the next workspace use.
pub fn energy_ref<'a, S: Lanes>(
    s: &State<S>,
    p: &Parameters<S>,
    w: &'a mut Workspace<S>,
) -> Result<&'a Terms<S>, Failure>
where
    S::Real: SiteBase,
{
    evaluate(s, p, w, None)
}

fn evaluate<'a, S: Lanes>(
    s: &State<S>,
    p: &Parameters<S>,
    w: &'a mut Workspace<S>,
    fixed: Option<&mut Fixed<S>>,
) -> Result<&'a Terms<S>, Failure>
where
    S::Real: SiteBase,
{
    let total = prepare(s, p, w, fixed.as_deref())?;
    let limits = support(s, p, &w.reference);
    w.availability = Some(limits.clone());
    limits.status.clone()?;
    // Only exchange pointers after a complete evaluation. On failure the
    // previous point and its independent site solution remain observable.
    let mut scratch = w.scratch_terms.take().unwrap_or_else(|| {
        Box::new(Terms {
            hard_chain: S::ZERO,
            charged_bond: S::ZERO,
            dispersion: S::ZERO,
            association: S::ZERO,
            dd: S::ZERO,
            qq: S::ZERO,
            dq: S::ZERO,
            dipolar: S::ZERO,
            screening: S::ZERO,
            charging: S::ZERO,
            cation_mixing: S::ZERO,
            response: Default::default(),
            site_fraction: vec![],
            residual: S::ZERO,
            ideal_mechanical: None,
            ideal_thermal: None,
            ideal: None,
            total: None,
            availability: limits.clone(),
        })
    });
    let result = assemble(s, p, w, &total, limits, fixed, &mut scratch);
    w.scratch_terms = Some(scratch);
    match result {
        Ok(()) => {
            std::mem::swap(&mut w.last, &mut w.scratch_terms);
            let terms = w.last.as_deref().expect("completed Helmholtz terms");
            w.availability = Some(terms.availability.clone());
            Ok(terms)
        }
        Err(e) => {
            if let Some(a) = &mut w.availability {
                if let Failure::Unavailable { order, .. } = e {
                    a.residual = a.residual.min(order.saturating_sub(1));
                    a.total = a.ideal.map(|k| k.min(a.residual));
                }
                a.status = Err(e.clone());
            }
            Err(e)
        }
    }
}

fn assemble<S: Lanes>(
    s: &State<S>,
    p: &Parameters<S>,
    w: &mut Workspace<S>,
    n: &S,
    mut limits: Availability,
    mut fixed: Option<&mut Fixed<S>>,
    out: &mut Terms<S>,
) -> Result<(), Failure>
where
    S::Real: SiteBase,
{
    out.ideal_mechanical = None;
    out.ideal_thermal = None;
    if let Some(request) = &s.ideal
        && limits.ideal_failure.is_none()
    {
        out.ideal_mechanical = Some(ideal::mechanical(
            &s.amounts,
            s.volume,
            request.density_scale,
            request.clamp,
        )?);
        if let Some(records) = &request.intervals {
            match thermal(s, request, records) {
                Ok(v) => out.ideal_thermal = Some(v),
                Err(e @ Failure::Unavailable { .. }) => {
                    limits.ideal =
                        matches!(&e, Failure::Unavailable {cause, ..} if cause == "ThermalBoundary")
                            .then_some(0);
                    limits.total = limits.ideal;
                    limits.ideal_failure = Some(e);
                }
                Err(e) => return Err(e),
            }
        }
    }
    out.ideal = if limits.ideal_failure.is_some() {
        None
    } else {
        out.ideal_mechanical
            .map(|m| m + out.ideal_thermal.unwrap_or(S::ZERO))
    };
    if out.ideal.is_some_and(|v| !v.is_finite()) {
        return Err(Failure::Arithmetic("nonfinite ideal energy"));
    }
    let zero = S::ZERO;
    out.charging = zero;
    out.charged_bond = zero;
    out.cation_mixing = zero;
    out.association = zero;
    let f = &p.fixed;
    let e = &mut out.response;
    if f.ideal_gas {
        *e = electrolyte::Screening::default();
        out.hard_chain = zero;
        out.dispersion = zero;
        out.dd = zero;
        out.qq = zero;
        out.dq = zero;
        out.dipolar = zero;
        out.residual = zero;
        out.total = out.ideal;
    } else {
        let t = &s.temperature;
        let rho = *n / s.volume;
        let slot = if f.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa) {
            Some(paired_slot(p)?)
        } else {
            None
        };
        if fixed.as_ref().is_some_and(|v| v.total.is_some()) {
            geometry::update_density(rho, &mut w.geometry)?;
        } else {
            geometry::prepare(*t, rho, &w.x, p, geometry::Mode::Physical, &mut w.geometry)?;
            if let Some(v) = &mut fixed {
                v.total = Some(*n);
            }
        }
        electrolyte::prepare_on_path(
            &w.geometry,
            p,
            &w.reference,
            s.regular,
            &mut w.screening,
            fixed.as_mut().map(|v| &mut v.screening),
            e,
        )
        .inspect_err(|error| {
            // Screening maps a typed dielectric error to Failure. Recover the
            // originating domain only on rejection, never by parsing text.
            if matches!(error, Failure::Domain(_)) && f.permittivity_form.declared() {
                w.dielectric_failure = dielectric::response(
                    *t,
                    rho,
                    &w.x,
                    p,
                    dielectric::DielectricUseMode::State,
                    &mut Default::default(),
                )
                .err();
            }
        })?;
        if let Some(slot) = slot {
            complete(slot, p, w, e)?;
        }
        let g = &w.geometry;
        let x = &g.x;
        if s.regular || has_ions(&f.charge_number, &w.reference) {
            out.charging = born::charging_work(
                g,
                p,
                &dielectric::LocalFieldResponse {
                    epsilon: e.epsilon,
                    susceptibility: e.susceptibility,
                },
            )?;
        }
        if f.charged_chain() && e.length.center() > S::Real::ZERO {
            charge_graph::charged_contacts(p, x, &g.d, &mut w.contacts);
            out.charged_bond = charge_graph::charged_bond_energy(
                &w.contacts,
                e.length,
                e.inverse,
                msa_screening(f.electrolyte_form),
            );
        }
        if !f.cation_mixing.is_empty() {
            let length_m = if f.local_mixing() {
                electrolyte::screening_length(
                    *t,
                    if e.epsilon.center() > S::Real::ZERO {
                        e.epsilon
                    } else {
                        S::ONE
                    },
                ) * S::from_f64(ANGSTROM_M)
            } else {
                zero
            };
            let center = Parameters {
                fixed: p.fixed.clone(),
                ..Default::default()
            };
            let max = electrolyte::mixing_energy_order(
                t.get(0).binary()?,
                rho.center().binary()?,
                &w.reference,
                &center,
                length_m.center().binary()?,
            );
            limits.residual = limits.residual.min(max);
            limits.total = limits.ideal.map(|k| k.min(limits.residual));
            if s.order > max {
                return Err(unavailable(s.order, "EnergyOrderUnavailable"));
            }
            let inputs = electrolyte::MixingInputs { g, p, length_m };
            out.cation_mixing = dispersion::cation_mixing(
                *t,
                x,
                p,
                g,
                |i, j, m| electrolyte::mixing_record(i, j, m, &inputs),
                |i, a, b| electrolyte::unequal_increment(i, a, b, &inputs),
            )?;
        }
        if p.site_count() != 0 {
            let reuse = fixed.as_ref().is_some_and(|v| v.edges_ready);
            if !reuse {
                w.plan = association_plan::classify_with(f, |slot| {
                    [
                        &p.association_energy_over_k,
                        &p.association_volume,
                        &p.contact_distance_angstrom,
                    ]
                    .iter()
                    .filter_map(|values| values.get(slot))
                    .any(|v| (1..S::COUNT).any(|j| v.get(j) != S::Real::ZERO))
                })
                .checked(p);
            }
            out.association = association::evaluate_into(
                g,
                p,
                &w.plan,
                |slot, contact| electrolyte::pair_strength(e, contact, &g.sigma, p, slot),
                &mut w.association,
                reuse,
            )?;
            if let Some(path) = &mut fixed {
                path.edges_ready = true;
            }
        }
        out.hard_chain = hard_chain::evaluate(x, p, g)?.chain + out.charged_bond;
        if let Some(path) = &mut fixed {
            let prepared = match &path.dispersion {
                Some(v) => v,
                None => {
                    path.dispersion
                        .insert(dispersion::Fixed::new(t, x, p, g, &mut w.dispersion)?)
                }
            };
            prepared.energy_into(g, &mut w.dispersion.integrals, &mut out.dispersion)?;
        } else {
            dispersion::Fixed::new(t, x, p, g, &mut w.dispersion)?.energy_into(
                g,
                &mut w.dispersion.integrals,
                &mut out.dispersion,
            )?;
        }
        if p.dipole_moment_dipole_unit.is_empty()
            && p.quadrupole_moment_dipole_unit_angstrom.is_empty()
        {
            // Keep the public support witness without materializing nine
            // zero polar jets on nonpolar sweeps.
            multipole::record_support(x, &mut w.polar);
            out.dd = zero;
            out.qq = zero;
            out.dq = zero;
            out.dipolar = zero;
        } else {
            let polar =
                multipole::evaluate_path(*t, x, p, g, &mut w.polar, fixed.map(|v| &mut v.polar))?;
            out.dd = polar.dd.value;
            out.qq = polar.qq.value;
            out.dq = polar.dq.value;
            out.dipolar = polar.total();
        }
        out.residual = *n
            * (out.hard_chain
                + out.dispersion
                + e.screening
                + out.charging
                + out.association
                + out.dipolar);
        if !f.cation_mixing.is_empty() {
            out.residual += *n * out.cation_mixing;
        }
        out.total = out.ideal.map(|v| v + out.residual);
        if !out.residual.is_finite() || out.total.is_some_and(|v| !v.is_finite()) {
            return Err(Failure::Arithmetic("nonfinite assembled energy"));
        }
    }
    out.screening = out.response.screening;
    // The implicit workspace owns a separately observable solution.
    if w.association.sites.is_empty() {
        out.site_fraction.clear();
    } else {
        out.site_fraction.clone_from(&w.association.sites);
    }
    out.availability = limits;
    Ok(())
}

/// Isothermal neutral chart for interval consumers. Keep the composition
/// normalization out of the linear packing sums and bound the composition
/// moments by their pure-component hull, even on the vacuum face.
pub mod enclosure {
    use super::*;
    use epcsaft_core::{
        Base,
        interval::Interval as I,
        jet::StateJet,
        numerical_policy::CLOSE_PACKING_FRACTION,
        parameters::PolarFamily,
        physical_constants::{NUMBER_DENSITY_PER_ANGSTROM3, PI},
    };
    type J = StateJet<I, 10>;

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum Unsupported {
        Dimension,
        Electrolyte,
        Association,
        Multipole,
    }

    pub fn unsupported(p: &Parameters) -> Option<Unsupported> {
        let f = &p.fixed;
        if p.component_count() > 3 {
            Some(Unsupported::Dimension)
        } else if f.charge_number.iter().any(|&z| z != 0)
            || f.electrolyte_form.declared()
            || !f.cation_mixing.is_empty()
        {
            Some(Unsupported::Electrolyte)
        } else if p.site_count() != 0 || !p.pathway_weight.is_empty() {
            Some(Unsupported::Association)
        } else if f.polar_family.declared() && !f.polar_family.is(PolarFamily::None)
            || !p.dipole_moment_dipole_unit.is_empty()
            || !p.quadrupole_moment_dipole_unit_angstrom.is_empty()
        {
            Some(Unsupported::Multipole)
        } else {
            None
        }
    }

    pub struct Neutral {
        p: Parameters<J>,
        geometry: geometry::Geometry<J>,
        moments: Vec<[I; 4]>,
        packing: Vec<I>,
    }
    impl Neutral {
        /// Parameters must be from the admitted model. Only fixed parameters
        /// consumed by the two active contributions are lifted here.
        pub fn new(t: f64, source: &Parameters) -> Result<Self, Failure> {
            if unsupported(source).is_some() || source.fixed.ideal_gas || !(t > 0. && t.is_finite())
            {
                return Err(Failure::Domain("neutral residual interval chart".into()));
            }
            let lift = |v: &[f64]| v.iter().copied().map(J::from_f64).collect();
            let p = Parameters {
                fixed: source.fixed.clone(),
                segment_count: lift(&source.segment_count),
                sigma_constant: lift(&source.sigma_constant),
                sigma_term_amplitude: lift(&source.sigma_term_amplitude),
                dispersion_energy_over_k: lift(&source.dispersion_energy_over_k),
                k_ij: lift(&source.k_ij),
                l_ij: lift(&source.l_ij),
                k_ij_reciprocal_temperature_slope: lift(&source.k_ij_reciprocal_temperature_slope),
                temperature_law_coefficient: lift(&source.temperature_law_coefficient),
                ..Default::default()
            };
            let mut geometry = geometry::Geometry::default();
            let mut moments = Vec::new();
            let mut x = vec![J::ZERO; p.component_count()];
            for i in 0..x.len() {
                x[i] = J::ONE;
                geometry::prepare(
                    J::from_f64(t),
                    J::ZERO,
                    &x,
                    &p,
                    geometry::Mode::Vacuum,
                    &mut geometry,
                )?;
                moments.push(geometry.m_moments.map(Scalar::center));
                x[i] = J::ZERO;
            }
            let packing: Vec<_> = moments.iter().map(|m| factor() * m[3]).collect();
            if packing.iter().any(|v| v.lower() <= 0. || !v.is_finite()) {
                return Err(Failure::Arithmetic("unresolved packing coefficients"));
            }
            Ok(Self {
                p,
                geometry,
                moments,
                packing,
            })
        }
        pub fn packing(&self) -> &[I] {
            &self.packing
        }

        /// A_res/(RT) at V = 1 m³ and raw partial density derivatives.
        /// On a box containing vacuum use rho*d(x_j)/d(rho_i)=delta_ij-x_j.
        /// Only the value and first derivatives extend through vacuum.
        pub fn residual(&self, rho: &[I]) -> Result<StateJet<I, 10>, Failure> {
            if rho.len() != self.packing.len()
                || rho.iter().any(|v| v.lower() < 0. || !v.is_finite())
            {
                return Err(Failure::Domain("partial density box".into()));
            }
            let mut total = rho.iter().copied().fold(I::ZERO, Add::add);
            total = total
                .intersect(I::new(0., f64::INFINITY))
                .ok_or(Failure::Arithmetic("total density"))?;
            let vacuum = total.lower() == 0.;
            let scaled = if vacuum { total } else { I::ONE };
            let mut n = J::constant(total);
            let mut amounts = Vec::new();
            for (i, &v) in rho.iter().enumerate() {
                n.set(i + 1, scaled);
                let mut a = J::constant(v);
                a.set(i + 1, scaled);
                amounts.push(a);
            }
            let mut x = Vec::new();
            for (i, &a) in amounts.iter().enumerate() {
                let mut y = if rho.len() == 1 {
                    J::ONE
                } else if vacuum {
                    let mut y = J::constant(I::new(0., 1.));
                    for j in 0..rho.len() {
                        y.set(
                            j + 1,
                            I::new(if i == j { 0. } else { -1. }, if i == j { 1. } else { 0. }),
                        );
                    }
                    y
                } else {
                    a / n
                };
                y.set(
                    0,
                    y.center()
                        .intersect(I::new(0., 1.))
                        .ok_or(Failure::Arithmetic("composition"))?,
                );
                x.push(y);
            }
            let mut g = self.geometry.clone();
            g.rho = n;
            g.r = n * J::from_f64(NUMBER_DENSITY_PER_ANGSTROM3);
            g.x.clone_from(&x);
            for k in 0..4 {
                let mut m = J::ZERO;
                let mut z = J::ZERO;
                let mut hull = self.moments[0][k];
                let mut ratio = I::ZERO;
                for (i, coeff) in self.moments.iter().enumerate() {
                    hull = hull.hull(coeff[k]);
                    ratio = ratio.hull(coeff[k] / coeff[3]);
                    m += x[i] * J::constant(coeff[k]);
                    z += amounts[i] * J::constant(factor() * coeff[k]);
                }
                m.set(
                    0,
                    m.center()
                        .intersect(hull)
                        .ok_or(Failure::Arithmetic("moment hull"))?,
                );
                // zeta_k/eta is a convex combination of M_ki/M_3i.
                let limit = (I::point(CLOSE_PACKING_FRACTION.value) * ratio).upper();
                z.set(
                    0,
                    z.center()
                        .intersect(I::new(0., limit))
                        .ok_or(Failure::Arithmetic("packing sum"))?,
                );
                g.m_moments[k] = m;
                g.zeta[k] = z;
            }
            g.mean_count = g.m_moments[0];
            g.ratio = g.m_moments[2] / g.m_moments[3];
            g.eta = g.zeta[3];
            g.eta.set(
                0,
                g.eta
                    .center()
                    .intersect(I::new(0., CLOSE_PACKING_FRACTION.value))
                    .ok_or(Failure::Arithmetic("outside packing domain"))?,
            );
            g.zeta[3] = g.eta;
            let molar = hard_chain::evaluate(&x, &self.p, &g)?.chain
                + dispersion::evaluate(g.t, &x, &self.p, &g)?.energy;
            if !vacuum {
                return Ok(n * molar);
            }
            let mut result = J::constant(total * molar.center());
            for i in 1..=rho.len() {
                result.set(i, molar.center() + molar.get(i));
            }
            J::pairs(|k, _, _| result.set(k, I::WHOLE));
            Ok(result)
        }
    }
    use std::ops::Add;
    fn factor() -> I {
        I::point(PI) / I::point(6.) * I::point(NUMBER_DENSITY_PER_ANGSTROM3)
    }
}
