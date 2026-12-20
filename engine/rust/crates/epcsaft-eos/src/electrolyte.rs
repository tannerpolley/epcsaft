//! Screening and pair contacts in angstrom units. Local mixing uses SI length.
use crate::{
    dielectric::{self, DielectricScratch, DielectricUseMode},
    geometry::Geometry,
    hard_chain::contact_departure,
    msa::{self, Ion, PrimitiveWork},
};
use epcsaft_core::{
    Failure, Parameters, Scalar,
    implicit::Lanes,
    numerical_policy::{
        ION_MIXING_JOIN_HIGH, ION_MIXING_JOIN_LOW, PAIRING_SERIES_LAST_M, PAIRING_SERIES_MAX_B,
        SCREENING_SERIES_SWITCH,
    },
    parameters::{
        ElectrolyteForm, FixedParameters, IonMixingContact, IonMixingKernel, PermittivityForm,
        density_temperature_permittivity, ion_only_permittivity, local_field_permittivity,
        msa_screening, solvent_weighted_permittivity,
    },
    physical_constants::*,
};

#[derive(Clone, Copy, Debug)]
pub struct Screening<S> {
    pub epsilon: S,
    pub susceptibility: S,
    pub screening: S,
    pub length: S,
    pub inverse: S,
    pub coupling: S,
    /// Pending primitive density in Å⁻³. Add the paired correction before division.
    pub primitive_density: Option<S>,
}
impl<S: Scalar> Default for Screening<S> {
    fn default() -> Self {
        Self {
            epsilon: S::ZERO,
            susceptibility: S::ZERO,
            screening: S::ZERO,
            length: S::ZERO,
            inverse: S::ZERO,
            coupling: S::ZERO,
            primitive_density: None,
        }
    }
}

pub struct ScreeningWork<S: Scalar> {
    dielectric: DielectricScratch<S>,
    ions: Vec<Ion<S>>,
    primitive: PrimitiveWork<S>,
}
impl<S: Scalar> Default for ScreeningWork<S> {
    fn default() -> Self {
        Self {
            dielectric: Default::default(),
            ions: Vec::new(),
            primitive: Default::default(),
        }
    }
}

fn composition_sums<S: Scalar>(x: &[S], f: &FixedParameters) -> (S, S) {
    let form = f.permittivity_form;
    let (mut mass, mut square) = (S::ZERO, S::ZERO);
    for (i, &xi) in x.iter().enumerate() {
        let z = f.charge_number[i];
        let solvent = if solvent_weighted_permittivity(form) {
            f.permittivity_solvent[i] != 0
        } else {
            z == 0
                && (local_field_permittivity(form)
                    || density_temperature_permittivity(form)
                    || form.is(PermittivityForm::DipolarPerturbation)
                    || f.relative_permittivity[i] > 0.
                    || f.permittivity_term_component.contains(&(i as i32)))
        };
        if solvent {
            mass += xi * S::from_f64(f.molar_mass_kg_per_mol[i]);
        } else if z != 0 {
            let z = S::from_f64(z as f64);
            square += xi * z * z;
        }
    }
    (mass, square)
}

pub fn screening_length<S: Scalar>(t: S, epsilon: S) -> S {
    S::from_f64(
        ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C
            / (4.
                * PI
                * VACUUM_PERMITTIVITY_F_PER_M
                * PARTICLE_THERMAL_ENERGY_J_PER_K
                * ANGSTROM_M),
    ) / (epsilon * t)
}

pub fn finite_size_chi<S: Scalar>(s: S) -> S {
    let c = S::from_f64;
    if s.center() < S::Real::from_f64(SCREENING_SERIES_SWITCH.value) {
        let mut sum = S::ZERO;
        let neg = -s;
        for k in (0..=24).rev() {
            sum *= neg;
            sum += c(3. / f64::from(k + 3));
        }
        sum
    } else {
        c(3.) * ((S::ONE + s).log() - s + c(0.5) * s * s) / (s * s * s)
    }
}

fn diameter<S: Scalar>(sigma: &[S], p: &Parameters<S>, i: usize) -> S {
    if p.msa_diameter_angstrom.is_empty() {
        sigma[i]
    } else {
        p.msa_diameter_angstrom[i]
    }
}

/// The regular branch is only the analytic remainder on an ion-free face.
pub fn prepare_screening<S: Lanes>(
    g: &Geometry<S>,
    p: &Parameters<S>,
    reference_x: &[f64],
    regular: bool,
    work: &mut ScreeningWork<S>,
) -> Result<Screening<S>, Failure> {
    let mut out = Screening::default();
    prepare_on_path(g, p, reference_x, regular, work, None, &mut out)?;
    Ok(out)
}

pub(crate) struct Fixed<S> {
    reference: (f64, f64),
    sums: (S, S),
    dielectric: Option<dielectric::Fixed<S>>,
}

pub(crate) fn prepare_on_path<S: Lanes>(
    g: &Geometry<S>,
    p: &Parameters<S>,
    reference_x: &[f64],
    regular: bool,
    work: &mut ScreeningWork<S>,
    fixed: Option<&mut Option<Fixed<S>>>,
    out: &mut Screening<S>,
) -> Result<(), Failure> {
    let f = &p.fixed;
    *out = Screening::default();
    let local = local_field_permittivity(f.permittivity_form);
    if !local && f.charge_number.iter().all(|&z| z == 0) {
        return Ok(());
    }
    if reference_x.len() != g.x.len() {
        return Err(Failure::Shape("screening reference composition"));
    }
    let prepared = fixed.map(|slot| {
        slot.get_or_insert_with(|| Fixed {
            reference: composition_sums(reference_x, f),
            sums: composition_sums(&g.x, f),
            dielectric: None,
        })
    });
    let (reference_mass, reference_charge) = prepared
        .as_ref()
        .map_or_else(|| composition_sums(reference_x, f), |v| v.reference);
    if !local && reference_mass == 0. && reference_charge == 0. {
        return Ok(());
    }
    let (mass, square) = prepared
        .as_ref()
        .map_or_else(|| composition_sums(&g.x, f), |v| v.sums);
    let response = dielectric::response_on_path(
        g.t,
        g.rho,
        &g.x,
        p,
        DielectricUseMode::State,
        &mut work.dielectric,
        prepared.map(|v| &mut v.dielectric),
    )?;
    out.epsilon = response.epsilon;
    out.susceptibility = response.susceptibility;
    if reference_charge != 0.
        && !ion_only_permittivity(f.permittivity_form)
        && (mass.center() <= S::Real::ZERO || !mass.center().is_finite())
    {
        return Err(Failure::Domain(
            "electrolyte state has no solvent mass".into(),
        ));
    }
    if out.epsilon.center() <= S::Real::ZERO || !out.epsilon.center().is_finite() {
        return Err(Failure::Domain("invalid bulk relative permittivity".into()));
    }
    let pairing = !p.contact_distance_angstrom.is_empty();
    let primitive = msa_screening(f.electrolyte_form);
    let length = || screening_length(g.t, out.epsilon);
    if (!regular && (reference_charge == 0. || square.center() == S::Real::ZERO))
        || ((primitive || reference_charge == 0.) && g.r.center() == S::Real::ZERO)
    {
        if pairing {
            out.length = length();
        }
        return Ok(());
    }
    let c = S::from_f64;
    if primitive || reference_charge == 0. {
        out.length = length();
        work.ions.clear();
        let (mut size, mut signed) = (S::ZERO, S::ZERO);
        for (i, &z) in f.charge_number.iter().enumerate() {
            if z == 0 {
                continue;
            }
            let z = c(z as f64);
            let d = if primitive {
                diameter(&g.sigma, p, i)
            } else {
                p.screening_diameter_angstrom[i]
            };
            if reference_charge == 0. {
                let charge = g.x[i] * z;
                size += charge * z * d;
                if primitive {
                    signed += charge * d;
                }
            } else {
                work.ions.push(Ion {
                    n: g.r * g.x[i],
                    d,
                    z,
                });
            }
        }
        if reference_charge == 0. {
            out.screening =
                c(PI) * g.r * out.length * (out.length * square * size - c(0.5) * signed * signed);
        } else {
            let field = msa::primitive(out.length, &work.ions, &mut work.primitive)?;
            if f.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa) {
                out.primitive_density = Some(field.density);
            } else {
                out.screening = field.density / g.r;
                out.inverse = field.gamma;
                out.coupling = field.coupling;
            }
        }
        return Ok(());
    }
    let e = c(ELEMENTARY_CHARGE_C);
    let eps = c(VACUUM_PERMITTIVITY_F_PER_M);
    let k = c(PARTICLE_THERMAL_ENERGY_J_PER_K);
    let kappa =
        (g.rho * c(PARTICLES_PER_MOL) * e * e * square / (eps * out.epsilon * k * g.t)).sqrt();
    let mut weighted = S::ZERO;
    for (i, &z) in f.charge_number.iter().enumerate() {
        if z != 0 {
            let z = c(z as f64);
            let d = c(ANGSTROM_M) * p.screening_diameter_angstrom[i];
            weighted += g.x[i] * z * z * finite_size_chi(kappa * d);
        }
    }
    out.screening = -kappa * e * e * weighted / (c(12. * PI) * eps * out.epsilon * k * g.t);
    if pairing || f.charged_chain() {
        out.length = length();
        out.inverse = kappa * c(ANGSTROM_M);
    }
    Ok(())
}

pub fn pair_volume<S: Scalar>(b: S, a: S) -> Result<S, Failure> {
    if !(b.center() >= S::Real::ZERO && b.center() <= S::Real::from_f64(PAIRING_SERIES_MAX_B.value))
    {
        return Err(Failure::Domain(
            "ion-pair coupling outside series domain".into(),
        ));
    }
    let c = S::from_f64;
    let square = b * b;
    let mut sum = S::ZERO;
    for m in (2..=PAIRING_SERIES_LAST_M.value as i32).rev() {
        sum = S::ONE / c((2 * m - 3) as f64) + sum * square / c(((2 * m + 1) * (2 * m + 2)) as f64);
    }
    Ok(c(PI / 3.) * a * a * a * square * square * sum)
}

pub fn paired_ratio<S: Scalar>(u: S, b_d: S) -> S {
    let h = S::ONE + u;
    (-b_d * u * (S::from_f64(2.) + u) / (h * h)).exp()
}

pub fn pair_strength<S: Scalar>(
    screening: &Screening<S>,
    g_contact: S,
    sigma: &[S],
    p: &Parameters<S>,
    slot: usize,
) -> Result<S, Failure> {
    let f = &p.fixed;
    let n = p.site_count();
    if n == 0 || slot >= n * n {
        return Err(Failure::Shape("ion-pair site slot"));
    }
    let a = *p
        .contact_distance_angstrom
        .get(slot)
        .ok_or(Failure::Shape("ion-pair distance"))?;
    let i = f.site_component[slot / n] as usize;
    let j = f.site_component[slot % n] as usize;
    let z = |i: usize| S::from_f64(f.charge_number[i] as f64);
    let zz = z(i) * z(j);
    let b = -zz * screening.length / a;
    let volume = pair_volume(b, a)?;
    let inverse = screening.inverse;
    let ratio = if !msa_screening(f.electrolyte_form) {
        let s = inverse * a;
        (-b * s / (S::ONE + s)).exp()
    } else {
        let di = diameter(sigma, p, i);
        if f.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa) {
            let bd = -zz * screening.length / di;
            if !(g_contact.center() >= S::Real::ONE
                && g_contact.center().is_finite()
                && bd.center() > S::Real::ZERO
                && bd.center() <= b.center())
            {
                return Err(Failure::Domain("invalid paired contact or coupling".into()));
            }
            paired_ratio(inverse * di, bd)
        } else {
            let dj = diameter(sigma, p, j);
            let q = |i, d| (z(i) - screening.coupling * d * d) / (S::ONE + inverse * d);
            (-screening.length * (q(i, di) * q(j, dj) - zz) / ((di + dj) * S::from_f64(0.5))).exp()
        }
    };
    Ok(volume * g_contact * ratio)
}

// J(y)/y², low logarithmic coefficients and high Chebyshev expansion.
const LOW: [[f64; 2]; 41] = [
    [0.16666666666666666, -0.06995171418964034],
    [0.16666666666666666, 0.0487679404017295],
    [0.10416666666666667, 0.06452750948918409],
    [0.05, 0.04185712671511063],
    [0.019849537037037037, 0.019937280444728547],
    [0.006772486772486773, 0.007736330867860822],
    [0.0020340401785714285, 0.0025642039643926293],
    [0.0005467722068251169, 0.0007462396146241693],
    [0.00013318804365560524, 0.00019420616906087372],
    [2.9684601113172543e-05, 4.5798618258637954e-05],
    [6.100847563605617e-06, 9.886365839716124e-06],
    [1.1637088103916885e-06, 1.969270787671916e-06],
    [2.0713740610754259e-07, 3.643460266820411e-07],
    [3.4566854719941776e-08, 6.295808837891707e-08],
    [5.430102556900767e-09, 1.0208271147132834e-08],
    [8.058365194738725e-10, 1.5594553565960624e-09],
    [1.1332961156963523e-10, 2.2524181855487556e-10],
    [1.514665711989585e-11, 3.0855688056287117e-11],
    [1.9286897540140395e-12, 4.020103367865961e-12],
    [2.3451451173054665e-13, 4.993852292516289e-13],
    [2.72858617922616e-14, 5.92796372318537e-14],
    [3.0435924223831218e-15, 6.738001454622174e-15],
    [3.2603777411661983e-16, 7.347144757179002e-16],
    [3.359491511388793e-17, 7.698503159319139e-17],
    [3.3345856636979086e-18, 7.763775235695179e-18],
    [3.192745360013885e-19, 7.546488618495311e-19],
    [2.9525013058020124e-20, 7.079491775749904e-20],
    [2.6401646480963323e-21, 6.4177522850378684e-21],
    [2.285413751809167e-22, 5.628452753346669e-22],
    [1.9170736769181155e-23, 4.7806675151973605e-23],
    [1.5598126368107587e-24, 3.936585808937305e-24],
    [1.2321399968214655e-25, 3.145528504408124e-25],
    [9.457427566923808e-27, 2.4411620880097197e-26],
    [7.059300823907766e-28, 1.841588387353515e-27],
    [5.128107741065547e-29, 1.3515271809876462e-28],
    [3.628045821171383e-30, 9.65645505128712e-30],
    [2.5015294897317063e-31, 6.721690630171228e-31],
    [1.682045493550691e-32, 4.561402051662062e-32],
    [1.103664721670752e-33, 3.019629582601804e-33],
    [7.070645008170682e-35, 1.9512247198548226e-34],
    [4.4253383788467914e-36, 1.2314290226622724e-35],
];
const HIGH: [f64; 48] = [
    -0.09676640803597256,
    -0.11382994278969562,
    0.011094193717981373,
    0.03998507723010046,
    0.006169274924227218,
    -0.009045721130663608,
    -0.0025028746161728124,
    0.0016068866112965766,
    0.00062072462214061,
    -0.0002349174881749174,
    -0.00012509096771555554,
    2.9495381181412706e-05,
    2.0956392214324208e-05,
    -2.884316630461522e-06,
    -2.9561637245971628e-06,
    1.2239898212545301e-07,
    3.4864493364544337e-07,
    3.011383320752021e-08,
    -3.25670714859427e-08,
    -9.677582460946082e-09,
    1.7261078050575585e-09,
    1.6251859729049112e-09,
    1.7218864154949948e-10,
    -1.7678587172021628e-10,
    -7.066791419755085e-11,
    6.803338321321289e-12,
    1.2376159412323824e-11,
    2.3685863277772722e-12,
    -1.2781960516961028e-12,
    -7.355505323206349e-13,
    5.49428816580438e-16,
    1.2198492848223617e-13,
    3.453238693826164e-14,
    -1.1002865916099612e-14,
    -9.1252241317452e-15,
    -6.713759095722084e-16,
    1.4309851831375066e-15,
    5.294654154837415e-16,
    -1.093852945227225e-16,
    -1.285923270379385e-16,
    -1.6263952305884875e-17,
    1.9490789677071616e-17,
    8.618300778235819e-18,
    -1.2892492619771646e-18,
    -2.022686741368638e-18,
    -3.2673284304597054e-19,
    3.1238604538145536e-19,
    1.8344588689113506e-19,
];

fn polynomial<S: Scalar>(a: S, coefficients: [f64; 5]) -> S {
    let [p, q, r, s, t] = coefficients.map(S::from_f64);
    a * a * a * a * (p - a * (q - a * (r - a * (s - t * a))))
}
fn pair_polynomial<S: Scalar>(a: S) -> S {
    polynomial(a, [126., 420., 540., 315., 70.])
}
pub fn scaled_mixing_integral<S: Scalar>(x: S, local: bool) -> S {
    let c = S::from_f64;
    let left = c(ION_MIXING_JOIN_LOW.value);
    let right = c(ION_MIXING_JOIN_HIGH.value);
    let a = S::select_less(x, right, || x, || right);
    let (mut series, mut logarithm) = (S::ZERO, S::ZERO);
    for &[l, s] in LOW.iter().rev() {
        series = series * a + c(s);
        logarithm = logarithm * a + c(l);
    }
    let lo = series - a.log() * logarithm;
    let b = S::select_less(x, left, || left, || x);
    let z4 = (left / b).sqrt();
    let u = c(2.) * z4.sqrt().sqrt() - S::ONE;
    let (mut next, mut after) = (S::ZERO, S::ZERO);
    for &h in HIGH[1..].iter().rev() {
        (next, after) = (c(h) + c(2.) * u * next - after, next);
    }
    let hi = (c(0.25) + z4 * (c(HIGH[0]) + u * next - after)) / b;
    let t = (S::select_less(a, left, || left, || a) / left).log() / (right / left).log();
    let lower = (t + t).center() < S::Real::ONE;
    let d = if lower { t } else { S::ONE - t };
    let weight = if local {
        d * pair_polynomial(d)
    } else {
        polynomial(d, [35., 84., 70., 20., 0.])
    };
    if lower {
        lo + weight * (hi - lo)
    } else {
        hi + weight * (lo - hi)
    }
}

pub fn liquid_kernels<S: Scalar>(u: S) -> (S, S) {
    if u.center() < S::Real::ONE {
        (
            pair_polynomial(u),
            polynomial(u, [210., 720., 945., 560., 126.]),
        )
    } else {
        let b = S::ONE / u;
        (b, b * b)
    }
}

pub struct MixingInputs<'a, S> {
    pub g: &'a Geometry<S>,
    pub p: &'a Parameters<S>,
    pub length_m: S,
}

fn ionic_density<S: Scalar>(rho: S, x: &[S], charge: &[i32]) -> S {
    let mut sum = S::ZERO;
    for (&xi, &z) in x.iter().zip(charge) {
        if z != 0 {
            sum += xi * S::from_f64(f64::from(z) * f64::from(z));
        }
    }
    rho * sum * S::from_f64(0.5)
}

fn increment<S: Scalar>(zi: f64, zj: f64, q: impl Fn(f64) -> S) -> S {
    S::from_f64(zi * zj / 4.) * (q(zi * zj) - S::from_f64(0.5) * (q(zi * zi) + q(zj * zj)))
}

pub fn unequal_increment<S: Scalar>(
    record_index: usize,
    slope: S,
    ionic_molality: S,
    inputs: &MixingInputs<S>,
) -> Result<S, Failure> {
    let f = &inputs.p.fixed;
    let [_, i, j, _] = f.cation_mixing[record_index]
        .participants
        .map(|i| i as usize);
    let root = ionic_molality.sqrt();
    Ok(increment(
        f.charge_number[i] as f64,
        f.charge_number[j] as f64,
        |product| {
            let b = S::from_f64(6. * product) * slope;
            b * b * scaled_mixing_integral(b * root, false)
        },
    ))
}

pub fn mixing_record<S: Scalar>(
    record_index: usize,
    first_triple: usize,
    solvent_mass: S,
    inputs: &MixingInputs<S>,
) -> Result<S, Failure> {
    let MixingInputs { g, p, length_m: l } = *inputs;
    let f = &p.fixed;
    let record = &f.cation_mixing[record_index];
    let [_, i, j, _] = record.participants.map(|a| a as usize);
    let c = S::from_f64;
    let reference = c(record.reference_density_kg_per_m3);
    let u = g.rho * solvent_mass / reference;
    let scaled = g.rho / reference;
    let (pair, triple) = match record.kernel {
        IonMixingKernel::L => liquid_kernels(u),
        IonMixingKernel::X => {
            let v = c(2.) * u / (S::ONE + u);
            let mut pair = v * v * v * v;
            if record.contact == IonMixingContact::Additive {
                let b = g.d[i] * g.d[j] / (g.d[i] + g.d[j]);
                let packing = c(record.reference_packing_fraction);
                pair *= (S::ONE + contact_departure(b, g.zeta[2], g.eta))
                    / (S::ONE + contact_departure(b, packing * g.ratio, packing));
            }
            (pair, pair)
        }
        IonMixingKernel::Legacy => return Err(Failure::Shape("expected local mixing record")),
    };
    let mut psi = S::ZERO;
    for (k, &counter) in record.counter_ions.iter().enumerate() {
        psi += g.x[counter as usize] * p.cation_triple_mixing[first_triple + k];
    }
    let mut energy =
        c(2.) * scaled * p.cation_pair_mixing[record_index] * pair + scaled * scaled * triple * psi;
    let z = &f.charge_number;
    if record.unsymmetrical(z) {
        let ionic = ionic_density(g.rho, &g.x, z);
        if ionic.center() > S::Real::ZERO {
            let h = if u.center() < S::Real::ONE {
                u * pair_polynomial(u)
            } else {
                S::ONE
            };
            let scale = c(8. * PI * PARTICLES_PER_MOL) * l;
            let kappa = (scale * ionic).sqrt();
            let theta = increment(z[i] as f64, z[j] as f64, |product| {
                c(product * product)
                    * scale
                    * l
                    * l
                    * scaled_mixing_integral(c(product) * l * kappa, true)
            });
            energy += c(2.) * g.rho * h * theta;
        }
    }
    Ok(g.x[i] * g.x[j] * energy)
}

/// Use the density recovered from the central volume and amounts. The length
/// is evaluated at that same temperature and density, independently of pairing.
pub fn mixing_energy_order(
    _g_center_t: f64,
    g_center_rho: f64,
    x_center: &[f64],
    p: &Parameters<f64>,
    length_m: f64,
) -> usize {
    let f = &p.fixed;
    let z = &f.charge_number;
    for record in &f.cation_mixing {
        if record.kernel == IonMixingKernel::Legacy {
            continue;
        }
        let [s, i, j, _] = record.participants.map(|a| a as usize);
        let local = record.unsymmetrical(z);
        if record.kernel == IonMixingKernel::L || local {
            let solvent = |i: usize| f.molar_mass_kg_per_mol[i] * x_center[i];
            let mut mass = solvent(s);
            for &a in &record.additional_solvents {
                mass += solvent(a as usize);
            }
            if g_center_rho * mass / record.reference_density_kg_per_m3 == 1. {
                return 4;
            }
        }
        if local {
            let ionic = ionic_density(g_center_rho, x_center, z);
            if ionic <= 0. {
                continue;
            }
            let kappa = ((8. * PI * PARTICLES_PER_MOL) * length_m * ionic).sqrt();
            let (a, b) = (z[i] as f64, z[j] as f64);
            for product in [a * a, a * b, b * b] {
                let y = product * length_m * kappa;
                if y == ION_MIXING_JOIN_LOW.value || y == ION_MIXING_JOIN_HIGH.value {
                    return 4;
                }
            }
        }
    }
    5
}
