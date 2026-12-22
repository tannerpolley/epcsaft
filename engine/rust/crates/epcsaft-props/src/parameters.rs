//! Canonical row-major parameter coordinates shared by admission and differentiation.
pub(crate) mod properties;
use epcsaft_core::{
    Failure, Parameters, Scalar, WiderFloat, numerical_policy::CLOSE_PACKING_FRACTION,
    parameters::*,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

pub(crate) fn invalid(message: impl Into<String>) -> Failure {
    Failure::Declaration(message.into(), None)
}
pub(crate) fn require(ok: bool, message: &str) -> Result<(), Failure> {
    if ok { Ok(()) } else { Err(invalid(message)) }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Layout {
    Single,
    Charged,
    NeutralDielectric,
    ComponentPair,
    SitePair,
}
use Layout::*;
use TemperatureLaw as Law;

// The same table supplies scalar reads, writes, and lifts to every jet width.
macro_rules! families {
    (@empty scalar, $ty:ident) => { $ty::ZERO };
    (@empty vector, $ty:ident) => { Vec::new() };
    (@copy scalar, $dst:expr, $src:expr, $ty:ident) => { $dst = $ty::from_f64($src) };
    (@copy vector, $dst:expr, $src:expr, $ty:ident) => {{
        $dst.clear();
        $dst.extend($src.iter().copied().map($ty::from_f64));
    }};
    (@view scalar, $field:expr) => { std::slice::from_ref(&$field) };
    (@view vector, $field:expr) => { &$field };
    (@slots scalar, $field:expr, $size:ident) => { std::slice::from_mut(&mut $field) };
    (@slots vector, $field:expr, $size:ident) => {{
        if $field.len() < $size {
            $field.resize($size, S::ZERO);
        }
        &mut $field
    }};
    ($($variant:ident => $kind:ident($field:ident), $layout:ident, $law:expr;)*) => {
        /// Discriminants follow the native parameter record order.
        #[derive(Clone, Copy, Debug, Eq, PartialEq, PartialOrd, Ord, Hash)]
        #[repr(u8)]
        pub enum ParameterFamily { $($variant,)* }

        pub(crate) fn empty<S: Scalar>(p: &Parameters) -> Parameters<S> {
            Parameters { fixed: p.fixed.clone(), $($field: families!(@empty $kind, S),)* }
        }

        fn copy_values<S: Scalar>(p: &Parameters, out: &mut Parameters<S>) {
            $(families!(@copy $kind, out.$field, p.$field, S);)*
        }

        impl ParameterFamily {
            pub const ALL: [Self; [$(stringify!($variant),)*].len()] = [$(Self::$variant,)*];

            pub fn layout(self) -> Layout {
                match self { $(Self::$variant => $layout,)* }
            }

            pub fn law(self) -> Option<Law> {
                match self { $(Self::$variant => $law,)* }
            }

            pub fn values<S>(self, p: &Parameters<S>) -> &[S] {
                match self { $(Self::$variant => families!(@view $kind, p.$field),)* }
            }

            pub(crate) fn slots<S: Scalar>(self, p: &mut Parameters<S>, size: usize) -> &mut [S] {
                match self { $(Self::$variant => families!(@slots $kind, p.$field, size),)* }
            }
        }
    }
}
families! {
    SegmentCount => vector(segment_count), Single, None;
    SigmaConstant => vector(sigma_constant), Single, None;
    DispersionEnergyOverK => vector(dispersion_energy_over_k), Single, None;
    Kij => vector(k_ij), ComponentPair, Some(Law::Kij);
    Lij => vector(l_ij), ComponentPair, Some(Law::Lij);
    AssociationEnergyOverK => vector(association_energy_over_k), SitePair, Some(Law::AssociationEnergyOverK);
    AssociationVolume => vector(association_volume), SitePair, Some(Law::AssociationVolume);
    BornDiameter => vector(charging_diameter_angstrom), Charged, None;
    DebyeHuckelDiameter => vector(screening_diameter_angstrom), Charged, None;
    PackingDiameter => vector(packing_diameter_angstrom), Charged, None;
    IonSuppressionCoefficient => vector(ion_suppression_coefficient), Charged, None;
    BornCDielectric => scalar(charging_c_dielectric), Single, None;
    IonicRegionRelativePermittivity => scalar(ionic_region_relative_permittivity), Single, None;
    KijReciprocalTemperatureSlope => vector(k_ij_reciprocal_temperature_slope), ComponentPair, Some(Law::Kij);
    DielectricVolume => vector(dielectric_volume_m3_per_mol), NeutralDielectric, None;
    DielectricTemperature => vector(dielectric_temperature_k), NeutralDielectric, None;
    CationPairMixing => vector(cation_pair_mixing), Single, None;
    CationTripleMixing => vector(cation_triple_mixing), Single, None;
    TemperatureLawCoefficient => vector(temperature_law_coefficient), Single, None;
    PathwayWeight => vector(pathway_weight), Single, None;
    MsaDiameter => vector(msa_diameter_angstrom), Charged, None;
    DipoleMoment => vector(dipole_moment_dipole_unit), Single, None;
    QuadrupoleMoment => vector(quadrupole_moment_dipole_unit_angstrom), Single, None;
    SigmaTermAmplitude => vector(sigma_term_amplitude), Single, None;
    PermittivityTermCoefficient => vector(permittivity_term_coefficient), Single, None;
    ContactDistance => vector(contact_distance_angstrom), SitePair, None;
    KijQQ => vector(k_ij_qq), ComponentPair, None;
    KijMuQ => vector(k_ij_mu_q), ComponentPair, None;
    Viscosity => vector(viscosity), Single, None;
    ThermalConductivity => vector(thermal_conductivity), Single, None;
    SelfDiffusion => vector(self_diffusion), Single, None;
    BinaryDiffusion => vector(binary_diffusion), Single, None;
    BinaryCorrection => vector(binary_correction), Single, None;
    Influence => vector(influence), Single, None;
    InfluenceCorrection => vector(influence_correction), Single, None;
}
use ParameterFamily::*;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ActiveParameter {
    pub family: ParameterFamily,
    pub indices: Vec<usize>,
}
impl ActiveParameter {
    pub fn validate(&self, p: &Parameters) -> Result<(), Failure> {
        self.validate_coordinate(p, true)
    }
    pub(crate) fn validate_coordinate(&self, p: &Parameters, active: bool) -> Result<(), Failure> {
        let f = &p.fixed;
        let family = self.family;
        let ix = &self.indices;
        let values = family.values(p);
        require(
            !ix.is_empty() && ix.iter().all(|&i| i < values.len()),
            "parameter index",
        )?;
        let i = ix[0];
        if f.groups.is_some()
            && matches!(
                family,
                SegmentCount
                    | SigmaConstant
                    | DispersionEnergyOverK
                    | DipoleMoment
                    | Kij
                    | Lij
                    | KijReciprocalTemperatureSlope
                    | SigmaTermAmplitude
            )
        {
            return Err(invalid("group-derived parameters are fixed (#475)"));
        }
        if family == SegmentCount
            && f.charge_graph.as_ref().is_some_and(|g| {
                g.chains.iter().any(|c| {
                    ix.contains(&c.component) && c.links.iter().any(|l| l.charged_bond.is_some())
                })
            })
        {
            return Err(invalid("charge graph bond capacity is fixed (#475)"));
        }
        let bi = f.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa);
        if bi && family == MsaDiameter {
            return require(
                ix.len() == 2
                    && i < ix[1]
                    && ix
                        .iter()
                        .all(|&j| f.charge_number.get(j).is_some_and(|&z| z != 0)),
                "symmetric-bimsa requires one common msa_diameter for both ions",
            );
        }
        if active
            && bi
            && matches!(
                family,
                BornDiameter | BornCDielectric | IonicRegionRelativePermittivity
            )
        {
            return Err(invalid("symmetric-bimsa does not consume Born coordinates"));
        }
        if active
            && local_field_permittivity(f.permittivity_form)
            && (matches!(
                family,
                IonSuppressionCoefficient
                    | BornCDielectric
                    | IonicRegionRelativePermittivity
                    | DielectricVolume
                    | DielectricTemperature
                    | PermittivityTermCoefficient
            ) || family == BornDiameter && !has_charging(f.electrolyte_form))
        {
            return Err(invalid("unconsumed coordinate on local-field permittivity"));
        }
        match family {
            _ if !active && !matches!(family, KijQQ | KijMuQ | MsaDiameter) => {}
            DebyeHuckelDiameter => require(
                !msa_screening(f.electrolyte_form),
                "screening diameter with MSA",
            )?,
            MsaDiameter => require(
                msa_screening(f.electrolyte_form),
                "MSA diameter without MSA",
            )?,
            SigmaTermAmplitude => {
                require(i < f.sigma_term_component.len(), "undeclared diameter term")?
            }
            PermittivityTermCoefficient => {
                let c = *f
                    .permittivity_term_component
                    .get(i)
                    .ok_or(invalid("undeclared permittivity term"))?
                    as usize;
                let form = f.permittivity_form;
                require(
                    f.permittivity_term_power.get(i).is_some_and(|&k| k >= -1)
                        && (ion_only_permittivity(form)
                            || form.is(PermittivityForm::IonSuppression)
                                && f.charge_number.get(c) == Some(&0)
                            || solvent_weighted_permittivity(form)
                                && f.permittivity_solvent.get(c) == Some(&1)),
                    "unconsumed permittivity term",
                )?;
            }
            DipoleMoment | QuadrupoleMoment => {
                let count = if family == DipoleMoment {
                    &f.dipole_count
                } else {
                    &f.quadrupole_count
                };
                require(
                    values[i] > 0. && count.get(i).is_some_and(|&x| x > 0.),
                    "active polar moment and count must be positive",
                )?;
            }
            KijQQ | KijMuQ => {
                let mask = if family == KijQQ {
                    &f.k_ij_qq_declared
                } else {
                    &f.k_ij_mu_q_declared
                };
                require(
                    ix.iter().all(|&j| mask.get(j) == Some(&1)),
                    "undeclared polar pair coordinate",
                )?;
            }
            _ => {}
        }
        let n = p.component_count();
        let s = p.site_count();
        if active && f.association_volume_scale == AssociationVolumeScale::DiameterCubed {
            for (edge, &kind) in f.association_active.iter().enumerate() {
                if !association_uses_size_mixing(kind) {
                    continue;
                }
                let (a, b) = (
                    f.site_component[edge / s] as usize,
                    f.site_component[edge % s] as usize,
                );
                let slot = a.min(b) * n + a.max(b);
                require(
                    !(family == Lij && ix.contains(&slot)
                        || family == TemperatureLawCoefficient
                            && f.temperature_law_slot.iter().any(|&[t, k, l]| {
                                t == Law::Lij as i32
                                    && k as usize == slot
                                    && f.temperature_law_term_law[i] == l
                            })),
                    "diameter-cubed requires fixed zero l_ij",
                )?;
            }
        }
        let site = family.layout() == SitePair;
        match family.layout() {
            ComponentPair | SitePair => {
                let w = if site { s } else { n };
                require(w > 0, "empty pair coordinate")?;
                let j = i % w * w + i / w;
                require(
                    if i == j {
                        (site || !active) && ix.len() == 1
                    } else {
                        i < j && ix.as_slice() == [i, j]
                    },
                    "reciprocal parameter coordinate",
                )?;
                if !active {
                    return Ok(());
                }
                for &k in ix {
                    if site {
                        let edge = f.association_active[k];
                        require(
                            edge != 0
                                && (edge == ASSOCIATION_ION_PAIR_EDGE)
                                    == (family == ContactDistance),
                            "inactive or incompatible association coordinate",
                        )?;
                        require(
                            !f.association_thermal_rule
                                .iter()
                                .any(|r| [r.edge, r.mirror].contains(&(k as i32))),
                            "unconsumed law-owned coordinate",
                        )?;
                    }
                    require(
                        family != KijReciprocalTemperatureSlope
                            || f.k_ij_reference_temperature_k[k] > 0.,
                        "slope without reference temperature",
                    )?;
                    require(
                        !f.temperature_law_slot.iter().any(|&[t, j, _]| {
                            family.law().is_some_and(|l| l as i32 == t) && j as usize == k
                        }),
                        "unconsumed law-owned coordinate",
                    )?;
                }
            }
            layout => {
                require(ix.len() == 1, "scalar parameter coordinate")?;
                if layout == Charged {
                    require(
                        f.charge_number.get(i).is_some_and(|&z| z != 0),
                        "electrolyte coordinate needs charged slot",
                    )?
                }
                if layout == NeutralDielectric {
                    require(
                        f.charge_number.get(i) == Some(&0)
                            && density_temperature_permittivity(f.permittivity_form),
                        "neutral density-temperature slot",
                    )?
                }
            }
        }
        Ok(())
    }
}
pub(crate) fn lift<S: Scalar>(
    p: &Parameters,
    active: &[ActiveParameter],
    values: &[S],
) -> Parameters<S> {
    let mut result = empty(p);
    lift_into(p, active, values.iter().copied(), &mut result);
    result
}

pub(crate) fn lift_into<S: Scalar>(
    p: &Parameters,
    active: &[ActiveParameter],
    values: impl Iterator<Item = S>,
    result: &mut Parameters<S>,
) {
    if !Arc::ptr_eq(&result.fixed, &p.fixed) {
        result.fixed = p.fixed.clone();
    }
    copy_values(p, result);
    for (a, value) in active.iter().zip(values) {
        let slots = a.family.slots(result, 0);
        for &i in &a.indices {
            slots[i] = value
        }
    }
}
pub(crate) fn verify_slots(name: &str, decoded: &[f64], fitted: &[f64]) -> Result<(), Failure> {
    if decoded.len() != fitted.len() {
        return Err(invalid(format!(
            "fitted {name} slot count differs from the document's"
        )));
    }
    if let Some(i) = decoded
        .iter()
        .zip(fitted)
        .position(|(a, b)| a.to_bits() != b.to_bits())
    {
        return Err(invalid(format!(
            "fitted {name} slot {i} has no document entry"
        )));
    }
    Ok(())
}

pub(crate) fn excluded(f: &FixedParameters, i: usize, j: usize) -> bool {
    f.ionic_dispersion.is(IonicDispersion::ExcludeSameSign)
        && i64::from(f.charge_number[i]) * i64::from(f.charge_number[j]) > 0
        && !(f.molecular_ion.get(i) == Some(&1) && f.molecular_ion.get(j) == Some(&1))
}
pub(crate) fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.
}

pub(crate) fn validate_bimsa(p: &Parameters) -> Result<(), Failure> {
    let f = &p.fixed;
    if !f.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa) {
        return Ok(());
    }
    let s = p.site_count();
    require(
        f.permittivity_form.declared() && p.msa_diameter_angstrom.len() == f.charge_number.len(),
        "symmetric-bimsa requires permittivity and explicit msa_diameter",
    )?;
    require(
        f.site_multiplicity.len() == s
            && (f.site_pathway.is_empty() || f.site_pathway.len() == s)
            && (f.site_correction.is_empty() || f.site_correction.len() == s),
        "symmetric-bimsa invalid site arrays",
    )?;
    let (mut ends, mut edges) = (0, 0);
    for (i, &c) in f.site_component.iter().enumerate() {
        let c = c as usize;
        if f.charge_number[c] == 0 {
            continue;
        }
        ends += 1;
        require(
            f.site_pathway.get(i).copied().unwrap_or(0) == 0
                && f.site_correction.get(i).copied().unwrap_or(0) == 0,
            "symmetric-bimsa requires unweighted and uncorrected ion sites",
        )?;
        require(
            f.site_multiplicity[i] == 1,
            "symmetric-bimsa requires unit ion multiplicity",
        )?;
        for (j, &d) in f.site_component.iter().enumerate() {
            let k = i * s + j;
            if f.association_active[k] == 0 {
                continue;
            }
            edges += 1;
            let d = d as usize;
            let diameter = p.msa_diameter_angstrom[c];
            require(
                f.association_active[k] == ASSOCIATION_ION_PAIR_EDGE
                    && i64::from(f.charge_number[c]) + i64::from(f.charge_number[d]) == 0,
                "symmetric-bimsa requires one opposite equal-magnitude ion pair only",
            )?;
            require(
                positive(diameter) && diameter == p.msa_diameter_angstrom[d],
                "symmetric-bimsa requires equal positive msa_diameter",
            )?;
            require(
                p.contact_distance_angstrom.len() == s * s
                    && p.contact_distance_angstrom[k] > 0.
                    && p.contact_distance_angstrom[k] <= diameter,
                "symmetric-bimsa requires 0 < a <= D",
            )?;
        }
    }
    require(
        f.charge_number.iter().filter(|&&z| z != 0).count() == 2 && ends == 2 && edges == 2,
        "symmetric-bimsa requires two ions with one ion-pair edge",
    )
}

pub(crate) fn admit_structure(p: &mut Parameters) -> Result<(), Failure> {
    if p.fixed.groups.is_some() {
        admit_groups(p)?
    }
    let f = &p.fixed;
    let Some(graph) = &f.charge_graph else {
        return Ok(());
    };
    let n = f.charge_number.len();
    require(
        !f.ideal_gas && !graph.chains.is_empty() && p.segment_count.len() == n,
        "charge graph requires PC-SAFT and nonempty chains",
    )?;
    let capacity: BTreeMap<_, _> = if let Some(g) = &f.groups {
        g.bonds
            .iter()
            .map(|b| ((b.first, b.second), b.count))
            .collect()
    } else {
        p.segment_count
            .iter()
            .enumerate()
            .map(|(i, &m)| ((i, i), m - 1.))
            .collect()
    };
    let mut allocated = BTreeMap::new();
    let mut seen = BTreeSet::new();
    const LIMIT: i64 = 1 << f64::MANTISSA_DIGITS;
    let exact = |x: f64| x.abs() <= LIMIT as f64 && x.trunc() == x;
    for chain in &graph.chains {
        let c = chain.component;
        require(
            c < n
                && seen.insert(c)
                && exact(chain.denominator)
                && chain.denominator > 0.
                && chain.centers.len() == chain.links.len() + 1,
            "charge graph component, denominator or link count",
        )?;
        let mut sum = 0_i64;
        for center in &chain.centers {
            let owner = f.groups.as_ref().map_or(Some(center.row), |g| {
                g.rows.get(center.row).map(|r| r.component)
            });
            require(
                owner == Some(c)
                    && exact(center.numerator)
                    && center.gaussian_width.is_none_or(positive),
                "charge center owner, numerator or width",
            )?;
            sum += center.numerator as i64;
            require(sum.abs() <= LIMIT, "charge prefix overflow")?;
        }
        let denominator = chain.denominator as i64;
        require(
            sum % denominator == 0 && sum / denominator == i64::from(f.charge_number[c]),
            "charge graph molecular charge mismatch",
        )?;
        for (i, link) in chain.links.iter().enumerate() {
            require(positive(link.length), "charge graph link length")?;
            if let Some(b) = link.charged_bond {
                let pair = |i: usize, j: usize| (i.min(j), i.max(j));
                let key = pair(b.first, b.second);
                require(
                    key == pair(chain.centers[i].row, chain.centers[i + 1].row)
                        && positive(b.count),
                    "charged bond packing rows",
                )?;
                let used = allocated.entry(key).or_insert(WiderFloat::ZERO);
                *used += WiderFloat::from_f64(b.count);
                require(
                    capacity
                        .get(&key)
                        .is_some_and(|&max| *used <= WiderFloat::from_f64(max)),
                    "charged bond count exceeds packing capacity",
                )?;
            }
        }
    }
    Ok(())
}

fn admit_groups(p: &mut Parameters) -> Result<(), Failure> {
    let f = &p.fixed;
    let g = f.groups.as_ref().unwrap();
    let n = f.charge_number.len();
    let s = p.site_count();
    let r = g.rows.len();
    require(
        !f.ideal_gas
            && n > 0
            && r > 0
            && g.site_rows.len() == s
            && f.association_active.len() == s * s,
        "group rows and site topology",
    )?;
    require(
        (f.molecular_ion.is_empty() || f.molecular_ion.len() == n)
            && f.molecular_ion
                .iter()
                .enumerate()
                .all(|(i, &v)| v == 0 || v == 1 && f.charge_number[i] != 0)
            && (f.electrolyte_form.declared() || f.charge_number.iter().all(|&z| z == 0)),
        "group ion declarations",
    )?;
    require(
        !msa_screening(f.electrolyte_form) || p.msa_diameter_angstrom.len() == n,
        "grouped MSA requires explicit molecular msa_diameter",
    )?;
    require(
        f.cation_mixing.is_empty()
            && p.cation_pair_mixing.is_empty()
            && p.cation_triple_mixing.is_empty()
            && f.quadrupole_count.is_empty()
            && p.quadrupole_moment_dipole_unit_angstrom.is_empty()
            && !f.polar_family.is(PolarFamily::QuadrupoleQuadrupole)
            && !f.polar_family.is(PolarFamily::DipoleQuadrupole)
            && f.site_pathway.is_empty()
            && f.site_correction.is_empty()
            && p.pathway_weight.is_empty()
            && f.sigma_term_component.is_empty()
            && p.sigma_term_amplitude.is_empty(),
        "unsupported grouped molecular declarations",
    )?;
    require(
        [
            &p.k_ij,
            &p.l_ij,
            &p.k_ij_reciprocal_temperature_slope,
            &f.k_ij_reference_temperature_k,
        ]
        .into_iter()
        .flatten()
        .all(|&x| x == 0.)
            && f.temperature_law_slot
                .iter()
                .all(|t| t[0] > Law::Lij as i32),
        "molecular pair corrections with groups",
    )?;
    require(
        g.phi.is_empty() || g.phi.len() == n && g.phi.iter().copied().all(positive),
        "group phi",
    )?;
    for (&row, &c) in g.site_rows.iter().zip(&f.site_component) {
        require(
            g.rows.get(row).is_some_and(|a| a.component == c as usize),
            "group site owner",
        )?
    }
    let mut m = vec![0.; n];
    let mut sigma = m.clone();
    let mut epsilon = m.clone();
    let mut dipole = m.clone();
    let mut carriers = m.clone();
    let mut functions = BTreeSet::new();
    let mut first = vec![None; n];
    let mut count = vec![0; n];
    for (i, row) in g.rows.iter().enumerate() {
        let c = row.component;
        require(
            c < n
                && row.occurrences > 0
                && row.m.is_finite()
                && positive(row.sigma)
                && row.epsilon.is_finite()
                && row.epsilon >= 0.
                && row.dipole.is_finite()
                && row.dipole >= 0.,
            "group segment row",
        )?;
        if g.site_rows.contains(&i) || row.dipole != 0. {
            require(
                row.occurrences == 1 && functions.insert(c),
                "at most one polar or associating group occurrence",
            )?;
            dipole[c] = row.dipole;
            carriers[c] = f64::from(row.dipole > 0.);
        }
        first[c].get_or_insert(row);
        count[c] += 1;
        m[c] += row.m;
        sigma[c] += row.m * row.sigma * row.sigma * row.sigma;
        epsilon[c] += row.m * row.epsilon;
    }
    for c in 0..n {
        require(
            positive(m[c]) && sigma[c] > 0. && epsilon[c] > 0.,
            "group molecular totals",
        )?;
        if count[c] == 1 {
            let row = first[c].unwrap();
            sigma[c] = row.sigma;
            epsilon[c] = row.epsilon
        } else {
            sigma[c] = (sigma[c] / m[c]).cbrt();
            epsilon[c] /= m[c]
        }
        require(
            positive(sigma[c]) && positive(epsilon[c]),
            "group molecular projection",
        )?;
    }
    let mut bonds = BTreeSet::new();
    for b in &g.bonds {
        require(
            b.first <= b.second
                && b.second < r
                && g.rows[b.first].component == g.rows[b.second].component
                && bonds.insert((b.first, b.second))
                && b.count.is_finite()
                && b.count >= 0.,
            "group bond topology or count",
        )?
    }
    for (&(a, b), v) in &g.pairs {
        require(
            a < b && b < r && g.rows[a].component != g.rows[b].component,
            "group pair must join unlike components",
        )?;
        require(
            !excluded(f, g.rows[a].component, g.rows[b].component),
            "excluded group pair",
        )?;
        require(
            v.k.is_finite() && v.l.is_finite() && v.l < 1.,
            "group k_ij or l_ij",
        )?
    }
    for i in 0..r {
        for j in i + 1..r {
            let (a, b) = (g.rows[i].component, g.rows[j].component);
            require(
                a == b || excluded(f, a, b) || g.pairs.contains_key(&(i, j)),
                "missing unlike group pair",
            )?;
        }
    }
    if f.association_volume_scale == AssociationVolumeScale::DiameterCubed {
        for (i, &kind) in f.association_active.iter().enumerate() {
            require(
                !association_uses_size_mixing(kind)
                    || g.pair(g.site_rows[i / s], g.site_rows[i % s]).l == 0.,
                "diameter-cubed requires zero group l_ij",
            )?
        }
    }
    let project = |field: &mut Vec<f64>, derived: Vec<f64>| {
        require(
            field.is_empty() || *field == derived,
            "conflicting group-derived molecular parameter",
        )?;
        *field = derived;
        Ok::<_, Failure>(())
    };
    project(&mut p.segment_count, m)?;
    project(&mut p.sigma_constant, sigma)?;
    project(&mut p.dispersion_energy_over_k, epsilon)?;
    if dipole.iter().any(|&d| d != 0.) || f.polar_family.is(PolarFamily::DipoleDipole) {
        require(
            !f.polar_family.is(PolarFamily::None),
            "group dipole requires dipole-dipole",
        )?;
        project(&mut p.dipole_moment_dipole_unit, dipole)?;
        project(&mut Arc::make_mut(&mut p.fixed).dipole_count, carriers)?;
    } else {
        require(
            p.dipole_moment_dipole_unit.is_empty() && f.dipole_count.is_empty(),
            "unconsumed molecular dipole with groups",
        )?
    }
    Ok(())
}

pub(crate) fn validate_mixing(p: &Parameters) -> Result<(), Failure> {
    let f = &p.fixed;
    let mut pairs = BTreeSet::new();
    let mut triples = 0;
    let valid = |i: i32| (i as usize) < p.component_count();
    let z = |i: i32| i64::from(f.charge_number[i as usize]);
    require(
        p.cation_pair_mixing.len() == f.cation_mixing.len()
            && p.cation_pair_mixing
                .iter()
                .chain(&p.cation_triple_mixing)
                .all(|v| v.is_finite()),
        "cation mixing values",
    )?;
    for row in &f.cation_mixing {
        let [s, i, j, k] = row.participants;
        triples += row.triple_count();
        require(
            valid(s)
                && valid(i)
                && valid(j)
                && pairs.insert((i, j))
                && i < j
                && z(i) * z(j) > 0
                && f.electrolyte_form.declared(),
            "cation mixing participants",
        )?;
        if row.kernel == IonMixingKernel::Legacy {
            require(
                valid(k)
                    && z(i) * z(k) < 0
                    && row.counter_ions.is_empty()
                    && row.form != ElectrostaticMixing::Local
                    && row.contact == IonMixingContact::Unity
                    && row.reference_density_kg_per_m3 == 0.
                    && row.reference_packing_fraction == 0.,
                "cation mixing participants",
            )?;
        } else {
            require(
                k == -1
                    && matches!(
                        row.form,
                        ElectrostaticMixing::None | ElectrostaticMixing::Local
                    )
                    && positive(row.reference_density_kg_per_m3),
                "ion mixing kernel or reference density",
            )?;
            let packing = row.reference_packing_fraction;
            require(
                if row.contact == IonMixingContact::Unity {
                    packing == 0.
                } else {
                    row.kernel == IonMixingKernel::X
                        && packing > 0.
                        && packing < CLOSE_PACKING_FRACTION.value
                },
                "ion mixing reference packing",
            )?;
            let mut counters = BTreeSet::new();
            for &c in &row.counter_ions {
                require(
                    valid(c) && z(i) * z(c) < 0 && counters.insert(c),
                    "ion mixing counter-ion",
                )?
            }
        }
        require(
            row.form != ElectrostaticMixing::LegacyCations
                || z(i) > 0 && row.additional_solvents.is_empty(),
            "legacy mixing solvent",
        )?;
        let mut solvents = BTreeSet::new();
        for &c in std::iter::once(&s).chain(&row.additional_solvents) {
            require(
                valid(c)
                    && solvents.insert(c)
                    && z(c) == 0
                    && positive(f.molar_mass_kg_per_mol[c as usize]),
                "mixing requires neutral solvents with positive mass",
            )?
        }
        if row.form == ElectrostaticMixing::Unsymmetrical {
            require(
                solvents.contains(&row.reference_solvent)
                    && (row.slope_law as usize) < f.temperature_law_reference_k.len(),
                "mixing requires A_phi and reference solvent",
            )?;
            let mut intercept = false;
            for (k, &law) in f.temperature_law_term_law.iter().enumerate() {
                if law != row.slope_law {
                    continue;
                }
                let power = f.temperature_law_term_power[k];
                require((0..=3).contains(&power), "A_phi polynomial")?;
                if power == 0 {
                    require(
                        !intercept && p.temperature_law_coefficient[k] > 0.,
                        "A_phi intercept",
                    )?;
                    intercept = true;
                }
            }
            require(intercept, "missing A_phi intercept")?;
        } else {
            require(
                row.reference_solvent == -1 && row.slope_law == -1,
                "unconsumed A_phi",
            )?
        }
    }
    require(
        p.cation_triple_mixing.len() == triples,
        "cation triple count",
    )
}
