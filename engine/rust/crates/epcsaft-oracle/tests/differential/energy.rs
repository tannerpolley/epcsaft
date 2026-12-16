//! Full TVn contractions against the linked model and native contribution headers.
use epcsaft_core::{
    Failure, Jet, Parameters, Scalar, Taylor, WiderFloat, implicit::Lanes, parameters::*,
};
use epcsaft_eos::{State, association::SiteBase, bimsa, energy, helmholtz::IdealRequest, ideal::*};
use epcsaft_oracle::{
    compare::{Expected, Key, Mode, Row},
    protocol::{RequestCase, encode_f64},
    run_suite,
};
use std::{path::PathBuf, sync::Arc};

struct Fixture {
    name: &'static str,
    coordinates: Vec<&'static str>,
    center: Vec<f64>,
    branch: &'static str,
    direct: bool,
}
impl Fixture {
    fn new(name: &'static str) -> Self {
        let mut f = Self {
            name,
            coordinates: vec!["T", "V", "n0", "n1"],
            center: vec![330., 1. / 8000., 0.4, 0.6],
            branch: "state",
            direct: false,
        };
        match name {
            "field" | "weak" | "strong" => {
                f.direct = true;
                f.coordinates = vec!["p", "m", "lambda", "d", "k"];
                f.center = vec![
                    0.001,
                    if name == "field" { 0.0008 } else { 0.001 },
                    7.,
                    4.,
                    match name {
                        "weak" => 0.,
                        "strong" => 1e12,
                        _ => 200.,
                    },
                ];
            }
            "neutral" => {
                f.coordinates.push("k01");
                f.center.push(0.03);
            }
            "ideal" | "lower" | "upper" => {
                f.branch = "interval";
                f.center[0] = match name {
                    "lower" => 200.,
                    "upper" => 600.,
                    _ => 330.,
                };
            }
            "reverse_sites" => f.center.swap(2, 3),
            "absent" => {
                f.center[2] = 0.;
                f.center[3] = 1.;
            }
            name if name.starts_with("join_") => {
                let rho = match &name[5..9] {
                    "mass" => 128.,
                    "self" => 27.924360806498537,
                    "pair" => 223.3948864519883,
                    _ => unreachable!(),
                };
                let factor = match &name[10..] {
                    "lo" => 0.99,
                    "hi" => 1.01,
                    "at" => 1.,
                    _ => unreachable!(),
                };
                f.coordinates.extend(["n2", "n3"]);
                f.center = vec![298.15, 1. / (rho * factor), 0.875, 0.025, 0.025, 0.075];
            }
            "liquid" | "cross" | "join" | "below" | "above" => {
                let rho = match name {
                    "liquid" | "cross" => 104.,
                    "below" => 103. * 0.99,
                    "above" => 103. * 1.01,
                    _ => 103.,
                };
                f.coordinates.extend(["n2", "n3"]);
                f.center = vec![298.15, 1. / rho, 0.875, 0.025, 0.025, 0.075];
            }
            "local_salt" | "reverse_local" => {
                f.coordinates.push("n2");
                f.center = vec![310., 1. / 24000., 1., 0.1, 0.1];
                if name == "reverse_local" {
                    f.center[2..].reverse();
                }
            }
            "salt" | "msa" | "chain" | "paired" | "face" | "regular" | "dry" => {
                f.coordinates.push("n2");
                f.center = match name {
                    "dry" => vec![310., 1. / 8000., 0., 0.5, 0.5],
                    "regular" | "face" => vec![310., 1. / 24000., 1., 0., 0.],
                    _ => vec![310., 1. / 24000., 0.95, 0.025, 0.025],
                };
                if name == "regular" {
                    f.branch = "regular";
                }
                if name == "paired" {
                    f.coordinates.extend(["a", "d"]);
                    f.center.extend([3.5, 4.75]);
                }
            }
            _ => {}
        }
        f
    }

    fn packet<S: Scalar>(&self, v: &[S]) -> Parameters<S> {
        let mut p = Parameters::default();
        if self.direct {
            return p;
        }
        let name = self.name;
        let f = Arc::make_mut(&mut p.fixed);
        let c = S::from_f64;
        let values = |a: &[f64]| a.iter().copied().map(c).collect::<Vec<_>>();
        let n = self
            .coordinates
            .iter()
            .filter(|a| a.starts_with('n'))
            .count();
        f.charge_number = vec![0; n];
        p.k_ij = vec![S::ZERO; n * n];
        p.l_ij = p.k_ij.clone();
        f.relative_permittivity = vec![0.; n];
        if self.branch == "interval" {
            f.ideal_gas = true;
            f.molar_mass_kg_per_mol = vec![0.016043, 0.03007];
            return p;
        }
        if n == 2 {
            p.segment_count = values(&[1., 1.6069]);
            p.sigma_constant = values(&[3.7039, 3.5206]);
            p.dispersion_energy_over_k = values(&[150.03, 191.42]);
            match name {
                "neutral" => {
                    p.k_ij[1] = v[4];
                    p.k_ij[2] = v[4];
                }
                "grouped" => {
                    let row = |component, m, sigma, epsilon| SegmentRow {
                        component,
                        m,
                        sigma,
                        epsilon,
                        ..Default::default()
                    };
                    f.groups = Some(Arc::new(SegmentGroups {
                        pairs: [((0, 1), SegmentPair::default())].into(),
                        rows: vec![row(0, 1., 3.7039, 150.03), row(1, 1.6069, 3.5206, 191.42)],
                        bonds: vec![SegmentBond {
                            first: 1,
                            second: 1,
                            count: 0.6069,
                        }],
                        ..Default::default()
                    }));
                }
                "polar" | "dd" | "qq" => {
                    if name != "qq" {
                        f.dipole_count = vec![1., 0.];
                        p.dipole_moment_dipole_unit = values(&[1.5, 0.]);
                    }
                    if name != "dd" {
                        f.quadrupole_count = vec![0., 1.];
                        p.quadrupole_moment_dipole_unit_angstrom = values(&[0., 3.1]);
                    }
                    if name == "polar" {
                        f.polar_family = PolarFamily::DipoleQuadrupole.into();
                    }
                }
                _ => {
                    p.segment_count[1] = c(2.457);
                    p.sigma_constant[1] = c(3.6184);
                    p.dispersion_energy_over_k[1] = c(267.11);
                    f.site_component = vec![0, 0];
                    f.site_multiplicity = vec![1, 1];
                    f.association_active = if name == "inactive" {
                        vec![0; 4]
                    } else {
                        vec![0, 1, 1, 0]
                    };
                    if name == "reverse_sites" {
                        p.segment_count.reverse();
                        p.sigma_constant.reverse();
                        p.dispersion_energy_over_k.reverse();
                        f.site_component = vec![1, 1];
                    }
                    let e = if matches!(name, "strong_sites" | "reverse_sites") {
                        4500.
                    } else {
                        2425.7
                    };
                    p.association_energy_over_k = values(&[0., e, e, 0.]);
                    p.association_volume = values(&[0., 0.0451, 0.0451, 0.]);
                    if name == "corrected" {
                        f.site_correction = vec![1, 1];
                    }
                    if name == "weighted" {
                        f.site_pathway = vec![1, 1];
                        f.pathway_loading = [1, 0];
                        p.pathway_weight = values(&[0.3, 0.1, 0.2]);
                    }
                }
            }
            return p;
        }
        f.permittivity_form = PermittivityForm::IonSuppression.into();
        f.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
        p.ion_suppression_coefficient = vec![S::ZERO; n];
        if n == 4 {
            p.segment_count = values(&[1.2047, 1., 1., 1.]);
            p.sigma_constant = values(&[2.7927, 2.8, 3., 2.756]);
            p.dispersion_energy_over_k = values(&[353.95, 230., 230., 170.]);
            f.molar_mass_kg_per_mol = vec![0.0180153, 0.00694, 0.024305, 0.035453];
            f.charge_number = vec![0, 1, 2, -1];
            p.packing_diameter_angstrom = values(&[0., 2.5, 2.5, 2.5]);
            p.screening_diameter_angstrom = values(&[0., 3., 3., 3.]);
            f.relative_permittivity[0] = 78.09;
            f.electrolyte_form = ElectrolyteForm::Screening.into();
            let cross = name == "cross" || name.starts_with("join_");
            f.cation_mixing = vec![IonMixing {
                participants: [0, 1, 2, -1],
                counter_ions: vec![3],
                kernel: if cross {
                    IonMixingKernel::X
                } else {
                    IonMixingKernel::L
                },
                form: if cross {
                    ElectrostaticMixing::Local
                } else {
                    ElectrostaticMixing::None
                },
                reference_density_kg_per_m3: 1.6236289125000003,
                ..Default::default()
            }];
            if name.starts_with("join_") {
                f.molar_mass_kg_per_mol[0] = 0.01801528;
                f.cation_mixing[0].reference_density_kg_per_m3 = if name.starts_with("join_mass") {
                    128. * (0.01801528 * 0.875)
                } else {
                    500.
                };
                if name.starts_with("join_pair") {
                    f.relative_permittivity[0] /= 2.;
                }
            }
            p.cation_pair_mixing = values(&[-0.2]);
            p.cation_triple_mixing = values(&[0.02]);
            return p;
        }
        p.segment_count = values(&[1.2, 1., 1.]);
        p.sigma_constant = values(&[2.8, 2.85, 2.75]);
        p.dispersion_energy_over_k = values(&[340., 230., 170.]);
        f.molar_mass_kg_per_mol = vec![0.018, 0.023, 0.035];
        f.charge_number = vec![0, 1, -1];
        p.packing_diameter_angstrom = values(&[0., 2.5, 2.4]);
        p.screening_diameter_angstrom = values(&[0., 3., 3.]);
        p.charging_diameter_angstrom = values(&[0., 3.45, 4.1]);
        f.solvation_factor = vec![1.; 3];
        p.ionic_region_relative_permittivity = c(8.);
        f.relative_permittivity[0] = 78.;
        f.electrolyte_form = ElectrolyteForm::ScreeningCharging.into();
        if matches!(name, "local_salt" | "reverse_local") {
            f.permittivity_form = PermittivityForm::LocalFieldDensityIonSuppression.into();
            f.charging_work_form = ChargingWorkForm::DirectGasSafe;
            p.ionic_region_relative_permittivity = S::ZERO;
            f.solvation_factor.fill(0.);
            f.relative_permittivity.fill(0.);
            f.local_field_order = vec![0, 1, 2];
            f.local_field_orientation_law = vec![
                OrientationLaw::WaterReference,
                OrientationLaw::None,
                OrientationLaw::None,
            ];
            f.local_field_dipole = vec![6.138e-30, 0., 0.];
            f.local_field_polarizability = vec![1.636e-40, 0., 0.];
            f.local_field_reducing_volume = vec![0.; 3];
            f.local_field_suppression_volume =
                vec![0., 0.0001, 0.0001, 0.0001, 0., 0., 0.0001, 0., 0.];
            if name == "reverse_local" {
                for a in [
                    &mut p.segment_count,
                    &mut p.sigma_constant,
                    &mut p.dispersion_energy_over_k,
                    &mut p.packing_diameter_angstrom,
                    &mut p.screening_diameter_angstrom,
                    &mut p.charging_diameter_angstrom,
                ] {
                    a.reverse();
                }
                f.molar_mass_kg_per_mol.reverse();
                f.charge_number.reverse();
                f.local_field_order.reverse();
                f.local_field_orientation_law.reverse();
                f.local_field_dipole.reverse();
                f.local_field_polarizability.reverse();
                f.local_field_suppression_volume.reverse();
            }
        }
        if name == "dry" {
            f.permittivity_form = PermittivityForm::ComponentMixing.into();
            f.relative_permittivity = vec![78., 10., 12.];
        }
        if name == "chain" {
            p.segment_count[0] = c(2.);
            let chain = ChargeChain {
                component: 0,
                denominator: 1.,
                centers: [1., -1.]
                    .map(|numerator| ChargeCenter {
                        row: 0,
                        numerator,
                        gaussian_width: None,
                    })
                    .to_vec(),
                links: vec![ChargeLink {
                    length: 2.,
                    charged_bond: Some(SegmentBond {
                        first: 0,
                        second: 0,
                        count: 1.,
                    }),
                }],
            };
            f.charge_graph = Some(Arc::new(ChargeGraph {
                energy: ChargeEnergy::ChargedHardChain,
                chains: vec![chain],
            }));
        }
        if name == "msa" || name == "paired" {
            f.electrolyte_form = ElectrolyteForm::Msa.into();
            p.msa_diameter_angstrom = values(&[0., 4.75, 4.75]);
            if name == "paired" {
                f.electrolyte_form = ElectrolyteForm::SymmetricBiMsa.into();
                f.site_component = vec![1, 2];
                f.site_multiplicity = vec![1, 1];
                f.association_active =
                    vec![0, ASSOCIATION_ION_PAIR_EDGE, ASSOCIATION_ION_PAIR_EDGE, 0];
                p.association_energy_over_k = vec![S::ZERO; 4];
                p.association_volume = vec![S::ZERO; 4];
                p.contact_distance_angstrom = vec![S::ZERO, v[5], v[5], S::ZERO];
                p.msa_diameter_angstrom = vec![S::ZERO, v[6], v[6]];
            }
        }
        p
    }
    fn fingerprint(&self, seeds: &[f64]) -> String {
        let p = self.packet(&self.center);
        let f = &p.fixed;
        let mut token = format!("{}.v1", self.name);
        let mut append = |a: &[f64]| {
            for &v in a {
                token.push('.');
                token.push_str(&encode_f64(v));
            }
        };
        for a in [
            &self.center,
            &p.segment_count,
            &p.sigma_constant,
            &p.dispersion_energy_over_k,
        ] {
            append(a);
        }
        for a in [&f.charge_number, &f.site_component, &f.association_active] {
            append(&a.iter().map(|&x| x as f64).collect::<Vec<_>>());
        }
        for a in [
            &p.association_energy_over_k,
            &p.association_volume,
            &p.contact_distance_angstrom,
            &p.msa_diameter_angstrom,
            &p.cation_pair_mixing,
            &p.cation_triple_mixing,
            &f.relative_permittivity,
            &p.pathway_weight,
            &p.dipole_moment_dipole_unit,
            &p.quadrupole_moment_dipole_unit_angstrom,
        ] {
            append(a);
        }
        for a in [
            &f.form_identity(),
            &f.site_multiplicity,
            &f.site_pathway,
            &f.site_correction,
        ] {
            append(&a.iter().copied().map(f64::from).collect::<Vec<_>>());
        }
        append(&p.k_ij);
        if f.electrolyte_form.declared() {
            append(&p.packing_diameter_angstrom);
            append(&p.screening_diameter_angstrom);
            append(&f.molar_mass_kg_per_mol);
            append(&p.ion_suppression_coefficient);
            if has_charging(f.electrolyte_form) {
                append(&p.charging_diameter_angstrom);
            }
        }
        if local_field_permittivity(f.permittivity_form) {
            append(
                &f.local_field_order
                    .iter()
                    .map(|&i| i as f64)
                    .collect::<Vec<_>>(),
            );
            append(&f.local_field_dipole);
            append(&f.local_field_polarizability);
            append(&f.local_field_suppression_volume);
        }
        append(seeds);
        token
    }
}

type Values<S> = Vec<(String, S)>;
fn values<S: Lanes>(f: &Fixture, v: &[S], op: &str, order: usize) -> Result<Values<S>, Failure>
where
    S::Real: SiteBase,
{
    let mut out = vec![];
    let mut add = |name: &str, value: S| out.push((name.to_owned(), value));
    if f.direct {
        let inputs = bimsa::PairedInputs {
            positive: v[0],
            negative: v[1],
            lambda: v[2],
            diameter: v[3],
            strength: v[4],
        };
        let b = bimsa::paired_field(&inputs, &mut Default::default())?;
        let state = bimsa::field(b.u, &inputs);
        add("u", b.u);
        add("unpaired", b.unpaired);
        add("bonds", b.bonds);
        add("free_mean", b.free_mean);
        add("change", b.change);
        add("field_residual", state.residual);
        if order == 0 {
            add("field_slope", state.slope);
        }
        return Ok(out);
    }
    let p = f.packet(v);
    let mut s = State::new(v[0], v[1], v[2..2 + p.component_count()].to_vec());
    s.order = order;
    s.regular = f.branch == "regular";
    let intervals = p.fixed.ideal_gas.then(|| {
        vec![
            vec![Interval {
                lower: 200.,
                upper: 600.,
                lower_inclusive: true,
                upper_inclusive: true,
                correlation: Correlation {
                    form: Form::Polynomial(
                        vec![30., 0.04, -0.0001, 0.000001],
                        Anchor {
                            t: 300.,
                            h: 123.,
                            s: 5.
                        }
                    ),
                    source_pressure: 1e5
                }
            }];
            2
        ]
    });
    s.ideal = Some(IdealRequest {
        density_scale: S::ONE,
        clamp: true,
        intervals,
        pressure: 1e5,
    });
    let t = energy(&s, &p, &mut Default::default())?;
    assert_eq!(t.site_fraction.len(), p.site_count());
    let inserted = s
        .touched
        .iter()
        .any(|&i| s.amounts[i].center() == S::Real::ZERO);
    assert_eq!(t.ideal.is_some(), !inserted);
    assert_eq!(t.total.is_some(), !inserted);
    assert_eq!(t.ideal_thermal.is_some(), p.fixed.ideal_gas);
    if op == "energy_terms" {
        if !p.fixed.ideal_gas {
            for (name, value) in [
                ("hard_chain", t.hard_chain),
                ("dispersion", t.dispersion),
                ("association", t.association),
                ("dipolar", t.dipolar),
                ("screening", t.screening),
                ("charging", t.charging),
                ("cation_mixing", t.cation_mixing),
            ] {
                add(name, value);
            }
            if local_field_permittivity(p.fixed.permittivity_form) {
                add("dielectric", t.response.epsilon);
            }
            if matches!(f.name, "polar" | "dd" | "qq") {
                add("dd", t.dd);
                add("qq", t.qq);
                add("dq", t.dq);
            }
            for (i, &v) in t.site_fraction.iter().enumerate() {
                let original = if f.name == "reverse_sites" { 1 - i } else { i };
                add(&format!("site_fraction.{original}"), v);
            }
        }
        if order == 0 {
            add(
                "maximum_energy_order",
                S::from_f64(t.availability.residual as f64),
            );
        }
        if let Some(v) = t.ideal_mechanical {
            add("ideal_mechanical", v);
        }
        if let Some(v) = t.ideal_thermal {
            add("ideal_thermal", v);
        }
    }
    add("residual", t.residual);
    if let Some(v) = t.ideal {
        add("ideal", v);
    }
    if let Some(v) = t.total {
        add("total", v);
    }
    Ok(out)
}

fn unit(key: &str) -> &'static str {
    match key {
        "bonds" | "free_mean" | "change" => "per_A3",
        "ideal" | "total" | "ideal_mechanical" | "ideal_thermal" | "residual" => "mol",
        _ => "1",
    }
}

struct Path<'a> {
    label: &'a str,
    mode: &'a str,
    order: usize,
    seeds: Vec<f64>,
}
fn case<S: Lanes>(f: &Fixture, base: &str, path: &Path, action: bool) -> RequestCase
where
    S::Real: SiteBase,
{
    let Path {
        label,
        mode,
        order,
        seeds,
    } = path;
    let order = *order;
    let op = if f.direct {
        "paired_field"
    } else if action {
        "energy_action"
    } else {
        "energy_terms"
    };
    let id = format!("{op}.{}.{base}.{label}.{order}", f.name);
    let mut payload = vec![
        format!("{}.v1", f.name),
        f.fingerprint(seeds),
        if f.direct { "direct" } else { "tvn" }.into(),
        f.branch.into(),
        base.into(),
        mode.to_string(),
        order.to_string(),
        f.center.len().to_string(),
    ];
    payload.extend(f.coordinates.iter().map(|s| s.to_string()));
    let labels = (0..order).map(|i| i.to_string()).collect::<Vec<_>>();
    let indices = if order == 0 {
        "-".into()
    } else {
        labels.join(".")
    };
    payload.push(order.to_string());
    payload.extend(labels);
    payload.push(seeds.len().to_string());
    payload.extend(seeds.iter().copied().map(encode_f64));
    let mut v = f
        .center
        .iter()
        .copied()
        .map(S::from_f64)
        .collect::<Vec<_>>();
    for (k, row) in seeds.chunks_exact(v.len()).enumerate() {
        for (a, &b) in v.iter_mut().zip(row) {
            a.set(k + 1, S::Real::from_f64(b));
        }
    }
    let key = |name: &str| Key {
        case: id.clone(),
        observable: name.into(),
        order: order as u8,
        indices: indices.clone(),
        unit: unit(name).into(),
    };
    let rows = match values(f, &v, op, order) {
        Ok(result) => result
            .into_iter()
            .map(|(name, value)| {
                let mixed = *mode == "mixed";
                let lane = if mixed { (1 << order) - 1 } else { order };
                let factor = if mixed {
                    1
                } else {
                    (1..=order).product::<usize>()
                };
                let number = (value.get(lane) * S::Real::from_f64(factor as f64))
                    .binary()
                    .unwrap();
                let mut row = Expected::new(
                    Row {
                        key: key(&name),
                        value: Some(number),
                        cause: "-".into(),
                    },
                    if name == "maximum_energy_order" {
                        Mode::ExactBits
                    } else {
                        Mode::Relative1e12
                    },
                );
                // R is identically zero in units of u. The ideal thermal term is
                // independent of V, and linear in amounts at fixed temperature.
                if name == "field_residual" {
                    row.natural_scale = Some(bimsa::unpaired(
                        (f.center[0] + f.center[1]) / 2.,
                        f.center[2],
                        f.center[3],
                    ));
                }
                if name == "ideal_thermal"
                    && order > 0
                    && seeds.chunks_exact(v.len()).all(|r| r[0] == 0.)
                    && (order >= 2 || seeds[1] != 0.)
                {
                    row.natural_scale = Some(f.center[2..].iter().sum());
                }
                // Exact zeros under these labelled directions. Signed Taylor
                // projection cancels nonzero lower-order terms in each path.
                let zero_ideal = mixed
                    && (matches!(
                        *label,
                        "mixed" | "temperature" | "transverse" | "active" | "permutation"
                    ) || (*label == "linked" && order == 2)
                        || *label == "directions"
                        || (*label == "volume" && order >= 4 && !action));
                // Neither the hard chain nor neutral dispersion depends
                // on the paired diameter. Only dispersion depends on k01.
                let parameter_label = matches!(*label, "active")
                    || (*label == "permutation" && order == 3)
                    || (matches!(*label, "temperature" | "directions") && order == 5);
                if (parameter_label
                    && matches!(f.name, "neutral" | "paired")
                    && (name == "hard_chain" || (f.name == "paired" && name == "dispersion")))
                    || (name == "charging"
                        && matches!(*label, "mixed" | "temperature" | "volume" | "transverse")
                        && !f.direct)
                    || (zero_ideal
                        && (matches!(name.as_str(), "ideal" | "ideal_mechanical")
                            || (f.name == "ideal"
                                && matches!(name.as_str(), "ideal_thermal" | "total"))))
                    || (f.name == "absent" && name == "association" && *label == "mixed")
                    || (f.name == "chain" && *label == "transverse" && name == "screening")
                    || (f.name == "liquid" && name == "cation_mixing" && *label == "repeated1")
                    || (f.name == "field"
                        && *label == "temperature"
                        && order == 5
                        && name == "unpaired")
                {
                    row.natural_scale = Some(if f.direct {
                        bimsa::unpaired((f.center[0] + f.center[1]) / 2., f.center[2], f.center[3])
                    } else if unit(&name) == "mol" {
                        f.center[2..2 + f.coordinates.iter().filter(|a| a.starts_with('n')).count()]
                            .iter()
                            .sum()
                    } else {
                        1.
                    });
                }
                if base == "f64" && (4..=5).contains(&order) && !action {
                    let mut replay = row.candidate.key.clone();
                    replay.case = id.replace(".f64.", ".wide.");
                    if f.name == "strong_sites" && !mixed {
                        // Reverse component and reciprocal-site order together,
                        // then restore site labels before comparing the replay.
                        let mut reverse = replay.clone();
                        reverse.case = reverse.case.replace("strong_sites", "reverse_sites");
                        row.replays.push(reverse);
                    }
                    row.replays.push(replay);
                }
                row
            })
            .collect::<Vec<_>>(),
        Err(Failure::Unavailable { cause, .. })
            if matches!(cause.as_str(), "EnergyOrderUnavailable" | "IonicInsertion") =>
        {
            vec![Expected::new(
                Row {
                    key: key("residual"),
                    value: None,
                    cause,
                },
                Mode::ExactBits,
            )]
        }
        Err(e) => panic!("{id}: {e}"),
    };
    payload.push(rows.len().to_string());
    payload.extend(rows.iter().map(|r| r.candidate.key.observable.clone()));
    RequestCase {
        id,
        op: op.into(),
        payload,
        rows,
    }
}

fn sweep(f: &Fixture, cases: &mut Vec<RequestCase>) {
    let n = f.center.len();
    let axis = |index: usize| {
        let mut d = vec![0.; n];
        d[index] = if (!f.direct && index == 0) || f.center[index] == 0. {
            1.
        } else {
            f.center[index]
        };
        d
    };
    let mixed = |indices: &[usize]| {
        let mut seeds = vec![0.; n * ((1 << indices.len()) - 1)];
        for (j, &index) in indices.iter().enumerate() {
            let begin = n * ((1 << j) - 1);
            let mut direction = axis(index);
            // Balance the signed directional projection in reduced coordinates.
            if !f.direct && index == 0 {
                direction[0] = f.center[0];
            }
            if !f.direct
                && !f.name.starts_with("join_")
                && !matches!(f.name, "join" | "below" | "above")
            {
                direction[index] /= 16.;
            }
            seeds[begin..begin + n].copy_from_slice(&direction);
        }
        seeds
    };
    let mut add = |label: &str, mode: &str, order: usize, seeds: Vec<f64>, action: bool| {
        let path = Path {
            label,
            mode,
            order,
            seeds,
        };
        if mode == "series" {
            cases.push(case::<Taylor<f64, 6>>(f, "f64", &path, action));
            if order >= 4 {
                cases.push(case::<Taylor<WiderFloat, 6>>(f, "wide", &path, action));
                if f.name == "strong_sites" {
                    let reversed = Fixture::new("reverse_sites");
                    let mut seeds = path.seeds.clone();
                    for row in seeds.chunks_exact_mut(n) {
                        row.swap(2, 3);
                    }
                    cases.push(case::<Taylor<WiderFloat, 6>>(
                        &reversed,
                        "wide",
                        &Path { seeds, ..path },
                        action,
                    ));
                }
            }
        } else {
            cases.push(case::<Jet<f64, 32>>(f, "f64", &path, action));
            if (4..=5).contains(&order) && !action {
                cases.push(case::<Jet<WiderFloat, 32>>(f, "wide", &path, action));
            }
        }
    };
    add("center", "value", 0, vec![], false);
    if f.name.starts_with("join_")
        || matches!(
            f.name,
            "lower" | "upper" | "weak" | "strong" | "below" | "above" | "join"
        )
    {
        if f.name.starts_with("join_") || matches!(f.name, "below" | "above" | "join") {
            for order in 4..=5 {
                add("volume", "mixed", order, mixed(&vec![1; order]), true);
            }
        }
        return;
    }
    for i in 0..n {
        if f.center[i] == 0. && matches!(f.name, "face" | "dry") {
            continue;
        }
        for order in 1..=3 {
            let mut seeds = axis(i);
            seeds.resize(n * order, 0.);
            add(&format!("basis{i}"), "series", order, seeds, false);
        }
    }
    for order in 2..=3 {
        let axes = if f.direct {
            vec![0, 2, 3]
        } else {
            vec![0, 1, if f.name == "dry" { 3 } else { 2 }]
        };
        add("mixed", "mixed", order, mixed(&axes[..order]), false);
    }
    if matches!(
        f.name,
        "neutral" | "paired" | "chain" | "polar" | "local_salt" | "reverse_local"
    ) {
        add("linked", "value", 0, vec![], true);
        add("mixed", "mixed", 3, mixed(&[0, 1, 2]), true);
        for order in 1..=2 {
            add("linked", "mixed", order, mixed(&[0, 1][..order]), true);
        }
    }
    if matches!(f.name, "neutral" | "paired") {
        for order in 2..=3 {
            add(
                "active",
                "mixed",
                order,
                mixed(&[n - 1, 0, 1][..order]),
                false,
            );
            add(
                "permutation",
                "mixed",
                order,
                mixed(&[1, 0, n - 1][..order]),
                false,
            );
        }
    }
    if f.name == "face" {
        add("refusal", "mixed", 3, mixed(&[0, 1, 3]), true);
    }
    if f.name == "neutral" {
        add("refusal", "mixed", 6, vec![], true);
    }
    for order in 4..=5 {
        for i in 0..2 {
            let mut seeds = axis(i);
            seeds.resize(n * order, 0.);
            add(&format!("repeated{i}"), "series", order, seeds, false);
        }
    }
    if matches!(
        f.name,
        "neutral" | "paired" | "chain" | "polar" | "local_salt" | "reverse_local" | "field"
    ) {
        for order in 3..=5 {
            let axes = [0, 0, 1, 2, n - 1];
            let second = [1, 1, 2, 3, 0];
            for (label, indices) in [("temperature", axes), ("volume", second)] {
                add(label, "mixed", order, mixed(&indices[..order]), false);
            }
            if !f.direct {
                add("linked", "mixed", order, mixed(&vec![1; order]), true);
            }
        }
        if f.name == "neutral" {
            for order in 4..=5 {
                let mut seeds = mixed(&[0, 1, 2, 0, 4][..order]);
                // Three distinct physical motions plus one or two basis labels.
                for (j, k) in [1, 2, 3].into_iter().enumerate() {
                    seeds[((1 << j) - 1) * n + k] = f.center[k] / 32.;
                }
                add("directions", "mixed", order, seeds, false);
            }
        }
        let mut seeds = axis(1);
        for k in 2..=5 {
            seeds.extend(axis(1).into_iter().map(|v| if k % 2 == 0 { -v } else { v }));
        }
        add("nonlinear", "series", 5, seeds, false);
    }
    if f.name == "paired" || f.name == "chain" {
        let mut seeds = mixed(&[3, 3, 0, 1, 1]);
        for mask in [1, 2] {
            seeds[(mask - 1) * n + 4] = -f.center[3] / 16.;
        }
        add("transverse", "mixed", 5, seeds, false);
    }
}

#[test]
fn assembled_actions() {
    let mut cases = vec![];
    for name in [
        "field",
        "weak",
        "strong",
        "neutral",
        "ideal",
        "lower",
        "upper",
        "grouped",
        "dd",
        "qq",
        "polar",
        "strong_sites",
        "absent",
        "corrected",
        "weighted",
        "inactive",
        "salt",
        "local_salt",
        "reverse_local",
        "chain",
        "paired",
        "msa",
        "dry",
        "face",
        "regular",
        "liquid",
        "cross",
        "below",
        "join",
        "above",
        "join_self_lo",
        "join_self_at",
        "join_self_hi",
        "join_pair_lo",
        "join_pair_at",
        "join_pair_hi",
        "join_mass_lo",
        "join_mass_at",
        "join_mass_hi",
    ] {
        sweep(&Fixture::new(name), &mut cases);
    }
    let path = PathBuf::from(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap());
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/energy");
    assert!(
        run_suite(&path, &dir, &cases).unwrap(),
        "see {}",
        dir.display()
    );
}

// Exercise the same comparator as the live manifest with plausible corruptions.
#[test]
fn planted_action_and_status_defects_are_rejected() {
    use epcsaft_oracle::compare::{Disposition, compare};
    let mut cases = vec![];
    sweep(&Fixture::new("neutral"), &mut cases);
    sweep(&Fixture::new("join"), &mut cases);
    let residual = |case_id: &str| {
        cases
            .iter()
            .find(|c| c.id == case_id)
            .unwrap()
            .rows
            .iter()
            .find(|r| r.candidate.key.observable == "residual")
            .unwrap()
            .candidate
            .clone()
    };
    let check = |reference: Row, mutated: Row, estimates| {
        assert_eq!(
            compare(
                Some(reference),
                mutated,
                Mode::Relative1e12,
                None,
                estimates
            )
            .disposition,
            Disposition::Fail
        );
    };
    let derivative = residual("energy_terms.neutral.f64.mixed.3");
    check(
        derivative.clone(),
        Row {
            value: Some(0.),
            ..derivative
        },
        None,
    );
    let join = residual("energy_action.join.f64.volume.5");
    assert_eq!(join.cause, "EnergyOrderUnavailable");
    check(
        join.clone(),
        Row {
            value: Some(0.),
            cause: "-".into(),
            ..join
        },
        None,
    );
    let high = residual("energy_terms.neutral.f64.repeated1.5");
    let wrong = high.value.unwrap() * 1.01;
    check(
        high.clone(),
        Row {
            value: Some(wrong),
            ..high
        },
        Some((wrong.abs() * 1e-6, wrong.abs() * 1e-6)),
    );
}
