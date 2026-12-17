#![allow(dead_code, unused_imports)]
use epcsaft_core::{Parameters, numerical_policy::SolverOption};
use epcsaft_eq::declared::{
    AmountKind::{self, Free, Pinned},
    DeclaredInputs, DeclaredProblem, DeclaredTopology, EquilibriumPolicy, Feed, FeedKind,
    Intensive, ModelKind,
    PhaseKind::{self, Liquid, Vapor},
    PhaseSpec, Species, Specification, Tolerances,
};
use epcsaft_fit::observations::{ObservationKind::*, ObservationStatus::*, *};
pub use epcsaft_fit::{
    api::{
        FitControls, FitLoss, GaussianPrior, LossKind as L, NativeFitRequest as Request,
        NativeFitResult as Output,
    },
    coordinates::{
        Coordinate, CoordinateTarget, ParameterFamily as F, ReactionCoefficient as RC,
        ReactionCoordinate, ReactionLogPolynomial,
    },
    fit::{fit, fit_from_start},
    observations::{Observation, ObservationKind as K},
};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily, ThermochemistryRecord,
    density::DensityBranch,
    ideal::{Anchor, Correlation, Form, Interval},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
pub fn neutral(n: usize) -> Parameters {
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..n {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };

        add("charge_number", 0., "elementary-charge");
        add(
            "segment_count",
            [1., 1.6069, 2.002][i.min(2)],
            "dimensionless",
        );
        add(
            "sigma_constant",
            [3.7039, 3.5206, 3.6184][i.min(2)],
            "angstrom",
        );
        add(
            "dispersion_energy_over_k",
            [150.03, 191.42, 208.11][i.min(2)],
            "kelvin",
        );
        add(
            "molar_mass",
            [16.043, 30.07, 44.097][i.min(2)],
            "gram / mole",
        );
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: 0.,
                unit: "dimensionless".into(),
            });
        }
    }
    build_parameters(&d).unwrap()
}
pub fn phase(kind: PhaseKind, amount: AmountKind, support: &[usize]) -> PhaseSpec {
    PhaseSpec {
        name: format!("{kind:?}"),
        kind,
        amount,
        support: support.to_vec(),
        composition_guess: vec![],
        packing_guess: None,
    }
}
pub fn vle(n: usize, amount: AmountKind) -> DeclaredTopology {
    let s = (0..n).collect::<Vec<_>>();
    DeclaredTopology::new(phase(Liquid, Free, &s), vec![phase(Vapor, amount, &s)]).unwrap()
}
pub fn inputs(m: &HelmholtzModel, values: Vec<f64>) -> DeclaredInputs {
    let f = &m.parameters().fixed;
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: f
            .charge_number
            .iter()
            .enumerate()
            .map(|(i, &charge)| Species {
                id: format!("s{i}"),
                charge,
                molar_mass_kg_per_mol: f.molar_mass_kg_per_mol.get(i).copied().filter(|v| *v > 0.),
            })
            .collect(),
        specification: Specification {
            temperature: Intensive::Fixed(280.),
            pressure: Intensive::Fixed(5e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values,
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: None,
        solids: vec![],
        loading: None,
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: 1e-10,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
        limits: Default::default(),
    }
}
pub fn liquid(m: &HelmholtzModel, values: Vec<f64>, t: f64, p: f64) -> DeclaredProblem {
    let mut a = inputs(m, values);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    DeclaredProblem::new(
        DeclaredTopology::new(
            phase(Liquid, Free, &(0..a.species.len()).collect::<Vec<_>>()),
            vec![],
        )
        .unwrap(),
        a,
    )
    .unwrap()
}
pub fn water() -> Parameters {
    let mut d = ParameterDocument {
        component_ids: vec!["water".into(), "isobutanol".into()],
        site_component: vec![1, 1, 0, 0],
        site_multiplicity: vec![1, 1, 1, 1],
        ..Default::default()
    };
    d.base_choice = "pc-saft".into();
    d.association_choice = "general-site".into();
    d.electrolyte_choice = "born".into();
    d.ionic_dispersion_choice = "exclude-same-sign-ion-pairs".into();
    d.permittivity_choice = "ion-fraction-suppression".into();
    d.polar_choice = "none".into();
    let entries: &[(&str, &str, &[usize], f64, &str)] = &[
        (
            "component/water/molar_mass",
            "molar_mass",
            &[0],
            18.01528,
            "gram / mole",
        ),
        (
            "component/water/charge_number",
            "charge_number",
            &[0],
            0.0,
            "elementary-charge",
        ),
        (
            "component/water/dispersion_energy_over_k",
            "dispersion_energy_over_k",
            &[0],
            353.95,
            "kelvin",
        ),
        (
            "component/water/segment_count",
            "segment_count",
            &[0],
            1.2047,
            "dimensionless",
        ),
        (
            "component/water/solvation_factor",
            "solvation_factor",
            &[0],
            1.5,
            "dimensionless",
        ),
        (
            "component/isobutanol/molar_mass",
            "molar_mass",
            &[1],
            74.1216,
            "gram / mole",
        ),
        (
            "component/isobutanol/charge_number",
            "charge_number",
            &[1],
            0.0,
            "elementary-charge",
        ),
        (
            "component/isobutanol/dispersion_energy_over_k",
            "dispersion_energy_over_k",
            &[1],
            257.13,
            "kelvin",
        ),
        (
            "component/isobutanol/segment_count",
            "segment_count",
            &[1],
            2.844,
            "dimensionless",
        ),
        (
            "component/isobutanol/segment_diameter",
            "sigma_constant",
            &[1],
            3.5561,
            "angstrom",
        ),
        (
            "component/isobutanol/solvation_factor",
            "solvation_factor",
            &[1],
            1.5,
            "dimensionless",
        ),
        (
            "component/isobutanol/relative_permittivity/constant/constant",
            "relative_permittivity",
            &[1],
            17.2,
            "dimensionless",
        ),
        (
            "component/water/relative_permittivity/constant/constant",
            "relative_permittivity",
            &[0],
            78.09,
            "dimensionless",
        ),
        (
            "component/water/segment_diameter/constant-plus-sum-of-exponentials/constant",
            "sigma_constant",
            &[0],
            2.7927,
            "angstrom",
        ),
        (
            "component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude",
            "sigma_term_amplitude",
            &[0, 0],
            10.11,
            "angstrom",
        ),
        (
            "component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient",
            "sigma_term_exponent",
            &[0, 0],
            -0.01775,
            "1 / kelvin",
        ),
        (
            "component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude",
            "sigma_term_amplitude",
            &[1, 0],
            -1.417,
            "angstrom",
        ),
        (
            "component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient",
            "sigma_term_exponent",
            &[1, 0],
            -0.01146,
            "1 / kelvin",
        ),
        (
            "pair/isobutanol/water/k_ij",
            "k_ij",
            &[1, 0],
            -0.0071,
            "dimensionless",
        ),
        (
            "model/electrolyte/c_shell",
            "born_c_shell",
            &[],
            1.0,
            "dimensionless",
        ),
        (
            "model/electrolyte/c_dielectric",
            "born_c_dielectric",
            &[],
            1.0,
            "dimensionless",
        ),
        (
            "model/relative_permittivity/ion_fraction_suppression_coefficient",
            "ion_suppression_coefficient",
            &[],
            7.01,
            "dimensionless",
        ),
        (
            "model/relative_permittivity/ionic_region_relative_permittivity",
            "ionic_region_relative_permittivity",
            &[],
            8.0,
            "dimensionless",
        ),
        (
            "association/isobutanol/a/isobutanol/b/energy_over_k",
            "association_energy_over_k",
            &[0, 1],
            2514.3,
            "kelvin",
        ),
        (
            "association/isobutanol/a/isobutanol/b/volume",
            "association_volume",
            &[0, 1],
            0.00391,
            "dimensionless",
        ),
        (
            "wolbach-sandler",
            "association_combining_rule",
            &[0, 3, 0, 1, 2, 3],
            0.0,
            "dimensionless",
        ),
        (
            "wolbach-sandler",
            "association_combining_rule",
            &[1, 2, 0, 1, 2, 3],
            0.0,
            "dimensionless",
        ),
        (
            "association/water/a/water/b/energy_over_k",
            "association_energy_over_k",
            &[2, 3],
            2425.7,
            "kelvin",
        ),
        (
            "association/water/a/water/b/volume",
            "association_volume",
            &[2, 3],
            0.04509,
            "dimensionless",
        ),
    ];
    for &(id, k, x, m, u) in entries {
        d.entries.push(ParameterEntry {
            identity: id.into(),
            field: k.into(),
            index: x.to_vec(),
            magnitude: m,
            unit: u.into(),
        });
    }
    build_parameters(&d).unwrap()
}
pub fn model(p: &Parameters) -> HelmholtzModel {
    HelmholtzModel::new(p.clone(), vec![]).unwrap()
}
pub fn request() -> Request {
    Request {
        controls: FitControls {
            maximum_iterations: 100,
            maximum_elapsed_time_seconds: 600.,
            workers: 1,
            ..Default::default()
        },
        ..Default::default()
    }
}
pub fn coordinate(
    f: F,
    idx: &[usize],
    origin: f64,
    scale: f64,
    lower: f64,
    upper: f64,
) -> Coordinate {
    Coordinate {
        targets: vec![CoordinateTarget::new(f, idx.to_vec())],
        origin,
        scale,
        lower,
        upper,
        ..Default::default()
    }
}
pub fn rc(name: &str, coefficient: RC) -> Coordinate {
    Coordinate {
        reaction: Some(ReactionCoordinate {
            name: name.into(),
            coefficient,
            ..Default::default()
        }),
        ..Default::default()
    }
}
pub fn law() -> ReactionLogPolynomial {
    ReactionLogPolynomial {
        reference_temperature: 300.,
        temperature_min: 250.,
        temperature_max: 450.,
        standard_state_id: "eos-helmholtz-coordinate-basis".into(),
        ..Default::default()
    }
}
pub fn reactions() -> Vec<epcsaft_eq::declared::ReactionSpec> {
    use epcsaft_eq::declared::{ReactionLaw, ReactionSpec};
    [
        ("reaction_a", vec![1., -1., 0.]),
        ("reaction_b", vec![0., 1., -1.]),
    ]
    .into_iter()
    .map(|(n, s)| ReactionSpec {
        name: n.into(),
        stoichiometry: s,
        law: ReactionLaw::EquilibriumConstant(1.),
        reference: None,
    })
    .collect()
}
pub fn intercept(t: &[f64], y: &[f64], sigma: &[f64], d: f64, param: f64) -> Request {
    let mut r = request();
    for (i, v) in [
        (SolverOption::Function, 1e-16),
        (SolverOption::Gradient, 1e-14),
        (SolverOption::Parameter, param),
    ] {
        r.controls.solver_options.set(i, v).unwrap();
    }
    r.coordinates.coordinates.push(Coordinate {
        lower: -1.,
        upper: 1.,
        ..rc("reaction_a", RC::A)
    });
    r.calibration_laws
        .insert("reaction_a".into(), ReactionLogPolynomial { d, ..law() });
    r.calibration_laws.insert("reaction_b".into(), law());
    assert_eq!(t.len(), y.len());
    for (&temperature, &observed) in t.iter().zip(y) {
        r.observations.push(Observation {
            kind: K::LogEquilibriumConstant,
            temperature,
            reactions: reactions(),
            reaction: "reaction_a".into(),
            observed,
            ..Default::default()
        })
    }
    if !sigma.is_empty() {
        r.uncertainty = Some(epcsaft_fit::fit_measurement::MeasurementUncertainty {
            output_sigma: sigma.to_vec(),
            ..Default::default()
        })
    }
    r
}
pub fn prior(j: usize, m: f64, v: f64) -> GaussianPrior {
    GaussianPrior {
        coordinates: vec![j],
        mean: vec![m],
        covariance: vec![v],
        ..Default::default()
    }
}
pub fn stability(p: &Parameters, span: f64) -> Request {
    let k = p.k_ij[1];
    let mut r = request();
    r.coordinates
        .coordinates
        .push(coordinate(F::Kij, &[1, 2], k, 1., k - span, k + span));
    let mut l = phase(Liquid, Free, &[0, 1]);
    l.name = "L".into();
    l.composition_guess = vec![0.6, 0.4];
    let mut a = inputs(&model(p), l.composition_guess.clone());
    a.specification.temperature = Intensive::Fixed(293.15);
    a.specification.pressure = Intensive::Fixed(1e5);
    let s = Observation {
        kind: K::Stability,
        scale: 0.1,
        problem: Some(DeclaredProblem::new(DeclaredTopology::new(l, vec![]).unwrap(), a).unwrap()),
        ..Default::default()
    };
    r.observations = vec![
        Observation {
            kind: K::PhaseDensity,
            scale: 1000.,
            ..s.clone()
        },
        s,
    ];
    r
}
#[track_caller]
pub fn settled(out: Output) -> Output {
    assert!(
        out.usable && out.status == "converged",
        "{} {} {:?} {:?}",
        out.status,
        out.message,
        out.optimizer,
        out.objective_gradient
    );
    out
}
#[track_caller]
pub fn agree(a: f64, b: f64, at: f64, rt: f64) {
    assert!(
        a.is_finite() && b.is_finite() && (a - b).abs() <= at.max(rt * a.abs().max(b.abs())),
        "{a:?} vs {b:?}, atol={at}, rtol={rt}"
    )
}
#[track_caller]
pub fn ladder(exact: f64, h: f64, mut f: impl FnMut(f64) -> f64, scaled: bool) {
    let coarse = (f(h) - f(-h)) / (2. * h);
    let fine = (f(h / 2.) - f(-h / 2.)) / h;
    let tol = 5e-6
        * if scaled {
            fine.abs()
        } else {
            fine.abs().max(1.)
        };
    agree(exact, fine, tol, 0.);
    agree(exact, coarse, 4. * tol, 0.);
}
pub fn pure(propane: bool) -> Parameters {
    let mut p = neutral(1);
    let (m, s, e, w) = if propane {
        (2.002, 3.6184, 208.11, 0.044096)
    } else {
        (1.6069, 3.5206, 191.42, 0.03007)
    };
    p.segment_count[0] = m;
    p.sigma_constant[0] = s;
    p.dispersion_energy_over_k[0] = e;
    std::sync::Arc::make_mut(&mut p.fixed).molar_mass_kg_per_mol[0] = w;
    p
}
pub fn aqueous() -> Parameters {
    use epcsaft_core::parameters::{ElectrolyteForm, IonicDispersion, PermittivityForm};
    let mut p = neutral(3);
    let f = std::sync::Arc::make_mut(&mut p.fixed);
    p.segment_count = vec![1.2047, 1., 1.];
    p.sigma_constant = vec![2.7927, 2.8232, 2.756];
    f.sigma_term_component = vec![0, 0];
    p.sigma_term_amplitude = vec![10.11, -1.417];
    f.sigma_term_exponent = vec![-0.01775, -0.01146];
    p.dispersion_energy_over_k = vec![353.95, 230., 170.];
    f.molar_mass_kg_per_mol = vec![0.0180153, 0.02298977, 0.0354527];
    f.charge_number = vec![0, 1, -1];
    p.packing_diameter_angstrom = vec![0., 2.484416, 2.42528];
    p.screening_diameter_angstrom = p.packing_diameter_angstrom.clone();
    p.charging_diameter_angstrom = vec![0., 3.445, 4.1];
    f.solvation_factor = vec![1.5, 1., 1.];
    f.relative_permittivity = vec![78.09, 0., 0.];
    p.ion_suppression_coefficient = vec![0., 7.01, 7.01];
    f.electrolyte_form = ElectrolyteForm::ScreeningCharging.into();
    f.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
    f.permittivity_form = PermittivityForm::IonSuppression.into();
    p.ionic_region_relative_permittivity = 8.;
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, 1, 1, 0];
    p.association_energy_over_k = vec![0., 2425.7, 2425.7, 0.];
    p.association_volume = vec![0., 0.04509, 0.04509, 0.];
    p.k_ij[1] = -0.3;
    p.k_ij[3] = -0.3;
    p.k_ij[5] = 0.8;
    p.k_ij[7] = 0.8;
    p
}
pub fn p3(n: usize) -> ThermochemistryRecord {
    ThermochemistryRecord {
        standard_pressure: 1e5,
        formation_references: vec![],
        component_intervals: vec![
            vec![Interval {
                lower: 250.,
                upper: 350.,
                lower_inclusive: true,
                upper_inclusive: true,
                correlation: Correlation {
                    source_pressure: 1e5,
                    form: Form::Polynomial(
                        vec![30., 0.],
                        Anchor {
                            t: 300.,
                            h: 1000.,
                            s: 50.
                        }
                    )
                }
            }];
            n
        ],
    }
}
pub fn vapor(m: &HelmholtzModel, feed: Vec<f64>, t: f64, p: f64) -> DeclaredProblem {
    let top = DeclaredTopology::new(
        phase(Vapor, Free, &(0..feed.len()).collect::<Vec<_>>()),
        vec![],
    )
    .unwrap();
    let mut a = inputs(m, feed);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    DeclaredProblem::new(top, a).unwrap()
}
pub fn saturation(m: &HelmholtzModel, t: f64, p: f64) -> DeclaredProblem {
    let mut a = inputs(m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Free(Some(p));
    let mut l = phase(Liquid, Free, &[0]);
    let mut v = phase(Vapor, Pinned(0.), &[0]);
    l.composition_guess = vec![1.];
    v.composition_guess = vec![1.];
    DeclaredProblem::new(DeclaredTopology::new(l, vec![v]).unwrap(), a).unwrap()
}
pub fn density(temperature: f64, pressure: f64, x: &[f64], branch: DensityBranch) -> Observation {
    Observation {
        kind: K::Density,
        temperature,
        pressure,
        composition: x.to_vec(),
        branch,
        observed: 1.,
        form: ResidualForm::LogRatio,
        ..Default::default()
    }
}
pub fn addition(m: &HelmholtzModel) -> Observation {
    Observation {
        kind: K::AdditionEnthalpy,
        temperature: 280.,
        pressure: 1e5,
        branch: DensityBranch::Vapor,
        composition: vec![1., 0.],
        feed_amount: 0.2,
        problem: Some(vapor(m, vec![1., 1.], 300., 1e5)),
        final_problem: Some(vapor(m, vec![1.2, 1.], 300., 1e5)),
        ..Default::default()
    }
}
pub fn columns(
    p: &Parameters,
    r: &Request,
    z: &[f64],
) -> epcsaft_fit::evaluator::ObservationEvaluation {
    let mut e = epcsaft_fit::evaluator::ObservationEvaluator::new(p, r).unwrap();
    e.evaluate(z, true).unwrap().clone()
}
pub fn bubble(m: &HelmholtzModel, t: f64) -> DeclaredProblem {
    let mut a = inputs(m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Free(Some(1e5));
    DeclaredProblem::new(vle(2, Pinned(0.)), a).unwrap()
}
pub fn polynomial(l: &ReactionLogPolynomial) -> epcsaft_eq::declared::ReactionLaw {
    epcsaft_eq::declared::ReactionLaw::Correlation(epcsaft_eq::declared::ReactionLogPolynomial {
        coefficients: [l.a, l.b, l.c, l.d, l.e, l.f],
        reference_temperature: l.reference_temperature,
        temperature_min: l.temperature_min,
        temperature_max: l.temperature_max,
        standard_state_id: l.standard_state_id.clone(),
    })
}

pub fn associating_binary() -> Parameters {
    let mut p = neutral(2);
    let f = std::sync::Arc::make_mut(&mut p.fixed);
    p.segment_count = vec![4.5354, 2.1945];
    p.sigma_constant = vec![2.6019, 2.229];
    p.dispersion_energy_over_k = vec![204.0438, 141.66];
    f.molar_mass_kg_per_mol = vec![0.06108, 0.01801528];
    f.site_component = vec![0, 0, 1, 1];
    f.site_multiplicity = vec![2, 1, 2, 2];
    p.k_ij[1] = -0.052;
    p.k_ij[2] = -0.052;
    let n = f.site_component.len();
    f.association_active = vec![0; n * n];
    p.association_energy_over_k = vec![0.; n * n];
    p.association_volume = vec![0.; n * n];
    for (a, b, e, v) in [
        (0, 1, 2383.4744, 0.118488),
        (0, 3, 2093.8222, 0.1540467874409226),
        (1, 2, 2093.8222, 0.1540467874409226),
        (2, 3, 1804.17, 0.2039),
    ] {
        for k in [a * n + b, b * n + a] {
            f.association_active[k] = 1;
            p.association_energy_over_k[k] = e;
            p.association_volume[k] = v;
        }
    }
    p
}

pub fn nine_species() -> Parameters {
    let mut p = neutral(9);
    let f = std::sync::Arc::make_mut(&mut p.fixed);
    p.segment_count = vec![1.2047, 3.0353, 2.079, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    p.sigma_constant = vec![
        2.7927,
        3.0435,
        2.7852,
        3.48508556586,
        3.53543525721,
        2.9296,
        2.4422,
        3.4654,
        2.0177,
    ];
    f.sigma_term_component = vec![0, 0];
    p.sigma_term_amplitude = vec![10.11, -1.417];
    f.sigma_term_exponent = vec![-0.01775, -0.01146];
    p.dispersion_energy_over_k = vec![
        353.95,
        277.174,
        173.44025,
        232.687201645,
        453.265244384,
        70.0,
        249.26,
        500.0,
        650.0,
    ];
    f.molar_mass_kg_per_mol = vec![
        0.01801528, 0.06108, 0.04401, 0.06209, 0.10408, 0.0610168, 0.06001, 0.01902, 0.01701,
    ];
    f.charge_number = vec![0, 0, 0, 1, -1, -1, -2, 1, -1];
    p.packing_diameter_angstrom = vec![
        0.0,
        0.0,
        0.0,
        3.0668752979568,
        3.1111830263448,
        2.578048,
        2.149136,
        3.049552,
        1.775576,
    ];
    p.charging_diameter_angstrom = vec![
        0.0,
        0.0,
        0.0,
        3.53322927146,
        3.54107030822,
        3.0,
        3.0,
        1.218,
        3.08107689400404,
    ];
    f.solvation_factor = vec![1.5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    f.relative_permittivity = vec![78.41043478578715, 32.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    f.permittivity_term_component = vec![0, 0];
    p.permittivity_term_coefficient = vec![-0.36133766233691506, 0.00076555618295];
    f.permittivity_term_power = vec![1, 2];
    p.ion_suppression_coefficient = vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    f.site_component = vec![1, 1, 0, 0, 2, 2];
    f.site_multiplicity = vec![1, 1, 1, 1, 1, 1];
    use epcsaft_core::parameters::{ElectrolyteForm, IonicDispersion, PermittivityForm};
    f.permittivity_reference_temperature_k = vec![298.15; 9];
    p.screening_diameter_angstrom = p.packing_diameter_angstrom.clone();
    f.electrolyte_form = ElectrolyteForm::ScreeningCharging.into();
    f.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
    f.permittivity_form = PermittivityForm::IonSuppression.into();
    p.ionic_region_relative_permittivity = 8.;
    p.k_ij[18] = 0.013262879176919628;
    p.k_ij[2] = 0.013262879176919628;
    p.k_ij[1] = -0.07352749874985018;
    p.k_ij[9] = -0.07352749874985018;
    p.k_ij[54] = -0.25;
    p.k_ij[6] = -0.25;
    p.k_ij[63] = 0.25;
    p.k_ij[7] = 0.25;
    p.k_ij[72] = -0.25;
    p.k_ij[8] = -0.25;
    p.k_ij[31] = -0.00201813457644;
    p.k_ij[39] = -0.00201813457644;
    let n = f.site_component.len();
    f.association_active = vec![0; n * n];
    p.association_energy_over_k = vec![0.; n * n];
    p.association_volume = vec![0.; n * n];
    for (a, b, e, v) in [
        (0, 1, 2586.3, 0.03747),
        (2, 3, 2425.7, 0.04509),
        (4, 3, 1212.85, 0.04509),
        (5, 2, 1212.85, 0.04509),
        (0, 3, 2506.0, 0.0411037990944876),
        (1, 2, 2506.0, 0.0411037990944876),
    ] {
        for k in [a * n + b, b * n + a] {
            f.association_active[k] = 1;
            p.association_energy_over_k[k] = e;
            p.association_volume[k] = v;
        }
    }
    p
}

pub fn methanol() -> Parameters {
    let mut p = neutral(1);
    let f = std::sync::Arc::make_mut(&mut p.fixed);
    p.segment_count = vec![1.5255];
    p.sigma_constant = vec![3.23];
    p.dispersion_energy_over_k = vec![188.9];
    f.molar_mass_kg_per_mol = vec![0.032042];
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, 1, 1, 0];
    p.association_energy_over_k = vec![0.0, 2899.5, 2899.5, 0.0];
    p.association_volume = vec![0.0, 0.035176, 0.035176, 0.0];
    p
}
pub fn records(n: usize) -> ThermochemistryRecord {
    let mut v = p3(n);
    for group in &mut v.component_intervals {
        let q = &mut group[0];
        q.lower = 100.;
        q.upper = 550.;
        q.correlation.form = Form::HyperbolicFive(
            [45., 30., 500., 15., 1000.],
            Anchor {
                t: 298.15,
                h: 0.,
                s: 0.,
            },
        );
    }
    v
}
pub fn solved(kind: K, problem: &DeclaredProblem, phase: usize, species: &[usize]) -> Observation {
    Observation {
        kind,
        problem: Some(problem.clone()),
        phase,
        species: species.to_vec(),
        observed: 1.,
        form: ResidualForm::LogRatio,
        ..Default::default()
    }
}
pub fn active(
    p: &Parameters,
    targets: &[(ParameterFamily, Vec<usize>)],
    thermal: Option<ThermochemistryRecord>,
) -> HelmholtzModel {
    HelmholtzModel::with_options(
        p.clone(),
        targets
            .iter()
            .map(|(family, indices)| ActiveParameter {
                family: *family,
                indices: indices.clone(),
            })
            .collect(),
        thermal,
        Default::default(),
    )
    .unwrap()
}
pub fn value(p: Prediction) -> f64 {
    assert_eq!(p.status, Available, "{p:?}");
    p.value.unwrap()
}
pub fn verify(p: &Parameters, r: &Request) -> epcsaft_fit::evaluator::ObservationEvaluation {
    let n = r.coordinates.coordinates.len();
    let at = columns(p, r, &vec![0.; n]);
    let h = 0.005;
    for k in 0..n {
        let [a, b, c, d] = [-h, -h / 2., h / 2., h].map(|s| {
            let mut x = vec![0.; n];
            x[k] = s;
            epcsaft_fit::evaluator::ObservationEvaluator::new(p, r)
                .unwrap()
                .evaluate(&x, false)
                .unwrap()
                .predictions
                .clone()
        });
        for (i, v) in at.predictions.iter().enumerate() {
            let ref_d = (8. * (c[i] - b[i]) - (d[i] - a[i])) / (6. * h);
            let exact = at.optimizer_gradient[(i, k)];
            agree(
                exact,
                ref_d,
                48. * f64::EPSILON * v.abs() / h + 1e-7 * exact.abs(),
                0.,
            );
        }
    }
    at
}
pub fn ethane_pair() -> Parameters {
    let mut p = neutral(2);
    p.segment_count.fill(1.6069);
    p.sigma_constant.fill(3.5206);
    p.dispersion_energy_over_k.fill(191.42);
    std::sync::Arc::make_mut(&mut p.fixed)
        .molar_mass_kg_per_mol
        .fill(0.03007);
    p
}
pub fn edited(p: &DeclaredProblem, change: impl FnOnce(&mut DeclaredInputs)) -> DeclaredProblem {
    let mut a = p.inputs().clone();
    change(&mut a);
    DeclaredProblem::new(p.topology().clone(), a).unwrap()
}
