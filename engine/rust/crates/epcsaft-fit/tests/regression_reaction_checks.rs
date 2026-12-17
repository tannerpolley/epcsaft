#![forbid(unsafe_code)]
mod support_b;
use epcsaft_core::{
    Base, Parameters, Scalar, WiderFloat as Wide, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eq::declared::{
    self as eq,
    AmountKind::{Free, Pinned},
    DeclaredProblem, DeclaredTopology, Intensive, NeutralReference,
    PhaseKind::Liquid,
    ReactionLaw, ReactionReference, ReactionSpec,
    ReferenceSourceBasis::*,
    SolvedStateActionDirection as Direction, SolvedStateObservable as Observable,
    SolvedStateObservableKind as Kind,
    SpeciesReference::*,
};
use epcsaft_fit::{
    api::{FitCovarianceStatus as C, MinimaxRequest},
    coordinates::{CoordinateSet, reaction_direction, reaction_log10_reciprocal},
    evaluator::ObservationEvaluator,
    fit::{fit_minimax, fit_sequence, fit_start, observations_at},
    observations::{ObservationStatus::*, ResidualForm::*, *},
};
use epcsaft_props::{
    HelmholtzModel, ParameterFamily as PF, ThermochemistryRecord,
    density::DensityBranch as Branch,
    ideal::{Anchor, Form},
};
use support_b::*;
const ADD: &str = "2A=B";
const SALT: &str = "H2O=Na++Cl-";
fn reaction(n: &str, stoich: &[f64], l: &ReactionLogPolynomial) -> ReactionSpec {
    ReactionSpec {
        name: n.into(),
        stoichiometry: stoich.to_vec(),
        law: polynomial(l),
        reference: None,
    }
}
fn reference(n: usize) -> NeutralReference {
    let mut x = vec![1.; n];
    x[0] = 0.;
    NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: x,
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    }
}
fn source(p: Option<f64>) -> ReactionReference {
    ReactionReference {
        reference_pressure_pa: p,
        source_basis: RawMoleFractionInfiniteDilution,
    }
}
fn scaled(n: &str, k: RC, scale: f64) -> Coordinate {
    Coordinate { scale, ..rc(n, k) }
}
fn shift(n: &str, pivot: f64) -> Coordinate {
    let mut c = scaled(n, RC::EnthalpyShift, 2500.);
    c.reaction.as_mut().unwrap().pivot_temperature = pivot;
    c
}
fn independent(f: F, i: &[usize], v: f64, s: f64) -> Coordinate {
    coordinate(f, i, v, s, f64::NEG_INFINITY, f64::INFINITY)
}
fn logk(p: &DeclaredProblem, n: &str) -> Observation {
    Observation {
        kind: K::LogEquilibriumConstant,
        reaction: n.into(),
        problem: Some(p.clone()),
        ..Default::default()
    }
}
fn at(p: &DeclaredProblem, t: f64) -> DeclaredProblem {
    edited(p, |a| a.specification.temperature = Intensive::Fixed(t))
}
fn data(p: &Parameters, r: &mut Request, x: &[f64]) {
    let v = observations_at(p, r, x, &vec![0.; r.observations.len()]).unwrap();
    for (o, m) in r.observations.iter_mut().zip(v) {
        o.observed = m.observed
    }
}
fn output(p: &Parameters, r: &Request, x: &[f64]) -> Vec<f64> {
    ObservationEvaluator::new(p, r)
        .unwrap()
        .evaluate(x, false)
        .unwrap()
        .predictions
        .clone()
}
fn grad(
    m: &HelmholtzModel,
    row: &Observation,
    v: &Prediction,
    c: &CoordinateSet,
    cache: Option<&mut ReferenceCache<'_>>,
) -> PredictionGradient {
    differentiate_group_with(m, &[row], v, Some(c), &[], None, cache, &Default::default()).remove(0)
}
fn regular(m: &HelmholtzModel, row: &Observation) {
    let v = predict(m, row);
    assert_eq!(v.status, Available, "{}", v.message);
    let s = v.solved.unwrap();
    let q = s.qualified().unwrap();
    let mut d = Direction {
        feed_amounts_mol: vec![0.; m.parameters().component_count()],
        active_parameters: vec![0.; m.active_parameters().len()],
        reaction_coefficients: vec![
            [0.; 4];
            row.problem.as_ref().unwrap().inputs().reactions.len()
        ],
        ..Default::default()
    };
    d.reaction_coefficients[0][0] = 1.;
    let a = eq::solved_state_first_actions(
        &q,
        &[Observable::new(Kind::PhaseMoleFraction)],
        &[d],
        &mut Default::default(),
    )
    .unwrap();
    assert_eq!(a.results[0].status, eq::SolvedStateActionStatus::Available);
    assert!(a.results[0].action.unwrap().abs() > 0.);
}
fn reaction_columns(p: &Parameters, r: &mut Request) -> Output {
    let x = fit_start(p, r).unwrap();
    data(p, r, &x);
    let v = settled(fit(p, r, &[]).unwrap());
    for i in 0..x.len() {
        let f = |h: f64| {
            let mut a = x.clone();
            a[i] += h;
            output(p, r, &a)
        };
        let [a, b, c, d] = [-0.005, -0.0025, 0.0025, 0.005].map(f);
        for j in 0..a.len() {
            let fine = (c[j].ln() - b[j].ln()) / 0.005;
            let coarse = (d[j].ln() - a[j].ln()) / 0.01;
            assert!(fine.abs() >= 1e-2, "row {j} coordinate {i}: {fine}");
            let exact = v.optimizer_jacobian[j * x.len() + i];
            agree(exact, fine, 5e-6 * fine.abs().max(1.), 0.);
            agree(exact, coarse, 2e-5 * fine.abs().max(1.), 0.);
        }
    }
    v
}
fn recover(p: &Parameters, r: &Request, expected: &[f64]) {
    let out = settled(fit(p, r, &[]).unwrap());
    assert_eq!(out.physical.len(), expected.len());
    for (&a, &b) in out.physical.iter().zip(expected) {
        if b == 300. {
            agree(a, b, 0., 1e-6)
        } else {
            agree(a, b, 1e-6, 0.)
        }
    }
    agree(out.final_cost, 0., 1e-14, 0.);
    assert_eq!(out.covariance.outcome, C::Available);
    assert_eq!(out.covariance.rank, expected.len());
}
fn synthetic() -> (Parameters, Request) {
    let mut p = neutral(3);
    p.segment_count = vec![2.4, 1.08, 2.8];
    p.sigma_constant = vec![3.2, 3., 3.8];
    p.dispersion_energy_over_k = vec![200., 400., 280.];
    p.k_ij = vec![0., -0.045, 0.045, -0.045, 0., -0.025, 0.045, -0.025, 0.];
    let f = std::sync::Arc::make_mut(&mut p.fixed);
    f.molar_mass_kg_per_mol = vec![0.030, 0.031, 0.059];
    f.site_component = vec![0, 0, 1, 1];
    f.site_multiplicity = vec![1; 4];
    f.association_active = vec![0; 16];
    p.association_energy_over_k = vec![0.; 16];
    p.association_volume = vec![0.; 16];
    for i in [1, 4, 11, 14] {
        f.association_active[i] = 1;
        p.association_energy_over_k[i] = 2500.;
        p.association_volume[i] = 0.05;
    }
    let mut a = inputs(&model(&p), vec![0.05, 0.475, 0.475]);
    a.specification.temperature = Intensive::Fixed(298.15);
    a.specification.pressure = Intensive::Fixed(1e5);
    a.reactions.push(ReactionSpec {
        name: "A+B=C".into(),
        stoichiometry: vec![-1., -1., 1.],
        law: ReactionLaw::EquilibriumConstant(1.),
        reference: None,
    });
    let mut l = phase(Liquid, Free, &[0, 1, 2]);
    l.name = "L1".into();
    l.composition_guess = vec![0.05, 0.90, 0.05];
    let mut b = l.clone();
    b.name = "L2".into();
    b.composition_guess.swap(1, 2);
    let q = DeclaredProblem::new(DeclaredTopology::new(l, vec![b]).unwrap(), a).unwrap();
    let mut r = request();
    r.calibration_laws.insert("A+B=C".into(), law());
    r.coordinates.coordinates = vec![rc("A+B=C", RC::A)];
    r.observations = vec![
        solved(K::PhaseMoleFraction, &q, 0, &[2]),
        solved(K::PhaseFraction, &q, 0, &[]),
        Observation {
            denominator_phase: 1,
            denominator_species: vec![2],
            ..solved(K::PhaseAmountRatio, &q, 0, &[2])
        },
    ];
    (p, r)
}
fn ionic(p: Option<f64>, b: f64) -> (DeclaredProblem, ReactionLogPolynomial) {
    let l = ReactionLogPolynomial {
        a: 1e-8f64.ln() - b / 298.15,
        b,
        reference_temperature: 298.15,
        temperature_max: 350.,
        standard_state_id: "analytic-source".into(),
        ..law()
    };
    let base = liquid(&model(&aqueous()), vec![1., 1e-6, 1e-6], 298.15, 1e5);
    (
        edited(&base, |a| {
            a.source_reference = Some(reference(3));
            let mut q = reaction(SALT, &[-1., 1., 1.], &l);
            q.reference = Some(source(p));
            a.reactions.push(q);
        }),
        l,
    )
}
fn reacting_bubble() -> (DeclaredProblem, ReactionLogPolynomial) {
    let m = model(&neutral(2));
    let base = bubble(&m, 180.);
    let v = predict(&m, &solved(K::EquilibriumPressure, &base, 0, &[]));
    let s = v.solved.unwrap();
    let q = s.qualified().unwrap();
    let one = Observable::new(Kind::PhaseLogActivity);
    let mut two = one;
    two.component = 1;
    let batch = eq::solved_state_first_actions(
        &q,
        &[one, two],
        &[Direction {
            feed_amounts_mol: vec![0.; 2],
            ..Default::default()
        }],
        &mut Default::default(),
    )
    .unwrap();
    let k = batch.results[1].value.unwrap() - batch.results[0].value.unwrap();
    let l = ReactionLogPolynomial {
        a: k - 300. / 180. - 0.5 * (180f64 / 200.).ln() - 0.001 * 180.,
        b: 300.,
        c: 0.5,
        d: 0.001,
        reference_temperature: 200.,
        temperature_min: 150.,
        temperature_max: 220.,
        ..law()
    };
    let p = edited(&base, |a| a.reactions.push(reaction("iso", &[-1., 1.], &l)));
    let y = predict(&m, &solved(K::EquilibriumPressure, &p, 0, &[]));
    assert_eq!(y.status, Available, "{}", y.message);
    let z = y.solved.unwrap();
    let state = z.qualified().unwrap();
    agree(state.state().pressure, q.state().pressure, 0., 1e-10);
    for (a, b) in state.state().phases.iter().zip(&q.state().phases) {
        for (&x, &y) in a.composition.iter().zip(&b.composition) {
            agree(x, y, 1e-10, 0.);
        }
    }
    (p, l)
}
fn two_reactions() -> DeclaredProblem {
    edited(
        &vapor(&model(&neutral(3)), vec![1. / 3.; 3], 300., 1e5),
        |a| a.reactions = reactions(),
    )
}
/// native.regression.reaction-derivatives
#[test]
fn check_reaction_derivatives() {
    let (p, mut r) = synthetic();
    regular(&model(&p), &r.observations[0]);
    reaction_columns(&p, &mut r);
    r.coordinates.coordinates = vec![
        independent(F::Kij, &[2, 6], 0.045, 0.05),
        rc("A+B=C", RC::A),
        independent(F::SigmaConstant, &[1], 3., 0.5),
    ];
    let y = reaction_columns(&p, &mut r);
    for j in 0..3 {
        for (k, q) in [0, 2, 1].into_iter().enumerate() {
            agree(
                y.optimizer_jacobian[3 * j + k],
                y.physical_jacobian[3 * j + q] * r.coordinates.coordinates[k].scale
                    / y.predictions[j],
                0.,
                1e-12,
            );
        }
    }
}
#[test]
fn check_referenced_reaction_derivatives() {
    for source in [None, Some(2e5)] {
        let p = aqueous();
        let (q, l) = ionic(source, 0.);
        let mut r = request();
        r.calibration_laws.insert(SALT.into(), l);
        r.observations = vec![solved(K::PhaseMoleFraction, &q, 0, &[1])];
        r.coordinates.coordinates = vec![rc(SALT, RC::A), scaled(SALT, RC::B, 298.15)];
        regular(&model(&p), &r.observations[0]);
        let direct = value(predict(&model(&p), &r.observations[0]));
        let v = reaction_columns(&p, &mut r);
        agree(v.predictions[0], direct, 0., 1e-12);
        r.coordinates.coordinates[0] = shift(SALT, 313.15);
        reaction_columns(&p, &mut r);
    }
}
#[test]
fn check_bubble_reaction_derivatives() {
    let p = neutral(2);
    let m = model(&p);
    let (q, l) = reacting_bubble();
    let mut r = request();
    r.calibration_laws.insert("iso".into(), l);
    r.observations = vec![
        solved(K::EquilibriumPressure, &q, 0, &[]),
        solved(K::PartialPressure, &q, 1, &[0]),
    ];
    r.coordinates.coordinates = vec![
        rc("iso", RC::A),
        scaled("iso", RC::B, 180.),
        rc("iso", RC::C),
        scaled("iso", RC::D, 1. / 180.),
    ];
    regular(&m, &r.observations[0]);
    let v = reaction_columns(&p, &mut r);
    for j in [0, 4] {
        for (k, b) in [1., 1. / 180., (180f64 / 200.).ln(), 180.]
            .into_iter()
            .enumerate()
            .skip(1)
        {
            agree(
                v.physical_jacobian[j + k],
                v.physical_jacobian[j] * b,
                0.,
                1e-12,
            );
        }
    }
    r.coordinates.coordinates = vec![rc("iso", RC::A), shift("iso", 200.)];
    reaction_columns(&p, &mut r);
    let s = predict(&m, &r.observations[0]).solved.unwrap();
    let original = s.state().unwrap();
    let mut phases = q.topology().phases().to_vec();
    for (o, v) in phases.iter_mut().zip(&original.phases) {
        o.composition_guess = v.composition.clone();
        o.packing_guess = Some(
            m.packing_fraction_coefficient(180., &v.composition)
                .unwrap()
                / v.volume,
        );
    }
    let mut a = q.inputs().clone();
    a.specification.temperature = Intensive::Free(Some(180.));
    a.specification.pressure = Intensive::Fixed(original.pressure);
    let free =
        DeclaredProblem::new(DeclaredTopology::new(phases.remove(0), phases).unwrap(), a).unwrap();
    r.observations = vec![solved(K::EquilibriumTemperature, &free, 0, &[])];
    let recovered = predict(&m, &r.observations[0]);
    agree(recovered.value.unwrap(), 180., 0., 1e-10);
    let sol = recovered.solved.unwrap();
    let state = sol.state().unwrap();
    agree(state.pressure, original.pressure, 0., 1e-10);
    for (x, y) in state.phases.iter().zip(&original.phases) {
        for (&a, &b) in x.composition.iter().zip(&y.composition) {
            agree(a, b, 1e-10, 0.)
        }
        agree(
            m.packing_fraction_coefficient(180., &x.composition)
                .unwrap()
                / x.volume,
            m.packing_fraction_coefficient(180., &y.composition)
                .unwrap()
                / y.volume,
            0.,
            1e-10,
        );
    }
    r.coordinates.coordinates = vec![rc("iso", RC::A), scaled("iso", RC::D, 1. / 180.)];
    regular(&m, &r.observations[0]);
    reaction_columns(&p, &mut r);
}
/// native.regression.reaction-recovery
#[test]
fn check_reaction_recovery() {
    let (p, mut r) = synthetic();
    let q = r.observations[0].problem.clone().unwrap();
    r.observations
        .insert(1, solved(K::PhaseMoleFraction, &q, 1, &[0]));
    r.coordinates
        .coordinates
        .insert(0, independent(F::Kij, &[2, 6], 0.045, 0.1));
    data(&p, &mut r, &[0.05, 0.1]);
    recover(&p, &r, &[0.05, 0.1]);
    let (p, mut r) = synthetic();
    r.observations.truncate(1);
    r.coordinates.coordinates[0].origin = 2f64.powi(54);
    r.observations[0].observed = value(predict(&model(&p), &r.observations[0]));
    r.calibration_laws.get_mut("A+B=C").unwrap().a = 0.1;
    r.observations[0].problem = Some(edited(&q, |a| {
        a.reactions[0].law = ReactionLaw::EquilibriumConstant(0.1f64.exp())
    }));
    let start = fit_start(&p, &r).unwrap();
    assert_eq!(r.coordinates.physical(&start).unwrap(), [0.]);
    assert!(
        (value(predict(&model(&p), &r.observations[0])) / r.observations[0].observed)
            .ln()
            .abs()
            >= 1e-2
    );
    let result = fit(&p, &r, &[]).unwrap();
    agree(result.predictions[0], r.observations[0].observed, 0., 1e-12);
    agree(result.initial_cost, 0., 1e-14, 0.);
}
#[test]
fn check_reaction_name_tying() {
    let p = neutral(3);
    let mut r = request();
    for n in ["reaction_a", "reaction_b"] {
        r.coordinates.coordinates.push(rc(n, RC::A));
        r.calibration_laws.insert(n.into(), law());
    }
    for (j, feed) in [vec![0.6, 0.3, 0.1], vec![0.2, 0.3, 0.5]]
        .into_iter()
        .enumerate()
    {
        let q = edited(&two_reactions(), |a| {
            a.feed.values = feed;
            if j > 0 {
                a.reactions.reverse()
            }
        });
        for i in [0, 2] {
            r.observations
                .push(solved(K::PhaseMoleFraction, &q, 0, &[i]));
        }
        regular(&model(&p), &r.observations[2 * j]);
    }
    data(&p, &mut r, &[0.2, -0.1]);
    recover(&p, &r, &[0.2, -0.1]);
}
#[test]
fn check_reaction_bubble_recovery() {
    let p = neutral(2);
    let (q, l) = reacting_bubble();
    for direct in [false, true] {
        let mut r = request();
        r.coordinates.coordinates = vec![rc("iso", RC::A), scaled("iso", RC::B, 180.)];
        r.calibration_laws.insert("iso".into(), l.clone());
        for t in [170., 180., 190.] {
            let a = at(&q, t);
            if direct {
                r.observations.push(logk(&a, "iso"))
            } else {
                r.observations
                    .push(solved(K::EquilibriumPressure, &a, 0, &[]));
                r.observations
                    .push(solved(K::PhaseMoleFraction, &a, 1, &[0]));
            }
        }
        if direct {
            r.observations
                .push(solved(K::EquilibriumPressure, &q, 0, &[]));
        }
        for row in &mut r.observations {
            row.observed = value(predict(&model(&p), row));
        }
        let a = r.calibration_laws.get_mut("iso").unwrap();
        a.a += 0.1;
        a.b -= 20.;
        recover(&p, &r, &[l.a, 300.]);
    }
}
fn reject(p: &Parameters, r: &Request, reason: &str) {
    let out = fit(p, r, &[]).unwrap();
    assert_eq!(out.status, "invalid_setup", "{reason}: {}", out.message);
    assert!(
        out.message.contains(reason) && out.message.contains("reaction_a"),
        "{}",
        out.message
    );
}
fn fixed_targets(p: &Parameters, r: &Request) {
    for (i, why) in [
        "affinity target",
        "supplied standard Gibbs",
        "dependent reaction",
        "K fixed by thermochemistry",
    ]
    .into_iter()
    .enumerate()
    {
        let mut a = r.clone();
        let row = &mut a.observations[0];
        row.problem = Some(edited(row.problem.as_ref().unwrap(), |v| match i {
            0 => v.reactions[0].law = ReactionLaw::AffinityJPerMol(0.),
            1 => v.standard_gibbs_j_per_mol = vec![0.; 3],
            2 => v.reactions[1].stoichiometry = v.reactions[0].stoichiometry.clone(),
            _ => {
                let mut t = p3(3);
                for s in &mut t.component_intervals {
                    s[0].lower = 200.;
                    s[0].upper = 400.;
                    s[0].correlation.form = Form::Polynomial(
                        vec![30.],
                        Anchor {
                            t: 300.,
                            h: 0.,
                            s: 0.,
                        },
                    );
                }
                a.thermochemistry = Some(t);
            }
        }));
        reject(p, &a, why);
    }
}
/// native.regression.reaction-rejections
#[test]
fn check_reaction_rejections() {
    let p = neutral(3);
    let mut r = request();
    r.calibration_laws.insert("reaction_a".into(), law());
    r.coordinates.coordinates.push(rc("reaction_a", RC::A));
    let q = two_reactions();
    r.observations = vec![solved(K::PhaseMoleFraction, &q, 0, &[0])];
    fixed_targets(&p, &r);
    let mut wrong = r.clone();
    wrong.observations.push(solved(
        K::PhaseMoleFraction,
        &edited(&q, |a| {
            a.reactions[0].law = ReactionLaw::EquilibriumConstant(0.01f64.exp())
        }),
        0,
        &[0],
    ));
    reject(&p, &wrong, "tied declarations or starts disagree");
    wrong = r.clone();
    wrong.coordinates.coordinates[0] = rc("reaction_a", RC::B);
    reject(&p, &wrong, "scalar K admits only A");
    let p = aqueous();
    let (base, l) = ionic(None, 0.);
    let q = edited(&base, |a| {
        a.reactions[0].name = "reaction_a".into();
        a.reactions[0].reference.as_mut().unwrap().source_basis = CommonMolalityInfiniteDilution;
    });
    r.calibration_laws.insert("reaction_a".into(), l);
    r.observations = vec![solved(K::PhaseMoleFraction, &q, 0, &[1]); 2];
    r.observations[1].problem = Some(edited(&q, |a| {
        a.source_reference
            .as_mut()
            .unwrap()
            .standard_molality_mol_per_kg = 2.
    }));
    reject(&p, &r, "tied source bases disagree");
    r.observations[1].problem = Some(edited(&q, |a| {
        if let ReactionLaw::Correlation(l) = &mut a.reactions[0].law {
            l.reference_temperature = 300.
        }
    }));
    reject(&p, &r, "tied declarations or starts disagree");
    let raw = edited(&q, |a| {
        a.reactions[0].reference.as_mut().unwrap().source_basis = RawMoleFractionInfiniteDilution
    });
    let convention = |q: &DeclaredProblem, k| {
        edited(q, |a| {
            a.source_reference.as_mut().unwrap().species_reference =
                vec![k, InfiniteDilution, InfiniteDilution]
        })
    };
    r.observations[0].problem = Some(raw.clone());
    r.observations[1].problem = Some(convention(&raw, PureGas));
    reject(&p, &r, "tied species references disagree");
    r.observations[1].problem = Some(convention(&raw, PureLiquid));
    ObservationEvaluator::new(&p, &r).unwrap();
    assert_eq!(fit_start(&p, &r).unwrap().len(), 1);
    r.observations[0].problem = Some(base.clone());
    r.observations[1].problem = Some(convention(&base, PureGas));
    r.coordinates.coordinates = vec![independent(F::SegmentCount, &[0], 0., 1.)];
    r.calibration_laws.clear();
    assert!(!same_state(&r.observations[0], &r.observations[1]));
    let v = output(&p, &r, &fit_start(&p, &r).unwrap());
    agree(
        v[1],
        value(predict(&model(&p), &r.observations[1])),
        0.,
        1e-10,
    );
}
fn law_a() -> ReactionLogPolynomial {
    ReactionLogPolynomial {
        a: 0.4,
        b: 80.,
        c: 0.5,
        d: 0.001,
        temperature_max: 400.,
        ..law()
    }
}
/// native.regression.ln-k
#[test]
fn check_log_constant() {
    let p = neutral(3);
    let m = active(&p, &[(PF::SegmentCount, vec![0])], None);
    let mut q = edited(&two_reactions(), |a| {
        a.reactions[0].law = polynomial(&ReactionLogPolynomial {
            temperature_min: 150.,
            ..law_a()
        })
    });
    let mut r = request();
    r.coordinates.coordinates = vec![
        scaled("reaction_a", RC::B, 300.),
        independent(F::SegmentCount, &[0], 0., 1.),
        rc("reaction_a", RC::A),
        rc("reaction_b", RC::A),
        rc("reaction_a", RC::C),
        scaled("reaction_a", RC::D, 1. / 300.),
    ];
    for t in [200., 250., 300., 350.] {
        q = edited(&at(&q, t), |a| a.reactions.reverse());
        let row = logk(&q, "reaction_a");
        validate(&row, &m).unwrap();
        let v = predict(&m, &row);
        assert_eq!(v.status, Available);
        assert_eq!(
            v.value.unwrap(),
            0.4 + 80. / t + 0.5 * (t / 300.).ln() + 0.001 * t
        );
        let g = grad(&m, &row, &v, &r.coordinates, None);
        assert_eq!(g.status, Available);
        assert_eq!(g.value, [0., 1. / t, 1., 0., (t / 300.).ln(), t]);
    }
    assert_eq!(
        value(predict(&model(&aqueous()), &logk(&ionic(None, 0.).0, SALT))),
        1e-8f64.ln()
    );
    assert_eq!(value(predict(&m, &logk(&q, "reaction_b"))), 0.);
    r.coordinates.coordinates = vec![independent(F::SegmentCount, &[0], 0., 1.)];
    r.observations.push(logk(&q, "reaction_a"));
    fixed_targets(&p, &r);
}
fn thermal() -> ThermochemistryRecord {
    let mut t = p3(2);
    t.component_intervals[1].clear();
    let a = &mut t.component_intervals[0][0];
    a.lower = 200.;
    a.upper = 400.;
    a.correlation.form = Form::Polynomial(
        vec![52., 0.12],
        Anchor {
            t: 300.,
            h: 0.,
            s: 0.,
        },
    );
    t
}
fn add_law(t: f64) -> ReactionLogPolynomial {
    ReactionLogPolynomial {
        a: 0.3f64.ln() + 3. * (t / 300.).ln(),
        b: 200.,
        c: 3.,
        d: -0.004,
        reference_temperature: t,
        temperature_max: 350.,
        standard_state_id: "analytic-source".into(),
        ..law()
    }
}
fn problem(t: f64, p: f64, n: f64, source_p: Option<f64>, vf: Option<f64>) -> DeclaredProblem {
    let mut a = inputs(&model(&ethane_pair()), vec![n, 0.2]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = if vf.is_some() {
        Intensive::Free(Some(p))
    } else {
        Intensive::Fixed(p)
    };
    let mut q = reaction(ADD, &[-2., 1.], &add_law(300.));
    q.reference = Some(source(source_p));
    a.reactions.push(q);
    a.source_reference = Some(reference(2));
    let top = if let Some(x) = vf {
        vle(2, Pinned(x))
    } else {
        DeclaredTopology::new(phase(Liquid, Free, &[0, 1]), vec![]).unwrap()
    };
    DeclaredProblem::new(top, a).unwrap()
}
fn variant(k: usize, n: f64) -> Observation {
    let vf = match k {
        2 => Some(0.),
        3 => Some(0.3),
        _ => None,
    };
    let p = if vf.is_some() { 1.5e6 } else { 3e6 };
    let endpoint = |final_state: bool| {
        let q = problem(
            260.,
            p,
            2. + if final_state { n } else { 0. },
            (k == 1).then_some(5e6),
            vf,
        );
        if k == 4 {
            edited(&q, |a| {
                a.reactions[0].law = polynomial(&add_law(260.));
                if final_state {
                    a.specification.temperature = Intensive::Fixed(265.)
                }
            })
        } else {
            q
        }
    };
    Observation {
        kind: K::AdditionEnthalpy,
        problem: Some(endpoint(false)),
        final_problem: Some(endpoint(true)),
        temperature: 260.,
        pressure: 1e5,
        branch: Branch::Vapor,
        feed_amount: n,
        composition: vec![1., 0.],
        ..Default::default()
    }
}
fn tied() -> Coordinate {
    let mut c = coordinate(F::DispersionEnergyOverK, &[0], 191.42, 1., 150., 250.);
    c.targets
        .push(CoordinateTarget::new(F::DispersionEnergyOverK, vec![1]));
    c
}
fn addition_set() -> CoordinateSet {
    CoordinateSet {
        coordinates: vec![
            coordinate(F::Kij, &[1, 2], 0., 1., -0.2, 0.2),
            tied(),
            rc(ADD, RC::A),
            rc(ADD, RC::B),
            rc(ADD, RC::C),
            rc(ADD, RC::D),
        ],
        ..Default::default()
    }
}
fn caloric(p: &Parameters, with_pair: bool) -> HelmholtzModel {
    let mut a = vec![
        (PF::DispersionEnergyOverK, vec![0]),
        (PF::DispersionEnergyOverK, vec![1]),
    ];
    if with_pair {
        a.insert(0, (PF::Kij, vec![1, 2]));
    }
    active(p, &a, Some(thermal()))
}
fn cached(m: &HelmholtzModel, row: &Observation, cache: &mut ReferenceCache<'_>) -> Prediction {
    predict_with(m, row, Default::default(), Some(cache), None)
}
/// native.regression.addition-endpoint-model
#[test]
fn check_addition_endpoint_model() {
    let mut p = ethane_pair();
    let m = caloric(&p, true);
    p.dispersion_energy_over_k[0] *= 1.02;
    let other = caloric(&p, true);
    let row = variant(0, 0.2);
    let mut cache = ReferenceCache::new(&m);
    assert_ne!(
        value(cached(&m, &row, &mut cache)),
        value(predict(&other, &row))
    );
    assert_eq!(cached(&other, &row, &mut cache).status, InadmissibleTrial);
}
/// native.regression.addition-endpoint-layout
#[test]
fn check_addition_endpoint_layout() {
    let m = caloric(&ethane_pair(), true);
    let row = variant(0, 0.2);
    let mut cache = ReferenceCache::new(&m);
    let v = cached(&m, &row, &mut cache);
    assert_eq!(v.status, Available, "{}", v.message);
    let mut c = addition_set();
    let warm = grad(&m, &row, &v, &c, Some(&mut cache));
    assert_eq!(warm.status, Available);
    c.coordinates.swap(2, 3);
    let retry = grad(&m, &row, &v, &c, Some(&mut cache));
    let fresh = grad(&m, &row, &predict(&m, &row), &c, None);
    assert_eq!(fresh.status, Available);
    assert_ne!(fresh.value, warm.value);
    assert_eq!((retry.status, retry.value), (fresh.status, fresh.value));
}
/// native.regression.addition-endpoint-retry
#[test]
fn check_addition_endpoint_retry() {
    let m = caloric(&ethane_pair(), true);
    let row = variant(0, 0.2);
    let mut cache = ReferenceCache::new(&m);
    let v = cached(&m, &row, &mut cache);
    assert!(v.status == Available && v.solved.is_some());
    let c = addition_set();
    let mut refused = v.clone();
    refused.solved = None;
    let bad = grad(&m, &row, &refused, &c, Some(&mut cache));
    assert_eq!(bad.status, ActionUnavailable);
    assert!(bad.value.is_empty());
    assert!(bad.message.contains("mismatch"));
    let retry = grad(&m, &row, &v, &c, Some(&mut cache));
    let cold = caloric(&ethane_pair(), true);
    let fresh = grad(&cold, &row, &predict(&cold, &row), &c, None);
    assert_eq!(fresh.status, Available);
    assert_eq!((retry.status, retry.value), (fresh.status, fresh.value));
}
/// native.regression.addition-endpoint-admission
#[test]
fn check_addition_endpoint_admission() {
    let m = caloric(&ethane_pair(), true);
    let row = variant(0, 0.2);
    let mut cache = ReferenceCache::new(&m);
    let mut v = cached(&m, &row, &mut cache);
    let c = addition_set();
    assert_eq!(grad(&m, &row, &v, &c, Some(&mut cache)).status, Available);
    v.solved = None;
    let warm = grad(&m, &row, &v, &c, Some(&mut cache));
    let fresh = grad(&m, &row, &v, &c, None);
    assert_eq!(fresh.status, ActionUnavailable);
    assert!(warm.value.is_empty());
    assert_eq!((warm.status, warm.message), (fresh.status, fresh.message));
}
/// native.regression.addition-endpoint-cache
#[test]
fn check_addition_endpoint_cache() {
    let m = caloric(&ethane_pair(), true);
    let first = variant(0, 0.2);
    let mut other = first.clone();
    other.problem = Some(at(first.problem.as_ref().unwrap(), 265.));
    let mut left = ReferenceCache::new(&m);
    let mut right = ReferenceCache::new(&m);
    let a = cached(&m, &first, &mut left);
    let b = cached(&m, &other, &mut right);
    assert!(a.value.is_some() && b.value.is_some());
    let c = addition_set();
    assert_eq!(grad(&m, &first, &a, &c, Some(&mut left)).status, Available);
    let fresh = grad(&m, &other, &b, &c, None);
    let warm = grad(&m, &other, &b, &c, Some(&mut left));
    assert_eq!(fresh.status, Available);
    assert_eq!((warm.status, warm.value), (fresh.status, fresh.value));
}
/// native.regression.electrolyte-row-signed-zero
#[test]
fn check_electrolyte_row_signed_zero() {
    let a = Observation {
        kind: K::MeanIonicActivityCoefficient,
        composition: vec![1., 0.],
        ..Default::default()
    };
    let mut b = a.clone();
    b.composition[1] = -0.;
    assert!(!same_state(&a, &b));
    b = a.clone();
    b.molality = -0.;
    assert!(!same_state(&a, &b));
}
/// native.regression.pressure-prediction-origin
#[test]
fn check_pressure_prediction_origin() {
    let m = model(&pure(false));
    let mut row = density(200., 217800.69494692178, &[1.], Branch::Vapor);
    let vapor = predict(&m, &row);
    row.branch = Branch::Liquid;
    let cold = predict(&m, &row);
    let seeded = |p: &Prediction| {
        predict_with(
            &m,
            &row,
            PredictOptions {
                previous: Some(p),
                previous_model: Some(&m),
                same_parameters: true,
                ..Default::default()
            },
            None,
            None,
        )
    };
    let warm = seeded(&vapor);
    assert!(cold.value.unwrap() > 100. * vapor.value.unwrap());
    assert_eq!(warm.value, cold.value);
    let next = seeded(&cold);
    assert!(next.stable_root_count.is_none());
    agree(value(next), cold.value.unwrap(), 0., 1e-10);
    let mut moved = row.clone();
    moved.pressure *= 1.01;
    for wrong in [predict(&m, &moved), predict(&model(&pure(false)), &row)] {
        let y = seeded(&wrong);
        assert_eq!(
            (y.value, y.stable_root_count),
            (cold.value, cold.stable_root_count)
        );
    }
}
/// native.regression.electrolyte-prediction-origin
#[test]
fn check_electrolyte_prediction_origin() {
    let mut p = aqueous();
    let a = [(PF::Kij, vec![1, 3])];
    let m = active(&p, &a, None);
    p.k_ij[1] += 0.01;
    p.k_ij[3] += 0.01;
    let other = active(&p, &a, None);
    let row = Observation {
        kind: K::MeanIonicActivityCoefficient,
        temperature: 298.15,
        pressure: 1e5,
        molality: 0.05,
        composition: vec![1., 0., 0.],
        ion_indices: [1, 2],
        stoichiometry: [1, 1],
        branch: Branch::Liquid,
        observed: 1.,
        ..Default::default()
    };
    let v = predict(&m, &row);
    let energy_model = active(&p, &[(PF::DispersionEnergyOverK, vec![0])], None);
    let mut unreachable = row.clone();
    unreachable.pressure = 1e13;
    validate(&unreachable, &energy_model).unwrap();
    let failed = predict(&energy_model, &unreachable);
    assert!(failed.status == ReferenceUnavailable && failed.value.is_none());
    let mut replay = failed.clone();
    project_prediction_with(
        &energy_model,
        &unreachable,
        &mut replay,
        &Default::default(),
    );
    let g = differentiate_with(&energy_model, &unreachable, &failed, &Default::default());
    assert!(
        replay.value.is_none()
            && replay.residual.is_none()
            && replay.status == failed.status
            && replay.message == failed.message
            && g.status == failed.status
            && g.value.is_empty()
    );
    let ordinary = predict(&energy_model, &row);
    let g = differentiate_with(&energy_model, &row, &ordinary, &Default::default());
    assert!(
        ordinary.value.is_some() && g.status == Available && g.value.len() == 1 && g.value[0] != 0.
    );
    let mut dilute = row.clone();
    dilute.molality = 0.;
    let limit = predict(&energy_model, &dilute);
    assert_eq!(limit.value, Some(1.));
    assert_eq!(
        differentiate_with(&energy_model, &dilute, &limit, &Default::default()).value,
        [0.]
    );
    let mut moved = row.clone();
    moved.molality = 0.5;
    let mut projected = v.clone();
    project_prediction_with(&m, &moved, &mut projected, &Default::default());
    assert_ne!(value(predict(&m, &moved)), v.value.unwrap());
    assert_eq!(differentiate(&other, &row, &[]).status, Available);
    let reused = differentiate_with(&other, &row, &v, &Default::default());
    assert!(
        projected.value.is_none() && reused.status == ActionUnavailable && reused.value.is_empty()
    );
    let mut energy = row.clone();
    energy.kind = K::SolvationGibbsEnergy;
    energy.species = vec![1];
    energy.observed = -397000.;
    assert!(!same_state(&row, &energy) && !same_state(&energy, &row));
    let mut r = request();
    let origin = m.parameters().k_ij[1];
    r.coordinates.coordinates.push(coordinate(
        F::Kij,
        &[1, 3],
        origin,
        1.,
        origin - 0.1,
        origin + 0.1,
    ));
    for order in [vec![row.clone(), energy.clone()], vec![energy, row]] {
        r.observations = order;
        let e = columns(m.parameters(), &r, &[0.]);
        for (i, row) in r.observations.iter().enumerate() {
            assert_eq!(e.statuses[i], Available);
            assert_eq!(e.predictions[i], value(predict(&m, row)));
        }
    }
    let n = active(&neutral(2), &[(PF::Kij, vec![1, 2])], None);
    let q = vapor(&n, vec![0.5, 0.5], 300., 1e5);
    let d = solved(K::PhaseDensity, &q, 0, &[]);
    let warm = solved(K::PhaseDensity, &at(&q, 301.), 0, &[]);
    let mut prior = predict(&n, &d);
    let mut current = predict(&n, &warm);
    assert_ne!(prior.value, current.value);
    assert_eq!(
        differentiate_with(&n, &warm, &prior, &Default::default()).status,
        ActionUnavailable
    );
    project_prediction_with(&n, &warm, &mut prior, &Default::default());
    assert!(prior.value.is_none());
    let fraction = solved(K::PhaseMoleFraction, &at(&q, 301.), 0, &[0]);
    project_prediction_with(&n, &fraction, &mut current, &Default::default());
    assert_eq!(value(current), value(predict(&n, &fraction)));
}
fn endpoint(s: &eq::DeclaredResult) -> f64 {
    let q = s.qualified().unwrap();
    let mut rows = vec![];
    for (i, p) in q.state().phases.iter().enumerate() {
        if p.amount == 0. {
            continue;
        }
        let mut n = Observable::new(Kind::PhaseAmount);
        n.phase = i;
        let mut h = Observable::new(Kind::PhaseProperty);
        h.phase = i;
        h.property = Some(epcsaft_props::actions::PropertyObservable::TotalEnthalpy);
        rows.extend([n, h]);
    }
    let b = eq::solved_state_actions(
        &q,
        &rows,
        &[Direction::default()],
        1,
        &mut Default::default(),
    )
    .unwrap();
    assert_eq!(b.results.len(), rows.len());
    assert!(
        b.results
            .iter()
            .all(|x| x.status == eq::SolvedStateActionStatus::Available)
    );
    b.results
        .chunks_exact(2)
        .map(|x| x[0].value.unwrap() * x[1].value.unwrap())
        .sum()
}
fn residual_h(m: &HelmholtzModel, t: f64, p: f64, x: &[f64], b: Branch) -> f64 {
    m.state_at_pressure(t, p, x, b, None, true, false, Default::default())
        .unwrap()
        .caloric(epcsaft_props::PropertyObservable::ResidualEnthalpy)
        .unwrap()
}
fn two_phase_oracle(s: &eq::DeclaredResult) -> [f64; 2] {
    let m = model(&pure(false));
    let v = s.state().unwrap();
    let t = v.temperature;
    let dt = t - 300.;
    let ha = 52. * dt + 0.06 * dt * dt;
    let hb = 2. * ha
        + R * t * t * (-200. / (t * t) + 3. / t - 0.004)
        + residual_h(&m, t, v.pressure, &[1.], Branch::Liquid);
    [0, 1].map(|i| {
        let p = &v.phases[i];
        let h = m
            .state(t, 1. / p.volume, &[1.], true, Default::default())
            .unwrap()
            .caloric(epcsaft_props::PropertyObservable::ResidualEnthalpy)
            .unwrap();
        p.amount * (p.composition[0] * ha + p.composition[1] * hb + h)
    })
}
fn add_request(row: Observation) -> Request {
    let mut r = request();
    r.thermochemistry = Some(thermal());
    r.coordinates = addition_set();
    r.observations = vec![row];
    r.calibration_laws.insert(ADD.into(), add_law(300.));
    r
}
fn mapped(g: &[f64]) -> [f64; 6] {
    [g[0], g[1] + g[2], g[3], g[4], g[5], g[6]]
}
/// native.regression.addition-enthalpy
#[test]
fn check_addition_enthalpy() {
    let p = ethane_pair();
    let m = caloric(&p, true);
    let mut cache = ReferenceCache::new(&m);
    for k in 0..5 {
        let row = variant(k, 0.2);
        let mut r = add_request(row.clone());
        if k == 4 {
            r.calibration_laws.insert(ADD.into(), add_law(260.));
        }
        let v = predict(&m, &row);
        assert_eq!(v.status, Available, "{}", v.message);
        assert!(v.value.is_some() && v.compiled.is_some() && v.final_compiled.is_some());
        let s = v.solved.as_ref().unwrap();
        let end = v.final_solved.as_ref().unwrap();
        for e in [s, end] {
            assert!(e.success() && e.requested_tolerance_met() && e.qualified().is_ok());
        }
        let g = grad(&m, &row, &v, &r.coordinates, None);
        assert_eq!(g.status, Available);
        assert_eq!(g.value.len(), 7);
        let start = fit_start(&p, &r).unwrap();
        for (j, h) in [1e-4, 0.05, 5e-3, 1., 5e-3, 2e-5].into_iter().enumerate() {
            ladder(
                mapped(&g.value)[j],
                h,
                |delta| {
                    let mut x = start.clone();
                    x[j] += delta;
                    output(&p, &r, &x)[0]
                },
                false,
            );
        }
        if k != 4 {
            let t = 260.;
            let a = g.value[3];
            let d = t * a - t * t * g.value[4];
            agree(g.value[5], a * (t / 300.).ln() + d / t, 0., 1e-10);
            agree(g.value[6], a * t + d, 0., 1e-10);
        } else {
            let nb: f64 = s
                .state()
                .unwrap()
                .phases
                .iter()
                .map(|v| v.amount * v.composition[1])
                .sum();
            let term = -R * 260. * nb / 0.2;
            assert!(term.is_finite() && term != 0.);
        }
        let warm = cached(&m, &row, &mut cache);
        assert_eq!(v.value, warm.value);
        assert_eq!(
            grad(&m, &row, &warm, &r.coordinates, Some(&mut cache)).value,
            g.value
        );
        if k == 0 {
            let mut t = thermal();
            if let Form::Polynomial(_, a) = &mut t.component_intervals[0][0].correlation.form {
                a.h = 1e4;
            }
            let shifted = active(
                &p,
                &[
                    (PF::Kij, vec![1, 2]),
                    (PF::DispersionEnergyOverK, vec![0]),
                    (PF::DispersionEnergyOverK, vec![1]),
                ],
                Some(t),
            );
            let changed = predict(&shifted, &row);
            agree(changed.value.unwrap(), v.value.unwrap(), 0., 1e-9);
            let moved = grad(&shifted, &row, &changed, &r.coordinates, None);
            assert_eq!(moved.status, Available);
            for (a, b) in mapped(&moved.value).into_iter().zip(mapped(&g.value)) {
                agree(a, b, 0., 1e-9);
            }
            let condition =
                (endpoint(s).abs() + endpoint(end).abs()) / (0.2 * v.value.unwrap().abs());
            assert!(condition.is_finite() && condition <= 1e4);
        }
        if k == 3 {
            let [a, b] = [s, end].map(|e| {
                let h = two_phase_oracle(e);
                agree(endpoint(e), h.iter().sum(), 1e-6, 1e-9);
                h
            });
            let [h0, h1] = [a, b].map(|h| h.iter().sum::<f64>());
            let hf = residual_h(&model(&pure(false)), 260., 1e5, &[1.], Branch::Vapor) - 52. * 40.
                + 0.06 * 40. * 40.;
            let tol = 1e-9 * (h0.abs() + h1.abs()) / 0.2 + 1e-6;
            agree(v.value.unwrap(), (h1 - h0) / 0.2 - hf, tol, 0.);
            assert!((b[1] - a[1]).abs() / 0.2 > 1e3 * tol);
        }
    }
}
#[test]
fn check_addition_limit() {
    let m = caloric(&ethane_pair(), true);
    for n in [0.2, 0.002] {
        let v = predict(&m, &variant(0, n));
        assert_eq!(v.status, Available, "{}", v.message);
        let s = v.solved.as_ref().unwrap();
        let q = s.qualified().unwrap();
        let d = Direction {
            temperature_k: 1.,
            feed_amounts_mol: vec![0.; 2],
            active_parameters: vec![0.; 3],
            ..Default::default()
        };
        let a = eq::solved_state_first_actions(
            &q,
            &[Observable::new(Kind::PhaseLogActivity)],
            &[d],
            &mut Default::default(),
        )
        .unwrap();
        assert_eq!(a.results.len(), 1);
        assert_eq!(a.results[0].status, eq::SolvedStateActionStatus::Available);
        let h = residual_h(&model(&pure(false)), 260., 1e5, &[1.], Branch::Vapor);
        let q0 = -R * 260. * 260. * a.results[0].action.unwrap() - R * 260. - h;
        agree(
            v.value.unwrap(),
            q0,
            64. * f64::EPSILON
                * (endpoint(s).abs() + endpoint(v.final_solved.as_ref().unwrap()).abs())
                / n,
            1e-8,
        );
    }
}
#[test]
fn check_addition_recovery() {
    let mut p = ethane_pair();
    let m = caloric(&p, false);
    let mut r = add_request(variant(0, 0.2));
    r.observations.clear();
    r.coordinates.coordinates = vec![
        Coordinate {
            scale: 10.,
            ..tied()
        },
        Coordinate {
            origin: 200.,
            lower: -2000.,
            upper: 2000.,
            ..scaled(ADD, RC::B, 260.)
        },
    ];
    for t in [255., 260., 265., 270.] {
        let mut row = variant(0, 0.2);
        row.problem = Some(at(row.problem.as_ref().unwrap(), t));
        row.final_problem = Some(at(row.final_problem.as_ref().unwrap(), t));
        row.temperature = t;
        row.scale = 100.;
        row.observed = value(predict(&m, &row));
        r.observations.push(row);
    }
    p.dispersion_energy_over_k.fill(195.2484);
    r.calibration_laws.get_mut(ADD).unwrap().b = 180.;
    let out = settled(fit(&p, &r, &[]).unwrap());
    assert_eq!(out.physical.len(), 3);
    for (a, b) in out.physical.into_iter().zip([191.42, 191.42, 200.]) {
        agree(a, b, 0., 1e-6);
    }
    agree(out.final_cost, 0., 1e-14, 0.);
}
#[test]
fn check_addition_rejections() {
    let p = ethane_pair();
    let m = caloric(&p, true);
    let row = variant(0, 0.2);
    let mut mismatch = row.clone();
    mismatch.final_problem = Some(edited(row.final_problem.as_ref().unwrap(), |a| {
        a.feed.values[0] += 0.01
    }));
    assert!(validate(&mismatch, &m).is_err());
    let mut t = thermal();
    t.component_intervals[0].clear();
    let no = active(&p, &[], Some(t));
    let v = predict(&no, &row);
    assert!(
        v.status == ThermochemistryUnavailable
            && v.value.is_none()
            && v.message.contains("initial:")
    );
    let mut bad = row.clone();
    bad.temperature = 200.;
    bad.pressure = 1e10;
    bad.branch = Branch::Liquid;
    let v = predict(&m, &bad);
    assert!(
        v.status == DensityUnavailable && v.value.is_none() && v.message.contains("feed:"),
        "{v:?}"
    );
    let mut other = row.clone();
    other.composition = vec![0., 1.];
    other.final_problem = Some(edited(row.final_problem.as_ref().unwrap(), |a| {
        a.feed.values = vec![2., 0.4]
    }));
    let v = predict(&m, &other);
    assert!(
        v.status == ThermochemistryUnavailable && v.value.is_none() && v.message.contains("feed:")
    );
}
fn cp_column(exact: f64, sigma: f64, mut h: f64, tolerance: f64, mut f: impl FnMut(f64) -> f64) {
    let mut difference = |s: f64| (f(s) - f(-s)) / (2. * s);
    let mut coarse = difference(h);
    for _ in 0..6 {
        h /= 2.;
        let fine = difference(h);
        let rich = (4. * fine - coarse) / 3.;
        let target = tolerance + 1e-6 * rich.abs().max(sigma);
        if (fine - coarse).abs() / 3. <= target / 4. {
            agree(exact, rich, target, 0.);
            return;
        }
        coarse = fine;
    }
    panic!("unresolved derivative at step {h}, last estimate {coarse}, exact {exact}")
}
/// native.regression.reactive-caloric-F6-addition
#[test]
fn check_free_temperature_addition() {
    let p = ethane_pair();
    let m = caloric(&p, false);
    for source in [None, Some(5e6)] {
        let endpoint_at = |n| {
            edited(&problem(270., 1.952823e6, n, source, Some(0.)), |a| {
                a.specification.temperature = Intensive::Free(Some(270.));
                a.specification.pressure = Intensive::Fixed(1.952823e6)
            })
        };
        let row = Observation {
            problem: Some(endpoint_at(2.)),
            final_problem: Some(endpoint_at(2.01)),
            temperature: 300.,
            pressure: 1.5e6,
            ..variant(0, 0.01)
        };
        let mut r = add_request(row.clone());
        r.coordinates.coordinates = vec![tied(), rc(ADD, RC::B)];
        let v = predict(&m, &row);
        assert_eq!(v.status, Available, "{}", v.message);
        assert!(v.compiled.is_some() && v.final_compiled.is_some());
        let g = grad(&m, &row, &v, &r.coordinates, None);
        assert_eq!(g.status, Available);
        assert_eq!(g.value.len(), 3);
        let h = (endpoint(v.final_solved.as_ref().unwrap()) - endpoint(v.solved.as_ref().unwrap()))
            / 0.01;
        agree(
            v.value.unwrap(),
            h - residual_h(&model(&pure(false)), 300., 1.5e6, &[1.], Branch::Vapor),
            1e-5,
            1e-6,
        );
        let x = fit_start(&p, &r).unwrap();
        for (j, step) in [0.02, 2.].into_iter().enumerate() {
            let (a, s) = if j == 0 {
                (g.value[0] + g.value[1], g.value[0].abs() + g.value[1].abs())
            } else {
                (g.value[2], g.value[2].abs())
            };
            cp_column(a, s, step, 1e-5, |h| {
                let mut x = x.clone();
                x[j] += h;
                output(&p, &r, &x)[0]
            });
        }
    }
}
// Independent WideIonic witness for this fixed-T,P symmetric dissociation.
// Only the branch and initial guesses come from the binary64 endpoints.
fn ionic_heat_wide(v: &epcsaft_fit::evaluator::ObservationEvaluation) -> Wide {
    let w = Wide::from_f64;
    let one = Wide::ONE;
    let t = w(298.15);
    let rt = w(R) * t;
    let m = model(&v.chart.parameters);
    let row = &v.rows[0];
    let p = &v.centers[0];
    let law = &v.chart.reaction_laws[SALT];
    assert_eq!([law.c, law.d, law.e, law.f], [0.; 4]);
    // Normalize the mixed site derivative seeds by an exact power of two
    // and undo the scaling once per direction after contraction.
    let scale = w(16.);
    let seed = |d: [f64; 5]| d.map(|v| w(v) / scale);
    let nu = seed([0., 0., -1., 1., 1.]);
    let dy = seed([0., 0., -2., 1., 1.]);
    let dt = seed([1., 0., 0., 0., 0.]);
    // C = nu·mu_res/RT - ln V. Its T and y derivatives include
    // the pressure-constrained volume response.
    let state = |y: Wide, mut volume: Wide| {
        let x = [one - y - y, y, y];
        for _ in 0..12 {
            let dv = [
                Wide::ZERO,
                volume / scale,
                Wide::ZERO,
                Wide::ZERO,
                Wide::ZERO,
            ];
            let a = |d: &[&[Wide]]| {
                m.residual_contraction(t, volume, &x, d).unwrap() * scale.powi(d.len() as i32)
            };
            let z = one - a(&[&dv]);
            let stiffness = one + a(&[&dv, &dv]);
            assert!(stiffness > Wide::ZERO);
            let correction = (z - w(1e5) * volume / rt) / stiffness;
            if correction.abs() <= w(128.) * Wide::EPSILON {
                let cv = a(&[&nu, &dv]) - one;
                let ct = a(&[&nu, &dt]) + cv * (z / t - a(&[&dv, &dt])) / stiffness;
                let cy = a(&[&nu, &dy]) - cv * a(&[&dv, &dy]) / stiffness;
                let h = -rt * (t * a(&[&dt]) + a(&[&dv]));
                return (a(&[&nu]) - volume.log(), ct, cy, h, volume);
            }
            volume += volume * correction;
        }
        panic!("wide liquid volume did not close");
    };
    let initial = &p.solved.as_ref().unwrap().state().unwrap().phases[0];
    let reference = |molality| {
        let s = w(m.parameters().fixed.molar_mass_kg_per_mol[0]) * w(molality);
        state(s / (one + s + s), w(initial.volume))
    };
    let fine = reference(1e-14);
    let coarse = reference(1e-12);
    let target = w(law.a) + w(law.b) / t + (w(10.) * fine.0 - coarse.0) / w(9.);
    let target_t = -w(law.b) / (t * t) + (w(10.) * fine.1 - coarse.1) / w(9.);
    let endpoint = |problem: &DeclaredProblem, result: &eq::DeclaredResult| {
        let f = &result.state().unwrap().phases[0];
        let feed = &problem.inputs().feed.values;
        assert_eq!(feed[1], feed[2]);
        let mut y = w(f.composition[1]);
        for _ in 0..8 {
            let (c, _, cy, h, volume) = state(y, w(f.volume));
            let residual = w(2.) * y.log() - (one - y - y).log() + c - target;
            if residual.abs() <= w(8.) * target.abs() * Wide::EPSILON {
                let n = (w(feed[0]) + w(feed[1])) / (one - y);
                assert!((n - w(f.amount)).abs() < w(1e-10));
                assert!((y - w(f.composition[1])).abs() < w(1e-10));
                assert!((volume.recip() - w(f.volume).recip()).abs() < w(1e-6));
                // The solvent formation enthalpy cancels on the conserved
                // water basis. The remaining standard term follows from K(T).
                return n * (h + y * rt * (one + t * target_t));
            }
            y -= residual / (w(2.) / y + w(2.) / (one - y - y) + cy);
            assert!(y > Wide::ZERO && y < w(0.5));
        }
        panic!("wide reaction did not close");
    };
    let a = endpoint(row.problem.as_ref().unwrap(), p.solved.as_ref().unwrap());
    let b = endpoint(
        row.final_problem.as_ref().unwrap(),
        p.final_solved.as_ref().unwrap(),
    );
    (b - a) / w(row.feed_amount) - fine.3
}

/// native.regression.ionic-addition
#[test]
fn check_ionic_addition_enthalpy() {
    let p = aqueous();
    let mut t = p3(3);
    t.component_intervals[1].clear();
    t.component_intervals[2].clear();
    let a = &mut t.component_intervals[0][0];
    a.lower = 200.;
    a.upper = 500.;
    a.correlation.form = Form::Polynomial(
        vec![33.59],
        Anchor {
            t: 298.15,
            h: -241826.,
            s: 188.83,
        },
    );
    let (q, l) = ionic(None, -2000.);
    let end = edited(&q, |a| a.feed.values[0] += 0.2);
    let row = Observation {
        temperature: 298.15,
        pressure: 1e5,
        composition: vec![1., 0., 0.],
        branch: Branch::Liquid,
        problem: Some(q),
        final_problem: Some(end),
        ..variant(0, 0.2)
    };
    let m = active(&p, &[(PF::SegmentCount, vec![0])], Some(t.clone()));
    let mut r = request();
    r.thermochemistry = Some(t);
    r.calibration_laws.insert(SALT.into(), l);
    r.coordinates.coordinates = vec![
        coordinate(F::SegmentCount, &[0], p.segment_count[0], 1., 1., 1.5),
        Coordinate {
            origin: -2000.,
            lower: -3000.,
            upper: -1000.,
            ..scaled(SALT, RC::B, 298.15)
        },
        shift(SALT, 313.15),
    ];
    r.observations.push(row.clone());
    let v = predict(&m, &row);
    assert_eq!(v.status, Available, "{}", v.message);
    let g = grad(&m, &row, &v, &r.coordinates, None);
    assert_eq!(g.status, Available);
    assert_eq!(g.value.len(), 3);
    let feed = residual_h(&m, 298.15, 1e5, &[1., 0., 0.], Branch::Liquid) - 241826.;
    let [a, b] = [v.solved.as_ref().unwrap(), v.final_solved.as_ref().unwrap()].map(|e| {
        let s = &e.state().unwrap().phases[0];
        let x = &s.composition;
        let h = endpoint(e);
        let charge = s.amount * (x[1] - x[2]);
        let n = s.amount * (x[0] + 0.5 * (x[1] + x[2]));
        let residual = s.amount
            * m.state(298.15, 1. / s.volume, x, true, Default::default())
                .unwrap()
                .caloric(epcsaft_props::PropertyObservable::ResidualEnthalpy)
                .unwrap();
        [h, h - feed * n, h + 1e6 * charge, residual]
    });
    let oracle = (b[0] - a[0]) / 0.2 - feed;
    let tol = 1e-9 * (a[0].abs() + b[0].abs()) / 0.2 + 1e-6;
    for y in [
        v.value.unwrap(),
        (b[1] - a[1]) / 0.2,
        (b[2] - a[2]) / 0.2 - feed,
    ] {
        agree(y, oracle, tol, 0.);
    }
    assert!(((b[0] - a[0] - b[3] + a[3]) / 0.2 + 241826.).abs() > tol);
    let x = fit_start(&p, &r).unwrap();
    for j in 0..3 {
        let [a, b, c] = [0.02, 0.01, 0.005].map(|h| {
            let f = |d| {
                let mut z = x.clone();
                z[j] += d;
                let mut eval = ObservationEvaluator::new(&p, &r).unwrap();
                ionic_heat_wide(eval.evaluate(&z, false).unwrap())
            };
            ((f(h) - f(-h)) / Wide::from_f64(2. * h * r.coordinates.coordinates[j].scale))
                .checked_f64()
                .unwrap()
        });
        let y = (4. * c - b) / 3.;
        agree((4. * b - a) / 3., y, 1e-7 * y.abs(), 0.);
        agree(g.value[j], y, 1e-6 * y.abs(), 0.);
    }
}
fn reactive_cp() -> Request {
    let mut r = request();
    r.thermochemistry = Some(thermal());
    r.calibration_laws.insert(ADD.into(), add_law(300.));
    r.coordinates.coordinates = vec![
        Coordinate {
            scale: 2.,
            lower: 180.,
            upper: 200.,
            ..tied()
        },
        Coordinate {
            scale: 10.,
            origin: 200.,
            lower: 100.,
            upper: 300.,
            ..rc(ADD, RC::B)
        },
    ];
    for t in [255., 260., 265., 270., 275.] {
        r.observations.push(Observation {
            kind: K::EquilibriumIsobaricHeatCapacity,
            problem: Some(problem(t, 3e6, 2., Some(5e6), None)),
            ..Default::default()
        });
    }
    r
}
/// native.regression.reactive-cp
#[test]
fn check_reactive_cp() {
    let mut p = ethane_pair();
    let mut r = reactive_cp();
    let m = caloric(&p, false);
    for row in &mut r.observations {
        row.observed = value(predict(&m, row));
    }
    r.weights = vec![1.; 5];
    p.dispersion_energy_over_k.fill(195.25);
    r.calibration_laws.get_mut(ADD).unwrap().b = 220.;
    let start = fit_start(&p, &r).unwrap();
    let result = settled(fit(&p, &r, &[]).unwrap());
    let cov = &result.covariance;
    assert!(
        cov.rank == 2
            && cov.singular_values.len() == 2
            && cov.active_bounds.is_empty()
            && cov.outcome == C::Available
    );
    agree(result.physical[0], 191.42, 0., 1e-6);
    agree(result.physical[2], 200., 0., 1e-6);
    agree(result.final_cost, 0., 1e-20, 0.);
    let mut all = r.coordinates.clone();
    for k in [RC::A, RC::C, RC::D] {
        all.coordinates.push(rc(ADD, k));
    }
    for x in [start, result.optimizer] {
        let center = columns(&p, &r, &x);
        let m = caloric(&center.chart.parameters, false);
        for (i, row) in center.rows.iter().enumerate() {
            regular(&m, row);
            let v = predict(&m, row);
            assert!(v.value.is_some() && v.compiled.is_some());
            let mut h = row.clone();
            h.kind = K::SystemEnthalpy;
            let mut enthalpy = v.clone();
            project_prediction_with(&m, &h, &mut enthalpy, &Default::default());
            agree(
                value(enthalpy),
                endpoint(v.solved.as_ref().unwrap()),
                1e-5,
                1e-10,
            );
            let group = differentiate_group_with(
                &m,
                &[&h, row],
                &v,
                Some(&all),
                &[],
                None,
                None,
                &Default::default(),
            );
            let g = &group[1];
            assert!(g.status == Available && g.value.len() == 6);
            let sum = g.value[0].abs() + g.value[1].abs();
            for (j, step) in [0.02, 0.02, 2., 0.001, 0.001, 1e-5, 0.02]
                .into_iter()
                .enumerate()
            {
                let (a, s) = if j == 6 {
                    (g.value[0] + g.value[1], sum)
                } else {
                    (g.value[j], g.value[j].abs())
                };
                cp_column(a, s, step, 1e-7, |delta| {
                    let mut params = center.chart.parameters.clone();
                    let mut moved = row.clone();
                    match j {
                        0 | 1 => params.dispersion_energy_over_k[j] += delta,
                        6 => {
                            for v in &mut params.dispersion_energy_over_k {
                                *v += delta
                            }
                        }
                        _ => {
                            moved.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
                                if let ReactionLaw::Correlation(l) = &mut a.reactions[0].law {
                                    l.coefficients[[1, 0, 2, 3][j - 2]] += delta
                                }
                            }))
                        }
                    }
                    value(predict(&caloric(&params, false), &moved))
                });
            }
            for j in 0..2 {
                let (s, step) = if j == 0 {
                    (2. * sum, 0.01)
                } else {
                    (10. * g.value[2].abs(), 0.2)
                };
                cp_column(
                    center.residual_optimizer_gradient[(i, j)],
                    s,
                    step,
                    1e-7,
                    |d| {
                        let mut z = x.clone();
                        z[j] += d;
                        output(&p, &r, &z)[i]
                    },
                );
            }
        }
    }
    let mut signed = r.observations[0].clone();
    signed.form = LogRatio;
    let mut t = thermal();
    t.component_intervals[0][0].correlation.form = Form::Polynomial(
        vec![-1000.],
        Anchor {
            t: 300.,
            h: 0.,
            s: 0.,
        },
    );
    let v = predict(&active(&p, &[], Some(t)), &signed);
    assert!(v.value.unwrap() < 0. && v.status == NonpositiveLogArgument);
}
#[test]
fn check_reactive_cp_starts() {
    let mut p = ethane_pair();
    let m = caloric(&p, false);
    let row = reactive_cp().observations.remove(2);
    let ids = vec!["A".to_string(), "B".to_string()];
    let evaluate =
        |m: &HelmholtzModel, r: &Observation, earlier: Option<&Prediction>, component_ids| {
            predict_with(
                m,
                r,
                PredictOptions {
                    earlier,
                    component_ids,
                    ..Default::default()
                },
                None,
                None,
            )
        };
    let base = evaluate(&m, &row, None, ids.clone());
    let y = base.value.expect(&base.message);
    let same = evaluate(&m, &row, Some(&base), ids.clone());
    agree(value(same), y, 0., 1e-10);
    for n in [1, 800] {
        let mut limited = row.clone();
        limited.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
            a.limits.attempt_iterations = Some(n)
        }));
        let v = predict(&m, &limited);
        let s = v.solved.as_ref().unwrap();
        let attempt = s.attempts().last().unwrap();
        if n == 1 {
            assert_eq!(attempt.work.iterations, 1);
            assert_eq!(format!("{:?}", attempt.kind), "Cold");
            assert!(v.refusal_convergence.is_none());
            agree(value(v), y, 0., 1e-10);
        } else {
            assert_eq!(
                attempt.solver_settings.as_ref().unwrap().options.max_iter,
                800
            );
            assert_eq!(value(v), y);
        }
    }
    let timeout = predict_with(
        &m,
        &row,
        PredictOptions {
            deadline: Some(std::time::Instant::now()),
            ..Default::default()
        },
        None,
        None,
    );
    assert!(timeout.value.is_none() && timeout.refusal_convergence.is_some());
    let absent = predict(&model(&p), &row);
    assert_eq!(absent.status, ThermochemistryUnavailable);
    assert_eq!(
        absent.refused_operation,
        Some(eq::RefusedOperation::Thermochemistry)
    );
    let cause = absent.refusal_convergence.unwrap();
    assert!(cause.residual.is_nan() && cause.criterion.is_none());
    p.dispersion_energy_over_k.fill(195.25);
    let other = caloric(&p, false);
    let mut moved = row.clone();
    moved.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
        if let ReactionLaw::Correlation(l) = &mut a.reactions[0].law {
            l.coefficients[1] = 220.
        }
    }));
    assert!(!same_state(&row, &moved));
    let cold = value(predict(&other, &moved));
    let warm = evaluate(&other, &moved, Some(&base), ids.clone());
    assert_ne!(
        format!(
            "{:?}",
            warm.solved
                .as_ref()
                .unwrap()
                .attempts()
                .last()
                .unwrap()
                .kind
        ),
        "PhysicalAmounts"
    );
    agree(value(warm), cold, 0., 1e-10);
    let mut swapped = ids.clone();
    swapped.reverse();
    assert_eq!(
        evaluate(&other, &moved, Some(&base), swapped).status,
        InadmissibleTrial
    );
    let mut no = base.clone();
    no.status = CentralSolveUnavailable;
    assert_eq!(
        evaluate(&other, &moved, Some(&no), ids.clone()).status,
        InadmissibleTrial
    );
    for k in 0..4 {
        let mut invalid = moved.clone();
        invalid.problem = Some(edited(moved.problem.as_ref().unwrap(), |a| match k {
            0 => a.feed.values[0] *= 2.,
            1 => a.specification.temperature = Intensive::Fixed(266.),
            2 => a.reactions[0].stoichiometry[0] -= 1.,
            _ => {
                a.reactions[0]
                    .reference
                    .as_mut()
                    .unwrap()
                    .reference_pressure_pa = Some(3e6)
            }
        }));
        assert_eq!(
            evaluate(&other, &invalid, Some(&base), ids.clone()).status,
            InadmissibleTrial
        );
    }
}
fn source_law(l: &ReactionLogPolynomial) -> epcsaft_props::ReactionLogPolynomial {
    epcsaft_props::ReactionLogPolynomial {
        a: l.a,
        b: l.b,
        c: l.c,
        d: l.d,
        e: l.e,
        f: l.f,
        temperature_min: l.temperature_min,
        temperature_max: l.temperature_max,
        reference_temperature: l.reference_temperature,
        standard_state_id: l.standard_state_id.clone(),
    }
}
fn ln_k(l: &ReactionLogPolynomial, t: f64, d: usize) -> f64 {
    epcsaft_props::reaction_log_value(&source_law(l), t, d).unwrap()
}
fn shifts() -> Request {
    let mut r = request();
    let ln = std::f64::consts::LN_10;
    let lb = ReactionLogPolynomial {
        a: -9.004 * ln,
        b: -2617. * ln,
        d: 0.009 * ln,
        temperature_max: 400.,
        ..law()
    };
    let q = edited(&two_reactions(), |a| {
        a.reactions[0].law = polynomial(&law_a());
        a.reactions[1].law = polynomial(&lb);
    });
    for (name, l) in [("reaction_a", law_a()), ("reaction_b", lb)] {
        r.calibration_laws.insert(name.into(), l);
        r.coordinates.coordinates.push(Coordinate {
            origin: 100.,
            scale: 1000.,
            lower: -5000.,
            upper: 5000.,
            ..shift(name, 313.15)
        });
        for t in [293.15, 313.15, 353.15, 393.15] {
            r.observations.push(logk(&at(&q, t), name));
        }
    }
    data(&neutral(3), &mut r, &[1.1, -0.8]);
    r
}
fn joint(r: &Request) -> Request {
    let p = neutral(3);
    let mut r = r.clone();
    let v = p.segment_count[0];
    r.coordinates.coordinates.insert(
        1,
        coordinate(F::SegmentCount, &[0], v, 0.1, v - 0.5, v + 0.5),
    );
    r.observations
        .push(density(300., 1e5, &[1., 0., 0.], Branch::Vapor));
    data(&p, &mut r, &[1.1, 0.2, -0.8]);
    r
}
fn shift_columns(p: &Parameters, r: &Request, x: &[f64], log: bool) {
    let at = columns(p, r, x);
    for k in 0..x.len() {
        let mut signal = false;
        for i in 0..r.observations.len() {
            let f = |d| {
                let mut z = x.to_vec();
                z[k] += d;
                let y = output(p, r, &z)[i];
                if log { y.ln() } else { y }
            };
            signal |= ((f(0.0025) - f(-0.0025)) / 0.005).abs() >= 1e-2;
            ladder(
                at.optimizer_gradient[(i, k)] / if log { at.predictions[i] } else { 1. },
                0.005,
                f,
                false,
            );
        }
        assert!(signal);
    }
}
#[test]
fn check_shift_columns() {
    shift_columns(&neutral(3), &shifts(), &[0.6, -0.4], false)
}
#[test]
fn check_shift_sequence() {
    let p = neutral(3);
    let r = shifts();
    let run = |r: &Request, x: &[f64]| {
        let mut v = fit_sequence(&p, r, &[x.to_vec()], 100, 600., &[]).unwrap();
        assert_eq!(v.len(), 1);
        settled(v.remove(0))
    };
    let start = [0.4, 0.2];
    let first = run(&r, &start);
    for (i, b) in [1200., -700.].into_iter().enumerate() {
        agree(first.optimizer[i], (b - 100.) / 1000., 1e-8, 1e-10);
        agree(first.physical[i], b, 1e-8, 1e-10);
    }
    agree(first.initial_cost, 6.471776440961e-3, 0., 1e-10);
    let zero = run(&r, &[-0.1, -0.1]);
    let ordinary = settled(fit(&p, &r, &[]).unwrap());
    assert_eq!(zero.optimizer, ordinary.optimizer);
    assert_eq!(zero.physical, ordinary.physical);
    assert_eq!(zero.iterations, ordinary.iterations);
    assert_eq!(zero.initial_cost, ordinary.initial_cost);
    agree(ordinary.initial_cost, 8.382905054399e-3, 0., 1e-10);
    let mut pre = r.clone();
    pre.calibration_laws = r
        .coordinates
        .apply_reaction_laws(&r.calibration_laws, &start)
        .unwrap();
    let shifted = settled(fit(&p, &pre, &[]).unwrap());
    agree(first.initial_cost, shifted.initial_cost, 0., 1e-12);
    assert_eq!(first.iterations, shifted.iterations);
    for (i, b) in [500., 300.].into_iter().enumerate() {
        agree(b + shifted.physical[i], first.physical[i], 1e-8, 0.);
    }
    let mut boxed = r.clone();
    boxed.coordinates.coordinates[0].lower = 0.;
    boxed.coordinates.coordinates[0].upper = 1000.;
    let a = run(&boxed, &start);
    let b = fit(&p, &boxed, &[]).unwrap();
    agree(a.optimizer[0], 0.9, 1e-8, 0.);
    agree(b.optimizer[0], 0.9, 1e-8, 0.);
    agree(a.optimizer[1], b.optimizer[1], 1e-6, 0.);
    let reader = columns(&p, &r, &first.optimizer);
    let j = reader.residual_optimizer_gradient.values();
    assert_eq!(j.len(), first.optimizer_jacobian.len());
    for (&a, &b) in j.iter().zip(&first.optimizer_jacobian) {
        agree(a, b, 1e-10, 1e-10);
    }
    let mixed = run(&joint(&r), &[0.4, 0., 0.2]);
    for (x, y) in mixed.optimizer.into_iter().zip([1.1, 0.2, -0.8]) {
        agree(x, y, 1e-8, 0.);
    }
}
#[test]
fn check_shift_minimax() {
    let p = neutral(2);
    let (q, l) = reacting_bubble();
    let mut r = request();
    r.calibration_laws.insert("iso".into(), l);
    r.coordinates.coordinates = vec![
        Coordinate {
            lower: -50.,
            upper: 50.,
            ..rc("iso", RC::A)
        },
        Coordinate {
            lower: -20000.,
            upper: 20000.,
            ..shift("iso", 200.)
        },
    ];
    r.observations = vec![
        solved(K::EquilibriumPressure, &q, 0, &[]),
        solved(K::PartialPressure, &q, 1, &[0]),
    ];
    for row in &mut r.observations {
        row.observed = value(predict(&model(&p), row)) * 1.01;
    }
    r.minimax = Some(MinimaxRequest {
        targets: vec![0, 1],
        q: 0.01,
        tolerance: 1e-8,
        activity_distance: 1e-6,
        margin: 0.1,
        ..Default::default()
    });
    let start = fit_start(&p, &r).unwrap();
    let x = [start[0] + 0.02, start[1] + 0.03];
    let e = columns(&p, &r, &x);
    let reader = fit_minimax(&p, &r, Some(&x)).unwrap().minimax.unwrap();
    assert_eq!(reader.availability, "values_only");
    let mut n = 0;
    for (j, t) in reader.rows.iter().enumerate() {
        if t.kind == "target" {
            n += 1;
            let slope = 1. / (std::f64::consts::LN_10 * e.predictions[t.row]);
            for k in 0..2 {
                agree(
                    reader.jacobian[j * reader.point.len() + k],
                    t.sign * slope * e.optimizer_gradient[(t.row, k)] / t.scale,
                    0.,
                    1e-10,
                );
            }
        }
    }
    assert_eq!(n, 4);
    shift_columns(&p, &r, &x, true);
    let solved = fit_minimax(&p, &r, None).unwrap();
    let m = solved.minimax.as_ref().unwrap();
    assert_eq!(m.availability, "available");
    assert!(m.feasible && m.stationary && solved.chart.reaction_laws.len() == 1);
    for (v, y) in [
        (m.t, 1.246877e-4),
        (solved.physical[0], -5.188913),
        (solved.physical[1], 6.403402),
    ] {
        agree(v, y, 0., 1e-6);
    }
    let carried = vec![start[0], 3000. / 2500.];
    let mut pre = r.clone();
    pre.calibration_laws = r
        .coordinates
        .apply_reaction_laws(&r.calibration_laws, &carried)
        .unwrap();
    let reference = fit_minimax(&p, &pre, None).unwrap();
    let mut direct = r.clone();
    direct.start = Some(carried.clone());
    let ordinary = fit(&p, &direct, &[]).unwrap();
    let seq = fit_sequence(&p, &r, &[carried], 1000, 600., &[]).unwrap();
    assert_eq!(seq.len(), 1);
    assert_eq!(ordinary.physical, seq[0].physical);
    assert_eq!(ordinary.iterations, seq[0].iterations);
    for v in [&ordinary, &seq[0]] {
        let m = v.minimax.as_ref().unwrap();
        assert_eq!(m.availability, "available");
        for a in [&reference, &solved] {
            agree(
                ln_k(&v.chart.reaction_laws["iso"], 180., 0),
                ln_k(&a.chart.reaction_laws["iso"], 180., 0),
                0.,
                1e-6,
            );
        }
        agree(m.t, reference.minimax.as_ref().unwrap().t, 0., 1e-6);
    }
    // Pounce records constraint and Jacobian callback work on its own
    // evidence. The evaluator counts only requests that miss its cache.
    let diagnostics = |v: &Output| {
        let evidence = v
            .minimax
            .as_ref()
            .unwrap()
            .ipopt_diagnostics
            .as_ref()
            .unwrap();
        (
            (evidence.evals[2], evidence.evals[3]),
            evidence.iterations[0].obj_value,
        )
    };
    let (solved_work, solved_start) = diagnostics(&solved);
    for a in [&ordinary, &reference] {
        let (work, start) = diagnostics(a);
        assert_ne!(work, solved_work);
        assert_ne!(start, solved_start);
    }
}
/// native.regression.reaction-enthalpy-shift
#[test]
fn check_reaction_enthalpy_shift() {
    let p = neutral(3);
    let r = shifts();
    assert_eq!(fit_start(&p, &r).unwrap(), [-0.1, -0.1]);
    let dir = reaction_direction(r.coordinates.coordinates[0].reaction.as_ref().unwrap());
    let mut tangent = law();
    tangent.set_source_coefficients(dir);
    for h in [0., -25., 25., -2500., 2500., -5000., 5000.] {
        let laws = r
            .coordinates
            .apply_reaction_laws(&r.calibration_laws, &[(h - 100.) / 1000.; 2])
            .unwrap();
        for (name, base) in &r.calibration_laws {
            let l = &laws[name];
            agree(ln_k(l, 313.15, 0), ln_k(base, 313.15, 0), 2e-12, 0.);
            assert_eq!(
                (
                    l.c,
                    l.d,
                    l.reference_temperature,
                    l.temperature_min,
                    l.temperature_max,
                    &l.standard_state_id
                ),
                (
                    base.c,
                    base.d,
                    base.reference_temperature,
                    base.temperature_min,
                    base.temperature_max,
                    &base.standard_state_id
                )
            );
            if h == 0. {
                assert_eq!(
                    l.source_coefficients().map(f64::to_bits),
                    base.source_coefficients().map(f64::to_bits)
                );
            }
            for t in [293.15, 313.15, 353.15, 393.15] {
                agree(R * t * t * ln_k(&tangent, t, 1), 1., 1e-12, 0.);
                let a = t * t * ln_k(l, t, 1);
                let b = t * t * ln_k(base, t, 1);
                agree(
                    b - a,
                    -h / R,
                    32. * f64::EPSILON * a.abs().max(b.abs()).max((h / R).abs()),
                    0.,
                );
                if l.c == 0. {
                    let [a, b, c] = reaction_log10_reciprocal(l).unwrap();
                    agree(
                        -std::f64::consts::LN_10 * (a / t + b + c * t),
                        ln_k(l, t, 0),
                        2e-12,
                        0.,
                    );
                }
            }
        }
    }
    let result = settled(fit(&p, &r, &[]).unwrap());
    assert_eq!(result.covariance.rank, 2);
    assert_eq!(result.chart.reaction_laws.len(), 2);
    for (i, h) in [1200., -700.].into_iter().enumerate() {
        agree(result.physical[i], h, 1e-8, 1e-10);
    }
    let mixed = settled(fit(&p, &joint(&r), &[]).unwrap());
    assert_eq!(mixed.covariance.rank, 3);
    for (a, b) in mixed.optimizer.into_iter().zip([1.1, 0.2, -0.8]) {
        agree(a, b, 1e-8, 1e-10);
    }
    assert!(reaction_log10_reciprocal(&law_a()).is_err());
    for k in 0..2 {
        let mut changed = r.calibration_laws["reaction_b"].clone();
        if k == 0 {
            changed.e = 1.
        } else {
            changed.f = 1.
        }
        assert_ne!(
            polynomial(&changed),
            polynomial(&r.calibration_laws["reaction_b"])
        );
        assert!(reaction_log10_reciprocal(&changed).is_err());
    }
    let mut bad = r.clone();
    bad.coordinates.coordinates[0]
        .reaction
        .as_mut()
        .unwrap()
        .pivot_temperature = 0.;
    assert_eq!(fit(&p, &bad, &[]).unwrap().status, "invalid_setup");
    for k in [RC::A, RC::B] {
        let mut pair = r.clone();
        pair.coordinates.coordinates.truncate(1);
        let plain = Coordinate {
            origin: if k == RC::A { 0.4 } else { 80. },
            ..scaled("reaction_a", k, if k == RC::A { 1. } else { 80. })
        };
        pair.coordinates.coordinates.push(plain.clone());
        for j in 0..2 {
            if j == 1 {
                pair.coordinates.coordinates.reverse();
            }
            let mut x = fit_start(&p, &pair).unwrap();
            x[1 - j] += 0.4;
            let baseline = pair
                .coordinates
                .apply_reaction_laws(&pair.calibration_laws, &x)
                .unwrap();
            x[j] = 2.4;
            let laws = pair
                .coordinates
                .apply_reaction_laws(&pair.calibration_laws, &x)
                .unwrap();
            let a = &baseline["reaction_a"];
            let b = &laws["reaction_a"];
            agree(ln_k(a, 313.15, 0), ln_k(b, 313.15, 0), 2e-12, 0.);
            for t in [293.15, 313.15, 353.15, 393.15] {
                agree(
                    R * t * t * (ln_k(b, t, 1) - ln_k(a, t, 1)) / 2500.,
                    1.,
                    1e-12,
                    0.,
                );
            }
            data(&p, &mut pair, &x);
            let out = settled(fit(&p, &pair, &[]).unwrap());
            assert_eq!(out.covariance.rank, 2);
            for (&a, &b) in out.optimizer.iter().zip(&x) {
                agree(a, b, 1e-8, 1e-10);
            }
            for (row, y) in pair.observations.iter().zip(&out.predictions) {
                let mut replay = row.clone();
                replay.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
                    a.reactions[0].law = polynomial(&out.chart.reaction_laws["reaction_a"])
                }));
                assert_eq!(value(predict(&model(&p), &replay)), *y);
            }
            for c in [plain.clone(), shift("reaction_a", 300.)] {
                let mut dup = pair.clone();
                dup.coordinates.coordinates.push(c);
                assert_eq!(fit(&p, &dup, &[]).unwrap().status, "invalid_setup");
            }
        }
    }
    let mut pre = r.clone();
    let offsets = [-8201.9, 8418.5];
    for c in &mut pre.coordinates.coordinates {
        c.lower = -1e4;
        c.upper = 1e4;
    }
    pre.calibration_laws = pre
        .coordinates
        .apply_reaction_laws(&r.calibration_laws, &offsets.map(|h| (h - 100.) / 1000.))
        .unwrap();
    for (c, h) in pre.coordinates.coordinates.iter_mut().zip(offsets) {
        c.lower -= h;
        c.upper -= h;
    }
    let start = fit_start(&p, &pre).unwrap();
    assert_eq!(pre.coordinates.physical(&start).unwrap(), [0., 0.]);
    let laws = pre
        .coordinates
        .apply_reaction_laws(&pre.calibration_laws, &[0.15, -0.3])
        .unwrap();
    for (i, n) in ["reaction_a", "reaction_b"].into_iter().enumerate() {
        agree(
            R * 313.15
                * 313.15
                * (ln_k(&laws[n], 313.15, 1) - ln_k(&r.calibration_laws[n], 313.15, 1)),
            offsets[i] + [250., -200.][i],
            1e-8,
            0.,
        );
    }
    // The effective references must agree at both ends of an addition.
    let (base, law) = ionic(None, 0.);
    let q = edited(&base, |a| a.reactions[0].name = "reaction_a".into());
    let mut wrong = r.clone();
    wrong.calibration_laws.insert("reaction_a".into(), law);
    wrong.coordinates.coordinates.truncate(1);
    let first = solved(K::PhaseMoleFraction, &q, 0, &[1]);
    let mut last = first.clone();
    last.kind = K::AdditionEnthalpy;
    last.final_problem = Some(edited(&q, |a| {
        a.source_reference.as_mut().unwrap().species_reference =
            vec![PureGas, InfiniteDilution, InfiniteDilution];
    }));
    wrong.observations = vec![first, last];
    reject(&aqueous(), &wrong, "tied species references disagree");
    let error = ObservationEvaluator::new(&aqueous(), &wrong).err().unwrap();
    assert!(format!("{error:?}").contains("tied species references disagree"));
}
#[test]
fn check_reaction_interval_ties() {
    let p = neutral(3);
    let mut equal = shifts();
    equal.coordinates.coordinates[1] = scaled("reaction_a", RC::B, 80.);
    equal.observations.truncate(2);
    for row in &mut equal.observations {
        row.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
            if let ReactionLaw::Correlation(l) = &mut a.reactions[0].law {
                l.temperature_max = 393.15
            }
        }));
    }
    for row in equal.observations.clone() {
        equal.observations.push(solved(
            K::PhaseMoleFraction,
            row.problem.as_ref().unwrap(),
            0,
            &[1],
        ));
    }
    for longer in [true, false] {
        let mut mixed = equal.clone();
        for i in [1, 3] {
            mixed.observations[i].problem = Some(edited(
                equal.observations[i].problem.as_ref().unwrap(),
                |a| {
                    if let ReactionLaw::Correlation(l) = &mut a.reactions[0].law {
                        if longer {
                            l.temperature_max = 436.85
                        } else {
                            l.temperature_min = 275.
                        }
                    }
                },
            ));
        }
        assert_ne!(
            mixed.observations[1]
                .problem
                .as_ref()
                .unwrap()
                .inputs()
                .reactions[0],
            equal.observations[1]
                .problem
                .as_ref()
                .unwrap()
                .inputs()
                .reactions[0]
        );
        assert!(!same_state(&mixed.observations[1], &equal.observations[1]));
        assert!(!same_state(&mixed.observations[3], &equal.observations[3]));
        for x in [[-0.1, 1.], [0.2, 1.1]] {
            let a = columns(&p, &equal, &x);
            let b = columns(&p, &mixed, &x);
            for (u, v) in [
                (a.predictions.as_slice(), b.predictions.as_slice()),
                (&a.residuals, &b.residuals),
                (a.optimizer_gradient.values(), b.optimizer_gradient.values()),
                (
                    a.residual_optimizer_gradient.values(),
                    b.residual_optimizer_gradient.values(),
                ),
            ] {
                assert_eq!(u.len(), v.len());
                for (&x, &y) in u.iter().zip(v) {
                    assert!(x.is_finite());
                    assert_eq!(x.to_bits(), y.to_bits());
                }
            }
            for (row, original) in b.rows.iter().zip(&mixed.observations) {
                let interval = |r: &Observation| {
                    let ReactionLaw::Correlation(l) =
                        &r.problem.as_ref().unwrap().inputs().reactions[0].law
                    else {
                        panic!()
                    };
                    (l.temperature_min, l.temperature_max)
                };
                assert_eq!(interval(row), interval(original));
            }
        }
        let applied = columns(&p, &mixed, &[0.2, 1.1]);
        let law = &applied.chart.reaction_laws["reaction_a"];
        let mut replay = mixed.observations.clone();
        let m = model(&p);
        for (row, result) in replay.iter_mut().zip(&applied.rows) {
            row.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
                let ReactionLaw::Correlation(l) = &mut a.reactions[0].law else {
                    panic!()
                };
                l.coefficients = [law.a, law.b, law.c, law.d, law.e, law.f];
            }));
            assert_eq!(
                row.problem.as_ref().unwrap().inputs().reactions[0],
                result.problem.as_ref().unwrap().inputs().reactions[0]
            );
            assert_eq!(
                value(predict(&m, row)).to_bits(),
                value(predict(&m, result)).to_bits()
            );
        }
        if !longer {
            continue;
        }
        for rows in [&applied.rows, &replay] {
            for i in [0, 1] {
                let ReactionLaw::Correlation(q) =
                    &rows[i].problem.as_ref().unwrap().inputs().reactions[0].law
                else {
                    panic!()
                };
                let mut l = source_law(law);
                l.temperature_min = q.temperature_min;
                l.temperature_max = q.temperature_max;
                assert_eq!(
                    epcsaft_props::evaluate_reaction_properties(&l, 415.).is_ok(),
                    i == 1
                );
            }
            // Rust validates this interval at construction, before a narrow
            // row can enter either predict or the two-row evaluator.
            let at_415 = |row: &Observation| {
                let q = row.problem.as_ref().unwrap();
                let mut a = q.inputs().clone();
                a.specification.temperature = Intensive::Fixed(415.);
                let ReactionLaw::Correlation(l) = &mut a.reactions[1].law else {
                    panic!()
                };
                l.temperature_max = 436.85;
                DeclaredProblem::new(q.topology().clone(), a)
            };
            let mut wider = rows[3].clone();
            wider.problem = Some(at_415(&wider).unwrap());
            assert_eq!(predict(&m, &wider).status, Available);
            let refusal = at_415(&rows[2]).unwrap_err();
            assert!(format!("{refusal:?}").contains("temperature interval"));
        }
        let mut pivot = mixed.clone();
        pivot.coordinates.coordinates[0]
            .reaction
            .as_mut()
            .unwrap()
            .pivot_temperature = 415.;
        for _ in 0..2 {
            reject(
                &p,
                &pivot,
                "enthalpy shift pivot outside correlation interval",
            );
            pivot.observations.swap(0, 1);
        }
        for i in 0..8 {
            let mut bad = mixed.clone();
            for (j, row) in bad.observations.iter_mut().enumerate() {
                row.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
                    let r = &mut a.reactions[0];
                    if i >= 6 {
                        a.source_reference = Some(reference(3));
                        r.reference = Some(ReactionReference {
                            reference_pressure_pa: Some(1e5),
                            source_basis: CommonMolalityInfiniteDilution,
                        });
                    }
                    if j != 1 {
                        return;
                    }
                    let ReactionLaw::Correlation(l) = &mut r.law else {
                        panic!()
                    };
                    match i {
                        0 => l.coefficients[1] += 1.,
                        1 => l.coefficients[4] = 1.,
                        2 => l.coefficients[5] = 1.,
                        3 => l.standard_state_id = "different".into(),
                        4 => r.stoichiometry[0] += 1.,
                        5 => l.reference_temperature += 1.,
                        6 => r.reference.as_mut().unwrap().reference_pressure_pa = Some(2e5),
                        _ => {
                            r.reference.as_mut().unwrap().source_basis =
                                RawMoleFractionInfiniteDilution
                        }
                    }
                }));
            }
            reject(&p, &bad, "tied declarations or starts disagree");
        }
    }
}
/// native.regression.reactive-solvent-activity
#[test]
fn check_reactive_solvent_activity() {
    let p = aqueous();
    let m = active(&p, &[(PF::SegmentCount, vec![0])], None);
    let q = edited(&ionic(None, 0.).0, |a| {
        if let ReactionLaw::Correlation(l) = &mut a.reactions[0].law {
            l.coefficients[0] = 1e-4f64.ln()
        }
    });
    let mut row = solved(K::PhaseSolventActivity, &q, 0, &[0]);
    row.analytical_solute_molality = 1.;
    let reference = m.solvent_reference(298.15, 1e5, &[1., 0., 0.]).unwrap();
    let oracle = |v: &Prediction| {
        m.solvent_activity(
            298.15,
            1e5,
            &v.solved.as_ref().unwrap().state().unwrap().phases[0].composition,
            &reference,
        )
        .unwrap()
    };
    let v = predict(&m, &row);
    assert_eq!(v.status, Available, "{}", v.message);
    agree(v.value.unwrap(), oracle(&v).solvent_activity, 1e-12, 1e-10);
    let g = differentiate_with(&m, &row, &v, &Default::default());
    assert_eq!(g.status, Available);
    ladder(
        g.value[0],
        0.001,
        |s| {
            let mut q = p.clone();
            q.segment_count[0] += s;
            value(predict(&model(&q), &row))
        },
        false,
    );
    // A reaction-free pure feed has only solvent in the phase support.
    let base = liquid(&m, vec![1., 0., 0.], 298.15, 1e5);
    row.problem = Some(
        DeclaredProblem::new(
            DeclaredTopology::new(phase(Liquid, Free, &[0]), vec![]).unwrap(),
            base.inputs().clone(),
        )
        .unwrap(),
    );
    row.analytical_solute_molality = 0.;
    let pure = predict(&m, &row);
    assert!(
        pure.status == Available && pure.analytical_osmotic_coefficient.is_none(),
        "{pure:?}"
    );
    agree(pure.value.unwrap(), 1., 1e-12, 1e-10);
    assert_eq!(pure.analytical_osmotic_cause, "OsmoticUndefinedPureSolvent");
    row.problem = Some(liquid(&m, vec![1., 0.02, 0.02], 298.15, 1e5));
    row.analytical_solute_molality = 0.04 / p.fixed.molar_mass_kg_per_mol[0];
    let v = predict(&m, &row);
    let a = oracle(&v);
    agree(v.value.unwrap(), a.solvent_activity, 1e-12, 1e-10);
    agree(
        v.analytical_osmotic_coefficient.unwrap(),
        a.osmotic_coefficient.unwrap(),
        1e-12,
        1e-10,
    );
    row.problem = Some(at(row.problem.as_ref().unwrap(), 303.15));
    let mut fresh = predict(&m, &row);
    assert!(fresh.status == Available && fresh.value != v.value);
    let expected = fresh.value;
    project_prediction_with(&m, &row, &mut fresh, &Default::default());
    assert_eq!(fresh.value, expected);
}
