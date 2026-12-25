//! Synthetic sI consistency and derivative witnesses on one liquid (#468).
#[path = "../../epcsaft-props/tests/common/mod.rs"]
mod common;
use SolvedStateActionStatus as Status;
use SolvedStateObservableKind as K;
use epcsaft_core::{
    convergence::difference_check, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eq::{
    compile::{CompiledModel, compile_declared, compile_special},
    continuation::continue_equilibrium,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology, Section},
    driver::{DriverLimits, EquilibriumResult, solve_compiled},
    layout::{Condition, EnvelopeCoordinate},
    nlp::PounceBackend,
    problem::*,
    rows,
    sensitivity::{
        SolvedStateActionDirection as D, SolvedStateActionValue, SolvedStateObservable as O,
        solved_state_actions,
    },
    solids::SolidStatus,
    stability::{discover_phases, stability_test},
};
use epcsaft_props::{
    CageGuestOccupancy, CageHydrateSpec, CageSpec,
    GuestOccupancy::{self, *},
    PartialHeatCapacities,
    density::DensityBranch::Liquid,
};

const CENTER: [f64; 6] = [280., 3e6, 55.5, 0.05, 0.02, 1.];
const P0: f64 = 101325.;
const ROW: f64 = 1e-10;
const COEFFICIENTS: [[(f64, f64); 2]; 2] = [
    [(0.7228, 3187.), (0.2474, 3410.)],
    [(23.35, 2653.), (42.46, 2813.)],
];

fn topology() -> DeclaredTopology {
    DeclaredTopology::new(
        PhaseSpec {
            name: "L".into(),
            kind: PhaseKind::Liquid,
            amount: AmountKind::Free,
            support: (0..5).collect(),
            composition_guess: vec![],
            packing_guess: None,
        },
        vec![],
    )
    .unwrap()
}

fn inputs([t, p, w, x, y, salt]: [f64; 6]) -> DeclaredInputs {
    // Antunes et al. (2018), Table 2. P°, volume and interval are synthetic.
    let t0 = 273.15;
    let (cp, slope) = (-37.32, 0.179);
    let v = -4622.6 - cp * t0 + 0.5 * slope * t0 * t0;
    let law = ReactionLaw::Correlation(ReactionLogPolynomial {
        coefficients: [
            (1263. - v) / (R * t0) + slope * t0 / (2. * R),
            v / R,
            (slope * t0 - cp) / R,
            -slope / (2. * R),
            0.,
            0.,
        ],
        reference_temperature: t0,
        temperature_min: 260.,
        temperature_max: 300.,
        standard_state_id: "pure-liquid".into(),
    });
    let cages = COEFFICIENTS
        .into_iter()
        .zip([1. / 23., 3. / 23.])
        .map(|(laws, multiplicity_per_water)| CageSpec {
            multiplicity_per_water,
            guests: laws
                .into_iter()
                .enumerate()
                .map(|(j, (a, b_k))| CageGuestOccupancy {
                    species_index: j + 1,
                    occupancy: TwoParameter {
                        a_k_per_pa: a / (1000. * P0),
                        b_k,
                        temperature_min_k: 260.,
                        temperature_max_k: 300.,
                    },
                })
                .collect(),
        })
        .collect();
    let solid = SolidSpec {
        cage: Some(CageHydrateSpec { cages }),
        dissolution: ReactionSpec {
            name: "lattice".into(),
            stoichiometry: vec![1., 0., 0., 0., 0.],
            law,
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(P0),
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
            }),
        },
        amount: AmountKind::Pinned(0.),
        molar_volume_m3_per_mol: 22.6695e-6,
        pressure_min_pa: None,
        pressure_max_pa: None,
    };
    let mut basis = vec![SpeciesReference::InfiniteDilution; 5];
    basis[0] = SpeciesReference::PureLiquid;
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: [0, 0, 0, 1, -1]
            .into_iter()
            .enumerate()
            .map(|(i, charge)| Species {
                id: format!("c{i}"),
                charge,
                molar_mass_kg_per_mol: (charge == 0).then_some(0.018),
            })
            .collect(),
        specification: Specification {
            temperature: Intensive::Fixed(t),
            pressure: Intensive::Fixed(p),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values: vec![w, x, y, salt, salt],
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1., 1., 1., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: basis,
        }),
        solids: vec![solid],
        loading: None,
        limits: Default::default(),
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: ROW,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
    }
}
fn solve(a: DeclaredInputs) -> EquilibriumResult {
    let m = common::model(&[0, 0, 0, 1, -1], |p| p.dispersion_energy_over_k[0] = 400.);
    let c = compile_declared(
        &CompiledModel::Helmholtz(m),
        &DeclaredProblem::new(topology(), a).unwrap(),
    )
    .unwrap();
    let r = solve_compiled(&c).unwrap();
    assert!(
        r.success,
        "{:?} {:?}",
        r.message_suffix, r.classified_residuals
    );
    r
}
fn sites(a: &mut DeclaredInputs) -> &mut [CageSpec] {
    &mut a.solids[0].cage.as_mut().unwrap().cages
}
fn occupancy(r: &EquilibriumResult) -> epcsaft_props::CageOccupancyEvaluation<f64> {
    rows::cage_occupancy(&r.compiled, r.state.as_ref().unwrap(), 0)
        .unwrap()
        .unwrap()
}
fn paths(r: &EquilibriumResult) -> [f64; 3] {
    let c = &r.compiled;
    let at = r.state.as_ref().unwrap();
    let series = rows::evaluate_row_series(
        c,
        at,
        std::slice::from_ref(&at.point),
        &vec![0.; rows::control_width(c)],
    )
    .unwrap();
    let face = r.solid_candidate.as_ref().unwrap();
    assert_eq!(face.status, [SolidStatus::Pinned]);
    assert!(face.weak.is_empty() && face.ties.is_empty());
    [
        series.solid_affinity[0][0],
        rows::solid_affinity(c, at, 0).unwrap(),
        face.rows[0].affinity,
    ]
}

#[test]
fn excluded_identity_and_assembled_fugacity() {
    let mut a = inputs(CENTER);
    let full = solve(a.clone());
    for site in sites(&mut a) {
        for g in &mut site.guests {
            g.occupancy = Excluded;
        }
    }
    let excluded = solve(a.clone());
    a.solids[0].cage = None;
    let bare = solve(a);
    assert_eq!(
        paths(&excluded).map(f64::to_bits),
        paths(&bare).map(f64::to_bits)
    );
    assert!(
        excluded
            .coordinates()
            .iter()
            .map(|v| v.to_bits())
            .eq(bare.coordinates().iter().map(|v| v.to_bits()))
    );
    let f = paths(&full);
    let spread = f.iter().map(|v| (v - f[0]).abs()).fold(0., f64::max);
    assert!(spread < 64. * f64::EPSILON, "{f:?}");
    let at = full.state.as_ref().unwrap();
    let x = &at.phases[0].composition;
    let t = at.temperature;
    let p = at.pressure;
    let state = full
        .compiled
        .model()
        .helmholtz()
        .unwrap()
        .state_at_pressure(
            t,
            p,
            x,
            Liquid,
            None,
            false,
            false,
            PartialHeatCapacities::Omit,
        )
        .unwrap();
    let phi = state.log_fugacity_coefficient.unwrap();
    let occ = occupancy(&full);
    let mut delta = 0.;
    let mut error: f64 = 0.;
    for (m, coeff) in COEFFICIENTS.iter().enumerate() {
        let weights: [f64; 2] = std::array::from_fn(|j| {
            let (a, b) = coeff[j];
            a / (1000. * P0 * t) * (b / t).exp() * x[j + 1] * phi[j + 1].unwrap().exp() * p
        });
        let z = 1. + weights.iter().sum::<f64>();
        delta += [1., 3.][m] / 23. * z.ln();
        for (j, w) in weights.iter().enumerate() {
            error = error.max((occ.cages[m].guest_occupancies[j] - w / z).abs());
        }
    }
    let actual = (action(&full, &[direction(0)]).value.unwrap()
        - action(&excluded, &[direction(0)]).value.unwrap())
        * std::f64::consts::LN_10;
    eprintln!(
        "A19 bits equal, paths {f:?}, spread {spread:e}, brine delta {actual}, error {:e}, theta error {error:e}",
        (actual - delta).abs()
    );
    assert!((actual - delta).abs() < ROW && error < ROW);
}

fn direction(i: usize) -> D {
    let mut d = D::default();
    match i {
        0 => d.temperature_k = 1.,
        1 => d.pressure_pa = 1.,
        _ => {
            d.feed_amounts_mol = vec![0.; 5];
            d.feed_amounts_mol[i - 2] = 1.;
            if i == 5 {
                d.feed_amounts_mol[4] = 1.;
            }
        }
    }
    d
}
fn action(r: &EquilibriumResult, ds: &[D]) -> SolvedStateActionValue {
    solved_state_actions(&r.action_state(), &[O::new(K::SolidSaturationIndex)], ds)
        .unwrap()
        .results
        .remove(0)
}
fn value(r: &EquilibriumResult, ds: &[D]) -> f64 {
    let a = action(r, ds);
    assert_eq!(a.status, Status::Available, "{a:?}");
    let v = a.action.unwrap();
    assert!(v.is_finite());
    v
}

#[test]
fn a21_all_ordered_second_actions() {
    let r = solve(inputs(CENTER));
    let occ = occupancy(&r);
    eprintln!("occupancies {:?}", occ.cages);
    for j in 0..2 {
        assert!(
            occ.cages
                .iter()
                .any(|m| (0.05..0.95).contains(&m.guest_occupancies[j]))
        );
    }
    let mut checks = vec![];
    for (i, h) in [0.001, 300., 0.005, 5e-6, 2e-6, 1e-4]
        .into_iter()
        .enumerate()
    {
        let [plus, minus] = [h, -h].map(|step| {
            let mut x = CENTER;
            x[i] += step;
            solve(inputs(x))
        });
        for j in 0..6 {
            let exact = value(&r, &[direction(i), direction(j)]);
            let up = value(&plus, &[direction(j)]);
            let down = value(&minus, &[direction(j)]);
            checks.push(
                difference_check(
                    format!("{i},{j}"),
                    exact,
                    up,
                    down,
                    f64::EPSILON * up.abs(),
                    f64::EPSILON * down.abs(),
                    h,
                    1e-6,
                    10.,
                )
                .unwrap(),
            );
        }
    }
    let failed = checks
        .iter()
        .filter(|c| c.status != "passed")
        .collect::<Vec<_>>();
    eprintln!(
        "A21 {}/36 max ratio {:?}",
        36 - failed.len(),
        checks.iter().max_by(|a, b| a.ratio.total_cmp(&b.ratio))
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn removed_guest_and_conserved_trace_insertion() {
    let mut a = inputs(CENTER);
    a.feed.values[2] = 0.;
    sites(&mut a)[0].guests[1].occupancy = Excluded;
    let active = solve(a.clone());
    sites(&mut a)[1].guests[1].occupancy = Excluded;
    let excluded = solve(a);
    assert_eq!(paths(&active), paths(&excluded));
    for (x, y) in occupancy(&active)
        .cages
        .iter()
        .zip(occupancy(&excluded).cages)
    {
        assert_eq!(x.guest_occupancies, y.guest_occupancies);
        assert_eq!(x.guest_occupancies[1], 0.);
        assert_eq!(x.empty_fraction, y.empty_fraction);
    }
    for i in 0..6 {
        for j in 0..=6 {
            let mut ds = vec![direction(i)];
            if j < 6 {
                ds.push(direction(j));
            }
            let expected = value(&excluded, &ds);
            if i == 4 || j == 4 {
                assert_eq!(
                    action(&active, &ds).status,
                    Status::SupportChange,
                    "{i},{j}"
                );
            } else {
                assert_eq!(value(&active, &ds), expected);
            }
        }
    }
}

#[test]
fn saturation_does_not_release_a_cage_pin() {
    let mut a = inputs(CENTER);
    let shift = paths(&solve(a.clone()))[1];
    if let ReactionLaw::Correlation(law) = &mut a.solids[0].dissolution.law {
        law.coefficients[0] += shift;
    }
    let saturated = solve(a);
    assert!(paths(&saturated).iter().all(|v| v.abs() < ROW));
    assert!(value(&saturated, &[direction(0)]).is_finite());
}

#[test]
fn refuse_inventory_without_guest_support() {
    let mut liquid = topology().phases()[0].clone();
    liquid.support.retain(|&i| i != 2);
    let top = DeclaredTopology::new(liquid, vec![]).unwrap();
    let error = DeclaredProblem::new(top, inputs(CENTER)).unwrap_err();
    assert!(format!("{error:?}").contains("no phase support"));
}

#[test]
fn refuse_saturated_cage_on_tx_boundary() {
    let mut a = inputs(CENTER);
    a.specification.pressure = Intensive::Free(Some(3e6));
    a.solids[0].amount = AmountKind::Saturated;
    let error = DeclaredProblem::new(topology(), a).unwrap_err();
    assert!(
        format!("{error:?}").contains("Free and Saturated are unsupported"),
        "{error:?}"
    );
}

#[test]
fn refuse_invalid_lattice_guests_and_intervals() {
    let reject = |edit: fn(&mut DeclaredInputs), reason: &str| {
        let mut a = inputs(CENTER);
        edit(&mut a);
        let e = DeclaredProblem::new(topology(), a).unwrap_err();
        assert!(format!("{e:?}").contains(reason), "{reason}: {e:?}");
    };
    reject(|a| a.solids[0].amount = AmountKind::Free, "Free");
    reject(
        |a| a.solids[0].dissolution.stoichiometry[1] = 1.,
        "PureLiquid",
    );
    reject(
        |a| {
            a.source_reference.as_mut().unwrap().species_reference[0] =
                SpeciesReference::InfiniteDilution
        },
        "PureLiquid",
    );
    reject(|a| a.solids[0].molar_volume_m3_per_mol = 0., "volume");
    reject(
        |a| {
            a.solids[0]
                .dissolution
                .reference
                .as_mut()
                .unwrap()
                .reference_pressure_pa = Some(0.)
        },
        "reference_pressure",
    );
    reject(
        |a| {
            for m in sites(a) {
                m.guests[0].species_index = 3;
            }
        },
        "guest",
    );
    reject(
        |a| {
            for m in sites(a) {
                m.guests[0].species_index = 0;
            }
        },
        "lattice water",
    );
    reject(|a| sites(a)[1].guests[0].species_index = 2, "duplicate");
    reject(
        |a| {
            sites(a)[1].guests.pop();
        },
        "missing",
    );
    reject(
        |a| {
            for m in sites(a) {
                m.guests.clear();
            }
        },
        "missing",
    );
    reject(
        |a| {
            if let GuestOccupancy::TwoParameter {
                temperature_min_k, ..
            } = &mut sites(a)[1].guests[1].occupancy
            {
                *temperature_min_k = 281.;
            }
        },
        "lattice cage 1 guest c2: T=280 K outside [281, 300]",
    );
    reject(
        |a| {
            if let ReactionLaw::Correlation(poly) = &mut a.solids[0].dissolution.law {
                poly.temperature_min = 281.;
            }
        },
        "interval",
    );
    for (t, p, targets) in [
        (true, false, vec![TargetKind::Enthalpy]),
        (true, false, vec![TargetKind::Entropy]),
        (
            true,
            true,
            vec![TargetKind::InternalEnergy, TargetKind::Volume],
        ),
        (false, true, vec![TargetKind::Volume]),
    ] {
        let mut a = inputs(CENTER);
        if t {
            a.specification.temperature = Intensive::Free(Some(280.));
        }
        if p {
            a.specification.pressure = Intensive::Free(Some(3e6));
        }
        a.specification.targets = targets
            .into_iter()
            .map(|k| (k, TargetValue::Extensive(1.)))
            .collect();
        assert!(DeclaredProblem::new(topology(), a).is_err());
    }
}

#[test]
fn refuse_search_loci_and_solid_enthalpy() {
    let r = solve(inputs(CENTER));
    let c = &r.compiled;
    let mut work = DriverLimits::new(&Default::default());
    let mut backend = PounceBackend;
    assert!(stability_test(&mut backend, c, &r, &Default::default(), &mut work).is_err());
    assert!(
        discover_phases(
            &mut backend,
            c.model().helmholtz().unwrap(),
            c.inputs(),
            &Default::default(),
            &mut work
        )
        .is_err()
    );
    assert!(
        continue_equilibrium(&mut backend, c, c, &[0., 1.], Default::default(), &mut work).is_err()
    );
    assert!(
        c.path_cell(
            vec![],
            &[],
            vec![],
            Section {
                normal: vec![],
                origin: vec![]
            }
        )
        .is_err()
    );
    for condition in [
        Condition::Azeotrope,
        Condition::Envelope {
            coordinate: EnvelopeCoordinate::LogPressure,
            target: 1.,
        },
        Condition::Critical {
            density_guess: 1.,
            mode_guess: vec![1.; 5],
        },
    ] {
        let error = compile_special(c.model(), &topology(), c.inputs(), &condition)
            .err()
            .unwrap();
        assert!(format!("{error:?}").contains("cage hydrate"));
    }
    let h = solved_state_actions(
        &r.action_state(),
        &[O::new(K::SolidEnthalpy)],
        &[direction(0)],
    )
    .unwrap();
    assert_ne!(h.results[0].status, Status::Available);
}
