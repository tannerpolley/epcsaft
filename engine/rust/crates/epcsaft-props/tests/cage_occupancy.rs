use epcsaft_core::{Jet, Scalar, convergence::difference_check};
use epcsaft_props::{
    CageGuestOccupancy, CageHydrateSpec, CageSpec,
    GuestFugacity::{Absent, LogFugacity},
    GuestOccupancy::{self, Excluded, TwoParameter},
};

// #468 §2.2, Antunes et al. (2018), Table 2. The interval is a test
// declaration only. The original correlation's validity limits are unverified.
fn coefficient(a: f64, b: f64) -> GuestOccupancy {
    TwoParameter {
        a_k_per_pa: a / (1000. * 101325.),
        b_k: b,
        temperature_min_k: 270.,
        temperature_max_k: 290.,
    }
}

fn cage(count: f64, guests: &[GuestOccupancy]) -> CageSpec {
    CageSpec {
        multiplicity_per_water: count,
        guests: guests
            .iter()
            .enumerate()
            .map(|(i, &occupancy)| CageGuestOccupancy {
                species_index: i + 1,
                occupancy,
            })
            .collect(),
    }
}

fn first_structure() -> CageHydrateSpec {
    CageHydrateSpec {
        cages: vec![
            cage(
                2. / 46.,
                &[coefficient(0.7228, 3187.), coefficient(0.2474, 3410.)],
            ),
            cage(
                6. / 46.,
                &[coefficient(23.35, 2653.), coefficient(42.46, 2813.)],
            ),
        ],
    }
}

fn close(actual: f64, expected: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual == expected || (actual - expected).abs() < 1e-12 * expected.abs()),
        "{actual} vs {expected}"
    );
}

#[test]
fn partition_fractions_and_log_fugacity_gradient() {
    let first = first_structure();
    let second = CageHydrateSpec {
        cages: vec![
            cage(16. / 136., &[coefficient(0.2207, 3453.), Excluded]),
            cage(
                8. / 136.,
                &[coefficient(100., 1916.), coefficient(5.455, 4638.)],
            ),
        ],
    };
    // Synthetic sH geometry check only, reusing coefficients from sI and sII.
    let third = CageHydrateSpec {
        cages: vec![
            cage(
                3. / 34.,
                &[coefficient(0.2207, 3453.), coefficient(0.0845, 3615.)],
            ),
            cage(
                2. / 34.,
                &[coefficient(0.7228, 3187.), coefficient(0.2474, 3410.)],
            ),
            cage(
                1. / 34.,
                &[coefficient(100., 1916.), coefficient(851., 2025.)],
            ),
        ],
    };
    let t = 280.;
    for mut spec in [first, second, third] {
        for n in [2, 1] {
            for c in &mut spec.cages {
                c.guests.truncate(n);
            }
            for cf in [1e-10, 1e-6, 1.0, 1e4, 1e8] {
                // Normalize each fugacity against its first accessible cage.
                let constant = |g: GuestOccupancy| match g {
                    Excluded => 0.,
                    TwoParameter {
                        a_k_per_pa, b_k, ..
                    } => a_k_per_pa / t * (b_k / t).exp(),
                };
                let f: Vec<_> = (0..n)
                    .map(|j| {
                        cf / spec
                            .cages
                            .iter()
                            .map(|c| constant(c.guests[j].occupancy))
                            .find(|&v| v > 0.)
                            .unwrap()
                    })
                    .collect();
                let input: Vec<_> = f.iter().map(|v| LogFugacity(v.ln())).collect();
                let result = spec.evaluate(t, &input).unwrap();
                let mut delta = 0.;
                let mut q = vec![0.; n];
                assert_eq!(result.cages.len(), spec.cages.len());
                for (c, state) in spec.cages.iter().zip(&result.cages) {
                    let weights: Vec<_> = c
                        .guests
                        .iter()
                        .zip(&f)
                        .map(|(g, f)| constant(g.occupancy) * f)
                        .collect();
                    let sum = weights.iter().sum::<f64>();
                    delta += c.multiplicity_per_water * sum.ln_1p();
                    close(state.empty_fraction, 1. / (1. + sum));
                    close(
                        state.empty_fraction + state.guest_occupancies.iter().sum::<f64>(),
                        1.,
                    );
                    for j in 0..n {
                        let theta = weights[j] / (1. + sum);
                        close(state.guest_occupancies[j], theta);
                        q[j] += c.multiplicity_per_water * theta;
                    }
                }
                close(result.saturation_term, delta);
                close(result.hydration_number.unwrap(), 1. / q.iter().sum::<f64>());
                for (j, &expected) in q.iter().enumerate() {
                    close(result.trapped_guest_moles_per_water[j], expected);
                    let seeded: Vec<_> = f
                        .iter()
                        .enumerate()
                        .map(|(i, v)| {
                            LogFugacity(Jet::<f64, 2>::seed(v.ln(), &[f64::from(i == j)]))
                        })
                        .collect();
                    close(
                        spec.evaluate(Jet::constant(t), &seeded)
                            .unwrap()
                            .saturation_term
                            .mixed(),
                        expected,
                    );
                }
            }
        }
    }
}

type D = Jet<f64, 4>;

#[test]
fn temperature_and_fugacity_gradient_and_hessian() {
    let spec = first_structure();
    let evaluate = |x: [f64; 3], i, j| {
        let [t, a, b] =
            std::array::from_fn(|k| D::seed(x[k], &[f64::from(k == i), f64::from(k == j)]));
        let result = spec.evaluate(t, &[LogFugacity(a), LogFugacity(b)]).unwrap();
        std::iter::once(result.saturation_term)
            .chain(result.cages.into_iter().flat_map(|c| c.guest_occupancies))
            .collect::<Vec<_>>()
    };
    let transition = 280_f64.ln() - (0.7228_f64 / 101325000.).ln() - 3187. / 280.;
    for log_f in [-10., transition, 15., 30.] {
        let x = [280., log_f, log_f - 2.];
        for i in 0..3 {
            for j in 0..3 {
                let h = if j == 0 { 0.001 } else { 0.00005 };
                let offset = |step| {
                    let mut y = x;
                    y[j] += step;
                    evaluate(y, i, j)
                };
                let plus = offset(h);
                let minus = offset(-h);
                for (k, value) in evaluate(x, i, j).iter().enumerate() {
                    // Differentiate the value and the exact i partial along j.
                    for lane in 0..=1 {
                        let p = plus[k].lanes()[lane];
                        let m = minus[k].lanes()[lane];
                        let check = difference_check(
                            format!("log f {log_f}, output {k}, axes {i},{j}, lane {lane}"),
                            value.lanes()[lane + 2],
                            p,
                            m,
                            p.abs() * f64::EPSILON,
                            m.abs() * f64::EPSILON,
                            h,
                            1e-8,
                            64.,
                        )
                        .unwrap();
                        assert_eq!(check.status, "passed", "{check:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn absent_and_excluded_have_identical_derivatives_and_empty_limit() {
    let t = D::seed(280., &[1., 1.]);
    let f = LogFugacity(D::seed(12., &[1., -1.]));
    let mut spec = first_structure();
    let absent = spec.evaluate(t, &[f, Absent]).unwrap();
    for c in &mut spec.cages {
        c.guests[1].occupancy = Excluded;
    }
    let excluded = spec.evaluate(t, &[f, f]).unwrap();
    let bits = |v: D| {
        assert!(v.is_finite());
        v.lanes().map(f64::to_bits)
    };
    assert_eq!(bits(absent.saturation_term), bits(excluded.saturation_term));
    assert_eq!(
        bits(absent.hydration_number.unwrap()),
        bits(excluded.hydration_number.unwrap())
    );
    for (a, b) in absent.cages.iter().zip(&excluded.cages) {
        assert_eq!(bits(a.empty_fraction), bits(b.empty_fraction));
        assert_eq!(bits(a.guest_occupancies[0]), bits(b.guest_occupancies[0]));
        assert_eq!(bits(a.guest_occupancies[1]), bits(b.guest_occupancies[1]));
        assert_eq!(a.guest_occupancies[1].lanes(), &[0.; 4]);
    }
    for (a, b) in absent
        .trapped_guest_moles_per_water
        .iter()
        .zip(&excluded.trapped_guest_moles_per_water)
    {
        assert_eq!(bits(*a), bits(*b));
    }
    for c in &mut spec.cages {
        c.guests[0].occupancy = Excluded;
    }
    for result in [
        spec.evaluate(t, &[f, f]).unwrap(),
        first_structure().evaluate(t, &[Absent, Absent]).unwrap(),
    ] {
        assert_eq!(result.saturation_term.lanes(), &[0.; 4]);
        assert!(result.hydration_number.is_none());
        for q in result.trapped_guest_moles_per_water {
            assert_eq!(q.lanes(), &[0.; 4]);
        }
        for c in result.cages {
            assert_eq!(c.empty_fraction.lanes(), D::ONE.lanes());
            for theta in c.guest_occupancies {
                assert_eq!(theta.lanes(), &[0.; 4]);
            }
        }
    }
}

#[test]
fn shifted_weights_survive_overflow_and_fourth_order_ties() {
    type Fourth = Jet<f64, 16>;
    let unit = TwoParameter {
        a_k_per_pa: 280.,
        b_k: 0.,
        temperature_min_k: 270.,
        temperature_max_k: 290.,
    };
    let spec = CageHydrateSpec {
        cages: vec![cage(1., &[unit, unit])],
    };
    let result = spec
        .evaluate(
            Fourth::constant(280.),
            &[
                LogFugacity(Fourth::seed(1000., &[1.; 4])),
                LogFugacity(Fourth::constant(1000.)),
            ],
        )
        .unwrap();
    close(result.saturation_term.center(), 1000. + 2_f64.ln());
    close(result.saturation_term.mixed(), -0.125);
    close(result.cages[0].guest_occupancies[0].center(), 0.5);
    assert!(result.hydration_number.unwrap().is_finite());
}

#[test]
fn admission_checks_guest_sets_independently_of_order() {
    let mut spec = first_structure();
    let input = [LogFugacity(10.), LogFugacity(15.)];
    let expected = spec.evaluate(280., &input).unwrap();
    spec.cages[1].guests.reverse();
    spec.validate_for_species(0, &[2, 1]).unwrap();
    let actual = spec.evaluate(280., &input).unwrap();
    for j in 0..2 {
        close(
            actual.trapped_guest_moles_per_water[j],
            expected.trapped_guest_moles_per_water[j],
        );
        close(
            actual.cages[1].guest_occupancies[j],
            expected.cages[1].guest_occupancies[1 - j],
        );
    }
    assert!(spec.validate_for_species(1, &[1, 2]).is_err());
    assert!(spec.validate_for_species(0, &[1, 2, 3]).is_err());
    assert!(spec.validate_for_species(0, &[1]).is_err());
    assert!(spec.evaluate(280., &input[..1]).is_err());
    assert!(
        spec.evaluate(280., &[Absent, LogFugacity(f64::NEG_INFINITY)])
            .is_err()
    );
    spec.cages[1].guests[0].species_index = 3;
    assert!(spec.evaluate(280., &input).is_err());
    spec.cages[1].guests.pop();
    spec.cages[1].guests[0].species_index = 1;
    assert!(spec.evaluate(280., &input).is_err());
    spec.cages.truncate(1);
    spec.cages[0].guests[0].species_index = 2;
    assert!(spec.evaluate(280., &input).is_err());
    spec.cages.clear();
    assert!(spec.evaluate(280., &[]).is_err());
}

#[test]
fn admission_checks_parameters_and_closed_temperature_intervals() {
    let mut spec = first_structure();
    for t in [270., 290.] {
        spec.validate_temperature(t).unwrap();
    }
    for t in [269., 291., f64::NAN, f64::INFINITY] {
        assert!(spec.evaluate(t, &[Absent, Absent]).is_err());
    }
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        spec.cages[1].multiplicity_per_water = bad;
        assert!(spec.validate_for_species(0, &[1, 2]).is_err());
    }
    spec.cages[1].multiplicity_per_water = 6. / 46.;
    for [a, b, min, max] in [
        [0., 0., 270., 290.],
        [-1., 0., 270., 290.],
        [f64::INFINITY, 0., 270., 290.],
        [1., f64::NAN, 270., 290.],
        [1., 0., 0., 290.],
        [1., 0., 290., 290.],
        [1., 0., 300., 290.],
        [1., 0., 270., f64::INFINITY],
    ] {
        spec.cages[1].guests[1].occupancy = TwoParameter {
            a_k_per_pa: a,
            b_k: b,
            temperature_min_k: min,
            temperature_max_k: max,
        };
        assert!(spec.validate_for_species(0, &[1, 2]).is_err());
    }
    spec.cages[1].guests[1].occupancy = TwoParameter {
        a_k_per_pa: 1.,
        b_k: 0.,
        temperature_min_k: 275.,
        temperature_max_k: 285.,
    };
    assert!(spec.validate_temperature(274.).is_err());
    assert!(spec.validate_temperature(286.).is_err());
}

#[test]
fn gas_free_lattice_has_only_empty_cages() {
    let spec = CageHydrateSpec {
        cages: vec![CageSpec {
            multiplicity_per_water: 2. / 46.,
            guests: vec![],
        }],
    };
    spec.validate_for_species(0, &[]).unwrap();
    let result = spec.evaluate(280., &[]).unwrap();
    assert_eq!(result.saturation_term, 0.);
    assert_eq!(result.cages[0].empty_fraction, 1.);
    assert!(result.cages[0].guest_occupancies.is_empty());
    assert!(result.trapped_guest_moles_per_water.is_empty());
    assert_eq!(result.hydration_number, None);
}
